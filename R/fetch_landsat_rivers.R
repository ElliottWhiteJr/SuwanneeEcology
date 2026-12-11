## Landsat test 4, fetch: leaf-on Landsat C2 L2 observations at the Big Bend river sample pixels.
##
##   Rscript R/fetch_landsat_rivers.R
## After R/build_bigbend_sample.R. Same source, bands, QA decoding and token handling as R/fetch_landsat.R,
## but only leaf-on scenes (months CFF_LS_MONTHS, default 5-9) and only the sample pixel centres (UTM 17N grid).
## Only scenes delivered in UTM 17N (EPSG 32617) are read, so every observation is the sample pixel itself
## (path/row 018/040 comes in 16N and would give a neighbouring, shifted pixel); a scene is used for the
## rivers its footprint covers. Resumable: scenes cached in data/bigbend/scenes/<id>.rds.
## Environment: CFF_LS_START / CFF_LS_END (1984-01-01 / 2024-12-31), CFF_LS_MAXCLOUD (80), CFF_LS_CORES (8),
## CFF_LS_LIMIT (read at most this many new scenes; testing).
## Output: data/bigbend/bb_scenes.csv, bb_obs.rds (pixel, river, scene, date, platform, DN, QA bits).
## CFF_BB_SET=fitwidth reads only the pixels of bb_sample_fitwidth.csv that are not in bb_sample.csv (cache
## scenes_fitwidth/, output bb_obs_fitwidth.rds); R/landsat_rivers.R combines the two. CFF_BB_SET=ccap does the same
## for bb_sample_ccap.csv (C-CAP 1996 forest classes; scenes_ccap/, bb_obs_ccap.rds).
## CFF_BB_RECORD=full (branch regional-drought-decline): the full Landsat record, every month, 1984-01-01 to
## CFF_LS_END (default 2026-11-30), at the union of the three samples (main, C-CAP, fitted width; 16,168 pixels).
## Scene list data/bigbend/bb_scenes_full.csv (with the overpass time); leaf-on scenes already read are taken from
## scenes/, scenes_ccap/ and scenes_fitwidth/, the rest are read into scenes_full/; output bb_obs_full.rds.
suppressPackageStartupMessages({ library(sf); library(terra); library(jsonlite); library(httr); library(data.table) })
sf_use_s2(FALSE)
start <- Sys.getenv("CFF_LS_START", "1984-01-01"); end <- Sys.getenv("CFF_LS_END", "2024-12-31")
maxcloud <- as.numeric(Sys.getenv("CFF_LS_MAXCLOUD", "80")); months <- eval(parse(text = Sys.getenv("CFF_LS_MONTHS", "5:9")))
cores <- as.integer(Sys.getenv("CFF_LS_CORES", "8")); lim <- as.integer(Sys.getenv("CFF_LS_LIMIT", NA))
bands <- c("blue", "green", "red", "nir08", "swir16", "swir22", "qa_pixel")
set_name <- Sys.getenv("CFF_BB_SET", ""); sfx <- if (nzchar(set_name)) paste0("_", set_name) else ""
full <- Sys.getenv("CFF_BB_RECORD", "") == "full"
if (full) { set_name <- ""; sfx <- "_full"; months <- 1:12; end <- Sys.getenv("CFF_LS_END", "2026-11-30") }
od <- file.path("data", "bigbend"); cache <- file.path(od, paste0("scenes", sfx)); dir.create(cache, showWarnings = FALSE)
stac <- "https://planetarycomputer.microsoft.com/api/stac/v1"
Sys.setenv(GDAL_DISABLE_READDIR_ON_OPEN = "EMPTY_DIR", CPL_VSIL_CURL_ALLOWED_EXTENSIONS = ".TIF",
           GDAL_HTTP_MAX_RETRY = "5", GDAL_HTTP_RETRY_DELAY = "3", VSI_CACHE = "TRUE",
           GDAL_HTTP_MERGE_CONSECUTIVE_RANGES = "YES", CPL_VSIL_CURL_CHUNK_SIZE = "65536")
terraOptions(progress = 0)
`%||%` <- function(a, b) if (is.null(a)) b else a

smp <- fread(file.path(od, "bb_sample.csv"))[, .(pixel, river, x, y)]
if (nzchar(set_name)) smp <- fread(file.path(od, paste0("bb_sample", sfx, ".csv")))[!pixel %in% smp$pixel, .(pixel, river, x, y)]
if (full) smp <- unique(rbindlist(lapply(c("", "_ccap", "_fitwidth"), function(x)
  fread(file.path(od, paste0("bb_sample", x, ".csv")))[, .(pixel, river, x, y)])), by = "pixel")
cat(sprintf("%d pixels to read (%s)\n", nrow(smp), if (nzchar(set_name)) set_name else "main sample"))
pts <- st_as_sf(as.data.frame(smp), coords = c("x", "y"), crs = 32617, remove = FALSE)
hull <- st_convex_hull(st_union(st_buffer(pts, 100)))
rv_hull <- lapply(split(pts, pts$river), function(p) st_transform(st_convex_hull(st_union(p)), 4326))

sc_file <- file.path(od, paste0("bb_scenes", if (full) "_full" else "", ".csv"))
if (file.exists(sc_file)) sc <- fread(sc_file) else {
  body <- list(collections = list("landsat-c2-l2"), bbox = as.numeric(st_bbox(st_transform(hull, 4326))), datetime = paste0(start, "/", end),
               limit = 1000, query = list(`eo:cloud_cover` = list(lt = maxcloud)))
  url <- paste0(stac, "/search"); feats <- list()
  repeat { r <- RETRY("POST", url, body = body, encode = "json", times = 5, pause_base = 2, timeout(180)); stop_for_status(r)
    d <- fromJSON(content(r, "text", encoding = "UTF-8"), simplifyVector = FALSE); feats <- c(feats, d$features)
    nx <- Filter(function(l) l$rel == "next", d$links); if (!length(nx)) break; url <- nx[[1]]$href; body <- nx[[1]]$body }
  sc <- rbindlist(lapply(feats, function(f) { p <- f$properties
    fp <- st_read(as.character(toJSON(f$geometry, auto_unbox = TRUE, digits = NA)), quiet = TRUE)
    cov <- names(rv_hull)[vapply(rv_hull, function(h) lengths(st_intersects(h, st_geometry(fp))) > 0, TRUE)]
    c(list(id = f$id, date = substr(p$datetime, 1, 10), datetime = p$datetime, platform = p$platform, path = p$`landsat:wrs_path`, row = p$`landsat:wrs_row`,
           epsg = as.integer(sub("EPSG:", "", p$`proj:code` %||% paste0("EPSG:", p$`proj:epsg`))), cloud = p$`eo:cloud_cover`,
           rivers = paste(cov, collapse = " ")), as.list(vapply(bands, function(b) f$assets[[b]]$href, ""))) }))
  if (!full) sc[, datetime := NULL]
  sc <- sc[grepl("_02_T1$", id) & epsg == 32617 & as.integer(substr(date, 6, 7)) %in% months & nzchar(rivers)][order(date, id)]
  fwrite(sc, sc_file)
}
cat(sprintf("%d %s Tier 1 scenes in UTM 17N, %s to %s\n", nrow(sc), if (full) "all-month" else "leaf-on", min(sc$date), max(sc$date)))
print(sc[, .N, by = .(path, row, rivers)][order(path, row)])

token <- local({ tok <- NULL; exp_t <- 0
  function() { if (is.null(tok) || exp_t - as.numeric(Sys.time()) < 480) {
    r <- RETRY("GET", "https://planetarycomputer.microsoft.com/api/sas/v1/token/landsat-c2-l2", times = 5, timeout(60))
    stop_for_status(r); d <- content(r); tok <<- d$token
    exp_t <<- as.numeric(as.POSIXct(d$`msft:expiry`, format = "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")) }; tok } })

old_caches <- file.path(od, c("scenes", "scenes_ccap", "scenes_fitwidth"))
done_old <- function(id) if (full) file.exists(file.path(old_caches[1], paste0(id, ".rds"))) else rep(FALSE, length(id))
is_done <- function(id) file.exists(file.path(cache, paste0(id, ".rds"))) | done_old(id)
read_scene <- function(i, tok) {
  s <- sc[i]; f <- file.path(cache, paste0(s$id, ".rds")); if (is_done(s$id)) return("cached")
  p <- smp[river %in% strsplit(s$rivers, " ")[[1]]]
  res <- tryCatch({
    r <- rast(lapply(bands, function(bd) rast(paste0("/vsicurl/", s[[bd]], "?", tok)))); names(r) <- bands
    e <- ext(r); p <- p[x > e$xmin & x < e$xmax & y > e$ymin & y < e$ymax]
    if (!nrow(p)) data.table() else {
      v <- as.data.table(extract(r, as.matrix(p[, .(x, y)])))
      d <- cbind(p[, .(pixel, river)], v)[!is.na(qa_pixel) & bitwAnd(as.integer(qa_pixel), 1L) == 0L]
      d[, `:=`(id = s$id, date = as.Date(s$date), platform = s$platform)]; d }
  }, error = function(e) e)
  if (inherits(res, "error")) return(paste("error:", conditionMessage(res)))
  saveRDS(res, f); sprintf("%d obs", nrow(res))
}
todo <- which(!is_done(sc$id))
if (!is.na(lim)) todo <- head(todo, lim)
cat(sprintf("%d scenes to read, %d workers\n", length(todo), cores))
t0 <- Sys.time(); errs <- character(0)
for (ch in split(todo, ceiling(seq_along(todo) / 50))) {
  tok <- token()
  st <- unlist(parallel::mclapply(ch, read_scene, tok = tok, mc.cores = cores, mc.preschedule = FALSE))
  bad <- grepl("^error", st); errs <- c(errs, paste(sc$id[ch][bad], st[bad]))
  cat(sprintf("[%s] %d / %d cached; %d errors; %.1f min\n", format(Sys.time(), "%H:%M"), sum(is_done(sc$id)),
              nrow(sc), sum(bad), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
if (length(errs)) { writeLines(errs, file.path(od, paste0("bb_errors", sfx, ".txt"))); cat(length(errs), "scene errors; rerun to retry\n") }
if (!is.na(lim)) quit(save = "no")
fs <- file.path(cache, paste0(sc$id, ".rds")); fs <- fs[file.exists(fs)]
if (full) { old <- as.vector(outer(old_caches, paste0(sc$id, ".rds"), file.path)); fs <- c(fs, old[file.exists(old)]) }
obs <- rbindlist(lapply(fs, readRDS), fill = TRUE)
if (full) obs <- unique(obs, by = c("pixel", "id"))
for (bd in setdiff(bands, "qa_pixel")) set(obs, j = bd, value = as.integer(obs[[bd]]))
q <- as.integer(obs$qa_pixel)
obs[, `:=`(clear = bitwAnd(q, 64L) > 0, water = bitwAnd(q, 128L) > 0,
           cloud = bitwAnd(q, 8L) > 0 | bitwAnd(q, 2L) > 0, shadow = bitwAnd(q, 16L) > 0, cirrus = bitwAnd(q, 4L) > 0)]
saveRDS(obs, file.path(od, paste0("bb_obs", sfx, ".rds")))
cat(sprintf("%d observations of %d pixels from %d scenes; clear %.0f%%\n", nrow(obs), uniqueN(obs$pixel), uniqueN(obs$id), 100 * mean(obs$clear)))
