## Sentinel-2 L2A (10 m) windows around the 12 Light transects: check on mixed Landsat pixels.
##
##   Rscript R/fetch_sentinel2.R
## After R/build_rs_aoi.R. Planetary Computer collection sentinel-2-l2a (planetarycomputer.microsoft.com,
## sentinel2l2a01.blob.core.windows.net). Leaf-on months (CFF_LS_MONTHS, default 5-9) of CFF_S2_START to
## CFF_S2_END (2016-01-01 / 2024-12-31), scene cloud < CFF_S2_MAXCLOUD (60). The study area falls in four MGRS
## tiles (17RKN, 17RKP, 17RLN, 17RLP, all UTM 17N); each transect is read from one tile only (the one with the
## most leaf-on scenes whose footprint holds the transect's 90 m buffer), so no cell is counted twice.
## Per scene and transect: every 10 m cell whose centre lies within 100 m of the line, bands B02, B03, B04,
## B08 (10 m) and B8A, B11, B12, SCL (20 m, taken at the 10 m cell centre). DN as stored; from processing
## baseline 04.00 (2022-01-25) the L2A DN carry an offset of +1000 (BOA_ADD_OFFSET), recorded per scene
## (`baseline`) and removed in R/sentinel2_check.R. Resumable: scenes cached in data/sentinel2/scenes/<id>.rds.
## Environment: CFF_S2_CORES (8), CFF_S2_LIMIT (read at most this many new scenes; testing).
## Outputs (data/sentinel2/, gitignored): s2_scenes.csv, s2_obs.rds (cell, transect, scene, date, DN, SCL).
suppressPackageStartupMessages({ library(sf); library(terra); library(jsonlite); library(httr); library(data.table) })
sf_use_s2(FALSE)
`%||%` <- function(a, b) if (is.null(a)) b else a
start <- Sys.getenv("CFF_S2_START", "2016-01-01"); end <- Sys.getenv("CFF_S2_END", "2024-12-31")
maxcloud <- as.numeric(Sys.getenv("CFF_S2_MAXCLOUD", "60")); months <- eval(parse(text = Sys.getenv("CFF_LS_MONTHS", "5:9")))
cores <- as.integer(Sys.getenv("CFF_S2_CORES", "8")); lim <- as.integer(Sys.getenv("CFF_S2_LIMIT", NA))
b10 <- c("B02", "B03", "B04", "B08"); b20 <- c("B8A", "B11", "B12", "SCL"); bands <- c(b10, b20)
od <- file.path("data", "sentinel2"); cache <- file.path(od, "scenes"); dir.create(cache, showWarnings = FALSE, recursive = TRUE)
stac <- "https://planetarycomputer.microsoft.com/api/stac/v1"
Sys.setenv(GDAL_DISABLE_READDIR_ON_OPEN = "EMPTY_DIR", CPL_VSIL_CURL_ALLOWED_EXTENSIONS = ".tif",
           GDAL_HTTP_MAX_RETRY = "5", GDAL_HTTP_RETRY_DELAY = "3", VSI_CACHE = "TRUE",
           GDAL_HTTP_MERGE_CONSECUTIVE_RANGES = "YES", CPL_VSIL_CURL_CHUNK_SIZE = "65536")
terraOptions(progress = 0)

lin <- st_transform(st_read(file.path("data", "rs_aoi", "rs_transects.geojson"), quiet = TRUE), 32617)
buf <- st_transform(st_read(file.path("data", "rs_aoi", "rs_transect_buffers.geojson"), quiet = TRUE), 32617)
buf <- buf[buf$buffer_m == 90, ]
tb <- st_sf(transect = unique(buf$transect), geometry = do.call(c, lapply(unique(buf$transect), function(t) st_union(buf[buf$transect == t, ]))))
## 10 m cell centres (S2 grid: edges on multiples of 10 m, centres at 5 m offsets) within 100 m of each line
cells <- rbindlist(lapply(unique(lin$transect), function(t) { l <- lin[lin$transect == t, ]
  b <- st_bbox(st_buffer(st_union(l), 110))
  g <- CJ(x = seq(floor(b$xmin / 10) * 10 + 5, b$xmax, 10), y = seq(floor(b$ymin / 10) * 10 + 5, b$ymax, 10))
  p <- st_as_sf(g, coords = c("x", "y"), crs = 32617, remove = FALSE)
  d <- apply(st_distance(p, l), 1, min); g[, `:=`(transect = t, dist_line_m = as.numeric(d))][dist_line_m <= 100] }))
cells[, cell := sprintf("s2_%.0f_%.0f", x, y)]
fwrite(cells, file.path(od, "s2_cells.csv"))
cat(sprintf("%d 10 m cells within 100 m of the 12 lines\n", nrow(cells)))

sc_file <- file.path(od, "s2_scenes.csv")
if (file.exists(sc_file)) sc <- fread(sc_file) else {
  body <- list(collections = list("sentinel-2-l2a"), bbox = as.numeric(st_bbox(st_transform(tb, 4326))), datetime = paste0(start, "/", end),
               limit = 1000, query = list(`eo:cloud_cover` = list(lt = maxcloud)))
  url <- paste0(stac, "/search"); feats <- list()
  repeat { r <- RETRY("POST", url, body = body, encode = "json", times = 5, pause_base = 2, timeout(180)); stop_for_status(r)
    d <- fromJSON(content(r, "text", encoding = "UTF-8"), simplifyVector = FALSE); feats <- c(feats, d$features)
    nx <- Filter(function(l) l$rel == "next", d$links); if (!length(nx)) break; url <- nx[[1]]$href; body <- nx[[1]]$body }
  tb_ll <- st_transform(tb, 4326)
  sc <- rbindlist(lapply(feats, function(f) { p <- f$properties
    fp <- st_read(as.character(toJSON(f$geometry, auto_unbox = TRUE, digits = NA)), quiet = TRUE)
    inside <- tb_ll$transect[lengths(st_within(tb_ll, st_geometry(fp))) > 0]           # buffer wholly inside the footprint
    c(list(id = f$id, date = substr(p$datetime, 1, 10), tile = p$`s2:mgrs_tile`, epsg = p$`proj:epsg` %||% NA_integer_, cloud = p$`eo:cloud_cover`,
           baseline = p$`s2:processing_baseline` %||% NA_character_, covers = paste(inside, collapse = " ")),
      as.list(vapply(bands, function(b) f$assets[[b]]$href, ""))) }))
  sc <- sc[as.integer(substr(date, 6, 7)) %in% months & nzchar(covers)][order(date, id)]
  ## one tile per transect: the tile with the most leaf-on scenes covering it
  cov <- sc[, .(transect = strsplit(covers, " ")[[1]]), by = .(id, tile)][, .N, by = .(transect, tile)][order(transect, -N)]
  pick <- cov[, .SD[1], by = transect]; print(pick)
  sc[, transects := vapply(seq_len(.N), function(i) paste(intersect(strsplit(covers[i], " ")[[1]], pick[tile == sc$tile[i], transect]), collapse = " "), "")]
  sc <- sc[nzchar(transects)]
  fwrite(sc, sc_file)
}
cat(sprintf("%d leaf-on scenes, %s to %s\n", nrow(sc), min(sc$date), max(sc$date))); print(sc[, .N, by = .(tile, transects)])

token <- local({ tok <- NULL; exp_t <- 0
  function() { if (is.null(tok) || exp_t - as.numeric(Sys.time()) < 480) {
    r <- RETRY("GET", "https://planetarycomputer.microsoft.com/api/sas/v1/token/sentinel-2-l2a", times = 5, timeout(60))
    stop_for_status(r); d <- content(r); tok <<- d$token
    exp_t <<- as.numeric(as.POSIXct(d$`msft:expiry`, format = "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")) }; tok } })

read_scene <- function(i, tok) {
  s <- sc[i]; f <- file.path(cache, paste0(s$id, ".rds")); if (file.exists(f)) return("cached")
  res <- tryCatch({
    rs <- lapply(bands, function(bd) rast(paste0("/vsicurl/", s[[bd]], "?", tok)))
    rbindlist(lapply(strsplit(s$transects, " ")[[1]], function(t) {
      cc <- cells[transect == t]; e <- ext(min(cc$x) - 25, max(cc$x) + 25, min(cc$y) - 25, max(cc$y) + 25)
      v <- as.data.table(lapply(rs, function(r) extract(crop(r, e, snap = "out"), as.matrix(cc[, .(x, y)]))[[1]])); setnames(v, bands)
      d <- cbind(cc[, .(cell, transect)], v)[!is.na(SCL) & SCL > 0]
      if (nrow(d)) d[, `:=`(id = s$id, date = as.Date(s$date), baseline = s$baseline)]; d }), fill = TRUE)
  }, error = function(e) e)
  if (inherits(res, "error")) return(paste("error:", conditionMessage(res)))
  saveRDS(res, f); sprintf("%d obs", nrow(res))
}
todo <- which(!file.exists(file.path(cache, paste0(sc$id, ".rds"))))
if (!is.na(lim)) todo <- head(todo, lim)
cat(sprintf("%d scenes to read, %d workers\n", length(todo), cores))
t0 <- Sys.time(); errs <- character(0)
for (ch in split(todo, ceiling(seq_along(todo) / 50))) {
  tok <- token()
  st <- unlist(parallel::mclapply(ch, read_scene, tok = tok, mc.cores = cores, mc.preschedule = FALSE))
  bad <- grepl("^error", st); errs <- c(errs, paste(sc$id[ch][bad], st[bad]))
  cat(sprintf("[%s] %d / %d cached; %d errors; %.1f min\n", format(Sys.time(), "%H:%M"), sum(file.exists(file.path(cache, paste0(sc$id, ".rds")))),
              nrow(sc), sum(bad), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
if (length(errs)) { writeLines(errs, file.path(od, "s2_errors.txt")); cat(length(errs), "scene errors; rerun to retry\n") }
if (!is.na(lim)) quit(save = "no")
fs <- file.path(cache, paste0(sc$id, ".rds")); fs <- fs[file.exists(fs)]
obs <- rbindlist(lapply(fs, readRDS), fill = TRUE)
saveRDS(obs, file.path(od, "s2_obs.rds"))
cat(sprintf("%d observations of %d cells from %d scenes\n", nrow(obs), uniqueN(obs$cell), uniqueN(obs$id)))
