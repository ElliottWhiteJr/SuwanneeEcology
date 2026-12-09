## Landsat Collection 2 Level-2 pixel samples around the 12 Light transects (branch remote-sensing).
##
## For every Tier 1 scene (Landsat 4-9, 1984 onward, scene cloud cover < CFF_LS_MAXCLOUD,
## default 80) on Microsoft Planetary Computer that overlaps a transect buffer, reads only
## small windows around the transects straight from the cloud-optimised GeoTIFFs (no scene
## downloads) and keeps every pixel whose centre lies within 90 m of a transect line:
## surface reflectance DN of blue, green, red, nir08, swir16, swir22 and the QA_PIXEL word.
##
## Outputs (data/landsat/, gitignored):
##   landsat_scenes.csv     scene list from the STAC search (id, date, platform, path/row, EPSG, cloud cover)
##   scenes/<id>.rds        one table per scene (cache: reruns skip scenes already read)
##   landsat_pixels.csv     one row per pixel (EPSG + centre x/y): transect, section, distance to the line,
##                          position along it, within 30 m
##   landsat_obs.rds        all observations (data.table): pixel, scene, date, sensor, DN, QA bits decoded
## Reflectance = DN * 2.75e-5 - 0.2 (Collection 2 Level-2 scale and offset). QA_PIXEL bits:
## 0 fill, 1 dilated cloud, 2 cirrus, 3 cloud, 4 cloud shadow, 5 snow, 6 clear, 7 water.
## Path/row 018/040 is delivered in UTM 16N (EPSG 32616), the others in 17N, so a pixel is
## identified by EPSG and centre coordinates.
##
## Needs Planetary Computer access (planetarycomputer.microsoft.com, landsateuwest.blob.core.windows.net)
## and data/rs_aoi/ from R/build_rs_aoi.R. Run from the repository root:
##   Rscript R/fetch_landsat.R
## Environment: CFF_LS_START / CFF_LS_END (dates, default 1984-01-01 / 2024-12-31), CFF_LS_MAXCLOUD (80),
## CFF_LS_CORES (8; the work is network-bound), CFF_LS_LIMIT (read at most this many new scenes; testing).
suppressPackageStartupMessages({ library(sf); library(terra); library(jsonlite); library(httr); library(data.table) })

start <- Sys.getenv("CFF_LS_START", "1984-01-01"); end <- Sys.getenv("CFF_LS_END", "2024-12-31")
maxcloud <- as.numeric(Sys.getenv("CFF_LS_MAXCLOUD", "80"))
cores <- as.integer(Sys.getenv("CFF_LS_CORES", "8")); lim <- as.integer(Sys.getenv("CFF_LS_LIMIT", NA))
bands <- c("blue", "green", "red", "nir08", "swir16", "swir22", "qa_pixel")
out <- file.path("data", "landsat"); cache <- file.path(out, "scenes")
dir.create(cache, showWarnings = FALSE, recursive = TRUE)
stac <- "https://planetarycomputer.microsoft.com/api/stac/v1"

## GDAL: read remote COG windows efficiently and retry transient failures
Sys.setenv(GDAL_DISABLE_READDIR_ON_OPEN = "EMPTY_DIR", CPL_VSIL_CURL_ALLOWED_EXTENSIONS = ".TIF",
           GDAL_HTTP_MAX_RETRY = "5", GDAL_HTTP_RETRY_DELAY = "3", VSI_CACHE = "TRUE",
           GDAL_HTTP_MERGE_CONSECUTIVE_RANGES = "YES", CPL_VSIL_CURL_CHUNK_SIZE = "65536")
terraOptions(progress = 0)

## ---- transect buffers ----
buf <- st_read(file.path("data", "rs_aoi", "rs_transect_buffers.geojson"), quiet = TRUE)
lin <- st_read(file.path("data", "rs_aoi", "rs_transects.geojson"), quiet = TRUE)
buf <- buf[buf$buffer_m == 90, c("transect", "section")]
stopifnot(nrow(buf) > 0, nrow(lin) == nrow(buf))
area <- st_bbox(st_union(buf))

## ---- 1. scene search (paged POST) ----
search <- function() {
  body <- list(collections = list("landsat-c2-l2"), bbox = as.numeric(area), datetime = paste0(start, "/", end),
               limit = 1000, query = list(`eo:cloud_cover` = list(lt = maxcloud)))
  url <- paste0(stac, "/search"); feats <- list()
  repeat {
    r <- RETRY("POST", url, body = body, encode = "json", times = 5, pause_base = 2, timeout(180))
    stop_for_status(r); d <- fromJSON(content(r, "text", encoding = "UTF-8"), simplifyVector = FALSE)
    feats <- c(feats, d$features)
    nx <- Filter(function(l) l$rel == "next", d$links)
    if (!length(nx)) break
    url <- nx[[1]]$href; body <- nx[[1]]$body
  }
  rows <- lapply(feats, function(f) { p <- f$properties
    hrefs <- vapply(bands, function(b) f$assets[[b]]$href, "")
    data.frame(id = f$id, datetime = p$datetime, platform = p$platform, path = p$`landsat:wrs_path`,
               row = p$`landsat:wrs_row`, epsg = as.integer(sub("EPSG:", "", p$`proj:code` %||% paste0("EPSG:", p$`proj:epsg`))),
               cloud = p$`eo:cloud_cover`, footprint = st_as_text(st_geometry(st_read(as.character(toJSON(f$geometry, auto_unbox = TRUE, digits = NA)), quiet = TRUE))[[1]]),
               t(hrefs), stringsAsFactors = FALSE) })
  do.call(rbind, rows)
}
`%||%` <- function(a, b) if (is.null(a)) b else a
sc_file <- file.path(out, "landsat_scenes.csv")
if (file.exists(sc_file) && Sys.getenv("CFF_LS_RESEARCH") != "1") {
  sc <- read.csv(sc_file, stringsAsFactors = FALSE)
} else {
  sc <- search()
  sc <- sc[grepl("_02_T1$", sc$id), ]                      # Tier 1 only (geolocation within ~12 m)
  sc$date <- substr(sc$datetime, 1, 10)
  sc <- sc[order(sc$date, sc$id), ]
  ## transects each scene covers (footprint vs 90 m buffers)
  fp <- st_as_sfc(sc$footprint, crs = 4326)
  hit <- st_intersects(fp, st_transform(buf, 4326))
  sc$transects <- vapply(hit, function(i) paste(unique(buf$transect[i]), collapse = " "), "")
  sc <- sc[nzchar(sc$transects), ]
  write.csv(sc, sc_file, row.names = FALSE)
}
cat(sprintf("%d Tier 1 scenes, %s to %s (%s)\n", nrow(sc), min(sc$date), max(sc$date),
            paste(names(table(sc$platform)), table(sc$platform), collapse = ", ")))

## ---- 2. read windows scene by scene ----
## Read tokens last ~15 minutes (msft:expiry; the token's own start time is backdated a day):
## fetch a fresh one when less than 8 minutes remain, i.e. before every chunk.
token <- local({ tok <- NULL; exp_t <- 0
  function() { if (is.null(tok) || exp_t - as.numeric(Sys.time()) < 480) {
    r <- RETRY("GET", "https://planetarycomputer.microsoft.com/api/sas/v1/token/landsat-c2-l2", times = 5, timeout(60))
    stop_for_status(r); d <- content(r); tok <<- d$token
    exp_t <<- as.numeric(as.POSIXct(d$`msft:expiry`, format = "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")) }; tok } })
buf_by_epsg <- lapply(setNames(nm = unique(sc$epsg)), function(e) st_transform(buf, e))

read_scene <- function(i, tok) {
  s <- sc[i, ]; f <- file.path(cache, paste0(s$id, ".rds"))
  if (file.exists(f)) return("cached")
  b <- buf_by_epsg[[as.character(s$epsg)]]
  b <- b[b$transect %in% strsplit(s$transects, " ")[[1]], ]
  res <- tryCatch({
    r0 <- rast(paste0("/vsicurl/", s$qa_pixel, "?", tok))
    out_i <- lapply(seq_len(nrow(b)), function(k) {
      e <- ext(vect(b[k, ])) + 45; e <- intersect(e, ext(r0))
      if (is.null(e)) return(NULL)
      w <- rast(lapply(bands, function(bd) crop(rast(paste0("/vsicurl/", s[[bd]], "?", tok)), e, snap = "out")))
      names(w) <- bands
      v <- extract(w, vect(b[k, ]), xy = TRUE, ID = FALSE)       # cells with centres inside the buffer
      v <- v[!is.na(v$qa_pixel) & bitwAnd(v$qa_pixel, 1L) == 0L, ]
      if (!nrow(v)) return(NULL)
      cbind(transect = b$transect[k], section = b$section[k], v)
    })
    d <- rbindlist(out_i)
    if (nrow(d)) { d[, `:=`(id = s$id, date = as.Date(s$date), platform = s$platform, path = s$path, row = s$row, epsg = s$epsg)] }
    d
  }, error = function(e) e)
  if (inherits(res, "error")) return(paste("error:", conditionMessage(res)))
  saveRDS(res, f); sprintf("%d px", nrow(res))
}

todo <- which(!file.exists(file.path(cache, paste0(sc$id, ".rds"))))
if (!is.na(lim)) todo <- head(todo, lim)
cat(sprintf("%d scenes to read (%d cached), %d workers\n", length(todo), nrow(sc) - length(which(!file.exists(file.path(cache, paste0(sc$id, ".rds"))))), cores))
t_start <- Sys.time(); errs <- character(0)
for (ch in split(todo, ceiling(seq_along(todo) / 100))) {   # ~1 min per chunk, well inside a token
  tok <- token()
  st <- unlist(parallel::mclapply(ch, read_scene, tok = tok, mc.cores = cores, mc.preschedule = FALSE))
  bad <- grepl("^error", st); errs <- c(errs, paste(sc$id[ch][bad], st[bad]))
  done <- sum(file.exists(file.path(cache, paste0(sc$id, ".rds"))))
  el <- as.numeric(difftime(Sys.time(), t_start, units = "mins"))
  cat(sprintf("[%s] %d / %d scenes cached; %d errors in this chunk; %.1f min elapsed\n",
              format(Sys.time(), "%H:%M"), done, nrow(sc), sum(bad), el))
}
if (length(errs)) { writeLines(errs, file.path(out, "landsat_errors.txt")); cat(length(errs), "scene errors (landsat_errors.txt); rerun to retry\n") }

## ---- 3. combine ----
fs <- file.path(cache, paste0(sc$id, ".rds")); fs <- fs[file.exists(fs)]
obs <- rbindlist(lapply(fs, readRDS), fill = TRUE)
if (!nrow(obs)) stop("no observations")
for (bd in setdiff(bands, "qa_pixel")) set(obs, j = bd, value = as.integer(obs[[bd]]))
q <- obs$qa_pixel
obs[, `:=`(clear = bitwAnd(q, 64L) > 0, water = bitwAnd(q, 128L) > 0,
           cloud = bitwAnd(q, 8L) > 0 | bitwAnd(q, 2L) > 0, shadow = bitwAnd(q, 16L) > 0, cirrus = bitwAnd(q, 4L) > 0)]
obs[, pixel := sprintf("%d_%.0f_%.0f", epsg, x, y)]

## pixel table: distance to the transect line and position along it, in the pixel's own UTM zone
px <- unique(obs[, .(pixel, epsg, x, y, transect, section)])
px_l <- rbindlist(lapply(split(px, px$epsg), function(p) {
  e <- p$epsg[1]; l <- st_transform(lin, e)
  rbindlist(lapply(split(p, paste(p$transect, p$section)), function(q) {
    ln <- l[l$transect == q$transect[1] & l$section == q$section[1], ]
    pt <- st_as_sf(q, coords = c("x", "y"), crs = e, remove = FALSE)
    q$dist_line_m <- as.numeric(st_distance(pt, ln))[seq_len(nrow(q))]
    q$along_m <- vapply(seq_len(nrow(q)), function(j) {
      g <- st_geometry(ln)[[1]]; cs <- st_coordinates(g)[, 1:2]
      seg <- sqrt(rowSums(diff(cs)^2)); cum <- c(0, cumsum(seg))
      P <- c(q$x[j], q$y[j]); best <- c(Inf, NA)
      for (s in seq_along(seg)) { a <- cs[s, ]; v <- cs[s + 1, ] - a; tt <- max(0, min(1, sum((P - a) * v) / sum(v^2)))
        dd <- sqrt(sum((a + tt * v - P)^2)); if (dd < best[1]) best <- c(dd, cum[s] + tt * seg[s]) }
      best[2] }, 0)
    q }))
}))
px_l$within30 <- px_l$dist_line_m <= 30
fwrite(px_l, file.path(out, "landsat_pixels.csv"))
obs[, c("transect", "section", "x", "y") := NULL]
saveRDS(obs, file.path(out, "landsat_obs.rds"))
cat(sprintf("%d observations of %d pixels from %d scenes; clear %.0f%%\n", nrow(obs), nrow(px_l),
            uniqueN(obs$id), 100 * mean(obs$clear)))
print(px_l[, .(pixels = .N, within30 = sum(within30)), by = .(transect, epsg)][order(transect, epsg)])
