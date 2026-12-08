## =============================================================================
##  TROPICAL CYCLONES NEAR THE STUDY AREA (HURDAT2)
## -----------------------------------------------------------------------------
##  Storm pulse events for Stage 2d. NOAA's Historical Hurricane Tracks tool
##  (coast.noaa.gov/hurricanes) selects storms whose track passes within a search
##  distance of a place; this does the same from the NHC Atlantic best-track
##  file (HURDAT2, 6-hourly fixes plus landfall and other special points), for
##  distance filters of 50, 100, 150 and 200 statute miles around the FULL study
##  boundary: the convex hull of all 169 Light/Lewis transect markers (12
##  transects, CF at rkm ~110 to DM at the mouth; data/light_transect_markers.csv).
##  NAD27 vs WGS84 (~30 m) is ignored at these scales.
##
##  Tracks are interpolated linearly in latitude and longitude at 15-minute
##  steps between fixes, so a storm that crosses a buffer between fixes is
##  caught. Distance is great-circle (haversine, R = 3958.8 mi) to the hull
##  boundary, 0 inside it.
##
##  Per storm within 200 mi: closest approach (distance, time, wind, pressure,
##  Saffir-Simpson category and status there), the strongest wind and category
##  while within each buffer, first and last time within 200 mi, the buffer
##  class (smallest filter it passes), and the largest Cedar Key daily high and
##  Wilcox discharge from the day before entry to two days after exit (where
##  gage_daily.csv / wilcox_q_long.csv cover it).
##
##  Inputs: HURDAT2 from www.nhc.noaa.gov (cached in data/raw_storms/;
##          CFF_HURDAT2_FILE names the file), data/light_transect_markers.csv,
##          data/gage_daily.csv, data/wilcox_q_long.csv (optional)
##  Output: data/storm_events.csv; data/storm_tracks.csv (best-track fixes of
##          those storms: time, status, position, wind, pressure, category)
##  Run from the project root:  Rscript R/build_storm_events.R
## =============================================================================

hurdat_file <- Sys.getenv("CFF_HURDAT2_FILE", "hurdat2-1851-2025-092326.txt")
buffers_mi  <- c(50, 100, 150, 200)
raw_dir <- file.path("data", "raw_storms"); dir.create(raw_dir, showWarnings = FALSE, recursive = TRUE)
path <- file.path(raw_dir, hurdat_file)
if (!file.exists(path) || file.size(path) < 1e6)
  download.file(paste0("https://www.nhc.noaa.gov/data/hurdat/", hurdat_file), path, quiet = TRUE, method = "libcurl")

## ---- parse HURDAT2 ----------------------------------------------------------------
L <- readLines(path, warn = FALSE)
hdr <- grepl("^AL[0-9]{6},", L)
id <- cumsum(hdr)
H <- do.call(rbind, strsplit(L[hdr], ",\\s*"))
storms <- data.frame(k = seq_len(nrow(H)), storm_id = trimws(H[, 1]), name = trimws(H[, 2]))
F <- strsplit(L[!hdr], ",\\s*")
F <- as.data.frame(do.call(rbind, lapply(F, `[`, 1:8)), stringsAsFactors = FALSE)
names(F) <- c("ymd", "hm", "rec", "status", "lat", "lon", "wind_kt", "pres_mb")
F$k <- id[!hdr]
ll <- function(x) { v <- as.numeric(substr(x, 1, nchar(x) - 1)); h <- substr(x, nchar(x), nchar(x)); ifelse(h %in% c("S", "W"), -v, v) }
F$lat <- ll(F$lat); F$lon <- ll(F$lon)
F$time <- as.POSIXct(paste(F$ymd, sprintf("%04d", as.integer(F$hm))), format = "%Y%m%d %H%M", tz = "UTC")
F$wind_kt <- as.numeric(F$wind_kt); F$pres_mb <- as.numeric(F$pres_mb)
F$wind_kt[F$wind_kt < 0] <- NA; F$pres_mb[F$pres_mb < 0] <- NA
F <- F[order(F$k, F$time), ]

## ---- study boundary ---------------------------------------------------------------
mk <- read.csv(file.path("data", "light_transect_markers.csv"))
hull <- mk[chull(mk$lon_nad27, mk$lat_nad27), c("lon_nad27", "lat_nad27")]
hull <- rbind(hull, hull[1, ])
## densify edges to ~50 m so point-to-boundary distance is a minimum over points
dense <- do.call(rbind, lapply(seq_len(nrow(hull) - 1), function(i) {
  n <- 200; t <- seq(0, 1, length.out = n)
  data.frame(lon = hull$lon_nad27[i] + t * diff(hull$lon_nad27[i:(i + 1)]),
             lat = hull$lat_nad27[i] + t * diff(hull$lat_nad27[i:(i + 1)]))
}))
R_mi <- 3958.8
hav <- function(lat1, lon1, lat2, lon2) {
  p <- pi / 180; a <- sin((lat2 - lat1) * p / 2)^2 + cos(lat1 * p) * cos(lat2 * p) * sin((lon2 - lon1) * p / 2)^2
  2 * R_mi * asin(pmin(1, sqrt(a)))
}
inside <- function(x, y, px = hull$lon_nad27, py = hull$lat_nad27) {     # ray casting
  n <- length(px) - 1; ins <- logical(length(x))
  for (i in seq_len(n)) {
    j <- i + 1
    cr <- ((py[i] > y) != (py[j] > y)) & (x < (px[j] - px[i]) * (y - py[i]) / (py[j] - py[i]) + px[i])
    ins <- xor(ins, cr)
  }
  ins
}
dist_to_area <- function(lat, lon) {
  d <- vapply(seq_along(lat), function(i) min(hav(lat[i], lon[i], dense$lat, dense$lon)), 0)
  d[inside(lon, lat)] <- 0
  d
}
ctr <- c(lat = mean(mk$lat_nad27), lon = mean(mk$lon_nad27))
diag_mi <- max(hav(min(mk$lat_nad27), min(mk$lon_nad27), max(mk$lat_nad27), max(mk$lon_nad27)))

## ---- per storm --------------------------------------------------------------------
cat_ss <- function(kt) cut(kt, c(-Inf, 33, 63, 82, 95, 112, 136, Inf), right = TRUE,
                           labels = c("TD", "TS", "Cat1", "Cat2", "Cat3", "Cat4", "Cat5"))
## pre-screen on fixes: any fix within 200 mi + hull size + one 6-h step (<= ~250 mi)
F$d_ctr <- hav(F$lat, F$lon, ctr[["lat"]], ctr[["lon"]])
cand <- unique(F$k[F$d_ctr < max(buffers_mi) + diag_mi + 250])
g  <- if (file.exists(file.path("data", "gage_daily.csv"))) read.csv(file.path("data", "gage_daily.csv")) else NULL
ql <- if (file.exists(file.path("data", "wilcox_q_long.csv"))) read.csv(file.path("data", "wilcox_q_long.csv")) else NULL
if (!is.null(g)) g$date <- as.Date(g$date)
if (!is.null(ql)) ql$date <- as.Date(ql$date)

ev <- do.call(rbind, lapply(cand, function(k) {
  f <- F[F$k == k, ]
  if (nrow(f) < 2) { tt <- f$time; la <- f$lat; lo <- f$lon; wi <- f$wind_kt; pr <- f$pres_mb; st <- f$status }
  else {
    tt <- seq(min(f$time), max(f$time), by = 900)
    num <- as.numeric(f$time)
    la <- approx(num, f$lat, as.numeric(tt))$y; lo <- approx(num, f$lon, as.numeric(tt))$y
    ip <- function(v) if (sum(!is.na(v)) >= 2) approx(num, v, as.numeric(tt), rule = 2)$y else rep(NA_real_, length(tt))
    wi <- ip(f$wind_kt); pr <- ip(f$pres_mb)
    st <- f$status[findInterval(as.numeric(tt), num)]
  }
  near <- hav(la, lo, ctr[["lat"]], ctr[["lon"]]) < max(buffers_mi) + diag_mi
  if (!any(near)) return(NULL)
  d <- rep(Inf, length(tt)); d[near] <- dist_to_area(la[near], lo[near])
  if (min(d) > max(buffers_mi)) return(NULL)
  j <- which.min(d); w200 <- d <= max(buffers_mi)
  out <- data.frame(storm_id = storms$storm_id[k], name = storms$name[k], year = as.integer(format(tt[j], "%Y")),
                    closest_mi = round(d[j], 1), closest_time_utc = format(tt[j], "%Y-%m-%d %H:%M"),
                    closest_status = st[j], closest_wind_kt = round(wi[j]), closest_pres_mb = round(pr[j]),
                    closest_category = as.character(cat_ss(wi[j])),
                    buffer_mi = min(buffers_mi[buffers_mi >= d[j]]),
                    first_within_200_utc = format(min(tt[w200]), "%Y-%m-%d %H:%M"),
                    last_within_200_utc = format(max(tt[w200]), "%Y-%m-%d %H:%M"),
                    landfall_or_inside = any(d == 0))
  for (b in buffers_mi) {
    wb <- d <= b
    out[[paste0("max_wind_kt_within_", b)]] <- if (any(wb)) round(suppressWarnings(max(wi[wb], na.rm = TRUE))) else NA
    out[[paste0("max_category_within_", b)]] <- if (any(wb) && any(!is.na(wi[wb]))) as.character(cat_ss(max(wi[wb], na.rm = TRUE))) else NA
  }
  d0 <- as.Date(min(tt[w200])) - 1; d1 <- as.Date(max(tt[w200])) + 2
  out$cedar_key_max_hi_cm <- if (!is.null(g) && any(k2 <- g$date >= d0 & g$date <= d1 & !is.na(g$sl_hi_cm)))
    max(g$sl_hi_cm[k2]) else NA
  out$wilcox_max_Q_cms <- if (!is.null(ql) && any(k3 <- ql$date >= d0 & ql$date <= d1 + 12))   # river crest lags
    round(max(ql$Q_cms[k3])) else NA
  out
}))
ev <- ev[order(ev$closest_time_utc), ]
write.csv(ev, file.path("data", "storm_events.csv"), row.names = FALSE)
## best-track fixes of those storms, for mapping
trk <- F[F$k %in% match(ev$storm_id, storms$storm_id), c("k", "time", "rec", "status", "lat", "lon", "wind_kt", "pres_mb")]
trk <- data.frame(storm_id = storms$storm_id[trk$k], name = storms$name[trk$k], time_utc = format(trk$time, "%Y-%m-%d %H:%M"),
                  trk[, c("rec", "status", "lat", "lon", "wind_kt", "pres_mb")], category = as.character(cat_ss(trk$wind_kt)))
write.csv(trk, file.path("data", "storm_tracks.csv"), row.names = FALSE)

cat(sprintf("HURDAT2 %s: %d storms; study boundary = hull of %d markers (%d vertices, %.0f mi across)\n",
            hurdat_file, nrow(storms), nrow(mk), nrow(hull) - 1, diag_mi))
cat("Storms by distance filter (smallest passed), all years:\n"); print(table(factor(ev$buffer_mi, buffers_mi)))
s <- ev[ev$year >= 1990, ]
cat("\nStorms within 200 mi, 1990 on:\n")
print(s[, c("name", "closest_time_utc", "closest_mi", "closest_category", "max_category_within_100", "buffer_mi",
            "cedar_key_max_hi_cm", "wilcox_max_Q_cms")], row.names = FALSE)
cat("\nWrote data/storm_events.csv, data/storm_tracks.csv\n")
