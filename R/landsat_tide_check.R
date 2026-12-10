## Tide at satellite overpass: Landsat and Sentinel-2 scenes against the Cedar Key tide gage, and whether
## images taken around high tide bias the canopy indices at the tidal transects.
##
##   Rscript R/landsat_tide_check.R
## After R/landsat_composites.R, R/sentinel2_check.R (reads s2_obs.rds) and R/landsat_timing.R (Cedar Key
## hourly heights cached in data/raw_gage/noaa_8727520_<year>.csv, MSL datum, local standard time = UTC - 5).
## CFF_TIDE_WINDOW_H: half-width of the high-tide window in hours (default 2); CFF_N_BOOT (999).
##
## Tide at the transects: Cedar Key hourly heights shifted by the lag of the Gopher River 15-min stage behind
## Cedar Key (estimated here by cross-correlation of the de-meaned series, 2008-2018; USGS iv cache
## data/raw_gage/usgs_iv_02323592_00065_<year>.rdb, EST/EDT stamps put on UTC). High waters are the local maxima
## of the hourly series (+-4 h), refined by a parabola through the three hours around each. Per scene (overpass
## time: Landsat STAC datetime; Sentinel-2 the sensing time in the product id): tide height (m above MSL), hours
## from the nearest high water, position within the cycle (h - low) / (high - low) with high and low the extremes
## within +-7 h, and near_high = within CFF_TIDE_WINDOW_H hours of high water. The default 2 h is about the half
## of each cycle when the Lower floodplain is flooded at the wells (7.1 h a day over two tides, R/build_well_15min.R).
## Big Bend river scenes (R/fetch_landsat_rivers.R) carry no time in bb_scenes.csv: their overpass times are read from
## the Planetary Computer STAC records (cached in data/bigbend/bb_scene_times.csv), with an estimate from the same
## platform's scenes in landsat_scenes.csv as the fallback; the Cedar Key tide is a proxy away from the Suwannee.
## Tests:
##  T1 overpass sampling: share of leaf-on scenes near high tide by sensor and period.
##  T2 scene effect: per transect and scene, the median over pixels (within 90 m; Sentinel-2 cells within 90 m)
##     of the observation minus that pixel's leaf-on median of the year; slope on tide height and the
##     near-high minus other difference, 95% interval from a bootstrap of years (scenes resampled within
##     years); upstream riverine transects (CF, LL, FK) are the control (no tide).
##  T3 sensitivity: leaf-on composites without near-high scenes, and the Landsat trends of tests 1, 2 and 4
##     (1996-2017, 1996-2012, 2013-2024, 2017-2024; transect median of pixel Sen slopes within 90 m;
##     Spearman with rkm), the Sentinel-2 2017-2024 trends, and the year-to-year agreement of the two sensors
##     (transect-year medians 2017-2024) with and without the near-high scenes.
## Outputs: data/landsat/scene_tides.csv, data/sentinel2/s2_scene_tides.csv, data/bigbend/bb_scene_tides.csv,
## data/landsat/tide_tests.csv, tide_trends.csv; figure cff_outputs/landsat/fL11_tide.png.
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
source(file.path("R", "palette.R"))   # shared colour-blind-safe palette
source(file.path("R", "landsat_screen.R"))
set.seed(20261214)
win_h <- as.numeric(Sys.getenv("CFF_TIDE_WINDOW_H", "2")); nboot <- as.integer(Sys.getenv("CFF_N_BOOT", "999"))
ld <- file.path("data", "landsat"); sd2 <- file.path("data", "sentinel2"); bd <- file.path("data", "bigbend"); gd <- file.path("data", "raw_gage")
fd <- file.path("cff_outputs", "landsat")
rk <- fread(file.path("data", "light_transects.csv"), colClasses = list(character = "rkm"))[nchar(transect) == 2 & grepl("^[0-9.]+$", rkm), .(transect, rkm = as.numeric(rkm))]
tidal <- rk[rkm < 30, transect]; control <- c("CF", "LL", "FK")

## ---- Cedar Key hourly, Gopher River 15-min, lag ----
ck <- rbindlist(lapply(list.files(gd, "^noaa_8727520_[0-9]{4}\\.csv$", full.names = TRUE), function(f) {
  d <- fread(f, select = 1:2); setnames(d, c("t", "h")); d[, t := as.POSIXct(t, format = "%Y-%m-%d %H:%M", tz = "UTC") + 5 * 3600]; d }))
ck <- unique(ck[is.finite(h) & !is.na(t)], by = "t")[order(t)]
cat(sprintf("Cedar Key hourly heights: %d, %s to %s (UTC)\n", nrow(ck), min(ck$t), max(ck$t)))
gr <- rbindlist(lapply(list.files(gd, "^usgs_iv_02323592_00065_[0-9]{4}\\.rdb$", full.names = TRUE), function(f) {
  d <- fread(f, skip = "agency_cd", sep = "\t", header = TRUE)[-1]; v <- grep("_00065$", names(d), value = TRUE)[1]
  d[, .(t = as.POSIXct(datetime, format = "%Y-%m-%d %H:%M", tz = "UTC") + fifelse(tz_cd == "EDT", 4, 5) * 3600, h = as.numeric(get(v)) * 0.3048)] }))
gr <- unique(gr[is.finite(h) & !is.na(t)], by = "t")[order(t)]
demean <- function(t, h) { dd <- as.Date(t); h - ave(h, dd, FUN = mean) }
ckd <- ck[, .(t, h = demean(t, h))]; grd <- gr[, .(t, h = demean(t, h))]
lags <- seq(-120, 240, 15)
lagcor <- rbindlist(lapply(lags, function(L) { m <- merge(ckd[, .(t = t + L * 60, ck = h)], grd[, .(t, gr = h)], by = "t")
  data.table(lag_min = L, r = cor(m$ck, m$gr), amp_ratio = sd(m$gr) / sd(m$ck), n = nrow(m)) }))
lag_min <- lagcor[which.max(r), lag_min]
cat(sprintf("Gopher River lags Cedar Key by %d min (r %.3f, amplitude ratio %.2f, %d pairs)\n", lag_min,
            lagcor[which.max(r), r], lagcor[which.max(r), amp_ratio], lagcor[which.max(r), n]))

## tide at the transects = Cedar Key shifted by the lag; high waters refined by a parabola
ck[, ts := t + lag_min * 60]
h <- ck$h; n <- length(h); tn <- as.numeric(ck$ts)
pk <- which(sapply(seq_len(n), function(i) { j <- max(1, i - 4):min(n, i + 4); i > 1 && i < n && h[i] == max(h[j]) && diff(range(tn[j])) <= 8 * 3600 + 1 }))
para <- function(i, sgn) { y <- h[(i - 1):(i + 1)]; den <- y[1] - 2 * y[2] + y[3]; dx <- if (abs(den) > 1e-9) 0.5 * (y[1] - y[3]) / den else 0
  dx <- max(-0.5, min(0.5, dx)); list(t = tn[i] + dx * 3600, h = y[2] - 0.25 * (y[1] - y[3]) * dx) }
hw <- rbindlist(lapply(pk, function(i) as.data.table(para(i, 1))))
hw[, year := as.integer(format(as.POSIXct(t, origin = "1970-01-01", tz = "UTC"), "%Y"))]
mhw <- hw[, .(mhw = mean(h)), by = year]
cat(sprintf("high waters found: %d (%.2f a day); mean high water %.2f m above MSL\n", nrow(hw), nrow(hw) / (diff(range(tn)) / 86400), mean(hw$h)))
tide_at <- function(tt) {
  x <- as.numeric(tt)
  hh <- approx(tn, h, x, rule = 1)$y
  gap <- approx(tn, c(diff(tn), NA), x, method = "constant", rule = 1)$y   # hour gaps only
  hh[is.na(gap) | gap > 3 * 3600] <- NA
  k <- findInterval(x, hw$t); k1 <- pmax(1, k); k2 <- pmin(nrow(hw), k + 1)
  dt <- ifelse(abs(x - hw$t[k1]) <= abs(hw$t[k2] - x), x - hw$t[k1], x - hw$t[k2]) / 3600
  rel <- sapply(seq_along(x), function(i) { if (is.na(hh[i])) return(NA_real_)
    j <- which(tn >= x[i] - 7 * 3600 & tn <= x[i] + 7 * 3600); if (length(j) < 10) return(NA_real_)
    (hh[i] - min(h[j])) / (max(h[j]) - min(h[j])) })
  yr <- as.integer(format(tt, "%Y"))
  data.table(tide_m = hh, h_from_high = dt, cycle_pos = rel, above_mhw = hh > mhw$mhw[match(yr, mhw$year)],
             near_high = !is.na(hh) & abs(dt) <= win_h)
}

## ---- scene tables ----
ls_sc <- fread(file.path(ld, "landsat_scenes.csv"))[, .(id, datetime = if (inherits(datetime, "POSIXct")) as.POSIXct(datetime, tz = "UTC") else as.POSIXct(sub("Z$", "", datetime), format = "%Y-%m-%dT%H:%M:%OS", tz = "UTC"),
                                                        date = as.Date(date), platform, path, row)]
ls_sc <- cbind(ls_sc, tide_at(ls_sc$datetime)); fwrite(ls_sc, file.path(ld, "scene_tides.csv"))
s2_sc <- unique(readRDS(file.path(sd2, "s2_obs.rds"))[, .(id, date)])
s2_sc[, datetime := as.POSIXct(sub("^S2[ABC]_MSIL2A_([0-9]{8}T[0-9]{6}).*", "\\1", id), format = "%Y%m%dT%H%M%S", tz = "UTC")]
s2_sc <- cbind(s2_sc, tide_at(s2_sc$datetime)); fwrite(s2_sc, file.path(sd2, "s2_scene_tides.csv"))
bb_sc <- fread(file.path(bd, "bb_scenes.csv"))[, .(id, date = as.Date(date), platform, path, row)]
tod <- ls_sc[, .(platform, path, date, sec = as.numeric(datetime) %% 86400)]
d18 <- merge(tod[path == 18], tod[path == 17], by = "platform", allow.cartesian = TRUE)[abs(as.numeric(date.x - date.y)) <= 40, median(sec.x - sec.y)]
bb_sc[, sec := mapply(function(pl, pa, dd) { s <- tod[platform == pl & path == pa]; add <- 0
  if (!nrow(s)) { s <- tod[platform == pl & path == 17]; add <- (pa - 17) * d18 }
  s$sec[which.min(abs(as.numeric(s$date - dd)))] + add }, platform, path, date)]
bb_sc[, datetime := as.POSIXct(as.numeric(as.POSIXct(date)) + sec, origin = "1970-01-01", tz = "UTC")]
## exact overpass times from the Planetary Computer STAC record (cached); the estimate above is the fallback
bt_file <- file.path(bd, "bb_scene_times.csv")
if (!file.exists(bt_file)) try({
  suppressPackageStartupMessages({ library(httr); library(jsonlite) })
  ids <- bb_sc$id; got <- list()
  for (ch in split(ids, ceiling(seq_along(ids) / 200))) {
    r <- RETRY("POST", "https://planetarycomputer.microsoft.com/api/stac/v1/search", encode = "json", times = 5, pause_base = 2, timeout(180),
               body = list(collections = list("landsat-c2-l2"), ids = as.list(ch), limit = 1000))
    stop_for_status(r); d <- fromJSON(content(r, "text", encoding = "UTF-8"), simplifyVector = FALSE)
    got <- c(got, lapply(d$features, function(f) data.table(id = f$id, stac_datetime = f$properties$datetime))) }
  fwrite(rbindlist(got), bt_file) })
if (file.exists(bt_file)) {
  bt <- fread(bt_file, colClasses = list(character = "stac_datetime"))
  bt[, stac_t := as.POSIXct(sub("Z$", "", stac_datetime), format = "%Y-%m-%dT%H:%M:%OS", tz = "UTC")]
  k <- match(bb_sc$id, bt$id); est <- copy(bb_sc$datetime)
  bb_sc[!is.na(k), datetime := bt$stac_t[k[!is.na(k)]]]
  cat(sprintf("river scenes: %d of %d with STAC overpass times; estimate minus STAC median %.1f min (max %.1f)\n", sum(!is.na(k)), nrow(bb_sc),
              median(as.numeric(est - bb_sc$datetime, units = "mins")[!is.na(k)]), max(abs(as.numeric(est - bb_sc$datetime, units = "mins")[!is.na(k)]))))
}
bb_sc <- cbind(bb_sc, tide_at(bb_sc$datetime)); fwrite(bb_sc, file.path(bd, "bb_scene_tides.csv"))
cat(sprintf("path 018 overpass is %.1f min after 017 (same platform, within 40 days)\n", d18 / 60))

res <- list()
## ---- T1 overpass sampling ----
lon <- function(d) d[as.integer(format(date, "%m")) %in% 5:9 & !is.na(tide_m)]
t1 <- rbind(lon(ls_sc)[, .(sensor = platform, scenes = .N, near_high = mean(near_high), above_mhw = mean(above_mhw), tide_med = median(tide_m),
                          utc_med = format(as.POSIXct(median(as.numeric(datetime) %% 86400), origin = "1970-01-01", tz = "UTC"), "%H:%M")), by = platform][, platform := NULL],
            lon(s2_sc)[, .(sensor = "sentinel-2", scenes = .N, near_high = mean(near_high), above_mhw = mean(above_mhw), tide_med = median(tide_m),
                          utc_med = format(as.POSIXct(median(as.numeric(datetime) %% 86400), origin = "1970-01-01", tz = "UTC"), "%H:%M"))])
cat("\nT1 leaf-on scenes near high tide (within", win_h, "h):\n"); print(t1, digits = 2)
yrs_hi <- lon(ls_sc)[path == 17 & row == 40, .(scenes = .N, near_high = sum(near_high)), by = .(year = as.integer(format(date, "%Y")))]
res$t1 <- t1[, .(test = "T1", what = paste(sensor, "leaf-on scenes near high"), n = scenes, estimate = near_high, lo = NA, hi = NA, p = NA,
                 extra = sprintf("above MHW %.2f; median tide %.2f m; median overpass %s UTC", above_mhw, tide_med, utc_med))]

## ---- Landsat observations (same screening and calibration as R/landsat_composites.R) ----
obs <- readRDS(file.path(ld, "landsat_obs.rds")); px <- fread(file.path(ld, "landsat_pixels.csv"))
scr <- landsat_screened(obs, px); obs <- landsat_xcal(scr$obs)$obs; px <- scr$px
obs <- merge(obs[epsg == 32617 & month %in% 5:9, .(pixel, id, year, ndmi, evi)], px[, .(pixel, transect, dist_line_m)], by = "pixel")
obs <- merge(obs, ls_sc[, .(id, tide_m, near_high, h_from_high)], by = "id")
rm(scr); invisible(gc())
s2 <- readRDS(file.path(sd2, "s2_obs.rds")); s2c <- fread(file.path(sd2, "s2_cells.csv"))
s2[, off := fifelse(as.numeric(baseline) >= 4, 1000, 0)]
for (b in c("B02", "B04", "B08", "B8A", "B11")) set(s2, j = b, value = (s2[[b]] - s2$off) / 1e4)
s2 <- s2[SCL %in% 4:6 & B02 <= 0.10 & B02 > 0 & as.integer(format(date, "%m")) %in% 5:9]
s2[, `:=`(ndmi = (B8A - B11) / (B8A + B11), evi = 2.5 * (B08 - B04) / (B08 + 6 * B04 - 7.5 * B02 + 1), year = as.integer(format(date, "%Y")))]
s2 <- merge(s2[, .(cell, transect, id, year, ndmi, evi)], s2c[, .(cell, transect, dist_line_m)], by = c("cell", "transect"))
s2 <- merge(s2, s2_sc[, .(id, tide_m, near_high, h_from_high)], by = "id")
setnames(s2, "cell", "pixel")

## ---- T2 scene effect ----
scene_anom <- function(d, minfrac = 0.5) {
  d <- copy(d)[, `:=`(a_ndmi = ndmi - median(ndmi), a_evi = evi - median(evi)), by = .(pixel, year)]
  npx <- d[, .(np = uniqueN(pixel)), by = transect]
  s <- d[, .(n = .N, a_ndmi = median(a_ndmi), a_evi = median(a_evi), tide_m = tide_m[1], near_high = near_high[1]), by = .(transect, id, year)]
  s <- merge(s, npx, by = "transect")[n >= minfrac * np]
  s[!is.na(tide_m)]
}
boot_eff <- function(s, v) {
  f <- function(z) c(slope = unname(coef(lm(z[[v]] ~ z$tide_m))[2]),
                     diff = if (any(z$near_high) && any(!z$near_high)) mean(z[[v]][z$near_high], na.rm = TRUE) - mean(z[[v]][!z$near_high], na.rm = TRUE) else NA_real_)
  est <- f(s); yy <- split(seq_len(nrow(s)), s$year)
  bt <- replicate(nboot, { k <- unlist(lapply(sample(yy, length(yy), TRUE), function(ii) ii[sample.int(length(ii), length(ii), TRUE)])); f(s[k]) })
  data.table(stat = names(est), estimate = est, lo = apply(bt, 1, quantile, .025, na.rm = TRUE), hi = apply(bt, 1, quantile, .975, na.rm = TRUE),
             p = apply(bt, 1, function(b) min(1, 2 * min(mean(b <= 0, na.rm = TRUE), mean(b >= 0, na.rm = TRUE)))))
}
sa <- list(landsat = scene_anom(obs[dist_line_m <= 90]), sentinel2 = scene_anom(s2[dist_line_m <= 90]))
t2 <- rbindlist(lapply(names(sa), function(sn) rbindlist(lapply(c(rk$transect, "tidal", "control"), function(tt) {
  s <- if (tt == "tidal") sa[[sn]][transect %in% tidal] else if (tt == "control") sa[[sn]][transect %in% control] else sa[[sn]][transect == tt]
  if (nrow(s) < 20 || sum(s$near_high) < 3) return(NULL)
  rbindlist(lapply(c("a_ndmi", "a_evi"), function(v) boot_eff(s, v)[, `:=`(sensor = sn, transect = tt, index = sub("a_", "", v), scenes = nrow(s), near = sum(s$near_high))]))
}))))
## tidal minus riverine control: same years resampled for both groups, so anything shared by every transect
## (season, sea level and phenology both peaking in late summer, atmosphere) cancels
boot_dd <- function(s, v) {
  f <- function(z) { a <- z[grp == "tidal"]; b <- z[grp == "control"]
    c(slope = unname(coef(lm(a[[v]] ~ a$tide_m))[2] - coef(lm(b[[v]] ~ b$tide_m))[2]),
      diff = (mean(a[[v]][a$near_high], na.rm = TRUE) - mean(a[[v]][!a$near_high], na.rm = TRUE)) -
             (mean(b[[v]][b$near_high], na.rm = TRUE) - mean(b[[v]][!b$near_high], na.rm = TRUE))) }
  est <- f(s); yy <- split(seq_len(nrow(s)), s$year)
  bt <- replicate(nboot, { k <- unlist(lapply(sample(yy, length(yy), TRUE), function(ii) ii[sample.int(length(ii), length(ii), TRUE)])); f(s[k]) })
  data.table(stat = names(est), estimate = est, lo = apply(bt, 1, quantile, .025, na.rm = TRUE), hi = apply(bt, 1, quantile, .975, na.rm = TRUE),
             p = apply(bt, 1, function(b) min(1, 2 * min(mean(b <= 0, na.rm = TRUE), mean(b >= 0, na.rm = TRUE)))))
}
t2d <- rbindlist(lapply(names(sa), function(sn) { s <- sa[[sn]][transect %in% c(tidal, control)][, grp := fifelse(transect %in% control, "control", "tidal")]
  rbindlist(lapply(c("a_ndmi", "a_evi"), function(v) boot_dd(s, v)[, `:=`(sensor = sn, transect = "tidal_minus_control", index = sub("a_", "", v),
                                                                          scenes = nrow(s), near = sum(s$near_high))])) }))
t2 <- rbind(t2, t2d)
cat("\nT2 scene anomaly vs tide (slope per m of tide; diff = near-high minus other scenes):\n"); options(width = 200)
print(dcast(t2, sensor + transect + index + scenes + near ~ stat, value.var = c("estimate", "p")), digits = 2)
res$t2 <- t2[, .(test = "T2", what = paste(sensor, transect, index, stat), n = scenes, estimate, lo, hi, p, extra = paste("near-high scenes", near))]

## ---- T3 sensitivity: composites with and without near-high scenes ----
sen <- function(t, y) { ok <- is.finite(y); t <- t[ok]; y <- y[ok]; if (length(t) < 5) return(NA_real_)
  k <- combn(length(t), 2); 10 * median((y[k[2, ]] - y[k[1, ]]) / (t[k[2, ]] - t[k[1, ]])) }
comp <- function(d, drop) { d <- if (drop) d[near_high == FALSE] else d
  d[, .(ndmi = median(ndmi), evi = median(evi)), by = .(pixel, transect, year)] }
periods <- list(`1996-2017` = 1996:2017, `1996-2012` = 1996:2012, `2013-2024` = 2013:2024, `2017-2024` = 2017:2024)
trends <- rbindlist(lapply(c(FALSE, TRUE), function(drop) {
  rbindlist(list(
    rbindlist(lapply(names(periods), function(pn) comp(obs[dist_line_m <= 90 & year %in% periods[[pn]]], drop)[, .(ndmi = sen(year, ndmi), evi = sen(year, evi)), by = .(pixel, transect)][
      , .(ndmi = median(ndmi, na.rm = TRUE), evi = median(evi, na.rm = TRUE), pixels = .N), by = transect][, `:=`(sensor = "landsat", period = pn)])),
    comp(s2[dist_line_m <= 90 & year %in% 2017:2024], drop)[, .(ndmi = sen(year, ndmi), evi = sen(year, evi)), by = .(pixel, transect)][
      , .(ndmi = median(ndmi, na.rm = TRUE), evi = median(evi, na.rm = TRUE), pixels = .N), by = transect][, `:=`(sensor = "sentinel2", period = "2017-2024")]
  ))[, scenes := if (drop) "without near-high" else "all"] }))
trends <- merge(trends, rk, by = "transect"); fwrite(trends, file.path(ld, "tide_trends.csv"))
grad <- trends[, .(rho_ndmi = cor(ndmi, rkm, method = "spearman"), p_ndmi = cor.test(ndmi, rkm, method = "spearman", exact = FALSE)$p.value,
                   rho_evi = cor(evi, rkm, method = "spearman"), p_evi = cor.test(evi, rkm, method = "spearman", exact = FALSE)$p.value, n = .N), by = .(sensor, period, scenes)]
cat("\nT3 Spearman of transect trend with rkm (positive = more decline toward the mouth):\n"); print(grad, digits = 2)
res$t3 <- rbind(grad[, .(test = "T3", what = paste(sensor, period, scenes, "ndmi trend vs rkm"), n, estimate = rho_ndmi, lo = NA, hi = NA, p = p_ndmi, extra = NA)],
                grad[, .(test = "T3", what = paste(sensor, period, scenes, "evi trend vs rkm"), n, estimate = rho_evi, lo = NA, hi = NA, p = p_evi, extra = NA)])
## the two sensors year to year (transect-year median of pixel composites, 2017-2024)
agree <- rbindlist(lapply(c(FALSE, TRUE), function(drop) {
  a <- comp(obs[dist_line_m <= 90 & year %in% 2017:2024], drop)[, .(ls = median(ndmi)), by = .(transect, year)]
  b <- comp(s2[dist_line_m <= 90 & year %in% 2017:2024], drop)[, .(s2 = median(ndmi)), by = .(transect, year)]
  merge(a, b, by = c("transect", "year"))[, .(r = if (.N >= 5) cor(ls, s2) else NA_real_, years = .N), by = transect][, scenes := if (drop) "without near-high" else "all"] }))
agree <- merge(agree, rk, by = "transect")[order(-rkm)]
cat("\nT3 Landsat vs Sentinel-2 transect-year NDMI correlation 2017-2024:\n"); print(dcast(agree, transect + rkm ~ scenes, value.var = "r")[order(-rkm)], digits = 2)
res$t3a <- agree[, .(test = "T3", what = paste("sensor agreement", transect, scenes), n = years, estimate = r, lo = NA, hi = NA, p = NA, extra = NA)]
res$t3b <- agree[, .(test = "T3", what = paste("sensor agreement, tidal transects mean r,", scenes[1]), n = .N, estimate = mean(r[transect %in% tidal], na.rm = TRUE), lo = NA, hi = NA, p = NA, extra = NA), by = scenes][, scenes := NULL]
## is the gain larger than dropping the same share of scenes at random? (scenes dropped by date, so a
## Landsat and a Sentinel-2 scene of the same day are treated independently, as the tide flag treats them)
ndrop <- as.integer(Sys.getenv("CFF_TIDE_NDROP", "199"))
agree_r <- function(o, s) {
  a <- o[, .(ndmi = median(ndmi)), by = .(pixel, transect, year)][, .(ls = median(ndmi)), by = .(transect, year)]
  b <- s[, .(ndmi = median(ndmi)), by = .(pixel, transect, year)][, .(s2 = median(ndmi)), by = .(transect, year)]
  m <- merge(a, b, by = c("transect", "year"))[transect %in% tidal, .(r = if (.N >= 5) cor(ls, s2) else NA_real_), by = transect]
  mean(m$r, na.rm = TRUE) }
o24 <- obs[dist_line_m <= 90 & year %in% 2017:2024]; s24 <- s2[dist_line_m <= 90 & year %in% 2017:2024]
fl <- unique(o24[, .(id, near_high)]); fs <- unique(s24[, .(id, near_high)])
obs_gain <- agree_r(o24[near_high == FALSE], s24[near_high == FALSE]) - agree_r(o24, s24)
null_gain <- replicate(ndrop, { kl <- sample(fl$id, sum(fl$near_high)); ks <- sample(fs$id, sum(fs$near_high))
  agree_r(o24[!id %in% kl], s24[!id %in% ks]) - agree_r(o24, s24) })
p_gain <- (sum(null_gain >= obs_gain) + 1) / (ndrop + 1)
cat(sprintf("\nT3 tidal sensor agreement gain from dropping near-high scenes %+.2f; random drops of the same number median %+.2f (95%% %+.2f to %+.2f), p %.3f\n",
            obs_gain, median(null_gain), quantile(null_gain, .025), quantile(null_gain, .975), p_gain))
res$t3c <- data.table(test = "T3", what = "sensor agreement gain, tidal transects, near-high dropped vs random drops", n = ndrop, estimate = obs_gain,
                      lo = quantile(null_gain, .025), hi = quantile(null_gain, .975), p = p_gain, extra = sprintf("random-drop median %.3f", median(null_gain)))
out <- rbindlist(res, fill = TRUE); out[, `:=`(lag_min = lag_min, window_h = win_h)]
fwrite(out, file.path(ld, "tide_tests.csv"))

## ---- figure ----
fa <- rbind(lon(ls_sc)[, .(sensor = sub("landsat-", "Landsat ", platform), h_from_high)], lon(s2_sc)[, .(sensor = "Sentinel-2", h_from_high)])
ga <- ggplot(fa, aes(h_from_high)) + annotate("rect", xmin = -win_h, xmax = win_h, ymin = -Inf, ymax = Inf, fill = CFF_SEQ[[1]], alpha = 0.7) +
  geom_histogram(binwidth = 0.5, boundary = 0, fill = "grey45") + facet_wrap(~ sensor, nrow = 1, scales = "free_y") +
  labs(x = "Hours from high water at overpass (Cedar Key, shifted to Gopher River)", y = "Leaf-on scenes", title = "a  Tide phase at overpass (shaded: near high)") + theme_classic(9)
sb <- rbindlist(lapply(names(sa), function(sn) sa[[sn]][, sensor := sn]))[transect %in% c(tidal, control)]
sb[, grp := fifelse(transect %in% control, "Riverine control (CF, LL, FK)", "Tidal (rkm < 30)")]
gb <- ggplot(sb, aes(tide_m, a_ndmi)) + geom_hline(yintercept = 0, colour = "grey60") + geom_point(aes(colour = near_high), size = 0.5, alpha = 0.5) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black", linewidth = 0.6) + facet_grid(sensor ~ grp) +
  scale_colour_manual(values = c(`FALSE` = "grey55", `TRUE` = CFF_CAT[["blue"]]), name = "Near high") + coord_cartesian(ylim = c(-0.15, 0.15)) +
  labs(x = "Tide at overpass (m above MSL)", y = "Scene NDMI minus the pixel's annual median", title = "b  Scene anomaly vs tide") + theme_classic(9)
gc <- ggplot(dcast(trends[sensor == "landsat"], transect + rkm + period ~ scenes, value.var = "ndmi"), aes(rkm)) +
  geom_hline(yintercept = 0, colour = "grey60") + geom_segment(aes(xend = rkm, y = all, yend = `without near-high`), colour = "grey50") +
  geom_point(aes(y = all), colour = "grey30", size = 1.6) + geom_point(aes(y = `without near-high`), colour = CFF_CAT[["blue"]], size = 1.6) + facet_wrap(~ period, nrow = 1) +
  labs(x = "River km", y = "Landsat NDMI trend (per decade)", title = "c  Trends with all scenes (grey) and without near-high scenes (blue)") + theme_classic(9)
ggsave(file.path(fd, "fL11_tide.png"), ga / gb / gc + plot_layout(heights = c(1, 1.6, 1)), width = 11, height = 11, dpi = 200)
cat("wrote", file.path(fd, "fL11_tide.png"), "\n")
