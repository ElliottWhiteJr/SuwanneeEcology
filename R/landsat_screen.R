## Shared screening, cross-sensor calibration and indices for the Landsat observations
## (sourced by R/landsat_composites.R, R/rs_ground_link.R and R/rs_maps.R).
##
## landsat_screened(obs, px) takes landsat_obs.rds and landsat_pixels.csv and returns
## list(obs, px, counts):
##   - one observation per pixel and scene; KN/KI shared pixels given to the nearer line
##   - QA clear and not water, cloud, dilated cloud, shadow or cirrus; all six reflectances
##     in 0-1; blue <= CFF_LS_MAXBLUE (default 0.10; haze and cloud edges the QA word misses)
##   - with CFF_LS_XCAL=roy, OLI (Landsat 8/9) put on the ETM+ scale with the Roy et al. (2016)
##     OLS coefficients (LandTrendr harmonisation); otherwise native reflectance
##   - NDVI, NDMI, NBR, EVI (MODIS form) and tasseled-cap wetness (Crist 1985)
##   - year, month, day of year
## landsat_xcal(obs) then applies the cross-sensor calibration (CFF_LS_XCAL):
##   "local" (default): Landsat 7 dropped after CFF_LS_L7_END (default 2016; orbital drift to
##     earlier overpasses, Landsat 8 minus 7 EVI +0.010 in 2013-16 but +0.042 in 2017-23), and
##     every index put on the Landsat 7 scale with additive offsets estimated on these pixels:
##     median of same-pixel, same-year leaf-on (May-Sep) median differences, Landsat 5 vs 7
##     1999-2011, 8 vs 7 2013-2016, 9 vs 8 2021-2024 (chained). The Roy coefficients
##     over-correct NDMI on these forests (Landsat 8 minus 7, 2013-16: -0.030 harmonised,
##     +0.015 native), which is why they are not the default.
##   "roy": the Roy harmonisation alone (no offsets, Landsat 7 kept); "none": native, no offsets.
## Pass the whole 90 m sample so every script gets the same offsets.
suppressPackageStartupMessages(library(data.table))

ls_indices <- c("ndvi", "ndmi", "nbr", "evi", "tcw")

landsat_screened <- function(obs, px) {
  maxblue <- as.numeric(Sys.getenv("CFF_LS_MAXBLUE", "0.10"))
  harm <- Sys.getenv("CFF_LS_XCAL", "local") == "roy"
  ## KN and KI lie side by side (rkm 31.2): 63 pixels are within 90 m of both lines and were read
  ## once per transect window. Keep one observation per pixel and scene, and give each shared
  ## pixel to the nearer line.
  obs <- unique(obs, by = c("pixel", "id"))
  px <- copy(px); setorder(px, pixel, dist_line_m); px <- px[!duplicated(pixel)]
  n0 <- nrow(obs)
  sr <- c("blue", "green", "red", "nir08", "swir16", "swir22")
  for (b in sr) set(obs, j = b, value = obs[[b]] * 2.75e-5 - 0.2)
  obs <- obs[clear & !water & !cloud & !shadow & !cirrus & bitwAnd(qa_pixel, 2L) == 0L]
  n1 <- nrow(obs)
  ok <- Reduce(`&`, lapply(sr, function(b) obs[[b]] > 0 & obs[[b]] < 1)) & obs$blue <= maxblue
  obs <- obs[ok]
  if (harm) {
    slope <- c(blue = 0.8850, green = 0.9317, red = 0.9372, nir08 = 0.8339, swir16 = 0.8639, swir22 = 0.9165)
    itcp <- c(blue = 0.0183, green = 0.0123, red = 0.0123, nir08 = 0.0448, swir16 = 0.0306, swir22 = 0.0116)
    oli <- obs$platform %in% c("landsat-8", "landsat-9")
    for (b in sr) set(obs, i = which(oli), j = b, value = itcp[[b]] + slope[[b]] * obs[[b]][oli])
  }
  obs[, `:=`(ndvi = (nir08 - red) / (nir08 + red), ndmi = (nir08 - swir16) / (nir08 + swir16),
             nbr = (nir08 - swir22) / (nir08 + swir22),
             evi = 2.5 * (nir08 - red) / (nir08 + 6 * red - 7.5 * blue + 1),
             tcw = 0.0315 * blue + 0.2021 * green + 0.3102 * red + 0.1594 * nir08 - 0.6806 * swir16 - 0.6109 * swir22)]
  obs[, `:=`(month = as.integer(format(date, "%m")), year = as.integer(format(date, "%Y")),
             doy = as.integer(format(date, "%j")))]
  list(obs = obs, px = px, counts = c(read = n0, qa_clear = n1, kept = nrow(obs), maxblue = maxblue))
}

landsat_xcal <- function(obs, indices = ls_indices, on_m = 5:9) {
  mode <- Sys.getenv("CFF_LS_XCAL", "local")
  stopifnot(mode %in% c("local", "roy", "none"))
  l7_end <- as.integer(Sys.getenv("CFF_LS_L7_END", if (mode == "local") "2016" else "2100"))
  obs <- obs[!(platform == "landsat-7" & year > l7_end)]
  sensor_diff <- function(a, b, yrs, v) {
    m <- obs[platform %in% c(a, b) & year %in% yrs & month %in% on_m, .(y = median(get(v))), by = .(pixel, year, platform)]
    if (!nrow(m)) return(list(diff = NA_real_, n = 0L))
    w <- dcast(m, pixel + year ~ platform, value.var = "y")
    if (!all(c(a, b) %in% names(w))) return(list(diff = NA_real_, n = 0L))
    d <- w[[b]] - w[[a]]
    list(diff = median(d, na.rm = TRUE), n = sum(!is.na(d)))
  }
  xc <- rbindlist(lapply(indices, function(v) {
    d57 <- sensor_diff("landsat-5", "landsat-7", 1999:2011, v)
    d78 <- sensor_diff("landsat-7", "landsat-8", 2013:min(2016, l7_end), v)
    d89 <- sensor_diff("landsat-8", "landsat-9", 2021:2024, v)
    data.table(index = v, platform = c("landsat-5", "landsat-7", "landsat-8", "landsat-9"),
               diff_vs_previous = c(NA, d57$diff, d78$diff, d89$diff), pairs = c(NA, d57$n, d78$n, d89$n),
               offset = c(d57$diff, 0, -d78$diff, -d78$diff - d89$diff))   # added to put each sensor on Landsat 7
  }))
  xc[, mode := mode]; xc[, l7_end := l7_end]
  if (mode != "local") xc[, offset := 0]
  for (v in indices) {
    o <- xc[index == v]
    set(obs, j = v, value = obs[[v]] + fifelse(is.na(o$offset[match(obs$platform, o$platform)]), 0, o$offset[match(obs$platform, o$platform)]))
  }
  list(obs = obs, offsets = xc)
}
