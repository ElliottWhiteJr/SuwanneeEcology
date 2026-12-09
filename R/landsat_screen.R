## Shared screening, harmonisation and indices for the Landsat observations
## (sourced by R/landsat_composites.R and R/rs_ground_link.R).
##
## landsat_screened(obs, px) takes landsat_obs.rds and landsat_pixels.csv and returns
## list(obs, px, counts):
##   - one observation per pixel and scene; KN/KI shared pixels given to the nearer line
##   - QA clear and not water, cloud, dilated cloud, shadow or cirrus; all six reflectances
##     in 0-1; blue <= CFF_LS_MAXBLUE (default 0.10; haze and cloud edges the QA word misses)
##   - OLI (Landsat 8/9) put on the ETM+ scale with Roy et al. (2016) OLS coefficients
##     (LandTrendr harmonisation); CFF_LS_HARMONISE=0 turns this off
##   - NDVI, NDMI, NBR, EVI (MODIS form) and tasseled-cap wetness (Crist 1985)
##   - year, month, day of year
suppressPackageStartupMessages(library(data.table))

landsat_screened <- function(obs, px) {
  maxblue <- as.numeric(Sys.getenv("CFF_LS_MAXBLUE", "0.10"))
  harm <- Sys.getenv("CFF_LS_HARMONISE", "1") != "0"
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
