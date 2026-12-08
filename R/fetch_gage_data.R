## =============================================================================
##  FETCH data/gage_daily.csv FROM USGS AND NOAA (public records)
## -----------------------------------------------------------------------------
##  Run from the project root:  Rscript R/fetch_gage_data.R
##  Needs network access to waterservices.usgs.gov, nwis.waterservices.usgs.gov
##  (historical instantaneous values) and
##  api.tidesandcurrents.noaa.gov. Raw downloads are cached in data/raw_gage/.
##
##  Output columns (one row per day, 1990-01-01 to 2018-12-31):
##    date
##    Q_cms        Wilcox (USGS 02323500) daily mean discharge, ft3/s x 0.0283168
##    stage_wr_cm  Wilcox daily mean gage height (00065), ft x 30.48 (gage datum)
##    sal_gr_ppt   Gopher River (USGS 02323592) daily mean salinity (00480),
##                 mean of the top and bottom sensors where both report;
##                 NA outside the 1999-06-24 to 2015-09-29 record
##    sal_gr_n     number of sensors in sal_gr_ppt (0, 1, 2)
##    stage_gr_cm  Gopher River daily mean gage height (00065), ft x 30.48 (gage
##                 datum), from 15-min instantaneous values (no daily-value series
##                 before 2026); NA before 2007-10-01 and on days with < 80 of 96
##                 readings
##    stage_gr_n   instantaneous readings behind stage_gr_cm
##    stage_gr_hi_cm, stage_gr_lo_cm  Gopher River daily maximum / minimum of the
##                 15-min gage height (cm, gage datum); NA where stage_gr_cm is NA
##    stage_fb_cm, stage_fb_hi_cm, stage_fb_lo_cm  Suwannee River at Fowlers Bluff
##                 (USGS 02323590, rkm 24.5) daily mean / max / min of 15-min gage
##                 height (cm, gage datum unpublished), 2009-10 to 2016-09
##    stage_ms_cm, stage_ms_hi_cm, stage_ms_lo_cm  the same for Suwannee River at
##                 Manatee Springs (USGS 02323567, beside the Upper transect)
##    sal_wp_ppt   West Pass at Suwannee (USGS 291930083082800, ~0.7 km from the
##                 Lower transect) daily mean salinity (00480), mean of the
##                 sensors reporting; 1995-08-24 to 2000-10-24 (single sensor
##                 to 1999-04, top and bottom from 1999-03)
##    sal_wp_n     number of sensors in sal_wp_ppt
##    sc_gr_uScm   Gopher River daily mean specific conductance (00095, uS/cm at
##                 25 C), mean of top and bottom; this record continues past
##                 2015 and overlaps the transect wells
##    sl_cm        Cedar Key (NOAA 8727520) daily mean of hourly water level,
##                 cm relative to MSL (current tidal datum epoch); days with
##                 fewer than 20 hourly values are NA
##    sl_n_hours   hourly values behind sl_cm
##    sl_hi_cm, sl_lo_cm  Cedar Key daily maximum / minimum hourly height (cm
##                 MSL); NA where sl_cm is NA. Hourly values miss the exact peak
##                 by a few cm.
##
##  Also writes data/wilcox_q_long.csv: date, Q_cms, Wilcox daily mean discharge
##  over the whole record (1930-10-01 to 2019-12-31, through Middle's 2019
##  resurvey). Discharge only: stage, salinity and tides stay 1990-2018. It is
##  the long-term reference for the real-record precondition (R/build_hydro_events.R):
##  Seavey et al. 2011 report a post-1995 drop in discharge per unit rainfall
##  and a ~9-fold rise in low-flow months, attributed to water use.
## =============================================================================

start <- as.Date("1990-01-01"); end <- as.Date("2018-12-31")
raw_dir <- file.path("data", "raw_gage"); dir.create(raw_dir, showWarnings = FALSE, recursive = TRUE)

fetch <- function(url, file) {
  path <- file.path(raw_dir, file)
  if (!file.exists(path) || file.size(path) < 100) {
    for (k in 1:4) {
      ok <- tryCatch({ download.file(url, path, quiet = TRUE, method = "libcurl"); TRUE },
                     error = function(e) FALSE)
      if (ok && file.size(path) > 100) break
      Sys.sleep(2^k)
    }
  }
  path
}

## ---- USGS daily values (RDB format) ----------------------------------------
usgs_dv <- function(site, parm, from = start, to = end, tag = "") {
  url <- sprintf(paste0("https://waterservices.usgs.gov/nwis/dv/?format=rdb&sites=%s",
                        "&parameterCd=%s&statCd=00003&startDT=%s&endDT=%s&siteStatus=all"),
                 site, parm, from, to)
  lines <- readLines(fetch(url, sprintf("usgs_%s_%s%s.rdb", site, parm, tag)), warn = FALSE)
  lines <- lines[!startsWith(lines, "#")]
  if (length(lines) < 3) return(NULL)
  d <- read.delim(text = paste(lines[-2], collapse = "\n"), colClasses = "character")
  vcols <- grep(paste0("_", parm, "_00003$"), names(d), value = TRUE)   # one column per sensor
  out <- data.frame(date = as.Date(d$datetime))
  for (v in vcols) out[[v]] <- suppressWarnings(as.numeric(d[[v]]))   # qualifiers like "Ice" -> NA
  out
}
sensor_mean <- function(d) {
  v <- as.matrix(d[, -1, drop = FALSE])
  data.frame(date = d$date, value = ifelse(rowSums(!is.na(v)) > 0, rowMeans(v, na.rm = TRUE), NA),
             n = rowSums(!is.na(v)))
}

q   <- usgs_dv("02323500", "00060")
st  <- usgs_dv("02323500", "00065")
sal <- sensor_mean(usgs_dv("02323592", "00480"))
sc  <- sensor_mean(usgs_dv("02323592", "00095"))
wps <- sensor_mean(usgs_dv("291930083082800", "00480"))
stopifnot(ncol(q) == 2)
q_long <- usgs_dv("02323500", "00060", from = as.Date("1930-01-01"), to = as.Date("2019-12-31"), tag = "_long")
stopifnot(ncol(q_long) == 2)
q_long <- data.frame(date = q_long$date, Q_cms = q_long[[2]] * 0.0283168)
q_long <- q_long[!is.na(q_long$Q_cms), ]
## the 1990-2018 series must be the same record
chk <- merge(q_long, data.frame(date = q$date, Q1 = q[[2]] * 0.0283168), by = "date")
stopifnot(nrow(chk) > 10000, max(abs(chk$Q_cms - chk$Q1), na.rm = TRUE) < 1e-6)
write.csv(q_long, file.path("data", "wilcox_q_long.csv"), row.names = FALSE)
cat(sprintf("Wrote data/wilcox_q_long.csv: %d days, %s to %s\n", nrow(q_long),
            format(min(q_long$date)), format(max(q_long$date))))

## ---- Gopher River instantaneous gage height, one request per year -------------
usgs_iv_year <- function(site, parm, y) {
  url <- sprintf(paste0("https://nwis.waterservices.usgs.gov/nwis/iv/?format=rdb&sites=%s",
                        "&parameterCd=%s&startDT=%d-01-01&endDT=%d-12-31&siteStatus=all"), site, parm, y, y)
  lines <- readLines(fetch(url, sprintf("usgs_iv_%s_%s_%d.rdb", site, parm, y)), warn = FALSE)
  lines <- lines[!startsWith(lines, "#")]
  if (length(lines) < 3) return(NULL)
  d <- read.delim(text = paste(lines[-2], collapse = "\n"), colClasses = "character")
  v <- grep(paste0("_", parm, "$"), names(d), value = TRUE)[1]
  data.frame(date = as.Date(substr(d$datetime, 1, 10)), x = suppressWarnings(as.numeric(d[[v]])))
}
gr_iv <- do.call(rbind, lapply(2007:as.integer(format(end, "%Y")), function(y) usgs_iv_year("02323592", "00065", y)))
gr_iv <- gr_iv[!is.na(gr_iv$x), ]
gr_st <- aggregate(x ~ date, gr_iv, function(z) c(mean = mean(z), hi = max(z), lo = min(z), n = length(z)))
gr_st <- data.frame(date = gr_st$date, cm = 30.48 * gr_st$x[, "mean"], hi = 30.48 * gr_st$x[, "hi"],
                    lo = 30.48 * gr_st$x[, "lo"], n = gr_st$x[, "n"])
gr_st[gr_st$n < 80, c("cm", "hi", "lo")] <- NA
## Fowlers Bluff (rkm 24.5) and Manatee Springs (beside the Upper transect): 15-min
## gage height 2009-10 to 2016-09; no published gage datum
iv_daily <- function(site, years) {
  iv <- do.call(rbind, lapply(years, function(y) usgs_iv_year(site, "00065", y)))
  iv <- iv[!is.na(iv$x), ]
  a <- aggregate(x ~ date, iv, function(z) c(mean = mean(z), hi = max(z), lo = min(z), n = length(z)))
  a <- data.frame(date = a$date, cm = 30.48 * a$x[, "mean"], hi = 30.48 * a$x[, "hi"], lo = 30.48 * a$x[, "lo"], n = a$x[, "n"])
  a[a$n < 80, c("cm", "hi", "lo")] <- NA
  a
}
fb_st <- iv_daily("02323590", 2009:2016)
ms_st <- iv_daily("02323567", 2009:2016)

## ---- NOAA hourly heights, one request per year -------------------------------
noaa_year <- function(y) {
  url <- sprintf(paste0("https://api.tidesandcurrents.noaa.gov/api/prod/datagetter?product=hourly_height",
                        "&station=8727520&begin_date=%d0101&end_date=%d1231&datum=MSL&units=metric",
                        "&time_zone=lst&format=csv&application=cff_analysis"), y, y)
  d <- read.csv(fetch(url, sprintf("noaa_8727520_%d.csv", y)), strip.white = TRUE, check.names = FALSE)
  if (!"Water Level" %in% names(d)) return(NULL)
  data.frame(date = as.Date(substr(d[["Date Time"]], 1, 10)), wl_m = suppressWarnings(as.numeric(d[["Water Level"]])))
}
hh <- do.call(rbind, lapply(as.integer(format(start, "%Y")):as.integer(format(end, "%Y")), noaa_year))
sl <- aggregate(wl_m ~ date, hh, function(x) c(mean = mean(x), hi = max(x), lo = min(x), n = length(x)))
sl <- data.frame(date = sl$date, sl_cm = 100 * sl$wl_m[, "mean"], sl_hi_cm = 100 * sl$wl_m[, "hi"],
                 sl_lo_cm = 100 * sl$wl_m[, "lo"], sl_n_hours = sl$wl_m[, "n"])
sl[sl$sl_n_hours < 20, c("sl_cm", "sl_hi_cm", "sl_lo_cm")] <- NA

## ---- assemble -----------------------------------------------------------------
g <- data.frame(date = seq(start, end, by = "day"))
g$Q_cms      <- q[[2]][match(g$date, q$date)] * 0.0283168
g$stage_wr_cm <- st[[2]][match(g$date, st$date)] * 30.48
g$sal_gr_ppt <- sal$value[match(g$date, sal$date)]
g$sal_gr_n   <- ifelse(is.na(g$sal_gr_ppt), 0L, sal$n[match(g$date, sal$date)])
g$stage_gr_cm <- gr_st$cm[match(g$date, gr_st$date)]
g$stage_gr_n  <- gr_st$n[match(g$date, gr_st$date)]
g$stage_gr_hi_cm <- gr_st$hi[match(g$date, gr_st$date)]
g$stage_gr_lo_cm <- gr_st$lo[match(g$date, gr_st$date)]
for (v in c("cm", "hi", "lo")) {
  g[[sub("_cm_cm", "_cm", paste0("stage_fb_", ifelse(v == "cm", "", paste0(v, "_")), "cm"))]] <- fb_st[[v]][match(g$date, fb_st$date)]
  g[[sub("_cm_cm", "_cm", paste0("stage_ms_", ifelse(v == "cm", "", paste0(v, "_")), "cm"))]] <- ms_st[[v]][match(g$date, ms_st$date)]
}
g$sal_wp_ppt <- wps$value[match(g$date, wps$date)]
g$sal_wp_n   <- ifelse(is.na(g$sal_wp_ppt), 0L, wps$n[match(g$date, wps$date)])
g$sc_gr_uScm <- sc$value[match(g$date, sc$date)]
g$sl_cm      <- sl$sl_cm[match(g$date, sl$date)]
g$sl_n_hours <- sl$sl_n_hours[match(g$date, sl$date)]
g$sl_hi_cm   <- sl$sl_hi_cm[match(g$date, sl$date)]
g$sl_lo_cm   <- sl$sl_lo_cm[match(g$date, sl$date)]
write.csv(g, file.path("data", "gage_daily.csv"), row.names = FALSE)

cat("Wrote data/gage_daily.csv:", nrow(g), "days\n")
cov <- function(x) sprintf("%d days (%.0f%%), %s to %s", sum(!is.na(x)), 100 * mean(!is.na(x)),
                           format(min(g$date[!is.na(x)])), format(max(g$date[!is.na(x)])))
for (v in c("Q_cms", "stage_wr_cm", "stage_gr_cm", "sal_gr_ppt", "sal_wp_ppt", "sc_gr_uScm", "sl_cm")) cat(sprintf("  %-11s %s\n", v, cov(g[[v]])))
print(summary(g[, c("Q_cms", "sal_gr_ppt", "sal_wp_ppt", "sc_gr_uScm", "sl_cm")]))
