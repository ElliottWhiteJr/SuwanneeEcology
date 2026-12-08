## =============================================================================
##  BLOCK-LEVEL DAILY FLOODING, 1990-2018
## -----------------------------------------------------------------------------
##  Applies the daily water-surface hindcast to the ground profile inside each
##  survey-marker block, weighting each point by the sampled belt width.
##
##  Inputs (data/, not committed):
##    transect_blocks.csv     R/build_geometry.R (block_id, from_m, to_m, ...)
##    transect_elevation.csv  digitized profiles (m NGVD29)
##    hydro_wse_daily.csv     R/build_hydro_csv.R: WSE at the two wells (Middle:
##                            floodplain level from the retention curve, flat
##                            across the line) and river_hi_m (river daily high)
##    Water.csv, well_positions.csv  observed well levels and ground at the
##                            wells, for the calibration check
##    hydro_daily.csv         R/build_hydro_csv.R: wl_se (taken as the SE of the
##                            daily WSE) and driver_reconstructed
##  Outputs:
##    block_hydro_daily.csv   date, transect, block_id, depth_cm (belt-weighted
##                            mean depth; 0 = mean ground surface, negative =
##                            water table below ground), frac_flooded (belt-area
##                            share with depth > 0), p_flooded (expected flooded
##                            share allowing for WSE uncertainty: mean of
##                            pnorm(depth / se)), depth_low_cm (depth at the
##                            block's lowest point), wse_se_cm,
##                            driver_reconstructed, driver_extrapolated,
##                            depth_hi_cm, frac_flooded_hi (Lower only: the same
##                            at the day's high tide, water = max(WSE, river
##                            daily high river_hi_m); NA elsewhere),
##                            hours_flooded (Lower: belt-weighted hours above
##                            ground, tide curve x the 15-min well scale)
##    block_hydro_annual.csv  per block x year: depth_mean_cm, depth_sd_cm,
##                            hydroperiod (share of days depth_cm > 0),
##                            hydroperiod_gs (same, growing season), area_flooded
##                            (mean frac_flooded), p_area_flooded (mean
##                            p_flooded), any_flooded (share of days
##                            depth_low_cm > 0), max_run_days (longest run of
##                            depth_cm > 0), n_days, n_reconstructed,
##                            n_extrapolated (days with the driver outside its
##                            calibration range); hydroperiod_hi, area_flooded_hi
##                            (Lower: share of days depth_hi_cm > 0, mean
##                            frac_flooded_hi), hours_flooded_day(_gs) (Lower:
##                            mean hours per day above ground); hydro_measure says which
##                            fills hydroperiod / hydroperiod_gs / area_flooded /
##                            max_run_days (Lower: high_tide unless
##                            CFF_LOWER_HYDRO=mean); daily means kept as *_mean
##    block_hydro_calibration.csv  per block, days with both wells observed:
##                            hydroperiod and mean/min depth from observed vs
##                            hindcast WSE (Upper and Lower; Middle has no wells)
##    block_hydro_summary.csv same measures per block for period "all" (1990-2018)
##                            and "between_surveys" (t1 to t2 survey year; the
##                            hindcast ends in 2018, so Middle's 2019 resurvey
##                            is truncated: see coverage)
##  Run from the project root:  Rscript R/build_block_hydro.R
##
##  Assumptions. The profile is surveyed along the line; ground across the belt
##  (up to 5 m either side) is taken as the line elevation. WSE between the
##  wells is linear and held flat beyond them, as in R/build_hydro_csv.R, so
##  blocks outside the wells inherit the nearer well's level.
##  LIMITATION (Upper). The wells were calibrated on 2016-07 to 2018 only. Water
##  at both wells sat at or just above ground on most days and rose with the
##  river only above S ~ 140 cm; the drawdowns below ground (to -35 and -69 cm)
##  were in May, at ordinary stage, and the stage curve cannot produce them.
##  On calibration days the low blocks (MS_B03-B11) were observed flooded on
##  91-97% of days vs 95-100% hindcast, with the same mean depth, but observed
##  minimum depths of -30 to -53 cm vs about 0 hindcast
##  (block_hydro_calibration.csv). Before 2016 the river fell below the
##  calibrated range in drought years (10-22% of days in 1999-2002, 2007,
##  2011-12; driver_extrapolated), where the hindcast cannot dry these blocks.
##  Treat Upper hydroperiods of the low blocks as upper bounds.
##  High tide (Lower). Daily means miss flooding at high tide; Light et al. (2002)
##  record tidal inundation as daily at LK. The high-tide measures let river water
##  over the whole block whenever the daily high exceeds the ground. Middle is
##  not given them: its swamp is rarely reached by tides (Light: monthly), and its
##  WSE is already driven by the daily high through the retention curve.
##  Growing season: CFF_GS_MONTHS (default 3-11, March-November).
##  Survey years: t1 1996 all transects; t2 2017 Upper and Lower, 2019 Middle.
## =============================================================================

source(file.path("R", "geometry_defs.R"))
step <- 0.25                                         # grid spacing (m)
gs_months <- as.integer(strsplit(Sys.getenv("CFF_GS_MONTHS", "3-11"), "-")[[1]])
gs_months <- seq(gs_months[1], gs_months[2])
surveys <- data.frame(transect = c("Upper", "Middle", "Lower"), t1 = 1996, t2 = c(2017, 2019, 2017))

blk <- read.csv(file.path("data", "transect_blocks.csv"), stringsAsFactors = FALSE)
el  <- read.csv(file.path("data", "transect_elevation.csv"))
wse <- read.csv(file.path("data", "hydro_wse_daily.csv"), stringsAsFactors = FALSE)
hd  <- read.csv(file.path("data", "hydro_daily.csv"), stringsAsFactors = FALSE)
z_at <- function(t, x) { e <- el[el$transect == t, ]; approx(e$dist_m, e$z_ngvd29_m, x, rule = 2, ties = mean)$y }

## observed WSE at the wells (calibration period), for the per-block check
wl <- read.csv(file.path("data", "Water.csv"), check.names = FALSE, stringsAsFactors = FALSE)[, 1:5]
names(wl) <- c("date", "HL1", "HL2", "MS1", "MS2")
wl$date <- format(as.Date(wl$date, "%m/%d/%Y"))
for (v in names(wl)[-1]) wl[[v]] <- suppressWarnings(as.numeric(wl[[v]]))
wpos <- read.csv(file.path("data", "well_positions.csv"), stringsAsFactors = FALSE)
## well ground adjustment from R/build_hydro_csv.R (Upper: datum offset from
## Light et al.'s pool readings), so observed and hindcast WSE share a datum
ms_file <- file.path("data", "hydro_model_summary.csv")
gadj <- if (file.exists(ms_file)) read.csv(ms_file) else NULL
obs_wse <- function(well, dates) {
  if (!well %in% names(wl)) return(rep(NA, length(dates)))
  tr <- wpos$transect[wpos$well == well]
  a <- if (!is.null(gadj$well_ground_adj_cm)) gadj$well_ground_adj_cm[gadj$transect == tr] else 0
  if (length(a) != 1 || is.na(a)) a <- 0
  wpos$z_ground_ngvd29_m[wpos$well == well] + a / 100 + wl[[well]][match(dates, wl$date)] / 100
}

hi_transects <- "Lower"
## Hours flooded per day at Lower (15-min well calibration, R/build_well_15min.R):
## tide curve between the daily-mean WSE m and the daily high h at each grid
## point, hours = s x 24 acos((z - m)/(h - m)) / pi, with scale s from
## data/well_15min_summary.csv (1 if absent; CFF_FLOOD_HOURS_SCALE overrides).
f15 <- file.path("data", "well_15min_summary.csv")
q15 <- if (file.exists(f15)) read.csv(f15, stringsAsFactors = FALSE) else NULL
hours_scale <- suppressWarnings(as.numeric(Sys.getenv("CFF_FLOOD_HOURS_SCALE", NA)))
if (is.na(hours_scale)) hours_scale <- if (!is.null(q15) && any(q15$key == "flood_hours_scale")) q15$value[q15$key == "flood_hours_scale"] else 1
tide_hours <- function(z, m, h) { A <- h - m; A[A < 1e-6] <- 1e-6; u <- (z - m) / A; u[u > 1] <- 1; u[u < -1] <- -1; 24 * acos(u) / pi }
daily <- list(); calchk <- list()
for (t in unique(blk$transect)) {
  w <- wse[wse$transect == t, ]
  w <- w[order(w$date), ]
  h <- hd[hd$transect == t, ][match(w$date, hd$date[hd$transect == t]), ]
  stopifnot(identical(h$date, w$date))
  se <- h$wl_se / 100                                 # m
  ok <- !is.na(w$wse1_m) & !is.na(w$wse2_m)
  d1 <- w$d1_m[ok][1]; d2 <- w$d2_m[ok][1]
  stopifnot(all(w$d1_m[ok] == d1), all(w$d2_m[ok] == d2), d2 > d1)
  for (i in which(blk$transect == t)) {
    b <- blk[i, ]
    x <- seq(b$from_m + step / 2, b$to_m - step / 2, length.out = max(2, round((b$to_m - b$from_m) / step)))
    wt <- belt_width_at(t, x)
    if (sum(wt) == 0) stop(b$block_id, ": no sampled belt")
    wt <- wt / sum(wt)
    z <- z_at(t, x)
    f <- pmin(1, pmax(0, (x - d1) / (d2 - d1)))
    dep <- outer(w$wse1_m, 1 - f) + outer(w$wse2_m, f) - matrix(z, nrow(w), length(x), byrow = TRUE)
    daily[[b$block_id]] <- data.frame(
      date = w$date, transect = t, block_id = b$block_id,
      depth_cm = 100 * drop(dep %*% wt),
      frac_flooded = drop((dep > 0) %*% wt),
      p_flooded = drop(pnorm(dep / se) %*% wt),
      depth_low_cm = 100 * dep[, which.min(z)],
      wse_se_cm = h$wl_se,
      driver_reconstructed = h$driver_reconstructed,
      driver_extrapolated = h$driver_extrapolated)
    if (t %in% hi_transects && "river_hi_m" %in% names(w)) {
      wl_mat <- outer(w$wse1_m, 1 - f) + outer(w$wse2_m, f)
      dep_hi <- pmax(wl_mat, w$river_hi_m) - matrix(z, nrow(w), length(x), byrow = TRUE)
      daily[[b$block_id]]$depth_hi_cm <- 100 * drop(dep_hi %*% wt)
      daily[[b$block_id]]$frac_flooded_hi <- drop((dep_hi > 0) %*% wt)
      Z <- matrix(z, nrow(w), length(x), byrow = TRUE)
      hrs <- hours_scale * tide_hours(Z, wl_mat, pmax(wl_mat, w$river_hi_m))
      daily[[b$block_id]]$hours_flooded <- drop(hrs %*% wt)
    } else { daily[[b$block_id]]$depth_hi_cm <- NA_real_; daily[[b$block_id]]$frac_flooded_hi <- NA_real_
             daily[[b$block_id]]$hours_flooded <- NA_real_ }
    o1 <- obs_wse(w$well1[ok][1], w$date); o2 <- obs_wse(w$well2[ok][1], w$date)
    k <- !is.na(o1) & !is.na(o2)
    if (any(k)) {
      od <- outer(o1[k], 1 - f) + outer(o2[k], f) - matrix(z, sum(k), length(x), byrow = TRUE)
      calchk[[b$block_id]] <- data.frame(block_id = b$block_id, cal_days = sum(k),
        hp_observed = mean(drop(od %*% wt) > 0), hp_hindcast = mean(daily[[b$block_id]]$depth_cm[k] > 0),
        depth_observed_cm = mean(100 * drop(od %*% wt)), depth_hindcast_cm = mean(daily[[b$block_id]]$depth_cm[k]),
        min_depth_observed_cm = min(100 * drop(od %*% wt)), min_depth_hindcast_cm = min(daily[[b$block_id]]$depth_cm[k]))
    }
  }
}
calchk <- do.call(rbind, calchk)
write.csv(calchk, file.path("data", "block_hydro_calibration.csv"), row.names = FALSE)
daily <- do.call(rbind, daily)
rownames(daily) <- NULL
write.csv(daily, file.path("data", "block_hydro_daily.csv"), row.names = FALSE)

## ---- summaries ---------------------------------------------------------------
max_run <- function(v) { v[is.na(v)] <- FALSE; r <- rle(v); if (any(r$values)) max(r$lengths[r$values]) else 0L }
summarise <- function(d) {
  gs <- as.integer(substr(d$date, 6, 7)) %in% gs_months
  data.frame(depth_mean_cm = mean(d$depth_cm, na.rm = TRUE), depth_sd_cm = sd(d$depth_cm, na.rm = TRUE),
             hydroperiod = mean(d$depth_cm > 0, na.rm = TRUE),
             hydroperiod_gs = mean(d$depth_cm[gs] > 0, na.rm = TRUE),
             area_flooded = mean(d$frac_flooded, na.rm = TRUE),
             p_area_flooded = mean(d$p_flooded, na.rm = TRUE),
             any_flooded = mean(d$depth_low_cm > 0, na.rm = TRUE),
             max_run_days = max_run(d$depth_cm > 0),
             n_days = sum(!is.na(d$depth_cm)), n_reconstructed = sum(d$driver_reconstructed %in% TRUE),
             n_extrapolated = sum(d$driver_extrapolated %in% TRUE),
             hydroperiod_hi = if (all(is.na(d$depth_hi_cm))) NA_real_ else mean(d$depth_hi_cm > 0, na.rm = TRUE),
             hydroperiod_gs_hi = if (all(is.na(d$depth_hi_cm))) NA_real_ else mean(d$depth_hi_cm[gs] > 0, na.rm = TRUE),
             area_flooded_hi = if (all(is.na(d$frac_flooded_hi))) NA_real_ else mean(d$frac_flooded_hi, na.rm = TRUE),
             max_run_days_hi = if (all(is.na(d$depth_hi_cm))) NA_real_ else max_run(d$depth_hi_cm > 0),
             hours_flooded_day = if (all(is.na(d$hours_flooded))) NA_real_ else mean(d$hours_flooded, na.rm = TRUE),
             hours_flooded_day_gs = if (all(is.na(d$hours_flooded))) NA_real_ else mean(d$hours_flooded[gs], na.rm = TRUE))
}
## Headline flooding measure. Lower: high tide by default (CFF_LOWER_HYDRO=mean
## for daily means), since Light et al.'s "inundated" points there are tidal.
## hydroperiod, hydroperiod_gs, area_flooded and max_run_days then hold the
## high-tide values; the daily-mean values are kept as *_mean.
lower_measure <- Sys.getenv("CFF_LOWER_HYDRO", "high_tide")
stopifnot(lower_measure %in% c("high_tide", "mean"))
headline <- function(x) {
  x$hydroperiod_mean <- x$hydroperiod; x$hydroperiod_gs_mean <- x$hydroperiod_gs
  x$area_flooded_mean <- x$area_flooded; x$max_run_days_mean <- x$max_run_days
  x$hydro_measure <- "daily_mean"
  k <- x$transect %in% hi_transects & !is.na(x$hydroperiod_hi) & lower_measure == "high_tide"
  x$hydroperiod[k] <- x$hydroperiod_hi[k]; x$hydroperiod_gs[k] <- x$hydroperiod_gs_hi[k]
  x$area_flooded[k] <- x$area_flooded_hi[k]; x$max_run_days[k] <- x$max_run_days_hi[k]
  x$hydro_measure[k] <- "high_tide"
  x
}
daily$year <- as.integer(substr(daily$date, 1, 4))
ann <- do.call(rbind, lapply(split(daily, list(daily$block_id, daily$year), drop = TRUE), function(d)
  cbind(d[1, c("transect", "block_id", "year")], summarise(d))))
ann <- headline(ann[order(ann$transect, ann$block_id, ann$year), ])
write.csv(ann, file.path("data", "block_hydro_annual.csv"), row.names = FALSE)

yr_end <- max(daily$year)
summ <- do.call(rbind, lapply(split(daily, daily$block_id), function(d) {
  s <- surveys[surveys$transect == d$transect[1], ]
  bw <- d[d$year >= s$t1 & d$year <= s$t2, ]
  rbind(cbind(d[1, c("transect", "block_id")], period = "all",
              coverage = sprintf("%d-%d", min(d$year), max(d$year)), summarise(d)),
        cbind(d[1, c("transect", "block_id")], period = "between_surveys",
              coverage = sprintf("%d-%d of %d-%d", s$t1, min(s$t2, yr_end), s$t1, s$t2), summarise(bw)))
}))
summ <- merge(blk[, c("block_id", "from_m", "to_m", "area_ha", "z_mean_m", "z_min_m", "n_stems_t1", "n_stems_t2")],
              summ, by = "block_id")
summ <- headline(summ[order(match(summ$transect, geom$transect), summ$block_id, summ$period), ])
write.csv(summ, file.path("data", "block_hydro_summary.csv"), row.names = FALSE)

## ---- checks and report -------------------------------------------------------
## blocks tile the sampled stretch, so their area-weighted flooded share should
## match a direct belt-weighted calculation over the whole sampled line
## (equal at Middle and Lower, where the belt width is constant; Upper differs
## because the belt narrows to 5 m over 413-825.6 m and 902.2-1009 m)
area <- setNames(blk$area_ha, blk$block_id)
daily$af <- daily$frac_flooded * area[daily$block_id]
tot <- aggregate(af ~ date + transect, daily, sum)
tot$af <- tot$af / tapply(blk$area_ha, blk$transect, sum)[tot$transect]
cmp <- merge(tot, hd[, c("date", "transect", "frac_flooded")], by = c("date", "transect"))
cat("Belt-area flooded share (sum of blocks) vs transect length share (hydro_daily):\n")
print(do.call(rbind, lapply(split(cmp, cmp$transect), function(x) data.frame(
  transect = x$transect[1], mean_blocks = round(mean(x$af), 3), mean_line = round(mean(x$frac_flooded), 3),
  max_abs_diff = round(max(abs(x$af - x$frac_flooded)), 3)))), row.names = FALSE)

cat("\nCalibration days: block hydroperiod and depth from observed vs hindcast WSE\n")
print(transform(calchk, hp_observed = round(hp_observed, 3), hp_hindcast = round(hp_hindcast, 3),
                depth_observed_cm = round(depth_observed_cm, 1), depth_hindcast_cm = round(depth_hindcast_cm, 1),
                min_depth_observed_cm = round(min_depth_observed_cm, 1), min_depth_hindcast_cm = round(min_depth_hindcast_cm, 1)),
      row.names = FALSE)

cat(sprintf("\nBlock hydroperiod 1990-2018 (share of days with block-mean depth > 0; Lower measure: %s):\n", lower_measure))
s <- summ[summ$period == "all", ]
print(data.frame(block = s$block_id, from = s$from_m, to = s$to_m, z_mean = round(s$z_mean_m, 2),
                 depth = round(s$depth_mean_cm, 1), hp = round(s$hydroperiod, 3), hp_gs = round(s$hydroperiod_gs, 3),
                 area = round(s$area_flooded, 3), p_area = round(s$p_area_flooded, 3), run = s$max_run_days,
                 stems_t1 = s$n_stems_t1, stems_t2 = s$n_stems_t2), row.names = FALSE)
cat("\nWrote data/block_hydro_daily.csv, block_hydro_annual.csv, block_hydro_summary.csv, block_hydro_calibration.csv\n")
