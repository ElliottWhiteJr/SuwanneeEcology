## =============================================================================
##  15-MINUTE WELL RECORDS: TIDAL COUPLING, FLOOD DURATION, SALINITY PULSES
## -----------------------------------------------------------------------------
##  Input: data/wells_15min_raw.csv (CFF_WELLS_15MIN overrides), columns Date
##  (m/d/Y H:M, Eastern Standard Time), HLG / HLS (Lower groundwater level, cm
##  relative to the ground surface, and salinity, ppt) and MSG / MSS (the same
##  for Upper), each the mean of the transect's two wells. Lower 2016-07-12 to
##  2018-07-17, Upper 2017-05-04 to 2018-07-17. Daily means reproduce
##  data/Water.csv and data/Salinity.csv (r 0.93-1.00); what the 15-min record
##  adds is the within-day signal.
##
##  1. Tidal coupling (Lower; Upper as a check): lag and amplitude of the well
##     relative to Gopher River 15-min stage (USGS 02323592, cached by
##     R/fetch_gage_data.R in data/raw_gage/; EDT stamps shifted to EST), both
##     detrended by a 25-h running mean.
##  2. High-tide offset for Lower: R/build_hydro_csv.R takes the local daily
##     high as the Gopher River daily high + offset. The offset is calibrated
##     here as the value at which "river daily high above the wells' mean
##     ground" best matches "well daily maximum above ground" (agreement over
##     days), using the hindcast river high with the offset it was built with
##     removed (data/hydro_model_summary.csv lk_hi_offset_cm; -5 if absent), so
##     the calibration does not depend on its own previous value.
##  3. Flood duration (Lower): hours per day the well is above ground, against
##     a tide-curve estimate from the hindcast's daily-mean WSE m and daily
##     high h at the wells: hours = s x 24 acos((z - m)/(h - m)) / pi (clipped),
##     with one scale s (the tide is asymmetric: the curve overestimates).
##     R/build_block_hydro.R applies it per grid point at Lower.
##  4. Groundwater salinity (Lower): a leaky reservoir run freely from the
##     drivers, S[t] = S[t-1] + k (S_eq[t] - S[t-1]) + c max(0, CK_hi[t] - h0),
##     S_eq = exp(b0 + b1 log Q + b2 sl) (non-negative; Wilcox discharge, Cedar Key daily mean and
##     daily high, cm), fitted by least squares on the daily means of the
##     15-min record; then hindcast 1990-2018 from S = S_eq on 1990-01-01.
##     Hermine (2016-09-02) is the only surge in the calibration record, so the
##     threshold h0 is poorly identified: the hindcast is repeated with h0 fixed
##     at lower values as a sensitivity (columns gw_sal_h0_*).
##  5. Upper: daily range and the mean hour-of-day cycle (evapotranspiration
##     signature), for the record.
##
##  Outputs: data/wells_15min.csv (tidy 15-min), data/wells_15min_daily.csv,
##           data/well_15min_summary.csv (key, value, note),
##           data/gw_salinity_daily.csv (Lower reservoir hindcast, 1990-2018)
##  Run:     Rscript R/build_well_15min.R   (after R/build_hydro_csv.R; rerun
##           R/build_hydro_csv.R afterwards to apply the offset, then
##           R/build_block_hydro.R)
## =============================================================================

f_in <- Sys.getenv("CFF_WELLS_15MIN", file.path("data", "wells_15min_raw.csv"))
tz <- "Etc/GMT+5"                                      # EST, no daylight saving
x <- read.csv(f_in, na.strings = c("#N/A", "", "NA"), stringsAsFactors = FALSE)
x$t <- as.POSIXct(x$Date, format = "%m/%d/%Y %H:%M", tz = tz)
stopifnot(!anyNA(x$t), all(c("HLG", "HLS", "MSG", "MSS") %in% names(x)))
x$date <- as.Date(format(x$t, "%Y-%m-%d"))
long <- rbind(data.frame(time_est = format(x$t, "%Y-%m-%d %H:%M"), transect = "Lower", wl_cm = x$HLG, sal_ppt = x$HLS),
              data.frame(time_est = format(x$t, "%Y-%m-%d %H:%M"), transect = "Upper", wl_cm = x$MSG, sal_ppt = x$MSS))
long <- long[!(is.na(long$wl_cm) & is.na(long$sal_ppt)), ]
write.csv(long, file.path("data", "wells_15min.csv"), row.names = FALSE)

## ---- daily summaries (days with >= 80 of 96 readings) ---------------------------
dstat <- function(v, f) { r <- tapply(v, x$date, function(z) { z <- z[!is.na(z)]; if (length(z) >= 80) f(z) else NA_real_ }); r }
daily <- do.call(rbind, lapply(list(Lower = c("HLG", "HLS"), Upper = c("MSG", "MSS")), function(v) {
  w <- x[[v[1]]]; s <- x[[v[2]]]
  d <- data.frame(date = as.Date(names(dstat(w, mean))), wl_mean_cm = dstat(w, mean), wl_max_cm = dstat(w, max),
                  wl_min_cm = dstat(w, min), hours_above_ground = dstat(w, function(z) 24 * mean(z > 0)),
                  sal_mean_ppt = dstat(s, mean), sal_max_ppt = dstat(s, max))
  d$transect <- if (v[1] == "HLG") "Lower" else "Upper"
  d[!(is.na(d$wl_mean_cm) & is.na(d$sal_mean_ppt)), ]
}))
daily <- daily[, c("date", "transect", setdiff(names(daily), c("date", "transect")))]
write.csv(daily, file.path("data", "wells_15min_daily.csv"), row.names = FALSE)
S <- list(); note <- function(key, value, txt) S[[length(S) + 1]] <<- data.frame(key = key, value = value, note = txt)

## ---- 1. tidal coupling ----------------------------------------------------------
rd_iv <- function(f) {
  L <- readLines(f, warn = FALSE); L <- L[!startsWith(L, "#")]
  d <- read.delim(text = paste(L[-2], collapse = "\n"), colClasses = "character")
  v <- grep("_00065$", names(d), value = TRUE)[1]
  data.frame(t = as.POSIXct(d$datetime, tz = tz) - ifelse(d$tz_cd == "EDT", 3600, 0), s_ft = as.numeric(d[[v]]))
}
yrs <- as.integer(format(min(x$t), "%Y")):as.integer(format(max(x$t), "%Y"))
iv_files <- file.path("data", "raw_gage", sprintf("usgs_iv_02323592_00065_%d.rdb", yrs))
if (all(file.exists(iv_files))) {
  gr <- do.call(rbind, lapply(iv_files, rd_iv))
  m <- merge(x[, c("t", "HLG", "MSG")], gr, by = "t")
  dt <- function(v) v - stats::filter(v, rep(1 / 100, 100), sides = 2)
  lagcor <- function(a, b, lags) sapply(lags, function(L) { n <- length(a)
    if (L >= 0) cor(a[(1 + L):n], b[1:(n - L)], use = "complete.obs") else cor(a[1:(n + L)], b[(1 - L):n], use = "complete.obs") })
  for (v in c("HLG", "MSG")) {
    a <- dt(m[[v]]); b <- dt(m$s_ft * 30.48); lags <- -8:40; cc <- lagcor(a, b, lags)
    tr <- if (v == "HLG") "Lower" else "Upper"
    note(paste0(tolower(tr), "_tidal_lag_min"), 15 * lags[which.max(cc)], sprintf("%s well lags Gopher River stage (r %.2f at best lag)", tr, max(cc)))
    note(paste0(tolower(tr), "_tidal_amplitude_ratio"), round(sd(a, na.rm = TRUE) / sd(b, na.rm = TRUE), 3),
         sprintf("SD of the detrended %s well over SD of detrended river stage", tr))
  }
} else cat("Gopher River 15-min files missing for", yrs, "- tidal coupling skipped\n")

## ---- 2. high-tide offset (Lower) ----------------------------------------------------
wp <- read.csv(file.path("data", "well_positions.csv"), stringsAsFactors = FALSE)
zLK <- mean(wp$z_ground_ngvd29_m[wp$transect == "Lower"])
hw <- read.csv(file.path("data", "hydro_wse_daily.csv")); hw <- hw[hw$transect == "Lower", ]; hw$date <- as.Date(hw$date)
hs <- read.csv(file.path("data", "hydro_model_summary.csv"))
off_used <- if ("lk_hi_offset_cm" %in% names(hs)) hs$lk_hi_offset_cm[hs$transect == "Lower"] else -5
L <- daily[daily$transect == "Lower" & !is.na(daily$wl_max_cm), ]
L$rhi0 <- hw$river_hi_m[match(L$date, hw$date)] - off_used / 100    # river daily high without offset, m NGVD29
L$wse_hc <- ((hw$wse1_m + hw$wse2_m) / 2)[match(L$date, hw$date)]
L <- L[!is.na(L$rhi0) & !is.na(L$wse_hc), ]
grid_o <- -25:10
agree <- sapply(grid_o, function(o) mean(((L$rhi0 + o / 100) > zLK) == (L$wl_max_cm > 0)))
o_best <- grid_o[which.max(agree)]
note("lk_hi_offset_cm", o_best, sprintf("Lower local daily high = Gopher River daily high %+d cm: river-high-above-ground matches well-max-above-ground on %.1f%% of %d days (offset -5: %.1f%%); share of days flooded %.3f vs observed %.3f",
     o_best, 100 * max(agree), nrow(L), 100 * agree[grid_o == -5], mean((L$rhi0 + o_best / 100) > zLK), mean(L$wl_max_cm > 0)))
note("lk_well_max_minus_river_hi_cm", round(100 * median(zLK + L$wl_max_cm / 100 - L$rhi0), 1), "median, all days with both")
note("lk_days_max_above_ground", round(mean(L$wl_max_cm > 0), 3), "share of days the well's 15-min maximum is above ground")
note("lk_days_mean_above_ground", round(mean(L$wl_mean_cm > 0), 3), "share of days the daily mean is above ground")
note("lk_hours_above_ground_mean", round(mean(L$hours_above_ground), 2), "mean hours per day above ground")
note("lk_daily_range_cm_median", round(median(L$wl_max_cm - L$wl_min_cm), 1), "median daily max minus min")

## ---- 3. flood duration -----------------------------------------------------------
tide_hours <- function(z, m, h) { A <- pmax(h - m, 1e-6); 24 * acos(pmin(1, pmax(-1, (z - m) / A))) / pi }
ph <- tide_hours(zLK, L$wse_hc, pmax(L$rhi0 + o_best / 100, L$wse_hc))
s_all <- sum(L$hours_above_ground) / sum(ph)
yr1 <- L$date < min(L$date) + 365
s_yr <- c(sum(L$hours_above_ground[yr1]) / sum(ph[yr1]), sum(L$hours_above_ground[!yr1]) / sum(ph[!yr1]))
note("flood_hours_scale", round(s_all, 3), sprintf("tide-curve hours x scale = observed mean; by year %.2f / %.2f; r %.2f, RMSE %.1f h",
     s_yr[1], s_yr[2], cor(s_all * ph, L$hours_above_ground), sqrt(mean((s_all * ph - L$hours_above_ground)^2))))
note("flood_hours_scale_lo", round(min(s_yr), 3), "year-level range of the scale (sensitivity)")
note("flood_hours_scale_hi", round(max(s_yr), 3), "year-level range of the scale (sensitivity)")

## ---- 4. groundwater salinity reservoir (Lower) -------------------------------------
g <- read.csv(file.path("data", "gage_daily.csv")); g$date <- as.Date(g$date); g <- g[order(g$date), ]
g$lq <- log(g$Q_cms); g$lq[is.na(g$lq)] <- approx(which(!is.na(g$lq)), g$lq[!is.na(g$lq)], which(is.na(g$lq)), rule = 2)$y
sl <- ifelse(is.na(g$sl_cm), 0, g$sl_cm); ckh <- g$sl_hi_cm             # Cedar Key gaps: no surge input, sl 0 (anomaly-scale mean ~ 10)
sim <- function(p, idx, S0) {
  k <- exp(p[4]); cc <- exp(p[5]); out <- numeric(length(idx)); s <- S0
  for (j in seq_along(idx)) { i <- idx[j]
    s <- s + k * (exp(p[1] + p[2] * g$lq[i] + p[3] * sl[i]) - s) + cc * (if (is.na(ckh[i])) 0 else max(0, ckh[i] - p[6]))
    out[j] <- s }
  out
}
Ls <- daily[daily$transect == "Lower" & !is.na(daily$sal_mean_ppt), ]
cal <- which(g$date >= min(Ls$date) & g$date <= max(Ls$date))
obs <- Ls$sal_mean_ppt[match(g$date[cal], Ls$date)]
fit_res <- function(h0 = NA) {
  S0 <- obs[which(!is.na(obs))[1]]; best <- NULL
  for (h in if (is.na(h0)) c(120, 150, 180, 210) else h0) for (lk in log(c(0.01, 0.03))) {
    f <- function(q) { p <- if (is.na(h0)) q else c(q, h0); mean((sim(p, cal, S0) - obs)^2, na.rm = TRUE) }
    st <- c(3, -0.7, 0.002, lk, log(0.01), if (is.na(h0)) h)
    r <- optim(st, f, control = list(maxit = 5000))
    r$par <- if (is.na(h0)) r$par else c(r$par, h0)
    if (is.null(best) || r$value < best$value) best <- r
  }
  best$r2 <- 1 - best$value / var(obs, na.rm = TRUE); best
}
fits <- c(list(fitted = fit_res()), setNames(lapply(c(140, 170), fit_res), c("h0_140", "h0_170")))
all <- seq_len(nrow(g))
gw <- data.frame(date = g$date)
for (nm in names(fits)) {
  p <- fits[[nm]]$par
  S0 <- exp(p[1] + p[2] * g$lq[1] + p[3] * sl[1])
  gw[[if (nm == "fitted") "gw_sal_ppt" else paste0("gw_sal_", nm)]] <- sim(p, all, S0)
  note(paste0("gw_res_", nm), round(fits[[nm]]$r2, 3), sprintf("R2 on %d days; half-life %.0f d; surge threshold %.0f cm (Cedar Key daily high); jump %.4f ppt/cm; S_eq = exp(%.2f %+.2f logQ %+.4f sl); surge days 1990-2018: %d",
       sum(!is.na(obs)), log(2) / exp(p[4]), p[6], exp(p[5]), p[1], p[2], p[3], sum(ckh > p[6], na.rm = TRUE)))
}
gw$observed_ppt <- Ls$sal_mean_ppt[match(gw$date, Ls$date)]
q_min <- min(g$Q_cms[cal], na.rm = TRUE)
gw$q_below_calibration <- g$Q_cms < q_min                 # S_eq extrapolated (power law in Q)
yy <- as.integer(format(gw$date, "%Y"))
note("gw_q_calibration_min_cms", round(q_min), sprintf("Wilcox Q below this on %.0f%% of 1990-1995 days and %.0f%% of 1996-2016 days: groundwater salinity there is extrapolated (relative exposure only)",
     100 * mean(gw$q_below_calibration[yy <= 1995], na.rm = TRUE), 100 * mean(gw$q_below_calibration[yy >= 1996 & yy <= 2016], na.rm = TRUE)))
for (wn in list(c(1990, 1995), c(1996, 2016))) { k <- yy >= wn[1] & yy <= wn[2]
  note(sprintf("gw_sal_median_%d_%d", wn[1], wn[2]), round(median(gw$gw_sal_ppt[k]), 3),
       sprintf("hindcast median ppt; share of days > 1 ppt %.2f; 95th percentile %.2f", mean(gw$gw_sal_ppt[k] > 1), quantile(gw$gw_sal_ppt[k], 0.95))) }
gw <- gw[gw$date <= as.Date("2018-12-31"), ]
write.csv(gw, file.path("data", "gw_salinity_daily.csv"), row.names = FALSE)
## Hermine response, observed
h <- Ls[Ls$date >= as.Date("2016-08-25") & Ls$date <= as.Date("2016-12-31"), ]
pre <- mean(h$sal_mean_ppt[h$date < as.Date("2016-09-01")]); pk <- max(h$sal_mean_ppt)
half <- h$date[h$date > h$date[which.max(h$sal_mean_ppt)] & h$sal_mean_ppt < pre + (pk - pre) / 2][1]
note("hermine_gw_sal_pre_ppt", round(pre, 3), "Lower daily mean salinity, 2016-08-25..31")
note("hermine_gw_sal_peak_ppt", round(pk, 3), sprintf("peak daily mean, %s", h$date[which.max(h$sal_mean_ppt)]))
note("hermine_gw_sal_half_recovery_days", as.numeric(half - h$date[which.max(h$sal_mean_ppt)]), "days from peak until halfway back to the pre-storm level (observed)")

## ---- 5. Upper -------------------------------------------------------------------------
U <- daily[daily$transect == "Upper" & !is.na(daily$wl_mean_cm), ]
note("ms_daily_range_cm_median", round(median(U$wl_max_cm - U$wl_min_cm), 1), "Upper median daily max minus min")
note("ms_days_max_above_ground", round(mean(U$wl_max_cm > 0), 3), "share of days, Upper (wells' own ground, no datum adjustment)")
note("ms_days_mean_above_ground", round(mean(U$wl_mean_cm > 0), 3), "share of days, Upper (wells' own ground, no datum adjustment)")
an <- x$MSG - ave(x$MSG, x$date, FUN = function(z) mean(z, na.rm = TRUE))
hc <- tapply(an, as.integer(format(x$t, "%H")), mean, na.rm = TRUE)
note("ms_diurnal_amplitude_cm", round(diff(range(hc)), 2), sprintf("mean hour-of-day cycle: low at %02d h, high at %02d h (evapotranspiration signature)", as.integer(names(hc)[which.min(hc)]), as.integer(names(hc)[which.max(hc)])))

S <- do.call(rbind, S)
write.csv(S, file.path("data", "well_15min_summary.csv"), row.names = FALSE)
print(S, right = FALSE, row.names = FALSE)
cat("Wrote data/wells_15min.csv, wells_15min_daily.csv, well_15min_summary.csv, gw_salinity_daily.csv\n")
