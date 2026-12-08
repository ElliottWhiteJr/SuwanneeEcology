## =============================================================================
##  BUILD data/hydro_daily.csv: DAILY TRANSECT WATER-LEVEL HINDCAST, 1990-2018
## -----------------------------------------------------------------------------
##  Inputs (not committed):
##    data/Water.csv       daily well water level (cm; 0 = soil surface,
##                         negative = below ground); only columns 1-7 are used:
##                           1 Date   2-3 Lower wells (HL1, HL2)   4-5 Upper wells
##                           (MS1, MS2)   6 Lower mean   7 Upper mean
##                         Wells sit at the beginning and end of each transect.
##    data/gage_daily.csv  from R/fetch_gage_data.R (Wilcox stage and discharge,
##                         Gopher River stage, Cedar Key daily mean water level)
##    data/transect_elevation.csv  land-surface profiles (m NGVD 1929) digitized
##                         from Lewis et al., USGS OFR 01-410, Figs 15, 21, 28
##                         (tools/digitize_transect_profiles.py)
##  Outputs:
##    data/hydro_daily.csv   date, transect, wl_cm, wl_se, frac_flooded, wse_m,
##                           wl_observed_cm, driver_reconstructed, wl_basis
##                           (CFF_HYDRO_OUT renames it, for sensitivity runs)
##    data/hydro_wse_daily.csv  date, transect, wse_start_m, wse_end_m: water-
##                           surface elevation (NGVD29) at each end, so depth at
##                           any distance x is interp(wse) - z(x)
##    data/hydro_model_summary.csv  fit statistics, incl. lag-1 residual
##                           autocorrelation (read by the workflow as hindcast_ar1)
##  Run from the project root:  Rscript R/build_hydro_csv.R
##
##  DATUMS. Water levels in Water.csv: 0 = soil surface at the well, negative =
##  below ground. Transect profiles: m NGVD29. Wilcox gage datum: -0.53 ft NGVD29
##  (USGS). Gopher River: USGS publishes no gage datum, so it is estimated:
##  Cedar Key MSL (1983-2001) = -0.066 m NAVD88 (NOAA) = +0.174 m NGVD29 (taking
##  NGVD29 = NAVD88 + 0.24 m here; CFF_CK_MSL_NGVD_CM overrides), and on low-flow
##  days (Wilcox Q in the lowest 10%) the daily mean river surface at Gopher River
##  is assumed level with Cedar Key. Gopher River datum = median(Cedar Key -
##  Gopher River stage) on those days + 17.4 cm (CFF_GR_DATUM_CM overrides).
##
##  TRANSECT WATER LEVEL. For each day the water-surface elevation (WSE) is
##  interpolated linearly along the transect between its ends; depth(x) =
##  WSE(x) - z(x). Reported per day:
##    wl_cm         profile-mean depth over the sampled stretch (cm; 0 = average
##                  ground surface; Upper sampled from 140 m only)
##    frac_flooded  share of the transect length with depth > 0
##  Hydroperiod in the workflow is the share of days with wl_cm > 0.
##
##   Lower:  each well's WSE (= ground elevation at its end + well level) is
##           regressed on G, G^2, where G = Gopher River stage with its own linear
##           trend removed (referenced to t_ref); days before Gopher River's
##           2007-10 start (and gaps) use a rating on Wilcox discharge and the
##           detrended Cedar Key anomaly (R2 ~0.92). Local sea level rise is added
##           explicitly: + r_SLR * (t - t_ref), 2.13 +/- 0.18 mm/yr by default
##           (CFF_SLR_CM_YR; Cedar Key rose ~4 mm/yr over 1990-2018).
##           End assignment: the well that tracks Gopher River more closely is
##           put at the riverbank end (distance 0 in the report).
##   Middle: no wells. WSE = river level at rkm 19.8, a distance-weighted average
##           of Wilcox (rkm 53.8) and Gopher River (rkm 9.1) in NGVD29, the
##           Gopher River part detrended and given r_SLR as at Lower. Flat across
##           the transect. Assumes floodplain water tracks the river (groundwater
##           lag and below-ground levels are not modelled).
##   Upper:  NOT profile-based yet. The profile ends (upland edge, natural levee)
##           are ~1.9 m NGVD29, which would put the 2017-18 water table at ~1.9 m,
##           above the river at Wilcox 11 km upstream (mean ~1.3 m). The wells are
##           therefore not at those elevations; until their ground elevations are
##           known, Upper keeps the well-referenced level (mean of the two wells,
##           relative to the ground at the wells), regressed on Wilcox stage S, S^2
##           (wl_basis = "wells"). Set upper_well_z_m to the wells' ground
##           elevations (m NGVD29) to switch Upper to the profile.
##
##  wl_se: sqrt(prediction SE^2 + residual SD^2 + (SE of r_SLR * |t - t_ref|)^2
##              + (stage-reconstruction SD * dWSE/dG)^2), averaged over the ends.
## =============================================================================

r_slr_cm_yr    <- as.numeric(Sys.getenv("CFF_SLR_CM_YR", "0.213"))  # local relative SLR,
r_slr_se_cm_yr <- as.numeric(Sys.getenv("CFF_SLR_SE",    "0.018"))  # Cedar Key: 2.13 +/- 0.18 mm/yr
ck_msl_ngvd_cm <- as.numeric(Sys.getenv("CFF_CK_MSL_NGVD_CM", "17.4"))
gr_datum_cm    <- suppressWarnings(as.numeric(Sys.getenv("CFF_GR_DATUM_CM", NA)))
out_name       <- Sys.getenv("CFF_HYDRO_OUT", "hydro_daily.csv")
wilcox_datum_cm <- -0.53 * 30.48                     # USGS, NGVD29
rkm <- c(Wilcox = 53.8, Gopher = 9.1, Middle = 19.8)   # manuscript; Lewis et al. Table 1
len <- c(Upper = 1009.0, Middle = 411.9, Lower = 145.5)
t_ref <- 2017.5                                      # mid-point of the resurvey well records
upper_well_z_m <- c(start = NA, end = NA)            # ground elevation of MS1, MS2 (m NGVD29)

## ---- inputs ----------------------------------------------------------------------
w <- read.csv(file.path("data", "Water.csv"), check.names = FALSE, stringsAsFactors = FALSE)[, 1:7]
names(w) <- c("date", "lk_a", "lk_b", "ms_a", "ms_b", "lk_mean", "ms_mean")
w$date <- as.Date(w$date, "%m/%d/%Y")
for (v in names(w)[-1]) w[[v]] <- suppressWarnings(as.numeric(w[[v]]))
w$lk <- ifelse(!is.na(w$lk_a) & !is.na(w$lk_b), (w$lk_a + w$lk_b) / 2, NA)
w$ms <- ifelse(!is.na(w$ms_a) & !is.na(w$ms_b), (w$ms_a + w$ms_b) / 2, NA)
stopifnot(max(abs(w$lk - w$lk_mean), na.rm = TRUE) < 0.05,     # sheet means are rounded
          max(abs(w$ms - w$ms_mean), na.rm = TRUE) < 0.05)

el <- read.csv(file.path("data", "transect_elevation.csv"))
z_at <- function(tr, x) { e <- el[el$transect == tr, ]; approx(e$dist_m, e$z_ngvd29_m, x, rule = 2, ties = mean)$y }
sampled_from <- c(Upper = 140, Middle = 0, Lower = 0)   # Upper trees sampled from 140 m onward only
grid <- mapply(function(L, a) seq(a, L, length.out = 401), len, sampled_from[names(len)], SIMPLIFY = FALSE)
zg <- mapply(z_at, names(len), grid, SIMPLIFY = FALSE)

g <- read.csv(file.path("data", "gage_daily.csv")); g$date <- as.Date(g$date)
g <- g[order(g$date), ]
g$t <- as.numeric(format(g$date, "%Y")) + (as.numeric(format(g$date, "%j")) - 0.5) / 365.25
g$lq <- log(g$Q_cms)

## Wilcox stage, gaps filled from the stage-discharge rating
ok <- !is.na(g$stage_wr_cm) & !is.na(g$Q_cms)
rating <- smooth.spline(g$lq[ok], g$stage_wr_cm[ok], df = 8)
g$stage_filled <- is.na(g$stage_wr_cm)
g$S <- ifelse(g$stage_filled, predict(rating, g$lq)$y, g$stage_wr_cm)
rating_r2 <- cor(predict(rating, g$lq[ok])$y, g$stage_wr_cm[ok])^2

## Cedar Key: interpolate gaps of <= 3 days; anomaly about its own linear trend
sl <- g$sl_cm; na <- is.na(sl); rl <- rle(na)
ends <- cumsum(rl$lengths); starts <- ends - rl$lengths + 1
fill <- unlist(mapply(function(s, e, v, n) if (v && n <= 3) s:e, starts, ends, rl$values, rl$lengths))
sl_i <- approx(which(!na), sl[!na], xout = seq_along(sl))$y
g$sl_use <- sl; g$sl_use[fill] <- sl_i[fill]
g$ym <- format(g$date, "%Y-%m")
mm <- aggregate(cbind(sl_cm, t) ~ ym, g, mean)
sl_trend <- lm(sl_cm ~ t, mm)
g$sl_anom <- g$sl_use - predict(sl_trend, newdata = g)

## Gopher River datum (NGVD29) and detrended, gap-filled stage G (cm, gage datum)
gr_ok <- !is.na(g$stage_gr_cm) & !is.na(g$sl_cm)
low <- gr_ok & g$Q_cms <= quantile(g$Q_cms[gr_ok], 0.10)
gr_datum_est <- median(g$sl_cm[low] - g$stage_gr_cm[low]) + ck_msl_ngvd_cm
if (is.na(gr_datum_cm)) gr_datum_cm <- gr_datum_est
gr_fit_ok <- !is.na(g$stage_gr_cm) & !is.na(g$sl_anom)
gr_rating <- lm(stage_gr_cm ~ splines::ns(lq, 4) + sl_anom + t, data = g[gr_fit_ok, ])
gr_gamma <- coef(gr_rating)[["t"]]
gr_sigma <- summary(gr_rating)$sigma
gr_res_ar <- acf(resid(gr_rating), plot = FALSE)$acf[2]
g$G_reconstructed <- is.na(g$stage_gr_cm)
g$G <- ifelse(g$G_reconstructed, predict(gr_rating, newdata = transform(g, t = t_ref)),
              g$stage_gr_cm - gr_gamma * (g$t - t_ref))
slr    <- r_slr_cm_yr * (g$t - t_ref)
slr_se <- r_slr_se_cm_yr * abs(g$t - t_ref)

## ---- helpers --------------------------------------------------------------------------
## daily transect summary from end WSEs (m NGVD29) on the profile grid
profile_summary <- function(tr, wse0, wse1) {
  x <- grid[[tr]] / len[[tr]]; z <- zg[[tr]]
  dep <- outer(wse0, 1 - x) + outer(wse1, x) - matrix(z, length(wse0), length(z), byrow = TRUE)
  list(wl_cm = 100 * rowMeans(dep), frac = rowMeans(dep > 0))
}
fit_end <- function(y, driver, nd_driver) {          # quadratic regression of y on the driver
  d <- data.frame(y = y, x = driver)[!is.na(y) & !is.na(driver), ]
  m <- lm(y ~ x + I(x^2), d)
  p <- predict(m, newdata = data.frame(x = nd_driver), se.fit = TRUE)
  list(m = m, fit = p$fit, se = sqrt(p$se.fit^2 + summary(m)$sigma^2), n = nrow(d),
       slope = coef(m)[2] + 2 * coef(m)[3] * nd_driver)
}
cal_rows <- function(y) match(w$date[!is.na(y)], g$date)

## ---- Lower: two wells, profile-based ------------------------------------------------
gw <- merge(g[, c("date", "stage_gr_cm")], w[, c("date", "lk_a", "lk_b")], by = "date")
r_a <- with(gw, cor(lk_a, stage_gr_cm, use = "complete.obs"))
r_b <- with(gw, cor(lk_b, stage_gr_cm, use = "complete.obs"))
lk_river <- if (r_b >= r_a) "lk_b" else "lk_a"; lk_inland <- setdiff(c("lk_a", "lk_b"), lk_river)
z_lo <- c(start = z_at("Lower", 0), end = z_at("Lower", len[["Lower"]]))
Gw <- g$G[match(w$date, g$date)]
cal <- !is.na(w$lk) & !is.na(Gw) & !g$G_reconstructed[match(w$date, g$date)]   # both wells, observed Gopher River stage
e0 <- fit_end(ifelse(cal, 100 * z_lo[["start"]] + w[[lk_river]],  NA), Gw, g$G)
e1 <- fit_end(ifelse(cal, 100 * z_lo[["end"]]   + w[[lk_inland]], NA), Gw, g$G)
wse0 <- (e0$fit + slr) / 100; wse1 <- (e1$fit + slr) / 100
ps <- profile_summary("Lower", wse0, wse1)
rec_se <- ifelse(g$G_reconstructed, abs((e0$slope + e1$slope) / 2) * gr_sigma, 0)
obs_lo <- profile_summary("Lower", (100 * z_lo[["start"]] + w[[lk_river]]) / 100, (100 * z_lo[["end"]] + w[[lk_inland]]) / 100)
lower <- data.frame(date = g$date, transect = "Lower", wl_cm = ps$wl_cm,
                    wl_se = sqrt(((e0$se + e1$se) / 2)^2 + slr_se^2 + rec_se^2),
                    frac_flooded = ps$frac, wse_m = (wse0 + wse1) / 2,
                    wl_observed_cm = obs_lo$wl_cm[match(g$date, w$date)],
                    driver_reconstructed = g$G_reconstructed, wl_basis = "profile")
wse_lo <- data.frame(date = g$date, transect = "Lower", wse_start_m = wse0, wse_end_m = wse1)
res_lo <- (resid(e0$m) + resid(e1$m)) / 2

## ---- Middle: distance-weighted river level, profile-based ------------------------------
w_gr <- (rkm[["Wilcox"]] - rkm[["Middle"]]) / (rkm[["Wilcox"]] - rkm[["Gopher"]])
riv_cm <- (1 - w_gr) * (g$S + wilcox_datum_cm) + w_gr * (g$G + gr_datum_cm + slr)
ps <- profile_summary("Middle", riv_cm / 100, riv_cm / 100)
middle <- data.frame(date = g$date, transect = "Middle", wl_cm = ps$wl_cm,
                     wl_se = sqrt((w_gr * ifelse(g$G_reconstructed, gr_sigma, 0))^2 + (w_gr * slr_se)^2 +
                                  ((1 - w_gr) * ifelse(g$stage_filled, sd(resid(rating)), 0))^2),
                     frac_flooded = ps$frac, wse_m = riv_cm / 100, wl_observed_cm = NA,
                     driver_reconstructed = g$G_reconstructed, wl_basis = "river")
wse_mi <- data.frame(date = g$date, transect = "Middle", wse_start_m = riv_cm / 100, wse_end_m = riv_cm / 100)

## ---- Upper ------------------------------------------------------------------------
Sw <- g$S[match(w$date, g$date)]
if (all(!is.na(upper_well_z_m))) {
  cal <- !is.na(w$ms) & !is.na(Sw)
  u0 <- fit_end(ifelse(cal, 100 * upper_well_z_m[["start"]] + w$ms_a, NA), Sw, g$S)
  u1 <- fit_end(ifelse(cal, 100 * upper_well_z_m[["end"]]   + w$ms_b, NA), Sw, g$S)
  ps <- profile_summary("Upper", u0$fit / 100, u1$fit / 100)
  obs_up <- profile_summary("Upper", (100 * upper_well_z_m[["start"]] + w$ms_a) / 100, (100 * upper_well_z_m[["end"]] + w$ms_b) / 100)
  upper <- data.frame(date = g$date, transect = "Upper", wl_cm = ps$wl_cm,
                      wl_se = (u0$se + u1$se) / 2, frac_flooded = ps$frac, wse_m = (u0$fit + u1$fit) / 200,
                      wl_observed_cm = obs_up$wl_cm[match(g$date, w$date)],
                      driver_reconstructed = g$stage_filled, wl_basis = "profile")
  wse_up <- data.frame(date = g$date, transect = "Upper", wse_start_m = u0$fit / 100, wse_end_m = u1$fit / 100)
  res_up <- (resid(u0$m) + resid(u1$m)) / 2; n_up <- u0$n; r2_up <- NA
} else {
  u <- fit_end(ifelse(!is.na(Sw), w$ms, NA), Sw, g$S)
  upper <- data.frame(date = g$date, transect = "Upper", wl_cm = u$fit, wl_se = u$se,
                      frac_flooded = NA, wse_m = NA, wl_observed_cm = w$ms[match(g$date, w$date)],
                      driver_reconstructed = g$stage_filled, wl_basis = "wells")
  wse_up <- NULL; res_up <- resid(u$m); n_up <- u$n; r2_up <- summary(u$m)$r.squared
}

hydro <- rbind(upper, middle, lower)
hydro <- hydro[!is.na(hydro$wl_cm), ]
wse <- rbind(wse_up, wse_mi, wse_lo); wse <- wse[!is.na(wse$wse_start_m), ]
write.csv(hydro, file.path("data", out_name), row.names = FALSE)
if (out_name == "hydro_daily.csv") write.csv(wse, file.path("data", "hydro_wse_daily.csv"), row.names = FALSE)

r2 <- function(m) summary(m)$r.squared
smry <- data.frame(
  transect = c("Upper", "Middle", "Lower"),
  wl_basis = c(upper$wl_basis[1], "river", "profile"),
  driver = c("Wilcox stage", sprintf("%.3f x Wilcox + %.3f x Gopher River (detrended) + SLR, NGVD29", 1 - w_gr, w_gr),
             sprintf("Gopher River stage (detrended) + SLR; river-end well %s", lk_river)),
  n_cal_days = c(n_up, NA, e0$n),
  r2 = c(r2_up, NA, mean(c(r2(e0$m), r2(e1$m)))),
  lag1_resid_ar = c(acf(res_up, plot = FALSE)$acf[2], gr_res_ar, acf(res_lo, plot = FALSE)$acf[2]),
  pct_days_driver_reconstructed = c(100 * mean(upper$driver_reconstructed), 100 * mean(g$G_reconstructed), 100 * mean(g$G_reconstructed)))
write.csv(smry, file.path("data", "hydro_model_summary.csv"), row.names = FALSE)

cat(sprintf("Wilcox stage: %d days filled from the rating (rating R2 = %.3f)\n", sum(g$stage_filled), rating_r2))
cat(sprintf("Cedar Key: observed 1990-2018 trend %.2f mm/yr (removed; local SLR added back at %.2f +/- %.2f mm/yr)\n",
            10 * coef(sl_trend)[2], 10 * r_slr_cm_yr, 10 * r_slr_se_cm_yr))
cat(sprintf("Gopher River rating (2007-2018): R2 = %.3f, residual SD = %.1f cm, own trend %.2f mm/yr (removed)\n",
            r2(gr_rating), gr_sigma, 10 * gr_gamma))
cat(sprintf("Gopher River datum: %.1f cm NGVD29 (estimated %.1f from %d low-flow days; Cedar Key MSL = %.1f cm NGVD29)\n",
            gr_datum_cm, gr_datum_est, sum(low), ck_msl_ngvd_cm))
cat(sprintf("Middle river level: weight %.3f Gopher River, %.3f Wilcox\n", w_gr, 1 - w_gr))
cat(sprintf("Lower: river-end well = %s (r with Gopher River %.2f vs %.2f); end ground %.2f / %.2f m, profile mean %.2f m; R2 %.3f / %.3f\n",
            lk_river, max(r_a, r_b), min(r_a, r_b), z_lo[1], z_lo[2], mean(zg$Lower), r2(e0$m), r2(e1$m)))
if (upper$wl_basis[1] == "wells") cat("Upper: well-referenced (ground elevation of the wells unknown)\n")
cat("\nWrote", file.path("data", out_name), "\n"); print(smry, digits = 3, row.names = FALSE)
cat("\nHindcast 1990-2018: mean +/- SD of wl_cm, hydroperiod (share of days wl_cm > 0), mean share of transect flooded:\n")
print(do.call(rbind, lapply(split(hydro, hydro$transect), function(h) data.frame(
  transect = h$transect[1], basis = h$wl_basis[1], days = nrow(h), mean_cm = round(mean(h$wl_cm), 1), sd_cm = round(sd(h$wl_cm), 1),
  hydroperiod = round(mean(h$wl_cm > 0), 2), frac_flooded = round(mean(h$frac_flooded), 2),
  mean_se_cm = round(mean(h$wl_se), 1)))), row.names = FALSE)
ob <- hydro[!is.na(hydro$wl_observed_cm), ]
if (nrow(ob)) { cat("\nCalibration days, observed vs hindcast wl_cm:\n")
  print(do.call(rbind, lapply(split(ob, ob$transect), function(h) data.frame(transect = h$transect[1], days = nrow(h),
    obs_mean = round(mean(h$wl_observed_cm), 1), hind_mean = round(mean(h$wl_cm), 1),
    obs_hp = round(mean(h$wl_observed_cm > 0), 2), hind_hp = round(mean(h$wl_cm > 0), 2)))), row.names = FALSE) }
