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
##    data/well_positions.csv  well distance along the line and ground elevation
##                         from the profile (R/build_geometry.R; the wells have no
##                         surveyed elevation)
##  Outputs:
##    data/hydro_daily.csv   date, transect, wl_cm, wl_se, frac_flooded, wse_m,
##                           wl_observed_cm, driver_reconstructed, wl_basis,
##                           driver_extrapolated (driver outside its calibration
##                           range; FALSE at Middle, which has no fitted curve)
##                           (CFF_HYDRO_OUT renames it, for sensitivity runs)
##    data/hydro_wse_daily.csv  date, transect, well1, d1_m, wse1_m, well2, d2_m,
##                           wse2_m: water-surface elevation (m NGVD29) at each
##                           well; depth at distance x = WSE(x) - z(x), with WSE
##                           linear between d1 and d2 and flat beyond them
##    data/hydro_model_summary.csv  fit statistics, incl. lag-1 residual
##                           autocorrelation (read by the workflow as hindcast_ar1)
##  Run from the project root:  Rscript R/build_hydro_csv.R
##
##  DATUMS. Water levels in Water.csv: 0 = soil surface at the well, negative =
##  below ground. Transect profiles: m NGVD29. Wilcox gage datum: -0.53 ft NGVD29
##  (USGS). Gopher River: USGS publishes no gage datum, so it is estimated:
##  Cedar Key MSL (1983-2001) = -0.066 m NAVD88 (NOAA) = +0.125 m NGVD29, taking
##  NGVD29 = NAVD88 + 0.19 m: SRWMD's map of the NGVD29-NAVD88 difference puts the
##  lower Suwannee stations at -7 to -8 inches, the shift where the profiles were
##  surveyed (was 0.24 m, +0.174; CFF_CK_MSL_NGVD_CM overrides), and on low-flow
##  days (Wilcox Q in the lowest 10%) the daily mean river surface at Gopher River
##  is assumed level with Cedar Key. Gopher River datum = median(Cedar Key -
##  Gopher River stage) on those days + 12.5 cm (CFF_GR_DATUM_CM overrides).
##
##  TRANSECT WATER LEVEL. For each day the water-surface elevation (WSE) is
##  interpolated linearly between the two wells and held flat beyond them;
##  depth(x) = WSE(x) - z(x). Reported per day:
##    wl_cm         profile-mean depth over the sampled stretch (cm; 0 = average
##                  ground surface; Upper sampled from 140 m only)
##    frac_flooded  share of the transect length with depth > 0
##  Hydroperiod in the workflow is the share of days with wl_cm > 0.
##
##   Lower:  HL1 near marker 161 (28.7 m), HL2 near marker 165 (145.5 m, the
##           inland end). Each well's WSE (= profile ground elevation at the
##           well + well level) is
##           regressed on G, G^2, where G = Gopher River stage with its own linear
##           trend removed (referenced to t_ref); days before Gopher River's
##           2007-10 start (and gaps) use a rating on Wilcox discharge and the
##           detrended Cedar Key anomaly (R2 ~0.92). Local sea level rise is added
##           explicitly: + r_SLR * (t - t_ref), 2.13 +/- 0.18 mm/yr by default
##           (CFF_SLR_CM_YR; Cedar Key rose ~4 mm/yr over 1990-2018).
##   Middle: no wells. The swamp holds water above the river's daily mean (Light
##           et al. 2002, PP 1656-A, app. III: the pool at 95 m stood at 0.52-0.89 m
##           while the river's daily mean was 0.31-0.65 m), so the river's daily
##           HIGH drives it. H = daily high at rkm 19.8, interpolated as in Light
##           et al. (table 4) between the nearest tidal gages: Fowlers Bluff (rkm
##           24.5, USGS 02323590, 15-min 2009-16) and Gopher River (rkm 9.1), each
##           detrended, gap-filled from discharge and Cedar Key, and given r_SLR.
##           Fowlers Bluff has no published datum: it is set so the 1990-99 median
##           daily high at TK is Light's 0.78 m (app. I; CFF_FB_DATUM_CM overrides).
##           CFF_MIDDLE_RIVER=wilcox uses Wilcox stage (rkm 53.8, no tide) instead
##           of Fowlers Bluff, as before. The
##           floodplain response comes from the Lower wells: depth below ground at
##           each Lower well regressed on (local daily high - ground), a natural
##           spline with 4 df (retention curve). Middle WSE = z_ref + curve(H - z_ref)
##           + offset, flat across the line, with z_ref the median ground of the
##           line. The offset is the mean of Light's pool readings at 95 m minus
##           that prediction (CFF_MIDDLE_OFFSET_CM overrides; 0 without
##           data/light_app3_obs.csv). Light's soil observations at Middle are not
##           used in the fit and serve as the check (tools/transcribe_light_app3.py).
##   Lower high tide: river_hi_m in hydro_wse_daily.csv = Gopher River daily high
##           (detrended + r_SLR) + datum + offset (CFF_LK_HI_OFFSET_CM, else the
##           15-min well calibration in data/well_15min_summary.csv, else -5 cm:
##           Light app. I median daily high 0.68 m at Gopher River, 0.62 m at Upper
##           West Pass, the Lower transect lies between). R/build_block_hydro.R
##           uses it for high-tide flooding, which daily means miss.
##   Cedar Key gaps (1995-98, 2000, 2003-04; ~440 days): the Gopher River ratings
##           fall back to Wilcox discharge and trend alone (driver_reconstructed,
##           larger SE).
##   Upper:  as Lower, with Wilcox stage S as the driver, once MS1 and MS2 are
##           placed in data/well_positions.csv. Until then Upper keeps the
##           well-referenced level (mean of the two wells, relative to the ground
##           at the wells; wl_basis = "wells"). The profile ends (upland edge,
##           natural levee, ~1.9 m) cannot be the well sites: that would put the
##           2017-18 water table above the river at Wilcox upstream.
##           Well ground is lowered by the mean residual against Light et al.'s
##           18 pool readings (1997-99; -11.1 cm), taken as a datum error at
##           the unsurveyed wells (CFF_UPPER_OFFSET_CM overrides; 0 = profile).
##   Lower high tide in hydro_daily.csv: wl_hi_cm, frac_flooded_hi (water =
##           max(WSE, river daily high)); the workflow uses it for Lower.
##
##  wl_se: sqrt(prediction SE^2 + residual SD^2 + (SE of r_SLR * |t - t_ref|)^2
##              + (stage-reconstruction SD * dWSE/dG)^2), averaged over the ends.
## =============================================================================

r_slr_cm_yr    <- as.numeric(Sys.getenv("CFF_SLR_CM_YR", "0.213"))  # local relative SLR,
r_slr_se_cm_yr <- as.numeric(Sys.getenv("CFF_SLR_SE",    "0.018"))  # Cedar Key: 2.13 +/- 0.18 mm/yr
ck_msl_ngvd_cm <- as.numeric(Sys.getenv("CFF_CK_MSL_NGVD_CM", "12.5"))
gr_datum_cm    <- suppressWarnings(as.numeric(Sys.getenv("CFF_GR_DATUM_CM", NA)))
mid_offset_cm  <- suppressWarnings(as.numeric(Sys.getenv("CFF_MIDDLE_OFFSET_CM", NA)))
up_offset_cm   <- suppressWarnings(as.numeric(Sys.getenv("CFF_UPPER_OFFSET_CM", NA)))
## Lower high-tide offset (local daily high = Gopher River daily high + offset):
## CFF_LK_HI_OFFSET_CM, else the 15-min well calibration (R/build_well_15min.R,
## data/well_15min_summary.csv: the offset at which "river high above ground"
## best matches the wells' own daily maximum above ground), else -5 cm.
lk_hi_offset_cm <- suppressWarnings(as.numeric(Sys.getenv("CFF_LK_HI_OFFSET_CM", NA)))
lk_hi_offset_src <- "CFF_LK_HI_OFFSET_CM"
if (is.na(lk_hi_offset_cm)) {
  f15 <- file.path("data", "well_15min_summary.csv")
  v15 <- if (file.exists(f15)) { q <- read.csv(f15, stringsAsFactors = FALSE); as.numeric(q$value[q$key == "lk_hi_offset_cm"]) } else numeric(0)
  if (length(v15) == 1 && !is.na(v15)) { lk_hi_offset_cm <- v15; lk_hi_offset_src <- "15-min well calibration" }
  else { lk_hi_offset_cm <- -5; lk_hi_offset_src <- "default (Light app. I)" }
}
cat(sprintf("Lower high-tide offset: %+.1f cm (%s)\n", lk_hi_offset_cm, lk_hi_offset_src))
mid_river      <- Sys.getenv("CFF_MIDDLE_RIVER", "fowlers")   # "fowlers" (Light et al. method) or "wilcox"
fb_datum_cm    <- suppressWarnings(as.numeric(Sys.getenv("CFF_FB_DATUM_CM", NA)))
light_tk_mdh_cm <- 78    # Light et al. 2002 app. I: median daily high at TK (rkm 19.90), 1986-99, m above sea level x 100
out_name       <- Sys.getenv("CFF_HYDRO_OUT", "hydro_daily.csv")
wilcox_datum_cm <- -0.53 * 30.48                     # USGS, NGVD29
rkm <- c(Wilcox = 53.8, Gopher = 9.1, Middle = 19.8)   # manuscript; Lewis et al. Table 1
len <- c(Upper = 1009.0, Middle = 411.9, Lower = 145.5)
t_ref <- 2017.5                                      # mid-point of the resurvey well records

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

## Wilcox stage, gaps filled from the stage-discharge rating. 1999-09-01 to
## 09-28 is published (approved) about 0.7 m below the rating at steady
## discharge and jumps back on 09-29; Light et al. 2002 (app. III) give normal
## stage at Upper on 1999-09-08, so those days are treated as missing.
wilcox_bad <- g$date >= as.Date("1999-09-01") & g$date <= as.Date("1999-09-28")
g$stage_wr_cm[wilcox_bad] <- NA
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
gr_rating0 <- lm(stage_gr_cm ~ splines::ns(lq, 4) + t, data = g[gr_fit_ok, ])   # fallback: Cedar Key missing
gr_sigma0 <- summary(gr_rating0)$sigma
g$G_reconstructed <- is.na(g$stage_gr_cm)
pr  <- predict(gr_rating,  newdata = transform(g, t = t_ref))
pr0 <- predict(gr_rating0, newdata = transform(g, t = t_ref))
g$G_notide <- g$G_reconstructed & is.na(pr)
g$G <- ifelse(g$G_reconstructed, ifelse(g$G_notide, pr0, pr), g$stage_gr_cm - gr_gamma * (g$t - t_ref))
g$G_sd <- ifelse(g$G_notide, gr_sigma0, ifelse(g$G_reconstructed, gr_sigma, 0))

## Gopher River daily HIGH (cm, gage datum), detrended and gap-filled the same way,
## with the Cedar Key daily high anomaly as the tide term
g$sl_hi_anom <- g$sl_hi_cm - predict(sl_trend, newdata = g)
hi_ok <- !is.na(g$stage_gr_hi_cm) & !is.na(g$sl_hi_anom) & !is.na(g$sl_anom)
hi_rating  <- lm(stage_gr_hi_cm ~ splines::ns(lq, 4) + sl_hi_anom + sl_anom + t, data = g[hi_ok, ])
hi_rating0 <- lm(stage_gr_hi_cm ~ splines::ns(lq, 4) + t, data = g[hi_ok, ])
hi_gamma <- coef(hi_rating)[["t"]]
g$H_reconstructed <- is.na(g$stage_gr_hi_cm)
ph  <- predict(hi_rating,  newdata = transform(g, t = t_ref))
ph0 <- predict(hi_rating0, newdata = transform(g, t = t_ref))
g$H_notide <- g$H_reconstructed & is.na(ph)
g$Gh <- ifelse(g$H_reconstructed, ifelse(g$H_notide, ph0, ph), g$stage_gr_hi_cm - hi_gamma * (g$t - t_ref))
g$Gh_sd <- ifelse(g$H_notide, summary(hi_rating0)$sigma, ifelse(g$H_reconstructed, summary(hi_rating)$sigma, 0))

## Fowlers Bluff (rkm 24.5) daily high, 2009-16, detrended and gap-filled the same way
fb_ok <- !is.na(g$stage_fb_hi_cm) & !is.na(g$sl_hi_anom) & !is.na(g$sl_anom)
fb_rating  <- lm(stage_fb_hi_cm ~ splines::ns(lq, 4) + sl_hi_anom + sl_anom + t, data = g[fb_ok, ])
fb_rating0 <- lm(stage_fb_hi_cm ~ splines::ns(lq, 4) + t, data = g[!is.na(g$stage_fb_hi_cm), ])
fb_gamma <- coef(fb_rating)[["t"]]
g$F_reconstructed <- is.na(g$stage_fb_hi_cm)
pf  <- predict(fb_rating,  newdata = transform(g, t = t_ref))
pf0 <- predict(fb_rating0, newdata = transform(g, t = t_ref))
g$Fh <- ifelse(g$F_reconstructed, ifelse(is.na(pf), pf0, pf), g$stage_fb_hi_cm - fb_gamma * (g$t - t_ref))
g$Fh_sd <- ifelse(!g$F_reconstructed, 0, ifelse(is.na(pf), summary(fb_rating0)$sigma, summary(fb_rating)$sigma))
slr    <- r_slr_cm_yr * (g$t - t_ref)
slr_se <- r_slr_se_cm_yr * abs(g$t - t_ref)

## ---- helpers --------------------------------------------------------------------------
## Daily transect summary on the profile grid. WSE (m NGVD29) is linear between
## the two wells at distances d1 < d2 and flat beyond them.
profile_summary <- function(tr, wse1, wse2, d1 = 0, d2 = len[[tr]]) {
  f <- pmin(1, pmax(0, (grid[[tr]] - d1) / (d2 - d1)))
  z <- zg[[tr]]
  dep <- outer(wse1, 1 - f) + outer(wse2, f) - matrix(z, length(wse1), length(z), byrow = TRUE)
  list(wl_cm = 100 * rowMeans(dep), frac = rowMeans(dep > 0))
}
## TRUE where the driver lies outside the range it was calibrated on (the
## quadratic is then extrapolated; at Upper it turns up below S ~ 52 cm and
## overshoots the river above the calibrated maximum)
outside_cal <- function(y, driver, nd_driver) {
  r <- range(driver[!is.na(y) & !is.na(driver)]); nd_driver < r[1] | nd_driver > r[2]
}
fit_end <- function(y, driver, nd_driver) {          # quadratic regression of y on the driver
  d <- data.frame(y = y, x = driver)[!is.na(y) & !is.na(driver), ]
  m <- lm(y ~ x + I(x^2), d)
  p <- predict(m, newdata = data.frame(x = nd_driver), se.fit = TRUE)
  list(m = m, fit = p$fit, se = sqrt(p$se.fit^2 + summary(m)$sigma^2), n = nrow(d),
       slope = coef(m)[2] + 2 * coef(m)[3] * nd_driver)
}

## Well positions from R/build_geometry.R (data/well_positions.csv): distance
## along the line and ground elevation from the profile. Water.csv columns:
## lk_a = HL1, lk_b = HL2, ms_a = MS1, ms_b = MS2.
wp_file <- file.path("data", "well_positions.csv")
wp <- if (file.exists(wp_file)) read.csv(wp_file, stringsAsFactors = FALSE) else NULL
well_pos <- function(tr, wells) {
  if (is.null(wp)) return(NULL)
  r <- wp[match(wells, wp$well), ]
  if (any(is.na(r$dist_m)) || any(r$transect != tr)) return(NULL)
  data.frame(well = wells, dist_m = r$dist_m, z_m = r$z_ground_ngvd29_m)
}

## ---- Lower: two wells at their surveyed positions ------------------------------------
pos_lo <- well_pos("Lower", c("HL1", "HL2"))
if (is.null(pos_lo)) stop("Lower well positions missing: enter HL1/HL2 in data/well_locations.csv and run R/build_geometry.R")
Gw <- g$G[match(w$date, g$date)]
cal <- !is.na(w$lk) & !is.na(Gw) & !g$G_reconstructed[match(w$date, g$date)]   # both wells, observed Gopher River stage
e1 <- fit_end(ifelse(cal, 100 * pos_lo$z_m[1] + w$lk_a, NA), Gw, g$G)   # HL1
e2 <- fit_end(ifelse(cal, 100 * pos_lo$z_m[2] + w$lk_b, NA), Gw, g$G)   # HL2
wse1 <- (e1$fit + slr) / 100; wse2 <- (e2$fit + slr) / 100
ps <- profile_summary("Lower", wse1, wse2, pos_lo$dist_m[1], pos_lo$dist_m[2])
rec_se <- abs((e1$slope + e2$slope) / 2) * g$G_sd
obs_lo <- profile_summary("Lower", pos_lo$z_m[1] + w$lk_a / 100, pos_lo$z_m[2] + w$lk_b / 100,
                          pos_lo$dist_m[1], pos_lo$dist_m[2])
lower <- data.frame(date = g$date, transect = "Lower", wl_cm = ps$wl_cm,
                    wl_se = sqrt(((e1$se + e2$se) / 2)^2 + slr_se^2 + rec_se^2),
                    frac_flooded = ps$frac, wse_m = (wse1 + wse2) / 2,
                    wl_observed_cm = obs_lo$wl_cm[match(g$date, w$date)],
                    driver_reconstructed = g$G_reconstructed, wl_basis = "profile",
                    driver_extrapolated = outside_cal(ifelse(cal, w$lk, NA), Gw, g$G))
lk_hi_cm <- g$Gh + gr_datum_cm + slr + lk_hi_offset_cm          # local daily high, cm NGVD29
## Lower at the day's high tide: water = max(well-interpolated WSE, river daily high)
f_lo <- pmin(1, pmax(0, (grid$Lower - pos_lo$dist_m[1]) / diff(pos_lo$dist_m)))
dep_hi <- pmax(outer(wse1, 1 - f_lo) + outer(wse2, f_lo), lk_hi_cm / 100) -
  matrix(zg$Lower, length(wse1), length(zg$Lower), byrow = TRUE)
lower$wl_hi_cm <- 100 * rowMeans(dep_hi); lower$frac_flooded_hi <- rowMeans(dep_hi > 0)
wse_lo <- data.frame(date = g$date, transect = "Lower", well1 = "HL1", d1_m = pos_lo$dist_m[1], wse1_m = wse1,
                     well2 = "HL2", d2_m = pos_lo$dist_m[2], wse2_m = wse2, river_hi_m = lk_hi_cm / 100)

## Floodplain retention curve from the Lower wells: depth below ground (cm) at
## each well against (local daily high - ground), pooled over HL1 and HL2
Hw <- lk_hi_cm[match(w$date, g$date)]
cal_h <- cal & !g$H_reconstructed[match(w$date, g$date)]
ret <- rbind(data.frame(rel = Hw - 100 * pos_lo$z_m[1], dep = w$lk_a)[cal_h, ],
             data.frame(rel = Hw - 100 * pos_lo$z_m[2], dep = w$lk_b)[cal_h, ])
ret <- ret[!is.na(ret$rel) & !is.na(ret$dep), ]
ret_fit <- lm(dep ~ splines::ns(rel, 4), ret)
ret_sigma <- summary(ret_fit)$sigma
res_lo <- (resid(e1$m) + resid(e2$m)) / 2
cor_gr <- c(HL1 = cor(w$lk_a[cal], Gw[cal]), HL2 = cor(w$lk_b[cal], Gw[cal]))

## ---- Middle: distance-weighted river level, profile-based ------------------------------
w_gr <- (rkm[["Wilcox"]] - rkm[["Middle"]]) / (rkm[["Wilcox"]] - rkm[["Gopher"]])
riv_cm <- (1 - w_gr) * (g$S + wilcox_datum_cm) + w_gr * (g$G + gr_datum_cm + slr)       # daily mean
p90 <- g$date >= as.Date("1990-01-01") & g$date <= as.Date("1999-12-31")
if (mid_river == "fowlers") {
  ## Light et al. (2002, table 4) estimated TK daily highs by linear interpolation between the
  ## nearest tidal gages up- and downstream. Here: Fowlers Bluff (rkm 24.5) and Gopher River.
  ## Fowlers Bluff has no published datum; it is set so the 1990-99 median daily high at TK
  ## equals Light's 0.78 m (app. I, 1986-99). Light's MMH (0.96 m) and MDL (0.10 m) are checks.
  w_fb <- (24.5 - rkm[["Middle"]]) / (24.5 - rkm[["Gopher"]])                 # weight on Gopher River
  gr_hi_ngvd <- g$Gh + gr_datum_cm + slr
  tk_at <- function(d) (1 - w_fb) * (g$Fh + d + slr) + w_fb * gr_hi_ngvd
  fb_datum_src <- "CFF_FB_DATUM_CM"
  if (is.na(fb_datum_cm)) { fb_datum_cm <- uniroot(function(d) median(tk_at(d)[p90]) - light_tk_mdh_cm, c(-300, 300))$root
                            fb_datum_src <- "fitted to Light's TK median daily high" }
  hi_mi_cm <- tk_at(fb_datum_cm)
  hi_sd <- sqrt(((1 - w_fb) * g$Fh_sd)^2 + (w_fb * g$Gh_sd)^2)
  hi_rec <- g$F_reconstructed | g$H_reconstructed
} else {
  w_fb <- NA; fb_datum_src <- "not used"
  hi_mi_cm <- (1 - w_gr) * (g$S + wilcox_datum_cm) + w_gr * (g$Gh + gr_datum_cm + slr)    # daily high
  hi_sd <- sqrt((w_gr * g$Gh_sd)^2 + ((1 - w_gr) * ifelse(g$stage_filled, sd(resid(rating)), 0))^2)
  hi_rec <- g$H_reconstructed
}
tk_mmh <- median(tapply(hi_mi_cm[p90], format(g$date[p90], "%Y-%m"), max))
z_ref <- median(zg$Middle)
rel_mi <- hi_mi_cm - 100 * z_ref
wse_mi0 <- z_ref + predict(ret_fit, newdata = data.frame(rel = rel_mi)) / 100
## offset from Light et al. pool readings at 95 m (1997-99)
light_file <- file.path("data", "light_app3_obs.csv"); off_n <- 0; off_se <- 0; off_src <- "none (0)"
if (!is.na(mid_offset_cm)) { off_src <- "CFF_MIDDLE_OFFSET_CM"
} else if (file.exists(light_file)) {
  lo <- read.csv(light_file, stringsAsFactors = FALSE)
  lo <- lo[lo$site == "TK" & lo$kind == "wse" & lo$dist_m == 95 & !is.na(lo$wse_m), ]
  lo <- aggregate(wse_m ~ date, lo, mean)
  r_off <- 100 * (lo$wse_m - wse_mi0[match(as.Date(lo$date), g$date)]); r_off <- r_off[!is.na(r_off)]
  mid_offset_cm <- mean(r_off); off_n <- length(r_off); off_se <- sd(r_off) / sqrt(off_n)
  off_src <- sprintf("Light et al. pool at 95 m, %d days", off_n)
} else mid_offset_cm <- 0
wse_mi <- wse_mi0 + mid_offset_cm / 100
ps <- profile_summary("Middle", wse_mi, wse_mi)
middle <- data.frame(date = g$date, transect = "Middle", wl_cm = ps$wl_cm,
                     wl_se = sqrt(ret_sigma^2 + off_se^2 + hi_sd^2 + slr_se^2),
                     frac_flooded = ps$frac, wse_m = wse_mi, wl_observed_cm = NA,
                     driver_reconstructed = hi_rec, wl_basis = "transfer",
                     driver_extrapolated = rel_mi < min(ret$rel) | rel_mi > max(ret$rel))
wse_mi <- data.frame(date = g$date, transect = "Middle", well1 = "river", d1_m = 0, wse1_m = wse_mi,
                     well2 = "river", d2_m = len[["Middle"]], wse2_m = wse_mi, river_hi_m = hi_mi_cm / 100)

## ---- Upper ------------------------------------------------------------------------
Sw <- g$S[match(w$date, g$date)]
pos_up <- well_pos("Upper", c("MS1", "MS2"))
if (!is.null(pos_up)) {
  if (pos_up$dist_m[1] > pos_up$dist_m[2]) stop("expected MS1 upstream of MS2 along the line")
  cal <- !is.na(w$ms) & !is.na(Sw)
  u1 <- fit_end(ifelse(cal, 100 * pos_up$z_m[1] + w$ms_a, NA), Sw, g$S)
  u2 <- fit_end(ifelse(cal, 100 * pos_up$z_m[2] + w$ms_b, NA), Sw, g$S)
  ## Well ground-elevation adjustment from Light et al.'s 1997-99 pool readings
  ## at 307.9, 755 and 932 m (app. III): the profile ground at the wells puts
  ## the hindcast ~11 cm above every pool reading, at all stages. The wells
  ## have no surveyed elevation and the ground within 10 m of them varies by
  ## 0.1-0.45 m, so the bias is taken as a datum error at the wells and both
  ## the hindcast and the observed well WSE are shifted by it (no trend added).
  up_off_n <- 0; up_off_se <- 0; up_off_src <- "none (0)"
  if (!is.na(up_offset_cm)) { up_off_src <- "CFF_UPPER_OFFSET_CM"
  } else if (file.exists(file.path("data", "light_app3_obs.csv"))) {
    lu <- read.csv(file.path("data", "light_app3_obs.csv"), stringsAsFactors = FALSE)
    lu <- lu[lu$site == "MS" & lu$kind == "wse" & !is.na(lu$wse_m), ]
    iu <- match(as.Date(lu$date), g$date); fu <- pmin(1, pmax(0, (lu$dist_m - pos_up$dist_m[1]) / diff(pos_up$dist_m)))
    r_up <- 100 * lu$wse_m - (u1$fit[iu] * (1 - fu) + u2$fit[iu] * fu); r_up <- r_up[!is.na(r_up)]
    up_offset_cm <- mean(r_up); up_off_n <- length(r_up); up_off_se <- sd(r_up) / sqrt(up_off_n)
    up_off_src <- sprintf("Light et al. pools at 307.9/755/932 m, %d readings", up_off_n)
  } else up_offset_cm <- 0
  u1$fit <- u1$fit + up_offset_cm; u2$fit <- u2$fit + up_offset_cm
  zu <- pos_up$z_m + up_offset_cm / 100                     # adjusted well ground, m NGVD29
  ps <- profile_summary("Upper", u1$fit / 100, u2$fit / 100, pos_up$dist_m[1], pos_up$dist_m[2])
  obs_up <- profile_summary("Upper", zu[1] + w$ms_a / 100, zu[2] + w$ms_b / 100,
                            pos_up$dist_m[1], pos_up$dist_m[2])
  upper <- data.frame(date = g$date, transect = "Upper", wl_cm = ps$wl_cm,
                      wl_se = sqrt(((u1$se + u2$se) / 2)^2 + up_off_se^2), frac_flooded = ps$frac, wse_m = (u1$fit + u2$fit) / 200,
                      wl_observed_cm = obs_up$wl_cm[match(g$date, w$date)],
                      driver_reconstructed = g$stage_filled, wl_basis = "profile",
                      driver_extrapolated = outside_cal(ifelse(cal, w$ms, NA), Sw, g$S))
  wse_up <- data.frame(date = g$date, transect = "Upper", well1 = "MS1", d1_m = pos_up$dist_m[1], wse1_m = u1$fit / 100,
                       well2 = "MS2", d2_m = pos_up$dist_m[2], wse2_m = u2$fit / 100, river_hi_m = NA)
  res_up <- (resid(u1$m) + resid(u2$m)) / 2; n_up <- u1$n; r2_up <- mean(c(summary(u1$m)$r.squared, summary(u2$m)$r.squared))
} else {
  u <- fit_end(ifelse(!is.na(Sw), w$ms, NA), Sw, g$S)
  upper <- data.frame(date = g$date, transect = "Upper", wl_cm = u$fit, wl_se = u$se,
                      frac_flooded = NA, wse_m = NA, wl_observed_cm = w$ms[match(g$date, w$date)],
                      driver_reconstructed = g$stage_filled, wl_basis = "wells",
                      driver_extrapolated = outside_cal(w$ms, Sw, g$S))
  wse_up <- NULL; res_up <- resid(u$m); n_up <- u$n; r2_up <- summary(u$m)$r.squared
}

for (nm in c("wl_hi_cm", "frac_flooded_hi")) { upper[[nm]] <- NA_real_; middle[[nm]] <- NA_real_ }
hydro <- rbind(upper, middle, lower)
hydro <- hydro[!is.na(hydro$wl_cm), ]
wse <- rbind(wse_up, wse_mi, wse_lo); wse <- wse[!is.na(wse$wse1_m), ]
write.csv(hydro, file.path("data", out_name), row.names = FALSE)
if (out_name == "hydro_daily.csv") write.csv(wse, file.path("data", "hydro_wse_daily.csv"), row.names = FALSE)

r2 <- function(m) summary(m)$r.squared
smry <- data.frame(
  transect = c("Upper", "Middle", "Lower"),
  wl_basis = c(upper$wl_basis[1], "transfer", "profile"),
  driver = c("Wilcox stage", if (mid_river == "fowlers") sprintf("daily high %.3f x Fowlers Bluff + %.3f x Gopher River (detrended) + SLR; Lower retention curve + %.1f cm offset", 1 - w_fb, w_fb, mid_offset_cm) else sprintf("daily high %.3f x Wilcox + %.3f x Gopher River high (detrended) + SLR; Lower retention curve + %.1f cm offset", 1 - w_gr, w_gr, mid_offset_cm),
             sprintf("Gopher River stage (detrended) + SLR; HL1 at %.1f m, HL2 at %.1f m", pos_lo$dist_m[1], pos_lo$dist_m[2])),
  n_cal_days = c(n_up, off_n, e1$n),
  r2 = c(r2_up, summary(ret_fit)$r.squared, mean(c(r2(e1$m), r2(e2$m)))),
  lag1_resid_ar = c(acf(res_up, plot = FALSE)$acf[2], gr_res_ar, acf(res_lo, plot = FALSE)$acf[2]),
  well_ground_adj_cm = c(if (is.null(pos_up) || is.na(up_offset_cm)) 0 else up_offset_cm, NA, 0),
  pct_days_driver_reconstructed = c(100 * mean(upper$driver_reconstructed), 100 * mean(hi_rec), 100 * mean(g$G_reconstructed)),
  lk_hi_offset_cm = c(NA, NA, lk_hi_offset_cm))
write.csv(smry, file.path("data", "hydro_model_summary.csv"), row.names = FALSE)

cat(sprintf("Wilcox stage: %d days filled from the rating (rating R2 = %.3f)\n", sum(g$stage_filled), rating_r2))
cat(sprintf("Cedar Key: observed 1990-2018 trend %.2f mm/yr (removed; local SLR added back at %.2f +/- %.2f mm/yr)\n",
            10 * coef(sl_trend)[2], 10 * r_slr_cm_yr, 10 * r_slr_se_cm_yr))
cat(sprintf("Gopher River rating (2007-2018): R2 = %.3f, residual SD = %.1f cm, own trend %.2f mm/yr (removed)\n",
            r2(gr_rating), gr_sigma, 10 * gr_gamma))
cat(sprintf("Gopher River datum: %.1f cm NGVD29 (estimated %.1f from %d low-flow days; Cedar Key MSL = %.1f cm NGVD29)\n",
            gr_datum_cm, gr_datum_est, sum(low), ck_msl_ngvd_cm))
cat(sprintf("Gopher River daily-high rating: R2 = %.3f, residual SD = %.1f cm; %d days without Cedar Key use discharge only (SD %.1f / %.1f cm mean / high)\n",
            r2(hi_rating), summary(hi_rating)$sigma, sum(g$G_notide), gr_sigma0, summary(hi_rating0)$sigma))
if (mid_river == "fowlers") cat(sprintf("Fowlers Bluff daily-high rating (2009-16): R2 = %.3f, SD %.1f cm; datum %.1f cm NGVD29 (%s); TK 1990-99 median daily high %.1f, monthly high %.1f cm (Light 78, 96)\n",
            summary(fb_rating)$r.squared, summary(fb_rating)$sigma, fb_datum_cm, fb_datum_src, median(hi_mi_cm[p90]), tk_mmh))
cat(sprintf("Middle (%s): daily high weight %.3f Gopher River, %.3f Wilcox; retention curve from %d Lower well-days (R2 %.3f, SD %.1f cm); z_ref %.3f m; offset %.1f +/- %.1f cm (%s)\n",
            mid_river, ifelse(mid_river == "fowlers", w_fb, w_gr), ifelse(mid_river == "fowlers", 0, 1 - w_gr), nrow(ret), summary(ret_fit)$r.squared, ret_sigma, z_ref, mid_offset_cm, off_se, off_src))
cat(sprintf("Lower: HL1 at %.1f m (ground %.2f m), HL2 at %.1f m (ground %.2f m); profile mean %.2f m; R2 %.3f / %.3f; r with Gopher River %.2f / %.2f\n",
            pos_lo$dist_m[1], pos_lo$z_m[1], pos_lo$dist_m[2], pos_lo$z_m[2], mean(zg$Lower), r2(e1$m), r2(e2$m), cor_gr[1], cor_gr[2]))
if (upper$wl_basis[1] == "wells") cat("Upper: well-referenced (MS1/MS2 positions not yet entered)\n") else
  cat(sprintf("Upper: well ground adjusted %.1f +/- %.1f cm (%s); MS1 %.3f m, MS2 %.3f m\n", up_offset_cm, up_off_se, up_off_src, zu[1], zu[2]))
cat(sprintf("Lower at high tide: profile-mean depth %.1f cm, hydroperiod %.2f (daily mean: %.2f)\n",
            mean(lower$wl_hi_cm), mean(lower$wl_hi_cm > 0), mean(lower$wl_cm > 0)))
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
