## =============================================================================
##  BUILD data/hydro_daily.csv: DAILY TRANSECT WATER-LEVEL HINDCAST, 1990-2018
## -----------------------------------------------------------------------------
##  Inputs (not committed):
##    data/Water.csv       daily transect water level (cm, relative to ground);
##                         only columns 1-7 are used:
##                           1 Date   2-3 Lower wells (HL1, HL2; opposite ends)
##                           4-5 Upper wells (MS1, MS2; opposite ends)
##                           6 Lower mean   7 Upper mean
##    data/gage_daily.csv  from R/fetch_gage_data.R (Wilcox stage and discharge,
##                         Cedar Key daily mean water level)
##  Outputs:
##    data/hydro_daily.csv        date, transect, wl_cm, wl_se, wl_observed_cm
##                                (CFF_HYDRO_OUT renames it, for sensitivity runs)
##    data/hydro_model_summary.csv  fit statistics, incl. the lag-1 residual
##                                autocorrelation to use as hindcast_ar1
##  Run from the project root:  Rscript R/build_hydro_csv.R
##
##  MODELS (calibrated on days when both wells of a transect report)
##   Upper:  wl = b0 + b1*S + b2*S^2                       S = Wilcox stage (cm)
##   Lower:  wl = b0 + b1*S + b2*S^2 + b3*SLa  +  r_SLR * (t - t_cal)
##           SLa = Cedar Key daily mean water level minus its own linear trend
##                 over 1990-2018 (fitted to monthly means), i.e. day-to-day
##                 tide and weather anomalies only; t in decimal years, t_cal =
##                 mean date of the calibration days. The long-term rise enters
##                 ONLY through r_SLR, so the hindcast trend is exactly r_SLR.
##                 (Cedar Key rose ~4 mm/yr over 1990-2018, about twice the
##                 long-term local rate; rerun with r_slr_cm_yr <- 0.405 as a
##                 sensitivity.)
##     Why the SLR term is added explicitly: the calibration period is ~2 years,
##     so b3 is estimated from day-to-day tide and weather swings, which reach
##     the groundwater only partly. Applying b3 to the multi-decade trend would
##     understate it. The long-term rise is therefore passed through at the
##     local rate (2.13 +/- 0.18 mm/yr, Cedar Key), as in the manuscript, and
##     its uncertainty is added to wl_se.
##   Middle: no wells, so no calibration data; not hindcast here.
##
##  wl_se = sqrt(prediction SE of the regression mean^2 + residual SD^2
##               + (SE of r_SLR * (t - t_cal))^2)        [last term Lower only]
##  Wilcox stage gaps: filled from a stage-discharge rating (smoothing spline
##  of stage on log discharge) fitted to days with both. Cedar Key gaps of up to
##  3 days are interpolated; longer gaps leave the Lower hindcast NA.
## =============================================================================

r_slr_cm_yr    <- as.numeric(Sys.getenv("CFF_SLR_CM_YR", "0.213"))  # local relative SLR,
r_slr_se_cm_yr <- as.numeric(Sys.getenv("CFF_SLR_SE",    "0.018"))  # Cedar Key: 2.13 +/- 0.18 mm/yr
out_name       <- Sys.getenv("CFF_HYDRO_OUT", "hydro_daily.csv")

w <- read.csv(file.path("data", "Water.csv"), check.names = FALSE, stringsAsFactors = FALSE)[, 1:7]
names(w) <- c("date", "lk_a", "lk_b", "ms_a", "ms_b", "lk_mean", "ms_mean")
w$date <- as.Date(w$date, "%m/%d/%Y")
for (v in names(w)[-1]) w[[v]] <- suppressWarnings(as.numeric(w[[v]]))
w$lk <- ifelse(!is.na(w$lk_a) & !is.na(w$lk_b), (w$lk_a + w$lk_b) / 2, NA)
w$ms <- ifelse(!is.na(w$ms_a) & !is.na(w$ms_b), (w$ms_a + w$ms_b) / 2, NA)
stopifnot(max(abs(w$lk - w$lk_mean), na.rm = TRUE) < 0.05,     # sheet means are rounded
          max(abs(w$ms - w$ms_mean), na.rm = TRUE) < 0.05)

g <- read.csv(file.path("data", "gage_daily.csv")); g$date <- as.Date(g$date)
g <- g[order(g$date), ]
g$t <- as.numeric(format(g$date, "%Y")) + (as.numeric(format(g$date, "%j")) - 0.5) / 365.25

## Wilcox stage, gaps filled from the rating
ok <- !is.na(g$stage_wr_cm) & !is.na(g$Q_cms)
rating <- smooth.spline(log(g$Q_cms[ok]), g$stage_wr_cm[ok], df = 8)
g$stage_filled <- is.na(g$stage_wr_cm)
g$S <- ifelse(g$stage_filled, predict(rating, log(g$Q_cms))$y, g$stage_wr_cm)
rating_r2 <- cor(predict(rating, log(g$Q_cms[ok]))$y, g$stage_wr_cm[ok])^2

## Cedar Key: interpolate gaps of <= 3 days
sl <- g$sl_cm; na <- is.na(sl); rl <- rle(na)
ends <- cumsum(rl$lengths); starts <- ends - rl$lengths + 1
fill <- unlist(mapply(function(s, e, v, n) if (v && n <= 3) s:e, starts, ends, rl$values, rl$lengths))
sl_i <- approx(which(!na), sl[!na], xout = seq_along(sl))$y
g$sl_use <- sl; g$sl_use[fill] <- sl_i[fill]
## observed linear trend of Cedar Key over the record (monthly means)
g$ym <- format(g$date, "%Y-%m")
mm <- aggregate(cbind(sl_cm, t) ~ ym, g, mean)
sl_trend <- lm(sl_cm ~ t, mm)
g$sl_anom <- g$sl_use - predict(sl_trend, newdata = g)

fit_transect <- function(tr, obs, slr) {
  d <- merge(g, data.frame(date = w$date, wl = obs), by = "date")
  d <- d[!is.na(d$wl) & !is.na(d$S) & (!slr | !is.na(d$sl_use)), ]
  t_cal <- mean(d$t)
  if (slr) {
    d$SLa <- d$sl_anom
    m <- lm(wl ~ S + I(S^2) + SLa, data = d)
  } else m <- lm(wl ~ S + I(S^2), data = d)
  nd <- g
  if (slr) nd$SLa <- nd$sl_anom
  p <- predict(m, newdata = nd, se.fit = TRUE)
  trend <- if (slr) r_slr_cm_yr * (nd$t - t_cal) else 0
  trend_se <- if (slr) r_slr_se_cm_yr * abs(nd$t - t_cal) else 0
  out <- data.frame(date = nd$date, transect = tr, wl_cm = p$fit + trend,
                    wl_se = sqrt(p$se.fit^2 + summary(m)$sigma^2 + trend_se^2),
                    wl_observed_cm = obs[match(nd$date, w$date)])
  out <- out[!is.na(out$wl_cm), ]
  res <- resid(m)
  srange <- range(d$S)
  list(hydro = out, summary = data.frame(
    transect = tr, n_cal_days = nrow(d), cal_first = min(d$date), cal_last = max(d$date),
    r2 = summary(m)$r.squared, resid_sd_cm = summary(m)$sigma,
    lag1_resid_ar = acf(res, plot = FALSE)$acf[2],
    slr_term = slr, t_cal = round(t_cal, 2),
    pct_hindcast_days_outside_cal_stage = 100 * mean(nd$S < srange[1] | nd$S > srange[2], na.rm = TRUE),
    coefs = paste(sprintf("%s=%.4g", names(coef(m)), coef(m)), collapse = "; ")))
}

up <- fit_transect("Upper", w$ms, slr = FALSE)
lo <- fit_transect("Lower", w$lk, slr = TRUE)
hydro <- rbind(up$hydro, lo$hydro)
smry <- rbind(up$summary, lo$summary)
write.csv(hydro, file.path("data", out_name), row.names = FALSE)
write.csv(smry, file.path("data", "hydro_model_summary.csv"), row.names = FALSE)

cat(sprintf("Wilcox stage: %d days filled from the rating (rating R2 = %.3f)\n", sum(g$stage_filled), rating_r2))
cat(sprintf("Cedar Key: %d short gaps filled; %d days still missing; observed 1990-2018 trend %.2f mm/yr (removed)\n",
            length(fill), sum(is.na(g$sl_use)), 10 * coef(sl_trend)[2]))
cat(sprintf("Local SLR added back at Lower: %.2f +/- %.2f mm/yr\n", 10 * r_slr_cm_yr, 10 * r_slr_se_cm_yr))
cat("\nWrote", file.path("data", out_name), "\n"); print(smry[, -ncol(smry)], digits = 3, row.names = FALSE)
cat("\nCoefficients:\n"); for (i in seq_len(nrow(smry))) cat(" ", smry$transect[i], ":", smry$coefs[i], "\n")
cat("\nHindcast mean +/- SD and hydroperiod (share of days with wl > 0), 1990-2018:\n")
print(do.call(rbind, lapply(split(hydro, hydro$transect), function(h) data.frame(
  transect = h$transect[1], days = nrow(h), mean_cm = round(mean(h$wl_cm), 1), sd_cm = round(sd(h$wl_cm), 1),
  hydroperiod = round(mean(h$wl_cm > 0), 2), mean_se_cm = round(mean(h$wl_se), 1)))), row.names = FALSE)
