## =============================================================================
##  BUILD data/hydro_daily.csv: DAILY TRANSECT WATER-LEVEL HINDCAST, 1990-2018
## -----------------------------------------------------------------------------
##  Inputs (not committed):
##    data/Water.csv       daily transect water level (cm; 0 = soil surface,
##                         negative = below ground);
##                         only columns 1-7 are used:
##                           1 Date   2-3 Lower wells (HL1, HL2; opposite ends)
##                           4-5 Upper wells (MS1, MS2; opposite ends)
##                           6 Lower mean   7 Upper mean
##    data/gage_daily.csv  from R/fetch_gage_data.R (Wilcox stage and discharge,
##                         Gopher River stage, Cedar Key daily mean water level)
##  Outputs:
##    data/hydro_daily.csv        date, transect, wl_cm, wl_se, wl_observed_cm,
##                                driver_reconstructed (stage gap-filled that day)
##                                (CFF_HYDRO_OUT renames it, for sensitivity runs)
##    data/hydro_model_summary.csv  fit statistics, incl. the lag-1 residual
##                                autocorrelation to use as hindcast_ar1
##  Run from the project root:  Rscript R/build_hydro_csv.R
##
##  WATER-LEVEL DATUM: 0 = soil surface, negative = below ground, positive =
##  standing water. Hydroperiod = share of days with wl_cm > 0.
##
##  MODELS (calibrated on days when both wells of a transect report)
##   Upper:  wl = b0 + b1*S + b2*S^2           S = Wilcox stage (cm)
##   Lower:  wl = b0 + b1*G + b2*G^2  +  r_SLR * (t - t_cal)
##           G = Gopher River (USGS 02323592) daily mean stage with its own
##               linear trend removed (referenced to t_cal); t in decimal years,
##               t_cal = mean date of the calibration days.
##     Gopher River stage exists only from 2007-10-01. Days before that (and gaps)
##     are reconstructed from a rating fitted to the 2007-2018 record:
##           G_raw = f(log Q_Wilcox) + c*SLa + g*t       (f = natural spline, 4 df)
##     SLa = Cedar Key daily mean water level minus its own linear trend over
##     1990-2018, i.e. tide and weather anomalies only. G is then G_raw - g*(t - t_cal)
##     on observed days and f(log Q) + c*SLa + g*t_cal on reconstructed days.
##     The long-term rise enters ONLY through r_SLR, so the hindcast trend is
##     exactly r_SLR (default 2.13 +/- 0.18 mm/yr, Cedar Key, as in the manuscript;
##     Cedar Key rose ~4 mm/yr over 1990-2018: CFF_SLR_CM_YR=0.405 as a sensitivity).
##   Middle: no wells, so no calibration data; not hindcast here.
##
##  wl_se = sqrt(prediction SE of the regression mean^2 + residual SD^2
##               + [Lower] (SE of r_SLR * |t - t_cal|)^2
##               + [Lower, reconstructed G days] ((b1 + 2*b2*G) * rating residual SD)^2)
##  Wilcox stage gaps: filled from a stage-discharge rating (smoothing spline
##  of stage on log discharge) fitted to days with both. Cedar Key gaps of up to
##  3 days are interpolated; longer gaps leave reconstructed Lower days NA.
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

## Gopher River stage: rating on Wilcox discharge + Cedar Key anomaly + trend
g$lq <- log(g$Q_cms)
gr_ok <- !is.na(g$stage_gr_cm) & !is.na(g$sl_anom)
gr_rating <- lm(stage_gr_cm ~ splines::ns(lq, 4) + sl_anom + t, data = g[gr_ok, ])
gr_gamma <- coef(gr_rating)[["t"]]
gr_sigma <- summary(gr_rating)$sigma

fit_transect <- function(tr, obs, lower) {
  d <- merge(g, data.frame(date = w$date, wl = obs), by = "date")
  d <- d[!is.na(d$wl) & !is.na(d$S) & (!lower | !is.na(d$stage_gr_cm)), ]
  t_cal <- mean(d$t)
  nd <- g
  if (lower) {
    ## detrended Gopher River stage, referenced to t_cal
    rec <- predict(gr_rating, newdata = transform(nd, t = t_cal))
    nd$G_reconstructed <- is.na(nd$stage_gr_cm)
    nd$G <- ifelse(nd$G_reconstructed, rec, nd$stage_gr_cm - gr_gamma * (nd$t - t_cal))
    d$G <- d$stage_gr_cm - gr_gamma * (d$t - t_cal)
    m <- lm(wl ~ G + I(G^2), data = d)
  } else m <- lm(wl ~ S + I(S^2), data = d)
  p <- predict(m, newdata = nd, se.fit = TRUE)
  b <- coef(m)
  trend    <- if (lower) r_slr_cm_yr * (nd$t - t_cal) else 0
  trend_se <- if (lower) r_slr_se_cm_yr * abs(nd$t - t_cal) else 0
  rec_se   <- if (lower) ifelse(nd$G_reconstructed, (b[2] + 2 * b[3] * nd$G) * gr_sigma, 0) else 0
  out <- data.frame(date = nd$date, transect = tr, wl_cm = p$fit + trend,
                    wl_se = sqrt(p$se.fit^2 + summary(m)$sigma^2 + trend_se^2 + rec_se^2),
                    wl_observed_cm = obs[match(nd$date, w$date)],
                    driver_reconstructed = if (lower) nd$G_reconstructed else nd$stage_filled)
  out <- out[!is.na(out$wl_cm), ]
  res <- resid(m)
  x <- if (lower) d$G else d$S; xn <- if (lower) nd$G else nd$S
  srange <- range(x)
  list(hydro = out, summary = data.frame(
    transect = tr, driver = if (lower) "Gopher River stage (detrended) + local SLR" else "Wilcox stage",
    n_cal_days = nrow(d), cal_first = min(d$date), cal_last = max(d$date),
    r2 = summary(m)$r.squared, resid_sd_cm = summary(m)$sigma,
    lag1_resid_ar = acf(res, plot = FALSE)$acf[2],
    t_cal = round(t_cal, 2),
    pct_days_driver_reconstructed = 100 * mean(out$driver_reconstructed),
    pct_hindcast_days_outside_cal_range = 100 * mean(xn < srange[1] | xn > srange[2], na.rm = TRUE),
    coefs = paste(sprintf("%s=%.4g", names(coef(m)), coef(m)), collapse = "; ")))
}

up <- fit_transect("Upper", w$ms, lower = FALSE)
lo <- fit_transect("Lower", w$lk, lower = TRUE)
hydro <- rbind(up$hydro, lo$hydro)
smry <- rbind(up$summary, lo$summary)
write.csv(hydro, file.path("data", out_name), row.names = FALSE)
write.csv(smry, file.path("data", "hydro_model_summary.csv"), row.names = FALSE)

cat(sprintf("Wilcox stage: %d days filled from the rating (rating R2 = %.3f)\n", sum(g$stage_filled), rating_r2))
cat(sprintf("Cedar Key: %d short gaps filled; %d days still missing; observed 1990-2018 trend %.2f mm/yr (removed)\n",
            length(fill), sum(is.na(g$sl_use)), 10 * coef(sl_trend)[2]))
cat(sprintf("Gopher River rating (2007-2018, %d days): R2 = %.3f, residual SD = %.1f cm, own trend %.2f mm/yr (removed)\n",
            sum(gr_ok), summary(gr_rating)$r.squared, gr_sigma, 10 * gr_gamma))
cat(sprintf("Local SLR added back at Lower: %.2f +/- %.2f mm/yr\n", 10 * r_slr_cm_yr, 10 * r_slr_se_cm_yr))
cat("\nWrote", file.path("data", out_name), "\n"); print(smry[, -ncol(smry)], digits = 3, row.names = FALSE)
cat("\nCoefficients:\n"); for (i in seq_len(nrow(smry))) cat(" ", smry$transect[i], ":", smry$coefs[i], "\n")
cat("\nHindcast mean +/- SD and hydroperiod (share of days with wl > 0), 1990-2018:\n")
print(do.call(rbind, lapply(split(hydro, hydro$transect), function(h) data.frame(
  transect = h$transect[1], days = nrow(h), mean_cm = round(mean(h$wl_cm), 1), sd_cm = round(sd(h$wl_cm), 1),
  hydroperiod = round(mean(h$wl_cm > 0), 2), mean_se_cm = round(mean(h$wl_se), 1)))), row.names = FALSE)
