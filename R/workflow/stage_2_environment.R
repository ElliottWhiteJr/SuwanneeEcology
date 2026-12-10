## Stage 2: environmental change (precondition for B2)
## Sourced in order by R/cff_tolerance_filter_workflow.R; uses objects from the earlier files.

## =============================================================================
## STAGE 2. DID THE ENVIRONMENT CHANGE?  (precondition for claim B2)
## =============================================================================

## 2a. Flooding descriptors in equal-length windows before each survey, with
##     hindcast uncertainty propagated by adding AR(1) errors scaled to wl_se.
##     Lower uses its high-tide depth (wl_hi_cm) where hydro_daily.csv has it:
##     Light et al.'s "inundated" points there are tidal, and daily means miss
##     them. CFF_LOWER_HYDRO=mean keeps the daily mean.
if ("wl_hi_cm" %in% names(dat$hydro) && Sys.getenv("CFF_LOWER_HYDRO", "high_tide") != "mean") {
  k <- dat$hydro$transect == "Lower" & !is.na(dat$hydro$wl_hi_cm)
  dat$hydro$wl_cm[k] <- dat$hydro$wl_hi_cm[k]
  cat("\n[Stage 2] Lower flood metrics use high-tide depth (", sum(k), " days; CFF_LOWER_HYDRO=mean for daily means)\n", sep = "")
}
flood_metrics <- function(wl, date) {
  m <- as.integer(format(date, "%m")); fl <- wl > 0
  c(hydroperiod               = mean(fl),
    depth_when_flooded_cm     = if (any(fl)) mean(wl[fl]) else 0,
    growing_season_flood_frac = mean(fl[m %in% 3:10]),
    spring_pulse_amp_cm       = mean(wl[m %in% 2:5]) - mean(wl[!(m %in% 2:5)]))
}
ar1_noise <- function(n, sd, phi)
  as.numeric(stats::filter(rnorm(n, 0, sd * sqrt(1 - phi^2)), phi, method = "recursive"))

window_dates <- function(t) {
  r <- transects[transects$transect == t, ]
  end2 <- min(as.Date(paste0(r$t2_year - 1, "-12-31")), max(dat$hydro$date))
  list(pre_t1 = c(as.Date(paste0(r$t1_year - hydro_window_yr, "-01-01")),
                  as.Date(paste0(r$t1_year - 1, "-12-31"))),
       pre_t2 = c(end2 - round(365.25 * hydro_window_yr) + 1, end2))
}

## Transects without a hindcast (Middle: no wells to calibrate one) are skipped
## and reported.
hydro_lev <- intersect(lev, unique(dat$hydro$transect))
if (length(setdiff(lev, hydro_lev)))
  cat("\n[Stage 2a] No hydrology hindcast for:", setdiff(lev, hydro_lev), "- flood metrics not computed there.\n")
flood_windows <- do.call(rbind, lapply(hydro_lev, function(t) {
  h <- dat$hydro[dat$hydro$transect == t, ]; h <- h[order(h$date), ]
  wd <- window_dates(t)
  if (wd$pre_t1[1] < min(h$date))
    warning(t, ": pre-t1 window starts before the hindcast; it is truncated.")
  in_w <- lapply(wd, function(w) h$date >= w[1] & h$date <= w[2])
  draws <- replicate(n_mc_hydro, {
    wl <- h$wl_cm + ar1_noise(nrow(h), mean(h$wl_se), hindcast_ar1[[t]])
    m1 <- flood_metrics(wl[in_w$pre_t1], h$date[in_w$pre_t1])
    m2 <- flood_metrics(wl[in_w$pre_t2], h$date[in_w$pre_t2])
    c(m1, m2, m2 - m1)
  })
  est <- c(flood_metrics(h$wl_cm[in_w$pre_t1], h$date[in_w$pre_t1]),
           flood_metrics(h$wl_cm[in_w$pre_t2], h$date[in_w$pre_t2]))
  est <- c(est, est[5:8] - est[1:4])
  data.frame(transect = t,
             window = rep(c("pre_t1", "pre_t2", "change"), each = 4),
             metric = rep(names(flood_metrics(0, Sys.Date())), 3),
             estimate = est,
             lo95 = apply(draws, 1, quantile, 0.025),
             hi95 = apply(draws, 1, quantile, 0.975))
}))
results$flood_windows <- flood_windows
cat("\n[Stage 2a] Flood metrics: change between pre-t1 and pre-t2 windows (95% MC interval):\n")
print(flood_windows[flood_windows$window == "change", ], digits = 3, row.names = FALSE)

## 2b. Trend tests on annual series. Mann-Kendall with trend-free
##     pre-whitening (Yue et al. 2002) and Sen's slope, written out in full.
mk_sen <- function(x, t = seq_along(x), prewhiten = TRUE) {
  ok <- is.finite(x); x <- x[ok]; t <- t[ok]; n <- length(x)
  if (n < 8) return(c(n = n, S = NA, z = NA, p = NA, sen_slope = NA, lag1_r = NA))
  ij <- utils::combn(n, 2)
  b  <- median((x[ij[2, ]] - x[ij[1, ]]) / (t[ij[2, ]] - t[ij[1, ]]))
  d  <- x - b * t
  r1 <- stats::acf(d, lag.max = 1, plot = FALSE)$acf[2]
  if (prewhiten && abs(r1) > 1.96 / sqrt(n)) {
    x <- (d[-1] - r1 * d[-n]) + b * t[-1]; n <- n - 1
  }
  s <- 0; for (k in 1:(n - 1)) s <- s + sum(sign(x[(k + 1):n] - x[k]))
  tt <- table(x)
  v  <- (n * (n - 1) * (2 * n + 5) - sum(tt * (tt - 1) * (2 * tt + 5))) / 18
  z  <- if (s > 0) (s - 1) / sqrt(v) else if (s < 0) (s + 1) / sqrt(v) else 0
  c(n = n, S = s, z = z, p = 2 * pnorm(-abs(z)), sen_slope = b, lag1_r = r1)
}

annual_flood <- dat$hydro |>
  mutate(year = as.integer(format(date, "%Y"))) |>
  group_by(transect, year) |>
  summarise(as.data.frame(t(flood_metrics(wl_cm, date))), .groups = "drop")
flood_trends <- annual_flood |>
  pivot_longer(-c(transect, year), names_to = "metric") |>
  group_by(transect, metric) |>
  summarise(as.data.frame(t(mk_sen(value, year))), .groups = "drop")
results$flood_trends <- flood_trends

## 2c. Salinity exposure index. The river salinity record (1999-2015) and the
##     wells (2016-2018) do not overlap, so discharge and sea level, which span
##     the whole period, bridge them. Both relationships are fitted on their own
##     calibration periods, then used to hindcast 1990-2018.
##     Treat the result as RELATIVE exposure, not absolute groundwater salinity.
g <- dat$gage[order(dat$gage$date), ]
g$logQ30 <- as.numeric(stats::filter(log(g$Q_cms), rep(1 / 30, 30), sides = 1))
m_river <- lm(log(sal_gr_ppt + 0.01) ~ logQ30 + sl_cm, data = g)
g$river_sal_index <- exp(predict(m_river, newdata = g)) - 0.01
cal_rng <- range(model.frame(m_river)$logQ30)
cat(sprintf("\n[Stage 2c] River salinity model R2 = %.2f; %.1f%% of hindcast days fall outside the calibrated discharge range\n",
            summary(m_river)$r.squared,
            100 * mean(g$logQ30 < cal_rng[1] | g$logQ30 > cal_rng[2], na.rm = TRUE)))
## NOTE: residuals are autocorrelated, so lm() standard errors are too small.
## Inference comes from the year-block bootstrap below (after the trend tests).

## West Pass at Suwannee (rkm ~5, ~0.7 km from the Lower transect) recorded
## salinity in 1995-2000, the years around the original survey, which the
## Gopher River record (from 1999) misses. The same bridge is fitted there
## and gives a second river index, closer to Lower. The two records overlap
## for ~16 months (1999-06 to 2000-10), which checks that they agree.
if ("sal_wp_ppt" %in% names(g) && sum(!is.na(g$sal_wp_ppt)) > 365) {
  m_river_wp <- lm(log(sal_wp_ppt + 0.01) ~ logQ30 + sl_cm, data = g)
  g$river_sal_index_wp <- exp(predict(m_river_wp, newdata = g)) - 0.01
  cal_wp <- range(model.frame(m_river_wp)$logQ30)
  both <- !is.na(g$sal_wp_ppt) & !is.na(g$sal_gr_ppt)
  ## out of sample: does the Gopher River bridge (fit 1999-2015) track West
  ## Pass salinity before the Gopher River record starts?
  pre <- !is.na(g$sal_wp_ppt) & g$date < min(g$date[!is.na(g$sal_gr_ppt)]) & !is.na(g$river_sal_index)
  river_overlap <- data.frame(
    days = sum(both),
    cor_observed_log = cor(log(g$sal_wp_ppt[both] + 0.01), log(g$sal_gr_ppt[both] + 0.01)),
    ratio_wp_to_gr = mean(g$sal_wp_ppt[both]) / mean(g$sal_gr_ppt[both]),
    n_pre1999 = sum(pre),
    cor_gr_index_vs_wp_pre1999 = cor(log(g$river_sal_index[pre] + 0.01), log(g$sal_wp_ppt[pre] + 0.01)),
    coef_logQ30_gr = coef(m_river)[["logQ30"]], coef_logQ30_wp = coef(m_river_wp)[["logQ30"]],
    coef_sl_gr = coef(m_river)[["sl_cm"]], coef_sl_wp = coef(m_river_wp)[["sl_cm"]])
  results$river_salinity_overlap <- river_overlap
  cat(sprintf("[Stage 2c] West Pass salinity model R2 = %.2f (n days = %d, %s to %s); %.1f%% of hindcast days outside its calibrated discharge range\n",
              summary(m_river_wp)$r.squared, nobs(m_river_wp),
              format(min(g$date[!is.na(g$sal_wp_ppt)])), format(max(g$date[!is.na(g$sal_wp_ppt)])),
              100 * mean(g$logQ30 < cal_wp[1] | g$logQ30 > cal_wp[2], na.rm = TRUE)))
  cat(sprintf("[Stage 2c] West Pass vs Gopher River, %d overlapping days: r(log salinity) = %.2f, West Pass %.1fx saltier\n",
              river_overlap$days, river_overlap$cor_observed_log, river_overlap$ratio_wp_to_gr))
  cat(sprintf("[Stage 2c] Out of sample: Gopher River index vs observed West Pass salinity before the Gopher River record (%d days): r(log) = %.2f\n",
              river_overlap$n_pre1999, river_overlap$cor_gr_index_vs_wp_pre1999))
  cat(sprintf("[Stage 2c] Bridge coefficients, Gopher River vs West Pass: logQ30 %.2f vs %.2f; sea level %.4f vs %.4f per cm.\n",
              river_overlap$coef_logQ30_gr, river_overlap$coef_logQ30_wp, river_overlap$coef_sl_gr, river_overlap$coef_sl_wp))
  cat("[Stage 2c] Both indices are log-linear in the same two drivers, so they share one shape over 1990-2018 (r ~ 1); West Pass adds calibration data near Lower and around t1, not an independent trend.\n")
}

gw_models <- list()
for (t in unique(dat$wells$transect)) {
  w <- merge(dat$wells[dat$wells$transect == t, ], g[, c("date", "logQ30", "sl_cm")], by = "date")
  gw_models[[t]] <- lm(sal_ppt ~ logQ30 + sl_cm, data = w)
  g[[paste0("gw_sal_index_", t)]] <- predict(gw_models[[t]], newdata = g)
  cat(sprintf("[Stage 2c] Groundwater salinity model, %s: R2 = %.2f (n days = %d)\n",
              t, summary(gw_models[[t]])$r.squared, nrow(w)))
}
## Lower: the leaky-reservoir hindcast fitted on the 15-min well record
## (R/build_well_15min.R, data/gw_salinity_daily.csv) replaces the regression.
## It carries memory (half-life ~50 days) and the Hermine surge pulse, which
## the same-day regression on 30-day discharge and sea level cannot.
gw_file <- file.path(data_dir, "gw_salinity_daily.csv")
if (!SIMULATE && file.exists(gw_file) && "Lower" %in% names(gw_models)) {
  gwr <- read.csv(gw_file); gwr$date <- as.Date(gwr$date)
  w <- merge(dat$wells[dat$wells$transect == "Lower", ], gwr[, c("date", "gw_sal_ppt")], by = "date")
  g$gw_sal_index_Lower_regression <- g$gw_sal_index_Lower
  g$gw_sal_index_Lower <- gwr$gw_sal_ppt[match(g$date, gwr$date)]
  results$gw_sal_lower_fit <- c(r2_regression = summary(gw_models[["Lower"]])$r.squared,
                                r2_reservoir = cor(w$sal_ppt, w$gw_sal_ppt)^2,
                                days_q_below_calibration = sum(gwr$q_below_calibration, na.rm = TRUE))
  cat(sprintf("[Stage 2c] Lower groundwater salinity: reservoir hindcast replaces the regression (R2 on well days %.2f vs %.2f); %d days below the calibrated discharge range\n",
              results$gw_sal_lower_fit[["r2_reservoir"]], results$gw_sal_lower_fit[["r2_regression"]],
              results$gw_sal_lower_fit[["days_q_below_calibration"]]))
}
## The Middle transect has no wells, so it has no groundwater index. Say so in
## the paper rather than borrowing one from a neighbouring transect.

sal_annual <- g |>
  mutate(year = as.integer(format(date, "%Y"))) |>
  group_by(year) |>
  summarise(across(c(starts_with("river_sal_index"), starts_with("gw_sal_index")), ~ mean(.x, na.rm = TRUE)))
sal_trends <- sal_annual |>
  pivot_longer(-year, names_to = "index") |>
  group_by(index) |>
  summarise(as.data.frame(t(mk_sen(value, year))), .groups = "drop")
results$salinity_trends <- sal_trends

## Year-block bootstrap of the bridge models. Daily residuals are autocorrelated,
## so whole calibration years are resampled with replacement (n_boot_iv draws),
## each refit hindcasts 1990-2018, and the draws give 95% intervals for the
## coefficients, the Sen slope of the annual index and the between-survey
## (1996 to 2016) minus pre-t1 (1990-1995) mean. The well regressions span
## < 2 years, too few for year blocks, so they resample 30-day blocks instead
## (marked in `block`). The Lower reservoir hindcast is not a regression and is
## not bootstrapped here. The random-number state is restored afterwards.
rng_2c <- .Random.seed
sen1 <- function(y, x) { k <- !is.na(y); y <- y[k]; x <- x[k]; ij <- combn(length(y), 2)
  median((y[ij[2, ]] - y[ij[1, ]]) / (x[ij[2, ]] - x[ij[1, ]])) }
g_year <- as.integer(format(g$date, "%Y"))
index_stats <- function(pred) { a <- tapply(pred, g_year, mean, na.rm = TRUE); yr <- as.integer(names(a))
  c(sen_per_yr = sen1(as.numeric(a), yr), between_minus_pre_t1 = mean(a[yr >= 1996 & yr <= 2016]) - mean(a[yr <= 1995])) }
boot_bridge <- function(f, d, back, unit, label) {
  d <- d[complete.cases(d[, all.vars(f)]), ]
  blk <- if (unit == "year") as.integer(format(d$date, "%Y")) else as.integer(d$date - min(d$date)) %/% 30
  ub <- unique(blk); idx <- split(seq_len(nrow(d)), blk)
  one <- function(dd) { m <- lm(f, data = dd); c(coef(m)[-1], index_stats(back(predict(m, newdata = g)))) }
  est <- one(d)
  B <- t(replicate(n_boot_iv, one(d[unlist(idx[as.character(sample(ub, length(ub), replace = TRUE))]), ])))
  data.frame(model = label, block = unit, n_blocks = length(ub), statistic = names(est), estimate = unname(est),
             lo95 = apply(B, 2, quantile, 0.025, na.rm = TRUE), hi95 = apply(B, 2, quantile, 0.975, na.rm = TRUE),
             share_above_0 = colMeans(B > 0, na.rm = TRUE), row.names = NULL)
}
bb <- list(boot_bridge(log(sal_gr_ppt + 0.01) ~ logQ30 + sl_cm, g, function(x) exp(x) - 0.01, "year", "river_gopher"))
if (exists("m_river_wp")) bb[[2]] <- boot_bridge(log(sal_wp_ppt + 0.01) ~ logQ30 + sl_cm, g, function(x) exp(x) - 0.01, "year", "river_west_pass")
for (t in names(gw_models)) {
  w <- merge(dat$wells[dat$wells$transect == t, ], g[, c("date", "logQ30", "sl_cm")], by = "date")
  bb[[length(bb) + 1]] <- boot_bridge(sal_ppt ~ logQ30 + sl_cm, w, identity, "30-day", paste0("gw_regression_", t))
}
assign(".Random.seed", rng_2c, envir = globalenv())
results$salinity_bridge_boot <- do.call(rbind, bb)
cat("\n[Stage 2c] Salinity bridge models, block bootstrap (", n_boot_iv, " draws; river models by calendar year):\n", sep = "")
print(results$salinity_bridge_boot, digits = 3, row.names = FALSE)
cat("\n[Stage 2b-c] Trend tests (Mann-Kendall with pre-whitening; Sen slope per year):\n")
print(as.data.frame(bind_rows(flood_trends |> rename(series = metric),
                              sal_trends |> mutate(transect = "river/gw") |> rename(series = index))),
      digits = 3, row.names = FALSE)

## 2d. Real-record precondition and pulse events (R/build_hydro_events.R). The
##     full Wilcox discharge record (1931 on) is the reference: when the
##     hindcast and the gage record disagree, the gage record decides. Pulse
##     events (largest surge, longest low-flow run, salinity-index pulses, and
##     per block the deepest water and longest flooded/dry runs) are reported
##     beside the window means of 2a, which smooth them out.
ev_files <- file.path(data_dir, c("discharge_regime.csv", "transect_hydro_events.csv", "block_hydro_events.csv"))
if (!SIMULATE && all(file.exists(ev_files))) {
  results$discharge_regime <- read.csv(ev_files[1], stringsAsFactors = FALSE)
  results$transect_events  <- read.csv(ev_files[2], stringsAsFactors = FALSE)
  results$block_events     <- read.csv(ev_files[3], stringsAsFactors = FALSE)
  cat("\n[Stage 2d] Wilcox discharge regime, full record (reference 1931-1994):\n")
  print(results$discharge_regime[, c("transect", "window", "years", "mean_Q_cms", "share_below_ref_q10",
                                     "low_months_per_yr", "longest_low_flow_run_d",
                                     "rank_of_mean_among_equal_windows", "n_equal_windows", "p_low_months_vs_ref")],
        digits = 3, row.names = FALSE)
  cat("\n[Stage 2d] Pulse events per transect and window:\n")
  print(results$transect_events[, c("transect", "window", "surge_max_cm", "surge_date", "longest_low_flow_run_d",
                                    "sal_index_max30_ppt", "sal_index_longest_run_above_p90_d")],
        digits = 3, row.names = FALSE)
} else if (!SIMULATE) cat("\n[Stage 2d] Run R/build_hydro_events.R for the long-record precondition and pulse events.\n")
