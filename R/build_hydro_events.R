## =============================================================================
##  REAL-RECORD PRECONDITION AND PULSE EVENTS
## -----------------------------------------------------------------------------
##  Two additions to the Stage 2 precondition ("did the environment change?"),
##  following Seavey et al. (2011, Wilcox discharge 1957-2008) and the rule
##  "defer to real records when models disagree":
##
##  1. Discharge regime from the full Wilcox record (1931 on), not only the
##     1990-2018 hindcast window. For each transect: the 22-year-scale windows
##     before t1 and between surveys, against the 1931-1994 reference:
##     mean and median discharge, share of days below the reference Q10 and
##     above its Q90, low-flow months per year (Seavey: monthly mean more than
##     1 SD below the reference mean for that month), the longest low-flow run,
##     and the rank of the window's mean among all windows of the same length.
##
##  2. Pulse events. Window means miss short events that can kill trees: storm
##     surges (Cedar Key daily highs: 1993-03-13, 1996-10-07, 2016-09-02 are the
##     three largest in 1990-2018) and long low-flow or dry spells. Per transect:
##     largest surge and its date, longest Wilcox low-flow run, and the river
##     salinity index (the Stage 2c Gopher River bridge: log salinity on 30-day
##     log discharge and Cedar Key sea level), as its largest 30-day mean and
##     its longest run above the observed 90th percentile. Observed salinity
##     (Gopher River 1999-2015, West Pass 1995-2000) is reported beside the
##     index where it exists. Per block: deepest water, depth on the surge day,
##     longest flooded and longest dry run (Lower at high tide unless
##     CFF_LOWER_HYDRO=mean, as in R/build_block_hydro.R).
##     Tropical cyclones (data/storm_events.csv, R/build_storm_events.R, from
##     NHC HURDAT2 as in NOAA's Historical Hurricane Tracks tool): per window,
##     storms whose track passes within 50, 100, 150 and 200 statute miles of
##     the full study boundary (cumulative), those at hurricane strength while
##     within the filter, the strongest, and their names; per regime window,
##     storms and hurricanes per decade.
##     Windows are Stage 2a's equal-length windows (6 years before t1, 6 before
##     t2; CFF_EVENT_WINDOW_YR) plus the whole interval between surveys.
##
##  Inputs (data/, not committed): wilcox_q_long.csv and gage_daily.csv
##    (R/fetch_gage_data.R), block_hydro_daily.csv (R/build_block_hydro.R),
##    storm_events.csv (R/build_storm_events.R; optional, run it first)
##  Outputs: discharge_regime.csv, transect_hydro_events.csv,
##           block_hydro_events.csv
##  Run from the project root:  Rscript R/build_hydro_events.R
##
##  Caveats. Upper's hindcast cannot dry the low blocks (stage-only curve;
##  CLAUDE.md, Upper caveat), so its dry runs there are lower bounds; days with
##  the driver outside its calibrated range are counted (n_extrapolated). The
##  salinity index is relative exposure at Gopher River, not at the transects.
##  Lower only: groundwater salinity hindcast (data/gw_salinity_daily.csv,
##  R/build_well_15min.R) median, largest 30-day mean and days above 1 ppt.
## =============================================================================

surveys <- data.frame(transect = c("Upper", "Middle", "Lower"), t1 = 1996, t2 = c(2017, 2019, 2017))
win_yr <- as.integer(Sys.getenv("CFF_EVENT_WINDOW_YR", "6"))
ref <- c(1931, 1994)                                   # discharge reference years
lower_measure <- Sys.getenv("CFF_LOWER_HYDRO", "high_tide")

ql <- read.csv(file.path("data", "wilcox_q_long.csv")); ql$date <- as.Date(ql$date)
g  <- read.csv(file.path("data", "gage_daily.csv"));    g$date  <- as.Date(g$date)
bd <- read.csv(file.path("data", "block_hydro_daily.csv")); bd$date <- as.Date(bd$date)
yr <- function(d) as.integer(format(d, "%Y"))
max_run <- function(v) { v[is.na(v)] <- FALSE; r <- rle(v); if (any(r$values)) max(r$lengths[r$values]) else 0L }

## ---- 1. discharge regime, full record -------------------------------------------
ql$y <- yr(ql$date); ql$mo <- format(ql$date, "%m")
in_ref <- ql$y >= ref[1] & ql$y <= ref[2]
q10 <- unname(quantile(ql$Q_cms[in_ref], 0.10)); q90 <- unname(quantile(ql$Q_cms[in_ref], 0.90))
mon <- aggregate(Q_cms ~ y + mo, ql, mean)
mon <- mon[mon$y %in% as.integer(names(which(table(mon$y) == 12))), ]          # complete years
mref <- mon$y >= ref[1] & mon$y <= ref[2]
mu <- tapply(mon$Q_cms[mref], mon$mo[mref], mean); sdm <- tapply(mon$Q_cms[mref], mon$mo[mref], sd)
low_months <- tapply(mon$Q_cms < mu[mon$mo] - sdm[mon$mo], mon$y, sum)
ann <- tapply(ql$Q_cms, ql$y, mean); ann <- ann[names(ann) %in% names(low_months)]
ay <- as.integer(names(ann))

regime_row <- function(lab, y0, y1, transect = NA) {
  k <- ql$y >= y0 & ql$y <= y1; ky <- ay >= y0 & ay <= y1; L <- low_months[as.character(ay[ky])]
  n <- y1 - y0 + 1
  starts <- min(ay):(max(ay) - n + 1)
  w <- sapply(starts, function(s) mean(ann[ay >= s & ay < s + n]))
  Lref <- low_months[as.character(ay[ay >= ref[1] & ay <= ref[2]])]
  data.frame(transect = transect, window = lab, years = sprintf("%d-%d", y0, y1), n_years = sum(ky),
             mean_Q_cms = mean(ql$Q_cms[k]), median_Q_cms = median(ql$Q_cms[k]),
             share_below_ref_q10 = mean(ql$Q_cms[k] < q10), share_above_ref_q90 = mean(ql$Q_cms[k] > q90),
             low_months_per_yr = mean(L), longest_low_flow_run_d = max_run(ql$Q_cms[k] < q10),
             rank_of_mean_among_equal_windows = if (lab == "reference") NA else sum(w <= mean(ann[ky])),
             n_equal_windows = if (lab == "reference") NA else length(w),
             p_low_months_vs_ref = if (lab == "reference") NA else
               suppressWarnings(wilcox.test(L, Lref, exact = FALSE)$p.value))
}
regime <- rbind(regime_row("reference", ref[1], ref[2]), regime_row("Seavey_baseline", 1957, 1994))
for (i in seq_len(nrow(surveys))) {
  s <- surveys[i, ]; n <- s$t2 - s$t1                       # between = t1 .. t2-1, n years
  regime <- rbind(regime, regime_row("pre_t1", s$t1 - n, s$t1 - 1, s$transect),
                  regime_row("between_surveys", s$t1, s$t2 - 1, s$transect))
}
regime$ref_q10_cms <- q10; regime$ref_q90_cms <- q90
## tropical cyclones per decade within each distance filter (R/build_storm_events.R)
storm_file <- file.path("data", "storm_events.csv")
storms <- if (file.exists(storm_file)) read.csv(storm_file, stringsAsFactors = FALSE) else NULL
buffers_mi <- c(50, 100, 150, 200)
if (!is.null(storms)) {
  storms$date <- as.Date(substr(storms$closest_time_utc, 1, 10)); storms$y <- yr(storms$date)
  hurr <- function(x) !is.na(x) & x %in% c("Cat1", "Cat2", "Cat3", "Cat4", "Cat5")
  for (b in buffers_mi) {
    regime[[paste0("storms_per_decade_within_", b, "mi")]] <- sapply(regime$years, function(r) {
      y <- as.integer(strsplit(r, "-")[[1]]); 10 * sum(storms$y >= y[1] & storms$y <= y[2] & storms$closest_mi <= b) / (y[2] - y[1] + 1) })
    regime[[paste0("hurricanes_per_decade_within_", b, "mi")]] <- sapply(regime$years, function(r) {
      y <- as.integer(strsplit(r, "-")[[1]])
      10 * sum(storms$y >= y[1] & storms$y <= y[2] & hurr(storms[[paste0("max_category_within_", b)]])) / (y[2] - y[1] + 1) })
  }
}
write.csv(regime, file.path("data", "discharge_regime.csv"), row.names = FALSE)

## ---- 2a. transect-level pulse events -------------------------------------------
g <- g[order(g$date), ]
g$logQ30 <- as.numeric(stats::filter(log(g$Q_cms), rep(1 / 30, 30), sides = 1))
m_river <- lm(log(sal_gr_ppt + 0.01) ~ logQ30 + sl_cm, data = g)               # Stage 2c bridge
g$sal_index <- exp(predict(m_river, newdata = g)) - 0.01
sal_p90 <- unname(quantile(g$sal_gr_ppt, 0.90, na.rm = TRUE))
roll30 <- function(x) as.numeric(stats::filter(x, rep(1 / 30, 30), sides = 1))
## Lower groundwater salinity hindcast (leaky reservoir, R/build_well_15min.R)
gwf <- file.path("data", "gw_salinity_daily.csv")
if (file.exists(gwf)) { gw <- read.csv(gwf); g$gw_sal <- gw$gw_sal_ppt[match(g$date, as.Date(gw$date))]
} else g$gw_sal <- NA_real_
g$gw_sal30 <- roll30(g$gw_sal)
g$sal_index30 <- roll30(g$sal_index); g$sal_gr30 <- roll30(g$sal_gr_ppt); g$sal_wp30 <- roll30(g$sal_wp_ppt)
g <- merge(g, ql[, c("date", "Q_cms")], by = "date", all.x = TRUE, suffixes = c("", "_long"))

windows_for <- function(s) {
  end2 <- min(as.Date(sprintf("%d-12-31", s$t2 - 1)), max(bd$date))
  list(pre_t1 = c(as.Date(sprintf("%d-01-01", s$t1 - win_yr)), as.Date(sprintf("%d-12-31", s$t1 - 1))),
       pre_t2 = c(end2 - round(365.25 * win_yr) + 1, end2),
       between_surveys = c(as.Date(sprintf("%d-01-01", s$t1)), end2))
}
mx <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
## storms whose track passes within each distance filter of the study boundary
## (cumulative: a storm within 50 mi also counts for 100, 150 and 200)
storm_summary <- function(w) {
  out <- list()
  for (b in buffers_mi) {
    if (is.null(storms)) { out[[paste0("storms_within_", b, "mi")]] <- NA; next }
    k <- storms$date >= w[1] & storms$date <= w[2] & storms$closest_mi <= b
    cats <- storms[[paste0("max_category_within_", b)]][k]
    out[[paste0("storms_within_", b, "mi")]] <- sum(k)
    out[[paste0("hurricanes_within_", b, "mi")]] <- sum(hurr(cats))
    out[[paste0("strongest_within_", b, "mi")]] <- if (any(k)) {
      wk <- storms[[paste0("max_wind_kt_within_", b)]][k]; j <- which.max(wk)
      sprintf("%s %d (%s)", storms$name[k][j], storms$y[k][j], cats[j]) } else NA
    out[[paste0("names_within_", b, "mi")]] <- if (any(k)) paste(sprintf("%s %d", storms$name[k], storms$y[k]), collapse = "; ") else NA
  }
  as.data.frame(out, stringsAsFactors = FALSE)
}
tr_ev <- do.call(rbind, lapply(seq_len(nrow(surveys)), function(i) {
  s <- surveys[i, ]; W <- windows_for(s)
  do.call(rbind, lapply(names(W), function(w) {
    k <- g$date >= W[[w]][1] & g$date <= W[[w]][2]; x <- g[k, ]
    j <- which.max(x$sl_hi_cm)
    data.frame(transect = s$transect, window = w, from = W[[w]][1], to = W[[w]][2], n_days = nrow(x),
               surge_max_cm = x$sl_hi_cm[j], surge_date = x$date[j],
               n_days_sl_hi_above_150cm = sum(x$sl_hi_cm > 150, na.rm = TRUE),
               longest_low_flow_run_d = max_run(x$Q_cms < q10), share_below_ref_q10 = mean(x$Q_cms < q10),
               sal_index_max30_ppt = mx(x$sal_index30),
               sal_index_days_above_obs_p90 = sum(x$sal_index > sal_p90, na.rm = TRUE),
               sal_index_longest_run_above_p90_d = max_run(x$sal_index > sal_p90),
               sal_gr_obs_days = sum(!is.na(x$sal_gr_ppt)), sal_gr_obs_max30_ppt = mx(x$sal_gr30),
               sal_wp_obs_days = sum(!is.na(x$sal_wp_ppt)), sal_wp_obs_max30_ppt = mx(x$sal_wp30),
               gw_sal_median_ppt = if (s$transect == "Lower") median(x$gw_sal, na.rm = TRUE) else NA_real_,
               gw_sal_max30_ppt = if (s$transect == "Lower") mx(x$gw_sal30) else NA_real_,
               gw_sal_days_above_1ppt = if (s$transect == "Lower") sum(x$gw_sal > 1, na.rm = TRUE) else NA_real_,
               storm_summary(W[[w]]))
  }))
}))
tr_ev$sal_obs_p90_ppt <- sal_p90
write.csv(tr_ev, file.path("data", "transect_hydro_events.csv"), row.names = FALSE)

## ---- 2b. block-level pulse events -----------------------------------------------
bd$depth <- bd$depth_cm
if (lower_measure == "high_tide") { k <- !is.na(bd$depth_hi_cm); bd$depth[k] <- bd$depth_hi_cm[k] }
surge_day <- setNames(tr_ev$surge_date, paste(tr_ev$transect, tr_ev$window))
bl_ev <- do.call(rbind, lapply(split(bd, bd$block_id), function(d) {
  s <- surveys[surveys$transect == d$transect[1], ]; W <- windows_for(s); d <- d[order(d$date), ]
  do.call(rbind, lapply(names(W), function(w) {
    x <- d[d$date >= W[[w]][1] & d$date <= W[[w]][2], ]; j <- which.max(x$depth)
    sd_ <- surge_day[[paste(s$transect, w)]]
    data.frame(transect = s$transect, block_id = d$block_id[1], window = w, n_days = nrow(x),
               max_depth_cm = x$depth[j], max_depth_date = x$date[j],
               depth_on_surge_day_cm = if (length(x$depth[x$date == sd_])) x$depth[x$date == sd_] else NA,
               longest_flooded_run_d = max_run(x$depth > 0), longest_dry_run_d = max_run(x$depth <= 0),
               n_extrapolated = sum(x$driver_extrapolated %in% TRUE),
               depth_measure = if (all(is.na(x$depth_hi_cm)) || lower_measure != "high_tide") "daily_mean" else "high_tide")
  }))
}))
write.csv(bl_ev, file.path("data", "block_hydro_events.csv"), row.names = FALSE)

## ---- report ---------------------------------------------------------------------
cat(sprintf("Wilcox reference %d-%d: Q10 %.0f, Q90 %.0f m3/s\n", ref[1], ref[2], q10, q90))
print(transform(regime[, c("transect", "window", "years", "mean_Q_cms", "share_below_ref_q10", "low_months_per_yr",
                           "longest_low_flow_run_d", "rank_of_mean_among_equal_windows", "n_equal_windows", "p_low_months_vs_ref")],
                mean_Q_cms = round(mean_Q_cms), share_below_ref_q10 = round(share_below_ref_q10, 3),
                low_months_per_yr = round(low_months_per_yr, 2), p_low_months_vs_ref = signif(p_low_months_vs_ref, 2)),
      row.names = FALSE)
cat(sprintf("\nRiver salinity bridge R2 %.2f; observed Gopher River 90th percentile %.1f ppt\n",
            summary(m_river)$r.squared, sal_p90))
cat("\nTropical cyclones per decade passing within each filter (any intensity / hurricane strength there):\n")
if (!is.null(storms)) print(regime[, c("transect", "window", "years", grep("per_decade", names(regime), value = TRUE))], digits = 2, row.names = FALSE)
cat("\nStorms per window passing within each filter (cumulative), strongest within 50 and 100 mi:\n")
print(tr_ev[, c("transect", "window", paste0("storms_within_", buffers_mi, "mi"), paste0("hurricanes_within_", buffers_mi, "mi"),
                "strongest_within_50mi", "strongest_within_100mi")], row.names = FALSE)
print(transform(tr_ev[, c("transect", "window", "surge_max_cm", "surge_date", "longest_low_flow_run_d",
                          "sal_index_max30_ppt", "sal_index_longest_run_above_p90_d", "sal_gr_obs_max30_ppt", "sal_wp_obs_max30_ppt")],
                surge_max_cm = round(surge_max_cm), sal_index_max30_ppt = round(sal_index_max30_ppt, 1),
                sal_gr_obs_max30_ppt = round(sal_gr_obs_max30_ppt, 1), sal_wp_obs_max30_ppt = round(sal_wp_obs_max30_ppt, 1)),
      row.names = FALSE)
cat("\nBlock events, pre_t2 minus pre_t1 (median over blocks):\n")
w1 <- bl_ev[bl_ev$window == "pre_t1", ]; w2 <- bl_ev[bl_ev$window == "pre_t2", ]
dd <- merge(w1, w2, by = c("transect", "block_id"), suffixes = c("_1", "_2"))
print(do.call(rbind, lapply(split(dd, dd$transect), function(x) data.frame(
  transect = x$transect[1], blocks = nrow(x),
  d_max_depth_cm = round(median(x$max_depth_cm_2 - x$max_depth_cm_1), 1),
  d_depth_on_surge_cm = round(median(x$depth_on_surge_day_cm_2 - x$depth_on_surge_day_cm_1), 1),
  d_flooded_run_d = median(x$longest_flooded_run_d_2 - x$longest_flooded_run_d_1),
  d_dry_run_d = median(x$longest_dry_run_d_2 - x$longest_dry_run_d_1)))), row.names = FALSE)
cat("\nWrote data/discharge_regime.csv, transect_hydro_events.csv, block_hydro_events.csv\n")
