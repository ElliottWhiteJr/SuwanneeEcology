## =============================================================================
##  CFF ENVIRONMENTAL TOLERANCE FILTER - STATISTICAL WORKFLOW
##  Companion analysis to the CFF tolerance-filter manuscript (conceptual Figure 1)
## -----------------------------------------------------------------------------
##  The conceptual figure makes five claims. Each stage below tests one or more:
##
##    A1  One common species pool spans the riverine-tidal continuum   -> Stage A
##    A2  Each tolerance is a filter with estimable selectivity        -> Stages 4, 5
##    A3  Filtering produces three distinct assemblages                -> Stage 6
##    B1  The dominant filter changes with distance from the mouth     -> Stages 4, 5
##    B2  Over time, sites move toward the tidal assemblage            -> Stage 6
##
##  Stage 2 tests the precondition for B2 (that the environment changed).
##  Stage 3 checks the filter axes themselves (the shade-flood trade-off).
##  Stage 7 runs the sensitivity analyses.
##
##  DESIGN NOTE. There are only 3 transects x 2 surveys. Replication therefore
##  comes from trees, species, and segments within transects. "Transect" is a
##  fixed, 3-level factor throughout: the models can show that filter strength
##  differs among the three positions, and Stage 2 shows how those positions
##  differ environmentally, but no model here can statistically separate the
##  environment from site identity. Write the paper with that boundary stated.
##
##  HOW TO RUN
##    SIMULATE <- TRUE  runs everything on synthetic data shaped like the
##                      Suwannee dataset, so the pipeline can be inspected.
##    SIMULATE <- FALSE reads the real files described in "INPUT FILES" below.
##    Set environment variable CFF_QUICK=TRUE for a fast test run (few permutations).
##
##  PACKAGES: dplyr, tidyr, ggplot2, glmmTMB, emmeans, mclust.
##  Beta-diversity partitioning, Mann-Kendall/Sen, trait null models, and the
##  maximum-entropy (CATS) model are written out below rather than pulled from
##  betapart / modifiedmk / FD, so every step is visible and editable.
## =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2)
  library(glmmTMB); library(emmeans); library(mclust)
})

## -----------------------------------------------------------------------------
## 0. SETTINGS
## -----------------------------------------------------------------------------
SIMULATE <- TRUE
QUICK    <- as.logical(Sys.getenv("CFF_QUICK", "FALSE"))

data_dir <- "data"
out_dir  <- "cff_outputs"
dir.create(out_dir, showWarnings = FALSE)

seg_len_m        <- 30     # target segment length; Stage 7 re-runs at 20 and 50 m
belt_width_m     <- 10     # belt transect width (5 m each side)
crowd_radius_m   <- 5      # neighbourhood radius for the crowding covariate
hydro_window_yr  <- 6      # equal-length windows before t1 and before t2
include_multistem <- FALSE # main analysis follows the manuscript (excluded)

n_null        <- if (QUICK) 99  else 999   # trait-shuffle null communities
n_perm_maxent <- if (QUICK) 49  else 199   # maxent permutations
n_mc_hydro    <- if (QUICK) 20  else 200   # hindcast-uncertainty draws
n_boot_clust  <- if (QUICK) 10  else 200   # block bootstrap for cluster number
n_perm_change <- if (QUICK) 499 else 9999  # sign-flip permutations
n_trait_draws <- if (QUICK) 4   else 50    # tolerance-score uncertainty draws
hindcast_ar1  <- 0.9   # lag-1 autocorrelation of hindcast residuals.
                       # EDIT: take this from the well-vs-river-stage regression.
block_len     <- 3     # adjacent segments per block (spatial autocorrelation)

set.seed(20261202)
lev <- c("Upper", "Middle", "Lower")   # upstream -> coast; order matters below

## Transect metadata.
## EDIT: replace the survey years with the actual year each transect was surveyed.
## The manuscript gives 1995-1997 for t1 and 2017 or 2019 for t2.
transects <- data.frame(
  transect = lev,
  rkm      = c(42, 20, 5),
  length_m = c(1009, 411, 145.5),
  t1_year  = c(1996, 1996, 1996),
  t2_year  = c(2019, 2017, 2017)
)
transects$interval_yr <- transects$t2_year - transects$t1_year

## -----------------------------------------------------------------------------
## INPUT FILES (used when SIMULATE <- FALSE)
## -----------------------------------------------------------------------------
## trees.csv   one row per stem ever recorded
##   tree_id, transect (Upper/Middle/Lower), species, dist_m (distance along
##   central line), side (E/W), dbh1 (cm, NA for recruits), dbh2 (cm, NA if
##   dead), status (survivor / dead / recruit), reloc_ambiguous (TRUE if scored
##   dead because it could not be found, rather than found as a snag),
##   multistem (TRUE/FALSE)
## traits.csv  one row per species in the pool
##   species, shade, flood, salinity (1-4 scores), and the plausible range
##   where sources disagree: shade_min, shade_max, flood_min, flood_max,
##   salinity_min, salinity_max
## hydro_daily.csv   hindcast water level, 1990-2018
##   date, transect, wl_cm (relative to ground surface), wl_se (prediction SE)
## gage_daily.csv
##   date, Q_cms (Wilcox discharge), sal_gr_ppt (Gopher River salinity, NA
##   outside its record), sl_cm (Cedar Key water level anomaly)
## wells_daily.csv
##   date, transect, ec_uScm (daily mean groundwater conductivity)
## -----------------------------------------------------------------------------

## -----------------------------------------------------------------------------
## 1. DATA: simulate or read
## -----------------------------------------------------------------------------
simulate_cff <- function(transects) {
  ## Synthetic data with a known answer: salinity filtering is built in at the
  ## Lower transect and strengthens toward the coast; flood tolerance varies
  ## little among species, as in the real pool. Use it to check that each stage
  ## recovers what was planted before trusting it on the real data.
  n_sp <- 30
  sp <- sprintf("SP%02d", 1:n_sp)
  shade <- sample(1:4, n_sp, TRUE, prob = c(.3, .3, .25, .15))
  flood <- sample(2:3, n_sp, TRUE); flood[sample(n_sp, 2)] <- c(1, 4)
  sal   <- pmin(4, pmax(1, round(2.5 - 0.4 * (shade - 2.5) + rnorm(n_sp, 0, 0.9))))
  rng <- function(x) list(lo = pmax(1, x - rbinom(length(x), 1, .3)),
                          hi = pmin(4, x + rbinom(length(x), 1, .3)))
  r_sh <- rng(shade); r_fl <- rng(flood); r_sa <- rng(sal)
  traits <- data.frame(species = sp, shade, flood, salinity = sal,
                       shade_min = r_sh$lo, shade_max = r_sh$hi,
                       flood_min = r_fl$lo, flood_max = r_fl$hi,
                       salinity_min = r_sa$lo, salinity_max = r_sa$hi)

  zc <- function(x) (x - mean(x)) / sd(x)
  S <- cbind(shade = zc(shade), flood = zc(flood), sal = zc(sal))
  b_comp <- list(Upper = c(-0.5, 0.3, -1.0), Middle = c(-0.2, 0.1, 0), Lower = c(0, 0, 1.2))
  b_mort <- list(Upper = c(0.3, -0.2, 0), Middle = c(0, 0, -0.4), Lower = c(0, 0, -0.7))
  base_h <- c(Upper = 0.012, Middle = 0.02, Lower = 0.03)
  dens   <- c(Upper = 450, Middle = 600, Lower = 900)          # stems per ha
  rec    <- c(Upper = 0, Middle = 1.5, Lower = 3)              # recruits per ha per yr

  trees <- list()
  for (i in seq_len(nrow(transects))) {
    tr <- transects$transect[i]; L <- transects$length_m[i]; Tt <- transects$interval_yr[i]
    area_ha <- L * 10 / 1e4
    n <- rpois(1, dens[tr] * area_ha)
    w <- as.vector(exp(S %*% b_comp[[tr]]))
    spp <- sample(sp, n, TRUE, prob = w / sum(w)); idx <- match(spp, sp)
    dbh1 <- 10 + rlnorm(n, 2.4, 0.7)
    h <- base_h[tr] * as.vector(exp(S[idx, ] %*% b_mort[[tr]]))
    dead <- rbinom(n, 1, 1 - exp(-h * Tt))
    rgr <- pmax(0, rnorm(n, ifelse(tr == "Upper", 0.012, 0.007), 0.005))
    d <- data.frame(transect = tr, species = spp, dist_m = runif(n, 0, L),
                    side = sample(c("E", "W"), n, TRUE), dbh1 = dbh1,
                    dbh2 = ifelse(dead == 1, NA, dbh1 * exp(rgr * Tt)),
                    status = ifelse(dead == 1, "dead", "survivor"))
    n_rec <- rpois(1, rec[tr] * area_ha * Tt)
    if (n_rec > 0) {
      present <- unique(spp)
      wr <- exp(1.0 * S[match(present, sp), "sal"])
      d <- rbind(d, data.frame(transect = tr,
                               species = present[sample.int(length(present), n_rec, TRUE, prob = wr)],
                               dist_m = runif(n_rec, 0, L), side = sample(c("E", "W"), n_rec, TRUE),
                               dbh1 = NA, dbh2 = 10 + rexp(n_rec, 1 / 3), status = "recruit"))
    }
    trees[[tr]] <- d
  }
  trees <- do.call(rbind, trees)
  trees$tree_id <- seq_len(nrow(trees))
  trees$reloc_ambiguous <- trees$status == "dead" & runif(nrow(trees)) < 0.15
  trees$multistem <- runif(nrow(trees)) < 0.04

  dates <- seq(as.Date("1990-01-01"), as.Date("2018-12-31"), by = "day")
  nd  <- length(dates); doy <- as.numeric(format(dates, "%j"))
  yr  <- as.numeric(format(dates, "%Y")) + (doy - 1) / 365
  ar  <- function(n, sd, phi = 0.95)
    as.numeric(stats::filter(rnorm(n, 0, sd * sqrt(1 - phi^2)), phi, method = "recursive"))
  season <- exp(-((doy - 90) / 35)^2)                       # spring pulse, ~1 April
  logQ <- 5.5 + 1.0 * season - 0.006 * (yr - 1990) + ar(nd, 0.6)
  sl   <- 0.213 * (yr - 1990) + ar(nd, 8, 0.8)                # cm; 2.13 mm/yr
  hydro <- rbind(
    data.frame(date = dates, transect = "Upper",  wl_cm = 6 + 34 * season + 12 * (logQ - 5.5) + ar(nd, 5), wl_se = 6),
    data.frame(date = dates, transect = "Middle", wl_cm = -16 + 10 * season + 6 * (logQ - 5.5) + 0.3 * sl + ar(nd, 8), wl_se = 12),
    data.frame(date = dates, transect = "Lower",  wl_cm = -4 + 0.6 * sl + 3 * (logQ - 5.5) + ar(nd, 6, 0.7), wl_se = 5))
  sal_gr <- exp(-2 - 0.9 * (logQ - 5.5) + 0.01 * sl + ar(nd, 0.4, 0.8))
  sal_gr[dates < as.Date("1999-06-24") | dates > as.Date("2015-09-30")] <- NA
  gage <- data.frame(date = dates, Q_cms = exp(logQ), sal_gr_ppt = sal_gr, sl_cm = sl)
  wl <- dates >= as.Date("2016-06-01") & dates <= as.Date("2018-07-31")
  wu <- dates >= as.Date("2017-05-01") & dates <= as.Date("2018-07-31")
  wells <- rbind(
    data.frame(date = dates[wl], transect = "Lower",
               ec_uScm = 1400 - 350 * (logQ[wl] - 5.5) + 10 * sl[wl] + ar(sum(wl), 120, 0.9)),
    data.frame(date = dates[wu], transect = "Upper",
               ec_uScm = 650 - 60 * (logQ[wu] - 5.5) + ar(sum(wu), 30, 0.9)))
  list(trees = trees, traits = traits, hydro = hydro, gage = gage, wells = wells)
}

if (SIMULATE) {
  dat <- simulate_cff(transects)
} else {
  rd <- function(f) read.csv(file.path(data_dir, f), stringsAsFactors = FALSE)
  dat <- list(trees = rd("trees.csv"), traits = rd("traits.csv"),
              hydro = rd("hydro_daily.csv"), gage = rd("gage_daily.csv"),
              wells = rd("wells_daily.csv"))
  for (k in c("hydro", "gage", "wells")) dat[[k]]$date <- as.Date(dat[[k]]$date)
  for (k in c("reloc_ambiguous", "multistem"))
    dat$trees[[k]] <- as.logical(dat$trees[[k]])
}

## Basic integrity checks: every species needs tolerance scores, statuses must
## be the three expected values, and DBH must be present where it should be.
stopifnot(all(unique(dat$trees$species) %in% dat$traits$species),
          all(dat$trees$status %in% c("survivor", "dead", "recruit")),
          all(!is.na(dat$trees$dbh1[dat$trees$status != "recruit"])),
          all(!is.na(dat$trees$dbh2[dat$trees$status != "dead"])))

## -----------------------------------------------------------------------------
## 1b. PREPARATION: segments, basal area, community tables
## -----------------------------------------------------------------------------
prep_trees <- function(trees, transects, seg_len, include_multistem = FALSE) {
  tr <- trees
  if (!include_multistem) tr <- tr[!tr$multistem, ]
  tr <- left_join(tr, transects[, c("transect", "rkm", "length_m", "interval_yr")], by = "transect")
  ## Equal-length segments that tile each transect exactly (no partial end
  ## segment). The Lower transect yields few segments at any length; report
  ## that imbalance rather than letting pooled statistics hide it.
  n_seg   <- pmax(1, round(tr$length_m / seg_len))
  eff_len <- tr$length_m / n_seg
  tr$seg  <- pmin(n_seg, floor(tr$dist_m / eff_len) + 1)
  tr$segment_id  <- paste(tr$transect, sprintf("%03d", tr$seg), sep = "_")
  tr$seg_area_ha <- eff_len * belt_width_m / 1e4
  tr$ba1 <- ifelse(is.na(tr$dbh1), 0, pi * (tr$dbh1 / 200)^2)   # m^2
  tr$ba2 <- ifelse(is.na(tr$dbh2), 0, pi * (tr$dbh2 / 200)^2)
  tr$transect <- factor(tr$transect, levels = lev)
  tr
}

community_long <- function(tr) {
  ## t1 community = everything alive at t1 (later survivors + later dead).
  ## t2 community = survivors + recruits.
  t1 <- tr |> filter(status %in% c("survivor", "dead")) |>
    group_by(transect, segment_id, seg, species) |>
    summarise(ba = sum(ba1), n = n(), .groups = "drop") |> mutate(survey = "t1")
  t2 <- tr |> filter(status %in% c("survivor", "recruit")) |>
    group_by(transect, segment_id, seg, species) |>
    summarise(ba = sum(ba2), n = n(), .groups = "drop") |> mutate(survey = "t2")
  bind_rows(t1, t2)
}

comm_matrix <- function(cl, level = c("segment", "transect"), weight = "ba", pool) {
  level <- match.arg(level)
  key <- if (level == "segment") paste(cl$segment_id, cl$survey, sep = "|")
         else paste(cl$transect, cl$survey, sep = "|")
  M <- tapply(cl[[weight]], list(key, factor(cl$species, levels = pool)), sum)
  M[is.na(M)] <- 0
  M <- M[rowSums(M) > 0, , drop = FALSE]
  meta <- data.frame(community = rownames(M),
                     unit = sub("\\|.*$", "", rownames(M)),
                     survey = sub("^.*\\|", "", rownames(M)))
  meta$transect <- factor(sub("_.*$", "", meta$unit), levels = lev)
  if (level == "segment") meta$seg <- as.integer(sub("^.*_", "", meta$unit))
  list(P = M / rowSums(M), M = M, meta = meta)
}

tr_main <- prep_trees(dat$trees, transects, seg_len_m, include_multistem)
cl_main <- community_long(tr_main)
pool    <- sort(unique(tr_main$species))
Tr      <- as.matrix(dat$traits[match(pool, dat$traits$species), c("shade", "flood", "salinity")])
rownames(Tr) <- pool

cat("\nSegments per transect (target length", seg_len_m, "m):\n")
print(tapply(tr_main$seg, tr_main$transect, max))

results <- list()

## =============================================================================
## STAGE A. IS THERE ONE COMMON POOL?  (claim A1)
## -----------------------------------------------------------------------------
## If downstream communities are filtered subsets of one pool, dissimilarity
## between transects should be mostly NESTEDNESS (species lost) rather than
## TURNOVER (species replaced). Baselga (2010) Sorensen partition.
## =============================================================================
baselga_pair <- function(x, y) {
  a <- sum(x & y); b <- sum(x & !y); c <- sum(!x & y)
  sor <- (b + c) / (2 * a + b + c)
  sim <- if ((a + min(b, c)) == 0) 0 else min(b, c) / (a + min(b, c))
  c(shared = a, only_first = b, only_second = c,
    beta_sorensen = sor, beta_turnover = sim, beta_nestedness = sor - sim)
}

ct <- comm_matrix(cl_main, "transect", "n", pool)
pa <- ct$M > 0
pairs <- list(c("Upper", "Middle"), c("Upper", "Lower"), c("Middle", "Lower"))
beta_space <- do.call(rbind, lapply(c("t1", "t2"), function(s) do.call(rbind, lapply(pairs, function(p) {
  data.frame(survey = s, pair = paste(p, collapse = "-"),
             t(baselga_pair(pa[paste(p[1], s, sep = "|"), ], pa[paste(p[2], s, sep = "|"), ])))
}))))
beta_time <- do.call(rbind, lapply(lev, function(t)
  data.frame(transect = t, t(baselga_pair(pa[paste(t, "t1", sep = "|"), ], pa[paste(t, "t2", sep = "|"), ])))))
results$beta_space <- beta_space; results$beta_time <- beta_time
cat("\n[Stage A] Spatial beta diversity (turnover vs nestedness):\n"); print(beta_space, digits = 3)
cat("\n[Stage A] Temporal beta diversity within transects (t1 vs t2):\n"); print(beta_time, digits = 3)

## =============================================================================
## STAGE 2. DID THE ENVIRONMENT CHANGE?  (precondition for claim B2)
## =============================================================================

## 2a. Flooding descriptors in equal-length windows before each survey, with
##     hindcast uncertainty propagated by adding AR(1) errors scaled to wl_se.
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

flood_windows <- do.call(rbind, lapply(lev, function(t) {
  h <- dat$hydro[dat$hydro$transect == t, ]; h <- h[order(h$date), ]
  wd <- window_dates(t)
  if (wd$pre_t1[1] < min(h$date))
    warning(t, ": pre-t1 window starts before the hindcast; it is truncated.")
  in_w <- lapply(wd, function(w) h$date >= w[1] & h$date <= w[2])
  draws <- replicate(n_mc_hydro, {
    wl <- h$wl_cm + ar1_noise(nrow(h), mean(h$wl_se), hindcast_ar1)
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
## Use the model for prediction only; for inference, block-bootstrap by year.

gw_models <- list()
for (t in unique(dat$wells$transect)) {
  w <- merge(dat$wells[dat$wells$transect == t, ], g[, c("date", "logQ30", "sl_cm")], by = "date")
  gw_models[[t]] <- lm(ec_uScm ~ logQ30 + sl_cm, data = w)
  g[[paste0("gw_ec_index_", t)]] <- predict(gw_models[[t]], newdata = g)
  cat(sprintf("[Stage 2c] Groundwater EC model, %s: R2 = %.2f (n days = %d)\n",
              t, summary(gw_models[[t]])$r.squared, nrow(w)))
}
## The Middle transect has no wells, so it has no groundwater index. Say so in
## the paper rather than borrowing one from a neighbouring transect.

sal_annual <- g |>
  mutate(year = as.integer(format(date, "%Y"))) |>
  group_by(year) |>
  summarise(across(c(river_sal_index, starts_with("gw_ec_index")), ~ mean(.x, na.rm = TRUE)))
sal_trends <- sal_annual |>
  pivot_longer(-year, names_to = "index") |>
  group_by(index) |>
  summarise(as.data.frame(t(mk_sen(value, year))), .groups = "drop")
results$salinity_trends <- sal_trends
cat("\n[Stage 2b-c] Trend tests (Mann-Kendall with pre-whitening; Sen slope per year):\n")
print(as.data.frame(bind_rows(flood_trends |> rename(series = metric),
                              sal_trends |> mutate(transect = "river/gw") |> rename(series = index))),
      digits = 3, row.names = FALSE)

## =============================================================================
## STAGE 3. THE FILTER AXES  (are the three tolerances usable filters?)
## =============================================================================
## 3a. Variation of each tolerance across the pool. A tolerance that barely
##     varies cannot sort species along the continuum. If flood tolerance is
##     like that, report flooding as a pre-filter on the regional pool.
trait_var <- data.frame(trait = colnames(Tr),
                        sd = apply(Tr, 2, sd),
                        n_levels_used = apply(Tr, 2, function(x) length(unique(x))),
                        prop_modal_level = apply(Tr, 2, function(x) max(table(x)) / length(x)))
## 3b. The shade-flood trade-off, tested directly across species (permutation
##     p-values, which are exact enough for ~30 tied ordinal scores).
perm_cor <- function(x, y, n = 9999) {
  r <- cor(x, y, method = "spearman")
  null <- replicate(n, cor(x, sample(y), method = "spearman"))
  c(rho = r, p_two_sided = (sum(abs(null) >= abs(r)) + 1) / (n + 1))
}
trait_cor <- rbind(shade_flood    = perm_cor(Tr[, "shade"], Tr[, "flood"]),
                   shade_salinity = perm_cor(Tr[, "shade"], Tr[, "salinity"]),
                   flood_salinity = perm_cor(Tr[, "flood"], Tr[, "salinity"]))
results$trait_var <- trait_var; results$trait_cor <- trait_cor
cat("\n[Stage 3] Tolerance variation across the pool:\n"); print(trait_var, digits = 3, row.names = FALSE)
cat("\n[Stage 3] Trade-offs among tolerances across species (prediction: shade-flood rho < 0):\n"); print(trait_cor, digits = 3)

## =============================================================================
## STAGE 4. FILTER SELECTIVITY FROM COMPOSITION  (claims A2, B1)
## -----------------------------------------------------------------------------
## 4a. Community-weighted mean (CWM) and functional dispersion (FDis) of each
##     tolerance, compared with null communities in which tolerance scores are
##     shuffled among pool species (abundances held fixed). Rows are shuffled
##     jointly, preserving correlations among the three tolerances.
##     SES > 0 on CWM = community shifted toward tolerant species (filtering).
##     SES < 0 on FDis = trait range compressed (convergence under filtering).
## =============================================================================
fdis_mat <- function(P, Tr, cwm) {
  matrix(vapply(seq_len(ncol(Tr)), function(k)
    rowSums(P * abs(matrix(Tr[, k], nrow(P), ncol(P), byrow = TRUE) - cwm[, k])),
    numeric(nrow(P))), nrow = nrow(P), dimnames = list(rownames(P), colnames(Tr)))
}

trait_filter_ses <- function(cm, Tr, n_null) {
  P <- cm$P
  obs_cwm  <- P %*% Tr
  obs_fdis <- fdis_mat(P, Tr, obs_cwm)
  nc <- array(NA_real_, c(nrow(P), ncol(Tr), n_null)); nf <- nc
  for (r in seq_len(n_null)) {
    Tn <- Tr[sample(nrow(Tr)), , drop = FALSE]
    cw <- P %*% Tn; nc[, , r] <- cw; nf[, , r] <- fdis_mat(P, Tn, cw)
  }
  summarise_null <- function(obs, nul, what) {
    mu <- apply(nul, c(1, 2), mean); sdv <- apply(nul, c(1, 2), sd)
    ge <- apply(sweep(nul, c(1, 2), obs, ">="), c(1, 2), sum)
    le <- apply(sweep(nul, c(1, 2), obs, "<="), c(1, 2), sum)
    data.frame(cm$meta[rep(seq_len(nrow(P)), ncol(Tr)), ],
               trait = rep(colnames(Tr), each = nrow(P)), metric = what,
               observed = as.vector(obs),
               ses = as.vector(ifelse(sdv > 0, (obs - mu) / sdv, NA)),
               p_upper = as.vector((ge + 1) / (n_null + 1)),
               p_lower = as.vector((le + 1) / (n_null + 1)))
  }
  rbind(summarise_null(obs_cwm, nc, "CWM"), summarise_null(obs_fdis, nf, "FDis"))
}

cm_seg <- comm_matrix(cl_main, "segment", "ba", pool)
cm_tr  <- comm_matrix(cl_main, "transect", "ba", pool)
ses_seg <- trait_filter_ses(cm_seg, Tr, n_null)
ses_tr  <- trait_filter_ses(cm_tr,  Tr, n_null)
results$ses_segment <- ses_seg; results$ses_transect <- ses_tr

ses_summary <- ses_seg |>
  group_by(transect, survey, trait, metric) |>
  summarise(n_segments = n(), mean_ses = mean(ses, na.rm = TRUE),
            prop_sig_upper = mean(p_upper < 0.05), prop_sig_lower = mean(p_lower < 0.05),
            .groups = "drop")
results$ses_summary <- ses_summary
cat("\n[Stage 4a] Mean segment-level SES of the CWM (predictions: salinity SES high at Lower and rising over time; flood/shade structure upstream):\n")
print(as.data.frame(ses_summary |> filter(metric == "CWM") |>
        select(transect, survey, trait, n_segments, mean_ses, prop_sig_upper)), digits = 3, row.names = FALSE)

## Did filter strength change between surveys within transects? Paired over
## segments present at both times (Wilcoxon signed-rank).
ses_change <- ses_seg |>
  filter(metric == "CWM") |>
  select(transect, unit, survey, trait, ses) |>
  pivot_wider(names_from = survey, values_from = ses) |>
  filter(!is.na(t1), !is.na(t2)) |>
  group_by(transect, trait) |>
  summarise(n = n(), median_change = median(t2 - t1),
            p_wilcoxon = if (n() >= 5) suppressWarnings(wilcox.test(t2, t1, paired = TRUE)$p.value) else NA,
            .groups = "drop")
results$ses_change <- ses_change
cat("\n[Stage 4a] Change in CWM SES, t2 minus t1, paired by segment:\n"); print(as.data.frame(ses_change), digits = 3, row.names = FALSE)

## 4b. Maximum-entropy community model (CATS; Shipley et al. 2006).
##     The prior is the pooled relative abundance of the common species pool
##     (Panel A, left box). Each lambda is the selectivity of one filter (the
##     "selectivity unknown" in the legend): lambda > 0 favours species that
##     score high on that tolerance. Significance: does adding the trait
##     constraints explain more of the observed abundances than the pool prior
##     alone, relative to shuffled traits? Traits are standardised so lambdas
##     are comparable across tolerances.
##     Caution: the pooled prior includes the focal community. For a stricter
##     test, rebuild the prior leaving out the focal transect.
maxent_fit <- function(cvec, Ts, prior) {
  obj <- function(l) { e <- as.vector(Ts %*% l); m <- max(e)
                       log(sum(prior * exp(e - m))) + m - sum(l * cvec) }
  gr  <- function(l) { e <- as.vector(Ts %*% l); w <- prior * exp(e - max(e))
                       colSums((w / sum(w)) * Ts) - cvec }
  o <- optim(rep(0, ncol(Ts)), obj, gr, method = "BFGS",
             control = list(maxit = 1000, reltol = 1e-12))
  e <- as.vector(Ts %*% o$par); w <- prior * exp(e - max(e))
  list(lambda = setNames(o$par, colnames(Ts)), p = w / sum(w), converged = o$convergence == 0)
}
kl <- function(obs, pred) { i <- obs > 0; sum(obs[i] * log(obs[i] / pred[i])) }

maxent_test <- function(pobs, Ts, prior, n_perm) {
  f <- maxent_fit(colSums(pobs * Ts), Ts, prior)
  kl0 <- kl(pobs, prior)
  stat <- 1 - kl(pobs, f$p) / kl0
  null <- replicate(n_perm, {
    Tn <- Ts[sample(nrow(Ts)), , drop = FALSE]
    1 - kl(pobs, maxent_fit(colSums(pobs * Tn), Tn, prior)$p) / kl0
  })
  c(f$lambda, info_explained = stat, p_perm = (sum(null >= stat) + 1) / (n_perm + 1),
    converged = f$converged)
}

Ts <- scale(Tr)
prior <- colSums(cm_tr$M); prior <- (prior + 1e-6 * sum(prior)) / sum(prior + 1e-6 * sum(prior))
maxent_res <- do.call(rbind, lapply(seq_len(nrow(cm_tr$P)), function(i)
  data.frame(cm_tr$meta[i, c("transect", "survey")],
             t(maxent_test(cm_tr$P[i, ], Ts, prior, n_perm_maxent)))))
results$maxent <- maxent_res
cat("\n[Stage 4b] Maximum-entropy filter selectivities (lambda per SD of tolerance):\n")
print(maxent_res, digits = 3, row.names = FALSE)

## =============================================================================
## STAGE 5. DEMOGRAPHIC FILTERING  (core test of claims A2 and B1)
## -----------------------------------------------------------------------------
## Filtering is demographic: species survive, grow and recruit differently
## according to their tolerances, and differently at each position. The
## tolerance x transect interactions are the filter selectivities along the
## continuum, estimated with replication from individual trees.
## =============================================================================
add_crowding <- function(tr, r) {
  ## Summed t1 basal area of neighbours within r metres. Trees sit at their
  ## distance along the line, laterally at +/-2.5 m by side (the survey records
  ## side, not offset). This term absorbs autogenic self-thinning, so that
  ## post-logging stand development is not credited to the tolerance terms.
  ## Trees near transect ends have truncated neighbourhoods; if that matters,
  ## add distance-to-end as a covariate or drop trees within r of the ends.
  tr$y <- ifelse(tr$side == "E", 2.5, -2.5)
  tr$crowd_ba <- NA_real_
  for (t in lev) {
    i <- which(tr$transect == t & tr$status %in% c("survivor", "dead"))
    if (length(i) < 2) next
    W <- as.matrix(dist(cbind(tr$dist_m[i], tr$y[i]))) <= r
    diag(W) <- FALSE
    tr$crowd_ba[i] <- as.vector(W %*% tr$ba1[i])
  }
  tr
}

centre_traits <- function(d, traits_tab, pool) {
  pm <- colMeans(traits_tab[match(pool, traits_tab$species), c("shade", "flood", "salinity")])
  d <- left_join(d, traits_tab[, c("species", "shade", "flood", "salinity")], by = "species")
  d$shade_c <- d$shade - pm["shade"]
  d$flood_c <- d$flood - pm["flood"]
  d$sal_c   <- d$salinity - pm["salinity"]
  d
}

make_mort_data <- function(tr, traits_tab, pool) {
  d <- tr |> filter(status %in% c("survivor", "dead")) |>
    mutate(dead = as.integer(status == "dead"))
  d <- centre_traits(d, traits_tab, pool)
  d$log_dbh_c <- log(d$dbh1) - mean(log(d$dbh1))
  d$crowd_s   <- as.numeric(scale(d$crowd_ba))
  d
}

## Annual mortality hazard: a complementary log-log link with offset
## log(interval) gives coefficients on the log annual-hazard scale, so
## transects with different survey intervals are comparable.
## Negative tolerance slope = tolerant species die less = that filter is acting.
f_mort <- dead ~ (shade_c + flood_c + sal_c) * transect + log_dbh_c + crowd_s +
  offset(log(interval_yr)) + (1 | species) + (1 | segment_id)

fit_mort <- function(d) glmmTMB(f_mort, family = binomial(link = "cloglog"), data = d)

filter_slopes <- function(m, vars = c("shade_c", "flood_c", "sal_c")) {
  ## Slope of each tolerance at each transect (emtrends), plus the
  ## coast-minus-upstream contrast, which is the Panel B prediction.
  do.call(rbind, lapply(vars, function(v) {
    et <- emtrends(m, ~ transect, var = v, nesting = NULL)  # offset covariate would otherwise be read as nesting
    s  <- as.data.frame(summary(et, infer = TRUE))
    k  <- nrow(s); cvec <- c(-1, rep(0, k - 2), 1)
    cn <- as.data.frame(summary(contrast(et, list(coast_minus_upstream = cvec)), infer = TRUE))
    std <- function(x, lab) data.frame(term = lab, trait = v,
      slope = x[[grep("trend|estimate", names(x))[1]]], SE = x$SE,
      lo95 = x[[grep("LCL|lower", names(x))[1]]], hi95 = x[[grep("UCL|upper", names(x))[1]]],
      p = x$p.value)
    rbind(std(s, as.character(s$transect)), std(cn, "coast_minus_upstream"))
  }))
}

tr_main <- add_crowding(tr_main, crowd_radius_m)
dm <- make_mort_data(tr_main, dat$traits, pool)
m_mort <- fit_mort(dm)
mort_slopes <- filter_slopes(m_mort)
results$m_mort <- m_mort; results$mort_slopes <- mort_slopes
cat("\n[Stage 5a] Mortality: log annual-hazard slope per tolerance unit, by transect.\n",
    "         Prediction: sal_c slope most negative at the coast (contrast < 0).\n")
print(mort_slopes, digits = 3, row.names = FALSE)
## Residual checks: DHARMa::simulateResiduals(m_mort) |> plot() if installed.

## 5b. Growth of survivors: annualised relative growth rate.
dg <- dm |> filter(dead == 0) |>
  left_join(tr_main |> select(tree_id, dbh2_g = dbh2), by = "tree_id") |>
  mutate(rgr = log(dbh2_g / dbh1) / interval_yr) |> filter(is.finite(rgr))
m_grow <- glmmTMB(rgr ~ (shade_c + flood_c + sal_c) * transect + log_dbh_c + crowd_s +
                    (1 | species) + (1 | segment_id), data = dg)
grow_slopes <- filter_slopes(m_grow)
results$m_grow <- m_grow; results$grow_slopes <- grow_slopes
cat("\n[Stage 5b] Growth: RGR slope per tolerance unit (positive = tolerant species grow faster):\n")
print(grow_slopes, digits = 3, row.names = FALSE)

## 5c. Ingrowth (recruits). Counts of recruits per species per segment, for
##     species present in that transect at t1 (the manuscript reports recruits
##     from extant species only). Offset: area x years. Local t1 basal area of
##     the species stands in for seed source.
##     A transect with zero recruits (Upper, in the real data) cannot inform
##     trait x transect terms (complete separation), so it is dropped here and
##     reported descriptively. With ~60 recruits in total, treat these
##     estimates as weak evidence.
make_rec_data <- function(tr, traits_tab, pool) {
  pres <- tr |> filter(status %in% c("survivor", "dead")) |> distinct(transect, species)
  segs <- tr |> distinct(transect, segment_id, seg_area_ha, interval_yr)
  grid <- inner_join(segs, pres, by = "transect", relationship = "many-to-many")
  recs <- tr |> filter(status == "recruit") |> count(segment_id, species, name = "recruits")
  ba_l <- tr |> filter(status %in% c("survivor", "dead")) |>
    group_by(segment_id, species) |> summarise(ba1_local = sum(ba1), .groups = "drop")
  grid <- grid |> left_join(recs, by = c("segment_id", "species")) |>
    left_join(ba_l, by = c("segment_id", "species")) |>
    mutate(recruits = coalesce(recruits, 0L), ba1_local = coalesce(ba1_local, 0),
           seed_src = log1p(ba1_local / seg_area_ha))
  centre_traits(grid, traits_tab, pool)
}
dr <- make_rec_data(tr_main, dat$traits, pool)
rec_by_tr <- tapply(dr$recruits, dr$transect, sum)
cat("\n[Stage 5c] Recruits per transect:\n"); print(rec_by_tr)
keep_tr <- names(rec_by_tr)[rec_by_tr > 0]
if (length(keep_tr) >= 2) {
  dr2 <- droplevels(dr[dr$transect %in% keep_tr, ])
  m_rec <- glmmTMB(recruits ~ (shade_c + flood_c + sal_c) * transect + seed_src +
                     offset(log(seg_area_ha * interval_yr)) + (1 | species) + (1 | segment_id),
                   family = nbinom2, data = dr2)
  rec_slopes <- filter_slopes(m_rec)
  results$m_rec <- m_rec; results$rec_slopes <- rec_slopes
  cat("[Stage 5c] Recruitment: log-rate slope per tolerance unit (transects with recruits only):\n")
  print(rec_slopes, digits = 3, row.names = FALSE)
} else cat("[Stage 5c] Fewer than two transects with recruits; recruitment reported descriptively only.\n")

## =============================================================================
## STAGE 6. ASSEMBLAGES AND PATHWAYS  (claims A3, B2)
## =============================================================================
## 6a. How many assemblages? Gaussian mixtures on segment-level CWM vectors
##     (both surveys), 1-4 clusters, compared by BIC. Unlike clustering species
##     by their tolerance scores, this lets "three assemblages" fail.
X <- cm_seg$P %*% Tr
meta6 <- cm_seg$meta
mc <- Mclust(X, G = 1:4, verbose = FALSE)
bic_by_G <- apply(mc$BIC, 1, max, na.rm = TRUE)
cat("\n[Stage 6a] Best BIC by number of clusters (higher is better):\n"); print(round(bic_by_G, 1))
cat("[Stage 6a] Selected number of assemblages:", mc$G, "\n")

## Moving-block bootstrap within transect x survey, because adjacent segments
## are spatially autocorrelated and resampling them singly overstates
## distinctness.
block_resample <- function(meta, block) {
  unlist(lapply(split(seq_len(nrow(meta)), paste(meta$transect, meta$survey)), function(ii) {
    ii <- ii[order(meta$seg[ii])]; n <- length(ii); k <- min(block, n)
    starts <- sample.int(n - k + 1, ceiling(n / k), replace = TRUE)
    head(unlist(lapply(starts, function(s) ii[s:(s + k - 1)])), n)
  }))
}
boot_G <- replicate(n_boot_clust, {
  idx <- block_resample(meta6, block_len)
  fit <- tryCatch(Mclust(X[idx, ], G = 1:4, verbose = FALSE), error = function(e) NULL)
  if (is.null(fit)) NA_integer_ else fit$G
})
cat("[Stage 6a] Block-bootstrap distribution of selected cluster number:\n"); print(table(boot_G, useNA = "ifany"))
results$bic_by_G <- bic_by_G; results$boot_G <- boot_G

## 6b. Classify segments into three states regardless of BIC, so the pathway
##     tests in Panel B can be run; flag the result if BIC did not choose 3.
##     States are labelled by mean salinity CWM: lowest = Riverine,
##     middle = Transition, highest = Tidal.
if (mc$G != 3) warning("BIC did not select 3 assemblages; three-state pathway results are conditional on that assumption.")
mc3 <- Mclust(X, G = 3, verbose = FALSE)
ord <- order(tapply(X[, "salinity"], mc3$classification, mean))
state_lab <- c("Riverine", "Transition", "Tidal")
meta6$state <- factor(state_lab[match(mc3$classification, ord)], levels = state_lab)

trans <- meta6 |> select(unit, transect, survey, state) |>
  pivot_wider(names_from = survey, values_from = state) |> filter(!is.na(t1), !is.na(t2))
trans_tab <- table(t1 = trans$t1, t2 = trans$t2)
up   <- sum(as.integer(trans$t2) > as.integer(trans$t1))
down <- sum(as.integer(trans$t2) < as.integer(trans$t1))
bt <- if (up + down > 0) binom.test(up, up + down, alternative = "greater") else NULL
cat("\n[Stage 6b] Segment state transitions t1 -> t2:\n"); print(trans_tab)
cat(sprintf("[Stage 6b] Moves toward Tidal: %d; away: %d; exact binomial p = %s\n",
            up, down, if (is.null(bt)) "NA" else format.pval(bt$p.value, digits = 3)))
## These moves are not independent (adjacent segments); read the p-value as
## descriptive, and lean on the block sign-flip tests below.
results$transitions <- trans_tab

## 6c. Change vectors in tolerance space. For each segment present in both
##     surveys: delta = CWM(t2) - CWM(t1). Block sign-flip permutation tests
##     whether the mean shift is toward higher salinity tolerance.
cwm_df <- data.frame(meta6[, c("unit", "transect", "seg", "survey")], X)
delta <- cwm_df |>
  pivot_wider(id_cols = c(unit, transect, seg), names_from = survey,
              values_from = c(shade, flood, salinity)) |>
  filter(!is.na(salinity_t1), !is.na(salinity_t2)) |>
  mutate(d_shade = shade_t2 - shade_t1, d_flood = flood_t2 - flood_t1,
         d_salinity = salinity_t2 - salinity_t1)

block_signflip <- function(d, seg, block, n_perm) {
  b <- ceiling(rank(seg, ties.method = "first") / block); nb <- max(b)
  obs <- mean(d)
  null <- replicate(n_perm, mean(d * sample(c(-1, 1), nb, TRUE)[b]))
  c(n_segments = length(d), mean_shift = obs,
    p_greater = (sum(null >= obs) + 1) / (n_perm + 1),
    p_less    = (sum(null <= obs) + 1) / (n_perm + 1))
}
shift_tests <- delta |>
  pivot_longer(c(d_shade, d_flood, d_salinity), names_to = "trait", values_to = "d") |>
  group_by(transect, trait) |>
  summarise(as.data.frame(t(block_signflip(d, seg, block_len, n_perm_change))), .groups = "drop")
results$shift_tests <- shift_tests
cat("\n[Stage 6c] Mean CWM shift t1 -> t2 per segment (prediction: d_salinity > 0, larger toward the coast):\n")
print(as.data.frame(shift_tests), digits = 3, row.names = FALSE)

## 6d. Ordering test along the river. Is the salinity shift larger closer to the
##     mouth? With three transects there are only 3! = 6 label orderings, so the
##     smallest attainable p-value is 1/6 = 0.17. Report this honestly: it is the
##     true strength of evidence for a continuum-wide ordering from three sites.
perms3 <- rbind(c(1, 2, 3), c(1, 3, 2), c(2, 1, 3), c(2, 3, 1), c(3, 1, 2), c(3, 2, 1))
mean_shift <- tapply(delta$d_salinity, delta$transect, mean)[lev]
rkm <- transects$rkm[match(lev, transects$transect)]
obs_rho <- cor(rkm, mean_shift, method = "spearman")
null_rho <- apply(perms3, 1, function(p) cor(rkm[p], mean_shift, method = "spearman"))
cat(sprintf("[Stage 6d] Spearman rho (rkm vs mean salinity shift) = %.2f; permutation p = %.2f (minimum possible 0.17)\n",
            obs_rho, mean(null_rho <= obs_rho)))
results$ordering <- c(rho = obs_rho, p = mean(null_rho <= obs_rho))

## =============================================================================
## STAGE 7. SENSITIVITY ANALYSES
## =============================================================================
sal_coast <- function(sl) sl$slope[sl$trait == "sal_c" & sl$term == "coast_minus_upstream"]

## 7a. Relocation failures: dead-by-absence treated as (i) excluded, (ii) alive.
d_excl <- dm[!(dm$dead == 1 & dm$reloc_ambiguous), ]
d_aliv <- dm; d_aliv$dead[d_aliv$dead == 1 & d_aliv$reloc_ambiguous] <- 0L
sens_reloc <- data.frame(
  scenario = c("main", "ambiguous excluded", "ambiguous alive"),
  sal_coast_minus_upstream = c(sal_coast(mort_slopes),
                               sal_coast(filter_slopes(fit_mort(d_excl))),
                               sal_coast(filter_slopes(fit_mort(d_aliv)))))

## 7b. Multi-stemmed trees included.
tr_ms <- add_crowding(prep_trees(dat$trees, transects, seg_len_m, include_multistem = TRUE), crowd_radius_m)
sens_ms <- data.frame(scenario = "multistem included",
                      sal_coast_minus_upstream = sal_coast(filter_slopes(fit_mort(make_mort_data(tr_ms, dat$traits, pool)))))
results$sens_mort <- rbind(sens_reloc, sens_ms)
cat("\n[Stage 7a-b] Mortality salinity-filter contrast under data-handling alternatives:\n")
print(results$sens_mort, digits = 3, row.names = FALSE)

## 7c. Tolerance-score uncertainty: draw each species' scores within its
##     plausible range and refit the mortality model.
draw_traits <- function(tt) {
  for (v in c("shade", "flood", "salinity")) {
    lo <- tt[[paste0(v, "_min")]]; hi <- tt[[paste0(v, "_max")]]
    tt[[v]] <- lo + vapply(hi - lo, function(w) sample.int(w + 1, 1) - 1L, integer(1))
  }
  tt
}
trait_draws <- do.call(rbind, lapply(seq_len(n_trait_draws), function(i) {
  sl <- tryCatch(filter_slopes(fit_mort(make_mort_data(tr_main, draw_traits(dat$traits), pool))),
                 error = function(e) NULL)
  if (is.null(sl)) NULL else data.frame(draw = i, sl[, c("term", "trait", "slope")])
}))
main_sign <- sign(mort_slopes$slope); names(main_sign) <- paste(mort_slopes$term, mort_slopes$trait)
trait_robust <- trait_draws |>
  group_by(term, trait) |>
  summarise(median_slope = median(slope),
            prop_same_sign = mean(sign(slope) == main_sign[paste(term, trait)]), .groups = "drop")
results$trait_robust <- trait_robust
cat("\n[Stage 7c] Mortality slopes across tolerance-score draws (", n_trait_draws, "draws):\n")
print(as.data.frame(trait_robust), digits = 3, row.names = FALSE)

## 7d. Segment length: re-run the composition-based tests at 20 and 50 m.
sens_seg <- do.call(rbind, lapply(c(20, 50), function(L) {
  cl <- community_long(prep_trees(dat$trees, transects, L, include_multistem))
  cm <- comm_matrix(cl, "segment", "ba", pool)
  s  <- trait_filter_ses(cm, Tr, max(99, n_null %/% 5))
  G  <- Mclust(cm$P %*% Tr, G = 1:4, verbose = FALSE)$G
  s |> filter(metric == "CWM", trait == "salinity") |>
    group_by(transect, survey) |> summarise(mean_ses = mean(ses, na.rm = TRUE), .groups = "drop") |>
    mutate(seg_len_m = L, best_G = G)
}))
results$sens_segment <- sens_seg
cat("\n[Stage 7d] Salinity CWM SES and selected cluster number at other segment lengths:\n")
print(as.data.frame(sens_seg), digits = 3, row.names = FALSE)

## =============================================================================
## FIGURES
## =============================================================================
theme_set(theme_bw(base_size = 11))

p1 <- ses_seg |> filter(metric == "CWM") |>
  ggplot(aes(transect, ses, fill = survey)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_hline(yintercept = c(-1.96, 1.96), linetype = 3, colour = "grey50") +
  geom_boxplot(outlier.shape = NA, alpha = .6) +
  geom_point(position = position_jitterdodge(jitter.width = .15), size = 1, alpha = .6) +
  facet_wrap(~ trait) +
  labs(x = NULL, y = "SES of community-weighted tolerance",
       title = "Stage 4: filter strength by position and survey")
ggsave(file.path(out_dir, "fig_stage4_ses.png"), p1, width = 8, height = 3.5, dpi = 200)

p2 <- mort_slopes |> filter(term %in% lev) |>
  mutate(term = factor(term, levels = lev)) |>
  ggplot(aes(term, slope)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_pointrange(aes(ymin = lo95, ymax = hi95)) +
  facet_wrap(~ trait) +
  labs(x = NULL, y = "log annual-hazard slope per tolerance unit",
       title = "Stage 5: demographic filter selectivity (negative = filter acting)")
ggsave(file.path(out_dir, "fig_stage5_mortality_filters.png"), p2, width = 8, height = 3.5, dpi = 200)

p3 <- ggplot(delta, aes(salinity_t1, shade_t1)) +
  geom_segment(aes(xend = salinity_t2, yend = shade_t2, colour = transect),
               arrow = arrow(length = unit(0.12, "cm"))) +
  labs(x = "Community-weighted salinity tolerance", y = "Community-weighted shade tolerance",
       colour = NULL, title = "Stage 6: segment trajectories t1 -> t2 (Panel B pathways)")
ggsave(file.path(out_dir, "fig_stage6_trajectories.png"), p3, width = 6, height = 4.5, dpi = 200)

## =============================================================================
## SAVE
## =============================================================================
for (nm in names(results)) {
  x <- results[[nm]]
  if (is.data.frame(x) || is.matrix(x) || is.table(x))
    write.csv(as.data.frame.matrix(if (is.table(x)) unclass(x) else as.data.frame(x)),
              file.path(out_dir, paste0(nm, ".csv")), row.names = is.matrix(x) || is.table(x))
}
saveRDS(results, file.path(out_dir, "cff_results.rds"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
cat("\nDone. Tables, figures and cff_results.rds written to", normalizePath(out_dir), "\n")

## =============================================================================
## READING THE RESULTS AGAINST FIGURE 1 (pre-specified falsification criteria)
## -----------------------------------------------------------------------------
## The framework is contradicted if any of these hold:
##   Stage 2  no detectable change in flooding or salinity exposure between
##            windows -> Panel B arrows lack a driver.
##   Stage 3  flood tolerance shows little variation -> flooding is a pool-level
##            pre-filter, not a filter acting along the continuum.
##   Stage 4  salinity CWM SES not elevated at Lower, or not rising over time.
##   Stage 5  tolerance x transect interactions null or reversed (e.g., the sal_c
##            mortality slope not more negative at the coast).
##   Stage 6  BIC prefers 1-2 assemblages; or segment shifts not toward higher
##            salinity tolerance.
## What these analyses cannot do:
##   - separate gradual change from Hurricane Hermine (2016), with two surveys;
##   - locate a continuous threshold or boundary from three sites;
##   - separate spring influence (Manatee Springs) from riverine hydrology at Upper.
## =============================================================================
