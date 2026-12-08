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
##  Stage 3 checks the filter axes themselves (the shade-flood trade-off, how
##          many species carry each axis) and reproduces the manuscript's
##          species clustering with a structure test and a stability test.
##  Stage 6e-f add an Upper-transect negative control and put uncertainty and
##          a null on the manuscript's Riverine:Tidal importance-value ratio.
##  Stage 7 runs the sensitivity analyses, including leave-one-species-out.
##
##  ALTERNATIVE TO RULE OUT. A dominant species that happens to score high on
##  salinity tolerance (Taxodium distichum in the real pool) can increase at
##  every transect through succession alone. That would move every salinity
##  statistic in the "predicted" direction without any salinity filter. The
##  simulation's "succession" scenario plants exactly this; Stages 6e, 6f and
##  7e are built to tell it apart from a real salinity filter.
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
SIMULATE <- as.logical(Sys.getenv("CFF_SIMULATE", "TRUE"))   # FALSE = read the real files in data/
QUICK    <- as.logical(Sys.getenv("CFF_QUICK", "FALSE"))
## Which known answer the simulation plants (see simulate_cff): "salinity" or
## "succession". Ignored when SIMULATE is FALSE.
SIM_SCENARIO <- Sys.getenv("CFF_SCENARIO", "salinity")

data_dir <- "data"
out_dir  <- Sys.getenv("CFF_OUT", "cff_outputs")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

seg_len_m        <- 30     # target segment length; Stage 7 re-runs at 20 and 50 m
## Spatial unit. "block" (default with real data): the survey-marker blocks of
## R/build_geometry.R (Upper 24, Middle 14, Lower 5; data/tree_geometry.csv,
## data/transect_blocks.csv), each with its own sampled area, ground elevation
## and hydrology (data/block_hydro_summary.csv). "segment": equal-length
## segments of seg_len_m (the only option with simulated data). With blocks,
## Stage 7d re-runs the composition tests on 20, 30 and 50 m segments.
UNIT <- Sys.getenv("CFF_UNIT", if (SIMULATE) "segment" else "block")
stopifnot(UNIT %in% c("block", "segment"), !(SIMULATE && UNIT == "block"))
## Belt width is per transect (see `transects` below): Turkey Island (Middle)
## was sampled on the west side only, 5 m wide.
crowd_radius_m   <- 5      # neighbourhood radius for the crowding covariate
hydro_window_yr  <- 6      # equal-length windows before t1 and before t2
include_multistem <- FALSE # main analysis follows the manuscript (excluded)

n_null        <- if (QUICK) 99  else 999   # trait-shuffle null communities
n_perm_maxent <- if (QUICK) 49  else 199   # maxent permutations
n_mc_hydro    <- if (QUICK) 20  else 200   # hindcast-uncertainty draws
n_boot_clust  <- if (QUICK) 10  else 200   # block bootstrap for cluster number
n_perm_change <- if (QUICK) 499 else 9999  # sign-flip permutations
n_trait_draws <- if (QUICK) 4   else 50    # tolerance-score uncertainty draws
## Lag-1 autocorrelation of the hindcast regression residuals, per transect,
## from data/hydro_model_summary.csv (written by R/build_hydro_csv.R); 0.9 is
## the fallback when that file or a transect is missing.
hindcast_ar1 <- c(Upper = 0.9, Middle = 0.9, Lower = 0.9)
hs_file <- file.path(data_dir, "hydro_model_summary.csv")
if (!SIMULATE && file.exists(hs_file)) {
  hs <- read.csv(hs_file)
  hindcast_ar1[hs$transect] <- hs$lag1_resid_ar
}
block_len     <- 3     # adjacent segments per block (spatial autocorrelation)
n_boot_iv     <- if (QUICK) 99  else 999   # block bootstrap for cluster importance values
n_perm_iv     <- if (QUICK) 199 else 1999  # cluster-label permutations for the IV ratio
n_jack_sp     <- if (QUICK) 5   else Inf   # leave-one-species-out refits (Inf = every species)
k_species_clusters <- 3                    # manuscript's species clustering (PCA + Ward)

set.seed(20261202)
lev <- c("Upper", "Middle", "Lower")   # upstream -> coast; order matters below

## Transect metadata.
## EDIT: replace the survey years with the actual year each transect was surveyed.
## The manuscript gives 1995-1997 for t1 and 2017 or 2019 for t2.
transects <- data.frame(
  transect = lev,
  rkm      = c(42, 20, 5),
  length_m = c(1009, 411, 145.5),
  belt_width_m = c(10, 5, 10),   # Middle: 5 m, west side only
  t1_year  = c(1996, 1996, 1996),   # original survey: 1996 at all three (confirmed)
  t2_year  = c(2017, 2019, 2017)    # resurvey: Upper 2017, Middle 2019, Lower 2017 (confirmed)
)
transects$interval_yr <- transects$t2_year - transects$t1_year
years_confirmed <- TRUE    # survey years above confirmed by the authors
if (!years_confirmed)
  warning("Survey years in `transects` are placeholders; mortality and growth rates ",
          "scale with the interval. Fill them in before reporting results.")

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
##   outside its record), sal_wp_ppt (West Pass at Suwannee salinity, 1995-2000;
##   optional), sl_cm (Cedar Key water level anomaly)
## wells_daily.csv
##   date, transect, sal_ppt (daily mean groundwater salinity, ppt; mean of the
##   two wells at opposite ends of the transect, see R/build_wells_csv.R)
## -----------------------------------------------------------------------------

## -----------------------------------------------------------------------------
## 1. DATA: simulate or read
## -----------------------------------------------------------------------------
simulate_cff <- function(transects, scenario = c("salinity", "succession")) {
  ## Synthetic data with a known answer. The tolerance distributions mimic the
  ## real pool: shade and flood on a 3-level scale, flood almost invariant (one
  ## intolerant species), and salinity skewed (most species "none"/"low", one
  ## "high"). SP01 plays the role of a dominant, salt-tolerant, flood-tolerant
  ## canopy species that is abundant at every transect.
  ##   scenario "salinity":   a salinity filter on mortality and recruitment,
  ##                          strengthening toward the coast (Figure 1 true).
  ##   scenario "succession": NO salinity filter anywhere. SP01 simply survives
  ##                          better at every transect (autogenic succession),
  ##                          so composition still drifts toward the
  ##                          "salt-tolerant" end. The tests must NOT read this
  ##                          as salinity filtering (Figure 1 false).
  ## Run both before trusting any stage on the real data.
  scenario <- match.arg(scenario)
  n_sp <- 30
  sp <- sprintf("SP%02d", 1:n_sp)
  sal   <- c(4, 3, 3, sample(c(rep(1, 18), rep(2, 9))))
  shade <- c(2, 1, 3, sample(rep(1:3, length.out = n_sp - 3)))
  flood <- c(3, 3, 3, sample(c(1, rep(2, 16), rep(3, 10))))
  rng <- function(x, top) list(lo = pmax(1, x - rbinom(length(x), 1, .3)),
                               hi = pmin(top, x + rbinom(length(x), 1, .3)))
  r_sh <- rng(shade, 3); r_fl <- rng(flood, 3); r_sa <- rng(sal, 4)
  traits <- data.frame(species = sp, shade, flood, salinity = sal,
                       shade_min = r_sh$lo, shade_max = r_sh$hi,
                       flood_min = r_fl$lo, flood_max = r_fl$hi,
                       salinity_min = r_sa$lo, salinity_max = r_sa$hi)

  zc <- function(x) (x - mean(x)) / sd(x)
  S <- cbind(shade = zc(shade), flood = zc(flood), sal = zc(sal))
  dom <- c(2.5, rnorm(n_sp - 1, 0, 0.6))          # SP01 dominant everywhere
  b_comp <- list(Upper = c(-0.5, 0.3, -0.6), Middle = c(-0.2, 0.1, 0), Lower = c(0, 0, 0.6))
  b_mort <- if (scenario == "salinity")
    list(Upper = c(0.3, -0.2, 0), Middle = c(0, 0, -0.4), Lower = c(0, 0, -0.7))
  else list(Upper = c(0.3, -0.2, 0), Middle = c(0, 0, 0), Lower = c(0, 0, 0))
  sp_mort <- if (scenario == "succession") c(-1.5, rep(0, n_sp - 1)) else rep(0, n_sp)
  base_h <- c(Upper = 0.012, Middle = 0.02, Lower = 0.03)
  dens   <- c(Upper = 450, Middle = 600, Lower = 900)          # stems per ha
  rec    <- c(Upper = 0, Middle = 1.5, Lower = 3)              # recruits per ha per yr

  trees <- list()
  for (i in seq_len(nrow(transects))) {
    tr <- transects$transect[i]; L <- transects$length_m[i]; Tt <- transects$interval_yr[i]
    area_ha <- L * transects$belt_width_m[i] / 1e4
    n <- rpois(1, dens[tr] * area_ha)
    w <- as.vector(exp(S %*% b_comp[[tr]] + dom))
    spp <- sample(sp, n, TRUE, prob = w / sum(w)); idx <- match(spp, sp)
    dbh1 <- 10 + rlnorm(n, 2.4, 0.7)
    h <- base_h[tr] * as.vector(exp(S[idx, ] %*% b_mort[[tr]] + sp_mort[idx]))
    dead <- rbinom(n, 1, 1 - exp(-h * Tt))
    rgr <- pmax(0, rnorm(n, ifelse(tr == "Upper", 0.012, 0.007), 0.005))
    d <- data.frame(transect = tr, species = spp, dist_m = runif(n, 0, L),
                    side = sample(c("E", "W"), n, TRUE), dbh1 = dbh1,
                    dbh2 = ifelse(dead == 1, NA, dbh1 * exp(rgr * Tt)),
                    status = ifelse(dead == 1, "dead", "survivor"))
    n_rec <- rpois(1, rec[tr] * area_ha * Tt)
    if (n_rec > 0) {
      present <- unique(spp)
      wr <- if (scenario == "salinity") exp(1.0 * S[match(present, sp), "sal"])
            else exp(dom[match(present, sp)])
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
  sal_wp <- exp(-0.2 - 1.1 * (logQ - 5.5) + 0.015 * sl + ar(nd, 0.5, 0.8))   # West Pass: saltier, same drivers
  sal_wp[dates < as.Date("1995-08-24") | dates > as.Date("2000-10-24")] <- NA
  gage <- data.frame(date = dates, Q_cms = exp(logQ), sal_gr_ppt = sal_gr, sal_wp_ppt = sal_wp, sl_cm = sl)
  wl <- dates >= as.Date("2016-06-01") & dates <= as.Date("2018-07-31")
  wu <- dates >= as.Date("2017-05-01") & dates <= as.Date("2018-07-31")
  wells <- rbind(
    data.frame(date = dates[wl], transect = "Lower",
               sal_ppt = 0.86 - 0.2 * (logQ[wl] - 5.5) + 0.006 * sl[wl] + ar(sum(wl), 0.07, 0.9)),
    data.frame(date = dates[wu], transect = "Upper",
               sal_ppt = 0.47 - 0.03 * (logQ[wu] - 5.5) + ar(sum(wu), 0.02, 0.9)))
  list(trees = trees, traits = traits, hydro = hydro, gage = gage, wells = wells)
}

if (SIMULATE) {
  dat <- simulate_cff(transects, SIM_SCENARIO)
  cat("\nSIMULATED DATA, scenario =", SIM_SCENARIO, "\n")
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
## Tolerance scores are ordinal: 1-3 for shade and flood and 1-4 for salinity in
## the current compilation (Supp. Tables 2-3); any integer scale from 1 to 4 is
## accepted, and every score must sit inside its plausible range.
for (v in c("shade", "flood", "salinity")) {
  x <- dat$traits[[v]]; lo <- dat$traits[[paste0(v, "_min")]]; hi <- dat$traits[[paste0(v, "_max")]]
  stopifnot(all(x %in% 1:4), all(lo <= x), all(x <= hi), all(lo >= 1), all(hi <= 4))
}
stopifnot(all(dat$trees$side %in% c("E", "W", NA)),
          all(dat$trees$transect %in% lev),
          !anyDuplicated(dat$trees$tree_id))
missing_sp <- setdiff(unique(dat$trees$species), dat$traits$species)
if (length(missing_sp))
  stop("Species in trees.csv without tolerance scores in traits.csv: ",
       paste(missing_sp, collapse = ", "))
stopifnot(!anyDuplicated(dat$traits$species),
          all(unique(dat$trees$species) %in% dat$traits$species),
          all(dat$trees$status %in% c("survivor", "dead", "recruit")),
          all(!is.na(dat$trees$dbh1[dat$trees$status != "recruit"])),
          all(!is.na(dat$trees$dbh2[dat$trees$status != "dead"])))

## -----------------------------------------------------------------------------
## 1b. PREPARATION: segments, basal area, community tables
## -----------------------------------------------------------------------------
prep_trees <- function(trees, transects, seg_len, include_multistem = FALSE, unit = UNIT) {
  tr <- trees
  if (!include_multistem) tr <- tr[!tr$multistem, ]
  tr <- left_join(tr, transects[, c("transect", "rkm", "length_m", "belt_width_m", "interval_yr")], by = "transect")
  if (unit == "block") {
    ## Marker blocks: seg = block number along the line, segment_id keeps the
    ## "<transect>_<NNN>" form the rest of the script parses; block_id is the
    ## geometry ID (e.g. MS_B03). Trees without a position have no block.
    geo <- read.csv(file.path(data_dir, "tree_geometry.csv"), stringsAsFactors = FALSE)
    blk <- read.csv(file.path(data_dir, "transect_blocks.csv"), stringsAsFactors = FALSE)
    tr$block_id <- geo$block_id[match(tr$tree_id, geo$tree_id)]
    tr$block_id[is.na(tr$dist_m)] <- NA
    k <- match(tr$block_id, blk$block_id)
    tr$seg <- blk$block[k]
    tr$segment_id <- ifelse(is.na(tr$seg), NA_character_, paste(tr$transect, sprintf("%03d", tr$seg), sep = "_"))
    tr$seg_area_ha <- blk$area_ha[k]
    tr$z_ground_m <- geo$z_ground_m[match(tr$tree_id, geo$tree_id)]
    hs <- read.csv(file.path(data_dir, "block_hydro_summary.csv"), stringsAsFactors = FALSE)
    hs <- hs[hs$period == "between_surveys", ]
    j <- match(tr$block_id, hs$block_id)
    tr$block_hp_gs <- hs$hydroperiod_gs[j]          # headline measure (Lower at high tide)
    tr$block_depth_cm <- hs$depth_mean_cm[j]
    if (any(!is.na(tr$dist_m) & is.na(tr$seg)))
      warning(sum(!is.na(tr$dist_m) & is.na(tr$seg)), " positioned trees fall in no block")
    tr$ba1 <- ifelse(is.na(tr$dbh1), 0, pi * (tr$dbh1 / 200)^2)
    tr$ba2 <- ifelse(is.na(tr$dbh2), 0, pi * (tr$dbh2 / 200)^2)
    tr$transect <- factor(tr$transect, levels = lev)
    return(tr)
  }
  ## Equal-length segments that tile each transect exactly (no partial end
  ## segment). The Lower transect yields few segments at any length; report
  ## that imbalance rather than letting pooled statistics hide it.
  n_seg   <- pmax(1, round(tr$length_m / seg_len))
  eff_len <- tr$length_m / n_seg
  ## Trees without a recorded position (dist_m NA; e.g. recruits in the
  ## current data) get no segment: they count in transect-level analyses and
  ## are left out of segment-level ones.
  tr$seg  <- pmin(n_seg, floor(tr$dist_m / eff_len) + 1)
  tr$segment_id  <- ifelse(is.na(tr$seg), NA_character_,
                           paste(tr$transect, sprintf("%03d", tr$seg), sep = "_"))
  tr$seg_area_ha <- eff_len * tr$belt_width_m / 1e4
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
  if (level == "segment") cl <- cl[!is.na(cl$segment_id), ]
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
no_pos <- table(tr_main$transect, factor(tr_main$status, c("survivor", "dead", "recruit")),
                is.na(tr_main$dist_m))
if (sum(is.na(tr_main$dist_m)) > 0) {
  cat("\nTrees WITHOUT a position (used at transect level only; not in segments,",
      "crowding, or the tree-level models):\n")
  print(no_pos[, , "TRUE"])
  if (any(tr_main$status == "recruit" & is.na(tr_main$dist_m)))
    warning("Recruits lack positions: segment-level t2 communities contain survivors only, ",
            "and recruitment is modelled at transect level.")
}
pool    <- sort(unique(tr_main$species))
Tr      <- as.matrix(dat$traits[match(pool, dat$traits$species), c("shade", "flood", "salinity")])
rownames(Tr) <- pool

cat(if (UNIT == "block") "\nMarker blocks per transect:\n" else paste("\nSegments per transect (target length", seg_len_m, "m):\n"))
print(tapply(tr_main$seg, tr_main$transect, max, na.rm = TRUE))

results <- list()

## Draw each species' tolerance scores uniformly within its plausible range
## (used in Stages 3d and 7c).
draw_traits <- function(tt) {
  for (v in c("shade", "flood", "salinity")) {
    lo <- tt[[paste0(v, "_min")]]; hi <- tt[[paste0(v, "_max")]]
    tt[[v]] <- lo + vapply(hi - lo, function(w) sample.int(w + 1, 1) - 1L, integer(1))
  }
  tt
}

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
## Use the model for prediction only; for inference, block-bootstrap by year.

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

## 3c. How many species carry each axis? With ordinal scores and ~30 species,
##     the extreme score levels can be held by one or two species (in the current scores,
##     only one species is flood intolerant and only three score above "low"
##     for salinity). Any filter estimate on such an axis is effectively a
##     statement about those species, so list them, with their share of t1
##     basal area. Stage 7e refits the key tests without each of them.
ba_pool <- tapply(tr_main$ba1, tr_main$species, sum)[pool]
rare_level_n <- 3   # a score level held by this many species or fewer is "rare"
axis_support <- do.call(rbind, lapply(colnames(Tr), function(v) {
  x <- Tr[, v]; tab <- table(x)
  rare <- pool[x %in% as.numeric(names(tab)[tab <= rare_level_n])]
  data.frame(trait = v,
             species_per_level = paste(sprintf("%s:%d", names(tab), tab), collapse = " "),
             n_rare_level_species = length(rare),
             ba_share_rare = sum(ba_pool[rare]) / sum(ba_pool),
             rare_level_species = paste(sprintf("%s(%d)", rare, x[rare]), collapse = " "))
}))
results$axis_support <- axis_support
cat("\n[Stage 3c] Species carrying each tolerance axis (rare level = held by", rare_level_n,
    "or fewer species; ba_share = their share of pool t1 basal area):\n")
print(axis_support, digits = 2, row.names = FALSE)

## 3d. The manuscript's species clustering, reproduced and tested. The draft
##     clusters species on their three scores (PCA + hierarchical clustering on
##     principal components, FactoMineR::HCPC: Ward on standardised scores,
##     then k-means consolidation). Clustering always returns clusters, so two
##     checks decide whether "three tolerance assemblages" means anything:
##       (i)  structure: is the between-cluster share of variance larger than
##            when each tolerance is shuffled independently across species
##            (same marginal score distributions, no joint structure)?
##       (ii) stability: do species keep their cluster when scores are redrawn
##            within their plausible ranges (adjusted Rand index vs the main
##            partition; 1 = identical, ~0 = chance agreement)?
species_clusters <- function(Tm, k) {
  Z <- scale(Tm); Z[, apply(Tm, 2, sd) == 0] <- 0
  cl <- cutree(hclust(dist(Z), "ward.D2"), k)
  cen <- apply(Z, 2, function(z) tapply(z, cl, mean))
  km <- tryCatch(kmeans(Z, centers = cen, iter.max = 50), error = function(e) NULL)
  if (!is.null(km)) cl <- km$cluster
  between <- sum(sapply(split(as.data.frame(Z), cl), function(g)
    nrow(g) * sum((colMeans(g) - colMeans(Z))^2)))
  ## label clusters by mean salinity score: 1 = lowest ("Riverine"), k = highest ("Tidal")
  o <- rank(tapply(Tm[, "salinity"], cl, mean) + 1e-9 * seq_len(k), ties.method = "first")
  list(cluster = setNames(as.integer(o[as.character(cl)]), rownames(Tm)),
       r2 = between / sum(Z^2))
}
adj_rand <- function(a, b) {
  tab <- table(a, b); ch <- function(x) sum(x * (x - 1) / 2)
  s_ij <- ch(tab); s_a <- ch(rowSums(tab)); s_b <- ch(colSums(tab)); s_n <- ch(length(a))
  e <- s_a * s_b / s_n; mx <- (s_a + s_b) / 2
  if (mx == e) 1 else (s_ij - e) / (mx - e)
}
sc_main <- species_clusters(Tr, k_species_clusters)
sp_cluster <- sc_main$cluster
## Published cluster memberships, if supplied (data/species_clusters.csv:
## species, cluster with 1 = Riverine ... k = Tidal). They are used for the
## Stage 6f ratio and 7e, so those stages test the clusters the paper reports;
## their agreement with the algorithmic partition is reported here.
sc_file <- file.path(data_dir, "species_clusters.csv")
cluster_source <- "algorithmic (PCA + Ward + k-means)"
if (!SIMULATE && file.exists(sc_file)) {
  pub <- read.csv(sc_file, stringsAsFactors = FALSE)
  stopifnot(all(pool %in% pub$species), all(pub$cluster %in% seq_len(k_species_clusters)))
  pub_cl <- setNames(as.integer(pub$cluster[match(pool, pub$species)]), pool)
  cat(sprintf("\n[Stage 3d] Published clusters (%s): sizes %s; agreement with algorithmic partition ARI = %.2f\n",
              sc_file, paste(table(factor(pub_cl, levels = seq_len(k_species_clusters))), collapse = "/"),
              adj_rand(pub_cl, sp_cluster)))
  results$published_vs_algorithmic_ari <- adj_rand(pub_cl, sp_cluster)
  sp_cluster <- pub_cl; cluster_source <- "published (species_clusters.csv)"
}
cat("[Stage 3d] Clusters used in Stages 6f and 7e:", cluster_source, "\n")
r2_null <- replicate(n_null, species_clusters(apply(Tr, 2, sample), k_species_clusters)$r2)
tr_tab <- dat$traits[match(pool, dat$traits$species), ]
ari_draws <- replicate(n_trait_draws, {
  Td <- as.matrix(draw_traits(tr_tab)[, c("shade", "flood", "salinity")]); rownames(Td) <- pool
  adj_rand(sp_cluster, species_clusters(Td, k_species_clusters)$cluster)
})
cluster_profile <- data.frame(cluster = seq_len(k_species_clusters),
  n_species = as.vector(table(factor(sp_cluster, levels = seq_len(k_species_clusters)))),
  apply(Tr, 2, function(x) tapply(x, factor(sp_cluster, levels = seq_len(k_species_clusters)), mean)),
  members = sapply(seq_len(k_species_clusters), function(k) paste(pool[sp_cluster == k], collapse = " ")))
results$species_clusters <- cluster_profile
results$species_cluster_tests <- c(
  r2_observed = sc_main$r2, r2_null_median = median(r2_null),
  p_structure = (sum(r2_null >= sc_main$r2) + 1) / (n_null + 1),
  n_distinct_profiles = nrow(unique(Tr)),
  ari_median = median(ari_draws), ari_lo = unname(quantile(ari_draws, .05)))
cat("\n[Stage 3d] Species clusters (manuscript method), labelled by mean salinity score (1 = lowest):\n")
print(cluster_profile[, c("cluster", "n_species", "shade", "flood", "salinity")], digits = 2, row.names = FALSE)
cat(sprintf(paste0("[Stage 3d] Between-cluster variance share = %.2f (independent-shuffle null median %.2f, p = %.3f); ",
                   "%d distinct score profiles among %d species;\n           stability under score draws: ",
                   "median ARI = %.2f (5th percentile %.2f)\n"),
            sc_main$r2, median(r2_null), results$species_cluster_tests["p_structure"],
            nrow(unique(Tr)), length(pool), median(ari_draws), quantile(ari_draws, .05)))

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
  ## Side is not recorded on every transect; where it is missing, trees are
  ## placed on the centre line (along-line distance only).
  tr$y <- ifelse(is.na(tr$side), 0, ifelse(tr$side == "E", 2.5, -2.5))
  tr$crowd_ba <- NA_real_
  for (t in lev) {
    i <- which(tr$transect == t & tr$status %in% c("survivor", "dead") & !is.na(tr$dist_m))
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
  d <- tr |> filter(status %in% c("survivor", "dead"), !is.na(segment_id), !is.na(crowd_ba)) |>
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
## Residual checks (simulation-based, DHARMa) when the package is installed:
## uniformity, dispersion, and spatial autocorrelation of segment residuals.
if (requireNamespace("DHARMa", quietly = TRUE)) {
  res_m <- DHARMa::simulateResiduals(m_mort, n = if (QUICK) 100 else 500)
  png(file.path(out_dir, "diag_mortality_dharma.png"), width = 1400, height = 700, res = 150)
  plot(res_m); dev.off()
  results$diag_mort <- c(uniformity_p = DHARMa::testUniformity(res_m, plot = FALSE)$p.value,
                         dispersion_p = DHARMa::testDispersion(res_m, plot = FALSE)$p.value)
  cat("[Stage 5a] DHARMa residual tests (p):\n"); print(round(results$diag_mort, 3))
} else cat("[Stage 5a] DHARMa not installed; residual diagnostics skipped.\n")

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

## 5d. Block flooding as the flood driver (blocks only). Hydroperiod varies
##     between blocks WITHIN each transect, so with transect as a fixed effect
##     the flood filter is estimated from within-transect contrasts, which the
##     transect-level design cannot give. Driver: growing-season hydroperiod of
##     the tree's block over the between-survey window (Lower at high tide,
##     data/block_hydro_summary.csv). Prediction: flood x hydroperiod < 0
##     (flood-tolerant species die less where blocks are wetter), and for
##     growth > 0. Upper's low blocks sit near the water table, so their
##     hydroperiods are uncertain (CLAUDE.md, Upper caveat).
if (UNIT == "block") {
  hp_mean <- mean(dm$block_hp_gs, na.rm = TRUE)
  dm$hp_c <- dm$block_hp_gs - hp_mean
  f_mort_hp <- dead ~ transect + (shade_c + sal_c) * transect + flood_c * hp_c + log_dbh_c + crowd_s +
    offset(log(interval_yr)) + (1 | species) + (1 | segment_id)
  m_mort_hp <- glmmTMB(f_mort_hp, family = binomial(link = "cloglog"), data = dm[!is.na(dm$hp_c), ])
  dg$hp_c <- dg$block_hp_gs - hp_mean
  m_grow_hp <- glmmTMB(rgr ~ transect + (shade_c + sal_c) * transect + flood_c * hp_c + log_dbh_c + crowd_s +
                         (1 | species) + (1 | segment_id), data = dg[!is.na(dg$hp_c), ])
  hp_terms <- function(m, what) {
    cf <- summary(m)$coefficients$cond
    k <- c("hp_c", "flood_c", "flood_c:hp_c")
    data.frame(model = what, term = k, estimate = cf[k, 1], SE = cf[k, 2], p = cf[k, 4],
               aic_vs_main = AIC(m) - AIC(if (what == "mortality") m_mort else m_grow))
  }
  hp_tab <- rbind(hp_terms(m_mort_hp, "mortality"), hp_terms(m_grow_hp, "growth"))
  ## The AIC difference is only indicative: the main models also carry
  ## flood x transect, and the hp models are fitted on the same trees.
  hp_rng <- tapply(dm$block_hp_gs, dm$transect, function(x) paste(round(range(x, na.rm = TRUE), 2), collapse = "-"))
  results$m_mort_hp <- m_mort_hp; results$m_grow_hp <- m_grow_hp; results$block_flood <- hp_tab
  cat("\n[Stage 5d] Block hydroperiod (growing season, between surveys) as the flood driver.\n",
      "         Range by transect:", paste(names(hp_rng), hp_rng, collapse = "; "), "\n",
      "         Prediction: flood_c:hp_c < 0 for mortality, > 0 for growth.\n")
  print(hp_tab, digits = 3, row.names = FALSE)
}

## 5c. Ingrowth (recruits). Counts of recruits per species per segment, for
##     species present in that transect at t1 (the manuscript reports recruits
##     from extant species only). Offset: area x years. Local t1 basal area of
##     the species stands in for seed source.
##     A transect with zero recruits (Upper, in the real data) cannot inform
##     trait x transect terms (complete separation), so it is dropped here and
##     reported descriptively. With ~60 recruits in total, treat these
##     estimates as weak evidence.
make_rec_data <- function(tr, traits_tab, pool) {
  ## If any recruit lacks a position, the unit is the whole transect (area =
  ## length x belt width) and the segment random effect is dropped.
  if (any(tr$status == "recruit" & is.na(tr$segment_id))) {
    tr$segment_id <- as.character(tr$transect)
    tr$seg_area_ha <- tr$length_m * tr$belt_width_m / 1e4
  }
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
  rec_by_transect_only <- all(dr2$segment_id == as.character(dr2$transect))
  f_rec <- recruits ~ (shade_c + flood_c + sal_c) * transect + seed_src +
    offset(log(seg_area_ha * interval_yr)) + (1 | species) + (1 | segment_id)
  if (rec_by_transect_only) {
    f_rec <- update(f_rec, . ~ . - (1 | segment_id))
    cat("[Stage 5c] Recruit positions unknown: species x transect counts, no segment effect.\n")
  }
  m_rec <- glmmTMB(f_rec, family = nbinom2, data = dr2)
  rec_slopes <- filter_slopes(m_rec)
  rec_slopes$converged <- isTRUE(m_rec$sdr$pdHess)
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

## 6e. Negative control. Upper has no salinity exposure (riverine, spring-fed),
##     so under Figure 1 its salinity-CWM shift should be ~0 and smaller than at
##     Lower. If Upper shifts toward salt-tolerant species as much as Lower, the
##     shift is not evidence of salinity filtering: a widespread salt-tolerant
##     species gaining through succession would produce it everywhere.
##     Moving-block bootstrap of segments within each transect.
block_boot_mean <- function(d, seg, block) {
  o <- order(seg); d <- d[o]; n <- length(d); k <- min(block, n)
  st <- sample.int(n - k + 1, ceiling(n / k), replace = TRUE)
  mean(head(unlist(lapply(st, function(s) d[s:(s + k - 1)])), n))
}
neg_control <- do.call(rbind, lapply(c("d_salinity", "d_shade", "d_flood"), function(v) {
  du <- delta[delta$transect == "Upper", ]; dl <- delta[delta$transect == "Lower", ]
  bt <- replicate(n_boot_iv, block_boot_mean(dl[[v]], dl$seg, block_len) -
                             block_boot_mean(du[[v]], du$seg, block_len))
  data.frame(trait = v, upper_mean = mean(du[[v]]), lower_mean = mean(dl[[v]]),
             lower_minus_upper = mean(dl[[v]]) - mean(du[[v]]),
             lo95 = quantile(bt, .025), hi95 = quantile(bt, .975),
             n_upper = nrow(du), n_lower = nrow(dl), row.names = NULL)
}))
results$neg_control <- neg_control
cat("\n[Stage 6e] Negative control: CWM shift at Lower minus Upper (prediction for salinity: > 0, Upper ~ 0):\n")
print(neg_control, digits = 3, row.names = FALSE)

## 6f. The manuscript's Figure 7, with uncertainty. Importance value (IV) of
##     each species cluster from Stage 3d (relative density + relative
##     dominance, /2, per transect x survey), and the Riverine:Tidal IV ratio
##     (lowest- vs highest-salinity cluster). Two questions the draft could not
##     answer:
##       (i)  how uncertain are the IVs and the change in log ratio? Segments
##            are resampled in moving blocks, the SAME segments at t1 and t2,
##            so the interval reflects spatial sampling of the stand.
##       (ii) is the change larger than for an arbitrary grouping of species?
##            Cluster labels are permuted among species (cluster sizes held
##            fixed). If random groups of the same size change the ratio as
##            much, the trend says nothing about tolerances.
seg_sp_all <- cl_main |> select(transect, seg, species, survey, n, ba) |>
  pivot_wider(names_from = survey, values_from = c(n, ba), values_fill = 0)
seg_sp <- seg_sp_all[!is.na(seg_sp_all$seg), ]   # positioned trees (bootstrap needs segments)
iv_cluster <- function(ss, clus) {
  out <- do.call(rbind, lapply(c("t1", "t2"), function(s) {
    nn <- tapply(ss[[paste0("n_", s)]],  list(ss$transect, ss$species), sum)
    bb <- tapply(ss[[paste0("ba_", s)]], list(ss$transect, ss$species), sum)
    nn[is.na(nn)] <- 0; bb[is.na(bb)] <- 0
    iv <- 50 * (nn / rowSums(nn) + bb / rowSums(bb))
    g <- clus[colnames(iv)]
    m <- t(apply(iv, 1, function(r) tapply(r, factor(g, levels = seq_len(k_species_clusters)), sum)))
    data.frame(transect = rownames(iv), survey = s, m, check.names = FALSE)
  }))
  out$transect <- factor(out$transect, levels = lev); out
}
log_ratio_change <- function(ivt) {
  k <- as.character(k_species_clusters)
  lr <- with(ivt, log((`1` + 0.5) / (get(k) + 0.5)))   # +0.5 IV avoids log(0)
  w <- tapply(lr, list(ivt$transect, ivt$survey), sum)
  setNames(w[, "t2"] - w[, "t1"], rownames(w))[lev]
}
iv_obs <- iv_cluster(seg_sp, sp_cluster)
lrc_obs <- log_ratio_change(iv_obs)
boot_rows <- function(ss, block) {
  unlist(lapply(split(seq_len(nrow(ss)), ss$transect), function(ii) {
    segs <- sort(unique(ss$seg[ii])); n <- length(segs); k <- min(block, n)
    st <- sample.int(n - k + 1, ceiling(n / k), replace = TRUE)
    pick <- head(unlist(lapply(st, function(s) segs[s:(s + k - 1)])), n)
    unlist(lapply(pick, function(g) ii[ss$seg[ii] == g]))
  }))
}
lrc_boot <- replicate(n_boot_iv, log_ratio_change(iv_cluster(seg_sp[boot_rows(seg_sp, block_len), ], sp_cluster)))
lrc_perm <- replicate(n_perm_iv, {
  cp <- setNames(sample(sp_cluster), names(sp_cluster)); log_ratio_change(iv_cluster(seg_sp, cp))
})
iv_ratio_test <- data.frame(
  transect = lev, change_log_ratio = lrc_obs,
  pct_change_ratio = 100 * (exp(lrc_obs) - 1),
  lo95 = apply(lrc_boot, 1, quantile, .025, na.rm = TRUE),
  hi95 = apply(lrc_boot, 1, quantile, .975, na.rm = TRUE),
  p_perm_decline = (rowSums(lrc_perm <= lrc_obs, na.rm = TRUE) + 1) / (n_perm_iv + 1),
  row.names = NULL)
iv_all <- iv_cluster(seg_sp_all, sp_cluster)
results$iv_cluster <- iv_obs; results$iv_cluster_all_trees <- iv_all
results$iv_ratio_test <- iv_ratio_test
if (any(is.na(seg_sp_all$seg))) {
  cat("\n[Stage 6f] Including trees without positions (manuscript definition), change in log ratio:\n")
  print(round(log_ratio_change(iv_all), 3))
}
cat("\n[Stage 6f] Cluster importance values (manuscript Fig. 7) by transect and survey:\n")
print(iv_obs, digits = 3, row.names = FALSE)
cat("[Stage 6f] Change in log Riverine:Tidal IV ratio, t2 - t1 (95% block-bootstrap CI;",
    "p = share of random same-size species groupings with an equal or larger decline):\n")
print(iv_ratio_test, digits = 3, row.names = FALSE)

## =============================================================================
## STAGE 7. SENSITIVITY ANALYSES
## =============================================================================
sal_coast <- function(sl) sl$slope[sl$trait == "sal_c" & sl$term == "coast_minus_upstream"]

## 7a. Relocation failures: dead-by-absence treated as (i) excluded, (ii) alive.
##     Needs reloc_ambiguous; if it was not recorded (all NA), only the main
##     estimate is reported and the gap should be stated in the paper.
if (all(is.na(dm$reloc_ambiguous))) {
  cat("\n[Stage 7a] reloc_ambiguous not recorded; relocation sensitivity skipped.\n")
  sens_reloc <- data.frame(scenario = "main", sal_coast_minus_upstream = sal_coast(mort_slopes))
} else {
  amb <- dm$dead == 1 & dm$reloc_ambiguous %in% TRUE
  d_excl <- dm[!amb, ]
  d_aliv <- dm; d_aliv$dead[amb] <- 0L
  sens_reloc <- data.frame(
    scenario = c("main", "ambiguous excluded", "ambiguous alive"),
    sal_coast_minus_upstream = c(sal_coast(mort_slopes),
                                 sal_coast(filter_slopes(fit_mort(d_excl))),
                                 sal_coast(filter_slopes(fit_mort(d_aliv)))))
}

## 7b. Multi-stemmed trees included.
tr_ms <- add_crowding(prep_trees(dat$trees, transects, seg_len_m, include_multistem = TRUE), crowd_radius_m)
sens_ms <- data.frame(scenario = "multistem included",
                      sal_coast_minus_upstream = sal_coast(filter_slopes(fit_mort(make_mort_data(tr_ms, dat$traits, pool)))))
results$sens_mort <- rbind(sens_reloc, sens_ms)
cat("\n[Stage 7a-b] Mortality salinity-filter contrast under data-handling alternatives:\n")
print(results$sens_mort, digits = 3, row.names = FALSE)

## 7c. Tolerance-score uncertainty: draw each species' scores within its
##     plausible range and refit the mortality model.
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

## 7e. Leave-one-species-out. Because the salinity axis rests on very few
##     species (Stage 3c), one widespread salt-tolerant species could produce
##     every "salinity" result by itself, for reasons unrelated to salinity
##     (e.g. a long-lived canopy dominant gaining through post-logging
##     succession). Each species is dropped in turn and the key statistics are
##     recomputed. Species are taken in order of salinity leverage (t1 basal
##     area x distance of its salinity score from the pool mean); QUICK runs
##     refit only the top few. A conclusion that disappears when one species
##     is dropped should be reported as a statement about that species.
lev_sal <- sort(ba_pool * abs(Tr[, "salinity"] - mean(Tr[, "salinity"])), decreasing = TRUE)
jack_sp <- head(names(lev_sal), min(length(pool), n_jack_sp))
jack_stats <- function(trx, segx, clus, pl) {
  m <- tryCatch(fit_mort(make_mort_data(trx, dat$traits, pl)), error = function(e) NULL)
  sl <- if (is.null(m)) NULL else tryCatch(filter_slopes(m), error = function(e) NULL)
  cmx <- comm_matrix(community_long(trx), "segment", "ba", pl)
  cw <- data.frame(cmx$meta[, c("unit", "transect", "survey")], sal = as.vector(cmx$P %*% Tr[pl, "salinity"]))
  dd <- cw |> pivot_wider(id_cols = c(unit, transect), names_from = survey, values_from = sal) |>
    filter(!is.na(t1), !is.na(t2)) |> mutate(d = t2 - t1)
  ds <- tapply(dd$d, dd$transect, mean)
  lr <- log_ratio_change(iv_cluster(segx, clus))
  c(mort_sal_coast_minus_upstream = if (is.null(sl)) NA else sal_coast(sl),
    mort_converged = !is.null(m) && isTRUE(m$sdr$pdHess),
    dsal_lower_minus_upper = unname(ds["Lower"] - ds["Upper"]),
    dsal_upper = unname(ds["Upper"]),
    logratio_change_upper = unname(lr["Upper"]), logratio_change_lower = unname(lr["Lower"]))
}
jack <- do.call(rbind, c(
  list(data.frame(dropped = "(none)", salinity_score = NA, ba_share = NA,
                  t(jack_stats(tr_main, seg_sp, sp_cluster, pool)))),
  lapply(jack_sp, function(sp) {
    pl <- setdiff(pool, sp)
    data.frame(dropped = sp, salinity_score = Tr[sp, "salinity"], ba_share = ba_pool[sp] / sum(ba_pool),
               t(jack_stats(tr_main[tr_main$species != sp, ], seg_sp[seg_sp$species != sp, ],
                            sp_cluster[pl], pl)))
  })))
rownames(jack) <- NULL
results$jackknife_species <- jack
cat("\n[Stage 7e] Leave-one-species-out (first row = all species; others in order of salinity leverage):\n")
print(jack, digits = 3, row.names = FALSE)

## 7d. Segment length: re-run the composition-based tests at 20 and 50 m.
sens_seg <- do.call(rbind, lapply(if (UNIT == "block") c(20, 30, 50) else c(20, 50), function(L) {
  cl <- community_long(prep_trees(dat$trees, transects, L, include_multistem, unit = "segment"))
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

p4 <- iv_ratio_test |>
  mutate(rkm = transects$rkm[match(transect, transects$transect)]) |>
  ggplot(aes(rkm, change_log_ratio)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_pointrange(aes(ymin = lo95, ymax = hi95)) +
  geom_text(aes(label = sprintf("%s\nperm p = %.2f", transect, p_perm_decline)),
            nudge_x = 2.5, hjust = 0, size = 3) +
  scale_x_continuous(limits = c(0, 52)) +
  labs(x = "Distance from river mouth (rkm)",
       y = "Change in log Riverine:Tidal IV ratio (t2 - t1)",
       title = "Stage 6f: cluster IV ratio change with 95% block-bootstrap CI")
ggsave(file.path(out_dir, "fig_stage6f_iv_ratio.png"), p4, width = 6, height = 4.5, dpi = 200)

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
##            pre-filter, not a filter acting along the continuum (3a, 3c);
##            species clusters no more structured than independent shuffles,
##            or unstable under score draws (3d) -> "three tolerance
##            assemblages" is an artefact of clustering tied ordinal scores.
##   Stage 4  salinity CWM SES not elevated at Lower, or not rising over time.
##   Stage 5  tolerance x transect interactions null or reversed (e.g., the sal_c
##            mortality slope not more negative at the coast).
##   Stage 6  BIC prefers 1-2 assemblages; or segment shifts not toward higher
##            salinity tolerance; or Upper shifts as much as Lower (6e
##            negative control); or the Riverine:Tidal IV decline is no larger
##            than for random species groupings (6f).
##   Stage 7  a salinity result vanishes when one species is dropped (7e) ->
##            report it as that species' dynamics, not as a filter.
## What these analyses cannot do:
##   - separate gradual change from Hurricane Hermine (2016), with two surveys;
##   - locate a continuous threshold or boundary from three sites;
##   - separate spring influence (Manatee Springs) from riverine hydrology at Upper.
## =============================================================================
