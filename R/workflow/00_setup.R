## Packages, settings and transect metadata
## Sourced in order by R/cff_tolerance_filter_workflow.R; uses objects from the earlier files.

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
CROWD_EDGE <- Sys.getenv("CFF_CROWD_EDGE", "area")   # "area": crowding divided by the sampled share of the neighbourhood; "none"
stopifnot(CROWD_EDGE %in% c("area", "none"))
## growth t scale: "auto" (default: ~ log DBH, plus transect where that gains > 2 AIC), "size" (~ log DBH),
## "transect" (~ log DBH + transect, always) or "const"
GROW_DISP <- Sys.getenv("CFF_GROW_DISP", "auto")
stopifnot(GROW_DISP %in% c("auto", "size", "transect", "const"))
if (!SIMULATE) source(file.path("R", "geometry_defs.R"))   # belt table for the crowding edge correction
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
