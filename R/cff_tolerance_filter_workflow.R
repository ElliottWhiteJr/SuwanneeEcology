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
##  HOW TO RUN (from the repository root)
##    Rscript R/cff_tolerance_filter_workflow.R
##    CFF_SIMULATE=TRUE (default) runs everything on synthetic data shaped like
##                      the Suwannee dataset, so the pipeline can be inspected.
##    CFF_SIMULATE=FALSE reads the real files described in R/workflow/00_setup.R.
##    CFF_QUICK=TRUE    fast test run (few permutations).
##    CFF_STOP_AFTER=5  run through that stage (A, 2, 3, 4, 5, 6 or 7), then save
##                      the results so far; figures are drawn only on a full run.
##
##  LAYOUT. This file is the driver. The stages live in R/workflow/ and are
##  sourced in order into one environment, so a stage can use any object or
##  function defined before it (e.g. Stage 7 refits the Stage 4-6 models):
##    00_setup.R               packages, settings, transect metadata, input files
##    01_data.R                simulate or read the data; segments / blocks
##    stage_A_pool.R ... stage_7_sensitivity.R   the stages listed above
##    figures.R, save.R        figures; tables, cff_results.rds, sessionInfo
##  The random seed is set once in 00_setup.R, so a full run reproduces the
##  single-script results exactly; a stage run on its own would not.
##
##  PACKAGES: dplyr, tidyr, ggplot2, glmmTMB, emmeans, mclust.
##  Beta-diversity partitioning, Mann-Kendall/Sen, trait null models, and the
##  maximum-entropy (CATS) model are written out in R/workflow/ rather than pulled from
##  betapart / modifiedmk / FD, so every step is visible and editable.
## =============================================================================

options(warn = 1)   # print warnings where they occur, not after each sourced stage
wf_dir <- local({
  a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(a)) file.path(dirname(normalizePath(a[1])), "workflow") else file.path("R", "workflow")
})
wf_stages <- c(setup = "00_setup.R", data = "01_data.R",
               A = "stage_A_pool.R",            "2" = "stage_2_environment.R",
               "3" = "stage_3_axes.R",          "4" = "stage_4_composition.R",
               "5" = "stage_5_demography.R",    "6" = "stage_6_assemblages.R",
               "7" = "stage_7_sensitivity.R",   figures = "figures.R")
wf_stop <- Sys.getenv("CFF_STOP_AFTER", "7")
if (!wf_stop %in% c("A", 2:7)) stop("CFF_STOP_AFTER must be one of A, 2, 3, 4, 5, 6, 7")
wf_run <- names(wf_stages)[seq_len(match(wf_stop, names(wf_stages)))]
if (wf_stop == "7") wf_run <- c(wf_run, "figures")
wf_time <- setNames(numeric(0), character(0))
for (wf_s in c(wf_run, "save")) {
  wf_t0 <- proc.time()[["elapsed"]]
  source(file.path(wf_dir, if (wf_s == "save") "save.R" else wf_stages[[wf_s]]), echo = FALSE)
  wf_time[wf_s] <- proc.time()[["elapsed"]] - wf_t0
}
if (wf_stop != "7") cat("Stopped after Stage", wf_stop, "(CFF_STOP_AFTER); figures not drawn.\n")
cat("Elapsed (s):", paste(sprintf("%s %.0f", names(wf_time), wf_time), collapse = ", "), "\n")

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
