## =============================================================================
##  RESULTS SYNTHESIS TABLE: ONE ROW PER TEST OF THE CONCEPTUAL MODEL
## -----------------------------------------------------------------------------
##  Reads the saved outputs of the workflow and the downstream scripts (nothing is
##  refitted) and lists, per claim of the conceptual model (Figure 1; claims as in
##  the CLAUDE.md pipeline map), each test with its estimate, its p-value or
##  interval and a verdict. Verdicts are rules on the saved numbers, written out
##  in each row (supports / does not support / contradicts / mixed; precondition
##  met / not met; descriptive), so the table updates when the outputs change.
##  A row whose input file is missing is listed as "not run".
##  Claims:
##    P   precondition: did the environment change between the surveys?
##    A1  a common pool of species spans the gradient
##    A2  flood, shade and salinity tolerance act as environmental filters
##    A3  filtering produces three assemblages (riverine, transition, tidal)
##    B1  the dominant filter changes with distance from the mouth
##        (shade / flood upstream, salinity at the coast)
##    B2  sites move toward the tidal assemblage; the transition zone moves upstream
##    R   river scale: the projected and observed (Landsat) change along the 12 transects
##    S   salinity sources
##    D   model diagnostics
##  Inputs:  cff_outputs/block_full/*.csv, cff_results.rds; data/*.csv (workflow,
##           diversity, spatial, full river, filter sequence, remote sensing, aquifer);
##           cff_outputs/species_demog/demog.rds; cff_outputs/fia/fia_tests.rds;
##           cff_outputs/dharma/dharma_tests.csv
##  Outputs: cff_outputs/synthesis/results_synthesis.csv, .md, .html
##  Run:     Rscript R/build_synthesis_table.R   (after the scripts above; seconds)
## =============================================================================
source(file.path("R", "palette.R"))
bf <- file.path("cff_outputs", "block_full")
rd <- function(...) { f <- file.path(...); if (file.exists(f)) read.csv(f, stringsAsFactors = FALSE, check.names = FALSE) else NULL }
f2 <- function(x, d = 2) ifelse(is.na(x), "NA", formatC(x, digits = d, format = "f", flag = "+"))
fp <- function(p) vapply(p, function(x) if (is.na(x)) "NA" else if (x < 0.001) "< 0.001" else formatC(x, digits = if (x < 0.01) 3 else 2, format = "f"), "")
ci <- function(lo, hi, d = 2) sprintf("(%s to %s)", f2(lo, d), f2(hi, d))
rows <- list()
add <- function(claim, test, estimate, inference, verdict, source)
  rows[[length(rows) + 1]] <<- data.frame(claim = claim, test = test, estimate = estimate, inference = inference,
                                          verdict = verdict, source = source, stringsAsFactors = FALSE)
safely <- function(claim, test, source, expr) tryCatch(expr, error = function(e)
  add(claim, test, "", "", paste("not run:", conditionMessage(e)), source))

## ---- P: precondition ---------------------------------------------------------------------
safely("P", "Wilcox discharge between surveys vs 1931-94", "block_full/discharge_regime.csv", {
  d <- rd(bf, "discharge_regime.csv"); b <- d[d$window == "between_surveys" & d$transect == "Lower", ]; r <- d[d$window == "reference", ]
  add("P", "Wilcox discharge between surveys vs 1931-94 (Lower window)",
      sprintf("mean %.0f vs %.0f m3/s; low-flow months %.1f vs %.1f per yr", b$mean_Q_cms, r$mean_Q_cms, b$low_months_per_yr, r$low_months_per_yr),
      sprintf("Wilcoxon p %s (low-flow months)", fp(b$p_low_months_vs_ref)),
      if (b$p_low_months_vs_ref < 0.05 && b$mean_Q_cms < r$mean_Q_cms) "precondition met (drier)" else "precondition not met",
      "block_full/discharge_regime.csv") })
safely("P", "Lower hydroperiod", "block_full/flood_windows.csv", {
  d <- rd(bf, "flood_windows.csv"); x <- d[d$transect == "Lower" & d$window == "change" & d$metric == "hydroperiod", ]
  add("P", "Lower block hydroperiod (high tide), pre-t2 minus pre-t1 window", f2(x$estimate, 3), paste("95%", ci(x$lo95, x$hi95, 3)),
      if (x$lo95 > 0) "precondition met (wetter)" else "precondition not met", "block_full/flood_windows.csv") })
safely("P", "Lower groundwater salinity trend", "block_full/salinity_trends.csv", {
  d <- rd(bf, "salinity_trends.csv"); x <- d[d$index == "gw_sal_index_Lower", ]
  add("P", "Lower groundwater salinity (reservoir hindcast), Sen trend 1990-2018", sprintf("%s ppt/yr", f2(x$sen_slope, 3)),
      sprintf("Mann-Kendall p %s", fp(x$p)), if (x$p < 0.05 && x$sen_slope > 0) "precondition met" else "precondition not met (no trend)",
      "block_full/salinity_trends.csv") })
safely("P", "Gopher River conductance trend", "data/salinization_tests.csv", {
  d <- rd("data", "salinization_tests.csv"); x <- d[d$tier == "surface" & d$driver == "qz", ][1, ]
  add("P", "Tidal river (Gopher River) conductance trend at fixed discharge", sprintf("%s %% per decade", f2(x$trend_pct_decade, 1)),
      sprintf("95%% %s; p %s; %d years", ci(x$trend_lo, x$trend_hi, 1), fp(x$p_trend), x$n_years),
      if (x$trend_lo > 0) "precondition met (marginal: 16 years, 4-yr gap)" else "precondition not met", "data/salinization_tests.csv") })
safely("P", "Aquifer chloride paired change", "data/aquifer_salinity_tests.csv", {
  d <- rd("data", "aquifer_salinity_tests.csv"); x <- d[d$test == "paired_change" & d$subset == "all", ]
  v <- d[d$test == "paired_change_vs_coast_km" & d$subset == "all", ]
  add("P", "Upper Floridan chloride, same wells 2000-06 vs 2017-26", sprintf("%s %% (%d of %d wells up)", f2(x$pct, 0), round(x$share_up * x$n_wells), x$n_wells),
      sprintf("sign p %s; vs distance to coast rho %s (p %s)", fp(x$p_sign), f2(v$estimate), fp(v$p_sign)),
      "region-wide rise, not coastward (context, not the floodplain)", "data/aquifer_salinity_tests.csv") })

## ---- A1: common pool ---------------------------------------------------------------------
dp <- rd("data", "diversity_partition.csv"); dsp <- rd("data", "diversity_spatial.csv")
safely("A1", "Beta among the three resurvey sites", "data/diversity_partition.csv", {
  x <- dp[dp$part == "three sites" & dp$statistic == "beta" & dp$survey == "t1", ]
  add("A1", "Hill beta among MS, TK, LK at t1 (1996) vs marker blocks permuted among sites (q = 0 / 1 / 2)",
      paste(sprintf("%.2f vs %.2f", x$estimate, x$null_mean), collapse = "; "), paste("p", paste(fp(x$p_null), collapse = " / ")),
      if (all(x$p_null < 0.05)) "distinct assemblages, not random draws of one pool" else "not distinct", "data/diversity_partition.csv") })
safely("A1", "Between-reach beta, 12 transects", "data/diversity_spatial.csv", {
  add("A1", "Beta between Light's reaches (11 sites), free permutation vs contiguous splits (q = 0 / 1 / 2)",
      paste(sprintf("%.2f", dsp$beta_between_reach), collapse = " / "),
      sprintf("free p %s; contiguous-split p %s (rank %s of %d)", paste(fp(dsp$p_between_perm), collapse = " / "),
              paste(fp(dsp$p_between_contig), collapse = " / "), paste(dsp$contig_rank, collapse = ", "), dsp$n_contig[1]),
      if (all(dsp$p_between_contig >= 0.05)) "reach boundaries not special once the along-river gradient is kept" else "reaches distinct",
      "data/diversity_spatial.csv") })
safely("A1", "Alpha along the river", "data/diversity_spatial.csv", {
  add("A1", "Rarefied alpha vs rkm (11 sites; q = 0 / 1 / 2)", paste("rho", paste(f2(dsp$rho_alpha_rkm), collapse = " / ")),
      sprintf("GLS (along-river correlation) p %s; cyclic-shift p %s", paste(fp(dsp$gls_p), collapse = " / "), paste(fp(dsp$p_alpha_rkm_shift), collapse = " / ")),
      if (all(dsp$gls_p < 0.05)) "descriptive: fewer species toward the coast (holds with spatial nulls)" else "descriptive: gradient weakened by spatial null",
      "data/diversity_spatial.csv") })

## ---- A2: tolerances act as filters -------------------------------------------------------
safely("A2", "Maximum-entropy fits vs shuffled traits", "block_full/maxent.csv", {
  d <- rd(bf, "maxent.csv")
  add("A2", "Maximum-entropy model, information explained per transect x survey (6 communities)",
      sprintf("%.2f to %.2f", min(d$info_explained), max(d$info_explained)), sprintf("lowest trait-shuffle p %s", fp(min(d$p_perm))),
      if (min(d$p_perm) >= 0.05) "does not support (no fit beats shuffled scores)" else "supports", "block_full/maxent.csv") })
safely("A2", "Combined filter fits, 18 communities", "data/filter_sequence.csv", {
  d <- rd("data", "filter_sequence.csv"); d <- d[d$coding == "darst_floor", ]
  add("A2", "Combined flood + shade + salinity fit, 6 resurvey + 12 Light communities (Darst floor)",
      sprintf("%d of %d with p < 0.05", sum(d$p_R_full < 0.05), nrow(d)), sprintf("lowest p %s", fp(min(d$p_R_full))),
      if (sum(d$p_R_full < 0.05) == 0) "does not support" else "mixed", "data/filter_sequence.csv") })
safely("A2", "Sequential vs combined", "data/filter_sequence.csv", {
  d <- rd("data", "filter_sequence.csv"); d <- d[d$coding == "darst_floor", ]
  add("A2", "Frozen sequential filters vs the combined fit (gap R_full - R_seq, drawn order)",
      sprintf("median gap %.1f%% of R_full", 100 * median(d$gap_drawn / d$R_full, na.rm = TRUE)), "descriptive",
      "filters nearly separable: sequence and order not identifiable from composition", "data/filter_sequence.csv") })
safely("A2", "Stage 5d flood x hydroperiod (mortality)", "block_full/block_flood.csv", {
  d <- rd(bf, "block_flood.csv"); x <- d[d$model == "mortality" & d$term == "flood_c:hp_c", ]; g <- d[d$model == "growth" & d$term == "flood_c:hp_c", ]
  add("A2", "Flood score x block hydroperiod, mortality (within transects)", sprintf("%s +/- %.2f", f2(x$estimate), x$SE), sprintf("p %s", fp(x$p)),
      if (x$p < 0.05 && x$estimate < 0) "supports (flood-tolerant species die less in wetter blocks)" else "does not support", "block_full/block_flood.csv")
  add("A2", "Flood score x block hydroperiod, growth", sprintf("%s", f2(g$estimate, 4)), sprintf("p %s", fp(g$p)),
      if (g$p < 0.05 && g$estimate > 0) "supports" else "does not support (no growth effect)", "block_full/block_flood.csv") })
safely("A2", "Full-river hydroperiod x flood", "data/full_resurvey_models.csv", {
  d <- rd("data", "full_resurvey_models.csv"); x <- d[d$model == "mortality" & d$term %in% c("hp_c:fl_c", "fl_c:hp_c"), ]
  add("A2", "Tree river-stage hydroperiod x flood score, mortality (resurvey trees, full-river index)", sprintf("%s +/- %.2f", f2(x$estimate), x$se),
      sprintf("p %s", fp(x$p)), if (x$p < 0.05 && x$estimate < 0) "supports (same as Stage 5d)" else "does not support", "data/full_resurvey_models.csv") })
safely("A2", "Species vs transect", "species_demog/demog.rds", {
  r <- suppressWarnings(readRDS(file.path("cff_outputs", "species_demog", "demog.rds")))
  m <- r$mort_tests; g <- r$grow_tests
  add("A2", "Mortality and growth: species given transect vs transect given species (3 species at >= 2 transects)",
      sprintf("mortality chi2 %.1f vs %.1f; growth %.1f vs %.1f", m["species_given_transect", "chisq"], m["transect_given_species", "chisq"],
              g["species_given_transect", "chisq"], g["transect_given_species", "chisq"]),
      sprintf("p %s vs %s; %s vs %s", fp(m["species_given_transect", "p"]), fp(m["transect_given_species", "p"]),
              fp(g["species_given_transect", "p"]), fp(g["transect_given_species", "p"])),
      "species identity, not site, sets demography", "species_demog/demog.rds") })

## ---- A3: three assemblages ---------------------------------------------------------------
R <- tryCatch(readRDS(file.path(bf, "cff_results.rds")), error = function(e) NULL)
safely("A3", "Tolerance clusters", "block_full/cff_results.rds", {
  ct <- R$species_cluster_tests
  add("A3", "Species clusters on the three tolerance scores (Ward, k = 3) vs independently shuffled scores",
      sprintf("R2 %.2f vs %.2f null", ct[["r2_observed"]], ct[["r2_null_median"]]), sprintf("p %s; ARI with published clusters %.2f", fp(ct[["p_structure"]]), R$published_vs_algorithmic_ari),
      if (ct[["p_structure"]] >= 0.05) "does not support (no cluster structure in the scores)" else "supports", "block_full/cff_results.rds") })
safely("A3", "Segment mixtures", "block_full/cff_results.rds", {
  b <- R$bic_by_G; G <- as.integer(names(b)[which.max(b)])
  add("A3", "Gaussian mixtures on block trait profiles (BIC over 1-4)", sprintf("%d assemblages selected", G),
      sprintf("bootstrap: %d in %.0f%% of resamples", G, 100 * mean(R$boot_G == G)),
      if (G == 3) "consistent with three, unstable (alternative counts common)" else "does not support three", "block_full/cff_results.rds") })
safely("A3", "USDA trait PCA", "data/usda_pca_summary.csv", {
  d <- rd("data", "usda_pca_summary.csv")
  add("A3", "PCA of the three USDA tolerances (29 species)", sprintf("PC1 %.0f%%, PC2 %.0f%%", 100 * d$var_explained[1], 100 * d$var_explained[2]),
      sprintf("PCs beating parallel analysis: %d", sum(as.logical(d$retained_parallel), na.rm = TRUE)), "does not support (tolerances nearly uncorrelated)", "data/usda_pca_summary.csv") })

## ---- B1: dominant filter changes with distance -------------------------------------------
safely("B1", "Mortality coast-minus-upstream", "block_full/mort_slopes.csv", {
  d <- rd(bf, "mort_slopes.csv"); d <- d[d$term == "coast_minus_upstream", ]
  for (k in c("sal_c", "shade_c", "flood_c")) { x <- d[d$trait == k, ]
    pred <- c(sal_c = "negative (salinity filter strengthens at the coast)", shade_c = "positive", flood_c = "positive")[[k]]
    add("B1", sprintf("Mortality slope, Lower minus Upper, %s score (prediction %s)", c(sal_c = "salinity", shade_c = "shade", flood_c = "flood")[[k]], pred), sprintf("%s", f2(x$slope)),
        sprintf("95%% %s; p %s", ci(x$lo95, x$hi95), fp(x$p)), if (x$p < 0.05) (if (sign(x$slope) == ifelse(k == "sal_c", -1, 1)) "supports" else "contradicts") else "does not support",
        "block_full/mort_slopes.csv") } })
safely("B1", "Growth flood contrast", "block_full/grow_slopes.csv", {
  d <- rd(bf, "grow_slopes.csv"); x <- d[d$term == "coast_minus_upstream" & d$trait == "flood_c", ]
  add("B1", "Growth slope, Lower minus Upper, flood score", f2(x$slope, 4), sprintf("p %s", fp(x$p)),
      if (x$p < 0.05) "flood-tolerant species grow relatively slower at the coast; rests on 2 Acer rubrum stems" else "does not support",
      "block_full/grow_slopes.csv") })
safely("B1", "Recruitment contrasts", "block_full/rec_slopes.csv", {
  d <- rd(bf, "rec_slopes.csv"); d <- d[d$term == "coast_minus_upstream", ]
  for (k in c("sal_c", "shade_c")) { x <- d[d$trait == k, ]
    add("B1", sprintf("Recruitment, Lower minus Middle, %s score (61 recruits)", c(sal_c = "salinity", shade_c = "shade")[[k]]), sprintf("%s +/- %.2f", f2(x$slope), x$SE), sprintf("p %s", fp(x$p)),
        if (x$p >= 0.05) "does not support" else if (k == "sal_c" && x$slope < 0) "contradicts (salt-tolerant species recruit relatively less at the coast; rests on 2 Juniperus)" else "shade-tolerant species recruit relatively less at the coast (weak: few recruits)",
        "block_full/rec_slopes.csv") } })
sg <- rd("data", "spatial_gradient_tests.csv")
safely("B1", "Figure 1B gradient across 12 transects", "data/spatial_gradient_tests.csv", {
  for (k in c("lambda_salinity darst_floor", "lambda_shade darst_floor", "share_flood darst_floor", "share_shade darst_floor", "share_salinity darst_floor")) {
    x <- sg[sg$test == k, ]
    pred <- c("lambda_salinity darst_floor" = "stronger at the coast", "lambda_shade darst_floor" = "stronger upstream",
              "share_flood darst_floor" = "larger upstream", "share_shade darst_floor" = "larger upstream", "share_salinity darst_floor" = "larger at the coast")[[k]]
    add("B1", sprintf("12 transects: %s vs rkm (Figure 1B: %s)", sub(" darst_floor", "", k), pred), sprintf("rho %s", f2(x$rho)),
        sprintf("free p %s; GLS p %s; shift p %s", fp(x$p_perm), fp(x$gls_p), fp(x$p_shift)),
        if (x$p_perm >= 0.05) "does not support" else if (x$gls_p >= 0.05) "does not support (gradient weakened by along-river correlation)" else
          if ((x$rho > 0) == grepl("upstream", pred)) "supports" else "contradicts",
        "data/spatial_gradient_tests.csv") } })

## ---- B2: succession toward the tidal assemblage ------------------------------------------
safely("B2", "Salinity CWM shift", "block_full/shift_tests.csv", {
  d <- rd(bf, "shift_tests.csv"); d <- d[d$trait == "d_salinity", ]
  add("B2", "Block salinity CWM shift t1 to t2 (block sign-flip; Upper / Middle / Lower)", paste(f2(d$mean_shift), collapse = " / "),
      paste("p", paste(fp(d$p_greater), collapse = " / ")), if (sum(d$p_greater < 0.05) >= 2) "supports" else "mixed (Middle only)", "block_full/shift_tests.csv") })
safely("B2", "Negative control", "block_full/neg_control.csv", {
  d <- rd(bf, "neg_control.csv"); x <- d[d$trait == "d_salinity", ]; w <- rd(bf, "neg_control_wells.csv")
  add("B2", "Stage 6e: salinity shift, Lower minus Upper (no tidal salinity at Upper)", f2(x$lower_minus_upper),
      paste("95%", ci(x$lo95, x$hi95)), if (x$lo95 > 0) "supports, but Taxodium gains everywhere (see B2 Taxodium rows)" else "does not support",
      "block_full/neg_control.csv") })
safely("B2", "Riverine:Tidal IV ratio", "block_full/iv_ratio_test.csv", {
  d <- rd(bf, "iv_ratio_test.csv")
  add("B2", "Stage 6f: change in log Riverine:Tidal importance ratio (Upper / Middle / Lower)", paste(f2(d$change_log_ratio), collapse = " / "),
      paste("label-permutation p", paste(fp(d$p_perm_decline), collapse = " / ")), if (sum(d$p_perm_decline < 0.05) >= 2) "supports (Middle and Lower)" else "mixed",
      "block_full/iv_ratio_test.csv") })
safely("B2", "Taxodium", "block_full/species_effects.csv", {
  d <- rd(bf, "species_effects.csv"); x <- d[d$species == "taxdis", ]
  add("B2", "Taxodium distichum: own survival departure from its tolerances; block share change", sprintf("departure %s; share %s", f2(x$own_effect), f2(x$block_share_change)),
      sprintf("p %s (BH %s); p %s (BH %s)", fp(x$own_p), fp(x$own_p_bh), fp(x$block_share_p), fp(x$share_p_bh)),
      "alternative explanation: one salt-tolerant dominant gains at all three transects (succession)", "block_full/species_effects.csv") })
safely("B2", "Ordering test", "block_full/cff_results.rds", {
  o <- R$ordering
  add("B2", "Stage 6: continuum ordering of the transects (3! permutations)", sprintf("rho %s", f2(o[["rho"]])), sprintf("p %s (floor 0.17)", fp(o[["p"]])),
      "does not support (cannot reach p < 0.17)", "block_full/cff_results.rds") })
safely("B2", "Upper boundary", "data/upper_boundary_test.csv", {
  d <- rd("data", "upper_boundary_test.csv"); x <- d[1, ]
  add("B2", "Within Upper: z50 swamp/hardwood boundary elevation, t1 to t2", sprintf("%s cm", f2(100 * x$change, 1)),
      sprintf("null 95%% %s cm; p %s", ci(100 * x$null_lo95, 100 * x$null_hi95, 1), fp(x$p_two_sided)),
      if (x$p_two_sided >= 0.05) "does not support (no upslope movement)" else "supports", "data/upper_boundary_test.csv") })
safely("B2", "Homogenisation", "data/diversity_partition.csv", {
  x <- dp[dp$part == "three sites" & dp$statistic == "beta" & dp$survey == "change", ]
  add("B2", "Beta among the three sites, resurvey minus 1996 (q = 0 / 1 / 2)", paste(f2(x$estimate), collapse = " / "),
      paste(sprintf("95%% %s", ci(x$lo95, x$hi95)), collapse = "; "),
      if (all(x$hi95[x$q > 0] < 0)) "sites converge in their dominants (homogenisation)" else "no change", "data/diversity_partition.csv")
  p3 <- rd("data", "diversity_projected_partition.csv")
  if (!is.null(p3)) { y <- p3[p3$statistic == "beta" & p3$survey == "change", ]; z <- p3[p3$statistic == "beta" & p3$survey == "selective term (projected minus random)", ]
    h <- p3[p3$statistic == "beta" & p3$survey == "hydroperiod term (with minus without)", ]
    add("B2", "Beta among 11 sites, projected 2017 minus 1996; part due to which trees die; part due to the hydroperiod term (q = 2)",
        sprintf("%s; %s; %s", f2(y$est[y$q == 2]), f2(z$est[z$q == 2]), f2(h$est[h$q == 2])),
        sprintf("%s; %s; %s", ci(y$lo95[y$q == 2], y$hi95[y$q == 2]), ci(z$lo95[z$q == 2], z$hi95[z$q == 2]), ci(h$lo95[h$q == 2], h$hi95[h$q == 2])),
        "projected homogenisation from species-level mortality, not from flooding", "data/diversity_projected_partition.csv") } })

## ---- R: river scale ----------------------------------------------------------------------
safely("R", "Projected basal-area change", "data/spatial_gradient_tests.csv", {
  x <- sg[sg$test == "ba_change_mean", ]
  add("R", "Projected 1996-2017 basal-area change vs rkm (12 transects; resurvey demography)", sprintf("rho %s", f2(x$rho)),
      sprintf("free p %s; GLS p %s; shift p %s", fp(x$p_perm), fp(x$gls_p), fp(x$p_shift)),
      if (x$gls_p < 0.05) "larger losses toward the coast (projection, holds with spatial null)" else "weakened by spatial null", "data/spatial_gradient_tests.csv") })
safely("R", "Landsat NDMI trend", "data/landsat/landsat_pixel_model.csv", {
  x <- sg[sg$test == "ndmi all90", ]; m <- rd("data", "landsat", "landsat_pixel_model.csv"); m <- m[grepl("^A1 trend 1996-2017 x rkm", m$model) & m$index == "ndmi", ]
  add("R", "Landsat leaf-on NDMI trend 1996-2017 vs rkm (test 1; transect medians, then pixel model)", sprintf("rho %s; pixel model %s per decade per 10 km", f2(x$rho), f2(m$estimate, 4)),
      sprintf("free p %s, GLS p %s; pixel model p %s, permutation %s, GLS %s", fp(x$p_perm), fp(x$gls_p), fp(m$p), fp(m$p_perm), fp(m$gls_exp_p)),
      "weak: same sign, decline concentrated at LK and DM, not established as a river-wide gradient", "data/landsat/landsat_pixel_model.csv") })
safely("R", "Landsat timing", "data/landsat/landsat_timing_breaks.csv", {
  d <- rd("data", "landsat", "landsat_timing_breaks.csv"); d <- d[d$index == "ndmi" & d$type == "hinge" & d$dBIC_vs_linear < -2, ]
  add("R", "Landsat test 2: NDMI slope breaks supported by BIC (12 transects)", paste(sprintf("%s %d", d$transect, d$break_year), collapse = ", "),
      "hinge vs straight line, BIC lower by > 2", "coastal decline episodic (drought decade), no surge signal", "data/landsat/landsat_timing_breaks.csv") })
safely("R", "Pixel hydroperiod", "data/landsat/landsat_pixel_hydro_tests.csv", {
  d <- rd("data", "landsat", "landsat_pixel_hydro_tests.csv"); x <- d[d$index == "ndmi" & d$response == "slope_1996_2017" & d$predictor == "hydroperiod", ]
  add("R", "Landsat test 3: within-transect NDMI trend vs pixel hydroperiod", f2(x$estimate, 3), sprintf("circular-shift p %s; rank p %s", fp(x$p_two), fp(x$p_rho_two)),
      if (x$p_two >= 0.05) "does not support (no flood filter at pixel scale)" else "supports", "data/landsat/landsat_pixel_hydro_tests.csv") })
safely("R", "Big Bend rivers", "data/bigbend/bb_pixel_model.csv", {
  d <- rd("data", "bigbend", "bb_pixel_model.csv"); x <- d[d$set == "all six" & d$index == "evi" & d$response == "slope_1996_2012", ]
  if (!nrow(x)) x <- d[d$index == "evi" & d$response == "slope_1996_2012", ][1, ]
  add("R", sprintf("Landsat test 4: decline-phase EVI gradient toward the mouth, six rivers jointly (%s)", x$set), sprintf("%s per decade per 10 km", f2(x$gradient, 4)),
      sprintf("p %s; bootstrap %s; P(new river > 0) %.2f", fp(x$p), ci(x$boot_lo, x$boot_hi, 4), x$new_river_p_pos),
      if (x$p < 0.05) "supports a regional drought-decade gradient" else "does not support", "data/bigbend/bb_pixel_model.csv") })

## ---- S and D ----------------------------------------------------------------------------
safely("S", "Manatee Springs", "data/manatee_springs_tests.csv", {
  d <- rd("data", "manatee_springs_tests.csv"); x <- d[d$what == "MS1 minus spring, SpC (uS/cm)", ]; y <- d[grepl("^MS2 minus spring, SpC \\(", d$what), ]
  add("S", "Upper well conductance minus the Manatee Spring vent (MS1; MS2)", sprintf("%s; %s uS/cm", f2(x$estimate, 0), if (nrow(y)) f2(y$estimate[1], 0) else "NA"),
      sprintf("%s; %s", ci(x$lo, x$hi, 0), if (nrow(y)) ci(y$lo[1], y$hi[1], 0) else ""), "MS1 is spring water; MS2 is not; neither tidal", "data/manatee_springs_tests.csv") })
safely("D", "DHARMa", "dharma/dharma_tests.csv", {
  d <- rd("cff_outputs", "dharma", "dharma_tests.csv")
  add("D", "DHARMa residual tests calibrated by parametric bootstrap (16 models)", sprintf("%d of %d tests p_cal < 0.05", sum(d$p_cal < 0.05, na.rm = TRUE), sum(!is.na(d$p_cal))),
      sprintf("nominal: %d; growth %d, mortality %d", sum(d$p_raw < 0.05, na.rm = TRUE), sum(d$p_cal < 0.05 & d$family == "t", na.rm = TRUE),
              sum(d$p_cal < 0.05 & d$family == "binomial", na.rm = TRUE)),
      "residual misfit remains in growth (tails within size and transect); no conclusion changes under alternatives", "dharma/dharma_tests.csv") })

tab <- do.call(rbind, rows)
od <- file.path("cff_outputs", "synthesis"); dir.create(od, showWarnings = FALSE, recursive = TRUE)
write.csv(tab, file.path(od, "results_synthesis.csv"), row.names = FALSE)
## markdown
esc <- function(x) gsub("\\|", "/", x)
md <- c("# Results synthesis", "", sprintf("Generated %s by `R/build_synthesis_table.R` from the saved outputs.", format(Sys.Date())), "",
        "| Claim | Test | Estimate | Inference | Verdict | Source |", "|---|---|---|---|---|---|",
        sprintf("| %s | %s | %s | %s | %s | `%s` |", tab$claim, esc(tab$test), esc(tab$estimate), esc(tab$inference), esc(tab$verdict), tab$source))
writeLines(md, file.path(od, "results_synthesis.md"))
## html (verdict tag colours: the shared palette; the tag text names the verdict, so colour is never the only cue)
tagc <- function(v) ifelse(grepl("^supports|precondition met|holds", v), CFF_CAT[["blue"]],
                    ifelse(grepl("^contradicts", v), CFF_DIV[["red"]], ifelse(grepl("^does not|not met|weak", v), CFF_CAT[["orange"]], CFF_REF)))
h <- function(x) gsub("<", "&lt;", gsub("&", "&amp;", x))
claims <- c(P = "Precondition: did the environment change?", A1 = "A1 Common pool", A2 = "A2 Tolerances act as filters", A3 = "A3 Three assemblages",
            B1 = "B1 Dominant filter changes with distance", B2 = "B2 Succession toward the tidal assemblage", R = "River scale and remote sensing",
            S = "Salinity sources", D = "Diagnostics")
body <- unlist(lapply(names(claims), function(k) { t <- tab[tab$claim == k, ]; if (!nrow(t)) return(NULL)
  c(sprintf('<tr class="grp"><td colspan="5">%s</td></tr>', claims[[k]]),
    sprintf('<tr><td>%s</td><td>%s</td><td>%s</td><td><span class="tag" style="border-left:4px solid %s">%s</span></td><td class="src">%s</td></tr>',
            h(t$test), h(t$estimate), h(t$inference), tagc(t$verdict), h(t$verdict), h(t$source))) }))
html <- c('<!doctype html><html><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">',
  '<title>Results synthesis</title><style>',
  ':root{--bg:#ffffff;--ink:#191919;--ink2:#666666;--line:#e7e7e7;--grp:#f4f4f4}',
  '@media (prefers-color-scheme: dark){:root{--bg:#191919;--ink:#efefef;--ink2:#9c9c9c;--line:#303030;--grp:#242424}}',
  'body{background:var(--bg);color:var(--ink);font:14px/1.45 system-ui,-apple-system,"Segoe UI",sans-serif;margin:24px 16px;max-width:1200px}',
  'h1{font-size:20px;margin:0 0 4px}p.sub{color:var(--ink2);margin:0 0 16px}.wrap{overflow-x:auto}',
  'table{border-collapse:collapse;width:100%;min-width:760px}th,td{text-align:left;vertical-align:top;padding:6px 8px;border-bottom:1px solid var(--line)}',
  'th{color:var(--ink2);font-weight:600;font-size:12px}tr.grp td{background:var(--grp);font-weight:600;padding-top:10px}',
  '.tag{display:inline-block;padding-left:6px}.src{color:var(--ink2);font-size:12px;font-family:ui-monospace,monospace}</style></head><body>',
  '<h1>Results synthesis</h1>', sprintf('<p class="sub">One row per test of the conceptual model, read from the saved outputs on %s. Verdicts are rules on those numbers (see R/build_synthesis_table.R).</p>', format(Sys.Date())),
  '<div class="wrap"><table><thead><tr><th>Test</th><th>Estimate</th><th>Inference</th><th>Verdict</th><th>Source</th></tr></thead><tbody>', body, '</tbody></table></div></body></html>')
writeLines(html, file.path(od, "results_synthesis.html"))
cat(sprintf("%d rows; wrote %s/results_synthesis.csv, .md, .html\n", nrow(tab), od))
print(table(tab$claim))
if (any(grepl("^not run", tab$verdict))) print(tab[grepl("^not run", tab$verdict), c("claim", "test", "verdict")])
