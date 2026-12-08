## Stage 7: sensitivity analyses
## Sourced in order by R/cff_tolerance_filter_workflow.R; uses objects from the earlier files.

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

## 7f. Species as effects. 7e asks what a result looks like WITHOUT a species;
##     here each species stays in and its influence is estimated directly
##     (motivated by Taxodium distichum: 21% of pool basal area, the only
##     "high" salinity score, and almost no mortality). For every species with
##     at least n_sp_effect_min stems in the mortality data:
##     (i)   own departure: a fixed indicator for the species in the Stage 5a
##           mortality model (its log-hazard departure from what its
##           tolerances predict, without random-effect shrinkage), then one
##           indicator per transect, and the three coast-minus-upstream
##           tolerance contrasts recomputed with it. A contrast that collapses
##           here is carried by that species' own survival.
##     (ii)  neighbourhood: the species' share of t1 block basal area as a
##           covariate for the OTHER species' mortality, with block
##           hydroperiod in the model (blocks only), because a dominant swamp
##           species also marks wetter blocks.
##     (iii) composition: its basal-area share by transect and survey, and the
##           mean block change in share (block sign-flip, two-sided).
##     p-values are also given after Benjamini-Hochberg adjustment across
##     species: with ~25 species, one or two p < 0.05 are expected by chance.
n_sp_effect_min <- 10
rng_before_7f <- .Random.seed   # 7f draws permutations; restore so 7d is unchanged by it
sp_eff <- names(which(table(dm$species) >= n_sp_effect_min))
sp_eff <- sp_eff[order(-ba_pool[sp_eff])]
ba_blk <- cl_main |> filter(survey == "t1", !is.na(segment_id)) |>
  group_by(segment_id) |> mutate(share = ba / sum(ba)) |> ungroup()
f_nb <- if (UNIT == "block") update(f_mort, . ~ . + hp_c) else f_mort
d_nb_all <- if (UNIT == "block") dm[!is.na(dm$hp_c), ] else dm
coef_row <- function(m, k) { cf <- summary(m)$coefficients$cond
  if (k %in% rownames(cf)) cf[k, c(1, 2, 4)] else c(NA, NA, NA) }
contrasts3 <- function(sl) setNames(sl$slope[sl$term == "coast_minus_upstream"],
                                    paste0(sl$trait[sl$term == "coast_minus_upstream"], "_contrast"))
base_ct <- contrasts3(mort_slopes)
sp_effects <- do.call(rbind, lapply(sp_eff, function(sp) {
  d <- dm; d$foc <- as.integer(d$species == sp)
  ## (i) departure, overall and by transect (only transects where it occurs)
  m1 <- tryCatch(glmmTMB(update(f_mort, . ~ . + foc), family = binomial(link = "cloglog"), data = d),
                 error = function(e) NULL)
  trs <- intersect(lev, unique(d$transect[d$foc == 1]))
  for (t in trs) d[[paste0("foc_", t)]] <- as.integer(d$foc == 1 & d$transect == t)
  f2 <- as.formula(paste(deparse(f_mort, width.cutoff = 500), "+", paste0("foc_", trs, collapse = " + ")))
  m2 <- tryCatch(glmmTMB(f2, family = binomial(link = "cloglog"), data = d), error = function(e) NULL)
  ct <- if (is.null(m2)) setNames(rep(NA, 3), names(base_ct)) else
    tryCatch(contrasts3(filter_slopes(m2)), error = function(e) setNames(rep(NA, 3), names(base_ct)))
  ## deaths by transect, to flag separation (no deaths, or all dead, in a transect)
  dd <- d[d$foc == 1, ]; sep <- any(tapply(dd$dead, dd$transect, function(x) all(x == 0) | all(x == 1)), na.rm = TRUE)
  ## (ii) neighbourhood effect on the other species
  o <- d_nb_all[d_nb_all$species != sp, ]
  sh <- ba_blk$share[ba_blk$species == sp][match(o$segment_id, ba_blk$segment_id[ba_blk$species == sp])]
  o$nb <- ifelse(is.na(sh), 0, sh); o$nb_s <- o$nb / sd(o$nb)
  n0 <- tryCatch(glmmTMB(f_nb, family = binomial(link = "cloglog"), data = o), error = function(e) NULL)
  n1 <- tryCatch(glmmTMB(update(f_nb, . ~ . + nb_s), family = binomial(link = "cloglog"), data = o),
                 error = function(e) NULL)
  ## (iii) composition: block share change, t1 -> t2
  cs <- cl_main |> filter(!is.na(segment_id)) |> group_by(transect, segment_id, seg, survey) |>
    summarise(share = sum(ba[species == sp]) / sum(ba), .groups = "drop") |>
    pivot_wider(id_cols = c(transect, segment_id, seg), names_from = survey, values_from = share) |>
    filter(!is.na(t1), !is.na(t2), t1 + t2 > 0)
  sf <- if (nrow(cs) >= 3) block_signflip(cs$t2 - cs$t1, cs$seg, block_len, n_perm_change) else c(mean_shift = NA, p_greater = NA, p_less = NA)
  trs_share <- function(s) { x <- cl_main[cl_main$survey == s, ]
    sapply(lev, function(t) sum(x$ba[x$transect == t & x$species == sp]) / sum(x$ba[x$transect == t])) }
  s1 <- trs_share("t1"); s2 <- trs_share("t2")
  r1 <- if (is.null(m1)) c(NA, NA, NA) else coef_row(m1, "foc"); r2 <- if (is.null(n1)) c(NA, NA, NA) else coef_row(n1, "nb_s")
  data.frame(species = sp, shade = Tr[sp, "shade"], flood = Tr[sp, "flood"], salinity = Tr[sp, "salinity"],
             ba_share = unname(ba_pool[sp] / sum(ba_pool)), n_stems = sum(d$foc), mortality = mean(dd$dead),
             own_effect = r1[1], own_SE = r1[2], own_p = r1[3], separation = sep,
             dAIC_by_transect = if (is.null(m2)) NA else AIC(m2) - AIC(m_mort),
             t(ct - base_ct),
             nb_effect = r2[1], nb_SE = r2[2], nb_p = r2[3],
             nb_dAIC = if (is.null(n0) || is.null(n1)) NA else AIC(n1) - AIC(n0),
             share_t1_Upper = s1[["Upper"]], share_t1_Middle = s1[["Middle"]], share_t1_Lower = s1[["Lower"]],
             share_t2_Upper = s2[["Upper"]], share_t2_Middle = s2[["Middle"]], share_t2_Lower = s2[["Lower"]],
             block_share_change = unname(sf["mean_shift"]),
             block_share_p = unname(pmin(1, 2 * pmin(sf["p_greater"], sf["p_less"]))))
}))
names(sp_effects) <- sub("^(shade_c|flood_c|sal_c)_contrast$", "d_\\1_contrast", names(sp_effects))
sp_effects$own_p_bh   <- p.adjust(sp_effects$own_p, "BH")
sp_effects$nb_p_bh    <- p.adjust(sp_effects$nb_p, "BH")
sp_effects$share_p_bh <- p.adjust(sp_effects$block_share_p, "BH")
jk <- jack[match(sp_effects$species, jack$dropped), c("mort_sal_coast_minus_upstream", "dsal_lower_minus_upper", "logratio_change_lower")]
names(jk) <- paste0("without_", names(jk)); sp_effects <- cbind(sp_effects, jk)
rownames(sp_effects) <- NULL
results$species_effects <- sp_effects
results$species_effects_base <- data.frame(contrast = names(base_ct), estimate = unname(base_ct))
cat("\n[Stage 7f] Species as effects (species with >=", n_sp_effect_min, "stems; in order of pool basal area).\n",
    "         own: log-hazard departure from tolerance prediction; d_*_contrast: change in the coast-minus-upstream\n",
    "         contrast when the species' own survival is free by transect (all-species contrasts:",
    paste(sprintf("%s %+.2f", sub("_c_contrast|_contrast", "", names(base_ct)), base_ct), collapse = ", "), ");\n",
    "         nb: other species' mortality per SD of its block basal-area share", if (UNIT == "block") "(block hydroperiod in the model)", ".\n")
print(transform(sp_effects[, c("species", "salinity", "ba_share", "mortality", "own_effect", "own_p", "separation",
                               "d_sal_c_contrast", "d_shade_c_contrast", "d_flood_c_contrast", "nb_effect", "nb_p",
                               "block_share_change", "block_share_p")]), digits = 2, row.names = FALSE)
cat("[Stage 7f] BH-adjusted p < 0.05: own", sum(sp_effects$own_p_bh < 0.05, na.rm = TRUE),
    "| neighbourhood", sum(sp_effects$nb_p_bh < 0.05, na.rm = TRUE),
    "| share change", sum(sp_effects$share_p_bh < 0.05, na.rm = TRUE), "of", nrow(sp_effects), "species\n")
assign(".Random.seed", rng_before_7f, envir = globalenv())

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
