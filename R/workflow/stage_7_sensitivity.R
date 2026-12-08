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
