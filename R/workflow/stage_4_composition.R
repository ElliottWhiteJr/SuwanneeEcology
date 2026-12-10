## Stage 4: filter selectivity from composition (A2, B1)
## Sourced in order by R/cff_tolerance_filter_workflow.R; uses objects from the earlier files.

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
##     The pooled prior includes the focal community, so a second fit uses a
##     leave-one-transect-out prior (both surveys of the other transects; species
##     absent there get the small epsilon), the stricter test: the traits must then
##     predict which species are abundant here without this transect's own
##     abundances in the prior (results$maxent_loto). The random-number state is
##     restored afterwards, so later stages are unchanged by it.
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
rng_4b <- .Random.seed
loto_prior <- function(t) { q <- colSums(cm_tr$M[as.character(cm_tr$meta$transect) != t, , drop = FALSE])
  (q + 1e-6 * sum(q)) / sum(q + 1e-6 * sum(q)) }
maxent_loto <- do.call(rbind, lapply(seq_len(nrow(cm_tr$P)), function(i) {
  pr <- loto_prior(as.character(cm_tr$meta$transect[i]))
  data.frame(cm_tr$meta[i, c("transect", "survey")], t(maxent_test(cm_tr$P[i, ], Ts, pr, n_perm_maxent)),
             kl_prior = kl(cm_tr$P[i, ], pr), share_absent_elsewhere = sum(cm_tr$P[i, pr < 1e-5]))
}))
assign(".Random.seed", rng_4b, envir = globalenv())
results$maxent_loto <- maxent_loto
cat("\n[Stage 4b] Same, leave-one-transect-out prior (share_absent_elsewhere = abundance in species absent from the other transects):\n")
print(maxent_loto, digits = 3, row.names = FALSE)
