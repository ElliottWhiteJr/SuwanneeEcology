## Stage 6: assemblages and pathways (A3, B2)
## Sourced in order by R/cff_tolerance_filter_workflow.R; uses objects from the earlier files.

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

## 6e, per well (blocks, real data). Upper's two wells differ: MS1 (238 m)
##     matches the Manatee Spring vent, MS2 (970 m) is ~2.6 times it, neither
##     with a tidal signal (R/test_manatee_springs.R). Each Upper block is
##     assigned to its nearer well along the line, and the control is repeated
##     with each half of Upper: if the Upper shift sits on the MS2 side, the
##     two-well control mixes a fresh and a more mineralised half. Also the
##     Spearman of the block shift with position along Upper (toward MS2),
##     against a circular shift of the blocks. The random-number state is
##     restored afterwards, so 6f and Stage 7 are unchanged by this block.
wp_file <- file.path(data_dir, "well_positions.csv")
if (UNIT == "block" && !SIMULATE && file.exists(wp_file)) {
  rng_6e <- .Random.seed
  wp  <- read.csv(wp_file, stringsAsFactors = FALSE)
  wp  <- wp[wp$transect == "Upper" & wp$well %in% c("MS1", "MS2"), ]
  blk6 <- read.csv(file.path(data_dir, "transect_blocks.csv"), stringsAsFactors = FALSE)
  blk6 <- blk6[blk6$transect == "Upper", ]
  wd  <- dat$wells[dat$wells$transect == "Upper", ]
  sal_med <- c(MS1 = if ("well_a_ppt" %in% names(wd)) median(wd$well_a_ppt, na.rm = TRUE) else NA,
               MS2 = if ("well_b_ppt" %in% names(wd)) median(wd$well_b_ppt, na.rm = TRUE) else NA)
  du <- delta[delta$transect == "Upper", ]; dl <- delta[delta$transect == "Lower", ]
  du$mid_m <- with(blk6, (from_m + to_m) / 2)[match(du$seg, blk6$block)]
  dms <- sapply(wp$dist_m, function(x) abs(du$mid_m - x))
  du$well <- wp$well[apply(dms, 1, which.min)]
  circ_rho <- function(d, x, n_perm) {
    o <- order(x); d <- d[o]; x <- x[o]; n <- length(d)
    obs <- cor(d, x, method = "spearman")
    null <- sapply(seq_len(n - 1), function(s) cor(d[(seq_len(n) + s - 1) %% n + 1], x, method = "spearman"))
    c(rho = obs, p_two = (sum(abs(null) >= abs(obs)) + 1) / (length(null) + 1))
  }
  neg_wells <- do.call(rbind, lapply(c("d_salinity", "d_shade", "d_flood"), function(v) {
    out <- lapply(c("MS1", "MS2"), function(w) {
      dw <- du[du$well == w, ]
      sf <- block_signflip(dw[[v]], dw$seg, block_len, n_perm_change)
      bt <- replicate(n_boot_iv, block_boot_mean(dl[[v]], dl$seg, block_len) -
                                 block_boot_mean(dw[[v]], dw$seg, block_len))
      data.frame(trait = v, upper_part = paste0("Upper_", w), well_median_ppt = sal_med[[w]],
                 n_blocks = nrow(dw), from_m = min(blk6$from_m[match(dw$seg, blk6$block)]),
                 to_m = max(blk6$to_m[match(dw$seg, blk6$block)]),
                 upper_part_shift = mean(dw[[v]]), p_greater = sf[["p_greater"]], p_less = sf[["p_less"]],
                 lower_minus_part = mean(dl[[v]]) - mean(dw[[v]]),
                 lo95 = quantile(bt, .025), hi95 = quantile(bt, .975), row.names = NULL)
    })
    d1 <- du[du$well == "MS1", ]; d2 <- du[du$well == "MS2", ]
    bt <- replicate(n_boot_iv, block_boot_mean(d2[[v]], d2$seg, block_len) -
                               block_boot_mean(d1[[v]], d1$seg, block_len))
    cr <- circ_rho(du[[v]], du$mid_m, n_perm_change)
    rbind(do.call(rbind, out),
          data.frame(trait = v, upper_part = "MS2_minus_MS1", well_median_ppt = sal_med[["MS2"]] - sal_med[["MS1"]],
                     n_blocks = nrow(du), from_m = min(blk6$from_m), to_m = max(blk6$to_m),
                     upper_part_shift = mean(d2[[v]]) - mean(d1[[v]]), p_greater = NA, p_less = NA,
                     lower_minus_part = NA, lo95 = quantile(bt, .025), hi95 = quantile(bt, .975), row.names = NULL),
          data.frame(trait = v, upper_part = "rho_with_position", well_median_ppt = NA,
                     n_blocks = nrow(du), from_m = min(blk6$from_m), to_m = max(blk6$to_m),
                     upper_part_shift = cr[["rho"]], p_greater = NA, p_less = cr[["p_two"]],
                     lower_minus_part = NA, lo95 = NA, hi95 = NA, row.names = NULL))
  }))
  results$neg_control_wells <- neg_wells
  cat("\n[Stage 6e] Per well: Upper split at the nearer well (MS1 spring-like, MS2 more saline);",
      "rho_with_position: p_less column holds the two-sided circular-shift p\n")
  print(neg_wells, digits = 3, row.names = FALSE)
  .Random.seed <- rng_6e
}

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
