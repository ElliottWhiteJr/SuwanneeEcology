## =============================================================================
##  SEQUENTIAL VS COMBINED TOLERANCE FILTERS (Figure 1A, Figure 1B)
## -----------------------------------------------------------------------------
##  Figure 1A draws three filters acting in sequence (flood, then shade, then
##  salinity) on a common pool. This script asks what the sequence adds, using
##  the maximum-entropy (CATS) model of Stage 4b (pooled-abundance prior,
##  tolerances standardised over the pool, basal-area weights).
##
##  For each community, with information explained R = 1 - KL(obs, fit) /
##  KL(obs, prior):
##   combined    all three constraints fitted together (Stage 4b); R_full and
##               the three lambdas.
##   subsets     every subset of the three, fitted together: R(S).
##   Shapley     each filter's share of R_full, averaged over the 6 orders in
##               which it can enter (phi_flood + phi_shade + phi_salinity =
##               R_full). Order-free: the "process" summary of which filter
##               does the work.
##   sequential  stagewise and FROZEN: stage 1 fits the first filter on the
##               prior; stage 2 takes that prediction as its prior and fits
##               only the second filter, earlier lambdas held; stage 3 likewise.
##               This is a filter acting on the survivors of the one before,
##               without the earlier filter re-adjusting. Done for all 6
##               orders; the drawn order is flood -> shade -> salinity.
##               R_seq <= R_full always (same exponential family, the combined
##               fit is the maximum); the gap R_full - R_seq measures how far
##               the filters are from acting independently (tolerances
##               correlated across the abundant species). Gap ~ 0 in every
##               order means the sequence does not matter: the filters are
##               separable and the combined model is the sequential one.
##   null        tolerance rows shuffled jointly among pool species (Stage 4b),
##               which keeps the trait correlations and the abundances: p for
##               R_full and for each phi (one-sided, phi >= null).
##
##  Communities: the 6 resurvey communities (Upper, Middle, Lower x t1, t2;
##  multi-stemmed trees excluded, as in the workflow) and Lewis et al. /
##  Light et al.'s 12 transects of 1996 (data/light_trees.csv: live trees with
##  a trunk >= 10 cm, all trunks' basal area; 98% of basal area belongs to
##  species with tolerance scores, the rest is dropped). Each set has its own
##  pool and prior. The 12 transects run from rkm 104 (CF) to 4.8 (DM), so the
##  Figure 1B gradient is tested across 12 positions instead of 3: Spearman
##  rank correlation of each filter's Shapley share and lambda with river km
##  (exact permutation p, 12! orders sampled). Neighbouring pairs (KN/KI,
##  SN/SH, LK/DM) are close together, so the 12 are not fully independent.
##
##  Two salinity codings: the current scores (Darst floor) and the manuscript
##  USDA scores (salinity_usda). The Darst groups record where species grow, so
##  results that need the floor are partly circular.
##
##  Inputs:  data/trees.csv, data/traits.csv, data/light_trees.csv,
##           data/light_transects.csv
##  Outputs: data/filter_sequence.csv (one row per community x coding),
##           data/filter_sequence_orders.csv (sequential fits, every order),
##           data/filter_sequence_gradient.csv (Spearman vs river km),
##           data/filter_sequence_gradient_jackknife.csv (the same, leaving out each species)
##  Run:     Rscript R/test_filter_sequence.R   (CFF_N_PERM, default 999;
##           CFF_FS_PRIOR=loto: leave-one-transect-out prior, outputs *_loto.csv)
## =============================================================================

n_perm <- as.integer(Sys.getenv("CFF_N_PERM", "999"))
## Prior: "pooled" (default; all communities of the set, the focal one included) or
## "loto" (CFF_FS_PRIOR=loto: leave the focal transect out, both surveys at the
## resurvey transects, the transect itself among Light's 12; outputs get "_loto")
fs_prior <- Sys.getenv("CFF_FS_PRIOR", "pooled"); stopifnot(fs_prior %in% c("pooled", "loto"))
sfx <- if (fs_prior == "loto") "_loto" else ""
prior_for <- function(M, grp, i) {
  q <- if (fs_prior == "loto") colSums(M[grp != grp[i], , drop = FALSE]) else colSums(M)
  (q + 1e-6 * sum(q)) / sum(q + 1e-6 * sum(q))
}
set.seed(7)
axes <- c("flood", "shade", "salinity")
drawn <- c("flood", "shade", "salinity")
orders <- list(c(1, 2, 3), c(1, 3, 2), c(2, 1, 3), c(2, 3, 1), c(3, 1, 2), c(3, 2, 1))

## ---- maximum entropy (as Stage 4b) --------------------------------------------
maxent_fit <- function(cvec, Ts, prior) {
  obj <- function(l) { e <- as.vector(Ts %*% l); m <- max(e)
                       log(sum(prior * exp(e - m))) + m - sum(l * cvec) }
  gr  <- function(l) { e <- as.vector(Ts %*% l); w <- prior * exp(e - max(e))
                       colSums((w / sum(w)) * Ts) - cvec }
  o <- optim(rep(0, ncol(Ts)), obj, gr, method = "BFGS", control = list(maxit = 1000, reltol = 1e-12))
  e <- as.vector(Ts %*% o$par); w <- prior * exp(e - max(e))
  list(lambda = setNames(o$par, colnames(Ts)), p = w / sum(w), converged = o$convergence == 0)
}
kl <- function(obs, pred) { i <- obs > 0; sum(obs[i] * log(obs[i] / pred[i])) }
info <- function(pobs, pred, prior) 1 - kl(pobs, pred) / kl(pobs, prior)
subsets <- unlist(lapply(1:3, function(k) combn(3, k, simplify = FALSE)), recursive = FALSE)
skey <- function(s) if (length(s)) paste(sort(s), collapse = "") else "e"

## R for every subset, then Shapley values
subset_R <- function(pobs, Ts, prior) {
  R <- c(e = 0)
  for (s in subsets) {
    T_s <- Ts[, s, drop = FALSE]
    R[skey(s)] <- info(pobs, maxent_fit(colSums(pobs * T_s), T_s, prior)$p, prior)
  }
  R
}
shapley <- function(R) sapply(1:3, function(k) mean(sapply(orders, function(o) {
  pos <- which(o == k); before <- o[seq_len(pos - 1)]
  R[[skey(c(before, k))]] - R[[skey(before)]] })))

sequential <- function(pobs, Ts, prior, o) {
  pr <- prior; gains <- numeric(3); lam <- numeric(3); R_prev <- 0
  for (st in 1:3) {
    T_k <- Ts[, o[st], drop = FALSE]
    f <- maxent_fit(sum(pobs * T_k), T_k, pr)
    pr <- f$p; lam[st] <- f$lambda
    R_now <- info(pobs, pr, prior); gains[st] <- R_now - R_prev; R_prev <- R_now
  }
  list(R = R_prev, gains = gains, lambda = lam, cwm_gap = colSums(pr * Ts) - colSums(pobs * Ts))
}

analyse_set <- function(M, meta, Tr, set_name, coding) {
  P <- M / rowSums(M)
  Ts <- scale(Tr); colnames(Ts) <- axes
  rows <- list(); ordrows <- list()
  for (i in seq_len(nrow(P))) {
    pobs <- P[i, ]; prior <- prior_for(M, meta$transect, i)
    R <- subset_R(pobs, Ts, prior); phi <- shapley(R)
    full <- maxent_fit(colSums(pobs * Ts), Ts, prior)
    seqs <- lapply(orders, function(o) sequential(pobs, Ts, prior, o))
    R_seq <- sapply(seqs, `[[`, "R")
    d <- which(sapply(orders, function(o) identical(axes[o], drawn)))
    null <- t(replicate(n_perm, {
      Tn <- Ts[sample(nrow(Ts)), , drop = FALSE]; Rn <- subset_R(pobs, Tn, prior)
      c(Rn[["123"]], shapley(Rn))
    }))
    pv <- (colSums(sweep(null, 2, c(R[["123"]], phi), ">=")) + 1) / (n_perm + 1)
    rows[[i]] <- data.frame(set = set_name, coding = coding, meta[i, , drop = FALSE],
      R_full = R[["123"]], p_R_full = pv[1],
      lambda_flood = full$lambda[["flood"]], lambda_shade = full$lambda[["shade"]], lambda_salinity = full$lambda[["salinity"]],
      R_flood = R[["1"]], R_shade = R[["2"]], R_salinity = R[["3"]],
      phi_flood = phi[1], phi_shade = phi[2], phi_salinity = phi[3],
      p_phi_flood = pv[2], p_phi_shade = pv[3], p_phi_salinity = pv[4],
      share_flood = phi[1] / R[["123"]], share_shade = phi[2] / R[["123"]], share_salinity = phi[3] / R[["123"]],
      R_seq_drawn = R_seq[d], gap_drawn = R[["123"]] - R_seq[d],
      gain1_drawn = seqs[[d]]$gains[1], gain2_drawn = seqs[[d]]$gains[2], gain3_drawn = seqs[[d]]$gains[3],
      R_seq_min = min(R_seq), R_seq_max = max(R_seq), max_gap = R[["123"]] - min(R_seq),
      best_order = paste(axes[orders[[which.max(R_seq)]]], collapse = ">"),
      rank_drawn_of_6 = rank(-R_seq, ties.method = "min")[d],
      first_filter_by_single_R = axes[which.max(c(R[["1"]], R[["2"]], R[["3"]]))],
      converged = full$converged, row.names = NULL)
    ordrows[[i]] <- data.frame(set = set_name, coding = coding, community = meta$community[i],
      order = sapply(orders, function(o) paste(axes[o], collapse = ">")), R_seq = R_seq,
      gap = R[["123"]] - R_seq,
      gain1 = sapply(seqs, function(s) s$gains[1]), gain2 = sapply(seqs, function(s) s$gains[2]),
      gain3 = sapply(seqs, function(s) s$gains[3]),
      max_abs_cwm_miss_sd = sapply(seqs, function(s) max(abs(s$cwm_gap))))
  }
  list(main = do.call(rbind, rows), orders = do.call(rbind, ordrows))
}

## ---- communities ------------------------------------------------------------------
traits <- read.csv(file.path("data", "traits.csv"), stringsAsFactors = FALSE)
tr <- read.csv(file.path("data", "trees.csv"), stringsAsFactors = FALSE)
tr$multistem <- as.logical(tr$multistem)
tr <- tr[!tr$multistem, ]
ba <- function(d) pi * (d / 200)^2
long <- rbind(data.frame(community = paste(tr$transect, "t1"), species = tr$species,
                         ba = ifelse(tr$status %in% c("survivor", "dead"), ba(tr$dbh1), 0)),
              data.frame(community = paste(tr$transect, "t2"), species = tr$species,
                         ba = ifelse(tr$status %in% c("survivor", "recruit"), ba(tr$dbh2), 0)))
long$ba[is.na(long$ba)] <- 0
pool_r <- sort(unique(tr$species)); stopifnot(all(pool_r %in% traits$species))
M_r <- tapply(long$ba, list(long$community, factor(long$species, pool_r)), sum); M_r[is.na(M_r)] <- 0
ord_r <- c("Upper t1", "Upper t2", "Middle t1", "Middle t2", "Lower t1", "Lower t2")
M_r <- M_r[ord_r, ]
meta_r <- data.frame(community = ord_r, transect = sub(" .*", "", ord_r), survey = sub(".* ", "", ord_r),
                     rkm = c(42.5, 42.5, 19.8, 19.8, 5.1, 5.1))

lt <- read.csv(file.path("data", "light_trees.csv"), stringsAsFactors = FALSE)
lt <- lt[lt$live %in% c("True", "TRUE", TRUE), ]
lt$dmax <- sapply(strsplit(as.character(lt$dbh_cm), ";"), function(x) max(as.numeric(x)))
lt <- lt[lt$dmax >= 10, ]
ba_all <- sum(lt$ba_m2)
lt <- lt[lt$code %in% traits$species, ]
pool_l <- sort(unique(lt$code))
lx <- read.csv(file.path("data", "light_transects.csv"), stringsAsFactors = FALSE)
lx <- lx[lx$transect %in% unique(lt$transect), ]
lx$rkm <- as.numeric(lx$rkm); lx <- lx[order(-lx$rkm), ]
M_l <- tapply(lt$ba_m2, list(lt$transect, factor(lt$code, pool_l)), sum); M_l[is.na(M_l)] <- 0
M_l <- M_l[lx$transect, ]
meta_l <- data.frame(community = lx$transect, transect = lx$transect, survey = "1996", rkm = lx$rkm)
cat(sprintf("Light 1996: %d transects, %d live trees >= 10 cm, %.1f%% of basal area in %d scored species\n",
            nrow(M_l), nrow(lt), 100 * sum(lt$ba_m2) / ba_all, length(pool_l)))

traitmat <- function(pool, sal_col) {
  x <- traits[match(pool, traits$species), ]
  as.matrix(data.frame(flood = x$flood, shade = x$shade, salinity = x[[sal_col]]))
}
codings <- c(darst_floor = "salinity", usda = if ("salinity_usda" %in% names(traits)) "salinity_usda" else "salinity")
res <- list(); ords <- list()
for (cd in names(codings)) {
  a <- analyse_set(M_r, meta_r, traitmat(pool_r, codings[[cd]]), "resurvey", cd)
  b <- analyse_set(M_l, meta_l, traitmat(pool_l, codings[[cd]]), "light1996", cd)
  res[[cd]] <- rbind(a$main, b$main); ords[[cd]] <- rbind(a$orders, b$orders)
}
res <- do.call(rbind, res); ords <- do.call(rbind, ords); rownames(res) <- NULL
write.csv(res, file.path("data", paste0("filter_sequence", sfx, ".csv")), row.names = FALSE)
write.csv(ords, file.path("data", paste0("filter_sequence_orders", sfx, ".csv")), row.names = FALSE)

## ---- Figure 1B gradient across the 12 transects -----------------------------------
spear_p <- function(x, y, n = 20000) {
  r <- cor(x, y, method = "spearman")
  null <- replicate(n, cor(x, sample(y), method = "spearman"))
  c(rho = r, p_two_sided = (sum(abs(null) >= abs(r)) + 1) / (n + 1))
}
grad <- do.call(rbind, lapply(names(codings), function(cd) {
  x <- res[res$set == "light1996" & res$coding == cd, ]
  do.call(rbind, lapply(c("share_flood", "share_shade", "share_salinity", "phi_salinity", "lambda_flood",
                          "lambda_shade", "lambda_salinity", "R_full", "gap_drawn"), function(v)
    data.frame(coding = cd, statistic = v, t(spear_p(x$rkm, x[[v]])))))
}))
grad$prediction <- c(share_flood = "+ (upstream)", share_shade = "+ (upstream)", share_salinity = "- (coast)",
                     phi_salinity = "- (coast)", lambda_flood = "", lambda_shade = "", lambda_salinity = "- (coast)",
                     R_full = "", gap_drawn = "")[grad$statistic]
write.csv(grad, file.path("data", paste0("filter_sequence_gradient", sfx, ".csv")), row.names = FALSE)

## ---- Leave-one-species-out on the Figure 1B gradient --------------------------------
## Each scored species is removed from Light's 12 communities in turn (pool and
## prior rebuilt without it) and the combined fit, Shapley shares and lambdas
## are refitted (no permutations). Rho is the Spearman correlation with river
## km; d_rho is the change from the all-species value. Large |d_rho| marks a
## species that carries the gradient (e.g. Taxodium at CF for salinity).
grad_stats <- function(M, rkm, Tr) {
  keep <- rowSums(M) > 0; M <- M[keep, , drop = FALSE]; rkm <- rkm[keep]
  P <- M / rowSums(M); Ts <- scale(Tr); colnames(Ts) <- axes
  x <- t(sapply(seq_len(nrow(P)), function(i) { prior <- prior_for(M, seq_len(nrow(M)), i)
    R <- subset_R(P[i, ], Ts, prior); phi <- shapley(R)
    f <- maxent_fit(colSums(P[i, ] * Ts), Ts, prior)
    c(setNames(phi / R[["123"]], paste0("share_", axes)), setNames(f$lambda, paste0("lambda_", axes)))
  }))
  apply(x, 2, function(v) suppressWarnings(cor(rkm, v, method = "spearman")))
}
Tr_l <- traitmat(pool_l, codings[["darst_floor"]]); rownames(Tr_l) <- pool_l
g0 <- grad_stats(M_l, meta_l$rkm, Tr_l)
ba_l <- colSums(M_l) / sum(M_l)
grad_jack <- do.call(rbind, c(list(data.frame(dropped = "(none)", ba_share = NA, salinity = NA, t(g0))),
  lapply(pool_l[ba_l[pool_l] >= 0.005], function(sp) {
    k <- pool_l != sp
    data.frame(dropped = sp, ba_share = unname(ba_l[sp]), salinity = Tr_l[sp, "salinity"],
               t(grad_stats(M_l[, k, drop = FALSE], meta_l$rkm, Tr_l[k, , drop = FALSE])))
  })))
for (v in names(g0)) grad_jack[[paste0("d_", v)]] <- grad_jack[[v]] - g0[[v]]
grad_jack <- grad_jack[order(-abs(grad_jack$d_lambda_salinity)), ]; rownames(grad_jack) <- NULL
write.csv(grad_jack, file.path("data", paste0("filter_sequence_gradient_jackknife", sfx, ".csv")), row.names = FALSE)

## ---- report -----------------------------------------------------------------------
for (cd in names(codings)) {
  x <- res[res$coding == cd, ]
  cat(sprintf("\n=== Salinity coding: %s ===\n", cd))
  print(data.frame(community = x$community, rkm = x$rkm, R_full = round(x$R_full, 3), p = round(x$p_R_full, 3),
                   share_fl = round(x$share_flood, 2), share_sh = round(x$share_shade, 2), share_sa = round(x$share_salinity, 2),
                   p_fl = round(x$p_phi_flood, 3), p_sh = round(x$p_phi_shade, 3), p_sa = round(x$p_phi_salinity, 3),
                   lam_fl = round(x$lambda_flood, 2), lam_sh = round(x$lambda_shade, 2), lam_sa = round(x$lambda_salinity, 2),
                   seq_drawn = round(x$R_seq_drawn, 3), gap = round(x$gap_drawn, 3), max_gap = round(x$max_gap, 3),
                   best = x$best_order, rank_drawn = x$rank_drawn_of_6), row.names = FALSE)
}
cat("\nFigure 1B across the 12 Light transects (Spearman with river km; + = larger upstream):\n")
print(transform(grad, rho = round(rho, 2), p_two_sided = round(p_two_sided, 4)), row.names = FALSE)
cat("\nLeave-one-species-out on the gradient (Darst floor; species >= 0.5% of basal area; Spearman rho with rkm, largest salinity-lambda change first):\n")
print(head(transform(grad_jack[, c("dropped", "ba_share", "salinity", "share_flood", "share_shade", "share_salinity",
                                   "lambda_flood", "lambda_shade", "lambda_salinity")],
                     ba_share = round(ba_share, 3)), 12), digits = 2, row.names = FALSE)
cat("\nWrote data/filter_sequence.csv, filter_sequence_orders.csv, filter_sequence_gradient.csv, filter_sequence_gradient_jackknife.csv\n")
