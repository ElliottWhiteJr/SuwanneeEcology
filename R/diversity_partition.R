## =============================================================================
##  ALPHA, BETA AND GAMMA DIVERSITY: THE THREE RESURVEY SITES, THEN ALL 12
## -----------------------------------------------------------------------------
##  Multiplicative partition of Hill numbers (Jost 2007), orders q = 0
##  (richness), 1 (exp Shannon) and 2 (inverse Simpson), on stem counts (trees
##  >= 10 cm; multi-stemmed trees excluded at the resurvey sites, as in the
##  workflow). Sites have equal weights: alpha = Jost's alpha of the site
##  relative abundances, gamma = Hill number of their mean, beta = gamma / alpha
##  (1 = identical sites, N = no shared species). Beta is also given as the
##  normalised dissimilarity 1 - C_qN (q = 0 Sorensen, q = 1 Horn, q = 2
##  Morisita-Horn type; Chao, Chiu & Jost 2014), comparable across N.
##
##  Sampling effort differs (Upper 0.61 ha, Middle 0.21, Lower 0.15; Light's 12
##  transects 21 to 557 stems), and richness rises with stems sampled, so every
##  test uses individual-based rarefaction: each site is subsampled without
##  replacement to the same number of stems (CFF_DIV_N; default the smallest
##  site in the comparison), the partition is computed per draw and averaged
##  (CFF_DIV_DRAWS draws, default 200). Observed (unrarefied) values are also
##  reported.
##
##  Part 1, three resurvey sites (Upper / MS, Middle / TK, Lower / LK), 1996
##  (survivors + dead) and the resurvey (survivors + recruits):
##    - alpha per site, gamma and beta among the three, each survey, and the
##      change t2 - t1. Intervals: bias-centred block bootstrap (marker blocks resampled
##      within each transect, a tree carrying its t1 and t2 state, so t1 and t2
##      are paired; recruits have no position and are resampled as individuals
##      within their transect; unplaced 1996 stems each form their own block).
##    - null for beta: the marker blocks permuted among the three transects
##      (block counts kept), i.e. are the sites more different than sets of
##      blocks drawn from the whole pool? (one-sided, beta >= null).
##  Part 2, Light et al.'s 12 transects in 1996 (App. 1 live trees with a trunk
##  >= 10 cm, all species). KI (21 stems) is pooled with KN, beside it at
##  rkm 31.2, so 11 sites. Reaches: riverine CF, LL, FK; upper tidal MS, KN/KI
##  (MS is mapped riverine / upper tidal; CFF_DIV_MS_REACH=riverine moves it);
##  lower tidal TK, SN, SH, BC, LK, DM.
##    - alpha per site vs river km (Spearman, permutation p);
##    - gamma = alpha x beta_within_reach x beta_between_reach (equal weights at
##      both levels), with null: transects permuted among reaches;
##    - distance decay: pairwise 1 - C_q2 against |difference in rkm| (Mantel,
##      permutation of site positions).
##    Spatial autocorrelation: neighbouring transects are not independent, and the
##    permutation nulls above assume they are. Each test is repeated with a null
##    that keeps the along-river structure:
##    - alpha ~ rkm: GLS with exponential correlation in rkm plus a nugget (range and
##      nugget by ML; KI/KN at one position), slope p and the likelihood ratio against
##      independence; and a cyclic shift of the site order (alpha values moved along
##      the river as a block, wrapped at the ends, both directions: 22 arrangements,
##      two-sided; the reversed order gives -rho exactly, so p >= 2/22 = 0.09);
##    - between-reach beta: against every split of the rkm-ordered sites into 3
##      contiguous groups (45 splits; p = share of splits with beta >= Light's
##      reaches, >= 1/45 = 0.022), i.e. are Light's reach boundaries special among
##      boundaries a gradient alone would give?
##    - Mantel: cyclic shifts of the site order, forward only (a reversed order keeps the distances; 11
##      arrangements, one-sided, p >= 1/11 = 0.09).
##
##  Part 3, the 12 transects in 1996 and a 2017 resurvey: the known cohort at MS, TK and LK (our trees;
##    survivors, CFF_DIV_P3_RECRUITS=TRUE adds recruits) and a projected cohort elsewhere (Light's 1996 trees
##    with fates drawn by R/build_full_resurvey.R: species-level mortality, flood x tree-level river-stage
##    hydroperiod, size). Partition, reach hierarchy, alpha ~ rkm and distance decay per draw; change
##    2017 - 1996; and the part due to hydroperiod (against the projection with every tree at the
##    resurvey-mean hydroperiod). Skipped if cff_outputs/full_resurvey_sim.rds is missing.
##  Inputs:  data/trees.csv, data/tree_geometry.csv, data/light_trees.csv,
##           data/light_transects.csv,
##           cff_outputs/full_resurvey_sim.rds (Part 3)
##  Outputs: data/diversity_sites.csv (alpha per site, both parts),
##           data/diversity_partition.csv (alpha, beta, gamma, nulls, change),
##           data/diversity_pairs.csv (pairwise dissimilarity, Light's 12),
##           cff_outputs/diversity/fV1_diversity.png
##           data/diversity_projected_partition.csv, _sites.csv, _hydro.csv, fV2_diversity_projected.png (Part 3)
##  Run:     Rscript R/diversity_partition.R   (CFF_N_BOOT, default 999;
##           CFF_N_PERM, default 999; ~3 min)
## =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(nlme) })
source(file.path("R", "palette.R"))   # shared colour-blind-safe palette
set.seed(20261210)
n_boot <- as.integer(Sys.getenv("CFF_N_BOOT", "999")); n_perm <- as.integer(Sys.getenv("CFF_N_PERM", "999"))
n_draw <- as.integer(Sys.getenv("CFF_DIV_DRAWS", "200")); n_draw_inner <- 20   # draws inside bootstrap / permutation loops
ms_reach <- Sys.getenv("CFF_DIV_MS_REACH", "upper tidal")
Q <- c(0, 1, 2)
out <- file.path("cff_outputs", "diversity"); dir.create(out, FALSE, TRUE)

## ---- Hill numbers and the partition -------------------------------------------
hill <- function(p, q) { p <- p[p > 0] / sum(p)
  if (q == 0) length(p) else if (q == 1) exp(-sum(p * log(p))) else sum(p^q)^(1 / (1 - q)) }
## M: sites x species counts (equal site weights)
partition <- function(M, q) {
  P <- M / rowSums(M); N <- nrow(M)
  a <- if (q == 1) exp(mean(apply(P, 1, function(p) { p <- p[p > 0]; -sum(p * log(p)) })))
       else if (q == 0) mean(rowSums(P > 0)) else mean(rowSums(P^q))^(1 / (1 - q))
  g <- hill(colMeans(P), q); b <- g / a
  C <- if (q == 1) 1 - log(b) / log(N) else ((1 / b)^(q - 1) - (1 / N)^(q - 1)) / (1 - (1 / N)^(q - 1))
  c(alpha = a, beta = b, gamma = g, dissim = 1 - C)
}
## rarefy each row to n stems (without replacement)
rarefy_row <- function(x, n) { if (sum(x) <= n) return(x)
  tabulate(sample(rep.int(seq_along(x), x), n), length(x)) }
rare_M <- function(M, n) t(apply(M, 1, rarefy_row, n = n))
## mean partition over rarefaction draws; per-site Hill numbers too
rare_part <- function(M, n, q, draws) {
  r <- replicate(draws, { R <- rare_M(M, n); c(partition(R, q), apply(R, 1, hill, q = q)) })
  rowMeans(r)
}
## hierarchical: sites within groups (equal weights at both levels)
partition2 <- function(M, grp, q) {
  P <- M / rowSums(M)
  a1 <- partition(M, q)[["alpha"]]
  G <- t(sapply(split(seq_len(nrow(P)), grp), function(i) colMeans(P[i, , drop = FALSE])))
  a2 <- partition(G, q)[["alpha"]]; g <- partition(G, q)[["gamma"]]
  c(alpha = a1, beta_within = a2 / a1, beta_between = g / a2, gamma = g)
}
## spatial nulls along the river (sites in rkm order): all splits into k contiguous groups, and cyclic shifts
## of the order (both directions; the identity is the first)
contig_splits <- function(n, k = 3) { cuts <- combn(n - 1, k - 1)
  lapply(seq_len(ncol(cuts)), function(j) findInterval(seq_len(n), cuts[, j] + 1) + 1) }
cyc_shifts <- function(n) c(lapply(0:(n - 1), function(s) ((seq_len(n) - 1 + s) %% n) + 1),
                            lapply(0:(n - 1), function(s) ((n - seq_len(n) + s) %% n) + 1))
## alpha ~ rkm by GLS: independent vs exponential correlation in rkm with a nugget (ML)
gls_rkm <- function(h, x) { d <- data.frame(h = h, x = x, pos = x + seq_along(x) * 1e-3)   # tied rkm kept apart by 1 m
  g0 <- gls(h ~ x, d, method = "ML")
  g1 <- tryCatch(gls(h ~ x, d, correlation = corExp(c(10, 0.2), form = ~ pos, nugget = TRUE), method = "ML"), error = function(e) NULL)
  sl <- function(g) summary(g)$tTable["x", c("Value", "p-value")]
  c(gls_slope = sl(if (is.null(g1)) g0 else g1)[[1]], gls_p = sl(if (is.null(g1)) g0 else g1)[[2]], gls_indep_p = sl(g0)[[2]],
    gls_range_km = if (is.null(g1)) NA else coef(g1$modelStruct$corStruct, unconstrained = FALSE)[["range"]],
    gls_nugget = if (is.null(g1)) NA else coef(g1$modelStruct$corStruct, unconstrained = FALSE)[["nugget"]],
    gls_lr_p = if (is.null(g1)) NA else anova(g0, g1)$`p-value`[2]) }

## ============================== Part 1: three sites ===============================
tr <- read.csv(file.path("data", "trees.csv"), stringsAsFactors = FALSE)
tr <- tr[!as.logical(tr$multistem), ]
geo <- read.csv(file.path("data", "tree_geometry.csv"), stringsAsFactors = FALSE)
tr$block <- geo$block_id[match(tr$tree_id, geo$tree_id)]
lev <- c("Upper", "Middle", "Lower")
sp_all <- sort(unique(tr$species))
tr$in1 <- tr$status %in% c("survivor", "dead"); tr$in2 <- tr$status %in% c("survivor", "recruit")
tr$unit <- ifelse(tr$status == "recruit", "recruit", ifelse(is.na(tr$block), paste0("solo_", tr$tree_id), tr$block))
comm <- function(d, col) { M <- t(sapply(lev, function(t) tabulate(match(d$species[d$transect == t & d[[col]]], sp_all), length(sp_all))))
  colnames(M) <- sp_all; M }
M1 <- comm(tr, "in1"); M2 <- comm(tr, "in2")
n3 <- as.integer(Sys.getenv("CFF_DIV_N", min(rowSums(rbind(M1, M2)))))
cat(sprintf("Part 1: stems 1996 %s; resurvey %s; rarefied to %d stems per site\n",
            paste(lev, rowSums(M1), collapse = " / "), paste(lev, rowSums(M2), collapse = " / "), n3))

stat3 <- function(M1, M2, draws) unlist(lapply(Q, function(q) {
  a <- rare_part(M1, n3, q, draws); b <- rare_part(M2, n3, q, draws)
  setNames(c(a, b, b - a), paste0("q", q, "_", rep(c("t1", "t2", "change"), each = length(a)), "_", names(a)))
}))
est3 <- stat3(M1, M2, n_draw)
## block bootstrap within transects; a tree keeps its t1 / t2 state
boot_trees <- function() do.call(rbind, lapply(lev, function(t) {
  d <- tr[tr$transect == t, ]; u <- d[d$unit != "recruit", ]; rc <- d[d$unit == "recruit", ]
  ub <- unique(u$unit); pick <- sample(ub, length(ub), replace = TRUE)
  rbind(do.call(rbind, lapply(pick, function(b) u[u$unit == b, ])), rc[sample(nrow(rc), nrow(rc), replace = TRUE), , drop = FALSE])
}))
B3 <- t(replicate(n_boot, { d <- boot_trees(); stat3(comm(d, "in1"), comm(d, "in2"), n_draw_inner) }))
## Resampling with replacement repeats stems, so a rarefied draw from a bootstrap sample holds fewer distinct
## species than one from the data (richness biased low, e.g. LK by ~1.5 species). Intervals are therefore
## bias-centred percentile intervals: bootstrap quantiles shifted by (estimate - bootstrap mean).
bci <- function(B, k, pr) apply(B[, k, drop = FALSE], 2, quantile, pr) + (est3[k] - colMeans(B[, k, drop = FALSE]))
## null for beta: blocks permuted among transects (counts per transect kept), each survey
blk_t <- unique(tr[tr$unit != "recruit", c("unit", "transect")])
perm_beta <- function(col) {
  d <- tr[tr[[col]] & tr$unit != "recruit", ]; rc <- tr[tr[[col]] & tr$unit == "recruit", ]
  t(replicate(n_perm, { nt <- setNames(sample(blk_t$transect), blk_t$unit); dd <- d; dd$transect <- nt[dd$unit]
    M <- comm(rbind(dd, rc), col); sapply(Q, function(q) rare_part(M, n3, q, n_draw_inner)[["beta"]]) }))
}
P1 <- perm_beta("in1"); P2 <- perm_beta("in2")

part1 <- do.call(rbind, lapply(Q, function(q) do.call(rbind, lapply(c("t1", "t2", "change"), function(s) {
  k <- grep(paste0("^q", q, "_", s, "_(alpha|beta|gamma|dissim)$"), names(est3), value = TRUE)
  data.frame(part = "three sites", q = q, survey = s, statistic = sub(".*_", "", k), estimate = est3[k],
             lo95 = bci(B3, k, 0.025), hi95 = bci(B3, k, 0.975),
             p_null = NA_real_, null_mean = NA_real_, row.names = NULL) }))))
for (s in c("t1", "t2")) for (j in seq_along(Q)) { P <- if (s == "t1") P1 else P2
  i <- part1$q == Q[j] & part1$survey == s & part1$statistic == "beta"
  part1$p_null[i] <- (1 + sum(P[, j] >= part1$estimate[i])) / (n_perm + 1); part1$null_mean[i] <- mean(P[, j]) }
## per-site rarefied alpha with intervals
site1 <- do.call(rbind, lapply(Q, function(q) do.call(rbind, lapply(c("t1", "t2", "change"), function(s) {
  k <- paste0("q", q, "_", s, "_", lev)
  data.frame(part = "three sites", site = c(Upper = "MS", Middle = "TK", Lower = "LK")[lev], transect = lev, q = q, survey = s,
             hill_rarefied = est3[k], lo95 = bci(B3, k, 0.025), hi95 = bci(B3, k, 0.975),
             hill_observed = if (s == "change") apply(M2, 1, hill, q = q) - apply(M1, 1, hill, q = q)
                             else apply(if (s == "t1") M1 else M2, 1, hill, q = q),
             stems = if (s == "t1") rowSums(M1) else if (s == "t2") rowSums(M2) else NA, row.names = NULL) }))))
obs1 <- do.call(rbind, lapply(Q, function(q) rbind(
  data.frame(part = "three sites (observed)", q = q, survey = "t1", statistic = names(partition(M1, q)), estimate = partition(M1, q)),
  data.frame(part = "three sites (observed)", q = q, survey = "t2", statistic = names(partition(M2, q)), estimate = partition(M2, q)))))
cat("\nPart 1, rarefied partition (95% block bootstrap; beta null = blocks permuted among transects):\n")
print(part1, digits = 3, row.names = FALSE)
cat("\nPart 1, per-site rarefied Hill numbers:\n"); print(site1, digits = 3, row.names = FALSE)

## ============================== Part 2: Light's 12 ===============================
lt <- read.csv(file.path("data", "light_trees.csv"), stringsAsFactors = FALSE)
lt <- lt[lt$live %in% c("True", "TRUE", TRUE), ]
lt$dmax <- sapply(strsplit(as.character(lt$dbh_cm), ";"), function(x) max(as.numeric(x)))
lt <- lt[lt$dmax >= 10 & nchar(lt$transect) == 2, ]
lx <- read.csv(file.path("data", "light_transects.csv"), stringsAsFactors = FALSE)
lx <- lx[lx$transect %in% lt$transect, ]; lx$rkm <- as.numeric(lx$rkm)
lt$site <- ifelse(lt$transect %in% c("KN", "KI"), "KN/KI", lt$transect)
sites <- unique(c(lx$transect[order(-lx$rkm)])); sites <- unique(ifelse(sites %in% c("KN", "KI"), "KN/KI", sites))
rkm <- setNames(lx$rkm[match(sub("/KI", "", sites), lx$transect)], sites)
reach <- setNames(ifelse(sites %in% c("CF", "LL", "FK"), "riverine",
                  ifelse(sites %in% c("MS", "KN/KI"), "upper tidal", "lower tidal")), sites)
if (ms_reach == "riverine") reach["MS"] <- "riverine"
sp_l <- sort(unique(lt$code))
ML <- t(sapply(sites, function(s) tabulate(match(lt$code[lt$site == s], sp_l), length(sp_l)))); colnames(ML) <- sp_l
nL <- as.integer(Sys.getenv("CFF_DIV_N12", min(rowSums(ML))))
cat(sprintf("\nPart 2: %d sites (KN and KI pooled), stems %s; rarefied to %d\n", nrow(ML),
            paste(sites, rowSums(ML), collapse = ", "), nL))

part2 <- list(); site2 <- list(); pairs2 <- list(); spat2 <- list()
CS <- contig_splits(length(sites)); SH <- cyc_shifts(length(sites))
stopifnot(all(diff(rkm[sites]) <= 0), all(rle(reach[sites])$lengths == table(reach)[unique(reach[sites])]))   # reaches contiguous
for (q in Q) {
  ## whole set and the reach hierarchy, averaged over draws (with every contiguous split on the same draws)
  r <- replicate(n_draw, { R <- rare_M(ML, nL); c(partition(R, q), partition2(R, reach, q)[c("beta_within", "beta_between")],
                                                   setNames(apply(R, 1, hill, q = q), sites),
                                                   setNames(sapply(CS, function(g) partition2(R, g, q)[["beta_between"]]), paste0("cs", seq_along(CS)))) })
  est <- rowMeans(r)
  pn <- replicate(n_perm, { R <- rare_M(ML, nL); partition2(R, sample(reach), q)[["beta_between"]] })
  bcs <- est[paste0("cs", seq_along(CS))]
  p_contig <- mean(bcs >= est[["beta_between"]] - 1e-12)
  part2[[length(part2) + 1]] <- data.frame(part = "12 transects 1996", q = q, survey = "1996",
    statistic = c("alpha", "beta", "gamma", "dissim", "beta_within_reach", "beta_between_reach"),
    estimate = est[c("alpha", "beta", "gamma", "dissim", "beta_within", "beta_between")],
    lo95 = NA, hi95 = NA, p_null = c(NA, NA, NA, NA, NA, (1 + sum(pn >= est[["beta_between"]])) / (n_perm + 1)),
    null_mean = c(NA, NA, NA, NA, NA, mean(pn)),
    p_contig = c(NA, NA, NA, NA, NA, p_contig), contig_mean = c(NA, NA, NA, NA, NA, mean(bcs)), row.names = NULL)
  ## alpha vs rkm
  h <- est[sites]; rho <- cor(h, rkm[sites], method = "spearman")
  pr <- (1 + sum(abs(replicate(n_perm, cor(sample(h), rkm[sites], method = "spearman"))) >= abs(rho))) / (n_perm + 1)
  rho_sh <- sapply(SH, function(o) cor(h[o], rkm[sites], method = "spearman"))
  gl <- gls_rkm(h, rkm[sites])
  best <- which.max(bcs)
  spat2[[length(spat2) + 1]] <- data.frame(q = q, rho_alpha_rkm = rho, p_alpha_rkm_perm = pr,
    p_alpha_rkm_shift = mean(abs(rho_sh) >= abs(rho) - 1e-12), t(gl),
    beta_between_reach = est[["beta_between"]], p_between_perm = (1 + sum(pn >= est[["beta_between"]])) / (n_perm + 1),
    p_between_contig = p_contig, contig_rank = sum(bcs > est[["beta_between"]] + 1e-12) + 1, n_contig = length(CS),
    best_split = paste(tapply(sites, CS[[best]], paste, collapse = " "), collapse = " | "), best_split_beta = bcs[[best]], row.names = NULL)
  site2[[length(site2) + 1]] <- data.frame(part = "12 transects 1996", site = sites, transect = sites, q = q, survey = "1996",
    hill_rarefied = h, lo95 = NA, hi95 = NA, hill_observed = apply(ML, 1, hill, q = q), stems = rowSums(ML),
    rkm = rkm[sites], reach = reach[sites], rho_alpha_rkm = rho, p_alpha_rkm = pr, row.names = NULL)
  ## pairwise dissimilarity vs distance along the river
  cmb <- combn(length(sites), 2)
  dpair <- rowMeans(replicate(n_draw_inner * 5, { R <- rare_M(ML, nL)
    apply(cmb, 2, function(k) partition(R[k, ], q)[["dissim"]]) }))
  dk <- abs(rkm[sites][cmb[1, ]] - rkm[sites][cmb[2, ]])
  Dm <- matrix(0, length(sites), length(sites)); Dm[t(cmb)] <- dpair; Dm <- Dm + t(Dm)
  mantel_r <- cor(dpair, dk, method = "spearman")
  pm <- (1 + sum(replicate(n_perm, { o <- sample(length(sites)); cor(Dm[cbind(o[cmb[1, ]], o[cmb[2, ]])], dk, method = "spearman") }) >= mantel_r)) / (n_perm + 1)
  mr_sh <- sapply(SH[seq_along(sites)], function(o) cor(Dm[cbind(o[cmb[1, ]], o[cmb[2, ]])], dk, method = "spearman"))
  spat2[[length(spat2)]]$mantel_rho <- mantel_r; spat2[[length(spat2)]]$mantel_p_perm <- pm
  spat2[[length(spat2)]]$mantel_p_shift <- mean(mr_sh >= mantel_r - 1e-12)
  pairs2[[length(pairs2) + 1]] <- data.frame(q = q, site_1 = sites[cmb[1, ]], site_2 = sites[cmb[2, ]], d_rkm = dk,
    dissim = dpair, same_reach = reach[sites][cmb[1, ]] == reach[sites][cmb[2, ]], mantel_rho = mantel_r, mantel_p = pm, row.names = NULL)
}
part2 <- do.call(rbind, part2); site2 <- do.call(rbind, site2); pairs2 <- do.call(rbind, pairs2); spat2 <- do.call(rbind, spat2)
cat("\nPart 2, spatial nulls (GLS with along-river correlation; cyclic shifts; contiguous reach splits):\n")
print(spat2, digits = 3, row.names = FALSE)
write.csv(spat2, file.path("data", "diversity_spatial.csv"), row.names = FALSE)
obs2 <- do.call(rbind, lapply(Q, function(q) data.frame(part = "12 transects 1996 (observed)", q = q, survey = "1996",
  statistic = names(partition(ML, q)), estimate = partition(ML, q))))
cat("\nPart 2, rarefied partition (beta between reaches: null = transects permuted among reaches):\n")
print(part2, digits = 3, row.names = FALSE)
cat("\nPart 2, rarefied alpha vs river km:\n")
print(unique(site2[, c("q", "rho_alpha_rkm", "p_alpha_rkm")]), digits = 3, row.names = FALSE)
cat("\nPart 2, distance decay (Mantel, Spearman):\n")
print(unique(pairs2[, c("q", "mantel_rho", "mantel_p")]), digits = 3, row.names = FALSE)

## ======================= Part 3: the 12 transects, 1996 and a 2017 resurvey =======================
## MS, TK, LK: the known cohort (our trees: 1996 = survivors + dead, resurvey = survivors; recruits left out
## because the projection has none; CFF_DIV_P3_RECRUITS=TRUE adds them at the three known sites).
## Other sites: Light's 1996 trees with their fates drawn by R/build_full_resurvey.R (species-level mortality with
## species random effects, flood x tree-level river-stage hydroperiod 1996-2016, size, new site effects; 21 years),
## from cff_outputs/full_resurvey_sim.rds. Each draw gives one 2017 community at every projected site; partition,
## reach hierarchy, alpha ~ rkm and distance decay are computed per draw after rarefaction to n_p stems, and the
## interval is over draws (parameter, random-effect and demographic uncertainty; the known sites are fixed).
## Counterfactual: the same projection with every tree at the resurvey-mean hydroperiod (no hydro-spatial term).
sim_f <- file.path("cff_outputs", "full_resurvey_sim.rds")
if (file.exists(sim_f)) {
  SIM <- readRDS(sim_f); TT <- SIM$trees
  TT$site <- ifelse(TT$transect %in% c("KN", "KI"), "KN/KI", TT$transect)
  known <- c(MS = "Upper", TK = "Middle", LK = "Lower")
  p3_rec <- as.logical(Sys.getenv("CFF_DIV_P3_RECRUITS", "FALSE"))
  n_sims3 <- min(ncol(SIM$alive), as.integer(Sys.getenv("CFF_DIV_SIMS", "500")))
  sp3 <- sort(unique(c(TT$species, tr$species)))
  proj <- TT$site %in% setdiff(sites, names(known))
  cnt <- function(sp, st) t(sapply(sites, function(s) tabulate(match(sp[st == s], sp3), length(sp3))))
  K1 <- cnt(tr$species[tr$in1], names(known)[match(tr$transect[tr$in1], known)])
  k2 <- if (p3_rec) tr$in2 else tr$status == "survivor"
  K2 <- cnt(tr$species[k2], names(known)[match(tr$transect[k2], known)])
  P1 <- cnt(TT$species[proj], TT$site[proj])
  N1 <- K1 + P1; colnames(N1) <- sp3
  N2_of <- function(al) { a <- al & proj; M <- K2 + cnt(TT$species[a], TT$site[a]); colnames(M) <- sp3; M }
  n2_draws <- sapply(seq_len(n_sims3), function(s) rowSums(N2_of(SIM$alive[, s])))
  nP <- as.integer(Sys.getenv("CFF_DIV_NP", floor(quantile(apply(n2_draws, 2, min), 0.05))))
  cat(sprintf("\nPart 3: 11 sites, known cohort at MS/TK/LK (%s), projected elsewhere; %d draws; rarefied to %d stems\n",
              if (p3_rec) "survivors + recruits" else "survivors", n_sims3, nP))
  cat("  1996 stems:", paste(sites, rowSums(N1), collapse = ", "), "\n")
  cat("  2017 stems (median of draws):", paste(sites, apply(n2_draws, 1, median), collapse = ", "), "\n")
  hp_site <- tapply(TT$hp, TT$site, median)[sites]
  cmb <- combn(length(sites), 2); dk <- abs(rkm[sites][cmb[1, ]] - rkm[sites][cmb[2, ]])
  ## one draw: rarefied statistics for a community matrix (n_rare rarefaction draws averaged)
  stats_of <- function(M, n_rare = 5) {
    r <- replicate(n_rare, { R <- rare_M(M, nP); unlist(lapply(Q, function(q) {
      h <- apply(R, 1, hill, q = q); pt <- partition(R, q); p2 <- partition2(R, reach, q)
      pd <- apply(cmb, 2, function(k) partition(R[k, ], q)[["dissim"]])
      c(setNames(c(pt, p2[c("beta_within", "beta_between")], cor(h, rkm[sites], method = "spearman"),
                   cor(pd, dk, method = "spearman"), mean(pd[reach[sites][cmb[1, ]] != reach[sites][cmb[2, ]]]),
                   partition2(R, sample(reach), q)[["beta_between"]],
                   mean(sapply(CS, function(g) partition2(R, g, q)[["beta_between"]]) >= p2[["beta_between"]] - 1e-12)),
                 paste0("q", q, "_", c("alpha", "beta", "gamma", "dissim", "beta_within_reach", "beta_between_reach",
                                        "rho_alpha_rkm", "mantel_rho", "dissim_between_reach", "null_beta_between", "contig_share"))),
        setNames(h, paste0("q", q, "_site_", sites))) })) })
    rowMeans(r)
  }
  S1 <- t(replicate(n_sims3, stats_of(N1)))     # 1996 varies only by rarefaction
  S2 <- t(sapply(seq_len(n_sims3), function(s) stats_of(N2_of(SIM$alive[, s]))))
  n0 <- ncol(SIM$alive_nohydro)
  S0 <- t(sapply(seq_len(n0), function(s) stats_of(N2_of(SIM$alive_nohydro[, s]))))
  ## null: the same number of deaths per projected site in each draw, but at random among its trees
  ## (non-selective mortality), so "selective term" = projected minus random isolates which trees die
  rand_alive <- function(al) { out <- al; for (s in unique(TT$site[proj])) { i <- which(TT$site == s)
    out[i] <- FALSE; out[sample(i, sum(al[i]))] <- TRUE }; out }
  SR <- t(sapply(seq_len(n0), function(s) stats_of(N2_of(rand_alive(SIM$alive[, s])))))
  qs <- function(x) c(est = mean(x), lo95 = unname(quantile(x, 0.025)), hi95 = unname(quantile(x, 0.975)))
  ## change: each draw's 2017 minus a random 1996 rarefaction (1996 is fixed apart from rarefaction)
  i1 <- sample(n_sims3, n_sims3, replace = TRUE); D <- S2 - S1[i1, ]
  i2 <- sample(n_sims3, n0, replace = TRUE); H <- S2[i2, ] - S0      # hydro-spatial term: with minus without
  i3 <- sample(n_sims3, n0, replace = TRUE); R3 <- S2[i3, ] - SR     # selective term: projected minus random deaths
  stat_cols <- grep("_site_", colnames(S1), invert = TRUE, value = TRUE)
  stat_cols <- stat_cols[!grepl("null_beta|contig_share", stat_cols)]
  part3 <- do.call(rbind, lapply(stat_cols, function(k) {
    q <- as.integer(sub("^q(\\d)_.*", "\\1", k)); st <- sub("^q\\d_", "", k)
    rbind(data.frame(q = q, statistic = st, survey = "1996", t(qs(S1[, k]))),
          data.frame(q = q, statistic = st, survey = "2017 projected", t(qs(S2[, k]))),
          data.frame(q = q, statistic = st, survey = "change", t(qs(D[, k]))),
          data.frame(q = q, statistic = st, survey = "2017 without hydroperiod term", t(qs(S0[, k]))),
          data.frame(q = q, statistic = st, survey = "hydroperiod term (with minus without)", t(qs(H[, k]))),
          data.frame(q = q, statistic = st, survey = "2017 random mortality", t(qs(SR[, k]))),
          data.frame(q = q, statistic = st, survey = "selective term (projected minus random)", t(qs(R3[, k]))))
  }))
  ## between-reach beta against transects permuted among reaches (null draws pooled over draws)
  part3$p_null <- NA_real_; part3$p_contig <- NA_real_
  for (q in Q) for (sv in c("1996", "2017 projected")) { SS <- if (sv == "1996") S1 else S2
    i <- part3$q == q & part3$statistic == "beta_between_reach" & part3$survey == sv
    part3$p_null[i] <- (1 + sum(SS[, paste0("q", q, "_null_beta_between")] >= part3$est[i])) / (nrow(SS) + 1)
    ## contiguous-split null: share of the 45 splits with between-group beta >= the reaches', averaged over draws
    part3$p_contig[i] <- mean(SS[, paste0("q", q, "_contig_share")]) }
  part3$share_draws_below0 <- ifelse(part3$survey %in% c("change", "hydroperiod term (with minus without)", "selective term (projected minus random)"),
    sapply(seq_len(nrow(part3)), function(j) { M <- switch(substr(part3$survey[j], 1, 1), c = D, h = H, s = R3, D)
      mean(M[, paste0("q", part3$q[j], "_", part3$statistic[j])] < 0) }), NA)
  part3$n_rarefied <- nP; part3$known_t2 <- if (p3_rec) "survivors + recruits" else "survivors"
  site3 <- do.call(rbind, lapply(Q, function(q) { k <- paste0("q", q, "_site_", sites)
    data.frame(q = q, site = sites, rkm = rkm[sites], reach = reach[sites], cohort = ifelse(sites %in% names(known), "known", "projected"),
               hydroperiod_median = hp_site, stems_1996 = rowSums(N1), stems_2017_median = apply(n2_draws, 1, median),
               alpha_1996 = colMeans(S1[, k]), alpha_2017 = colMeans(S2[, k]),
               alpha_2017_lo = apply(S2[, k], 2, quantile, 0.025), alpha_2017_hi = apply(S2[, k], 2, quantile, 0.975),
               change = colMeans(D[, k]), change_lo = apply(D[, k], 2, quantile, 0.025), change_hi = apply(D[, k], 2, quantile, 0.975),
               alpha_2017_nohydro = colMeans(S0[, k]), row.names = NULL) }))
  ## does alpha change follow the site's hydroperiod or position? (per draw; projected sites only, and all 11)
  hp_rho <- do.call(rbind, lapply(Q, function(q) { k <- paste0("q", q, "_site_", sites)
    do.call(rbind, lapply(list(all = sites, projected = setdiff(sites, names(known))), function(ss) {
      kk <- paste0("q", q, "_site_", ss)
      data.frame(q = q, sites = if (length(ss) == length(sites)) "all 11" else "8 projected",
        t(setNames(qs(apply(D[, kk], 1, function(x) cor(x, hp_site[ss], method = "spearman"))), paste0("rho_change_hp_", c("est", "lo95", "hi95")))),
        t(setNames(qs(apply(D[, kk], 1, function(x) cor(x, rkm[ss], method = "spearman"))), paste0("rho_change_rkm_", c("est", "lo95", "hi95")))))
    })) }))
  cat("\nPart 3, partition (mean and 95% interval over projection draws):\n")
  print(transform(part3[, 1:7], est = signif(est, 3), lo95 = signif(lo95, 3), hi95 = signif(hi95, 3)), row.names = FALSE)
  cat("\nPart 3, between-reach beta vs transects permuted among reaches:\n")
  print(part3[!is.na(part3$p_null), c("q", "survey", "est", "p_null", "p_contig")], digits = 3, row.names = FALSE)
  cat("\nPart 3, per-site alpha:\n"); print(site3, digits = 3, row.names = FALSE)
  cat("\nPart 3, Spearman of per-site alpha change with hydroperiod and rkm (over draws):\n"); print(hp_rho, digits = 2, row.names = FALSE)
}

## ---- write -------------------------------------------------------------------
part <- rbind(transform(part1, p_contig = NA, contig_mean = NA),
              transform(obs1, lo95 = NA, hi95 = NA, p_null = NA, null_mean = NA, p_contig = NA, contig_mean = NA), part2,
              transform(obs2, lo95 = NA, hi95 = NA, p_null = NA, null_mean = NA, p_contig = NA, contig_mean = NA))
part$n_rarefied <- ifelse(grepl("observed", part$part), NA, ifelse(part$part == "three sites", n3, nL))
write.csv(part, file.path("data", "diversity_partition.csv"), row.names = FALSE)
site1$rkm <- c(MS = 42.5, TK = 19.8, LK = 5.1)[site1$site]; site1$reach <- NA; site1$rho_alpha_rkm <- NA; site1$p_alpha_rkm <- NA
write.csv(rbind(site1, site2), file.path("data", "diversity_sites.csv"), row.names = FALSE)
write.csv(pairs2, file.path("data", "diversity_pairs.csv"), row.names = FALSE)

## ---- figure ------------------------------------------------------------------
qlab <- c(`0` = "q = 0 (richness)", `1` = "q = 1 (exp Shannon)", `2` = "q = 2 (inverse Simpson)")
RCOL <- CFF_REACH
SVC <- c(`1996` = CFF_REF, resurvey = CFF_CAT[["blue"]])
th <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"),
  plot.title = element_text(face = "bold", size = 10.5), legend.position = "top")
d1 <- site1[site1$survey != "change", ]; d1$survey <- ifelse(d1$survey == "t1", "1996", "resurvey")
d1$site <- factor(d1$site, c("MS", "TK", "LK"))
gA <- ggplot(d1, aes(site, hill_rarefied, colour = survey)) +
  geom_pointrange(aes(ymin = lo95, ymax = hi95), position = position_dodge(0.45), size = 0.35, linewidth = 0.6) +
  facet_wrap(~ q, scales = "free_y", labeller = as_labeller(qlab)) + scale_colour_manual(values = SVC, name = NULL) +
  labs(x = "Resurvey site (upstream to coast)", y = sprintf("Alpha (Hill number, %d stems)", n3), tag = "A",
       title = "Alpha at the three resurvey sites, 1996 and resurvey (95% bias-centred block bootstrap)") + th
b1 <- part1[part1$statistic == "beta" & part1$survey != "change", ]; b1$survey <- ifelse(b1$survey == "t1", "1996", "resurvey")
gB <- ggplot(b1, aes(factor(q), estimate, colour = survey)) +
  geom_pointrange(aes(ymin = lo95, ymax = hi95), position = position_dodge(0.45), size = 0.35, linewidth = 0.6) +
  geom_point(aes(y = null_mean), shape = 4, size = 2.2, position = position_dodge(0.45), show.legend = FALSE) +
  scale_colour_manual(values = SVC, name = NULL) + scale_x_discrete(labels = c("0", "1", "2")) +
  labs(x = "Order q", y = "Beta among the three sites (1-3)", tag = "B",
       title = "Beta among MS, TK, LK (x = null mean, blocks permuted among sites)") + th
d2 <- site2; d2$reach <- factor(d2$reach, names(RCOL))
gC <- ggplot(d2, aes(rkm, hill_rarefied, colour = reach)) + geom_point(size = 2.4) +
  geom_text(aes(label = site), size = 2.6, colour = "grey20", vjust = -0.9, check_overlap = TRUE) +
  facet_wrap(~ q, scales = "free_y", labeller = as_labeller(qlab)) + scale_x_reverse() +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.16))) +
  scale_colour_manual(values = RCOL, name = NULL) +
  labs(x = "River km (coast right)", y = sprintf("Alpha (Hill number, %d stems)", nL), tag = "C",
       title = "Alpha along the river, Light et al.'s 12 transects in 1996 (KN and KI pooled)") + th
gD <- ggplot(pairs2, aes(d_rkm, dissim, colour = same_reach)) + geom_point(size = 1.6, alpha = 0.8) +
  facet_wrap(~ q, labeller = as_labeller(qlab)) + scale_colour_manual(values = c(`TRUE` = CFF_CAT[["blue"]], `FALSE` = CFF_REF),
  labels = c(`TRUE` = "same reach", `FALSE` = "different reaches"), name = NULL) +
  labs(x = "Distance along the river (km)", y = "Pairwise dissimilarity (1 - C_qN, N = 2)", tag = "D",
       title = "Distance decay of composition between transects, 1996") + th
g <- (gA / gB / gC / gD) + plot_layout(heights = c(1, 0.8, 1, 1)) +
  plot_annotation(caption = paste0("Hill numbers on stem counts, each site rarefied to the same number of stems (A-B ", n3,
    ", C-D ", nL, ");\nmultiplicative partition with equal site weights (Jost 2007). Resurvey = survivors + recruits."),
    theme = theme(plot.caption = element_text(size = 7.5, hjust = 0, colour = "grey25")))
ggsave(file.path(out, "fV1_diversity.png"), g, width = 9, height = 13, dpi = 200, bg = "white")
cat("\nWrote data/diversity_partition.csv, diversity_sites.csv, diversity_pairs.csv and", file.path(out, "fV1_diversity.png"), "\n")

## ---- Part 3 outputs and figure -------------------------------------------------------------
if (exists("part3")) {
  sfx3 <- if (p3_rec) "_recruits" else ""
  write.csv(part3, file.path("data", paste0("diversity_projected_partition", sfx3, ".csv")), row.names = FALSE)
  write.csv(site3, file.path("data", paste0("diversity_projected_sites", sfx3, ".csv")), row.names = FALSE)
  write.csv(hp_rho, file.path("data", paste0("diversity_projected_hydro", sfx3, ".csv")), row.names = FALSE)
  SVC2 <- c(`1996` = CFF_REF, `2017 projected` = CFF_CAT[["blue"]])
  d3 <- rbind(data.frame(site3[, c("q", "site", "rkm", "cohort")], survey = "1996", alpha = site3$alpha_1996, lo = NA, hi = NA),
              data.frame(site3[, c("q", "site", "rkm", "cohort")], survey = "2017 projected", alpha = site3$alpha_2017,
                         lo = site3$alpha_2017_lo, hi = site3$alpha_2017_hi))
  hA <- ggplot(d3, aes(rkm, alpha, colour = survey)) +
    geom_linerange(aes(ymin = lo, ymax = hi), linewidth = 0.6, na.rm = TRUE) +
    geom_point(aes(shape = cohort), size = 2.2) +
    geom_text(data = d3[d3$survey == "1996", ], aes(label = site), size = 2.5, colour = "grey20", vjust = -1, check_overlap = TRUE) +
    facet_wrap(~ q, scales = "free_y", labeller = as_labeller(qlab)) + scale_x_reverse() +
    scale_y_continuous(expand = expansion(mult = c(0.06, 0.16))) +
    scale_colour_manual(values = SVC2, name = NULL) + scale_shape_manual(values = c(known = 17, projected = 16), name = NULL,
      labels = c(known = "known cohort (MS, TK, LK)", projected = "projected cohort")) +
    labs(x = "River km (coast right)", y = sprintf("Alpha (Hill number, %d stems)", nP), tag = "A",
         title = "Alpha at the 12 transects, 1996 and 2017 (projected; 95% over draws)") + th
  bb <- part3[part3$statistic %in% c("alpha", "beta_within_reach", "beta_between_reach", "gamma") &
              part3$survey %in% c("change", "selective term (projected minus random)", "hydroperiod term (with minus without)"), ]
  base <- part3[part3$survey == "1996", ]; b0 <- base$est[match(paste(bb$q, bb$statistic), paste(base$q, base$statistic))]
  bb[, c("est", "lo95", "hi95")] <- 100 * bb[, c("est", "lo95", "hi95")] / b0     # % of the 1996 value (1996 varies only by rarefaction)
  bb$statistic <- factor(bb$statistic, c("alpha", "beta_within_reach", "beta_between_reach", "gamma"),
                         c("alpha", "beta within reaches", "beta between reaches", "gamma"))
  bb$survey <- factor(bb$survey, c("change", "selective term (projected minus random)", "hydroperiod term (with minus without)"),
                      c("change 1996 to 2017", "due to which trees die", "due to the hydroperiod term"))
  hB <- ggplot(bb, aes(statistic, est, colour = survey)) + geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.4) +
    geom_pointrange(aes(ymin = lo95, ymax = hi95), position = position_dodge(0.6), size = 0.3, linewidth = 0.6) +
    facet_wrap(~ q, scales = "free_y", labeller = as_labeller(qlab)) +
    scale_colour_manual(values = c(`change 1996 to 2017` = CFF_CAT[["blue"]], `due to which trees die` = CFF_CAT[["aqua"]],
                                   `due to the hydroperiod term` = CFF_CAT[["orange"]]), name = NULL) +
    labs(x = NULL, y = "Difference (% of the 1996 value)", tag = "B",
         title = "Change in the partition; parts due to selective mortality and to tree-level hydroperiod") + th +
    theme(axis.text.x = element_text(angle = 25, hjust = 1))
  g3 <- (hA / hB) + plot_annotation(caption = paste0(
    "MS, TK, LK: our resurvey trees (1996 survivors + dead; 2017 survivors", if (p3_rec) " + recruits" else "", "). Other sites: Light et al. 1996 trees ",
    "with fates drawn from the resurvey mortality model\n(species effects, flood x river-stage hydroperiod per tree, size; ",
    n_sims3, " draws). Hydroperiod term = projection minus the same with every tree at the resurvey-mean hydroperiod.\n",
    "Which trees die = projection minus the same number of deaths per site at random. KN and KI pooled; rarefied to ", nP, " stems."), theme = theme(plot.caption = element_text(size = 7.5, hjust = 0, colour = "grey25")))
  ggsave(file.path(out, paste0("fV2_diversity_projected", sfx3, ".png")), g3, width = 9, height = 8.5, dpi = 200, bg = "white")
  cat("Wrote data/diversity_projected_partition", sfx3, ".csv, _sites, _hydro and fV2\n", sep = "")
}
