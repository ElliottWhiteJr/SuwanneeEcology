## Stage 3: the filter axes
## Sourced in order by R/cff_tolerance_filter_workflow.R; uses objects from the earlier files.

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
