## =============================================================================
##  PCA OF USDA PLANTS ENVIRONMENTAL TOLERANCES AND LIFE HISTORY
## -----------------------------------------------------------------------------
##  An independent check on the manuscript's species clustering (Stage 3d, three
##  literature scores), from the USDA PLANTS characteristics
##  (tools/fetch_usda_characteristics.py). By default (author's choice) only the
##  three tolerances the filters use: Shade, Anaerobic (= flood) and Salinity
##  tolerance. CFF_USDA_PCA_VARS=all restores the earlier 13 author-chosen
##  variables (outputs then get "_all"):
##    stress:       Anaerobic, Shade, Salinity, Drought tolerance
##    soil:         CaCO3 tolerance, pH minimum, pH maximum,
##                  adapted to coarse / fine textured soils (medium dropped:
##                  every species is Yes)
##    life history: Growth rate, Lifespan, Seedling vigor, mature height
##  Coding: None 0 / Low 1 / Medium 2 / High 3 (tolerances); shade from the API,
##  whose scale is reversed (High = intolerant), so Low 3 / Medium 2 / High 1
##  (= tolerance); growth Slow 1 / Moderate 2 / Rapid 3; lifespan Short 1 /
##  Moderate 2 / Long 3; vigor Low 1 / Medium 2 / High 3; texture Yes 1 / No 0;
##  height log(ft). All variables standardised; prcomp on the correlation matrix.
##
##  Clusters: the workflow's method (Ward on standardised variables, then
##  k-means from the Ward centres, k = 3), on the PCs kept by parallel analysis,
##  the first PCs explaining >= 70%, and all standardised variables; compared by adjusted Rand index with the
##  published clusters (data/species_clusters.csv) and with the 3-score
##  clusters (traits.csv shade/flood/salinity, same method). Structure test: the
##  between-cluster share of variance vs independent within-column shuffles.
##  Also: Spearman of each PC with the manuscript shade / flood / salinity scores.
##
##  Inputs:  data/usda_characteristics.csv, data/traits.csv, data/species_clusters.csv
##  Outputs: data/usda_trait_matrix.csv, data/usda_pca_loadings.csv,
##           data/usda_pca_scores.csv, data/usda_pca_summary.csv
##  Run:     Rscript R/usda_trait_pca.R   (CFF_USDA_PCA_VARS=all: 13 variables)
## =============================================================================

set.seed(20261208)
u <- read.csv(file.path("data", "usda_characteristics.csv"), stringsAsFactors = FALSE)
tol4 <- c(None = 0, Low = 1, Medium = 2, High = 3)
vars <- list(
  anaerobic = list("Anaerobic Tolerance", tol4),
  shade     = list("Shade Tolerance", c(Low = 3, Medium = 2, High = 1)),
  salinity  = list("Salinity Tolerance", tol4),
  drought   = list("Drought Tolerance", tol4),
  caco3     = list("CaCO3 Tolerance", tol4),
  ph_min    = list("pH, Minimum", NULL),
  ph_max    = list("pH, Maximum", NULL),
  coarse    = list("Adapted to Coarse Textured Soils", c(No = 0, Yes = 1)),
  fine      = list("Adapted to Fine Textured Soils", c(No = 0, Yes = 1)),
  growth    = list("Growth Rate", c(Slow = 1, Moderate = 2, Rapid = 3)),
  lifespan  = list("Lifespan", c(Short = 1, Moderate = 2, Long = 3)),
  vigor     = list("Seedling Vigor", c(Low = 1, Medium = 2, High = 3)),
  log_height = list("Height, Mature (feet)", "log"))
pca_vars <- Sys.getenv("CFF_USDA_PCA_VARS", "tolerance"); stopifnot(pca_vars %in% c("tolerance", "all"))
if (pca_vars == "tolerance") vars <- vars[c("shade", "anaerobic", "salinity")]
sfx <- if (pca_vars == "all") "_all" else ""
outf <- function(n) file.path("data", paste0(n, sfx, ".csv"))
sp <- sort(unique(u$species[u$characteristic == "Anaerobic Tolerance"]))
X <- sapply(vars, function(v) {
  x <- u$value[u$characteristic == v[[1]]][match(sp, u$species[u$characteristic == v[[1]]])]
  if (is.null(v[[2]])) as.numeric(x) else if (identical(v[[2]], "log")) log(as.numeric(x))
  else { s <- unname(v[[2]][x]); if (any(is.na(s) & !is.na(x))) stop("uncoded value in ", v[[1]]); s }
})
rownames(X) <- sp
stopifnot(!anyNA(X))
X <- X[, apply(X, 2, sd) > 0, drop = FALSE]
write.csv(data.frame(species = sp, X, check.names = FALSE), outf("usda_trait_matrix"), row.names = FALSE)
cat(sprintf("%d species x %d variables\n", nrow(X), ncol(X)))

pc <- prcomp(X, scale. = TRUE)
ve <- pc$sdev^2 / sum(pc$sdev^2)
## parallel analysis: eigenvalues of column-shuffled data
pa <- replicate(999, prcomp(apply(X, 2, sample), scale. = TRUE)$sdev^2)
pa95 <- apply(pa, 1, quantile, 0.95)
summ <- data.frame(pc = paste0("PC", seq_along(ve)), eigenvalue = round(pc$sdev^2, 3),
                   var_explained = round(ve, 3), cumulative = round(cumsum(ve), 3),
                   parallel_95 = round(pa95, 3), retained_parallel = pc$sdev^2 > pa95)
cat("\nVariance explained:\n"); print(head(summ, 6), row.names = FALSE)
L <- pc$rotation; cat("\nLoadings:\n"); print(round(L[, 1:min(4, ncol(L))], 2))
write.csv(data.frame(variable = rownames(L), round(L, 4)), outf("usda_pca_loadings"), row.names = FALSE)

## ---- clusters ---------------------------------------------------------------------
clus <- function(Z, k = 3) {
  cl <- cutree(hclust(dist(Z), "ward.D2"), k)
  cen <- apply(Z, 2, function(z) tapply(z, cl, mean))
  km <- tryCatch(kmeans(Z, centers = cen, iter.max = 50), error = function(e) NULL)
  if (!is.null(km)) cl <- km$cluster
  b <- sum(sapply(split(as.data.frame(Z), cl), function(g) nrow(g) * sum((colMeans(g) - colMeans(Z))^2)))
  list(cl = cl, r2 = b / sum(sweep(Z, 2, colMeans(Z))^2))
}
adj_rand <- function(a, b) {
  tab <- table(a, b); n <- sum(tab); c2 <- function(x) sum(choose(x, 2))
  e <- c2(rowSums(tab)) * c2(colSums(tab)) / choose(n, 2); m <- (c2(rowSums(tab)) + c2(colSums(tab))) / 2
  (c2(tab) - e) / (m - e)
}
npc <- max(2, which(cumsum(ve) >= 0.70)[1])
Zs <- scale(X); Zp <- pc$x[, 1:npc]
npa <- max(2, sum(cumprod(summ$retained_parallel)))     # PCs retained by parallel analysis
Zq <- pc$x[, 1:npa]
cA <- clus(Zp); cB <- clus(Zs); cQ <- clus(Zq)
null_r2 <- function(Z) replicate(999, clus(apply(Z, 2, sample))$r2)
pA <- mean(c(null_r2(Zp), cA$r2) >= cA$r2); pB <- mean(c(null_r2(Zs), cB$r2) >= cB$r2)
pQ <- mean(c(null_r2(Zq), cQ$r2) >= cQ$r2)

tr <- read.csv(file.path("data", "traits.csv"), stringsAsFactors = FALSE)
T3 <- as.matrix(tr[match(sp, tr$species), c("shade", "flood", "salinity")]); rownames(T3) <- sp
Z3 <- scale(T3); Z3[, apply(T3, 2, sd) == 0] <- 0
c3 <- clus(Z3)
pub <- if (file.exists(f <- file.path("data", "species_clusters.csv"))) read.csv(f, stringsAsFactors = FALSE) else NULL
pubc <- if (!is.null(pub)) pub$cluster[match(sp, pub$species)] else rep(NA, length(sp))

ari <- function(a, b) { k <- !is.na(a) & !is.na(b); round(adj_rand(a[k], b[k]), 3) }
P <- list(cQ, cA, cB)
cmp <- data.frame(partition = c(sprintf("USDA PC1-%d (parallel analysis)", npa), sprintf("USDA PC1-%d (70%%)", npc),
                                "USDA all variables"),
                  between_share = round(sapply(P, `[[`, "r2"), 3), p_structure = round(c(pQ, pA, pB), 3),
                  ari_vs_published = sapply(P, function(x) ari(x$cl, pubc)),
                  ari_vs_3score = sapply(P, function(x) ari(x$cl, c3$cl)),
                  sizes = sapply(P, function(x) paste(table(x$cl), collapse = "/")))
cat(sprintf("\n3-score clusters vs published: ARI %.3f (n = %d)\n", ari(c3$cl, pubc), sum(!is.na(pubc))))
cat("USDA clusters (Ward + k-means, k = 3):\n"); print(cmp, row.names = FALSE)

## PCs vs manuscript scores
cor_t <- t(sapply(seq_len(min(4, ncol(pc$x))), function(j) sapply(c("shade", "flood", "salinity"), function(s) {
  ct <- suppressWarnings(cor.test(pc$x[, j], T3[, s], method = "spearman", exact = FALSE))
  sprintf("%+.2f (p %.3f)", ct$estimate, ct$p.value) })))
rownames(cor_t) <- paste0("PC", seq_len(nrow(cor_t)))
cat("\nSpearman of PC scores with the manuscript scores:\n"); print(noquote(cor_t))

sc <- data.frame(species = sp, round(pc$x[, 1:min(4, ncol(pc$x))], 4), usda_cluster_pc2 = cQ$cl, usda_cluster_pc = cA$cl,
                 usda_cluster_all = cB$cl, cluster_3score = c3$cl, cluster_published = pubc,
                 label_published = if (!is.null(pub)) pub$label[match(sp, pub$species)] else NA)
write.csv(sc, outf("usda_pca_scores"), row.names = FALSE)
summ$note <- ""
summ <- rbind(summ, data.frame(pc = cmp$partition, eigenvalue = NA, var_explained = cmp$between_share,
  cumulative = NA, parallel_95 = cmp$p_structure, retained_parallel = NA,
  note = sprintf("cluster: between share / p_structure; ARI published %s, 3-score %s; sizes %s",
                 cmp$ari_vs_published, cmp$ari_vs_3score, cmp$sizes)))
write.csv(summ, outf("usda_pca_summary"), row.names = FALSE)
cat("\nWrote data/usda_trait_matrix", sfx, ".csv, usda_pca_loadings", sfx, ".csv, usda_pca_scores", sfx, ".csv, usda_pca_summary", sfx, ".csv\n", sep = "")
