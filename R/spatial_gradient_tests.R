## =============================================================================
##  ALONG-RIVER GRADIENT TESTS ACROSS LIGHT'S 12 TRANSECTS, WITH SPATIAL NULLS
## -----------------------------------------------------------------------------
##  The 12-transect tests elsewhere (Spearman with rkm and a free permutation of
##  the transects) assume the transects are independent. Neighbours along the
##  river are not, so a free permutation can be optimistic. This script repeats
##  each such test from its saved per-transect values with two nulls that keep the
##  along-river structure:
##    - GLS of the value on rkm with exponential correlation in rkm plus a nugget
##      (range and nugget by ML), slope p, and the likelihood ratio against the
##      independent fit (the transects sharing an rkm, KN and KI, are placed 50 m
##      apart, as in R/landsat_pixel_model.R);
##    - cyclic shifts of the transect order (values moved along the river as a
##      block, wrapped at the ends, both directions: 2n arrangements, two-sided;
##      the reversed order gives -rho, so p >= 1/n, 0.083 for 12 transects).
##  The free-permutation p is recomputed (9,999) for comparison.
##  Tests: Figure 1B filter gradient (data/filter_sequence.csv, Light 1996, both
##  salinity codings), Landsat test 1 trends (data/landsat/landsat_trends.csv,
##  primary grid, within 90 and 30 m), the projected full resurvey
##  (data/full_resurvey_transects.csv). The diversity tests carry the same nulls in
##  R/diversity_partition.R (data/diversity_spatial.csv), copied in here.
##  Output:  data/spatial_gradient_tests.csv
##  Run:     Rscript R/spatial_gradient_tests.R   (~10 s)
## =============================================================================
suppressPackageStartupMessages(library(nlme))
set.seed(20261210)
cyc_shifts <- function(n) c(lapply(0:(n - 1), function(s) ((seq_len(n) - 1 + s) %% n) + 1),
                            lapply(0:(n - 1), function(s) ((n - seq_len(n) + s) %% n) + 1))
test_one <- function(y, rkm, B = 9999) {
  ok <- is.finite(y) & is.finite(rkm); y <- y[ok]; rkm <- rkm[ok]
  o <- order(-rkm); y <- y[o]; rkm <- rkm[o]; n <- length(y)
  rho <- cor(y, rkm, method = "spearman")
  p_perm <- (1 + sum(abs(replicate(B, cor(sample(y), rkm, method = "spearman"))) >= abs(rho) - 1e-12)) / (B + 1)
  rs <- sapply(cyc_shifts(n), function(k) cor(y[k], rkm, method = "spearman"))
  pos <- rkm; for (i in which(duplicated(rkm))) pos[i] <- pos[i] + 0.05 * sum(rkm[seq_len(i - 1)] == rkm[i])
  d <- data.frame(y = y, x = rkm, pos = pos)
  g0 <- gls(y ~ x, d, method = "ML")
  g1 <- tryCatch(gls(y ~ x, d, correlation = corExp(c(10, 0.2), form = ~ pos, nugget = TRUE), method = "ML"), error = function(e) NULL)
  tt <- function(g) summary(g)$tTable["x", ]
  cs <- if (!is.null(g1)) coef(g1$modelStruct$corStruct, unconstrained = FALSE) else c(range = NA, nugget = NA)
  data.frame(n = n, rho = rho, p_perm = p_perm, p_shift = mean(abs(rs) >= abs(rho) - 1e-12), p_shift_floor = 1 / n,
             slope_per_km = tt(if (is.null(g1)) g0 else g1)[["Value"]], gls_p = tt(if (is.null(g1)) g0 else g1)[["p-value"]],
             gls_indep_p = tt(g0)[["p-value"]], gls_range_km = cs[["range"]], gls_nugget = cs[["nugget"]],
             gls_lr_p = if (is.null(g1)) NA else anova(g0, g1)$`p-value`[2], gls_converged = !is.null(g1))
}
out <- list()
## Figure 1B: shares and lambdas of the maximum-entropy filters, Light 1996
fs <- read.csv(file.path("data", "filter_sequence.csv"))
fs <- fs[fs$set == "light1996", ]
for (cd in unique(fs$coding)) for (v in c("share_flood", "share_shade", "share_salinity", "lambda_flood", "lambda_shade",
                                          "lambda_salinity", "R_full")) { x <- fs[fs$coding == cd, ]
  out[[length(out) + 1]] <- data.frame(source = "filter_sequence", test = paste(v, cd), test_one(x[[v]], x$rkm)) }
## Landsat test 1: per-transect Sen slope 1996-2017
lt <- read.csv(file.path("data", "landsat", "landsat_trends.csv"))
lt <- lt[lt$grid == "primary", ]
for (z in unique(lt$zone)) for (ix in c("ndmi", "evi", "ndvi", "tcw")) { x <- lt[lt$zone == z & lt$index == ix, ]
  if (nrow(x) < 6) next
  out[[length(out) + 1]] <- data.frame(source = "landsat_trends", test = paste(ix, z), test_one(x$slope_per_decade, x$rkm)) }
## projected full resurvey
fr <- read.csv(file.path("data", "full_resurvey_transects.csv"))
for (v in c("ba_change_mean", "stem_mortality_mean"))
  out[[length(out) + 1]] <- data.frame(source = "full_resurvey", test = v, test_one(fr[[v]], fr$rkm))
res <- do.call(rbind, out)
## diversity (computed in R/diversity_partition.R on rarefied alpha; 11 sites, KN/KI pooled)
dv_f <- file.path("data", "diversity_spatial.csv")
if (file.exists(dv_f)) { dv <- read.csv(dv_f)
  res <- rbind(res, data.frame(source = "diversity", test = paste0("alpha q", dv$q), n = 11, rho = dv$rho_alpha_rkm,
    p_perm = dv$p_alpha_rkm_perm, p_shift = dv$p_alpha_rkm_shift, p_shift_floor = 1 / 11, slope_per_km = dv$gls_slope,
    gls_p = dv$gls_p, gls_indep_p = dv$gls_indep_p, gls_range_km = dv$gls_range_km, gls_nugget = dv$gls_nugget,
    gls_lr_p = dv$gls_lr_p, gls_converged = !is.na(dv$gls_range_km)),
    data.frame(source = "diversity", test = paste0("mantel q", dv$q), n = 11, rho = dv$mantel_rho, p_perm = dv$mantel_p_perm,
    p_shift = dv$mantel_p_shift, p_shift_floor = 1 / 11, slope_per_km = NA, gls_p = NA, gls_indep_p = NA, gls_range_km = NA,
    gls_nugget = NA, gls_lr_p = NA, gls_converged = NA),
    data.frame(source = "diversity", test = paste0("between-reach beta q", dv$q, " (contiguous splits)"), n = 11,
    rho = dv$beta_between_reach, p_perm = dv$p_between_perm, p_shift = dv$p_between_contig, p_shift_floor = 1 / dv$n_contig,
    slope_per_km = NA, gls_p = NA, gls_indep_p = NA, gls_range_km = NA, gls_nugget = NA, gls_lr_p = NA, gls_converged = NA)) }
## verdict: a free-permutation p < 0.05 that the GLS keeps below 0.05 holds; tests without a GLS (Mantel, reach
## splits) hold if the structured null is at most 0.1 (the shift floor is 1/11 to 1/12)
res$verdict <- with(res, ifelse(p_perm >= 0.05, "n.s.",
  ifelse(!is.na(gls_p), ifelse(gls_p < 0.05, "holds (GLS)", "weakened (GLS p >= 0.05)"),
  ifelse(p_shift <= 0.1, "holds (structured null at its floor)", "weakened (structured null)"))))
write.csv(res, file.path("data", "spatial_gradient_tests.csv"), row.names = FALSE)
print(transform(res, rho = round(rho, 2), slope_per_km = signif(slope_per_km, 2), gls_range_km = signif(gls_range_km, 2),
                gls_nugget = round(gls_nugget, 2))[, c("source", "test", "n", "rho", "p_perm", "p_shift", "gls_p", "gls_range_km",
                "gls_nugget", "gls_lr_p", "verdict")], digits = 3, row.names = FALSE)
cat("\nWrote data/spatial_gradient_tests.csv\n")
