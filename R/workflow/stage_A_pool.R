## Stage A: common pool (claim A1)
## Sourced in order by R/cff_tolerance_filter_workflow.R; uses objects from the earlier files.

## =============================================================================
## STAGE A. IS THERE ONE COMMON POOL?  (claim A1)
## -----------------------------------------------------------------------------
## If downstream communities are filtered subsets of one pool, dissimilarity
## between transects should be mostly NESTEDNESS (species lost) rather than
## TURNOVER (species replaced). Baselga (2010) Sorensen partition.
## =============================================================================
baselga_pair <- function(x, y) {
  a <- sum(x & y); b <- sum(x & !y); c <- sum(!x & y)
  sor <- (b + c) / (2 * a + b + c)
  sim <- if ((a + min(b, c)) == 0) 0 else min(b, c) / (a + min(b, c))
  c(shared = a, only_first = b, only_second = c,
    beta_sorensen = sor, beta_turnover = sim, beta_nestedness = sor - sim)
}

ct <- comm_matrix(cl_main, "transect", "n", pool)
pa <- ct$M > 0
pairs <- list(c("Upper", "Middle"), c("Upper", "Lower"), c("Middle", "Lower"))
beta_space <- do.call(rbind, lapply(c("t1", "t2"), function(s) do.call(rbind, lapply(pairs, function(p) {
  data.frame(survey = s, pair = paste(p, collapse = "-"),
             t(baselga_pair(pa[paste(p[1], s, sep = "|"), ], pa[paste(p[2], s, sep = "|"), ])))
}))))
beta_time <- do.call(rbind, lapply(lev, function(t)
  data.frame(transect = t, t(baselga_pair(pa[paste(t, "t1", sep = "|"), ], pa[paste(t, "t2", sep = "|"), ])))))
results$beta_space <- beta_space; results$beta_time <- beta_time
cat("\n[Stage A] Spatial beta diversity (turnover vs nestedness):\n"); print(beta_space, digits = 3)
cat("\n[Stage A] Temporal beta diversity within transects (t1 vs t2):\n"); print(beta_time, digits = 3)
