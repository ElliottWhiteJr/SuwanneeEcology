## =============================================================================
##  WITHIN-UPPER TEST: DID THE HARDWOOD-TO-SWAMP BOUNDARY MOVE, 1996 -> 2017?
##
##  Figure 1B predicts that the transition zone moves upstream as conditions
##  change. With one transect per river position that cannot be tested along
##  the river, but Upper (MS, rkm 42.5) contains the boundary itself: riverine
##  bottomland hardwoods on the higher ground (upland edge, levee and ridges)
##  and upper tidal swamp in the low middle (Light et al. 2002; Darst et al.
##  2003). If the transition moves inland, swamp species should take a larger
##  share of basal area on higher ground: the boundary ELEVATION rises.
##
##  Boundary: weighted logistic regression of "swamp species" (Darst 2003
##  table 2 category sw) on tree ground elevation, weighted by basal area; z50
##  = elevation where swamp species hold half the basal area. Also reported:
##  swamp share of basal area in the hardwood blocks (t1 rba_sw < 50%), and the
##  basal-area-weighted mean elevation of swamp and of hardwood stems.
##
##  Null (rejectable): the change comes from block-level demography alone.
##  Within each block, the t2 outcome (death, or growth ratio dbh2/dbh1) is
##  shuffled among the block's stems, keeping each block's mortality and growth
##  distribution but removing any species difference. One-sided p for a rise
##  in z50 (toward the tidal assemblage), and two-sided.
##
##  Upper had no recruits, so t2 composition is survivors only by design, not
##  by missing positions. Trees without a position are left out.
##
##  Inputs:  data/trees.csv, data/tree_geometry.csv
##  Output:  data/upper_boundary_test.csv; prints the result
##  Run:     Rscript R/test_upper_boundary.R   (CFF_N_PERM, default 2000)
## =============================================================================

n_perm <- as.integer(Sys.getenv("CFF_N_PERM", "2000"))
sw_species <- c("cepocc", "fracar", "frapro", "nysaqu", "nysbif", "plaaqu", "taxdis")   # Darst sw

tr  <- read.csv(file.path("data", "trees.csv"), stringsAsFactors = FALSE)
geo <- read.csv(file.path("data", "tree_geometry.csv"), stringsAsFactors = FALSE)
u <- tr[tr$transect == "Upper" & !is.na(tr$dbh1) & !is.na(tr$dist_m), ]
u$block_id <- geo$block_id[match(u$tree_id, geo$tree_id)]
u$z <- geo$z_ground_m[match(u$tree_id, geo$tree_id)]
u <- u[!is.na(u$block_id) & !is.na(u$z), ]
u$sw <- u$species %in% sw_species
u$ratio <- u$dbh2 / u$dbh1                                # NA = died
stopifnot(all(u$status %in% c("survivor", "dead")))
ba <- function(d) pi * (d / 200)^2

z50 <- function(sw, z, w) {
  m <- suppressWarnings(glm(sw ~ z, family = quasibinomial, weights = w / mean(w)))
  unname(-coef(m)[1] / coef(m)[2])
}
t1_rba <- tapply(ba(u$dbh1) * u$sw, u$block_id, sum) / tapply(ba(u$dbh1), u$block_id, sum)
hw_blocks <- names(t1_rba)[t1_rba < 0.5]                   # hardwood blocks at t1
stats_for <- function(ratio) {
  w1 <- ba(u$dbh1); w2 <- ifelse(is.na(ratio), 0, ba(u$dbh1 * ratio)); k <- w2 > 0
  hw <- u$block_id %in% hw_blocks
  c(z50_t1 = z50(u$sw, u$z, w1), z50_t2 = z50(u$sw[k], u$z[k], w2[k]),
    sw_share_hw_t1 = sum(w1[hw & u$sw]) / sum(w1[hw]), sw_share_hw_t2 = sum(w2[hw & u$sw]) / sum(w2[hw]),
    z_sw_t1 = weighted.mean(u$z[u$sw], w1[u$sw]), z_sw_t2 = weighted.mean(u$z[u$sw & k], w2[u$sw & k]),
    z_hw_t1 = weighted.mean(u$z[!u$sw], w1[!u$sw]), z_hw_t2 = weighted.mean(u$z[!u$sw & k], w2[!u$sw & k]))
}
obs <- stats_for(u$ratio)
d_obs <- c(d_z50 = obs[["z50_t2"]] - obs[["z50_t1"]], d_sw_share_hw = obs[["sw_share_hw_t2"]] - obs[["sw_share_hw_t1"]])

set.seed(42)
idx <- split(seq_len(nrow(u)), u$block_id)
perm <- t(replicate(n_perm, {
  r <- u$ratio
  for (ii in idx) r[ii] <- if (length(ii) > 1) sample(r[ii]) else r[ii]
  s <- stats_for(r); c(s[["z50_t2"]] - s[["z50_t1"]], s[["sw_share_hw_t2"]] - s[["sw_share_hw_t1"]])
}))
p1 <- c((1 + sum(perm[, 1] >= d_obs[1])) / (n_perm + 1), (1 + sum(perm[, 2] >= d_obs[2])) / (n_perm + 1))
p2 <- c((1 + sum(abs(perm[, 1] - mean(perm[, 1])) >= abs(d_obs[1] - mean(perm[, 1])))) / (n_perm + 1),
        (1 + sum(abs(perm[, 2] - mean(perm[, 2])) >= abs(d_obs[2] - mean(perm[, 2])))) / (n_perm + 1))

## block bootstrap of the observed change (spatial uncertainty)
bb <- t(replicate(n_perm, {
  bs <- sample(names(idx), replace = TRUE); ii <- unlist(idx[bs], use.names = FALSE)
  w1 <- ba(u$dbh1[ii]); w2 <- ifelse(is.na(u$ratio[ii]), 0, ba(u$dbh2[ii])); k <- w2 > 0
  c(tryCatch(z50(u$sw[ii][k], u$z[ii][k], w2[k]) - z50(u$sw[ii], u$z[ii], w1), error = function(e) NA))
}))
ci <- quantile(bb, c(.025, .975), na.rm = TRUE)

out <- data.frame(statistic = c("z50 (m NGVD29): elevation where swamp species hold half the basal area",
                                "swamp share of basal area in t1 hardwood blocks"),
                  t1 = c(obs[["z50_t1"]], obs[["sw_share_hw_t1"]]), t2 = c(obs[["z50_t2"]], obs[["sw_share_hw_t2"]]),
                  change = d_obs, null_mean = colMeans(perm), null_lo95 = apply(perm, 2, quantile, .025),
                  null_hi95 = apply(perm, 2, quantile, .975), p_rise = p1, p_two_sided = p2,
                  boot_lo95 = c(ci[1], NA), boot_hi95 = c(ci[2], NA), n_perm = n_perm)
write.csv(out, file.path("data", "upper_boundary_test.csv"), row.names = FALSE)

cat(sprintf("Upper: %d stems with position (t1), %d survivors; hardwood blocks at t1: %s\n",
            nrow(u), sum(!is.na(u$ratio)), paste(hw_blocks, collapse = ", ")))
cat(sprintf("BA-weighted mean elevation, swamp stems %.2f -> %.2f m; hardwood stems %.2f -> %.2f m\n",
            obs[["z_sw_t1"]], obs[["z_sw_t2"]], obs[["z_hw_t1"]], obs[["z_hw_t2"]]))
cat(sprintf("Mortality: swamp %.0f%%, hardwood %.0f%%\n", 100 * mean(is.na(u$ratio[u$sw])), 100 * mean(is.na(u$ratio[!u$sw]))))
print(transform(out[, -ncol(out)], t1 = round(t1, 3), t2 = round(t2, 3), change = round(change, 3),
                null_mean = round(null_mean, 3), null_lo95 = round(null_lo95, 3), null_hi95 = round(null_hi95, 3),
                p_rise = round(p_rise, 4), p_two_sided = round(p_two_sided, 4), boot_lo95 = round(boot_lo95, 3),
                boot_hi95 = round(boot_hi95, 3)), row.names = FALSE)
cat("Wrote data/upper_boundary_test.csv\n")
