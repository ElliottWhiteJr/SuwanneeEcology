## Species-level demography across the river: do species trends fall into common groups?
## v2: populations with >= 10 stems in 1996; stems in the same marker block are not treated as independent
## (block bootstrap; block random effects in the tree-level models); Little range position joined from R/build_range_maps.R.
## Run from the repository root: Rscript R/species_demography.R [out_dir = cff_outputs/species_demog] [ranges_dir = cff_outputs/ranges]
suppressPackageStartupMessages({ library(ggplot2); library(ggrepel); library(cluster) })
source(file.path("R", "palette.R"))   # shared colour-blind-safe palette
arg <- function(i, def) { a <- commandArgs(TRUE); if (length(a) >= i && nzchar(a[i])) a[i] else def }
NMIN <- 10; rdir <- arg(2, "cff_outputs/ranges")
out <- arg(1, "cff_outputs/species_demog"); dir.create(out, showWarnings = FALSE, recursive = TRUE)
set.seed(20261208)
FONT <- "Liberation Sans"
lev <- c("Upper", "Middle", "Lower"); code <- c(Upper = "MS", Middle = "TK", Lower = "LK")
rkm_t <- c(Upper = 42.5, Middle = 19.8, Lower = 5.1)
Tint <- c(Upper = 21, Middle = 23, Lower = 21)
area <- c(Upper = 0.607, Middle = 0.206, Lower = 0.146)
TCOL <- CFF_TRANSECT; TSHP <- c(Upper = 17, Middle = 16, Lower = 15)
DIV <- CFF_DIV5
sp_name <- c(acerub="Acer rubrum", frapro="Fraxinus profunda", nysbif="Nyssa biflora", quelau="Quercus laurifolia",
  taxdis="Taxodium distichum", ulmame="Ulmus americana", betnig="Betula nigra", caraqu="Carya aquatica",
  cepocc="Cephalanthus occidentalis", fracar="Fraxinus caroliniana", gleaqu="Gleditsia aquatica", plaaqu="Planera aquatica",
  quelyr="Quercus lyrata", liqsty="Liquidambar styraciflua", nysaqu="Nyssa aquatica", magvir="Magnolia virginiana",
  sabpal="Sabal palmetto", myrcer="Myrica cerifera", carcar="Carpinus caroliniana")
th <- theme_classic(base_size = 10.5, base_family = FONT) +
  theme(plot.title = element_text(face = "bold", size = 11.5), axis.title = element_text(face = "bold", size = 9.5),
        axis.text = element_text(colour = "black", size = 8.8), plot.tag = element_text(face = "bold", size = 12),
        legend.title = element_text(face = "bold", size = 9), legend.text = element_text(size = 8.8),
        strip.background = element_blank(), strip.text = element_text(face = "bold", size = 9.5))
save <- function(p, f, w, h) ggsave(file.path(out, f), p, width = w, height = h, dpi = 220, device = ragg::agg_png, bg = "white")
ba <- function(d) pi / 4 * (d / 100)^2

## ---- 1. Population demography (species x resurvey transect, >= NMIN stems at t1) ----
tr <- read.csv("data/trees.csv"); geo <- read.csv("data/tree_geometry.csv")
tr$block <- geo$block_id[match(tr$tree_id, geo$tree_id)]
tr$block[is.na(tr$block) & tr$status != "recruit"] <- paste0("solo_", tr$tree_id[is.na(tr$block) & tr$status != "recruit"])  # unplaced 1996 stems: own block
cat("1996 stems without a block (own block):", sum(grepl("^solo_", tr$block)), "\n")
blocks_of <- split(unique(tr$block[tr$status != "recruit"]), tr$transect[match(unique(tr$block[tr$status != "recruit"]), tr$block)])
## block bootstrap: resample the transect's blocks with replacement, keep the species' 1996 stems in them;
## recruits (no positions) drawn Poisson(nr x resampled 1996 stems / n1)
boot_pop <- function(x, t) {
  bl <- sample(blocks_of[[t]], replace = TRUE); x1 <- x[x$status != "recruit", ]
  i <- unlist(lapply(bl, function(b) which(x1$block == b))); if (!length(i)) return(NULL)
  rr <- which(x$status == "recruit"); nr <- rpois(1, length(rr) * length(i) / nrow(x1))
  rbind(x1[i, ], if (length(rr) && nr) x[rr[sample.int(length(rr), nr, replace = TRUE)], ])
}
tr$b1 <- ifelse(is.na(tr$dbh1), 0, ba(tr$dbh1)); tr$b2 <- ifelse(is.na(tr$dbh2), 0, ba(tr$dbh2))
rates <- function(st, b1, b2, T) {            # st: status vector; returns annual rates (%/yr)
  i1 <- st != "recruit"; n1 <- sum(i1); ns <- sum(st == "survivor"); nr <- sum(st == "recruit")
  B1 <- sum(b1[i1]); B2 <- sum(b2); Bs1 <- sum(b1[st == "survivor"]); Bs2 <- sum(b2[st == "survivor"])
  c(n1 = n1, ns = ns, nr = nr,
    mort = 100 * (1 - (ns / n1)^(1 / T)),
    recr = 100 * (if (ns > 0) log((ns + nr) / ns) / T else NA),
    grow = 100 * (if (ns > 0) log(Bs2 / Bs1) / T else NA),
    dba  = 100 * ((B2 / B1)^(1 / T) - 1),              # net basal-area change, %/yr (-100*(1-0^(1/T)) if all lost)
    B1 = B1, B2 = B2, loss = sum(b1[st == "dead"]), gain_g = Bs2 - Bs1, gain_r = sum(b2[st == "recruit"]))
}
pops <- do.call(rbind, lapply(lev, function(t) {
  d <- tr[tr$transect == t, ]
  do.call(rbind, lapply(sort(unique(d$species)), function(s) {
    x <- d[d$species == s, ]; if (sum(x$status != "recruit") < NMIN) return(NULL)
    r <- rates(x$status, x$b1, x$b2, unname(Tint[t]))
    ## bootstrap: t1 trees resampled; recruits Poisson(nr) with sizes resampled
    bt <- replicate(2000, { y <- boot_pop(x, t)
      if (is.null(y)) rep(NA, 4) else rates(y$status, y$b1, y$b2, unname(Tint[t]))[c("mort", "recr", "grow", "dba")] })
    ci <- apply(bt, 1, quantile, c(.025, .975), na.rm = TRUE)
    data.frame(transect = t, species = s, t(r), n_blocks = length(unique(x$block[x$status != "recruit"])), mort_lo = ci[1, 1], mort_hi = ci[2, 1], recr_lo = ci[1, 2], recr_hi = ci[2, 2],
               grow_lo = ci[1, 3], grow_hi = ci[2, 3], dba_lo = ci[1, 4], dba_hi = ci[2, 4])
  }))
}))
## share change within transect
tot <- tapply(tr$b1[tr$status != "recruit"], tr$transect[tr$status != "recruit"], sum); tot2 <- tapply(tr$b2, tr$transect, sum)
pops$share1 <- pops$B1 / tot[pops$transect]; pops$share2 <- pops$B2 / tot2[pops$transect]
pops$pop <- paste0(pops$species, "_", code[pops$transect]); rownames(pops) <- pops$pop
pops$ba_ha1 <- pops$B1 / area[pops$transect]; pops$ba_ha2 <- pops$B2 / area[pops$transect]
cat(nrow(pops), "populations of", length(unique(pops$species)), "species\n")

## ---- 2. Species ranges along the river from Light et al. 1996 (12 transects) ----
lt <- read.csv("data/light_trees.csv"); lt <- lt[lt$live %in% c("True", "TRUE", TRUE), ]
ltr <- read.csv("data/light_transects.csv"); ltr <- ltr[ltr$transect %in% colnames(table(lt$code, lt$transect)), ]; rk <- setNames(as.numeric(ltr$rkm), ltr$transect)
lba <- tapply(lt$ba_m2, list(lt$code, lt$transect), sum); lba[is.na(lba)] <- 0
lsh <- sweep(lba, 2, colSums(lba), "/")                     # share of each transect's basal area
rng <- data.frame(species = rownames(lsh),
  centre = apply(lsh, 1, function(w) exp(sum(w * log(rk[colnames(lsh)])) / sum(w))),   # share-weighted, log rkm
  n_tr = rowSums(lba > 0))
## position of each resurvey population within its species' range: share-weighted percentile of rkm (0 coast edge, 1 upstream edge)
pos_in_range <- function(s, t) {
  w <- lsh[s, ]; o <- order(rk[names(w)]); w <- w[o]; r <- rk[names(w)]; cw <- cumsum(w) / sum(w)
  x <- rkm_t[t]; below <- sum(w[r < x - 0.5]) / sum(w); at <- sum(w[abs(r - x) <= 0.5]) / sum(w); below + at / 2
}
pops$range_centre <- rng$centre[match(pops$species, rng$species)]
pops$range_pos <- mapply(pos_in_range, pops$species, pops$transect)

## ---- 3. Groups of populations by demographic profile ----
traits <- read.csv("data/traits.csv"); pub <- read.csv("data/species_clusters.csv")
## Upper recorded no recruits at all (a site-level gap), so recruitment is left out of the profile;
## populations with no survivors (cepocc_MS) have no growth rate and are reported apart
VARS <- c("mort", "grow"); cl_ok <- pops$ns > 0
X <- pops[cl_ok, VARS]; mu <- colMeans(X); sdv <- apply(X, 2, sd); Xs <- scale(X, mu, sdv)
sil_k <- function(Z, ks = 2:6) sapply(ks, function(k) { h <- hclust(dist(Z), "ward.D2"); mean(silhouette(cutree(h, k), dist(Z))[, 3]) })
sk <- sil_k(Xs); k <- (2:6)[which.max(sk)]
hc <- hclust(dist(Xs), "ward.D2"); grp <- cutree(hc, k)
null_sil <- replicate(999, max(sil_k(apply(Xs, 2, sample))))
p_struct <- (1 + sum(null_sil >= max(sk))) / 1000
cat("k =", k, " mean silhouette", round(max(sk), 3), " shuffle null p =", p_struct, "\n")
## stability: co-clustering across bootstrap draws of population rates
draw_rates <- function() t(sapply(which(cl_ok), function(i) {
  x <- tr[tr$transect == pops$transect[i] & tr$species == pops$species[i], ]
  y <- boot_pop(x, pops$transect[i]); v <- if (is.null(y)) c(NA, NA) else rates(y$status, y$b1, y$b2, unname(Tint[pops$transect[i]]))[VARS]
  if (anyNA(v)) v <- unlist(pops[i, VARS]); v }))
P1 <- pops[cl_ok, ]
co <- matrix(0, nrow(P1), nrow(P1), dimnames = list(P1$pop, P1$pop)); ari <- numeric(500)
adj_rand <- function(a, b) { tab <- table(a, b); s <- sum(choose(tab, 2)); sa <- sum(choose(rowSums(tab), 2)); sb <- sum(choose(colSums(tab), 2))
  e <- sa * sb / choose(sum(tab), 2); (s - e) / ((sa + sb) / 2 - e) }
for (b in 1:500) { Z <- scale(draw_rates(), mu, sdv); g <- cutree(hclust(dist(Z), "ward.D2"), k)
  co <- co + outer(g, g, "=="); ari[b] <- adj_rand(g, grp) }
co <- co / 500
cat("bootstrap ARI with observed groups: median", round(median(ari), 2), "\n")
## name groups by their mean profile
gm <- aggregate(cbind(mort, recr, grow, dba) ~ g, data.frame(P1[, c("mort", "recr", "grow", "dba")], g = grp), mean)
print(gm); print(split(P1$pop, grp))
pops$group <- NA; pops$group[cl_ok] <- grp
## agreement with species, transect, tolerance clusters
pops$pubcl <- pub$label[match(pops$species, pub$species)]
pc <- pops$pubcl[cl_ok]
cat("ARI group vs transect", round(adj_rand(grp, P1$transect), 2), " vs species", round(adj_rand(grp, P1$species), 2),
    " vs published cluster", round(adj_rand(grp[!is.na(pc)], pc[!is.na(pc)]), 2), "\n")

## ---- 4. Species or site? Variance partition of net basal-area change ----
## Species with populations at >= 2 transects; permutation F for species | transect and transect | species
multi <- names(which(table(pops$species) >= 2)); pm <- pops[pops$species %in% multi, ]
Fpart <- function(y, sp, tt) {
  full <- lm(y ~ sp + tt); rs <- anova(lm(y ~ tt), full)$F[2]; rt <- anova(lm(y ~ sp), full)$F[2]; c(sp = rs, tt = rt) }
obsF <- Fpart(pm$dba, factor(pm$species), factor(pm$transect))
perm <- replicate(4999, {
  ys <- ave(pm$dba, pm$transect, FUN = function(v) v[sample.int(length(v))])        # shuffle species within transect
  yt <- ave(pm$dba, pm$species, FUN = function(v) v[sample.int(length(v))])         # shuffle transects within species
  c(Fpart(ys, factor(pm$species), factor(pm$transect))["sp"], Fpart(yt, factor(pm$species), factor(pm$transect))["tt"]) })
p_sp <- (1 + sum(perm[1, ] >= obsF["sp"])) / 5000; p_tt <- (1 + sum(perm[2, ] >= obsF["tt"])) / 5000
## share of variance (sequential sums of squares, both orders)
a1 <- anova(lm(dba ~ species + transect, pm)); a2 <- anova(lm(dba ~ transect + species, pm)); sst <- sum(a1$`Sum Sq`)
vp <- c(species_first = a1$`Sum Sq`[1] / sst, species_after = a2$`Sum Sq`[2] / sst,
        transect_first = a2$`Sum Sq`[1] / sst, transect_after = a1$`Sum Sq`[2] / sst)
cat("multi-transect species:", paste(multi, collapse = " "), "\n"); print(round(vp, 2))
cat("permutation p species | transect", p_sp, " transect | species", p_tt, "\n")
## tree-level: is a species' mortality / growth difference consistent across transects (no species x transect)?
suppressPackageStartupMessages(library(glmmTMB))
tt <- tr[tr$status != "recruit" & paste0(tr$species, "_", code[tr$transect]) %in% pm$pop, ]
tt$dead <- as.integer(tt$status == "dead"); tt$lT <- log(Tint[tt$transect]); tt$transect <- factor(tt$transect, lev)
fitm <- function(f, d) glmmTMB(f, family = binomial("cloglog"), data = d)
m0 <- fitm(dead ~ species + transect + offset(lT) + (1 | block), tt)
m1 <- fitm(dead ~ species * transect + offset(lT) + (1 | block), tt)
mT <- fitm(dead ~ transect + offset(lT) + (1 | block), tt); mS <- fitm(dead ~ species + offset(lT) + (1 | block), tt)
## log-likelihood from the optimiser: glmmTMB reports NA for a boundary fit (Hessian not positive definite)
lrt <- function(a, b) { d <- 2 * (a$fit$objective - b$fit$objective); df <- attr(logLik(b), "df") - attr(logLik(a), "df")
  c(chisq = d, df = df, p = pchisq(d, df, lower.tail = FALSE)) }
mort_tests <- rbind(species_given_transect = lrt(mT, m0), transect_given_species = lrt(mS, m0), interaction = lrt(m0, m1))
ts <- tt[tt$status == "survivor", ]; ts$g <- log(ts$dbh2 / ts$dbh1) / Tint[as.character(ts$transect)]
## Student t errors: growth residuals are heavy-tailed. The t scale is log-linear in log DBH
## (CFF_GROW_DISP=size, default; residual spread falls with tree size), fitted from the
## constant-scale fit's estimates; "const" restores one scale. All four models share the structure.
## A transect term in the scale (~ ld_c + transect; DHARMa: residual variance differs among transects) is fitted
## on the main-effects model; "auto" (default) gives all four models that scale where it gains > 2 AIC there,
## "transect" always, "size" never.
grow_disp <- Sys.getenv("CFF_GROW_DISP", "auto"); stopifnot(grow_disp %in% c("auto", "size", "transect", "const"))
ts$ld_c <- log(ts$dbh1) - mean(log(ts$dbh1))
disp_g <- ~ ld_c
fitg <- function(f, psi0 = NULL, slope0 = 0, lrt_only = FALSE) {
  m0 <- glmmTMB(f, data = ts, family = t_family(), start = if (!is.null(psi0)) list(psi = psi0))
  if (grow_disp == "const") return(m0)
  st <- list(beta = fixef(m0)$cond, theta = getME(m0, "theta"), psi = m0$fit$par[names(m0$fit$par) == "psi"],
             betad = c(unname(fixef(m0)$disp), slope0, rep(0, ncol(model.matrix(disp_g, ts)) - 2)))
  ## models used only in likelihood-ratio tests may sit on a boundary (block SD -> 0, Hessian not positive definite)
  ok <- function(m) !is.null(m) && m$fit$convergence == 0 && (lrt_only || isTRUE(m$sdr$pdHess))
  m1 <- tryCatch(suppressWarnings(glmmTMB(f, data = ts, family = t_family(), dispformula = disp_g, start = st)), error = function(e) NULL)
  if (!ok(m1)) m1 <- tryCatch(suppressWarnings(glmmTMB(f, data = ts, family = t_family(), dispformula = disp_g, start = st,
    control = glmmTMBControl(optimizer = optim, optArgs = list(method = "BFGS", maxit = 1e4)))), error = function(e) NULL)
  if (!ok(m1)) stop("size-dependent t scale failed for ", deparse(f), if (!is.null(m1)) sprintf(" (convergence %d, pdHess %s, block SD %.2g)", m1$fit$convergence, m1$sdr$pdHess, attr(VarCorr(m1)$cond$block, "stddev")))
  m1 }
g0 <- fitg(g ~ species + transect + (1 | block))
grow_scale_transect <- c(dAIC = NA, p = NA)
if (grow_disp %in% c("auto", "transect")) {
  disp_g <- ~ ld_c + transect
  g0t <- tryCatch(fitg(g ~ species + transect + (1 | block), slope0 = fixef(g0)$disp[["ld_c"]]), error = function(e) NULL)
  if (!is.null(g0t)) grow_scale_transect <- c(dAIC = AIC(g0t) - AIC(g0), p = lrt(g0, g0t)[["p"]])
  cat(sprintf("growth t scale + transect: dAIC %.1f against ~ log DBH (LRT p %.3g)\n", grow_scale_transect[["dAIC"]], grow_scale_transect[["p"]]))
  if (!is.null(g0t) && (grow_disp == "transect" || grow_scale_transect[["dAIC"]] < -2)) { g0 <- g0t; cat("  kept: all four growth models use scale ~ log DBH + transect\n") } else disp_g <- ~ ld_c
}
## the interaction design is rank-deficient (only Taxodium at Upper); from the default start the t fit fails, so start
## its degrees of freedom at the main-effects fit's
g1 <- fitg(g ~ species * transect + (1 | block), psi0 = g0$fit$par[names(g0$fit$par) == "psi"])
stopifnot(isTRUE(g1$sdr$pdHess))
sl0 <- fixef(g0)$disp[["ld_c"]]   # the reduced models start their scale slope at the main-effects fit's
gT <- fitg(g ~ transect + (1 | block), slope0 = sl0, lrt_only = TRUE); gS <- fitg(g ~ species + (1 | block), slope0 = sl0, lrt_only = TRUE)
if (grow_disp != "const") { b <- summary(g0)$coefficients$disp["ld_c", ]
  cat(sprintf("growth t scale ~ log DBH: %.3f per unit (SE %.3f)\n", b[1], b[2])) }
grow_tests <- rbind(species_given_transect = lrt(gT, g0), transect_given_species = lrt(gS, g0), interaction = lrt(g0, g1))
cat("tree-level mortality (", nrow(tt), "stems)\n"); print(round(mort_tests, 4)); cat("tree-level growth\n"); print(round(grow_tests, 4))
## all populations: same tests for every species with >= 5 stems somewhere (species x transect where both present)
ta <- tr[tr$status != "recruit" & paste0(tr$species, "_", code[tr$transect]) %in% pops$pop, ]
ta$dead <- as.integer(ta$status == "dead"); ta$lT <- log(Tint[ta$transect]); ta$transect <- factor(ta$transect, lev)
a0 <- fitm(dead ~ species + transect + offset(lT) + (1 | block), ta); aT <- fitm(dead ~ transect + offset(lT) + (1 | block), ta)
aS <- fitm(dead ~ species + offset(lT) + (1 | block), ta)
mort_all <- rbind(species_given_transect = lrt(aT, a0), transect_given_species = lrt(aS, a0))
cat("all populations, mortality\n"); print(round(mort_all, 4))
## log share ratio (trend relative to the transect's own total, removes site-wide effects such as Upper's missing recruits)
pops$lsr <- log(pmax(pops$share2, 1e-3) / pops$share1)
## range position: does a population's trend depend on where it sits in its species' range?
rho_pos <- cor(pops$range_pos, pops$dba, method = "spearman")
p_pos <- (1 + sum(abs(replicate(4999, cor(sample(pops$range_pos), pops$dba, method = "spearman"))) >= abs(rho_pos))) / 5000
rho_cen <- cor(pops$range_centre, pops$dba, method = "spearman")
p_cen <- (1 + sum(abs(replicate(4999, cor(sample(pops$range_centre), pops$dba, method = "spearman"))) >= abs(rho_cen))) / 5000
cat("rho(range position, dBA)", round(rho_pos, 2), "p", p_pos, "; rho(range centre, dBA)", round(rho_cen, 2), "p", p_cen, "\n")
## trait correlates of population trend (species scores)
for (v in c("shade", "flood", "salinity")) { x <- traits[[v]][match(pops$species, traits$species)]
  rr <- cor(x, pops$dba, method = "spearman"); pp <- (1 + sum(abs(replicate(4999, cor(sample(x), pops$dba, method = "spearman"))) >= abs(rr))) / 5000
  cat(sprintf("rho(%s, dBA) %.2f p %.3f\n", v, rr, pp)) }

## ---- 4b. Range position from Little's maps: edge species, rarity, demography ----
rp <- read.csv(file.path(rdir, "range_position.csv"))
rp$edge4 <- ifelse(is.na(rp$in_range), NA, ifelse(rp$in_range == 0, "beyond mapped range",
             ifelse(rp$dist_limit_km <= 50 | rp$part_area_km2 < 5e4, "at limit (≤ 50 km)",
             ifelse(rp$dist_limit_km <= 150, "near limit (50–150 km)", "interior (> 150 km)"))))
rp$edge_any <- rp$edge4 %in% c("beyond mapped range", "at limit (≤ 50 km)")
## abundance in Light's 12 transects (1996, live >= 10 cm) and in the resurvey
lst <- table(lt$code); rp$light_stems <- as.vector(lst[rp$code]); rp$light_stems[is.na(rp$light_stems)] <- 0
rp$light_ntr <- rng$n_tr[match(rp$code, rng$species)]; rp$light_ntr[is.na(rp$light_ntr)] <- 0
n1sp <- table(tr$species[tr$status != "recruit"]); rp$res_stems <- as.vector(n1sp[rp$code]); rp$res_stems[is.na(rp$res_stems)] <- 0
rp$res_maxpop <- sapply(rp$code, function(s) { v <- table(tr$transect[tr$species == s & tr$status != "recruit"]); if (length(v)) max(v) else 0 })
rp$rare <- rp$res_maxpop < NMIN
rpm <- rp[!is.na(rp$edge4) & rp$code != "nyssyl", ]           # nyssyl shares nysbif's map; keep the study species
## rarity vs range position: Light stems by edge class; permutation of edge labels
w_obs <- with(rpm, median(log1p(light_stems[edge_any])) - median(log1p(light_stems[!edge_any])))
w_null <- replicate(9999, { e <- sample(rpm$edge_any); median(log1p(rpm$light_stems[e])) - median(log1p(rpm$light_stems[!e])) })
p_rare_edge <- (1 + sum(abs(w_null) >= abs(w_obs))) / 10000
rho_dist_n <- cor(pmin(rpm$dist_limit_km, 300) * ifelse(rpm$in_range == 0, -1, 1), log1p(rpm$light_stems), method = "spearman")
cat(sprintf("edge vs interior: median Light stems %.0f vs %.0f (log-median diff %.2f, perm p %.3f); rho(signed dist, log stems) %.2f\n",
            median(rpm$light_stems[rpm$edge_any]), median(rpm$light_stems[!rpm$edge_any]), w_obs, p_rare_edge, rho_dist_n))
print(table(rpm$edge4, rare_in_resurvey = rpm$rare))
## demography: all 1996 stems of every species (rare ones included) with species and block random effects
te <- tr[tr$status != "recruit", ]; te$dead <- as.integer(te$status == "dead"); te$lT <- log(Tint[te$transect])
te$transect <- factor(te$transect, lev); te <- merge(te, rp[, c("code", "edge4", "edge_any", "dist_limit_km", "in_range")], by.x = "species", by.y = "code", all.x = TRUE)
te <- te[!is.na(te$edge4), ]; te$ld <- scale(log(te$dbh1))[, 1]
te$dlim <- ifelse(te$in_range == 0, -1, 1) * pmin(te$dist_limit_km, 300) / 100     # signed distance to limit (100 km; beyond = negative)
## size slope per transect (DHARMa: size x transect LRT p 0.003 in these models)
e0 <- fitm(dead ~ transect * ld + offset(lT) + (1 | species) + (1 | block), te)
e1 <- fitm(dead ~ transect * ld + edge_any + offset(lT) + (1 | species) + (1 | block), te)
e2 <- fitm(dead ~ transect * ld + dlim + offset(lT) + (1 | species) + (1 | block), te)
edge_mort <- rbind(edge_any = c(fixef(e1)$cond["edge_anyTRUE"], sqrt(diag(vcov(e1)$cond))["edge_anyTRUE"], lrt(e0, e1)),
                   dist_100km = c(fixef(e2)$cond["dlim"], sqrt(diag(vcov(e2)$cond))["dlim"], lrt(e0, e2)))
colnames(edge_mort)[1:2] <- c("est", "se"); cat("mortality vs range position (", nrow(te), "stems,", length(unique(te$species)), "species)\n"); print(round(edge_mort, 3))
## pooled demography of rare species (no population with >= NMIN stems) by edge class
te$rare <- rp$rare[match(te$species, rp$code)]
rare_tab <- do.call(rbind, lapply(split(te, list(te$rare, te$edge_any), drop = TRUE), function(d)
  data.frame(rare = d$rare[1], edge = d$edge_any[1], species = length(unique(d$species)), stems = nrow(d), died = sum(d$dead),
             mort_int = mean(d$dead))))
print(rare_tab)
pops$edge4 <- rp$edge4[match(pops$species, rp$code)]; pops$dist_limit <- rp$dist_limit_km[match(pops$species, rp$code)]

## ---- 5. Projected species profiles across all 12 transects (model, not observation) ----
fs <- read.csv("data/full_resurvey_species.csv")
fs <- fs[fs$stems_1996 >= NMIN, ]
Tl <- 21; fs$dba <- 100 * ((fs$ba_2017_mean / fs$ba_1996_m2)^(1 / Tl) - 1)
fs$dba_lo <- 100 * ((fs$ba_2017_lo / fs$ba_1996_m2)^(1 / Tl) - 1); fs$dba_hi <- 100 * ((fs$ba_2017_hi / fs$ba_1996_m2)^(1 / Tl) - 1)
fs$rkm <- rk[fs$transect]
spp_p <- names(which(table(fs$species) >= 3))
P <- sapply(spp_p, function(s) { v <- fs[fs$species == s, ]; c(mean = mean(v$dba), slope = cor(log(v$rkm), v$dba, method = "spearman")) })
pp_df <- data.frame(species = spp_p, t(P)); pp_df$flood <- traits$flood[match(pp_df$species, traits$species)]
pp_df$nysh <- NA
hp <- hclust(dist(scale(pp_df[, c("mean", "slope")])), "ward.D2"); skp <- sil_k(scale(pp_df[, c("mean", "slope")]), 2:5)
kp <- (2:5)[which.max(skp)]; pp_df$pgroup <- cutree(hp, kp)
cat("projected: k =", kp, " ARI with flood score", round(adj_rand(pp_df$pgroup, pp_df$flood), 2), "\n"); print(pp_df)

saveRDS(list(pops = pops, rng = rng, lsh = lsh, rk = rk, co = co, hc = hc, k = k, sk = sk, null_sil = null_sil, p_struct = p_struct,
             ari = ari, gm = gm, mort_tests = mort_tests, grow_tests = grow_tests, grow_scale_transect = grow_scale_transect, mort_all = mort_all, cl_ok = cl_ok, grp = grp, vp = vp, p_sp = p_sp, p_tt = p_tt, obsF = obsF, multi = multi, rho_pos = rho_pos, p_pos = p_pos,
             rho_cen = rho_cen, p_cen = p_cen, fs = fs, pp_df = pp_df, rp = rp, edge_mort = edge_mort, rare_tab = rare_tab,
             p_rare_edge = p_rare_edge, w_obs = w_obs, NMIN = NMIN), file.path(out, "demog.rds"))
write.csv(pops, file.path(out, "population_demography.csv"), row.names = FALSE)
saveRDS(list(mort_pop = m0, grow_pop = g0, mort_all = a0, mort_edge = e1, mort_dist = e2), file.path(out, "demog_models.rds"))   # for R/dharma_diagnostics.R
