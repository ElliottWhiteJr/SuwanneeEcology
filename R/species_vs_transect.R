## Species or site? What sets tree demography at the three resurvey transects.
## Run from the repository root after the full workflow (reads its Stage 5d analysis frames, so the trees, exclusions,
## block hydroperiod and edge-corrected crowding are exactly the workflow's):
##   Rscript R/species_vs_transect.R [workflow_dir = cff_outputs/block_full] [out_dir = cff_outputs/species_vs_transect]
## CFF_N_BOOT (default 199): block-bootstrap refits for the intervals. Figure fT1 from R/species_vs_transect_figs.R
## (also runs alone on the saved tables: Rscript R/species_vs_transect_figs.R [out_dir]).
##
## Part 1  Variance partition. Tree-level mortality (cloglog, offset log interval; log DBH slope per transect) and
##         survivor growth (Student t, scale ~ log DBH) with transect fixed and random effects for species,
##         species x transect and marker block. Shares on the latent scale (mortality: distribution variance pi^2/6;
##         growth: t residual variance at mean size); the transect share is the variance of its fixed terms across trees.
##         Transect as a fourth random effect (three levels) is kept as a check. Likelihood-ratio tests for each term.
## Part 2  Composition vs site. Each pair of transects' difference in stand mortality (stems and basal area) and in
##         survivor growth, decomposed with Shapley values over three swaps: the trees (species and sizes:
##         composition), the transect-wide effect (site), and the species x transect effects (species-specific site
##         response). Predictions from the Part 1 fits, averaged over the block distribution, common 21-year interval.
## Part 3  Does within-transect environment absorb the site effects? Block hydroperiod (growing season, between
##         surveys; Lower at high tide) and crowding added, with species-specific hydroperiod slopes; change in the
##         transect and species x transect variances, the slope variance (LRT), and species slopes vs flood score.
suppressPackageStartupMessages({ library(glmmTMB); library(ggplot2); library(patchwork) })
source(file.path("R", "palette.R"))
arg <- function(i, def) { a <- commandArgs(TRUE); if (length(a) >= i && nzchar(a[i])) a[i] else def }
wdir <- arg(1, "cff_outputs/block_full"); out <- arg(2, "cff_outputs/species_vs_transect")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
NB <- as.integer(Sys.getenv("CFF_N_BOOT", "199")); set.seed(20261210)
lev <- c("Upper", "Middle", "Lower"); TYR <- 21

## ---- data: the workflow's Stage 5d frames ----
res <- readRDS(file.path(wdir, "cff_results.rds"))
dm <- res$m_mort_hp$frame; dg <- res$m_grow_hp$frame
names(dm)[names(dm) == "offset(log(interval_yr))"] <- "lT"
dm <- data.frame(dead = dm$dead, transect = factor(dm$transect, lev), species = factor(dm$species), block = factor(dm$segment_id),
                 ld = dm$log_dbh_c, hp = dm$hp_c, crowd = dm$crowd_s, flood = dm$flood_c, lT = dm$lT)
dg <- data.frame(g = dg$rgr, transect = factor(dg$transect, lev), species = factor(dg$species), block = factor(dg$segment_id),
                 ld = dg$log_dbh_c, hp = dg$hp_c, crowd = dg$crowd_s, flood = dg$flood_c)
stopifnot(!anyNA(dm), !anyNA(dg), all(dg$block %in% dm$block))
cat(sprintf("mortality: %d stems, %d species, %d blocks; growth: %d survivors\n",
            nrow(dm), nlevels(dm$species), nlevels(dm$block), nrow(dg)))

## ---- fitting helpers ----
ok <- function(m) !is.null(m) && m$fit$convergence == 0 && isTRUE(m$sdr$pdHess)
nll <- function(m) m$fit$objective                     # optimiser value: glmmTMB reports no logLik on a boundary
npar <- function(m) length(m$fit$par)
lrt <- function(a, b, boundary = FALSE) {              # a nested in b
  d <- max(0, 2 * (nll(a) - nll(b))); df <- npar(b) - npar(a)
  p <- pchisq(d, df, lower.tail = FALSE); if (boundary && df == 1) p <- p / 2
  c(chisq = d, df = df, p = p) }
fit_m <- function(f, d) { m <- tryCatch(suppressWarnings(glmmTMB(f, family = binomial("cloglog"), data = d)), error = function(e) NULL)
  if (!ok(m)) { m2 <- tryCatch(suppressWarnings(glmmTMB(f, family = binomial("cloglog"), data = d,
    control = glmmTMBControl(optimizer = optim, optArgs = list(method = "BFGS", maxit = 1e4)))), error = function(e) NULL)
    if (ok(m2) || is.null(m)) m <- m2 }
  m }
## Student t with scale ~ log DBH, started from the constant-scale fit (as the workflow); constant scale if that fails
fit_g <- function(f, d) {
  m0 <- tryCatch(suppressWarnings(glmmTMB(f, family = t_family(), data = d)), error = function(e) NULL)
  if (is.null(m0)) return(NULL)
  st <- list(beta = fixef(m0)$cond, theta = getME(m0, "theta"), psi = m0$fit$par[names(m0$fit$par) == "psi"],
             betad = c(unname(fixef(m0)$disp), 0))
  m1 <- tryCatch(suppressWarnings(glmmTMB(f, family = t_family(), data = d, dispformula = ~ ld, start = st)), error = function(e) NULL)
  if (!ok(m1)) m1 <- tryCatch(suppressWarnings(glmmTMB(f, family = t_family(), data = d, dispformula = ~ ld, start = st,
    control = glmmTMBControl(optimizer = optim, optArgs = list(method = "BFGS", maxit = 1e4)))), error = function(e) NULL)
  if (!is.null(m1) && m1$fit$convergence == 0) m1 else m0 }
vc <- function(m) { v <- VarCorr(m)$cond; sapply(v, function(x) unname(attr(x, "stddev")[1])^2) }
t_resvar <- function(m) {                              # t residual variance at mean size (ld = 0)
  df <- exp(m$fit$par[names(m$fit$par) == "psi"]); s <- exp(fixef(m)$disp[1])
  unname(if (df > 2) s^2 * df / (df - 2) else NA) }

## ---- Part 1: variance partition ----
## Transect is fixed (three levels: as a random effect its variance collapses to zero and the species x transect term
## takes it up), with a size slope per transect in mortality as in the workflow; its share is the variance of the fixed
## transect terms across trees. The all-random version is kept as a check (`share_random`).
fm1 <- dead ~ transect * ld + offset(lT) + (1 | species) + (1 | species:transect) + (1 | block)
fg1 <- g ~ transect + ld + (1 | species) + (1 | species:transect) + (1 | block)
tr_terms <- function(m, d, f) { X <- model.matrix(f, d); b <- fixef(m)$cond[colnames(X)]
  j <- grepl("transect", colnames(X)); drop(X[, j, drop = FALSE] %*% b[j]) }
shares <- function(m, d, f, resid) { v <- c(transect = var(tr_terms(m, d, f)), vc(m), residual = resid); v }
part1 <- function(dm, dg) {
  m <- fit_m(fm1, dm); g <- fit_g(fg1, dg)
  if (is.null(m) || is.null(g)) return(NULL)
  vm <- shares(m, dm, ~ transect * ld, pi^2 / 6); vg <- shares(g, dg, ~ transect + ld, t_resvar(g))
  list(m = m, g = g, share = rbind(mortality = vm / sum(vm), growth = vg / sum(vg)), var = rbind(mortality = vm, growth = vg)) }
p1 <- part1(dm, dg); stopifnot(!is.null(p1))
cat("Part 1 variance shares (latent scale; transect fixed)\n"); print(round(p1$share, 3))
mr <- fit_m(dead ~ ld + offset(lT) + (1 | species) + (1 | transect) + (1 | species:transect) + (1 | block), dm)
gr <- fit_g(g ~ ld + (1 | species) + (1 | transect) + (1 | species:transect) + (1 | block), dg)
share_random <- rbind(mortality = { v <- c(vc(mr), residual = pi^2 / 6); v / sum(v) }, growth = { v <- c(vc(gr), residual = t_resvar(gr)); v / sum(v) })
cat("all-random check\n"); print(round(share_random, 3))
## likelihood-ratio tests
mt <- list(full  = p1$m,
           no_st = fit_m(dead ~ transect * ld + offset(lT) + (1 | species) + (1 | block), dm),
           no_sp = fit_m(dead ~ transect * ld + offset(lT) + (1 | block), dm),
           no_tr = fit_m(dead ~ ld + offset(lT) + (1 | species) + (1 | block), dm))
gt <- list(full  = p1$g,
           no_st = fit_g(g ~ transect + ld + (1 | species) + (1 | block), dg),
           no_sp = fit_g(g ~ transect + ld + (1 | block), dg),
           no_tr = fit_g(g ~ ld + (1 | species) + (1 | block), dg))
stopifnot(!any(sapply(c(mt, gt), is.null)))
tests <- function(L) rbind(species_x_transect = lrt(L$no_st, L$full, TRUE), species_given_transect = lrt(L$no_sp, L$no_st, TRUE),
                           transect_given_species = lrt(L$no_tr, L$no_st))
lr_tab <- rbind(cbind(response = "mortality", test = rownames(tests(mt)), as.data.frame(tests(mt))),
                cbind(response = "growth", test = rownames(tests(gt)), as.data.frame(tests(gt))))
print(lr_tab, digits = 3)

## ---- Part 2: composition vs site decomposition ----
GH <- local({ n <- 20; i <- seq_len(n - 1); J <- matrix(0, n, n); J[cbind(i, i + 1)] <- J[cbind(i + 1, i)] <- sqrt(i / 2)
  e <- eigen(J, symmetric = TRUE); list(x = e$values * sqrt(2), w = e$vectors[1, ]^2) })   # Gauss-Hermite for N(0,1)
re_get <- function(m, term) { r <- ranef(m)$cond[[term]]; setNames(r[, 1], rownames(r)) }
## stand value for tree set `d`, transect-wide effects of transect `sw` (fixed terms, incl. its size slope),
## species-specific effects (species x transect) of transect `ss`
stand <- function(fit, d, sw, ss, what) {
  f <- if (what == "growth") ~ transect + ld else ~ transect * ld
  d2 <- d; d2$transect <- factor(sw, lev); X <- model.matrix(f, d2); b <- fixef(fit)$cond[colnames(X)]
  usp <- re_get(fit, "species"); ust <- re_get(fit, "species:transect")
  u_st <- ust[paste(d$species, ss, sep = ":")]; u_st[is.na(u_st)] <- 0      # species absent there: its expected value, 0
  eta <- drop(X %*% b) + usp[as.character(d$species)] + u_st
  if (what == "growth") return(mean(eta))
  sb <- sqrt(vc(fit)[["block"]])
  p <- sapply(GH$x, function(z) 1 - exp(-exp(eta + log(TYR) + sb * z))) %*% GH$w
  if (what == "mort_stems") mean(p) else sum(p * exp(2 * d$ld)) / sum(exp(2 * d$ld)) }   # basal-area weighted
shapley3 <- function(v) {             # v(c, s, i), each 0 (A) or 1 (B)
  V <- array(NA, c(2, 2, 2)); for (a in 0:1) for (b in 0:1) for (c in 0:1) V[a + 1, b + 1, c + 1] <- v(a, b, c)
  phi <- function(j) { tot <- 0
    for (S in 0:7) { bits <- as.integer(intToBits(S))[1:3]; if (bits[j]) next
      k <- sum(bits); w <- factorial(k) * factorial(2 - k) / 6; with_j <- bits; with_j[j] <- 1
      tot <- tot + w * (V[rbind(with_j + 1)] - V[rbind(bits + 1)]) }
    tot }
  c(total = V[2, 2, 2] - V[1, 1, 1], composition = phi(1), site_wide = phi(2), species_specific = phi(3)) }
pairs_ <- list(c("Upper", "Lower"), c("Middle", "Lower"), c("Upper", "Middle"))
part2 <- function(p, dm, dg) do.call(rbind, lapply(pairs_, function(pr) do.call(rbind, lapply(c("mort_stems", "mort_ba", "growth"), function(w) {
  fit <- if (w == "growth") p$g else p$m; d <- if (w == "growth") dg else dm
  dA <- d[d$transect == pr[1], ]; dB <- d[d$transect == pr[2], ]
  s <- shapley3(function(a, b, c) stand(fit, if (a) dB else dA, pr[1 + b], pr[1 + c], w))
  data.frame(from = pr[1], to = pr[2], response = w, t(s), level_from = stand(fit, dA, pr[1], pr[1], w), level_to = stand(fit, dB, pr[2], pr[2], w)) }))))
p2 <- part2(p1, dm, dg)
cat("Part 2 decomposition (to minus from; mortality as 21-yr probability, growth as annual log DBH ratio)\n"); print(p2, digits = 3)

## ---- Part 3: environment within transects ----
fm3 <- list(base = fm1,
            env  = dead ~ transect * ld + hp + crowd + offset(lT) + (1 | species) + (1 | species:transect) + (1 | block),
            slope = dead ~ transect * ld + hp + crowd + offset(lT) + (1 | species) + (0 + hp | species) + (1 | species:transect) + (1 | block))
fg3 <- list(base = fg1,
            env  = g ~ transect + ld + hp + crowd + (1 | species) + (1 | species:transect) + (1 | block),
            slope = g ~ transect + ld + hp + crowd + (1 | species) + (0 + hp | species) + (1 | species:transect) + (1 | block))
M3 <- lapply(fm3, fit_m, d = dm); G3 <- lapply(fg3, fit_g, d = dg)
M3$base <- p1$m; G3$base <- p1$g
p3_row <- function(L, resp) do.call(rbind, lapply(names(L), function(n) { m <- L[[n]]; if (is.null(m)) return(NULL)
  v <- vc(m); b <- fixef(m)$cond; se <- sqrt(diag(vcov(m)$cond))
  data.frame(response = resp, model = n, converged = ok(m), var_species = v["species"], var_transect_fixed = var(tr_terms(m, if (resp == "growth") dg else dm, if (resp == "growth") ~ transect + ld else ~ transect * ld)),
             var_species_transect = v["species:transect"], var_block = v["block"], var_hp_slope = if ("species.1" %in% names(v)) v["species.1"] else NA,
             hp = if ("hp" %in% names(b)) b["hp"] else NA, hp_se = if ("hp" %in% names(b)) se["hp"] else NA,
             crowd = if ("crowd" %in% names(b)) b["crowd"] else NA, crowd_se = if ("crowd" %in% names(b)) se["crowd"] else NA,
             AIC = AIC(m), row.names = NULL) }))
p3 <- rbind(p3_row(M3, "mortality"), p3_row(G3, "growth"))
p3_lrt <- rbind(mortality_env = lrt(M3$base, M3$env), mortality_hp_slope = lrt(M3$env, M3$slope, TRUE),
                growth_env = lrt(G3$base, G3$env), growth_hp_slope = lrt(G3$env, G3$slope, TRUE))
print(p3, digits = 3); print(signif(p3_lrt, 3))
## species hydroperiod slopes (BLUP + common slope) against flood score; stems per species
sp_slopes <- function(m, d, resp) { if (is.null(m)) return(NULL)
  r <- ranef(m)$cond$species; if (!"hp" %in% colnames(r)) return(NULL)
  data.frame(response = resp, species = rownames(r), hp_slope = fixef(m)$cond["hp"] + r[, "hp"],
             flood_c = d$flood[match(rownames(r), d$species)], n = as.vector(table(d$species)[rownames(r)]),
             hp_range = tapply(d$hp, d$species, function(x) diff(range(x)))[rownames(r)], row.names = NULL) }
sl <- rbind(sp_slopes(M3$slope, dm, "mortality"), sp_slopes(G3$slope, dg, "growth"))
flood_rho <- sapply(split(sl, sl$response), function(x) { x <- x[x$n >= 10, ]
  r <- cor(x$hp_slope, x$flood_c, method = "spearman")
  c(rho = r, p = (1 + sum(abs(replicate(9999, cor(sample(x$hp_slope), x$flood_c, method = "spearman"))) >= abs(r))) / 1e4, n_species = nrow(x)) })
print(signif(flood_rho, 3))

## ---- block bootstrap (blocks resampled within transects, duplicates renamed) ----
blocks_by_t <- split(as.character(unique(dm$block)), dm$transect[match(unique(dm$block), dm$block)])
boot1 <- function() {
  pick <- unlist(lapply(blocks_by_t, function(b) sample(b, replace = TRUE)))
  bm <- do.call(rbind, lapply(seq_along(pick), function(k) { x <- dm[dm$block == pick[k], ]; x$block <- paste0(pick[k], "_", k); x }))
  bg <- do.call(rbind, lapply(seq_along(pick), function(k) { x <- dg[dg$block == pick[k], ]; if (!nrow(x)) return(NULL); x$block <- paste0(pick[k], "_", k); x }))
  bm$block <- factor(bm$block); bg$block <- factor(bg$block)
  p <- part1(bm, bg); if (is.null(p)) return(NULL)
  list(share = p$share, p2 = part2(p, bm, bg)) }
t0 <- Sys.time(); B <- vector("list", NB); for (b in seq_len(NB)) B[[b]] <- tryCatch(boot1(), error = function(e) NULL)
B <- Filter(Negate(is.null), B)
cat(sprintf("bootstrap: %d of %d refits usable (%.1f min)\n", length(B), NB, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
q <- function(x) quantile(x, c(.025, .975), na.rm = TRUE)
sh_ci <- do.call(rbind, lapply(c("mortality", "growth"), function(r) do.call(rbind, lapply(colnames(p1$share), function(cmp) {
  v <- sapply(B, function(x) x$share[r, cmp])
  data.frame(response = r, component = cmp, variance = p1$var[r, cmp], share = p1$share[r, cmp], lo = q(v)[1], hi = q(v)[2], row.names = NULL) }))))
cols <- c("total", "composition", "site_wide", "species_specific")
p2_ci <- do.call(rbind, lapply(seq_len(nrow(p2)), function(i) {
  v <- t(sapply(B, function(x) unlist(x$p2[i, cols])))
  cbind(p2[i, ], as.data.frame(matrix(apply(v, 2, q), 1, dimnames = list(NULL, paste0(rep(cols, each = 2), c("_lo", "_hi")))))) }))
print(sh_ci, digits = 3); print(p2_ci, digits = 3)

## ---- outputs ----
write.csv(sh_ci, file.path(out, "variance_partition.csv"), row.names = FALSE)
write.csv(lr_tab, file.path(out, "species_transect_tests.csv"), row.names = FALSE)
write.csv(data.frame(response = rownames(share_random), share_random, row.names = NULL, check.names = FALSE), file.path(out, "variance_partition_all_random.csv"), row.names = FALSE)
write.csv(p2_ci, file.path(out, "composition_site_decomposition.csv"), row.names = FALSE)
write.csv(p3, file.path(out, "environment_models.csv"), row.names = FALSE)
write.csv(data.frame(test = rownames(p3_lrt), p3_lrt, row.names = NULL), file.path(out, "environment_tests.csv"), row.names = FALSE)
write.csv(sl, file.path(out, "species_hp_slopes.csv"), row.names = FALSE)
write.csv(data.frame(response = colnames(flood_rho), t(flood_rho), row.names = NULL), file.path(out, "hp_slope_vs_flood.csv"), row.names = FALSE)
saveRDS(list(p1 = p1[c("share", "var")], share_random = share_random, lr_tab = lr_tab, p2 = p2_ci, p3 = p3, p3_lrt = p3_lrt, sl = sl,
             flood_rho = flood_rho, n_boot = length(B)), file.path(out, "species_vs_transect.rds"))

## ---- figure ----
source(file.path("R", "species_vs_transect_figs.R"))
svt_figure(out)
cat("done\n")
