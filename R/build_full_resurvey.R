## =============================================================================
##  THEORETICAL FULL RESURVEY: THE 12 LEWIS ET AL. TRANSECTS IN 2017
## -----------------------------------------------------------------------------
##  Only three of Light et al.'s twelve 1996 transects were resurveyed. This
##  projects what a resurvey of all twelve would have found if trees there died
##  and grew as the resurveyed trees did, given their species, size and the
##  river-stage flooding they experienced (R/build_full_hydro.R).
##
##  Demographic models, fitted on the resurvey trees with a position
##  (glmmTMB):
##    mortality  dead ~ log dbh + hydroperiod + (1 | species) + (1 | transect),
##               cloglog link, offset log(interval years): an annual hazard
##    growth     annual log(dbh2 / dbh1) ~ log dbh + hydroperiod + (1 | species)
##               + (1 | transect), Gaussian, survivors only
##  hydroperiod = share of days 1996-2016 with the river surface above the
##  tree's ground (river-stage index, identical at all transects). Candidate
##  terms (quadratic hydroperiod, flood tolerance x hydroperiod) are compared by
##  AIC and kept only if they improve it by more than 2.
##
##  Projection, 1996 -> 2017 (21 years), CFF_N_SIM draws (default 1000), each
##  with: fixed effects from their sampling distribution; species effects from
##  their conditional distribution, or N(0, sigma_species) for species absent
##  from the resurvey; transect effects from their conditional distribution at
##  MS, TK, LK and N(0, sigma_transect) at the nine unsurveyed transects (new
##  sites); a Bernoulli fate per tree; survivors grow with the predicted mean
##  plus tree-level residual. Recruitment is NOT projected (no recruit
##  positions; Upper had none), so projected 2017 stands are survivors only.
##  Multi-trunk trees in App. 1 are carried as one stem of equal basal area.
##
##  Transfer check: leave one resurvey transect out, fit on the other two,
##  predict the left-out transect (its transect effect drawn as new): projected
##  vs observed stem mortality, basal-area change and t2 composition (Bray-
##  Curtis to observed t2, against the no-change forecast t1).
##
##  Summaries per transect: stems and basal area 1996 and 2017 (mean, 95%
##  interval), stem mortality, swamp-species share of basal area (Darst 2003
##  sw), and the published trait-cluster shares (data/species_clusters.csv).
##
##  Inputs:  data/trees.csv, data/light_trees.csv, data/full_tree_hydro.csv,
##           data/traits.csv, data/light_transects.csv, data/species_clusters.csv
##  Outputs: data/full_resurvey_transects.csv, data/full_resurvey_species.csv,
##           data/full_resurvey_models.csv, data/full_resurvey_loto.csv,
##           cff_outputs/full_resurvey_sim.rds (survival draws per tree, for R/diversity_partition.R)
##  Run:     Rscript R/build_full_resurvey.R
## =============================================================================

suppressPackageStartupMessages(library(glmmTMB))
n_sim <- as.integer(Sys.getenv("CFF_N_SIM", "1000"))
set.seed(11)
T_proj <- 21
sw_species <- c("cepocc", "fracar", "frapro", "nysaqu", "nysbif", "plaaqu", "taxdis")   # Darst 2003 sw
code <- c(Upper = "MS", Middle = "TK", Lower = "LK")
ba <- function(d) pi * (d / 200)^2

traits <- read.csv(file.path("data", "traits.csv"), stringsAsFactors = FALSE)
clus <- read.csv(file.path("data", "species_clusters.csv"), stringsAsFactors = FALSE)
th <- read.csv(file.path("data", "full_tree_hydro.csv"), stringsAsFactors = FALSE)
th <- th[th$window == "between", ]

## ---- resurvey trees --------------------------------------------------------------
tr <- read.csv(file.path("data", "trees.csv"), stringsAsFactors = FALSE)
tr <- tr[tr$status %in% c("survivor", "dead") & !as.logical(tr$multistem), ]
tr$site <- code[tr$transect]
tr$interval <- ifelse(tr$transect == "Middle", 23, 21)
tr$hp <- th$hydroperiod[match(tr$tree_id, th$tree_id[th$source == "resurvey"] )]
tr$hp <- th$hydroperiod[th$source == "resurvey"][match(tr$tree_id, th$tree_id[th$source == "resurvey"])]
tr <- tr[!is.na(tr$hp), ]
tr$dead <- as.integer(tr$status == "dead")
tr$flood <- traits$flood[match(tr$species, traits$species)]
mu_ld <- mean(log(tr$dbh1)); mu_hp <- mean(tr$hp)
prep <- function(d) { d$ld_c <- log(d$dbh) - mu_ld; d$hp_c <- d$hp - mu_hp; d$fl_c <- d$flood - 2; d }
tr$dbh <- tr$dbh1; tr <- prep(tr)
tr$g <- ifelse(tr$dead == 1, NA, log(tr$dbh2 / tr$dbh1) / tr$interval)
cat(sprintf("Resurvey trees in the models: %d (%d dead); survivors with growth: %d\n",
            nrow(tr), sum(tr$dead), sum(!is.na(tr$g))))

fit_m <- function(f, d) glmmTMB(f, family = binomial(link = "cloglog"), data = d)
## Student t errors: heavy-tailed growth. The t scale is log-linear in log DBH
## (CFF_GROW_DISP=size, default; residual spread falls with tree size, DHARMa),
## fitted from the constant-scale fit's estimates; "const" restores one scale, and
## a size-scale fit that does not converge falls back to it.
## No site term in the scale: it gains nothing here (dAIC +0.2 against ~ log DBH, LRT p 0.15) and a projection to
## the nine unsurveyed transects could not carry it, so "auto" and "transect" (workflow options) mean "size".
grow_disp <- Sys.getenv("CFF_GROW_DISP", "size"); stopifnot(grow_disp %in% c("auto", "size", "transect", "const"))
if (grow_disp != "const") grow_disp <- "size"
fit_g <- function(f, d) { d <- d[!is.na(d$g), ]; m0 <- glmmTMB(f, data = d, family = t_family())
  if (grow_disp == "const") return(m0)
  st <- list(beta = fixef(m0)$cond, theta = getME(m0, "theta"), psi = m0$fit$par[names(m0$fit$par) == "psi"],
             betad = c(unname(fixef(m0)$disp), 0))
  m1 <- tryCatch(suppressWarnings(glmmTMB(f, data = d, family = t_family(), dispformula = ~ ld_c, start = st)), error = function(e) NULL)
  if (!is.null(m1) && isTRUE(m1$sdr$pdHess) && m1$fit$convergence == 0) m1 else { message("size-dependent t scale failed; constant scale kept"); m0 } }
## residual scale of each tree (constant, or exp(b0 + b1 ld_c))
scale_of <- function(f, d) { b <- fixef(f)$disp; if (length(b) == 1) rep(exp(b[[1]]), nrow(d)) else exp(b[[1]] + b[["ld_c"]] * d$ld_c) }
fm <- list(base = dead ~ ld_c + hp_c + (1 | species) + (1 | site) + offset(log(interval)),
           quad = dead ~ ld_c + hp_c + I(hp_c^2) + (1 | species) + (1 | site) + offset(log(interval)),
           tol  = dead ~ ld_c + hp_c + fl_c:hp_c + (1 | species) + (1 | site) + offset(log(interval)))
fg <- list(base = g ~ ld_c + hp_c + (1 | species) + (1 | site),
           quad = g ~ ld_c + hp_c + I(hp_c^2) + (1 | species) + (1 | site),
           tol  = g ~ ld_c + hp_c + fl_c:hp_c + (1 | species) + (1 | site))
pick <- function(fl, fitter) {
  fits <- lapply(fl, fitter, d = tr); a <- sapply(fits, AIC)
  k <- if (min(a[-1]) < a[1] - 2) names(a)[-1][which.min(a[-1])] else "base"
  list(fit = fits[[k]], name = k, aic = a)
}
M <- pick(fm, fit_m); G <- pick(fg, fit_g)
dir.create("cff_outputs", showWarnings = FALSE)
saveRDS(list(mortality = M$fit, growth = G$fit), file.path("cff_outputs", "full_resurvey_models.rds"))   # for R/dharma_diagnostics.R
cat(sprintf("Mortality model: %s (AIC %s)\nGrowth model: %s (AIC %s)\n", M$name,
            paste(names(M$aic), round(M$aic, 1), collapse = ", "), G$name, paste(names(G$aic), round(G$aic, 1), collapse = ", ")))
coef_tab <- function(f, what) { s <- summary(f)$coefficients$cond
  data.frame(model = what, term = rownames(s), estimate = s[, 1], se = s[, 2], p = s[, 4], row.names = NULL) }
vc <- function(f) { v <- VarCorr(f)$cond; c(species = attr(v$species, "stddev")[[1]], site = attr(v$site, "stddev")[[1]]) }
mods <- rbind(coef_tab(M$fit, "mortality"), coef_tab(G$fit, "growth"),
              data.frame(model = c("mortality", "mortality", "growth", "growth", "growth"),
                         term = c("sd(species)", "sd(site)", "sd(species)", "sd(site)", "scale(residual, Student t)"),
                         estimate = c(vc(M$fit), vc(G$fit), median(scale_of(G$fit, G$fit$frame))), se = NA, p = NA),
              data.frame(model = "growth", term = "df(residual, Student t)", estimate = unname(exp(G$fit$fit$par[names(G$fit$fit$par) == "psi"])), se = NA, p = NA),
              if (length(fixef(G$fit)$disp) > 1) { sd_ <- summary(G$fit)$coefficients$disp
                data.frame(model = "growth", term = "log scale per unit ld_c (Student t)", estimate = sd_["ld_c", 1], se = sd_["ld_c", 2], p = sd_["ld_c", 4]) })
print(transform(mods, estimate = signif(estimate, 3), se = signif(se, 3), p = signif(p, 3)), row.names = FALSE)

## ---- simulator ---------------------------------------------------------------------
## draws of the linear predictor for new trees: fixed effects ~ MVN, random
## effects conditional (seen levels) or new
re_draw <- function(f, grp, levels_new) {
  r <- ranef(f, condVar = TRUE)$cond[[grp]]; cv <- attr(r, "condVar")
  b <- setNames(r[, 1], rownames(r)); s <- if (is.list(cv)) sapply(cv, function(m) sqrt(m[1, 1])) else sqrt(cv[1, 1, ])
  s <- setNames(s, rownames(r)); sd_new <- vc(f)[[grp]]
  function(lv) ifelse(lv %in% names(b), suppressWarnings(rnorm(length(lv), b[lv], s[lv])), NA) |>
    (\(x) { new <- unique(lv[is.na(x)]); nd <- setNames(rnorm(length(new), 0, sd_new), new); x[is.na(x)] <- nd[lv[is.na(x)]]; x })()
}
X_for <- function(f, d) {
  tt <- delete.response(terms(lme4::nobars(formula(f)))); tt <- delete.response(terms(reformulate(attr(tt, "term.labels"))))
  model.matrix(tt, d)
}
simulate_fates <- function(Mf, Gf, d, T, nsim, keep_site = TRUE) {
  Xm <- X_for(Mf, d); Xg <- X_for(Gf, d)
  bm <- MASS::mvrnorm(nsim, fixef(Mf)$cond, vcov(Mf)$cond); bg <- MASS::mvrnorm(nsim, fixef(Gf)$cond, vcov(Gf)$cond)
  sp_m <- re_draw(Mf, "species"); sp_g <- re_draw(Gf, "species")
  st_m <- re_draw(Mf, "site"); st_g <- re_draw(Gf, "site")
  site_lv <- if (keep_site) d$site else paste0("new_", d$site)
  ## residuals resampled from the fit's own (Student t fit, df ~2.5): fitted t draws produce rare extreme growth that
  ## exp() turns into implausible trees and that dominate mean basal area; resampling keeps the observed tails only
  ## The residuals are of g, each tree's mean annual growth over its whole ~21-23 year interval, so they are added
  ## unscaled (they were once divided by sqrt(T), which made trees ~4.6 times too alike)
  ## With a size-dependent scale the residuals are standardised by each fitting tree's scale and rescaled to the target tree's.
  res_z <- residuals(Gf) / scale_of(Gf, Gf$frame); sc_d <- scale_of(Gf, d)
  alive <- matrix(FALSE, nrow(d), nsim); dbh2 <- matrix(NA_real_, nrow(d), nsim)
  for (s in seq_len(nsim)) {
    eta <- as.vector(Xm %*% bm[s, ]) + sp_m(d$species) + st_m(site_lv)
    p_dead <- 1 - exp(-exp(eta) * T)
    al <- runif(nrow(d)) > p_dead
    gr <- as.vector(Xg %*% bg[s, ]) + sp_g(d$species) + st_g(site_lv) + sample(res_z, nrow(d), replace = TRUE) * sc_d
    alive[, s] <- al; dbh2[al, s] <- d$dbh[al] * exp(gr[al] * T)
  }
  list(alive = alive, dbh2 = dbh2)
}

## ---- leave-one-transect-out transfer check --------------------------------------------
bc <- function(a, b) { sp <- union(names(a), names(b)); a <- a[sp]; b <- b[sp]; a[is.na(a)] <- 0; b[is.na(b)] <- 0
  sum(abs(a - b)) / sum(a + b) }
loto <- do.call(rbind, lapply(names(code), function(t) {
  dtr <- tr[tr$transect != t, ]; dts <- tr[tr$transect == t, ]
  Mf <- glmmTMB(formula(M$fit), family = binomial(link = "cloglog"), data = dtr)
  Gf <- fit_g(formula(G$fit), dtr)
  sim <- simulate_fates(Mf, Gf, dts, unique(dts$interval), 300, keep_site = FALSE)
  ba1 <- tapply(ba(dts$dbh1), dts$species, sum)
  obs2 <- tapply(ifelse(dts$dead == 1, 0, ba(dts$dbh2)), dts$species, sum)
  pred_ba <- sapply(seq_len(ncol(sim$alive)), function(s) sum(ba(sim$dbh2[sim$alive[, s], s])))
  pred_sp <- rowMeans(sapply(seq_len(ncol(sim$alive)), function(s)
    tapply(ifelse(sim$alive[, s], ba(sim$dbh2[, s]), 0), dts$species, sum)))
  bc_pred <- sapply(seq_len(ncol(sim$alive)), function(s)
    bc(tapply(ifelse(sim$alive[, s], ba(sim$dbh2[, s]), 0), dts$species, sum), obs2))
  data.frame(left_out = code[[t]], trees = nrow(dts),
             mortality_obs = mean(dts$dead), mortality_pred = mean(1 - colMeans(sim$alive)),
             mortality_lo = quantile(1 - colMeans(sim$alive), .025), mortality_hi = quantile(1 - colMeans(sim$alive), .975),
             ba_change_obs = sum(obs2) / sum(ba1) - 1, ba_change_pred = mean(pred_ba) / sum(ba1) - 1,
             ba_change_lo = quantile(pred_ba, .025) / sum(ba1) - 1, ba_change_hi = quantile(pred_ba, .975) / sum(ba1) - 1,
             bc_t2_pred_mean = bc(pred_sp, obs2), bc_t2_pred_draw_median = median(bc_pred), bc_t2_nochange = bc(ba1, obs2),
             row.names = NULL)
}))
write.csv(loto, file.path("data", "full_resurvey_loto.csv"), row.names = FALSE)
cat("\nLeave-one-transect-out check (left-out transect treated as a new site):\n")
print(loto, digits = 3, row.names = FALSE)

## ---- project the 12 transects ---------------------------------------------------------
lt <- read.csv(file.path("data", "light_trees.csv"), stringsAsFactors = FALSE)
lt$tree_id <- sprintf("L_%s_%04d", lt$transect, ave(seq_len(nrow(lt)), lt$transect, FUN = seq_along))
lt <- lt[lt$live %in% c("True", "TRUE", TRUE), ]
lt$dmax <- sapply(strsplit(as.character(lt$dbh_cm), ";"), function(x) max(as.numeric(x)))
lt <- lt[lt$dmax >= 10, ]
lt$dbh <- 200 * sqrt(lt$ba_m2 / pi)                        # basal-area-equivalent diameter
lt$species <- lt$code; lt$site <- lt$transect
lt$hp <- th$hydroperiod[th$source == "light1996"][match(lt$tree_id, th$tree_id[th$source == "light1996"])]
lt$flood <- traits$flood[match(lt$species, traits$species)]
n0 <- nrow(lt); lt <- lt[!is.na(lt$hp) & !is.na(lt$flood), ]
cat(sprintf("\nLight 1996 trees projected: %d of %d live trees >= 10 cm (dropped: no elevation or no flood score)\n", nrow(lt), n0))
lt <- prep(lt)
sim <- simulate_fates(M$fit, G$fit, lt, T_proj, n_sim, keep_site = TRUE)   # MS, TK, LK keep their effects; others new
ba2 <- ifelse(sim$alive, ba(sim$dbh2), 0)
lx <- read.csv(file.path("data", "light_transects.csv"), stringsAsFactors = FALSE)
lx <- lx[lx$transect %in% lt$transect, ]; lx$rkm <- as.numeric(lx$rkm); lx <- lx[order(-lx$rkm), ]
q <- function(x) c(mean = mean(x), lo = unname(quantile(x, .025)), hi = unname(quantile(x, .975)))
is_sw <- lt$species %in% sw_species
cl <- clus$label[match(lt$species, clus$species)]; cl[is.na(cl)] <- "unclustered"
summ <- do.call(rbind, lapply(lx$transect, function(t) {
  i <- lt$transect == t; b1 <- ba(lt$dbh[i]); B2 <- ba2[i, , drop = FALSE]
  tot2 <- colSums(B2); mort <- 1 - colMeans(sim$alive[i, , drop = FALSE])
  sw2 <- colSums(B2[is_sw[i], , drop = FALSE]) / tot2
  out <- data.frame(transect = t, rkm = lx$rkm[lx$transect == t], reach = lx$reach[lx$transect == t],
                    resurveyed = t %in% code, stems_1996 = sum(i), ba_1996_m2 = sum(b1),
                    t(setNames(q(mort), paste0("stem_mortality_", c("mean", "lo", "hi")))),
                    t(setNames(q(tot2 / sum(b1) - 1), paste0("ba_change_", c("mean", "lo", "hi")))),
                    hydroperiod_median = median(lt$hp[i]),
                    swamp_share_1996 = sum(b1[is_sw[i]]) / sum(b1),
                    t(setNames(q(sw2), paste0("swamp_share_2017_", c("mean", "lo", "hi")))))
  for (k in c("Riverine", "Transition", "Tidal")) {
    out[[paste0(tolower(k), "_share_1996")]] <- sum(b1[cl[i] == k]) / sum(b1)
    out[[paste0(tolower(k), "_share_2017")]] <- mean(colSums(B2[cl[i] == k, , drop = FALSE]) / tot2)
  }
  out
}))
write.csv(summ, file.path("data", "full_resurvey_transects.csv"), row.names = FALSE)
sp_out <- do.call(rbind, lapply(lx$transect, function(t) {
  i <- lt$transect == t
  b1 <- tapply(ba(lt$dbh[i]), lt$species[i], sum)
  b2 <- apply(ba2[i, , drop = FALSE], 2, function(col) tapply(col, lt$species[i], sum))
  b2 <- matrix(b2, nrow = length(b1), dimnames = list(names(b1), NULL))
  data.frame(transect = t, species = names(b1), stems_1996 = as.vector(table(lt$species[i])[names(b1)]),
             ba_1996_m2 = as.vector(b1), ba_2017_mean = rowMeans(b2), ba_2017_lo = apply(b2, 1, quantile, .025),
             ba_2017_hi = apply(b2, 1, quantile, .975),
             p_survive_mean = as.vector(tapply(rowMeans(sim$alive[i, , drop = FALSE]), lt$species[i], mean)[names(b1)]),
             in_resurvey_models = names(b1) %in% tr$species, row.names = NULL)
}))
write.csv(sp_out, file.path("data", "full_resurvey_species.csv"), row.names = FALSE)
write.csv(mods, file.path("data", "full_resurvey_models.csv"), row.names = FALSE)

## observed resurvey at MS, TK, LK for comparison (our trees, from 140 m at MS)
obs <- do.call(rbind, lapply(names(code), function(t) { d <- tr[tr$transect == t, ]
  data.frame(transect = code[[t]], obs_stem_mortality = mean(d$dead),
             obs_ba_change = sum(ifelse(d$dead == 1, 0, ba(d$dbh2))) / sum(ba(d$dbh1)) - 1,
             obs_swamp_share_t1 = sum(ba(d$dbh1)[d$species %in% sw_species]) / sum(ba(d$dbh1)),
             obs_swamp_share_t2 = sum(ifelse(d$dead == 1, 0, ba(d$dbh2))[d$species %in% sw_species]) / sum(ifelse(d$dead == 1, 0, ba(d$dbh2)))) }))
cat("\nProjected 2017 (survivors only; 95% simulation interval):\n")
print(data.frame(transect = summ$transect, rkm = summ$rkm, stems = summ$stems_1996, hp = round(summ$hydroperiod_median, 2),
                 mort = sprintf("%.2f (%.2f-%.2f)", summ$stem_mortality_mean, summ$stem_mortality_lo, summ$stem_mortality_hi),
                 d_ba = sprintf("%+.2f (%+.2f to %+.2f)", summ$ba_change_mean, summ$ba_change_lo, summ$ba_change_hi),
                 swamp = sprintf("%.2f -> %.2f", summ$swamp_share_1996, summ$swamp_share_2017_mean),
                 tidal = sprintf("%.2f -> %.2f", summ$tidal_share_1996, summ$tidal_share_2017),
                 riverine = sprintf("%.2f -> %.2f", summ$riverine_share_1996, summ$riverine_share_2017)), row.names = FALSE)
cat("\nObserved at the resurveyed transects (survivors only):\n"); print(obs, digits = 3, row.names = FALSE)
cat("\nWrote data/full_resurvey_transects.csv, full_resurvey_species.csv, full_resurvey_models.csv, full_resurvey_loto.csv\n")
## ---- saved draws for R/diversity_partition.R (after every output above, so the random-number stream
## for those is unchanged): each Light tree's survival in every draw, and a counterfactual without the
## hydro-spatial term (every tree at the resurvey-mean hydroperiod, so hp and flood x hp drop out)
lt0 <- lt; lt0$hp_c <- 0
n_sim0 <- as.integer(Sys.getenv("CFF_N_SIM_NOHYDRO", "200"))
sim0 <- simulate_fates(M$fit, G$fit, lt0, T_proj, n_sim0, keep_site = TRUE)
saveRDS(list(trees = lt[, c("tree_id", "transect", "species", "hp", "dbh")], alive = sim$alive, alive_nohydro = sim0$alive,
             T = T_proj, mortality_formula = deparse(formula(M$fit))),
        file.path("cff_outputs", "full_resurvey_sim.rds"))
cat(sprintf("Saved %d survival draws (and %d without the hydroperiod term) to cff_outputs/full_resurvey_sim.rds\n", ncol(sim$alive), n_sim0))

