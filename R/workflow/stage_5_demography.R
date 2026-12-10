## Stage 5: demographic filtering (A2, B1)
## Sourced in order by R/cff_tolerance_filter_workflow.R; uses objects from the earlier files.

## =============================================================================
## STAGE 5. DEMOGRAPHIC FILTERING  (core test of claims A2 and B1)
## -----------------------------------------------------------------------------
## Filtering is demographic: species survive, grow and recruit differently
## according to their tolerances, and differently at each position. The
## tolerance x transect interactions are the filter selectivities along the
## continuum, estimated with replication from individual trees.
## =============================================================================
add_crowding <- function(tr, r, edge = CROWD_EDGE) {
  ## Summed t1 basal area of neighbours within r metres. Trees sit at their
  ## distance along the line, laterally at +/-2.5 m by side (the survey records
  ## side, not offset). This term absorbs autogenic self-thinning, so that
  ## post-logging stand development is not credited to the tolerance terms.
  ## Side is not recorded on every transect; where it is missing, trees are
  ## placed on the centre line (along-line distance only).
  ## Edge correction (edge = "area", default; CFF_CROWD_EDGE=none switches it
  ## off): only trees inside the sampled belt were recorded, so a tree near an
  ## end of the sampled stretch, or where the belt is narrow or one-sided, has
  ## part of its neighbourhood unsampled. The summed basal area is divided by
  ## the share of the r-disc that lies inside the sampled belt (area-based
  ## correction; Haase 1995), from a 0.25 m point grid. Real data use the belt
  ## table in R/geometry_defs.R (stretches, widths, both sides or west only,
  ## sampled start); simulated data a belt of belt_width_m centred on the line.
  tr$y <- ifelse(is.na(tr$side), 0, ifelse(tr$side == "E", 2.5, -2.5))
  tr$crowd_ba <- tr$crowd_ba_raw <- tr$crowd_frac <- NA_real_
  g <- seq(-r + 0.125, r - 0.125, by = 0.25); D <- expand.grid(dx = g, dy = g); D <- D[D$dx^2 + D$dy^2 <= r^2, ]
  inside <- function(t, x, y) {
    if (exists("belt") && !SIMULATE) {
      k <- belt[belt$transect == t, ]; x0 <- geom$sampled_from_m[geom$transect == t]
      j <- findInterval(x, c(k$from_m, max(k$to_m)), rightmost.closed = TRUE)
      ok <- j >= 1 & j <= nrow(k) & x >= x0
      jj <- pmax(1, pmin(nrow(k), j)); w <- k$width_m[jj]
      lo <- ifelse(k$sides[jj] == "both", -w / 2, -w); hi <- ifelse(k$sides[jj] == "both", w / 2, 0)
      ok & y >= lo & y <= hi
    } else {
      L <- transects$length_m[transects$transect == t]; w <- transects$belt_width_m[transects$transect == t]
      x >= 0 & x <= L & abs(y) <= w / 2
    }
  }
  for (t in lev) {
    i <- which(tr$transect == t & tr$status %in% c("survivor", "dead") & !is.na(tr$dist_m))
    if (length(i) < 2) next
    W <- as.matrix(dist(cbind(tr$dist_m[i], tr$y[i]))) <= r
    diag(W) <- FALSE
    raw <- as.vector(W %*% tr$ba1[i])
    fr <- if (edge == "area") vapply(i, function(m)
      mean(inside(t, tr$dist_m[m] + D$dx, tr$y[m] + D$dy)), 0) else rep(1, length(i))
    tr$crowd_ba_raw[i] <- raw; tr$crowd_frac[i] <- fr
    tr$crowd_ba[i] <- raw / pmax(fr, 0.05)
  }
  tr
}

centre_traits <- function(d, traits_tab, pool) {
  pm <- colMeans(traits_tab[match(pool, traits_tab$species), c("shade", "flood", "salinity")])
  d <- left_join(d, traits_tab[, c("species", "shade", "flood", "salinity")], by = "species")
  d$shade_c <- d$shade - pm["shade"]
  d$flood_c <- d$flood - pm["flood"]
  d$sal_c   <- d$salinity - pm["salinity"]
  d
}

make_mort_data <- function(tr, traits_tab, pool) {
  d <- tr |> filter(status %in% c("survivor", "dead"), !is.na(segment_id), !is.na(crowd_ba)) |>
    mutate(dead = as.integer(status == "dead"))
  d <- centre_traits(d, traits_tab, pool)
  d$log_dbh_c <- log(d$dbh1) - mean(log(d$dbh1))
  d$crowd_s   <- as.numeric(scale(d$crowd_ba))
  d
}

## Annual mortality hazard: a complementary log-log link with offset
## log(interval) gives coefficients on the log annual-hazard scale, so
## transects with different survey intervals are comparable.
## Negative tolerance slope = tolerant species die less = that filter is acting.
## The size effect differs among transects (DHARMa: misfit within size fifths; size x transect
## LRT p 0.004), so log DBH enters with its own slope per transect.
f_mort <- dead ~ (shade_c + flood_c + sal_c) * transect + log_dbh_c * transect + crowd_s +
  offset(log(interval_yr)) + (1 | species) + (1 | segment_id)

fit_mort <- function(d) glmmTMB(f_mort, family = binomial(link = "cloglog"), data = d)

filter_slopes <- function(m, vars = c("shade_c", "flood_c", "sal_c")) {
  ## Slope of each tolerance at each transect (emtrends), plus the
  ## coast-minus-upstream contrast, which is the Panel B prediction.
  do.call(rbind, lapply(vars, function(v) {
    et <- emtrends(m, ~ transect, var = v, nesting = NULL)  # offset covariate would otherwise be read as nesting
    s  <- as.data.frame(summary(et, infer = TRUE))
    k  <- nrow(s); cvec <- c(-1, rep(0, k - 2), 1)
    cn <- as.data.frame(summary(contrast(et, list(coast_minus_upstream = cvec)), infer = TRUE))
    std <- function(x, lab) data.frame(term = lab, trait = v,
      slope = x[[grep("trend|estimate", names(x))[1]]], SE = x$SE,
      lo95 = x[[grep("LCL|lower", names(x))[1]]], hi95 = x[[grep("UCL|upper", names(x))[1]]],
      p = x$p.value)
    rbind(std(s, as.character(s$transect)), std(cn, "coast_minus_upstream"))
  }))
}

tr_main <- add_crowding(tr_main, crowd_radius_m)
if (CROWD_EDGE == "area") {
  cf <- tr_main[!is.na(tr_main$crowd_frac), ]
  results$crowd_edge <- do.call(rbind, lapply(lev, function(t) { x <- cf[cf$transect == t, ]
    data.frame(transect = t, trees = nrow(x), frac_median = median(x$crowd_frac), frac_min = min(x$crowd_frac),
               share_below_0.5 = mean(x$crowd_frac < 0.5), r_raw_corrected = cor(x$crowd_ba_raw, x$crowd_ba)) }))
  cat("\n[Stage 5] Crowding edge correction: sampled share of each tree's", crowd_radius_m, "m neighbourhood\n")
  print(results$crowd_edge, digits = 3, row.names = FALSE)
}
dm <- make_mort_data(tr_main, dat$traits, pool)
m_mort <- fit_mort(dm)
mort_slopes <- filter_slopes(m_mort)
results$m_mort <- m_mort; results$mort_slopes <- mort_slopes
cat("\n[Stage 5a] Mortality: log annual-hazard slope per tolerance unit, by transect.\n",
    "         Prediction: sal_c slope most negative at the coast (contrast < 0).\n")
print(mort_slopes, digits = 3, row.names = FALSE)
## Residual checks (simulation-based, DHARMa) when the package is installed:
## uniformity, dispersion, and spatial autocorrelation of segment residuals.
## DHARMa draws random numbers: restore the state afterwards so later stages do not depend on whether it is installed
if (requireNamespace("DHARMa", quietly = TRUE)) {
  rng_before_dharma <- .Random.seed
  res_m <- DHARMa::simulateResiduals(m_mort, n = if (QUICK) 100 else 500)
  png(file.path(out_dir, "diag_mortality_dharma.png"), width = 1400, height = 700, res = 150)
  plot(res_m); dev.off()
  results$diag_mort <- c(uniformity_p = DHARMa::testUniformity(res_m, plot = FALSE)$p.value,
                         dispersion_p = DHARMa::testDispersion(res_m, plot = FALSE)$p.value)
  cat("[Stage 5a] DHARMa residual tests (nominal p; see R/dharma_diagnostics.R for calibrated tests):\n")
  print(round(results$diag_mort, 3))
  assign(".Random.seed", rng_before_dharma, envir = globalenv())
} else cat("[Stage 5a] DHARMa not installed; residual diagnostics skipped.\n")

## 5b. Growth of survivors: annualised relative growth rate.
dg <- dm |> filter(dead == 0) |>
  left_join(tr_main |> select(tree_id, dbh2_g = dbh2), by = "tree_id") |>
  mutate(rgr = log(dbh2_g / dbh1) / interval_yr) |> filter(is.finite(rgr))
## Student t errors: growth residuals are heavy-tailed (DHARMa; t fits better by ~70-120 AIC units).
## glmmTMB 1.1.8's simulate() does not support the t family (it returns the data); see R/dharma_diagnostics.R.
## Size-dependent scale (GROW_DISP = "auto" or "size"; CFF_GROW_DISP=const): the
## residual spread falls with tree size (DHARMa: misfit within size fifths), so the
## t scale is log-linear in log DBH (dispformula ~ log_dbh_c). It is fitted from the
## constant-scale fit's estimates; from the default start the hydroperiod model
## does not converge. If the size-scale fit fails, the constant-scale fit is kept.
## A transect term in the scale (~ log_dbh_c + transect) is also fitted and logged (dAIC_transect_vs_size);
## "auto" (default) keeps it only where it gains > 2 AIC, "transect" always, "size" never.
grow_disp_log <- list()
fit_ok <- function(m) !is.null(m) && isTRUE(m$sdr$pdHess) && m$fit$convergence == 0
fit_grow <- function(f, d, lab) {
  ## constant-scale t fit: from the default start, from log df = 1 (df ~2.7, near the fitted ~2.3; from
  ## the default start the fit can falsely converge at a far worse likelihood), and from a Gaussian fit's
  ## estimates; the converged fit with the higher likelihood is kept
  mg <- glmmTMB(f, family = gaussian(), data = d)
  tf <- function(st) tryCatch(suppressWarnings(glmmTMB(f, family = t_family(), data = d, start = st)), error = function(e) NULL)
  c0 <- list(tf(NULL), tf(list(psi = 1)),
             tf(list(beta = fixef(mg)$cond, theta = getME(mg, "theta"), betad = unname(fixef(mg)$disp), psi = 1)))
  c0 <- Filter(fit_ok, c0)
  ## no converged t fit: with Gaussian residuals (e.g. the simulated data) the t df runs to infinity and
  ## the Hessian is not positive definite, so the Gaussian fit is the right one; it is logged, not silent
  if (!length(c0)) {
    if (!fit_ok(mg)) stop("Stage 5: neither a Student t nor a Gaussian growth fit converged for ", lab)
    cat("[Stage 5] no Student t growth fit converged for", lab, "(df at the Gaussian limit?); Gaussian errors kept\n")
    grow_disp_log[[lab]] <<- data.frame(model = lab, converged = FALSE, dAIC_size_vs_const = NA,
                                        scale_log_dbh = NA, scale_log_dbh_se = NA, used = "gaussian")
    return(mg)
  }
  m0 <- c0[[which.min(sapply(c0, function(m) m$fit$objective))]]
  if (GROW_DISP == "const") return(m0)
  st <- list(beta = fixef(m0)$cond, theta = getME(m0, "theta"),
             psi = m0$fit$par[names(m0$fit$par) == "psi"], betad = c(unname(fixef(m0)$disp), 0))
  m1 <- tryCatch(suppressWarnings(glmmTMB(f, dispformula = ~ log_dbh_c, family = t_family(), data = d, start = st)),
                 error = function(e) NULL)
  ok <- fit_ok(m1)
  cd <- if (ok) summary(m1)$coefficients$disp else NULL
  ## transect term in the scale (DHARMa: residual variance differs among transects). Tried from the size fit's
  ## estimates and from the default start; kept with "transect", or with "auto" where it gains > 2 AIC
  m2 <- NULL
  if (ok) {
    st2 <- list(beta = fixef(m1)$cond, theta = getME(m1, "theta"), psi = m1$fit$par[names(m1$fit$par) == "psi"],
                betad = c(unname(fixef(m1)$disp), rep(0, nlevels(d$transect) - 1)))
    c2 <- Filter(fit_ok, list(
      tryCatch(suppressWarnings(glmmTMB(f, dispformula = ~ log_dbh_c + transect, family = t_family(), data = d, start = st2)), error = function(e) NULL),
      tryCatch(suppressWarnings(glmmTMB(f, dispformula = ~ log_dbh_c + transect, family = t_family(), data = d)), error = function(e) NULL)))
    if (length(c2)) m2 <- c2[[which.min(sapply(c2, function(m) m$fit$objective))]]
  }
  dA2 <- if (!is.null(m2)) AIC(m2) - AIC(m1) else NA
  use2 <- !is.null(m2) && (GROW_DISP == "transect" || (GROW_DISP == "auto" && dA2 < -2))
  if (GROW_DISP == "transect" && is.null(m2)) cat("[Stage 5] transect term in the t scale did not converge for", lab, "; size scale kept\n")
  sc_tr <- if (!is.null(m2)) { b <- summary(m2)$coefficients$disp; b[grepl("^transect", rownames(b)), 1] } else NULL
  grow_disp_log[[lab]] <<- data.frame(model = lab, converged = ok, dAIC_size_vs_const = if (ok) AIC(m1) - AIC(m0) else NA,
    scale_log_dbh = if (ok) cd["log_dbh_c", 1] else NA, scale_log_dbh_se = if (ok) cd["log_dbh_c", 2] else NA,
    dAIC_transect_vs_size = dA2,
    scale_transect = if (length(sc_tr)) paste(sprintf("%s %+.3f", sub("^transect", "", names(sc_tr)), sc_tr), collapse = "; ") else NA,
    used = if (use2) "size+transect" else if (ok) "size" else "const")
  if (!ok) cat("[Stage 5] size-dependent t scale did not converge for", lab, "; constant scale kept\n")
  if (use2) m2 else if (ok) m1 else m0
}
m_grow <- fit_grow(rgr ~ (shade_c + flood_c + sal_c) * transect + log_dbh_c + crowd_s +
                    (1 | species) + (1 | segment_id), dg, "growth")
grow_slopes <- filter_slopes(m_grow)
results$m_grow <- m_grow; results$grow_slopes <- grow_slopes
cat("\n[Stage 5b] Growth: RGR slope per tolerance unit (positive = tolerant species grow faster):\n")
print(grow_slopes, digits = 3, row.names = FALSE)

## 5d. Block flooding as the flood driver (blocks only). Hydroperiod varies
##     between blocks WITHIN each transect, so with transect as a fixed effect
##     the flood filter is estimated from within-transect contrasts, which the
##     transect-level design cannot give. Driver: growing-season hydroperiod of
##     the tree's block over the between-survey window (Lower at high tide,
##     data/block_hydro_summary.csv). Prediction: flood x hydroperiod < 0
##     (flood-tolerant species die less where blocks are wetter), and for
##     growth > 0. Upper's low blocks sit near the water table, so their
##     hydroperiods are uncertain (CLAUDE.md, Upper caveat).
if (UNIT == "block") {
  hp_mean <- mean(dm$block_hp_gs, na.rm = TRUE)
  dm$hp_c <- dm$block_hp_gs - hp_mean
  f_mort_hp <- dead ~ transect + (shade_c + sal_c) * transect + flood_c * hp_c + log_dbh_c * transect + crowd_s +
    offset(log(interval_yr)) + (1 | species) + (1 | segment_id)
  m_mort_hp <- glmmTMB(f_mort_hp, family = binomial(link = "cloglog"), data = dm[!is.na(dm$hp_c), ])
  dg$hp_c <- dg$block_hp_gs - hp_mean
  m_grow_hp <- fit_grow(rgr ~ transect + (shade_c + sal_c) * transect + flood_c * hp_c + log_dbh_c + crowd_s +
                         (1 | species) + (1 | segment_id), dg[!is.na(dg$hp_c), ], "growth_hp")
  hp_terms <- function(m, what) {
    cf <- summary(m)$coefficients$cond
    k <- c("hp_c", "flood_c", "flood_c:hp_c")
    data.frame(model = what, term = k, estimate = cf[k, 1], SE = cf[k, 2], p = cf[k, 4],
               aic_vs_main = AIC(m) - AIC(if (what == "mortality") m_mort else m_grow))
  }
  hp_tab <- rbind(hp_terms(m_mort_hp, "mortality"), hp_terms(m_grow_hp, "growth"))
  ## The AIC difference is only indicative: the main models also carry
  ## flood x transect, and the hp models are fitted on the same trees.
  hp_rng <- tapply(dm$block_hp_gs, dm$transect, function(x) paste(round(range(x, na.rm = TRUE), 2), collapse = "-"))
  results$m_mort_hp <- m_mort_hp; results$m_grow_hp <- m_grow_hp; results$block_flood <- hp_tab
  cat("\n[Stage 5d] Block hydroperiod (growing season, between surveys) as the flood driver.\n",
      "         Range by transect:", paste(names(hp_rng), hp_rng, collapse = "; "), "\n",
      "         Prediction: flood_c:hp_c < 0 for mortality, > 0 for growth.\n")
  print(hp_tab, digits = 3, row.names = FALSE)
}
if (length(grow_disp_log)) {
  results$grow_scale <- do.call(rbind, grow_disp_log)
  cat("\n[Stage 5b/5d] Growth t scale ~ log DBH (log scale per unit log DBH; negative = larger trees vary less):\n")
  print(results$grow_scale, digits = 3, row.names = FALSE)
}

## 5c. Ingrowth (recruits). Counts of recruits per species per segment, for
##     species present in that transect at t1 (the manuscript reports recruits
##     from extant species only). Offset: area x years. Local t1 basal area of
##     the species stands in for seed source.
##     A transect with zero recruits (Upper, in the real data) cannot inform
##     trait x transect terms (complete separation), so it is dropped here and
##     reported descriptively. With ~60 recruits in total, treat these
##     estimates as weak evidence.
make_rec_data <- function(tr, traits_tab, pool) {
  ## If any recruit lacks a position, the unit is the whole transect (area =
  ## length x belt width) and the segment random effect is dropped.
  if (any(tr$status == "recruit" & is.na(tr$segment_id))) {
    tr$segment_id <- as.character(tr$transect)
    tr$seg_area_ha <- tr$length_m * tr$belt_width_m / 1e4
  }
  pres <- tr |> filter(status %in% c("survivor", "dead")) |> distinct(transect, species)
  segs <- tr |> distinct(transect, segment_id, seg_area_ha, interval_yr)
  grid <- inner_join(segs, pres, by = "transect", relationship = "many-to-many")
  recs <- tr |> filter(status == "recruit") |> count(segment_id, species, name = "recruits")
  ba_l <- tr |> filter(status %in% c("survivor", "dead")) |>
    group_by(segment_id, species) |> summarise(ba1_local = sum(ba1), .groups = "drop")
  grid <- grid |> left_join(recs, by = c("segment_id", "species")) |>
    left_join(ba_l, by = c("segment_id", "species")) |>
    mutate(recruits = coalesce(recruits, 0L), ba1_local = coalesce(ba1_local, 0),
           seed_src = log1p(ba1_local / seg_area_ha))
  centre_traits(grid, traits_tab, pool)
}
dr <- make_rec_data(tr_main, dat$traits, pool)
rec_by_tr <- tapply(dr$recruits, dr$transect, sum)
cat("\n[Stage 5c] Recruits per transect:\n"); print(rec_by_tr)
keep_tr <- names(rec_by_tr)[rec_by_tr > 0]
if (length(keep_tr) >= 2) {
  dr2 <- droplevels(dr[dr$transect %in% keep_tr, ])
  rec_by_transect_only <- all(dr2$segment_id == as.character(dr2$transect))
  # The full model (all three tolerances x transect) is not identifiable with
  # ~60 recruits on ~23 species x transect rows: at Lower all recruits are in a
  # few species, so the interactions separate and the Hessian is not positive
  # definite. Fit one tolerance x transect interaction at a time, with all
  # three main effects adjusted; negative binomial unless it reaches the
  # Poisson limit, fails to converge, or Poisson fits better by AIC.
  if (rec_by_transect_only)
    cat("[Stage 5c] Recruit positions unknown: species x transect counts, no segment effect.\n")
  re_rec <- if (rec_by_transect_only) "(1 | species)" else "(1 | species) + (1 | segment_id)"
  fit_rec <- function(v) {
    f <- as.formula(paste("recruits ~ shade_c + flood_c + sal_c + transect +", v,
                          ": transect + seed_src + offset(log(seg_area_ha * interval_yr)) +", re_rec))
    fit1 <- function(fam) tryCatch(suppressWarnings(glmmTMB(f, family = fam, data = dr2)),
                                   error = function(e) NULL)
    ok <- function(m) !is.null(m) && isTRUE(m$sdr$pdHess) && is.finite(AIC(m))
    m_nb <- fit1(nbinom2); m_po <- fit1(poisson)
    nb_theta <- if (ok(m_nb)) sigma(m_nb) else NA
    use_nb <- ok(m_nb) && nb_theta < 1e4 && (!ok(m_po) || AIC(m_nb) <= AIC(m_po))
    m <- if (use_nb) m_nb else m_po
    if (is.null(m)) return(NULL)
    b <- fixef(m)$cond
    list(model = m, family = if (use_nb) "nbinom2" else "poisson",
         aic_nb = if (ok(m_nb)) AIC(m_nb) else NA, aic_pois = if (ok(m_po)) AIC(m_po) else NA,
         nb_theta = nb_theta, max_abs_b = max(abs(b)), converged = ok(m))
  }
  rec_fits <- list(); rec_slopes <- NULL
  for (v in c("shade_c", "flood_c", "sal_c")) {
    r <- fit_rec(v)
    if (is.null(r)) { cat("[Stage 5c]", v, "recruitment model failed to fit.\n"); next }
    s <- filter_slopes(r$model, vars = v)
    s$family <- r$family; s$converged <- r$converged; s$max_abs_b <- r$max_abs_b
    s$aic_nb <- r$aic_nb; s$aic_pois <- r$aic_pois
    if (r$max_abs_b > 10)
      cat("[Stage 5c] Warning:", v, "model has |coefficient| > 10 (", round(r$max_abs_b, 1),
          "): likely separation; treat its slopes as unreliable.\n")
    rec_fits[[v]] <- r$model; rec_slopes <- rbind(rec_slopes, s)
  }
  results$m_rec <- rec_fits; results$rec_slopes <- rec_slopes
  cat("[Stage 5c] Recruitment: log-rate slope per tolerance unit, one tolerance x transect",
      "interaction per model (transects with recruits only):\n")
  print(rec_slopes, digits = 3, row.names = FALSE)
} else cat("[Stage 5c] Fewer than two transects with recruits; recruitment reported descriptively only.\n")
