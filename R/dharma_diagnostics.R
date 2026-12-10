## DHARMa residual diagnostics for the glmmTMB models (simulation-based scaled residuals).
## Rscript R/dharma_diagnostics.R [out_dir = cff_outputs/dharma] [workflow_dir = cff_outputs/block_full]
## Run from the repository root after the full workflow, R/build_full_resurvey.R, R/species_demography.R and
## R/fia_range_figs.R (each saves its fitted models). CFF_DHARMA_NSIM: simulations for the residuals (default 1000);
## CFF_DHARMA_BOOT / CFF_DHARMA_BOOT_NSIM: parametric bootstrap datasets (default 100) and their simulations (250).
## CFF_DHARMA_STRUCTURE_ONLY=1 reruns only the structural checks (seconds; the residual tests take ~1.5 h).
## CFF_DHARMA_MODELS=<regex> diagnoses only the matching models and keeps the other models' rows in the outputs.
##
## For each model: uniformity (KS), dispersion and outliers on the tree-level residuals; for binomial (0/1) models,
## where dispersion cannot show at the tree level, the same tests on residuals summed by marker block and by species;
## residuals against each predictor (uniformity within its levels or fifths, Bonferroni; Levene); and Moran's I of
## block residuals along the line (inverse distance between block centres, zero weight between transects).
##
## CALIBRATION. DHARMa 0.4.6 simulates glmmTMB fits unconditionally (new random effects each draw). The residuals of
## trees sharing a species or block are then not independent, so KS and within-level tests reject far too often when
## the model is true (checked: 33-82% at p < 0.05 for the mortality models). Each test is therefore also calibrated by
## a parametric bootstrap: B datasets simulated from the fitted model, refitted and tested the same way;
## p_cal = (1 + #{bootstrap p <= observed p}) / (B + 1), with the observed p recomputed at the bootstrap's simulation
## count (p_raw_boot_nsim; 0/1 residuals are randomised, so it can differ from p_raw). Read p_cal; p_raw is nominal.
## Then structural checks the residuals point to, with the key estimate under each: for mortality a curved size effect
## (quadratic log DBH), a size effect differing by transect and a size slope by species (LRT); for growth,
## size-dependent variance (dispformula) and heavy tails (Student t), or for t fits the Gaussian and a size-dependent
## scale; for the recruitment counts, the other family. t fits are simulated by sim_y (glmmTMB 1.1.8 cannot).
suppressPackageStartupMessages({ library(glmmTMB); library(DHARMa) })
arg <- function(i, def) { a <- commandArgs(TRUE); if (length(a) >= i && nzchar(a[i])) a[i] else def }
out <- arg(1, "cff_outputs/dharma"); wf <- arg(2, "cff_outputs/block_full"); dir.create(out, FALSE, TRUE)
NSIM <- as.integer(Sys.getenv("CFF_DHARMA_NSIM", "1000")); B <- as.integer(Sys.getenv("CFF_DHARMA_BOOT", "100"))
NSIM_B <- as.integer(Sys.getenv("CFF_DHARMA_BOOT_NSIM", "250"))

## ---- the models and a block id for every row ----
blk <- read.csv("data/transect_blocks.csv"); blk$mid <- (blk$from_m + blk$to_m) / 2
geo <- read.csv("data/tree_geometry.csv"); trees <- read.csv("data/trees.csv", stringsAsFactors = FALSE)
W <- readRDS(file.path(wf, "cff_results.rds"))
seg_block <- function(s) { p <- do.call(rbind, strsplit(as.character(s), "_"))     # Stage 5: "Lower_003" -> LK_B03
  paste0(c(Upper = "MS", Middle = "TK", Lower = "LK")[p[, 1]], "_B", sprintf("%02d", as.integer(p[, 2]))) }
M <- list()
## Stage 5c recruitment is one model per tolerance x transect interaction (a list in m_rec)
S5 <- W[c("m_mort", "m_mort_hp", "m_grow", "m_grow_hp")]
if (inherits(W$m_rec, "glmmTMB")) S5$m_rec <- W$m_rec else for (v in names(W$m_rec)) S5[[paste0("m_rec_", sub("_c$", "", v))]] <- W$m_rec[[v]]
for (n in names(S5)) {
  m <- S5[[n]]; M[[paste0("stage5_", n)]] <- list(fit = m, src = paste0("Stage 5 (", basename(wf), ")"),
    block = if ("segment_id" %in% names(m$frame)) seg_block(m$frame$segment_id) else NULL,
    transect = as.character(m$frame$transect), species = as.character(m$frame$species)) }
## full-river resurvey models: rebuild the tree order of R/build_full_resurvey.R to recover blocks
fr <- readRDS("cff_outputs/full_resurvey_models.rds")
th <- read.csv("data/full_tree_hydro.csv"); th <- th[th$window == "between" & th$source == "resurvey", ]
tr <- trees[trees$status %in% c("survivor", "dead") & !as.logical(trees$multistem), ]
tr$hp <- th$hydroperiod[match(tr$tree_id, th$tree_id)]; tr <- tr[!is.na(tr$hp), ]
stopifnot(nrow(tr) == nrow(fr$mortality$frame), all((tr$status == "dead") == (fr$mortality$frame$dead == 1)))
trg <- tr[tr$status == "survivor", ]
M$full_resurvey_mortality <- list(fit = fr$mortality, src = "R/build_full_resurvey.R",
  block = geo$block_id[match(tr$tree_id, geo$tree_id)], transect = tr$transect, species = tr$species)
M$full_resurvey_growth <- list(fit = fr$growth, src = "R/build_full_resurvey.R",
  block = geo$block_id[match(trg$tree_id, geo$tree_id)], transect = trg$transect, species = trg$species)
for (f in c("cff_outputs/species_demog/demog_models.rds", "cff_outputs/fia/fia_models.rds")) {
  L <- readRDS(f); for (n in names(L)) { m <- L[[n]]
    M[[n]] <- list(fit = m, src = basename(f), block = as.character(m$frame$block),
                   transect = as.character(m$frame$transect), species = as.character(m$frame$species)) } }

## CFF_DHARMA_MODELS (a regular expression) diagnoses only the matching models; rows for the other
## models already in the output files are kept
SEL <- Sys.getenv("CFF_DHARMA_MODELS"); ALL_MODELS <- names(M)
if (nzchar(SEL)) { M <- M[grepl(SEL, names(M))]; if (!length(M)) stop("no model matches CFF_DHARMA_MODELS = ", SEL)
  cat("Diagnosing only:", paste(names(M), collapse = ", "), "\n") }
merge_old <- function(new, file) { if (!nzchar(SEL) || !file.exists(file)) return(new)
  old <- read.csv(file, stringsAsFactors = FALSE); old <- old[old$model %in% ALL_MODELS & !old$model %in% unique(new$model), , drop = FALSE]   # also drops models no longer fitted
  for (cc in setdiff(names(new), names(old))) old[[cc]] <- rep(NA, nrow(old))
  for (cc in setdiff(names(old), names(new))) new[[cc]] <- rep(NA, nrow(new))
  rbind(old[, names(new)], new) }

## DHARMa re-evaluates the model frame from the original data, which the saved fits do not carry: refit each
## model on its own stored frame (offset columns renamed) and check the log-likelihood is unchanged
## start values from a fitted model: Student t fits can falsely converge from the default start, so every
## refit of a t model starts from the fitted model's estimates; every refit keeps its dispformula
start_of <- function(m) { p <- m$fit$par; st <- list(beta = unname(fixef(m)$cond))
  if (length(fixef(m)$disp)) st$betad <- unname(fixef(m)$disp)
  if (length(getME(m, "theta"))) st$theta <- unname(getME(m, "theta"))
  if (any(names(p) == "psi")) st$psi <- unname(p[names(p) == "psi"])
  st }
## bootstrap refits start from the fitted estimates only for Student t fits (false convergence); other families
## start from the default, which converged more often for the recruitment counts (shade 88 vs 67 of 100 refits)
boot_start <- function(m) if (family(m)$family == "t") start_of(m) else NULL
refit_frame <- function(m) {
  d <- m$frame; f <- formula(m); oc <- grep("^offset\\(", names(d))
  for (k in seq_along(oc)) { on <- paste0("off_", k); tl <- names(d)[oc[k]]
    f <- as.formula(sub(tl, paste0("offset(", on, ")"), deparse1(f), fixed = TRUE)); names(d)[oc[k]] <- on }
  attr(d, "terms") <- NULL
  m2 <- glmmTMB(f, data = d, family = family(m), dispformula = m$modelInfo$allForm$dispformula,
                REML = isTRUE(m$modelInfo$REML), start = start_of(m))
  stopifnot(abs(m2$fit$objective - m$fit$objective) < 1e-4)
  list(fit = m2, data = d) }
## a fit without a positive-definite Hessian (logLik NA) has no valid likelihood: report it, do not diagnose it
skipped <- list()
for (nm in names(M)) {
  m <- M[[nm]]$fit
  if (!isTRUE(m$sdr$pdHess) || is.na(as.numeric(logLik(m)))) {
    cat("==", nm, ": not converged (Hessian not positive definite); not diagnosed\n")
    skipped[[nm]] <- data.frame(source = M[[nm]]$src, family = family(m)$family, n = nrow(m$frame), model = nm, level = "fit",
      test = "not converged: Hessian not positive definite, logLik NA", statistic = NA, p_raw = NA, p_raw_boot_nsim = NA, p_cal = NA, false_alarm = NA, n_boot = 0)
    M[[nm]] <- NULL } else { rf <- refit_frame(m); M[[nm]]$fit <- rf$fit; M[[nm]]$data <- rf$data } }

## ---- tests ----
row <- function(level, test, t) data.frame(level = level, test = test,
  statistic = { v <- suppressWarnings(as.numeric(t$statistic[1])); if (length(v)) signif(v, 4) else NA }, p = as.numeric(t$p.value)[1])
blk_xy <- function(ids) { b <- blk[match(ids, blk$block_id), ]; list(ok = !is.na(b$mid), x = b$mid, tr = b$transect) }
## Moran's I of block residuals: recalculateResiduals sorts groups; blocks with no position (solo_) are dropped
moran <- function(rr, ids) {
  g <- sort(unique(ids)); xy <- blk_xy(g); if (sum(xy$ok) < 6) return(NULL)
  rg <- recalculateResiduals(rr, group = ids, sel = ids %in% g[xy$ok])
  g2 <- sort(unique(ids[ids %in% g[xy$ok]])); xy <- blk_xy(g2)
  d <- as.matrix(dist(xy$x)); d[outer(xy$tr, xy$tr, "!=")] <- Inf
  testSpatialAutocorrelation(rg, distMat = d, plot = FALSE) }
## numeric predictors with > 5 values are binned into fifths (testQuantiles' qgam fits gave p = 0 on well-fitting models)
binz <- function(z) if (is.numeric(z) && length(unique(z)) > 5) cut(z, unique(quantile(z, 0:5 / 5)), include.lowest = TRUE) else factor(z)
preds_of <- function(fr) setdiff(names(fr), c(names(fr)[1], grep("^off_|species|segment_id|block|site", names(fr), value = TRUE)))
all_tests <- function(r, m, x) {
  fam <- family(m)$family; bin <- fam == "binomial"; fr <- x$data
  t <- list(row("tree", "uniformity (KS)", testUniformity(r, plot = FALSE)), row("tree", "dispersion", testDispersion(r, plot = FALSE)),
            row("tree", "outliers", testOutliers(r, type = if (bin) "bootstrap" else "binomial", plot = FALSE)))
  for (g in c("block", "species")) { ids <- x[[g]]; if (is.null(ids) || length(unique(ids)) < 5) next
    rg <- recalculateResiduals(r, group = ids)
    t <- c(t, list(row(g, "uniformity (KS)", testUniformity(rg, plot = FALSE)), row(g, "dispersion", testDispersion(rg, plot = FALSE)))) }
  if (!is.null(x$block)) { mo <- moran(r, x$block); if (!is.null(mo)) t <- c(t, list(row("block", "Moran's I along line", mo))) }
  for (v in preds_of(fr)) { z <- binz(fr[[v]]); lab <- if (nlevels(z) < length(unique(fr[[v]]))) paste0(v, " (fifths)") else v
    pdf(NULL); cc <- testCategorical(r, catPred = z, plot = TRUE); dev.off()   # 0.4.6 needs a device even with plot = FALSE
    t <- c(t, list(data.frame(level = "tree", test = paste0("uniformity within levels of ", lab, " (Bonferroni)"), statistic = NA,
                              p = min(1, min(cc$uniformity$p.value) * nlevels(z))),
                   data.frame(level = "tree", test = paste0("Levene across ", lab), statistic = NA, p = cc$homogeneity$`Pr(>F)`[1]))) }
  do.call(rbind, t) }
quiet <- function(e) suppressWarnings(suppressMessages(e))
## glmmTMB 1.1.8's simulate() does not support the Student t family: it silently returns the observed response.
## For t fits, simulate unconditionally as DHARMa 0.4.6 does for the other families: fixed effects, new draws of
## every (intercept-only) random effect, then scaled t residuals.
sim_y <- function(m, nsim) {
  if (family(m)$family != "t") return(simulate(m, nsim = nsim))
  bars <- vapply(lme4::findbars(formula(m)), deparse1, "")
  stopifnot(all(grepl("^1 \\| ", bars)))
  mu <- predict(m, re.form = NA); sg <- predict(m, type = "disp"); df <- unname(exp(m$fit$par[names(m$fit$par) == "psi"])); vc <- VarCorr(m)$cond   # family_params() fails with a dispformula (glmmTMB 1.1.8)
  as.data.frame(lapply(seq_len(nsim), function(k) { e <- mu
    for (g in names(vc)) { lv <- factor(m$frame[[g]]); e <- e + rnorm(nlevels(lv), 0, attr(vc[[g]], "stddev")[[1]])[as.integer(lv)] }
    e + sg * rt(length(mu), df) }), col.names = paste0("sim_", seq_len(nsim))) }
sim_res <- function(m, n, seed = NULL) {
  if (family(m)$family != "t") return(simulateResiduals(m, n = n, seed = seed, plot = FALSE))
  if (!is.null(seed)) set.seed(seed)
  createDHARMa(simulatedResponse = as.matrix(sim_y(m, n)), observedResponse = m$frame[[1]],
               fittedPredictedResponse = predict(m, type = "response"), integerResponse = FALSE) }
res_all <- list(); tab <- list(); boot_all <- list()
ONLY_STRUCT <- Sys.getenv("CFF_DHARMA_STRUCTURE_ONLY") == "1"
if (!ONLY_STRUCT) {
for (nm in names(M)) {
  x <- M[[nm]]; m <- x$fit; fam <- family(m)$family; fr <- x$data; preds <- preds_of(fr)
  cat("==", nm, "|", fam, "| n", nrow(fr), "\n")
  r <- sim_res(m, n = NSIM, seed = 20261209); res_all[[nm]] <- r
  obs <- quiet(all_tests(r, m, x))
  ## parametric bootstrap calibration (observed tests recomputed at the bootstrap's simulation count)
  obs_b <- quiet(all_tests(sim_res(m, n = NSIM_B, seed = 20261209), m, x))
  set.seed(20261209); ysim <- sim_y(m, nsim = B); y <- names(fr)[1]
  pb <- sapply(seq_len(B), function(b) { d2 <- fr; d2[[y]] <- ysim[[b]]
    m2 <- tryCatch(quiet(glmmTMB(formula(m), data = d2, family = family(m), dispformula = m$modelInfo$allForm$dispformula,
                                  REML = isTRUE(m$modelInfo$REML), start = boot_start(m))), error = function(e) NULL)   # keeps a size-dependent scale
    if (is.null(m2) || !isTRUE(m2$sdr$pdHess)) return(rep(NA_real_, nrow(obs_b)))
    tb <- quiet(all_tests(sim_res(m2, n = NSIM_B), m2, x)); tb$p[match(paste(obs_b$level, obs_b$test), paste(tb$level, tb$test))] })
  pb <- matrix(pb, nrow = nrow(obs_b)); boot_all[[nm]] <- pb; nb <- rowSums(!is.na(pb))
  if (max(nb) < 0.8 * B) warning(nm, ": only ", max(nb), " of ", B, " bootstrap refits converged; its calibration rests on those")
  p_cal <- (1 + rowSums(pb <= obs_b$p, na.rm = TRUE)) / (nb + 1)
  tab[[nm]] <- data.frame(source = x$src, family = fam, n = nrow(fr), model = nm, level = obs$level, test = obs$test,
                          statistic = obs$statistic, p_raw = signif(obs$p, 3), p_raw_boot_nsim = signif(obs_b$p, 3), p_cal = signif(p_cal, 3),
                          false_alarm = signif(rowMeans(pb < 0.05, na.rm = TRUE), 2), n_boot = nb)
  ## figure: QQ + residuals vs predicted, then residuals vs each predictor
  ragg::agg_png(file.path(out, paste0(nm, ".png")), width = 12, height = 5.2 + 3.6 * ceiling(length(preds) / 4), units = "in", res = 110)
  layout(rbind(c(1, 1, 2, 2), matrix(2 + seq_len(4 * ceiling(length(preds) / 4)), ncol = 4, byrow = TRUE)), heights = c(1.45, rep(1, ceiling(length(preds) / 4))))
  par(mar = c(4.2, 4.2, 3, 1)); quiet({ plotQQunif(r, main = paste(nm, "- QQ (uniform; nominal tests)")); plotResiduals(r, main = "Residuals vs predicted")
  for (v in preds) plotResiduals(r, form = binz(fr[[v]]), xlab = v, main = v) })
  for (k in seq_len(4 * ceiling(length(preds) / 4) - length(preds))) plot.new()
  dev.off()
}
tab <- merge_old(do.call(rbind, c(tab, skipped)), file.path(out, "dharma_tests.csv")); rownames(tab) <- NULL
write.csv(tab, file.path(out, "dharma_tests.csv"), row.names = FALSE)
cat("\nTests with calibrated p < 0.05 (", sum(tab$p_cal < 0.05, na.rm = TRUE), "of", sum(!is.na(tab$p_cal)), "; nominal:", sum(tab$p_raw < 0.05, na.rm = TRUE), "):\n")
print(tab[!is.na(tab$p_cal) & tab$p_cal < 0.05, c("model", "level", "test", "p_raw", "p_cal", "false_alarm")], row.names = FALSE)
f_rds <- file.path(out, "dharma.rds")
if (nzchar(SEL) && file.exists(f_rds)) { o <- readRDS(f_rds)
  res_all <- c(o$residuals[setdiff(names(o$residuals), names(res_all))], res_all)
  boot_all <- c(o$boot_p[setdiff(names(o$boot_p), names(boot_all))], boot_all) }
saveRDS(list(tests = tab, residuals = res_all, boot_p = boot_all), f_rds)
}

## ---- structural checks ----
## key estimate per model (the term the analysis reports)
key <- c(stage5_m_mort_hp = "flood_c:hp_c", stage5_m_grow_hp = "flood_c:hp_c", full_resurvey_mortality = "hp_c:fl_c",
         full_resurvey_growth = "hp_c", mort_edge = "edge_anyTRUE", mort_dist = "dlim", mort_fia_edge = "edgeTRUE", mort_fia_share = "lf",
         stage5_m_rec_shade = "shade_c:transectLower", stage5_m_rec_flood = "flood_c:transectLower", stage5_m_rec_sal = "sal_c:transectLower")
size_var <- function(fr) intersect(c("log_dbh_c", "ld_c", "ld"), names(fr))[1]
est <- function(m, k) { if (is.na(k)) return(c(NA, NA, NA)); s <- summary(m)$coefficients$cond
  if (!k %in% rownames(s)) return(c(NA, NA, NA)); unname(s[k, c(1, 2, 4)]) }
lrt <- function(a, b) pchisq(2 * (as.numeric(logLik(b)) - as.numeric(logLik(a))), attr(logLik(b), "df") - attr(logLik(a), "df"), lower.tail = FALSE)
chk <- list()
for (nm in names(M)) { m <- M[[nm]]$fit; fam <- family(m)$family; fr <- M[[nm]]$data; sv <- size_var(fr); k <- unname(key[nm]); f <- formula(m)
  alt <- list()
  if (fam == "binomial" && !is.na(sv)) {
    alt[["quadratic size"]] <- list(f = update(f, as.formula(paste0(". ~ . + I(", sv, "^2)"))), fam = family(m), disp = ~1)
    if ("transect" %in% names(fr) && !any(grepl(paste0(sv, ":transect|transect:", sv), attr(terms(f), "term.labels"))))
      alt[["size x transect"]] <- list(f = update(f, as.formula(paste0(". ~ . + ", sv, ":transect"))), fam = family(m), disp = ~1)
    if (any(grepl("1 \\| species", deparse1(f)))) alt[["size slope by species"]] <- list(f = update(f, as.formula(paste0(". ~ . - (1 | species) + (1 + ", sv, " | species)"))), fam = family(m), disp = ~1) }
  if (fam == "poisson") alt[["negative binomial"]] <- list(f = f, fam = nbinom2(), disp = ~1)
  if (fam == "nbinom2") alt[["Poisson"]] <- list(f = f, fam = poisson(), disp = ~1)
  if (fam == "t") {
    alt[["Gaussian"]] <- list(f = f, fam = gaussian(), disp = ~1)
    if (!is.na(sv)) alt[["Student t, scale ~ size"]] <- list(f = f, fam = t_family(), disp = as.formula(paste("~", sv)))
    tv <- intersect(c("transect", "site"), names(fr))[1]
    if (!is.na(sv) && !is.na(tv) && !grepl(tv, deparse1(m$modelInfo$allForm$dispformula)))
      alt[["Student t, scale ~ size + transect"]] <- list(f = f, fam = t_family(), disp = as.formula(paste("~", sv, "+", tv))) }
  if (fam == "gaussian") {
    if (!is.na(sv)) alt[["variance ~ size"]] <- list(f = f, fam = gaussian(), disp = as.formula(paste("~", sv)))
    alt[["Student t"]] <- list(f = f, fam = t_family(), disp = ~1) }
  b0 <- est(m, k)
  chk[[nm]] <- data.frame(model = nm, variant = "as fitted", key = ifelse(is.na(k), "", k), estimate = b0[1], se = b0[2], p = b0[3],
                          dAIC = 0, p_vs_fitted = NA)
  for (a in names(alt)) { ma <- tryCatch(quiet(glmmTMB(alt[[a]]$f, data = fr, family = alt[[a]]$fam, dispformula = alt[[a]]$disp)), error = function(e) NULL)
    if (is.null(ma) || !isTRUE(ma$sdr$pdHess)) next; ba <- est(ma, k)
    chk[[paste(nm, a)]] <- data.frame(model = nm, variant = a, key = ifelse(is.na(k), "", k), estimate = ba[1], se = ba[2], p = ba[3],
      dAIC = AIC(ma) - AIC(m), p_vs_fitted = if (a %in% c("Student t", "Gaussian")) NA else lrt(m, ma)) } }
## grow_pop has no single key term: its species / transect likelihood-ratio tests under the other error family
if ("grow_pop" %in% names(M)) { g0 <- M$grow_pop$fit; fr <- M$grow_pop$data
  alt_fam <- if (family(g0)$family == "t") gaussian() else t_family()
  ft <- function(f) quiet(glmmTMB(f, data = fr, family = alt_fam))
  t0 <- ft(g ~ species + transect + (1 | block)); tT <- ft(g ~ transect + (1 | block)); tS <- ft(g ~ species + (1 | block))
  chk[["grow_pop t lrt"]] <- data.frame(model = "grow_pop", variant = paste0(if (alt_fam$family == "t") "Student t" else "Gaussian",
    ": LRT species | transect; transect | species"), key = "",
    estimate = NA, se = NA, p = NA, dAIC = AIC(t0) - AIC(g0), p_vs_fitted = NA,
    lrt_species = lrt(tT, t0), lrt_transect = lrt(tS, t0)) }
chk <- do.call(rbind, lapply(chk, function(d) { for (cc in c("lrt_species", "lrt_transect")) if (!cc %in% names(d)) d[[cc]] <- NA; d }))
rownames(chk) <- NULL; num <- sapply(chk, is.numeric); chk[num] <- lapply(chk[num], signif, 3)
chk <- merge_old(chk, file.path(out, "dharma_structure_checks.csv"))
write.csv(chk, file.path(out, "dharma_structure_checks.csv"), row.names = FALSE)
cat("\nStructural checks\n"); print(chk, row.names = FALSE)
