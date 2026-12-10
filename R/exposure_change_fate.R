## Does a block's change in exposure between the surveys predict which trees died?
## Run from the repository root after the full workflow and R/build_block_hydro.R, R/build_hydro_events.R:
##   Rscript R/exposure_change_fate.R [workflow_dir = cff_outputs/block_full] [out_dir = cff_outputs/exposure_change]
## CFF_N_PERM (default 199): circular shifts of the block covariates along each line.
##
## Exposure per marker block (block hydrology; Lower at high tide), each as a change from the pre-t1 window (1990-95)
## to the pre-t2 window (6 years before the resurvey; Middle 2013-18), plus the surge:
##   d_hp   growing-season hydroperiod, pre-t2 minus pre-t1
##   d_dry  longest dry run, log ratio pre-t2 / pre-t1 (days + 1)
##   d_wet  longest flooded run, log ratio
##   surge  water depth over the block on 2016-09-02 (Hurricane Hermine; at Upper a river level, not a surge)
## Tree fate is the workflow's Stage 5d mortality frame (928 stems, 43 blocks). Base model: cloglog with offset log
## interval, transect fixed with a log DBH slope per transect, between-survey hydroperiod and flood x hydroperiod,
## random species, species x transect and block. Each covariate (standardised over blocks) is added alone, then with
## its interaction with the flood score. Tests: likelihood ratio, and a null that shifts each transect's block values
## circularly along its line (keeps the along-line autocorrelation, breaks the link to the trees). Then: does exposure
## absorb the site shift? Transect given species, with and without all four covariates.
## Salinity cannot enter at block level: the groundwater records are one per transect (two wells at Upper and Lower,
## none at Middle), so a salinity change would be the transect term itself.
suppressPackageStartupMessages({ library(glmmTMB); library(ggplot2); library(patchwork); library(parallel) })
source(file.path("R", "palette.R"))
arg <- function(i, def) { a <- commandArgs(TRUE); if (length(a) >= i && nzchar(a[i])) a[i] else def }
wdir <- arg(1, "cff_outputs/block_full"); out <- arg(2, "cff_outputs/exposure_change")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
NP <- as.integer(Sys.getenv("CFF_N_PERM", "199")); set.seed(20261211)
NC <- max(1L, min(4L, detectCores() - 0L))
lev <- c("Upper", "Middle", "Lower"); t2 <- c(Upper = 2017, Middle = 2019, Lower = 2017)

## ---- block exposure ----
bs <- read.csv("data/block_hydro_summary.csv", stringsAsFactors = FALSE)
bs <- bs[bs$period == "between_surveys", ]
bs <- bs[order(match(bs$transect, lev), bs$from_m), ]
bs$k <- ave(bs$from_m, bs$transect, FUN = seq_along)
bs$segment_id <- sprintf("%s_%03d", bs$transect, bs$k)
an <- read.csv("data/block_hydro_annual.csv", stringsAsFactors = FALSE)
win_mean <- function(tr, b, y) mean(an$hydroperiod_gs[an$block_id == b & an$year %in% y])
bs$hp_pre1 <- mapply(function(tr, b) win_mean(tr, b, 1990:1995), bs$transect, bs$block_id)
bs$hp_pre2 <- mapply(function(tr, b) win_mean(tr, b, (min(t2[tr], 2019) - 6):(min(t2[tr], 2019) - 1)), bs$transect, bs$block_id)
ev <- read.csv("data/block_hydro_events.csv", stringsAsFactors = FALSE)
gv <- function(w, col) ev[[col]][ev$window == w][match(bs$block_id, ev$block_id[ev$window == w])]
bs$dry1 <- gv("pre_t1", "longest_dry_run_d"); bs$dry2 <- gv("pre_t2", "longest_dry_run_d")
bs$wet1 <- gv("pre_t1", "longest_flooded_run_d"); bs$wet2 <- gv("pre_t2", "longest_flooded_run_d")
dd <- read.csv("data/block_hydro_daily.csv", stringsAsFactors = FALSE)
dd <- dd[dd$date == "2016-09-02", ]
dd$dep <- ifelse(dd$transect == "Lower" & !is.na(dd$depth_hi_cm), dd$depth_hi_cm, dd$depth_cm)
bs$surge <- dd$dep[match(bs$block_id, dd$block_id)]
bs$d_hp <- bs$hp_pre2 - bs$hp_pre1
bs$d_dry <- log((bs$dry2 + 1) / (bs$dry1 + 1)); bs$d_wet <- log((bs$wet2 + 1) / (bs$wet1 + 1))
XV <- c("d_hp", "d_dry", "d_wet", "surge")
stopifnot(!anyNA(bs[, c(XV, "hydroperiod_gs")]))

## ---- tree frame (Stage 5d) and check of the block mapping ----
res <- readRDS(file.path(wdir, "cff_results.rds"))
f0 <- res$m_mort_hp$frame
names(f0)[names(f0) == "offset(log(interval_yr))"] <- "lT"
dm <- data.frame(dead = f0$dead, transect = factor(f0$transect, lev), species = factor(f0$species),
                 segment_id = as.character(f0$segment_id), ld = f0$log_dbh_c, hp = f0$hp_c, flood = f0$flood_c, lT = f0$lT)
stopifnot(all(dm$segment_id %in% bs$segment_id))
chk <- tapply(dm$hp, dm$segment_id, `[`, 1) - bs$hydroperiod_gs[match(names(tapply(dm$hp, dm$segment_id, `[`, 1)), bs$segment_id)]
stopifnot(diff(range(chk)) < 1e-8)                       # same blocks: hp_c is block hydroperiod minus one constant
dm$block <- factor(bs$block_id[match(dm$segment_id, bs$segment_id)])
for (v in XV) bs[[paste0(v, "_z")]] <- (bs[[v]] - mean(bs[[v]])) / sd(bs[[v]])
cat(sprintf("%d stems, %d species, %d blocks\n", nrow(dm), nlevels(dm$species), nlevels(dm$block)))

## ---- helpers (as R/species_vs_transect.R) ----
ok <- function(m) !is.null(m) && m$fit$convergence == 0 && isTRUE(m$sdr$pdHess)
nll <- function(m) m$fit$objective; npar <- function(m) length(m$fit$par)
lrt <- function(a, b) { d <- max(0, 2 * (nll(a) - nll(b))); df <- npar(b) - npar(a)
  c(chisq = d, df = df, p = pchisq(d, df, lower.tail = FALSE)) }
fit_m <- function(f, d) { m <- tryCatch(suppressWarnings(glmmTMB(f, family = binomial("cloglog"), data = d)), error = function(e) NULL)
  if (!ok(m)) { m2 <- tryCatch(suppressWarnings(glmmTMB(f, family = binomial("cloglog"), data = d,
    control = glmmTMBControl(optimizer = optim, optArgs = list(method = "BFGS", maxit = 1e4)))), error = function(e) NULL)
    if (ok(m2) || is.null(m)) m <- m2 }
  m }
attach_x <- function(d, b) { for (v in XV) d[[v]] <- b[[paste0(v, "_z")]][match(as.character(d$block), b$block_id)]; d }
dm <- attach_x(dm, bs)
RE <- "+ offset(lT) + (1 | species) + (1 | species:transect) + (1 | block)"
f_base <- as.formula(paste("dead ~ transect * ld + hp + flood + flood:hp", RE))
f_x <- function(v, int = FALSE) as.formula(paste("dead ~ transect * ld + hp + flood + flood:hp +", v, if (int) paste0("+ flood:", v), RE))
m0 <- fit_m(f_base, dm); stopifnot(ok(m0))
cat(sprintf("base: flood x hp %.2f +/- %.2f\n", fixef(m0)$cond["hp:flood"], sqrt(diag(vcov(m0)$cond))["hp:flood"]))

## ---- Part 1: each covariate within transects ----
one <- function(d) {                                   # chi-squares for the 8 tests on data d
  unlist(setNames(lapply(XV, function(v) {
    a <- fit_m(f_x(v), d); b <- fit_m(f_x(v, TRUE), d)
    c(main = if (is.null(a)) NA else lrt(m0, a)[["chisq"]], int = if (is.null(a) || is.null(b)) NA else lrt(a, b)[["chisq"]]) }), XV)) }
tab <- do.call(rbind, lapply(XV, function(v) {
  a <- fit_m(f_x(v), dm); b <- fit_m(f_x(v, TRUE), dm)
  se <- function(m, k) sqrt(diag(vcov(m)$cond))[k]
  ki <- grep(paste0("flood:", v, "|", v, ":flood"), names(fixef(b)$cond), value = TRUE)
  data.frame(covariate = v, converged = ok(a) && ok(b),
             est = fixef(a)$cond[v], se = se(a, v), chisq_main = lrt(m0, a)[["chisq"]], p_main = lrt(m0, a)[["p"]],
             est_flood_int = fixef(b)$cond[ki], se_flood_int = se(b, ki),
             chisq_int = lrt(a, b)[["chisq"]], p_int = lrt(a, b)[["p"]], AIC = AIC(a), AIC_int = AIC(b), AIC_base = AIC(m0))
}))
rownames(tab) <- NULL
obs <- one(dm)

## circular shifts of each transect's block sequence (blocks ordered along the line)
shift_b <- function() { b <- bs
  for (tr in lev) { i <- which(b$transect == tr); s <- sample.int(length(i), 1) - 1
    if (s > 0) for (v in XV) { z <- paste0(v, "_z"); b[[z]][i] <- b[[z]][i][c((s + 1):length(i), seq_len(s))] } }
  b }
shifts <- replicate(NP, shift_b(), simplify = FALSE)
t0 <- Sys.time()
null <- do.call(rbind, mclapply(shifts, function(b) one(attach_x(dm, b)), mc.cores = NC))
cat(sprintf("shift null: %d refits sets in %.1f min\n", NP, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
pnull <- sapply(seq_along(obs), function(j) { z <- null[, j]; z <- z[!is.na(z)]; (1 + sum(z >= obs[j] - 1e-9)) / (1 + length(z)) })
names(pnull) <- names(obs)
tab$p_shift_main <- pnull[paste0(tab$covariate, ".main")] |> unname()
tab$p_shift_int <- pnull[paste0(tab$covariate, ".int")] |> unname()
tab$n_null <- colSums(!is.na(null))[paste0(tab$covariate, ".main")] |> unname()
tab$p_main_BH <- p.adjust(tab$p_main, "BH"); tab$p_int_BH <- p.adjust(tab$p_int, "BH")
write.csv(tab, file.path(out, "exposure_tests.csv"), row.names = FALSE)
print(tab[, c("covariate", "est", "se", "p_main", "p_shift_main", "est_flood_int", "p_int", "p_shift_int")], digits = 3)

## ---- Part 2: does exposure absorb the site shift? ----
fr <- function(f) as.formula(gsub("transect \\* ld", "ld", deparse1(f)))
f_all <- as.formula(paste("dead ~ transect * ld + hp + flood + flood:hp +", paste(XV, collapse = " + "), RE))
m_all <- fit_m(f_all, dm); m0_nt <- fit_m(fr(f_base), dm); m_all_nt <- fit_m(fr(f_all), dm)
ab <- rbind(data.frame(model = "base", t(lrt(m0_nt, m0))), data.frame(model = "with_exposure", t(lrt(m_all_nt, m_all))))
ab$converged <- c(ok(m0) && ok(m0_nt), ok(m_all) && ok(m_all_nt))
ab$exposure_given_transect_p <- c(NA, lrt(m0, m_all)[["p"]])
ab$exposure_without_transect_p <- c(NA, lrt(m0_nt, m_all_nt)[["p"]])
ab$transect_effect_var <- sapply(list(m0, m_all), function(m) { X <- model.matrix(~ transect * ld, dm)
  b <- fixef(m)$cond[colnames(X)]; j <- grepl("transect", colnames(X)); var(drop(X[, j] %*% b[j])) })
write.csv(ab, file.path(out, "site_absorption.csv"), row.names = FALSE)
print(ab, digits = 3)

## block covariates: where the variation lies
bsum <- do.call(rbind, lapply(XV, function(v) {
  w <- tapply(bs[[v]], bs$transect, sd); m <- tapply(bs[[v]], bs$transect, mean)
  data.frame(covariate = v, Upper = m["Upper"], Middle = m["Middle"], Lower = m["Lower"],
             sd_within = sqrt(mean(w^2)), sd_between = sd(m), r_with_hp = cor(bs[[v]], bs$hydroperiod_gs)) }))
rownames(bsum) <- NULL
write.csv(bsum, file.path(out, "exposure_by_transect.csv"), row.names = FALSE)
write.csv(bs[, c("transect", "block_id", "segment_id", "from_m", "to_m", "hydroperiod_gs", "hp_pre1", "hp_pre2",
                 "dry1", "dry2", "wet1", "wet2", "surge", XV)], file.path(out, "block_exposure.csv"), row.names = FALSE)
print(bsum, digits = 3)
saveRDS(list(tests = tab, absorption = ab, by_transect = bsum, blocks = bs, null = null, obs = obs), file.path(out, "exposure_change.rds"))

## ---- figure ----
th <- theme_classic(base_size = 10) + theme(plot.title = element_text(face = "bold", size = 10.5), legend.position = "bottom",
  strip.background = element_blank(), strip.text = element_text(face = "bold"))
labs_x <- c(d_hp = "Change in growing-season\nhydroperiod", d_dry = "Change in longest\ndry run (log ratio)",
            d_wet = "Change in longest\nflooded run (log ratio)", surge = "Depth on 2016-09-02,\nHermine (cm)")
## block mortality vs each covariate
bm <- aggregate(cbind(dead, n = 1) ~ block + transect, dm, sum)
bm$block_id <- as.character(bm$block)
bl <- merge(bm, bs[, c("block_id", XV)], by = "block_id")
bl <- do.call(rbind, lapply(XV, function(v) data.frame(covariate = unname(labs_x[v]), x = bl[[v]], mort = bl$dead / bl$n, n = bl$n, transect = bl$transect)))
bl$covariate <- factor(bl$covariate, labs_x); bl$transect <- factor(bl$transect, lev)
pa <- ggplot(bl, aes(x, mort, colour = transect, size = n)) + geom_point(alpha = 0.85) +
  facet_wrap(~ covariate, scales = "free_x", nrow = 1) + scale_colour_manual(values = CFF_TRANSECT, name = NULL) +
  scale_size_area(max_size = 5, name = "Stems") + scale_y_continuous(limits = c(0, 1)) +
  labs(x = NULL, y = "Block mortality (share of 1996 stems)", title = "a  Block exposure change and mortality, by transect") + th
## coefficients
cf <- rbind(data.frame(covariate = tab$covariate, term = "Main effect", est = tab$est, se = tab$se, p = tab$p_shift_main),
            data.frame(covariate = tab$covariate, term = "x flood score", est = tab$est_flood_int, se = tab$se_flood_int, p = tab$p_shift_int))
cf$covariate <- factor(labs_x[cf$covariate], rev(labs_x))
pb <- ggplot(cf, aes(est, covariate)) + geom_vline(xintercept = 0, colour = CFF_INK2) +
  geom_errorbarh(aes(xmin = est - 1.96 * se, xmax = est + 1.96 * se), height = 0.2, colour = CFF_INK) +
  geom_point(size = 2.4, colour = CFF_CAT[["blue"]]) + facet_wrap(~ term, scales = "free_x") +
  geom_text(aes(label = sprintf("shift p %.2f", p)), nudge_y = 0.32, vjust = 0, size = 2.8, colour = CFF_INK2) +
  labs(x = "Effect on mortality (cloglog, per SD of the block covariate), 95% Wald interval", y = NULL,
       title = "b  Within-transect effects (transect fixed; between-survey hydroperiod and flood x hydroperiod adjusted)") + th
ggsave(file.path(out, "fE1_exposure_change_fate.png"), pa / pb + plot_layout(heights = c(1, 0.9)),
       width = 10, height = 7.5, dpi = 200, device = ragg::agg_png, bg = "white")
cat("done\n")
