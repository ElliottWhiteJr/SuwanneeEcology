## Pixel-level model of the along-river canopy gradient (replaces treating the 12 transects as independent
## points in test 1, and the five neighbouring rivers as independent in test 4).
##
##   Rscript R/landsat_pixel_model.R
## After R/landsat_composites.R and R/landsat_rivers.R. CFF_N_PERM (default 199), CFF_N_BOOT (499);
## CFF_BB_MASK (as R/landsat_rivers.R: "", ccap) and CFF_BB_TIDE (drop: _notide) pick which river-sample trends part B reads; CFF_PM_PARTS=B runs
## part B only.
##
## Part A, the 12 Light transects. Every leaf-on annual composite of every primary-grid pixel within 90 m of a
## line (KN/KI shared pixels once), local cross-sensor calibration (R/landsat_composites.R), NDMI and EVI:
##   A1  y ~ t * rkm + (1 + t | transect) + (1 + t | pixel) + (1 | year), 1996-2017, t in decades, rkm per 10 km
##       (centred at 40 km). The t:rkm coefficient is the change in the decadal trend per 10 km upstream
##       (positive = more decline toward the mouth, as the Spearman sign of test 1). The year effect absorbs
##       river-wide shocks (sensor, drought years), the pixel effects the unequal pixel counts and within-line
##       spread; the transect slope is the transect-level replication, so the test still has ~10 df but weights
##       transects by their information instead of ranking 12 medians.
##   A2  the same with Light's reach class (riverine CF/LL/FK; upper tidal MS/KN/KI/TK; lower tidal SN/SH/BC/LK/DM)
##       instead of rkm: lower tidal minus riverine trend.
##   A3  decline and recovery phases, 1996-2024, as two slopes meeting at 2012.5 (test 2): t1 = decades from 2006.5
##       up to 2012.5 (constant after), t2 = decades after 2012.5 (0 before);
##       y ~ (t1 + t2) * rkm + (1 + t1 + t2 | transect) + (1 + t1 + t2 || pixel) + (1 | year). t1:rkm is the decline-
##       phase gradient, t2:rkm the recovery-phase one, t2:rkm - t1:rkm the change of gradient at 2012.5.
##   A4  A1 on the pixels within 30 m only.
##   Inference: Satterthwaite t-tests (lmerTest); a permutation test that reassigns the 12 transects' rkm (CFF_N_PERM,
##   with a lighter random structure, pixel intercepts only, for speed); leave-one-transect-out; and along-river
##   dependence: generalised least squares of the 12 transect trends (A1 conditional modes plus the fixed part, with
##   their conditional variances) on rkm with exponential correlation in rkm and a nugget (KI placed 50 m above KN,
##   which share rkm 31.2), against the independent fit (range and nugget by ML, likelihood-ratio test).
## Part B, the river sample of test 4 (pixel Sen slopes from R/landsat_rivers.R), 0-40 km:
##   slope ~ rkm + (1 + rkm | river) + (1 | river:block), block = 5 km. The fixed rkm coefficient is the mean
##   gradient across rivers, its random SD the between-river spread; a new river's gradient is predicted as
##   N(fixed, SD^2) (share of that distribution above 0). Parametric bootstrap (CFF_N_BOOT) for the fixed gradient.
##   Fitted on the five neighbours and on all six, for 1996-2017, 1996-2012 and 2013-2024.
## Outputs: data/landsat/landsat_pixel_model.csv, landsat_pixel_model_transects.csv, data/bigbend/bb_pixel_model<tag>.csv;
## figure cff_outputs/landsat/fL10_pixel_model.png.
suppressPackageStartupMessages({ library(data.table); library(lmerTest); library(nlme); library(ggplot2); library(patchwork) })
set.seed(20261211)
nperm <- as.integer(Sys.getenv("CFF_N_PERM", "199")); nboot <- as.integer(Sys.getenv("CFF_N_BOOT", "499"))
mask <- Sys.getenv("CFF_BB_MASK"); tag <- paste0(if (nzchar(mask)) paste0("_", mask) else "", if (Sys.getenv("CFF_BB_TIDE") == "drop") "_notide" else "")
parts <- Sys.getenv("CFF_PM_PARTS", "AB")      # "B": the river-sample part only (e.g. for CFF_BB_MASK=ccap)
ctl <- lmerControl(calc.derivs = FALSE)
ld <- file.path("data", "landsat"); fd <- file.path("cff_outputs", "landsat")

if (grepl("A", parts)) {
## ---- Part A data ----
a0 <- fread(file.path(ld, "landsat_annual_pixel.csv"))[season == "leaf_on" & grid == "primary"]
a0 <- a0[order(dist_line_m)][!duplicated(paste(pixel, year))]
rk <- fread(file.path("data", "light_transects.csv"), colClasses = list(character = "rkm"))[nchar(transect) == 2 & grepl("^[0-9.]+$", rkm), .(transect, rkm = as.numeric(rkm))]
reach <- data.table(transect = c("CF", "LL", "FK", "MS", "KN", "KI", "TK", "SN", "SH", "BC", "LK", "DM"),
                    reach = rep(c("riverine", "upper tidal", "lower tidal"), c(3, 4, 5)))
a0 <- merge(merge(a0, rk, by = "transect"), reach, by = "transect")
a0[, `:=`(rkm_c = (rkm - 40) / 10, reach = factor(reach, c("riverine", "upper tidal", "lower tidal")))]
cat(sprintf("Part A: %d pixels, %d transects, %d pixel-years (1984-2024)\n", uniqueN(a0$pixel), uniqueN(a0$transect), nrow(a0)))
w1 <- function(d) d[year %in% 1996:2017][, t := (year - 2006.5) / 10]
rows <- list(); tr_out <- list()
coefrow <- function(m, term, model, index, extra = list()) { s <- summary(m)$coefficients
  c(list(model = model, index = index, term = term, estimate = s[term, "Estimate"], se = s[term, "Std. Error"], df = s[term, "df"], p = s[term, "Pr(>|t|)"]), extra) }
for (ix in c("ndmi", "evi")) {
  d <- w1(a0); d[, y := get(ix)]; d <- d[is.finite(y)]
  ## A1
  m1 <- lmer(y ~ t * rkm_c + (1 + t | transect) + (1 + t | pixel) + (1 | year), d, control = ctl)
  ## permutation of transect rkm (lighter structure)
  f_perm <- function(dd) fixef(lmer(y ~ t * rkm_c + (1 + t | transect) + (1 | pixel) + (1 | year), dd, control = ctl))[["t:rkm_c"]]
  e0 <- f_perm(d); tl <- unique(d[, .(transect, rkm_c)])
  pe <- replicate(nperm, { sh <- copy(tl)[, rkm_c := sample(rkm_c)]; dd <- merge(d[, !"rkm_c"], sh, by = "transect"); f_perm(dd) })
  p_perm <- (1 + sum(abs(pe) >= abs(e0))) / (nperm + 1)
  ## leave one transect out
  lo <- sapply(unique(d$transect), function(x) fixef(lmer(y ~ t * rkm_c + (1 + t | transect) + (1 + t | pixel) + (1 | year), d[transect != x], control = ctl))[["t:rkm_c"]])
  ## transect trends and along-river GLS
  re <- ranef(m1, condVar = TRUE)$transect; pv <- attr(re, "postVar")
  tt <- data.table(transect = rownames(re), trend = fixef(m1)[["t"]] + re[, "t"], cv = pv[2, 2, ])
  tt <- merge(tt, unique(d[, .(transect, rkm, rkm_c, reach)]), by = "transect"); tt[, trend := trend + fixef(m1)[["t:rkm_c"]] * rkm_c]
  tt[, `:=`(index = ix, pixels = d[, uniqueN(pixel), by = transect][match(tt$transect, transect), V1])]
  g0 <- gls(trend ~ rkm_c, tt, weights = varFixed(~ cv), method = "ML")
  tt[, rkm_pos := rkm + fifelse(transect == "KI", 0.05, 0)]          # KN and KI sit side by side at 31.2 km
  g1 <- tryCatch(gls(trend ~ rkm_c, tt, weights = varFixed(~ cv), correlation = corExp(c(20, 0.2), form = ~ rkm_pos, nugget = TRUE), method = "ML"), error = function(e) NULL)
  gl <- function(g) { s <- summary(g)$tTable; c(est = s["rkm_c", "Value"], se = s["rkm_c", "Std.Error"], p = s["rkm_c", "p-value"]) }
  rng <- if (is.null(g1)) NA_real_ else unname(coef(g1$modelStruct$corStruct, unconstrained = FALSE))[1]
  tr_out[[ix]] <- tt
  rows[[paste(ix, "A1")]] <- coefrow(m1, "t:rkm_c", "A1 trend 1996-2017 x rkm (per 10 km)", ix,
    list(p_perm = p_perm, loto_min = min(lo), loto_max = max(lo), loto_sign_same = mean(sign(lo) == sign(fixef(m1)[["t:rkm_c"]])),
         gls_indep = gl(g0)[["est"]], gls_indep_p = gl(g0)[["p"]], gls_exp = if (is.null(g1)) NA else gl(g1)[["est"]],
         gls_exp_p = if (is.null(g1)) NA else gl(g1)[["p"]], gls_range_km = rng, gls_lr_p = if (is.null(g1)) NA else anova(g0, g1)$`p-value`[2]))
  rows[[paste(ix, "A1t")]] <- coefrow(m1, "t", "A1 trend at 40 km (per decade)", ix)
  ## A2 reach classes
  m2 <- lmer(y ~ t * reach + (1 + t | transect) + (1 + t | pixel) + (1 | year), d, control = ctl)
  for (tm in c("t:reachupper tidal", "t:reachlower tidal")) rows[[paste(ix, tm)]] <- coefrow(m2, tm, paste("A2 trend 1996-2017,", sub("t:reach", "", tm), "minus riverine"), ix)
  ## A3 phases
  d3 <- a0[year %in% 1996:2024][, `:=`(t1 = (pmin(year, 2012.5) - 2006.5) / 10, t2 = pmax(0, year - 2012.5) / 10)][, y := get(ix)][is.finite(y)]
  m3 <- lmer(y ~ (t1 + t2) * rkm_c + (1 + t1 + t2 | transect) + (1 + t1 + t2 || pixel) + (1 | year), d3, control = ctl)
  rows[[paste(ix, "A3a")]] <- coefrow(m3, "t1:rkm_c", "A3 decline phase 1996-2012 x rkm", ix)
  rows[[paste(ix, "A3b")]] <- coefrow(m3, "t2:rkm_c", "A3 recovery phase 2013-2024 x rkm", ix)
  L <- setNames(rep(0, length(fixef(m3))), names(fixef(m3))); L["t2:rkm_c"] <- 1; L["t1:rkm_c"] <- -1
  ct <- contest(m3, L, joint = FALSE)
  rows[[paste(ix, "A3c")]] <- list(model = "A3 change of gradient at 2012.5 (recovery minus decline)", index = ix, term = "t2:rkm_c - t1:rkm_c",
                                   estimate = ct$Estimate, se = ct$`Std. Error`, df = ct$df, p = ct$`Pr(>|t|)`)
  for (tm in c("t1", "t2")) rows[[paste(ix, "A3", tm)]] <- coefrow(m3, tm, paste("A3", if (tm == "t1") "decline" else "recovery", "slope at 40 km (per decade)"), ix)
  ## A4 30 m only
  m4 <- lmer(y ~ t * rkm_c + (1 + t | transect) + (1 + t | pixel) + (1 | year), d[within30 == TRUE], control = ctl)
  rows[[paste(ix, "A4")]] <- coefrow(m4, "t:rkm_c", "A4 trend 1996-2017 x rkm, pixels within 30 m", ix)
  cat(ix, "done\n")
}
ra <- rbindlist(rows, fill = TRUE)
fwrite(ra, file.path(ld, "landsat_pixel_model.csv")); trs <- rbindlist(tr_out); fwrite(trs, file.path(ld, "landsat_pixel_model_transects.csv"))
options(width = 220); print(ra, digits = 3)
} else ra <- fread(file.path(ld, "landsat_pixel_model.csv")); trs <- fread(file.path(ld, "landsat_pixel_model_transects.csv"))

## ---- Part B: river sample, joint across rivers ----
pt <- fread(file.path("data", "bigbend", paste0("bb_pixel_trends", tag, ".csv")))[rkm_nhd < 40]
pt[, `:=`(rkm_c = (rkm_nhd - 20) / 10, block = paste(river, floor(rkm_nhd / 5)))]
rb <- list(); blup <- list()
for (set in c("neighbours", "all six")) for (ix in c("ndmi", "evi")) for (resp in c("slope_1996_2017", "slope_1996_2012", "slope_2013_2024")) {
  d <- pt[index == ix & is.finite(get(resp)) & (set == "all six" | river != "Suwannee")][, y := get(resp)]
  m <- lmer(y ~ rkm_c + (1 + rkm_c | river) + (1 | block), d, control = ctl)
  fe <- fixef(m)[["rkm_c"]]; sdr <- attr(VarCorr(m)$river, "stddev")[["rkm_c"]]
  bs <- tryCatch(bootMer(m, function(x) fixef(x)[["rkm_c"]], nsim = nboot, use.u = FALSE, type = "parametric")$t[, 1], error = function(e) rep(NA_real_, nboot))
  s <- summary(m)$coefficients
  rb[[paste(set, ix, resp)]] <- data.table(set = set, index = ix, response = resp, pixels = nrow(d), gradient = fe, se = s["rkm_c", "Std. Error"],
    df = s["rkm_c", "df"], p = s["rkm_c", "Pr(>|t|)"], boot_lo = quantile(bs, 0.025, na.rm = TRUE), boot_hi = quantile(bs, 0.975, na.rm = TRUE),
    p_boot = 2 * min(mean(bs <= 0, na.rm = TRUE), mean(bs >= 0, na.rm = TRUE)), river_sd = sdr, new_river_p_pos = pnorm(fe / sdr))
  co <- coef(m)$river; blup[[paste(set, ix, resp)]] <- data.table(set = set, index = ix, response = resp, river = rownames(co), gradient = co[, "rkm_c"])
}
rb <- rbindlist(rb); fwrite(rb, file.path("data", "bigbend", paste0("bb_pixel_model", tag, ".csv")))
fwrite(rbindlist(blup), file.path("data", "bigbend", paste0("bb_pixel_model_rivers", tag, ".csv")))
print(rb, digits = 3)
print(dcast(rbindlist(blup)[set == "all six"], river ~ index + response, value.var = "gradient"), digits = 2)

## ---- figure ----
if (tag == "") {
  fl <- merge(ra[model == "A1 trend 1996-2017 x rkm (per 10 km)", .(index, g = estimate)], ra[model == "A1 trend at 40 km (per decade)", .(index, b = estimate)], by = "index")
  fl[, `:=`(slope = g / 10, int = b - 4 * g)]
  ga <- ggplot(trs, aes(rkm, trend, colour = reach)) + geom_hline(yintercept = 0, colour = "grey60") +
    geom_errorbar(aes(ymin = trend - 1.96 * sqrt(cv), ymax = trend + 1.96 * sqrt(cv)), width = 0) + geom_point(size = 2) +
    geom_abline(data = fl, aes(slope = slope, intercept = int), colour = "grey30", linetype = 2) +
    geom_text(aes(label = transect), size = 2.5, nudge_x = 3, colour = "grey30", show.legend = FALSE) +
    facet_wrap(~ toupper(index), scales = "free_y") + scale_colour_manual(values = c(riverine = "#2b6a99", `upper tidal` = "#8c510a", `lower tidal` = "#b2182b"), name = NULL) +
    labs(x = "River km (Light et al.)", y = "Transect trend 1996-2017 (per decade; pixel model, 95%)", title = "a  Transect trends from the pixel-level model; dashed: fixed rkm gradient") +
    theme_classic(9) + theme(strip.background = element_blank(), legend.position = "top")
  bl <- rbindlist(blup)[set == "all six" & response != "slope_1996_2017"][, response := factor(response, c("slope_1996_2012", "slope_2013_2024"), c("1996-2012", "2013-2024"))]
  fx <- rb[set == "neighbours" & response != "slope_1996_2017"][, response := factor(response, c("slope_1996_2012", "slope_2013_2024"), c("1996-2012", "2013-2024"))]
  gb <- ggplot(bl, aes(gradient, river, colour = index)) + geom_vline(xintercept = 0, linetype = 2, colour = "grey50") + geom_point(size = 2) +
    geom_vline(data = fx, aes(xintercept = gradient, colour = index), linewidth = 0.4) +
    facet_wrap(~ response) + scale_colour_manual(values = c(ndmi = "#2b6a99", evi = "#8c510a"), name = NULL) +
    labs(x = "Gradient of pixel trend with river km, 0-40 km (per decade per 10 km; positive = more decline toward the mouth)", y = NULL,
         title = "b  River gradients from the joint model (points: each river; lines: neighbours' mean)") + theme_classic(9) + theme(strip.background = element_blank(), legend.position = "top")
  ggsave(file.path(fd, "fL10_pixel_model.png"), ga / gb, width = 10, height = 8, dpi = 200); cat("wrote", file.path(fd, "fL10_pixel_model.png"), "\n")
}
