## Landsat test 3: within transects, did canopy decline more in pixels that flood longer (the flood
## filter at pixel scale)?
##
##   Rscript R/landsat_pixel_hydro.R
## After R/landsat_composites.R (landsat_annual_pixel.csv), R/build_full_hydro.R (full_river_wse_daily.csv)
## and R/landsat_timing.R (drivers). CFF_N_PERM (default 999) circular shifts; CFF_LS_T3_WITHIN (30 or 90 m,
## default 30) selects pixels whose centre lies within that distance of the transect line.
##
## Pixel hydrology: ground = mean of the Light / Lewis profile over the pixel's 30 m along the line
## (along_m +/- 15 m, same section); the profile is the line, so ground off the line is assumed equal to
## the line at that position (hence the 30 m default). River-stage hydroperiod = share of days 1996-2016
## with the transect's river water surface (R/build_full_hydro.R: daily mean above Wilcox, daily high below)
## above that ground; also mean depth (WSE - ground). Ignores floodplain storage and rain, as the
## full-river index does.
## Pixel response (leaf-on annual medians, primary grid, local cross-sensor calibration): Sen slope per decade
## 1996-2017 (test 1 period), 1996-2012 (the coastal decline phase, test 2) and 2013-2024 (recovery), and
## drought sensitivity: anomaly ~ year + qz3 per pixel (test 2's 3-year discharge legacy), the qz3 coefficient.
## Tests, per index and response:
##   within transect: response ~ hydroperiod + transect (pooled slope) and Spearman per transect;
##   null: hydroperiod circularly shifted along each line in 30 m bins (same shift per transect, all
##   transects shifted independently), keeping each line's spatial autocorrelation; one-sided p for a
##   negative slope (more decline where wetter) and two-sided p.
##   Only transects whose pixel hydroperiods span >= 0.2 enter the pooled test (others cannot inform it).
##   Second statistic: the mean of the per-transect Spearman correlations under the same null (weighs each transect
##   equally; the pooled slope is dominated by the high-relief transects). Ground elevation as the linear
##   alternative to hydroperiod (mean depth is ground with the sign reversed within a transect, so not tested).
## Outputs: data/landsat/landsat_pixel_hydro.csv (per pixel), landsat_pixel_hydro_tests.csv;
##          cff_outputs/landsat/fL8_pixel_hydroperiod.png

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
source(file.path("R", "palette.R"))   # shared colour-blind-safe palette
set.seed(20261211)
nperm <- as.integer(Sys.getenv("CFF_N_PERM", "999"))
within_m <- as.numeric(Sys.getenv("CFF_LS_T3_WITHIN", "30"))
dd <- file.path("data", "landsat"); fd <- file.path("cff_outputs", "landsat")
tag <- if (within_m == 30) "" else paste0("_w", within_m)

## ---- pixel ground and hydroperiod ----------------------------------------------------------------
px <- fread(file.path(dd, "landsat_pixels.csv"))[dist_line_m <= within_m]
px[is.na(section), section := ""]
el <- fread("data/light_transect_elevation.csv")[, section := fifelse(is.na(lewis_segment), "", lewis_segment)]
px[, ground_m := { e <- el[transect == .BY$transect & section == .BY$section][order(dist_m)]
  vapply(along_m, function(a) { k <- e[dist_m >= a - 15 & dist_m <= a + 15]
    if (nrow(k) >= 2) mean(k$z_ngvd29_m) else approx(e$dist_m, e$z_ngvd29_m, a, rule = 2)$y }, numeric(1)) },
  by = .(transect, section)]
w <- fread("data/full_river_wse_daily.csv")[, date := as.IDate(date)][year(date) %in% 1996:2016]
hp <- px[, { ws <- w[transect == .BY$transect, wse_m]
  .(pixel, hydroperiod = vapply(ground_m, function(g) mean(ws > g), numeric(1)),
    depth_cm = vapply(ground_m, function(g) 100 * mean(ws - g), numeric(1))) }, by = transect]
px <- merge(px, hp, by = c("transect", "pixel"))
tr <- fread("data/light_transects.csv", colClasses = list(character = "rkm"))[nchar(transect) == 2 & grepl("^[0-9.]+$", rkm), .(transect, rkm = as.numeric(rkm))]
## along-line position over sections (sections in profile order, as R/rs_ground_link.R)
sl <- el[, .(len = max(dist_m)), by = .(transect, section)]
sl[, off := cumsum(c(0, head(len, -1))), by = transect]
px <- merge(px, sl[, .(transect, section, off)], by = c("transect", "section"))
px[, pos := along_m + off][, bin := floor(pos / 30)]

## ---- pixel responses -----------------------------------------------------------------------------
an <- fread(file.path(dd, "landsat_annual_pixel.csv"))[season == "leaf_on" & grid == "primary"]
an <- an[pixel %in% px$pixel]
drv <- fread(file.path(dd, "landsat_timing_drivers.csv"))[, .(year, qz, qz3)]
sen <- function(t, y) { ok <- is.finite(y); t <- t[ok]; y <- y[ok]; if (length(t) < 8) return(NA_real_)
  k <- combn(length(t), 2); s <- (y[k[2, ]] - y[k[1, ]]) / (t[k[2, ]] - t[k[1, ]]); 10 * median(s[is.finite(s)]) }
long <- melt(an[, .(pixel, transect, year, ndmi, evi)], id.vars = c("pixel", "transect", "year"), variable.name = "index")
long <- merge(long, drv, by = "year", all.x = TRUE)
rsp <- long[, .(slope_1996_2017 = sen(year[year %in% 1996:2017], value[year %in% 1996:2017]),
                slope_1996_2012 = sen(year[year %in% 1996:2012], value[year %in% 1996:2012]),
                slope_2013_2024 = sen(year[year %in% 2013:2024], value[year %in% 2013:2024]),
                drought_qz3 = { z <- .SD[year %in% 1986:2024 & is.finite(value) & !is.na(qz3)]
                  if (nrow(z) >= 15) unname(coef(lm(value ~ year + qz3, z))[3]) else NA_real_ }),
            by = .(pixel, transect, index)]
pdat <- merge(rsp, px[, .(transect, pixel, section, dist_line_m, along_m, pos, bin, ground_m, hydroperiod, depth_cm)], by = c("transect", "pixel"))
pdat <- merge(pdat, tr, by = "transect")
## KN and KI share pixels: keep each pixel once (with the transect it is nearer to the line of)
pdat <- pdat[order(dist_line_m)][!duplicated(paste(pixel, index))]
fwrite(pdat, file.path(dd, paste0("landsat_pixel_hydro", tag, ".csv")))
rng <- pdat[index == "ndmi", .(n_pixels = .N, hp_min = min(hydroperiod), hp_max = max(hydroperiod), ground_range_m = diff(range(ground_m)), rkm = rkm[1]), by = transect][order(-rkm)]
cat(sprintf("pixels within %g m of the lines: %d\n", within_m, pdat[index == "ndmi", .N])); print(rng, digits = 2)
use <- rng[hp_max - hp_min >= 0.2, transect]
cat("transects with hydroperiod spanning >= 0.2:", paste(use, collapse = " "), "\n")

## ---- tests ---------------------------------------------------------------------------------------
pooled <- function(z, x) { z <- z[is.finite(resp) & is.finite(get(x))]
  unname(coef(lm(z$resp ~ z[[x]] + factor(z$transect)))[2]) }
## rank statistic: mean of per-transect Spearman correlations (each transect weighs the same, whatever its relief)
mrho <- function(z, x) mean(z[, suppressWarnings(cor(resp, get(x), method = "spearman")), by = transect]$V1, na.rm = TRUE)
shift_x <- function(z, x) { z <- copy(z)
  for (t in unique(z$transect)) { i <- which(z$transect == t); b <- z$bin[i]; ub <- sort(unique(b))
    if (length(ub) < 2) next
    bm <- tapply(z[[x]][i], b, mean); k <- sample(length(ub) - 1, 1)
    sh <- bm[((seq_along(ub) - 1 + k) %% length(ub)) + 1]; names(sh) <- ub
    z[i, (x) := sh[as.character(b)]] }
  z }
res <- list()
for (ix in c("ndmi", "evi")) for (r in c("slope_1996_2017", "slope_1996_2012", "slope_2013_2024", "drought_qz3")) for (x in c("hydroperiod", "ground_m")) {
  z <- pdat[index == ix & transect %in% use, .(transect, bin, resp = get(r), hydroperiod, depth_cm, ground_m)][is.finite(resp)]
  ## bins carry the mean predictor in the null; the observed fit uses the same bin means for comparability
  z[, (x) := mean(get(x)), by = .(transect, bin)]
  est <- pooled(z, x); mr <- mrho(z, x)
  nn <- vapply(seq_len(nperm), function(i) { zs <- shift_x(z, x); c(pooled(zs, x), mrho(zs, x)) }, numeric(2))
  nul <- nn[1, ]; nulr <- nn[2, ]
  per <- z[, .(rho = suppressWarnings(cor(resp, get(x), method = "spearman"))), by = transect]
  res[[length(res) + 1]] <- data.table(index = ix, response = r, predictor = x, n_pixels = nrow(z), n_transects = uniqueN(z$transect),
    estimate = est, null_lo = quantile(nul, 0.025), null_hi = quantile(nul, 0.975),
    p_less = (1 + sum(nul <= est)) / (nperm + 1), p_two = min(1, 2 * min((1 + sum(nul <= est)), (1 + sum(nul >= est))) / (nperm + 1)),
    mean_rho = mr, rho_null_lo = quantile(nulr, 0.025), rho_null_hi = quantile(nulr, 0.975),
    p_rho_two = min(1, 2 * min((1 + sum(nulr <= mr)), (1 + sum(nulr >= mr))) / (nperm + 1)),
    rho_per_transect = paste(sprintf("%s %+.2f", per$transect, per$rho), collapse = "; "),
    n_rho_negative = sum(per$rho < 0, na.rm = TRUE))
}
res <- rbindlist(res)
fwrite(res, file.path(dd, paste0("landsat_pixel_hydro_tests", tag, ".csv")))
options(width = 220)
print(res[, .(index, response, predictor, n_pixels, est = signif(estimate, 3), null_lo = signif(null_lo, 3), null_hi = signif(null_hi, 3),
              p_less = round(p_less, 3), p_two = round(p_two, 3), mean_rho = round(mean_rho, 2), p_rho = round(p_rho_two, 3), neg = n_rho_negative, of = n_transects)])
print(res[, .(index, response, predictor, rho_per_transect)])

## ---- figure (default run only) -------------------------------------------------------------------
if (tag == "") {
  lev <- tr[order(-rkm), transect]
  pd <- pdat[index == "ndmi" & is.finite(slope_1996_2017)][, transect := factor(transect, lev)]
  ga <- ggplot(pd, aes(hydroperiod, slope_1996_2017)) + geom_hline(yintercept = 0, colour = "grey60") +
    geom_point(size = 0.9, alpha = 0.6, colour = CFF_CAT[["blue"]]) + geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = CFF_INK, linewidth = 0.6) +
    facet_wrap(~ transect, nrow = 2) + labs(x = "River-stage hydroperiod 1996-2016 (share of days)", y = "NDMI trend 1996-2017 (per decade)",
    title = sprintf("a  Pixels within %g m of each line (brown: within-transect fit)", within_m)) +
    theme_classic(8) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))
  rb <- res[predictor == "hydroperiod"][, response := factor(response, c("slope_1996_2017", "slope_1996_2012", "slope_2013_2024", "drought_qz3"),
    c("Trend 1996-2017", "Trend 1996-2012\n(decline phase)", "Trend 2013-2024\n(recovery)", "Drought sensitivity\n(per SD of 3-yr discharge)"))]
  gb <- ggplot(rb, aes(estimate, index)) + geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
    geom_errorbarh(aes(xmin = null_lo, xmax = null_hi), height = 0.25, colour = "grey60") + geom_point(size = 2.4, colour = CFF_CAT[["orange"]]) +
    geom_text(aes(label = sprintf("slope p %.2f\nrank p %.2f", p_two, p_rho_two)), vjust = -0.35, size = 2.4, lineheight = 0.9) +
    scale_x_continuous(expand = expansion(mult = 0.25)) +
    facet_wrap(~ response, nrow = 1, scales = "free_x") +
    labs(x = "Change in response per unit hydroperiod, within transects (grey: 95% of circular-shift null)", y = NULL,
         title = sprintf("b  Pooled within-transect slope (%s); rank p: mean per-transect Spearman", paste(use, collapse = ", "))) + theme_classic(8) + theme(strip.background = element_blank())
  ggsave(file.path(fd, "fL8_pixel_hydroperiod.png"), ga / gb + plot_layout(heights = c(2, 1)), width = 10, height = 7.5, dpi = 200)
  cat("wrote", file.path(fd, "fL8_pixel_hydroperiod.png"), "\n")
}
