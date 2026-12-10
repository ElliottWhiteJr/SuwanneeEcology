## Landsat test 4: do neighbouring Big Bend rivers show the Suwannee's along-river pattern of canopy change
## (decline toward the mouth, concentrated in the drought decade)?
##
##   Rscript R/landsat_rivers.R
## After R/build_bigbend_rivers.R, R/build_bigbend_sample.R and R/fetch_landsat_rivers.R. CFF_N_PERM (999).
## Sensitivity runs (outputs get the suffix, no figure): CFF_BB_CLASS=strict keeps only LCMAP 1996 wetland-with-tree
## pixels (_strict); CFF_BB_MASK=fitwidth uses the fitted-width sample (bb_sample_fitwidth.csv: pixels within W/2 =
## 5.85 exp(0.404 order) / 2 of the flowline dropped, the pixel water record ignored; _fitwidth), reading
## bb_obs.rds plus bb_obs_fitwidth.rds (CFF_BB_SET=fitwidth Rscript R/fetch_landsat_rivers.R). CFF_BB_MASK=ccap uses the
## C-CAP sample (bb_sample_ccap.csv: NOAA C-CAP 1996 palustrine forested or scrub/shrub wetland, 13/14, instead of
## the LCMAP classes; _ccap; bb_obs_ccap.rds from CFF_BB_SET=ccap) and also draws its figure (fL9_bigbend_rivers_ccap.png).
## CFF_BB_TIDE=drop leaves out the scenes within 2 h of high water at Cedar Key (bb_scene_tides.csv from
## R/landsat_tide_check.R; _notide, combinable with the other options; no figure).
##
## Screening and indices as R/landsat_composites.R (R/landsat_screen.R). Cross-sensor offsets are estimated per
## river (as test 2 needed per-transect offsets), with landsat_xcal() on that river's pixels.
## Per pixel: leaf-on (May-Sep) annual median; Sen slope per decade 1996-2017 (>= 15 years), 1996-2012 (decline
## phase of test 2, >= 10) and 2013-2024 (recovery, >= 8).
## Along-river test, per river, on 1 km bins (bin median of pixel slopes) between the mouth and 40 km (the
## common reach; Waccasassa is 40 km long) and on each river's full sampled reach: Spearman of the bin median
## with rkm (positive = lower slope, i.e. more decline, toward the mouth). Null: the bins are cut into 5 km
## blocks and the blocks are permuted along the river (order within a block kept), which keeps the short-range
## autocorrelation; two-sided p. Coastal contrast: median pixel slope 0-10 km minus 20-40 km, with a 95%
## interval from resampling 1 km bins within each zone. Pooled over the five neighbours: mean rho, null from
## independent block permutations in each river.
## Concordance with the transects: the Suwannee pixel sample, 1 km bins at the 12 Light rkm, against the
## transect NDMI slopes of test 1 (landsat_trends.csv).
## Zone series: per river, leaf-on annual median anomaly (pixel minus its own 1996-2017 median) for
## 0-10, 10-25 and 25-40 km.
## Outputs (data/bigbend/): bb_pixel_trends.csv, bb_bins.csv, bb_gradient_tests.csv, bb_zone_series.csv,
## bb_sensor_offsets.csv, bb_transect_concordance.csv; figure cff_outputs/landsat/fL9_bigbend_rivers.png.
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
source(file.path("R", "palette.R"))   # shared colour-blind-safe palette
source(file.path("R", "landsat_screen.R"))
set.seed(20261210)
nperm <- as.integer(Sys.getenv("CFF_N_PERM", "999")); strict <- Sys.getenv("CFF_BB_CLASS") == "strict"
mask <- Sys.getenv("CFF_BB_MASK"); stopifnot(mask %in% c("", "fitwidth", "ccap"))
tide <- Sys.getenv("CFF_BB_TIDE"); stopifnot(tide %in% c("", "drop"))
tag <- paste0(if (strict) "_strict" else "", if (nzchar(mask)) paste0("_", mask) else "", if (tide == "drop") "_notide" else "")
od <- file.path("data", "bigbend"); fd <- file.path("cff_outputs", "landsat")
smp <- fread(file.path(od, paste0("bb_sample", if (nzchar(mask)) paste0("_", mask) else "", ".csv")))
if (strict) smp <- smp[lc_pri == 6 & lc_sec == 4]
obs <- readRDS(file.path(od, "bb_obs.rds"))
if (nzchar(mask)) obs <- rbind(obs, readRDS(file.path(od, paste0("bb_obs_", mask, ".rds"))), fill = TRUE)
obs <- obs[pixel %in% smp$pixel]
if (tide == "drop") {   # scenes within 2 h of high water (R/landsat_tide_check.R) left out
  st <- fread(file.path(od, "bb_scene_tides.csv")); hi <- st[near_high == TRUE, id]
  cat(sprintf("tide: %d of %d scenes near high water dropped (%d observations)\n", length(hi), nrow(st), sum(obs$id %in% hi)))
  obs <- obs[!id %in% hi]
}
obs[, qa_pixel := as.integer(qa_pixel)]
rv_lev <- c("Aucilla", "Econfina", "Fenholloway", "Steinhatchee", "Suwannee", "Waccasassa")   # west to east
nb <- setdiff(rv_lev, "Suwannee")

## ---- screen, calibrate per river, composite ----
px <- smp[, .(pixel, dist_line_m = dist_channel_m)]
scr <- landsat_screened(obs, px); ob <- scr$obs
cat(sprintf("observations: %d read, %d QA clear, %d kept\n", scr$counts[["read"]], scr$counts[["qa_clear"]], scr$counts[["kept"]]))
xs <- lapply(split(ob, ob$river), function(d) { x <- landsat_xcal(d, indices = c("ndmi", "evi", "ndvi")); x$offsets[, river := d$river[1]]; x })
ob <- rbindlist(lapply(xs, `[[`, "obs")); off <- rbindlist(lapply(xs, `[[`, "offsets"))
fwrite(off, file.path(od, paste0("bb_sensor_offsets", tag, ".csv")))
print(dcast(off[index == "ndmi"], river ~ platform, value.var = "offset"), digits = 3)
an <- ob[month %in% 5:9, .(n = .N, ndmi = median(ndmi), evi = median(evi)), by = .(pixel, river, year)]

## ---- pixel trends ----
sen <- function(t, y, nmin) { ok <- is.finite(y); t <- t[ok]; y <- y[ok]; if (length(t) < nmin) return(NA_real_)
  k <- combn(length(t), 2); s <- (y[k[2, ]] - y[k[1, ]]) / (t[k[2, ]] - t[k[1, ]]); 10 * median(s) }
lg <- melt(an, id.vars = c("pixel", "river", "year"), measure.vars = c("ndmi", "evi"), variable.name = "index")
pt <- lg[, .(slope_1996_2017 = sen(year[year %in% 1996:2017], value[year %in% 1996:2017], 15),
             slope_1996_2012 = sen(year[year %in% 1996:2012], value[year %in% 1996:2012], 10),
             slope_2013_2024 = sen(year[year %in% 2013:2024], value[year %in% 2013:2024], 8),
             years = uniqueN(year[year %in% 1996:2017])), by = .(pixel, river, index)]
pt <- merge(pt, smp[, .(pixel, rkm_nhd, km, dist_channel_m, hand_m, lc_pri, lc_sec, jrc_occ)], by = "pixel")
fwrite(pt, file.path(od, paste0("bb_pixel_trends", tag, ".csv")))
resp <- c("slope_1996_2017", "slope_1996_2012", "slope_2013_2024")
bins <- melt(pt, id.vars = c("pixel", "river", "index", "km"), measure.vars = resp, variable.name = "response")[is.finite(value),
  .(slope = median(value), n = .N), by = .(river, index, response, km)][n >= 10]
fwrite(bins, file.path(od, paste0("bb_bins", tag, ".csv")))

## ---- along-river gradient tests ----
blk_perm <- function(k, v) { b <- k %/% 5; ub <- sample(unique(b)); o <- unlist(lapply(ub, function(u) which(b == u))); v[o] }
rho <- function(k, v) suppressWarnings(cor(k, v, method = "spearman"))
res <- list(); nulls <- list()
for (ix in c("ndmi", "evi")) for (r in resp) for (reach in c("0-40", "full")) {
  for (rv in rv_lev) {
    z <- bins[river == rv & index == ix & response == r][order(km)]
    if (reach == "0-40") z <- z[km < 40]
    if (nrow(z) < 10) next
    est <- rho(z$km, z$slope); nul <- replicate(nperm, rho(z$km, blk_perm(z$km, z$slope)))
    p <- pt[river == rv & index == ix & is.finite(get(r))]; if (reach == "0-40") p <- p[rkm_nhd < 40]
    co <- p[rkm_nhd < 10, get(r)]; up <- p[rkm_nhd >= 20 & rkm_nhd < 40, get(r)]
    cb <- bins[river == rv & index == ix & response == r]
    bc <- cb[km < 10]; bu <- cb[km >= 20 & km < 40]
    boot <- replicate(999, median(sample(bc$slope, replace = TRUE)) - median(sample(bu$slope, replace = TRUE)))
    res[[length(res) + 1]] <- data.table(river = rv, index = ix, response = r, reach = reach, bins = nrow(z), pixels = nrow(p),
      rho = est, null_lo = quantile(nul, 0.025), null_hi = quantile(nul, 0.975),
      p_two = min(1, 2 * min(1 + sum(nul >= est), 1 + sum(nul <= est)) / (nperm + 1)),
      coast_0_10 = median(co), upstream_20_40 = median(up), coast_minus_up = median(co) - median(up),
      cmu_lo = quantile(boot, 0.025), cmu_hi = quantile(boot, 0.975))
    nulls[[paste(rv, ix, r, reach)]] <- nul
  }
  ## pooled over the five neighbouring rivers
  k <- paste(nb, ix, r, reach); k <- k[k %in% names(nulls)]
  if (length(k) >= 3) { e <- rbindlist(res)[river %in% nb & index == ix & response == r & reach == .GlobalEnv$reach]
    mn <- mean(e$rho); nm <- rowMeans(do.call(cbind, nulls[k]))
    res[[length(res) + 1]] <- data.table(river = "neighbours (mean)", index = ix, response = r, reach = reach, bins = sum(e$bins), pixels = sum(e$pixels),
      rho = mn, null_lo = quantile(nm, 0.025), null_hi = quantile(nm, 0.975),
      p_two = min(1, 2 * min(1 + sum(nm >= mn), 1 + sum(nm <= mn)) / (nperm + 1)),
      coast_0_10 = NA, upstream_20_40 = NA, coast_minus_up = median(e$coast_minus_up), cmu_lo = NA, cmu_hi = NA) }
}
res <- rbindlist(res)
fwrite(res, file.path(od, paste0("bb_gradient_tests", tag, ".csv")))
options(width = 200)
print(res[, .(river, index, response, reach, bins, rho = round(rho, 2), p = round(p_two, 3), coast = signif(coast_0_10, 2), up = signif(upstream_20_40, 2),
              cmu = signif(coast_minus_up, 2), cmu_lo = signif(cmu_lo, 2), cmu_hi = signif(cmu_hi, 2))])

## ---- concordance with the transect results (Suwannee) ----
## bin median of the river sample at each transect's rkm (+/- 1 km) vs the transect's own 1996-2017 slope (all 90 m pixels)
lt <- fread(file.path("data", "landsat", "landsat_trends.csv"))[grid == "primary" & zone == "all90" & index %in% c("ndmi", "evi"), .(transect, index, rkm, transect_slope = slope_per_decade)]
sw <- pt[river == "Suwannee" & is.finite(slope_1996_2017)]
cc <- lt[, { z <- sw[index == .BY$index & abs(rkm_nhd - rkm) <= 1]; .(river_sample_slope = median(z$slope_1996_2017), n = nrow(z)) }, by = .(transect, index, rkm, transect_slope)]
fwrite(cc, file.path(od, paste0("bb_transect_concordance", tag, ".csv")))
print(cc[, .(rho = cor(transect_slope, river_sample_slope, method = "spearman"), diff_med = median(river_sample_slope - transect_slope)), by = index])
print(cc[order(index, -rkm)], digits = 3)

## ---- zone series ----
an[, anom_ndmi := ndmi - median(ndmi[year %in% 1996:2017]), by = pixel]
an[, anom_evi := evi - median(evi[year %in% 1996:2017]), by = pixel]
an <- merge(an, smp[, .(pixel, rkm_nhd)], by = "pixel")
an[, zone := cut(rkm_nhd, c(0, 10, 25, 40), c("0-10 km", "10-25 km", "25-40 km"), right = FALSE)]
zs <- an[!is.na(zone), .(ndmi = median(anom_ndmi, na.rm = TRUE), evi = median(anom_evi, na.rm = TRUE), pixels = .N), by = .(river, zone, year)]
zs <- zs[, .SD[pixels >= 0.3 * max(pixels)], by = .(river, zone)]
fwrite(zs, file.path(od, paste0("bb_zone_series", tag, ".csv")))

## ---- figure (default and C-CAP runs) ----
if (tag %in% c("", "_ccap")) {
  cls_lab <- if (tag == "") "LCMAP 1996 wetland" else "C-CAP 1996 palustrine forested / scrub-shrub wetland"
  cols <- c("0-10 km" = CFF_CAT[["aqua"]], "10-25 km" = CFF_CAT[["orange"]], "25-40 km" = CFF_CAT[["blue"]])
  b1 <- bins[index == "ndmi" & response == "slope_1996_2017"][, river := factor(river, rv_lev)]
  ga <- ggplot(b1, aes(km + 0.5, slope)) + geom_hline(yintercept = 0, colour = "grey60") +
    geom_vline(xintercept = 40, colour = "grey85", linetype = 3) +
    geom_point(size = 0.8, colour = CFF_CAT[["blue"]], alpha = 0.7) + geom_smooth(method = "loess", formula = y ~ x, span = 0.5, se = FALSE, colour = CFF_INK, linewidth = 0.6) +
    facet_wrap(~ river, nrow = 1, scales = "free_x") +
    labs(x = "River km from the mouth (NHDPlus HR)", y = "NDMI trend 1996-2017\n(per decade, 1 km bin median)",
         title = paste0("a  Along-river canopy trend in floodplain-forest pixels (", cls_lab, ", <= 2.9 m above the channel)")) +
    theme_classic(8) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))
  z1 <- zs[, river := factor(river, rv_lev)]
  gb <- ggplot(z1, aes(year, ndmi, colour = zone)) + geom_hline(yintercept = 0, colour = "grey70") +
    annotate("rect", xmin = 1999.5, xmax = 2012.5, ymin = -Inf, ymax = Inf, fill = "grey92") +
    geom_line(linewidth = 0.5) + scale_colour_manual(values = cols, name = NULL) + facet_wrap(~ river, nrow = 1) +
    labs(x = NULL, y = "Leaf-on NDMI anomaly\n(pixel median)", title = "b  Zone series (grey: 2000-2012 dry run on the Suwannee)") +
    theme_classic(8) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"), legend.position = "top")
  g3 <- res[reach == "0-40"][, river := factor(river, c(rv_lev, "neighbours (mean)"))][, response := factor(response, resp,
    c("Trend 1996-2017", "Trend 1996-2012 (decline phase)", "Trend 2013-2024 (recovery)"))]
  g3[, yy := as.numeric(river) + fifelse(index == "ndmi", 0.17, -0.17)]
  gc <- ggplot(g3, aes(rho, yy)) + geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
    geom_errorbarh(aes(xmin = null_lo, xmax = null_hi), height = 0.15, colour = "grey65") +
    geom_point(aes(colour = index), size = 2) +
    scale_y_continuous(breaks = seq_along(levels(g3$river)), labels = levels(g3$river), expand = expansion(add = 0.4)) +
    scale_colour_manual(values = CFF_INDEX[c("ndmi", "evi")], name = NULL) + facet_wrap(~ response, nrow = 1) +
    labs(x = "Spearman of 1 km bin slope with river km, 0-40 km (positive: more decline toward the mouth; grey: 95% of 5 km block-permutation null)", y = NULL,
         title = "c  Along-river gradient per river") + theme_classic(8) + theme(strip.background = element_blank(), legend.position = "top")
  ggsave(file.path(fd, paste0("fL9_bigbend_rivers", tag, ".png")), ga / gb / gc + plot_layout(heights = c(1, 1, 1.2)), width = 12, height = 10, dpi = 200)
  cat("wrote", file.path(fd, paste0("fL9_bigbend_rivers", tag, ".png")), "\n")
}
