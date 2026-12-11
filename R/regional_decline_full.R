## Regional drought-decade decline, full Landsat record (branch regional-drought-decline).
##
##   Rscript R/regional_decline_full.R
## After CFF_BB_RECORD=full Rscript R/fetch_landsat_rivers.R (bb_obs_full.rds) and R/fetch_bigbend_discharge.R.
## CFF_BB_MASK ("" main LCMAP sample, ccap, fitwidth) picks the sample; CFF_N_PERM (999); CFF_N_BOOT (199).
##
## The six Big Bend rivers of test 4 (sample pixels 0-40/50 km, Suwannee 0-110 km), every Tier 1 scene 1984-2026.
## Screening, indices and cross-sensor offsets as R/landsat_rivers.R (per river), with the offsets estimated
## separately for each season so leaf-off composites are on the same sensor scale as leaf-on.
## Seasons: leaf-on May-Sep (year = calendar year), leaf-off Dec-Feb (year = the January; Dec counts toward the
## next year). Per pixel, season x year median; anomaly = value minus the pixel's own 1984-1995 median
## (pre-decline baseline; >= 4 years) so each phase is measured against the same pixel before the drought decade.
##
## Part 1, check: leaf-on 1996-2017 / 1996-2012 / 2013-2024 Sen slopes from the full fetch against bb_pixel_trends.csv.
## Part 2, phases on the full record, both seasons: Sen slope per decade per pixel for 1984-1995 (before),
##   1996-2012 (decline), 2013-2026 (after); along-river test as test 4 (1 km bins, 0-40 km, Spearman with river km,
##   5 km block-permutation null, pooled over neighbours) and the joint mixed model of R/landsat_pixel_model.R
##   (slope ~ rkm + (1 + rkm | river) + (1 | 5 km block)).
## Part 3, level change: mean anomaly 2008-2012 (end of the drought decade), 2019-2023 (recovery, before Helene) and
##   2025-2026 (after Helene, also a dry water year) per pixel; along-river gradient and coastal (0-10 km) minus
##   upstream (25-40 km) per river.
## Part 4, drought sensitivity per zone: zone x season series ~ year + river's own qz3 (bb_water_years.csv; the
##   Waccasassa gage is tidally affected at low flow, so the mean qz3 of the other five rivers is its driver),
##   null by circular shift of the driver series (as test 2); coast minus upstream.
## Part 5, storms: leaf-on contrast after minus before for Idalia (2023-08-30; 2024 vs 2021-2022) and Helene
##   (2024-09-26; 2025-2026 vs 2021-2022 and vs 2024), per zone, ranked against the same contrast at every other year.
## Part 6, persistent loss: pixels whose 2019-2026 leaf-on NDMI and EVI anomalies are both below -0.05 (and -0.10),
##   share per 1 km bin, Spearman with river km per river.
## Outputs: data/bigbend/rd_*.csv; figures cff_outputs/regional/fR1_zone_series.png, fR2_phase_gradients.png,
##   fR3_storm_and_loss.png.
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(lmerTest) })
source(file.path("R", "palette.R")); source(file.path("R", "landsat_screen.R"))
set.seed(20261211)
minbin <- as.integer(Sys.getenv("CFF_RD_MINBIN", "10"))   # pixels per 1 km bin
nperm <- as.integer(Sys.getenv("CFF_N_PERM", "999")); nboot <- as.integer(Sys.getenv("CFF_N_BOOT", "199"))
mask <- Sys.getenv("CFF_BB_MASK"); stopifnot(mask %in% c("", "ccap", "fitwidth")); tag <- if (nzchar(mask)) paste0("_", mask) else ""
od <- file.path("data", "bigbend"); fd <- file.path("cff_outputs", "regional"); dir.create(fd, showWarnings = FALSE, recursive = TRUE)
out <- function(x, nm) fwrite(x, file.path(od, paste0("rd_", nm, tag, ".csv")))
rv_lev <- c("Aucilla", "Econfina", "Fenholloway", "Steinhatchee", "Suwannee", "Waccasassa"); nb <- setdiff(rv_lev, "Suwannee")
smp <- fread(file.path(od, paste0("bb_sample", tag, ".csv")))
obs <- readRDS(Sys.getenv("CFF_RD_OBS", file.path(od, "bb_obs_full.rds")))[pixel %in% smp$pixel]   # CFF_RD_OBS: test file
obs[, qa_pixel := as.integer(qa_pixel)]
cat(sprintf("%d observations of %d pixels from %d scenes (%s to %s)\n", nrow(obs), uniqueN(obs$pixel), uniqueN(obs$id), min(obs$date), max(obs$date)))

## ---- screen, season, calibrate per river and season ----
scr <- landsat_screened(obs, smp[, .(pixel, dist_line_m = dist_channel_m)]); ob <- scr$obs; rm(obs, scr); gc(verbose = FALSE)
ob[, season := fifelse(month %in% 5:9, "leaf-on", fifelse(month %in% c(12, 1, 2), "leaf-off", NA_character_))]
ob <- ob[!is.na(season)]
ob[, syear := fifelse(month == 12, year + 1L, year)]
cal <- list(); offs <- list()
for (rv in rv_lev) for (ss in c("leaf-on", "leaf-off")) {
  m <- if (ss == "leaf-on") 5:9 else c(12, 1, 2)
  x <- landsat_xcal(ob[river == rv & season == ss], indices = c("ndmi", "evi"), on_m = m)
  cal[[paste(rv, ss)]] <- x$obs; offs[[paste(rv, ss)]] <- x$offsets[, `:=`(river = rv, season = ss)]
}
ob <- rbindlist(cal); offs <- rbindlist(offs); rm(cal); gc(verbose = FALSE)
out(offs, "sensor_offsets")
print(dcast(offs[index == "ndmi"], river + season ~ platform, value.var = "offset"), digits = 3)
an <- ob[, .(n = .N, ndmi = median(ndmi), evi = median(evi)), by = .(pixel, river, season, year = syear)]
an <- an[year <= 2026 & !(season == "leaf-off" & year == 1984)]
rm(ob); gc(verbose = FALSE)
an <- merge(an, smp[, .(pixel, km, rkm_nhd)], by = "pixel")
cat("pixel-years per season:\n"); print(an[, .(pixel_years = .N, pixels = uniqueN(pixel), years = uniqueN(year)), by = .(season, river)])
lg <- melt(an, id.vars = c("pixel", "river", "season", "year", "km", "rkm_nhd"), measure.vars = c("ndmi", "evi"), variable.name = "index")
lg[, base := { b <- value[year %in% 1984:1995]; if (length(b) >= 4) median(b) else NA_real_ }, by = .(pixel, season, index)]
lg[, anom := value - base]
out(an, "pixel_annual")

## ---- Part 1: check against the leaf-on fetch ----
sen <- function(t, y, nmin) { ok <- is.finite(y); t <- t[ok]; y <- y[ok]; if (length(t) < nmin) return(NA_real_)
  k <- combn(length(t), 2); s <- (y[k[2, ]] - y[k[1, ]]) / (t[k[2, ]] - t[k[1, ]]); 10 * median(s) }
if (tag == "") {
  old <- fread(file.path(od, "bb_pixel_trends.csv"))
  new <- lg[season == "leaf-on", .(n96_17 = sen(year[year %in% 1996:2017], value[year %in% 1996:2017], 15),
                                    n96_12 = sen(year[year %in% 1996:2012], value[year %in% 1996:2012], 10),
                                    n13_24 = sen(year[year %in% 2013:2024], value[year %in% 2013:2024], 8)), by = .(pixel, index)]
  ck <- merge(old, new, by = c("pixel", "index"))
  ck <- ck[, .(pixels = .N, r_1996_2017 = cor(slope_1996_2017, n96_17, use = "complete"), r_1996_2012 = cor(slope_1996_2012, n96_12, use = "complete"),
               r_2013_2024 = cor(slope_2013_2024, n13_24, use = "complete"), med_diff_1996_2017 = median(n96_17 - slope_1996_2017, na.rm = TRUE)), by = index]
  cat("check against the leaf-on fetch (bb_pixel_trends.csv):\n"); print(ck, digits = 4); out(ck, "check_leafon")
}

## ---- Part 2: phases, both seasons ----
phases <- list(before_1984_1995 = c(1984, 1995, 8), decline_1996_2012 = c(1996, 2012, 10), after_2013_2026 = c(2013, 2026, 9))
pt <- lg[, c(lapply(phases, function(p) sen(year[year >= p[1] & year <= p[2]], value[year >= p[1] & year <= p[2]], p[3]))),
         by = .(pixel, river, season, index, km, rkm_nhd)]
pt <- melt(pt, id.vars = c("pixel", "river", "season", "index", "km", "rkm_nhd"), variable.name = "phase", value.name = "slope")[is.finite(slope)]
out(pt, "pixel_phase_slopes")
blk_perm <- function(k, v) { b <- k %/% 5; ub <- sample(unique(b)); o <- unlist(lapply(ub, function(u) which(b == u))); v[o] }
rho <- function(k, v) suppressWarnings(cor(k, v, method = "spearman"))
grad_test <- function(bins, key) {   # bins: river, km, y; along-river Spearman per river (0-40 km) and pooled neighbours
  res <- list(); nul <- list()
  for (rv in rv_lev) { z <- bins[river == rv & km < 40][order(km)]; if (nrow(z) < 10) next
    e <- rho(z$km, z$y); nn <- replicate(nperm, rho(z$km, blk_perm(z$km, z$y))); nul[[rv]] <- nn
    res[[rv]] <- data.table(river = rv, bins = nrow(z), rho = e, p_two = min(1, 2 * min(1 + sum(nn >= e), 1 + sum(nn <= e)) / (nperm + 1)),
                            coast_0_10 = median(z$y[z$km < 10]), up_25_40 = median(z$y[z$km >= 25])) }
  if (!length(res)) return(NULL)
  r <- rbindlist(res); k <- intersect(nb, names(nul))
  if (length(k) >= 3) { mn <- mean(r[river %in% k, rho]); nm <- rowMeans(do.call(cbind, nul[k]))
    r <- rbind(r, data.table(river = "neighbours (mean)", bins = sum(r[river %in% k, bins]), rho = mn,
                             p_two = min(1, 2 * min(1 + sum(nm >= mn), 1 + sum(nm <= mn)) / (nperm + 1)), coast_0_10 = NA, up_25_40 = NA)) }
  cbind(key, r)
}
pb <- pt[, .(y = median(slope), n = .N), by = .(river, season, index, phase, km)][n >= minbin]
g2 <- rbindlist(lapply(split(pb, by = c("season", "index", "phase"), drop = TRUE), function(d)
  grad_test(d, d[1, .(season, index, phase)])), fill = TRUE)
g2[, coast_minus_up := coast_0_10 - up_25_40]
out(g2, "phase_gradients")
options(width = 220)
print(g2[, .(season, index, phase, river, bins, rho = round(rho, 2), p = round(p_two, 3), coast = signif(coast_0_10, 2), up = signif(up_25_40, 2))])
ctl <- lmerControl(calc.derivs = FALSE)
jm <- list()
for (set in c("all six", "neighbours")) for (ss in c("leaf-on", "leaf-off")) for (ix in c("ndmi", "evi")) for (ph in names(phases)) {
  d <- pt[season == ss & index == ix & phase == ph & rkm_nhd < 40 & (set == "all six" | river != "Suwannee")]
  d[, `:=`(rkm_c = (rkm_nhd - 20) / 10, block = paste(river, floor(rkm_nhd / 5)))]
  m <- tryCatch(lmer(slope ~ rkm_c + (1 + rkm_c | river) + (1 | block), d, control = ctl), error = function(e) NULL); if (is.null(m)) next
  s <- summary(m)$coefficients
  bs <- if (set == "all six" && ph == "decline_1996_2012") tryCatch(bootMer(m, function(x) fixef(x)[["rkm_c"]], nsim = nboot, use.u = FALSE, type = "parametric")$t[, 1],
                                                                  error = function(e) NA_real_) else NA_real_
  jm[[length(jm) + 1]] <- data.table(set = set, season = ss, index = ix, phase = ph, pixels = nrow(d), gradient = s["rkm_c", "Estimate"], se = s["rkm_c", "Std. Error"],
    p = s["rkm_c", "Pr(>|t|)"], boot_lo = quantile(bs, 0.025, na.rm = TRUE), boot_hi = quantile(bs, 0.975, na.rm = TRUE),
    mean_at_20km = s["(Intercept)", "Estimate"], river_sd = attr(VarCorr(m)$river, "stddev")[["rkm_c"]])
}
jm <- rbindlist(jm); out(jm, "joint_model"); print(jm, digits = 3)

## ---- Part 3: level change against the 1984-1995 baseline ----
win <- list(drought_end_2008_2012 = 2008:2012, recovery_2019_2023 = 2019:2023, post_helene_2025_2026 = 2025:2026)
lv <- rbindlist(lapply(names(win), function(w) lg[year %in% win[[w]] & is.finite(anom), .(anom = mean(anom), years = .N),
                                                 by = .(pixel, river, season, index, km, rkm_nhd)][years >= ceiling(length(win[[w]]) / 2)][, window := w]))
out(lv, "pixel_levels")
lb <- lv[, .(y = median(anom), n = .N), by = .(river, season, index, window, km)][n >= minbin]
g3 <- rbindlist(lapply(split(lb, by = c("season", "index", "window"), drop = TRUE), function(d) grad_test(d, d[1, .(season, index, window)])), fill = TRUE)
g3[, coast_minus_up := coast_0_10 - up_25_40]
## coastal minus upstream interval: resample 1 km bins within each zone
g3[, c("cmu_lo", "cmu_hi") := { if (river %in% rv_lev) { z <- lb[river == .BY$river & season == .BY$season & index == .BY$index & window == .BY$window]
  bc <- z[km < 10, y]; bu <- z[km >= 25 & km < 40, y]
  b <- replicate(999, median(sample(bc, replace = TRUE)) - median(sample(bu, replace = TRUE))); as.list(quantile(b, c(0.025, 0.975))) } else list(NA_real_, NA_real_) },
  by = .(river, season, index, window)]
out(g3, "level_gradients")
print(g3[, .(season, index, window, river, rho = round(rho, 2), p = round(p_two, 3), coast = signif(coast_0_10, 2), up = signif(up_25_40, 2),
             cmu = signif(coast_minus_up, 2), lo = signif(cmu_lo, 2), hi = signif(cmu_hi, 2))])

## ---- zone series ----
lg[, zone := cut(rkm_nhd, c(0, 10, 25, 40), c("0-10 km", "10-25 km", "25-40 km"), right = FALSE)]
zs <- lg[!is.na(zone) & is.finite(anom), .(anom = median(anom), pixels = .N), by = .(river, season, index, zone, year)]
zs <- zs[, .SD[pixels >= 0.3 * max(pixels)], by = .(river, season, index, zone)]
out(zs, "zone_series")

## ---- Part 4: drought sensitivity per zone ----
wy <- fread(file.path(od, "bb_water_years.csv"))
reg <- wy[river %in% c("Aucilla", "Econfina", "Fenholloway", "Steinhatchee", "Suwannee"), .(qz3 = mean(qz3, na.rm = TRUE), qz = mean(qz, na.rm = TRUE)), by = wy]
drv <- rbind(wy[river != "Waccasassa", .(river, wy, qz, qz3)], reg[, .(river = "Waccasassa", wy, qz, qz3)])
## water years missing from a river's own record (Aucilla at Lamont has gaps before 2000) take the regional mean
drv <- merge(CJ(river = rv_lev, wy = reg$wy), drv, by = c("river", "wy"), all.x = TRUE)
drv <- merge(drv, reg[, .(wy, rqz = qz, rqz3 = qz3)], by = "wy")
drv[, own := is.finite(qz3)][own == FALSE, `:=`(qz = rqz, qz3 = rqz3)][, c("rqz", "rqz3") := NULL]
print(drv[wy >= 1984, .(own_record_years = sum(own), regional_fill = sum(!own)), by = river])
## leaf-on year y follows water year y (Oct y-1 to Sep y); leaf-off year y (Dec y-1 to Feb y) follows water year y-1
dz <- merge(zs, drv, by.x = "river", by.y = "river", allow.cartesian = TRUE)[year == wy + fifelse(season == "leaf-off", 1L, 0L)]
fitb <- function(d, x) { d <- d[is.finite(get(x))]; if (nrow(d) < 12) return(NA_real_); coef(lm(anom ~ year + get(x), d))[[3]] }
yrs <- sort(unique(drv$wy))
shift_null <- function(d, x, rv, ss) { s <- drv[river == rv][order(wy)]; v <- s[[x]]; k <- seq_len(length(v) - 1)
  vapply(k, function(i) { sv <- data.table(wy = s$wy, xs = c(tail(v, -i), head(v, i)))
    dd <- merge(d[, .(year, anom, wy = year - (ss == "leaf-off"))], sv, by = "wy")
    if (nrow(dd) < 12) NA_real_ else coef(lm(anom ~ year + xs, dd))[[3]] }, 0) }
ds <- dz[, { b <- fitb(.SD, "qz3"); nn <- shift_null(.SD, "qz3", .BY$river, .BY$season)
  .(qz3_coef = b, p_shift = (1 + sum(abs(nn) >= abs(b), na.rm = TRUE)) / (1 + sum(is.finite(nn))), years = .N) }, by = .(river, season, index, zone)]
ds <- merge(ds, dcast(ds, river + season + index ~ zone, value.var = "qz3_coef")[, .(river, season, index, coast_minus_up = `0-10 km` - `25-40 km`)],
            by = c("river", "season", "index"))
out(ds, "drought_sensitivity"); print(ds[order(season, index, river, zone)], digits = 2)

## ---- Part 5: storm contrasts (leaf-on) ----
zl <- zs[season == "leaf-on"]
contrast <- function(d, after, before) mean(d[year %in% after, anom]) - mean(d[year %in% before, anom])
st <- list(Idalia = list(after = 2024, before = 2021:2022), Helene_vs_pre_Idalia = list(after = 2025:2026, before = 2021:2022),
           Helene_vs_2024 = list(after = 2025:2026, before = 2024))
sc <- zl[, rbindlist(lapply(names(st), function(s) { a <- st[[s]]$after; b <- st[[s]]$before
  e <- contrast(.SD, a, b); gap <- min(a) - max(b)
  ## same layout shifted to every earlier year that keeps all of it in the record
  nn <- vapply(seq(min(year) + length(b) - 1 + gap, 2020), function(y0) { aa <- y0 + seq_along(a) - 1 + 0; bb <- (y0 - gap - length(b) + 1):(y0 - gap)
    if (all(c(aa, bb) %in% year)) contrast(.SD, aa, bb) else NA_real_ }, 0)
  data.table(storm = s, contrast = e, rank_p_low = if (is.finite(e)) (1 + sum(nn <= e, na.rm = TRUE)) / (1 + sum(is.finite(nn))) else NA_real_,
             n_null = sum(is.finite(nn))) })),
  by = .(river, index, zone)]
sc <- merge(sc, dcast(sc, river + index + storm ~ zone, value.var = "contrast")[, .(river, index, storm, coast_minus_up = `0-10 km` - `25-40 km`)],
            by = c("river", "index", "storm"))
out(sc, "storm_contrasts"); print(sc[order(storm, index, river, zone)], digits = 2)

## ---- Part 6: persistent loss ----
pl <- dcast(lv[season == "leaf-on" & window %in% c("recovery_2019_2023", "post_helene_2025_2026")][, .(anom = mean(anom)), by = .(pixel, river, km, rkm_nhd, index)],
            pixel + river + km + rkm_nhd ~ index, value.var = "anom")
pl[, `:=`(loss05 = ndmi < -0.05 & evi < -0.05, loss10 = ndmi < -0.10 & evi < -0.10)]
plb <- pl[is.finite(ndmi) & is.finite(evi), .(share05 = mean(loss05), share10 = mean(loss10), n = .N), by = .(river, km)][n >= minbin]
g6 <- rbind(grad_test(plb[, .(river, km, y = -share05)], data.table(threshold = "0.05")),
            grad_test(plb[, .(river, km, y = -share10)], data.table(threshold = "0.10")), fill = TRUE)   # sign: positive rho = more loss toward the mouth
g6[, `:=`(coast_0_10 = -coast_0_10, up_25_40 = -up_25_40)]   # back to shares
out(plb, "loss_bins"); out(g6, "loss_gradients")
print(pl[, .(pixels = .N, share05 = mean(loss05, na.rm = TRUE), share10 = mean(loss10, na.rm = TRUE),
             coast05 = mean(loss05[rkm_nhd < 10], na.rm = TRUE), up05 = mean(loss05[rkm_nhd >= 25 & rkm_nhd < 40], na.rm = TRUE)), by = river], digits = 2)
print(g6, digits = 2)

## ---- figures (main sample) ----
if (tag == "") {
  zc <- c("0-10 km" = CFF_CAT[["aqua"]], "10-25 km" = CFF_CAT[["orange"]], "25-40 km" = CFF_CAT[["blue"]])
  ev <- data.table(x = c(2016.67, 2023.66, 2024.74), lab = c("Hermine", "Idalia", "Helene"))
  z1 <- zs[index == "ndmi"][, river := factor(river, rv_lev)]
  dry <- wy[river == "Suwannee" & qz < -1 & wy >= 1984, .(wy)]
  pa <- ggplot(z1, aes(year, anom, colour = zone)) +
    geom_rect(data = dry, aes(xmin = wy - 0.5, xmax = wy + 0.5, ymin = -Inf, ymax = Inf), inherit.aes = FALSE, fill = "grey92") +
    geom_hline(yintercept = 0, colour = "grey60") + geom_vline(data = ev, aes(xintercept = x), colour = "grey45", linetype = 3) +
    geom_line(linewidth = 0.45) + facet_grid(season ~ river) + scale_colour_manual(values = zc, name = NULL) +
    scale_x_continuous(limits = c(1983.5, 2026.5), breaks = c(1990, 2000, 2010, 2020)) +
    labs(x = NULL, y = "NDMI anomaly from the pixel's 1984-1995 median",
         title = "Floodplain-forest NDMI on six Big Bend rivers, full Landsat record",
         caption = "Zone medians of pixel anomalies. Grey: Suwannee water years more than 1 SD below the 1951-1994 mean. Dotted: Hermine, Idalia, Helene.") +
    theme_classic(8) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"), legend.position = "top",
                             plot.caption = element_text(colour = CFF_INK2, hjust = 0))
  ggsave(file.path(fd, "fR1_zone_series.png"), pa, width = 12, height = 5.5, dpi = 200, bg = "white")
  g <- g2[river %in% c(rv_lev, "neighbours (mean)")][, `:=`(river = factor(river, rev(c(rv_lev, "neighbours (mean)"))),
    phase = factor(phase, names(phases), c("1984-1995", "1996-2012 (drought decade)", "2013-2026")))]
  g[, yy := as.numeric(river) + fifelse(index == "ndmi", 0.15, -0.15)]
  pb2 <- ggplot(g, aes(rho, yy, colour = index, shape = p_two < 0.05)) + geom_vline(xintercept = 0, colour = "grey60", linetype = 2) +
    geom_point(size = 2) + facet_grid(season ~ phase) + scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), name = "p < 0.05") +
    scale_y_continuous(breaks = seq_along(levels(g$river)), labels = levels(g$river)) +
    scale_colour_manual(values = CFF_INDEX[c("ndmi", "evi")], name = NULL) +
    labs(x = "Spearman of 1 km bin trend with river km, 0-40 km (positive: more decline toward the mouth)", y = NULL,
         title = "Along-river gradient of pixel trends by phase and season") +
    theme_classic(8) + theme(strip.background = element_blank(), legend.position = "top")
  ggsave(file.path(fd, "fR2_phase_gradients.png"), pb2, width = 10, height = 6, dpi = 200, bg = "white")
  s3 <- sc[zone == "0-10 km"][, `:=`(river = factor(river, rv_lev), storm = factor(storm, names(st), c("Idalia: 2024 vs 2021-22", "Helene: 2025-26 vs 2021-22", "Helene: 2025-26 vs 2024")))]
  pc <- ggplot(s3, aes(contrast, river, colour = index, shape = rank_p_low < 0.1)) + geom_vline(xintercept = 0, colour = "grey60", linetype = 2) +
    geom_point(size = 2, position = position_dodge(width = 0.5)) + facet_wrap(~ storm) +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), name = "rank p < 0.10") + scale_colour_manual(values = CFF_INDEX[c("ndmi", "evi")], name = NULL) +
    labs(x = "Leaf-on anomaly, after minus before (0-10 km zone)", y = NULL, title = "a  Storm contrasts at the coast") +
    theme_classic(8) + theme(strip.background = element_blank(), legend.position = "top")
  p6 <- plb[, river := factor(river, rv_lev)]
  pd <- ggplot(p6, aes(km + 0.5, share05)) + geom_col(fill = CFF_CAT[["orange"]], width = 0.9) + facet_wrap(~ river, nrow = 1, scales = "free_x") +
    labs(x = "River km from the mouth", y = "Share of pixels", title = "b  Persistent loss: 2019-2026 leaf-on NDMI and EVI both > 0.05 below the 1984-1995 median") +
    theme_classic(8) + theme(strip.background = element_blank())
  ggsave(file.path(fd, "fR3_storm_and_loss.png"), pc / pd, width = 11, height = 7, dpi = 200, bg = "white")
  cat("figures written to", fd, "\n")
}
cat("done\n")
