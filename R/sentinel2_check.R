## Sentinel-2 (10 m) check on the Landsat results at the 12 Light transects: mixed pixels, belt vs pixel, the
## ground link at 10 m, and the recovery-phase trends.
##
##   Rscript R/sentinel2_check.R
## After R/fetch_sentinel2.R, R/rs_ground_link.R (writes rs_belt_s2cells.csv and rs_trees_s2cells.csv, the belts
## and trees on the 10 m grid) and R/landsat_composites.R. CFF_N_PERM (999).
## Screening: scene classification (SCL) vegetation, bare soil or water (4, 5, 6); blue (B02) reflectance <= 0.10;
## reflectance = (DN - offset) / 10000 with offset 1000 from processing baseline 04.00. Indices: NDMI from B8A and
## B11 (20 m bands sampled at the 10 m cell), EVI from B02/B04/B08 (10 m), MNDWI from B03 and B11. Per cell:
## leaf-on (May-Sep) annual medians (>= 3 observations), and the share of screened observations classed water.
## Sentinel-2 starts in 2016 (dense from 2018), after the 1996-2017 resurvey interval, so it cannot measure
## the change Landsat measured; it checks what the 30 m pixels contain and whether 10 m resolves the ground.
## Q1 Mixed pixels: each 30 m Landsat pixel (primary grid, centres on multiples of 30 m) holds nine 10 m cells,
##    those on its edge shared half / half (cell centres fall on the Landsat pixel edges); per pixel: the
##    weighted share of cells that are water in >= 50% of observations, and the spread (SD) of the cells' 2018-2020
##    median NDMI and EVI. Within LK and DM: pixel water share vs the pixel's Landsat 1996-2017 NDMI trend (test 3).
## Q2 Belt vs pixel: for every Landsat pixel crossed by the Light belt, the belt-weighted mean of its 10 m cells
##    against the mean of all its cells (2018-2020 medians): correlation across pixels and median difference.
## Q3 Ground at 10 m vs 30 m: 10 m cells with >= 20 m2 of belt (Light: 1996 basal area; resurvey MS/TK/LK: live
##    basal area at t2, its change since 1996 and stem mortality) against 2018-2020 median NDMI/EVI; mean of the
##    per-transect Spearman correlations, null by circular shift along each line; the same on the 30 m cells of
##    R/rs_ground_link.R (>= 60 m2 of belt) with Landsat 2018-2020 composites.
## Q4 Recovery: Sen slope per decade of the leaf-on annual median 2017-2024, transect medians for the belt cells
##    and for all cells within 90 m, against the Landsat 2017-2024 slopes of the same transects; Spearman with rkm.
## Outputs: data/sentinel2/s2_cell_annual.csv, s2_pixel_mix.csv, s2_tests.csv, s2_transect_trends.csv;
## figure cff_outputs/landsat/fS1_sentinel2.png.
suppressPackageStartupMessages({ library(data.table); library(sf); library(ggplot2); library(patchwork) })
source(file.path("R", "palette.R"))   # shared colour-blind-safe palette
sf_use_s2(FALSE); set.seed(20261212)
nperm <- as.integer(Sys.getenv("CFF_N_PERM", "999"))
od <- file.path("data", "sentinel2"); ld <- file.path("data", "landsat"); fd <- file.path("cff_outputs", "landsat")
obs <- readRDS(file.path(od, "s2_obs.rds")); cells <- fread(file.path(od, "s2_cells.csv"))
rk <- fread(file.path("data", "light_transects.csv"), colClasses = list(character = "rkm"))[nchar(transect) == 2 & grepl("^[0-9.]+$", rkm), .(transect, rkm = as.numeric(rkm))]

## ---- screening, indices, annual medians ----
obs[, off := fifelse(as.numeric(baseline) >= 4, 1000, 0)]
for (b in c("B02", "B03", "B04", "B08", "B8A", "B11", "B12")) set(obs, j = b, value = (obs[[b]] - obs$off) / 1e4)
n0 <- nrow(obs); obs <- obs[SCL %in% 4:6 & B02 <= 0.10 & B02 > 0]
cat(sprintf("observations: %d read, %d kept (SCL 4-6, blue <= 0.10)\n", n0, nrow(obs)))
obs[, `:=`(ndmi = (B8A - B11) / (B8A + B11), evi = 2.5 * (B08 - B04) / (B08 + 6 * B04 - 7.5 * B02 + 1), mndwi = (B03 - B11) / (B03 + B11),
           year = as.integer(format(date, "%Y")), water = SCL == 6)]
wfreq <- obs[, .(n_obs = .N, water_freq = mean(water), mndwi_med = median(mndwi)), by = .(cell, transect)]
an <- obs[SCL %in% 4:5, .(n = .N, ndmi = median(ndmi), evi = median(evi)), by = .(cell, transect, year)][n >= 3]
fwrite(an, file.path(od, "s2_cell_annual.csv"))
cat("cell-years by year:\n"); print(an[, .N, by = year][order(year)])
base <- an[year %in% 2018:2020, .(ndmi = median(ndmi), evi = median(evi), years = .N), by = .(cell, transect)]
cc <- merge(cells, merge(wfreq, base, by = c("cell", "transect"), all.x = TRUE), by = c("cell", "transect"))

wvar <- function(x, w) { ok <- is.finite(x); x <- x[ok]; w <- w[ok]; if (sum(w) <= 1) return(NA_real_); m <- sum(w * x) / sum(w); sum(w * (x - m)^2) / sum(w) }
## ---- Q1 mixed pixels: 10 m cells to 30 m Landsat pixels with overlap weights ----
ov <- function(v) { m <- (v - 15) %% 30
  ## a cell centred on a pixel edge (v - 15 divisible by 30) is shared between the two pixels
  rbind(data.table(c = v, p = fifelse(m == 0, v - 15, round(v / 30) * 30), w = fifelse(m == 0, 0.5, 1)),
        data.table(c = v[m == 0], p = v[m == 0] + 15, w = 0.5)) }
mx <- ov(unique(cc$x)); my <- ov(unique(cc$y))
cp <- merge(merge(cc, mx, by.x = "x", by.y = "c", allow.cartesian = TRUE), my, by.x = "y", by.y = "c", allow.cartesian = TRUE, suffixes = c("x", "y"))
cp[, `:=`(w = wx * wy, pixel = sprintf("32617_%.0f_%.0f", px, py))]
lp <- fread(file.path(ld, "landsat_pixels.csv"))[epsg == 32617]
lp <- lp[order(dist_line_m)][!duplicated(pixel)]
pm <- cp[pixel %in% lp$pixel, .(cover = sum(w), water_share = sum(w * (water_freq >= 0.5), na.rm = TRUE) / sum(w),
                                 ndmi_sd = sqrt(wvar(ndmi, w)), evi_sd = sqrt(wvar(evi, w)), ndmi_s2 = weighted.mean(ndmi, w, na.rm = TRUE),
                                 evi_s2 = weighted.mean(evi, w, na.rm = TRUE)), by = pixel][cover >= 8]
pm <- merge(lp[, .(pixel, transect, dist_line_m, within30)], pm, by = "pixel")
fwrite(pm, file.path(od, "s2_pixel_mix.csv"))
pmx <- merge(pm[, .(px30 = sum(within30), water_any = mean(water_share[within30] > 0), water_mean = mean(water_share[within30]),
                    ndmi_sd = median(ndmi_sd[within30], na.rm = TRUE), evi_sd = median(evi_sd[within30], na.rm = TRUE)), by = transect], rk, by = "transect")[order(-rkm)]
cat("Q1 pixels within 30 m: share with any water cell, mean water share, median within-pixel SD:\n"); print(pmx, digits = 3)
ph <- fread(file.path(ld, "landsat_pixel_hydro.csv"))[index == "ndmi"]
q1 <- merge(pm, ph[, .(pixel, slope_1996_2017, hydroperiod)], by = "pixel")
res <- list()
res$q1 <- rbindlist(lapply(c("LK", "DM", "SN", "SH", "BC", "TK"), function(t) { d <- q1[transect == t & is.finite(slope_1996_2017)]
  data.table(question = "Q1", what = paste(t, "pixel water share vs Landsat NDMI trend 1996-2017 (Spearman)"), n = nrow(d),
             estimate = if (nrow(d) > 4 && sd(d$water_share) > 0) cor(d$water_share, d$slope_1996_2017, method = "spearman") else NA_real_,
             extra = mean(d$water_share > 0)) }))
res$q1b <- data.table(question = "Q1", what = "within-pixel NDMI SD vs rkm across transects (Spearman of transect medians)", n = nrow(pmx),
                      estimate = cor(pmx$ndmi_sd, pmx$rkm, method = "spearman"), extra = NA)

## ---- Q2 belt vs pixel ----
bl <- fread(file.path(ld, "rs_belt_s2cells.csv"))[set == "light"][, cell := sprintf("s2_%.0f_%.0f", x, y)]
bp <- merge(cp[, .(cell, pixel, w, ndmi, evi)], bl[, .(cell, belt_m2)], by = "cell", all.x = TRUE)[, belt_m2 := fifelse(is.na(belt_m2), 0, belt_m2)]
q2 <- bp[pixel %in% lp$pixel, .(belt = sum(belt_m2 * w), ndmi_belt = weighted.mean(ndmi, belt_m2 * w, na.rm = TRUE), ndmi_pix = weighted.mean(ndmi, w, na.rm = TRUE),
                                evi_belt = weighted.mean(evi, belt_m2 * w, na.rm = TRUE), evi_pix = weighted.mean(evi, w, na.rm = TRUE)), by = pixel][belt >= 60]
q2 <- merge(q2, lp[, .(pixel, transect)], by = "pixel")
res$q2 <- rbindlist(lapply(c("ndmi", "evi"), function(ix) { b <- q2[[paste0(ix, "_belt")]]; p <- q2[[paste0(ix, "_pix")]]; ok <- is.finite(b) & is.finite(p)
  wt <- q2[ok, .(r = if (.N > 5) cor(get(paste0(ix, "_belt")), get(paste0(ix, "_pix"))) else NA_real_), by = transect]
  data.table(question = "Q2", what = paste(ix, c("belt vs whole pixel: r across all belt pixels", "belt minus pixel: median", "belt vs pixel: median within-transect r")),
             n = sum(ok), estimate = c(cor(b[ok], p[ok]), median(b[ok] - p[ok]), median(wt$r, na.rm = TRUE)), extra = NA) }))

## ---- Q3 ground at 10 m vs 30 m ----
ln <- st_read(file.path("data", "rs_aoi", "rs_transects.geojson"), quiet = TRUE); ln <- st_transform(ln, 32617)
ln$len <- as.numeric(st_length(ln)); so <- as.data.table(st_drop_geometry(ln))[, .(section, off = cumsum(c(0, head(len, -1)))), by = transect]
trees <- fread(file.path(ld, "rs_trees_s2cells.csv"))[, cell := sprintf("s2_%.0f_%.0f", s2x, s2y)]
mk_cells <- function(set_name) { b <- fread(file.path(ld, "rs_belt_s2cells.csv"))[set == set_name][, cell := sprintf("s2_%.0f_%.0f", x, y)]
  b <- b[, .(belt_m2 = sum(belt_m2), d_mid = weighted.mean(d_mid, belt_m2), section = section[which.max(belt_m2)]), by = .(transect, cell)]
  b <- merge(b, so, by = c("transect", "section"), all.x = TRUE)[is.na(off), off := 0][, pos := d_mid + off]; b }
g10l <- merge(mk_cells("light"), trees[set == "light", .(ba1996 = sum(ba1)), by = .(transect, cell)], by = c("transect", "cell"), all.x = TRUE)[is.na(ba1996), ba1996 := 0]
g10s <- merge(mk_cells("survey"), trees[set == "survey", .(ba_t2 = sum(ba2, na.rm = TRUE), ba_t1 = sum(ba1), mortality = mean(status == "dead")), by = .(transect, cell)], by = c("transect", "cell"))
g10s[, ba_change := ba_t2 / ba_t1 - 1]
g10l[, ba1996 := ba1996 / belt_m2 * 1e4]; g10s[, `:=`(ba_t2 = ba_t2 / belt_m2 * 1e4)]
g10l <- merge(g10l[belt_m2 >= 20], base, by = c("cell", "transect")); g10s <- merge(g10s[belt_m2 >= 20], base, by = c("cell", "transect"))
rc <- fread(file.path(ld, "rs_cells.csv"))
la <- fread(file.path(ld, "landsat_annual_pixel.csv"))[season == "leaf_on" & year %in% 2018:2020, .(ndmi = median(ndmi), evi = median(evi)), by = pixel]
g30 <- merge(rc[belt_m2 >= 60], la, by = "pixel")
g30[, ba1996 := ba_m2_ha]; g30[, `:=`(ba_t2 = ba_t2 / pmax(belt_survey_m2, 1) * 1e4, ba_change = obs_change)]
circ <- function(d, xv, yv, minn = 8) {          # mean per-transect Spearman, circular-shift null
  d <- d[is.finite(get(xv)) & is.finite(get(yv))][order(transect, pos)]
  sp <- split(d, d$transect); sp <- sp[vapply(sp, nrow, 1L) >= minn & vapply(sp, function(z) sd(z[[xv]]) > 0 & sd(z[[yv]]) > 0, TRUE)]
  if (!length(sp)) return(c(NA, NA, 0))
  stat <- function(sh) mean(mapply(function(z, k) { y <- z[[yv]]; n <- length(y); cor(z[[xv]], y[(seq_len(n) + k - 1) %% n + 1], method = "spearman") }, sp, sh))
  e <- stat(rep(0L, length(sp))); nl <- replicate(nperm, stat(vapply(sp, function(z) sample(seq_len(nrow(z)) - 1L, 1), 1L)))
  c(e, (1 + sum(abs(nl) >= abs(e))) / (nperm + 1), length(sp)) }
for (ix in c("ndmi", "evi")) {
  for (gv in list(c("g10l", "ba1996", "10 m, Light 1996 basal area"), c("g10s", "ba_t2", "10 m, resurvey live basal area t2"),
                  c("g10s", "ba_change", "10 m, resurvey basal-area change"), c("g10s", "mortality", "10 m, resurvey mortality"),
                  c("g30", "ba1996", "30 m, Light 1996 basal area"), c("g30", "ba_t2", "30 m, resurvey live basal area t2"),
                  c("g30", "ba_change", "30 m, resurvey basal-area change"), c("g30", "mortality", "30 m, resurvey mortality"))) {
    d <- get(gv[1]); if (gv[1] == "g30" && gv[2] != "ba1996") d <- d[transect %in% c("MS", "TK", "LK")]
    r <- circ(d, gv[2], ix)
    res[[paste("q3", ix, gv[3])]] <- data.table(question = "Q3", what = paste(ix, "~", gv[3]), n = sum(is.finite(d[[gv[2]]]) & is.finite(d[[ix]])),
                                                estimate = r[1], p = r[2], extra = r[3]) } }

## ---- Q4 recovery trends 2017-2024 ----
sen <- function(t, y) { ok <- is.finite(y); t <- t[ok]; y <- y[ok]; if (length(t) < 5) return(NA_real_)
  k <- combn(length(t), 2); 10 * median((y[k[2, ]] - y[k[1, ]]) / (t[k[2, ]] - t[k[1, ]])) }
s2s <- an[year %in% 2017:2024, .(ndmi = sen(year, ndmi), evi = sen(year, evi)), by = .(cell, transect)]
s2s <- merge(s2s, cells[, .(cell, transect, dist_line_m)], by = c("cell", "transect"))
s2s <- merge(s2s, bl[, .(belt_m2 = sum(belt_m2)), by = .(transect, cell)], by = c("transect", "cell"), all.x = TRUE)
la2 <- fread(file.path(ld, "landsat_annual_pixel.csv"))[season == "leaf_on" & grid == "primary" & year %in% 2017:2024]
la2 <- la2[order(dist_line_m)][!duplicated(paste(pixel, year))][, .(ndmi = sen(year, ndmi), evi = sen(year, evi)), by = .(pixel, transect)]
tt <- merge(merge(s2s[, .(s2_all_ndmi = median(ndmi, na.rm = TRUE), s2_all_evi = median(evi, na.rm = TRUE)), by = transect],
                  s2s[belt_m2 >= 20, .(s2_belt_ndmi = median(ndmi, na.rm = TRUE), s2_belt_evi = median(evi, na.rm = TRUE), belt_cells = .N), by = transect], by = "transect"),
            merge(la2[, .(ls_ndmi = median(ndmi, na.rm = TRUE), ls_evi = median(evi, na.rm = TRUE)), by = transect], rk, by = "transect"), by = "transect")[order(-rkm)]
fwrite(tt, file.path(od, "s2_transect_trends.csv")); print(tt, digits = 2)
for (v in c("s2_all_ndmi", "s2_belt_ndmi", "ls_ndmi", "s2_all_evi", "s2_belt_evi", "ls_evi"))
  res[[paste("q4", v)]] <- data.table(question = "Q4", what = paste(v, "2017-2024 slope vs rkm (Spearman)"), n = nrow(tt), estimate = cor(tt[[v]], tt$rkm, method = "spearman"),
                                      p = cor.test(tt[[v]], tt$rkm, method = "spearman", exact = FALSE)$p.value, extra = NA)
for (ix in c("ndmi", "evi")) res[[paste("q4c", ix)]] <- data.table(question = "Q4", what = paste(ix, "S2 belt vs Landsat transect slope (Spearman)"), n = nrow(tt),
  estimate = cor(tt[[paste0("s2_belt_", ix)]], tt[[paste0("ls_", ix)]], method = "spearman"), extra = NA)
out <- rbindlist(res, fill = TRUE); fwrite(out, file.path(od, "s2_tests.csv"))
options(width = 200); print(out, digits = 3)

## ---- figure ----
f1 <- merge(pm[within30 == TRUE], rk, by = "transect")[, transect := factor(transect, rk[order(-rkm), transect])]
ga <- ggplot(f1, aes(transect, water_share)) + geom_boxplot(outlier.size = 0.6, fill = "grey92") +
  labs(x = NULL, y = "Share of the 30 m pixel that is water\n(10 m cells classed water >= 50%)", title = "a  Open water inside Landsat pixels (within 30 m)") + theme_classic(9)
gb <- ggplot(q2, aes(ndmi_pix, ndmi_belt)) + geom_abline(linetype = 2, colour = "grey50") + geom_point(size = 0.8, colour = CFF_CAT[["blue"]], alpha = 0.6) +
  labs(x = "NDMI, whole 30 m pixel (10 m cells)", y = "NDMI, belt cells only", title = "b  Belt vs pixel, 2018-2020") + theme_classic(9)
q3 <- out[question == "Q3"][, `:=`(res = sub(" ~.*", "", what), metric = sub("^[a-z]+ ~ ", "", what))]
gc <- ggplot(q3, aes(estimate, metric, colour = res)) + geom_vline(xintercept = 0, linetype = 2, colour = "grey50") + geom_point(size = 2) +
  geom_text(aes(label = ifelse(p < 0.05, "*", "")), nudge_y = 0.25, show.legend = FALSE) +
  scale_colour_manual(values = CFF_INDEX[c("ndmi", "evi")], name = NULL) +
  labs(x = "Mean within-transect Spearman (* p < 0.05, circular shift)", y = NULL, title = "c  Ground vs index at 10 m and 30 m") + theme_classic(9) + theme(legend.position = "top")
tl4 <- melt(tt, id.vars = c("transect", "rkm"), measure.vars = c("s2_belt_ndmi", "s2_all_ndmi", "ls_ndmi"))
gd <- ggplot(tl4, aes(rkm, value, colour = variable)) + geom_hline(yintercept = 0, colour = "grey60") + geom_point(size = 1.8) +
  scale_colour_manual(values = c(s2_belt_ndmi = CFF_CAT[["orange"]], s2_all_ndmi = CFF_CAT[["aqua"]], ls_ndmi = CFF_CAT[["blue"]]), labels = c("S2 belt", "S2 within 90 m", "Landsat within 90 m"), name = NULL) +
  labs(x = "River km", y = "NDMI trend 2017-2024 (per decade)", title = "d  Recovery-phase trend, 10 m vs 30 m") + theme_classic(9) + theme(legend.position = "top")
ggsave(file.path(fd, "fS1_sentinel2.png"), (ga | gb) / (gc | gd), width = 11, height = 8, dpi = 200); cat("wrote", file.path(fd, "fS1_sentinel2.png"), "\n")
