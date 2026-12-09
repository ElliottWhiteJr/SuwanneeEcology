## Annual Landsat composites around the 12 Light transects, and a first look at canopy trends
## (branch remote-sensing; after R/fetch_landsat.R).
##
## Screening of each observation: QA clear, not water, cloud, cloud shadow, dilated cloud or
## cirrus; all six reflectances within 0-1; blue reflectance <= CFF_LS_MAXBLUE (default 0.10;
## haze and cloud edges the QA word misses, e.g. 1984-05-05 flagged clear with red 0.63).
## Landsat 8/9 OLI is put on the TM/ETM+ scale with Roy et al. (2016) OLS coefficients
## (OLI -> ETM+, as in LandTrendr); CFF_LS_HARMONISE=0 turns this off.
## Indices: NDVI, NDMI (NIR, SWIR1), NBR (NIR, SWIR2) and tasseled-cap wetness (Crist 1985,
## reflectance factors). Composites: per-pixel median of screened observations in a season:
## leaf-on May-September (Taxodium is deciduous) and leaf-off December-February (December
## counted with the following year). CFF_LS_MONTHS overrides the leaf-on months ("5,6,7,8,9").
##
## Outputs (data/landsat/):
##   landsat_annual_pixel.csv     pixel x year x season: n observations and median indices
##   landsat_annual_transect.csv  transect x year x season x zone (within 30 m / 30-90 m / all):
##                                median of pixel composites, pixels with a composite
##   landsat_trends.csv           1996-2017 leaf-on Sen slope per pixel, summarised by transect
##                                (median, block-bootstrap interval over 90 m along-line bins)
##   landsat_trend_gradient.csv   Spearman of the transect slopes with river km
## Figures (cff_outputs/landsat/): fL1 leaf-on NDMI by transect and year, fL2 slope vs river km.
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
set.seed(20261209)
out <- file.path("data", "landsat"); figd <- file.path("cff_outputs", "landsat"); dir.create(figd, showWarnings = FALSE, recursive = TRUE)
maxblue <- as.numeric(Sys.getenv("CFF_LS_MAXBLUE", "0.10"))
harm <- Sys.getenv("CFF_LS_HARMONISE", "1") != "0"
on_m <- as.integer(strsplit(Sys.getenv("CFF_LS_MONTHS", "5,6,7,8,9"), ",")[[1]]); off_m <- c(12L, 1L, 2L)
t1 <- 1996; t2 <- 2017

obs <- readRDS(file.path(out, "landsat_obs.rds"))
px <- fread(file.path(out, "landsat_pixels.csv"))
tr <- fread(file.path("data", "light_transects.csv"))[, .(transect, name, reach, rkm = suppressWarnings(as.numeric(rkm)))]
## KN and KI lie side by side (rkm 31.2): 63 pixels are within 90 m of both lines and were read
## once per transect window. Keep one observation per pixel and scene, and give each shared
## pixel to the nearer line.
obs <- unique(obs, by = c("pixel", "id"))
setorder(px, pixel, dist_line_m); px <- px[!duplicated(pixel)]
n0 <- nrow(obs)

## ---- screening ----
sr <- c("blue", "green", "red", "nir08", "swir16", "swir22")
for (b in sr) set(obs, j = b, value = obs[[b]] * 2.75e-5 - 0.2)
obs <- obs[clear & !water & !cloud & !shadow & !cirrus & bitwAnd(qa_pixel, 2L) == 0L]
n1 <- nrow(obs)
ok <- Reduce(`&`, lapply(sr, function(b) obs[[b]] > 0 & obs[[b]] < 1)) & obs$blue <= maxblue
obs <- obs[ok]
cat(sprintf("observations: %d read, %d QA clear, %d after reflectance and haze screen (blue <= %.2f)\n", n0, n1, nrow(obs), maxblue))

## ---- OLI -> ETM+ (Roy et al. 2016, OLS; LandTrendr harmonisation) ----
if (harm) {
  slope <- c(blue = 0.8850, green = 0.9317, red = 0.9372, nir08 = 0.8339, swir16 = 0.8639, swir22 = 0.9165)
  itcp <- c(blue = 0.0183, green = 0.0123, red = 0.0123, nir08 = 0.0448, swir16 = 0.0306, swir22 = 0.0116)
  oli <- obs$platform %in% c("landsat-8", "landsat-9")
  for (b in sr) set(obs, i = which(oli), j = b, value = itcp[[b]] + slope[[b]] * obs[[b]][oli])
}

## ---- indices ----
obs[, `:=`(ndvi = (nir08 - red) / (nir08 + red), ndmi = (nir08 - swir16) / (nir08 + swir16),
           nbr = (nir08 - swir22) / (nir08 + swir22),
           tcw = 0.0315 * blue + 0.2021 * green + 0.3102 * red + 0.1594 * nir08 - 0.6806 * swir16 - 0.6109 * swir22)]
obs[, `:=`(month = as.integer(format(date, "%m")), year = as.integer(format(date, "%Y")))]
obs[, season := fifelse(month %in% on_m, "leaf_on", fifelse(month %in% off_m, "leaf_off", NA_character_))]
obs <- obs[!is.na(season)]
obs[season == "leaf_off" & month == 12L, year := year + 1L]

## ---- per-pixel annual composites ----
cp <- obs[, .(n_obs = .N, ndvi = median(ndvi), ndmi = median(ndmi), nbr = median(nbr), tcw = median(tcw),
              sensors = paste(sort(unique(sub("landsat-", "L", platform))), collapse = "")), by = .(pixel, year, season)]
cp <- merge(cp, px[, .(pixel, epsg, transect, section, dist_line_m, along_m, within30)], by = "pixel")
## Path/row 018/040 is delivered in UTM 16N, the others in 17N, and any scene covers one grid only.
## Each transect's primary grid is the one with the most leaf-on observations; the other grid
## (another orbit, other dates) is kept as an independent check, never pooled with it.
pg <- cp[season == "leaf_on", .(n = sum(n_obs)), by = .(transect, epsg)][order(transect, -n)][!duplicated(transect)]
cp[, grid := fifelse(epsg == pg$epsg[match(transect, pg$transect)], "primary", "secondary")]
fwrite(cp, file.path(out, "landsat_annual_pixel.csv"))

zone <- function(d) rbind(d[within30 == TRUE][, zone := "within30"], d[within30 == FALSE][, zone := "30to90"], copy(d)[, zone := "all90"])
ct <- zone(cp)[, .(pixels = .N, obs_per_pixel = median(n_obs), ndvi = median(ndvi), ndmi = median(ndmi), nbr = median(nbr),
                   tcw = median(tcw)), by = .(transect, grid, epsg, year, season, zone)]
ct <- merge(ct, tr, by = "transect")
## a transect-year counts only if most of its pixels have a composite (partial scenes, SLC-off gaps)
npx <- px[, .(n_pixels = .N, n_within30 = sum(within30)), by = .(transect, epsg)]
ct <- merge(ct, npx, by = c("transect", "epsg"))
ct[, coverage := pixels / fifelse(zone == "within30", n_within30, fifelse(zone == "30to90", n_pixels - n_within30, n_pixels))]
setorder(ct, -rkm, grid, season, zone, year)
fwrite(ct, file.path(out, "landsat_annual_transect.csv"))

## ---- 1996-2017 leaf-on trend per pixel (Sen slope; >= 12 years with a composite) ----
sen <- function(y, x) { k <- combn(length(x), 2); s <- (y[k[2, ]] - y[k[1, ]]) / (x[k[2, ]] - x[k[1, ]]); median(s) }
pt <- cp[season == "leaf_on" & year >= t1 & year <= t2]
pt <- pt[, if (.N >= 12) .(n_years = .N, slope_ndmi = sen(ndmi, year), slope_ndvi = sen(ndvi, year), slope_tcw = sen(tcw, year)),
         by = .(pixel, grid, transect, section, dist_line_m, along_m, within30)]
pt[, bin := paste(section, floor(along_m / 90))]   # 90 m along-line bins as bootstrap blocks
bb <- function(d, v, B = 2000) {                    # median of pixel slopes, blocks resampled
  bl <- split(d[[v]], d$bin); est <- median(d[[v]])
  bs <- replicate(B, median(unlist(bl[sample(length(bl), replace = TRUE)])))
  c(est = est, lo = unname(quantile(bs, 0.025)), hi = unname(quantile(bs, 0.975)), blocks = length(bl), pixels = nrow(d)) }
tt <- rbindlist(lapply(c("within30", "all90"), function(z) {
  d0 <- if (z == "within30") pt[within30 == TRUE] else pt
  rbindlist(lapply(split(d0, paste(d0$transect, d0$grid)), function(d) {
    r <- lapply(c("slope_ndmi", "slope_ndvi", "slope_tcw"), function(v) bb(d, v))
    data.table(transect = d$transect[1], grid = d$grid[1], zone = z, index = c("ndmi", "ndvi", "tcw"),
               slope_per_decade = 10 * sapply(r, `[`, "est"), lo95 = 10 * sapply(r, `[`, "lo"), hi95 = 10 * sapply(r, `[`, "hi"),
               blocks = sapply(r, `[`, "blocks"), pixels = sapply(r, `[`, "pixels"), median_years = median(d$n_years)) })) }))
tt <- merge(tt, tr, by = "transect"); setorder(tt, grid, zone, index, -rkm)
fwrite(tt, file.path(out, "landsat_trends.csv"))
gr <- tt[grid == "primary", { s <- suppressWarnings(cor.test(slope_per_decade, rkm, method = "spearman", exact = FALSE))
  .(rho = unname(s$estimate), p = s$p.value, n = .N) }, by = .(zone, index)]
## check: the same transects' slopes from the other grid (other orbit and dates)
ag <- dcast(tt, transect + zone + index ~ grid, value.var = "slope_per_decade")
if ("secondary" %in% names(ag)) {
  ag <- ag[!is.na(secondary)]
  cat("\nPrimary vs secondary grid slopes (transects imaged on both):\n")
  print(ag[zone == "all90" & index == "ndmi"], digits = 3)
  gr <- merge(gr, ag[, .(grids_r = cor(primary, secondary), grids_n = .N), by = .(zone, index)], by = c("zone", "index"), all.x = TRUE)
}
fwrite(gr, file.path(out, "landsat_trend_gradient.csv"))
cat("\n1996-2017 leaf-on Sen slope per decade (median of pixels), by transect, upstream to coast:\n")
print(dcast(tt[index == "ndmi" & grid == "primary"], transect + rkm ~ zone, value.var = "slope_per_decade")[order(-rkm)], digits = 3)
cat("\nSpearman of transect slope with river km (positive = more decline toward the mouth):\n"); print(gr, digits = 2)

## ---- figures ----
th <- theme_classic(base_size = 10) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))
f1 <- ct[season == "leaf_on" & zone == "all90" & grid == "primary" & coverage >= 0.5]
f1[, lab := factor(sprintf("%s (%s, rkm %.1f)", transect, name, rkm), levels = unique(f1[order(-rkm)][, sprintf("%s (%s, rkm %.1f)", transect, name, rkm)]))]
g1 <- ggplot(f1, aes(year, ndmi)) + annotate("rect", xmin = t1, xmax = t2, ymin = -Inf, ymax = Inf, fill = "grey93") +
  geom_vline(xintercept = 2016.67, linetype = 3, colour = "grey40") +
  geom_line(colour = "#2b6a99", linewidth = 0.5) + geom_point(aes(size = obs_per_pixel), colour = "#2b6a99", shape = 16, alpha = 0.7) +
  scale_size_area("Observations\nper pixel", max_size = 2.2) + facet_wrap(~ lab, ncol = 3) +
  labs(x = NULL, y = "Leaf-on NDMI (median of pixels within 90 m)",
       title = "Leaf-on canopy moisture index at the twelve Light et al. transects, 1984-2024",
       subtitle = "Grey: 1996-2017 between surveys. Dotted: Hurricane Hermine (2016-09). Years with composites for >= 50% of pixels.") + th
ggsave(file.path(figd, "fL1_ndmi_by_transect.png"), g1, width = 10, height = 9, dpi = 200, bg = "white")
f2 <- tt[index == "ndmi" & grid == "primary"]
g2 <- ggplot(f2, aes(rkm, slope_per_decade, colour = zone)) + geom_hline(yintercept = 0, linetype = 2) +
  geom_pointrange(aes(ymin = lo95, ymax = hi95), position = position_dodge(width = 2.5), size = 0.3) +
  geom_text(data = f2[zone == "all90"], aes(label = transect), vjust = -1.1, size = 3, colour = "black") +
  scale_colour_manual(NULL, values = c(all90 = "#2b6a99", within30 = "#d4793a"), labels = c(all90 = "within 90 m", within30 = "within 30 m")) +
  labs(x = "Distance from the river mouth (rkm)", y = "NDMI trend 1996-2017 (per decade)",
       title = "Leaf-on NDMI trend between surveys along the river",
       subtitle = "Median of pixel Sen slopes; 95% intervals from 90 m along-line block bootstrap") + th
ggsave(file.path(figd, "fL2_trend_vs_rkm.png"), g2, width = 7, height = 4.5, dpi = 200, bg = "white")
cat("figures in", figd, "\n")
