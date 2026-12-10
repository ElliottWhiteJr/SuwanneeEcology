## Methods figure for the ground-to-pixel analysis (branch rs-ground-link; after R/rs_ground_link.R
## and R/rs_maps.R). Writes cff_outputs/landsat/fM0_methods.png:
##   a  scaling the survey to pixels at TK: belt (5 m, west side), 1996 trees at their distance
##      and side, and the 30 m Landsat cells shaded by Taxodium share of basal area
##   b  cross-sensor calibration: Landsat 8 minus Landsat 7 leaf-on NDMI, same pixel and year
##      (2013-2016), native reflectance and after the Roy et al. harmonisation; the local offset
##      moves the native median to 0
##   c  one cell's NDMI observations by day of year in the two periods, with the two-harmonic
##      seasonal curves (seasonal range and peak)
##   d  the same cell's leaf-on annual medians with the 1996-2017 Sen slope and the two periods
suppressPackageStartupMessages({ library(data.table); library(sf); library(ggplot2); library(patchwork) })
source(file.path("R", "palette.R"))   # shared colour-blind-safe palette
source(file.path("R", "landsat_screen.R"))
out <- file.path("data", "landsat"); figd <- file.path("cff_outputs", "landsat"); utm <- 32617; cs <- 30
cells <- fread(file.path(out, "rs_cells.csv")); curves <- fread(file.path(out, "rs_cell_curves.csv"))
th <- theme_classic(base_size = 9) + theme(plot.title = element_text(face = "bold", size = 9.5), plot.subtitle = element_text(size = 7.5, colour = "grey30"),
  legend.title = element_text(size = 7.5), legend.text = element_text(size = 7))
col_p <- CFF_PERIOD

## ---- a: TK belt, trees, cells ----
ln <- st_transform(st_read(file.path("data", "rs_aoi", "rs_transects.geojson"), quiet = TRUE), utm)
g <- ln[ln$transect == "TK", ]; xy <- st_coordinates(g)[, 1:2]
mk <- fread(file.path("data", "light_transect_markers.csv"))[transect == "TK"]; d <- sort(mk$dist_m)
stopifnot(length(d) == nrow(xy))
lt <- fread(file.path("data", "light_trees.csv"))[transect == "TK" & live == TRUE]
j <- pmin(pmax(findInterval(lt$dist_m, d, all.inside = TRUE), 1), length(d) - 1)
v <- xy[j + 1, , drop = FALSE] - xy[j, , drop = FALSE]; L <- sqrt(rowSums(v^2)); u <- v / L
f <- (lt$dist_m - d[j]) / (d[j + 1] - d[j]); p <- xy[j, , drop = FALSE] + v * f
nx <- -u[, 2]; ny <- u[, 1]; sg <- sign(nx * -1)          # side "w": normal turned west
lt[, `:=`(x = p[, 1] + sg * nx * 2.5, y = p[, 2] + sg * ny * 2.5)]
## pick the side whose centroid lies west of the line
bw <- st_buffer(st_sfc(st_linestring(xy), crs = utm), 5, singleSide = TRUE, endCapStyle = "FLAT")
be <- st_buffer(st_sfc(st_linestring(xy), crs = utm), -5, singleSide = TRUE, endCapStyle = "FLAT")
belt <- if (st_coordinates(st_centroid(bw))[1] < st_coordinates(st_centroid(be))[1]) bw else be
bxy <- as.data.table(st_coordinates(belt))[, .(x = X, y = Y)]
ck <- cells[transect == "TK" & belt_m2 > 0]
lt[, taxodium := fifelse(code == "taxdis", "Taxodium distichum", "other species")]
pick <- ck[!is.na(ndmi_range_early) & !is.na(ndmi_range_late) & belt_m2 >= 60][order(-tax_share, -belt_m2)][1]
## zoom: the example cell and its neighbours along the line
x0 <- pick$cx - 45; y0 <- pick$cy - 45; win <- 90
zc <- ck[abs(cx - pick$cx) <= 45 & abs(cy - pick$cy) <= 45]
pa <- ggplot() +
  geom_tile(data = zc, aes(cx - x0, cy - y0, fill = tax_share), width = cs, height = cs, colour = "grey35", linewidth = 0.3) +
  geom_tile(data = pick, aes(cx - x0, cy - y0), width = cs, height = cs, fill = NA, colour = "black", linewidth = 1.1) +
  geom_polygon(data = bxy, aes(x - x0, y - y0), fill = CFF_CAT[["yellow"]], alpha = 0.55, colour = CFF_INK2, linewidth = 0.2) +
  geom_path(data = data.table(x = xy[, 1], y = xy[, 2]), aes(x - x0, y - y0), linewidth = 0.5, linetype = "22") +
  geom_point(data = lt, aes(x - x0, y - y0, colour = taxodium, size = ba_m2), alpha = 0.9) +
  geom_label(data = zc, aes(cx - x0 + 13, cy - y0 + 12, label = sprintf("%.0f m\u00b2", belt_m2)), size = 2.1, hjust = 1, vjust = 1,
             label.size = 0, fill = alpha("white", 0.75), label.padding = unit(0.08, "lines")) +
  scale_size_area("1996 basal\narea (m\u00b2)", max_size = 4, breaks = c(0.05, 0.2, 0.5)) +
  scale_fill_gradient("Taxodium share\nof cell basal area", low = CFF_SEQ[[1]], high = CFF_SEQ[[7]], limits = c(0, 1), na.value = "white") +
  scale_colour_manual(NULL, values = c("Taxodium distichum" = CFF_CAT[["orange"]], "other species" = "grey20")) +
  coord_equal(xlim = c(0, win), ylim = c(0, win), expand = FALSE) +
  labs(x = "m", y = "m", title = sprintf("a  Survey scaled to 30 m pixels (TK, %.0f-%.0f m)", pick$d_mid - 45, pick$d_mid + 45),
    subtitle = "Yellow: 5 m belt, west of the line (dashed). Dots: 1996 trees, offset to their side.\nLabels: belt area in each Landsat cell (0.5 m point grid). Black outline: the cell in c and d.") +
  th + theme(legend.position = "right")

## ---- b: sensor calibration ----
obs0 <- readRDS(file.path(out, "landsat_obs.rds")); px <- fread(file.path(out, "landsat_pixels.csv"))
pair_diff <- function(mode) {
  Sys.setenv(CFF_LS_XCAL = mode); o <- landsat_screened(copy(obs0), px)$obs
  m <- o[platform %in% c("landsat-7", "landsat-8") & year %in% 2013:2016 & month %in% 5:9, .(y = median(ndmi)), by = .(pixel, year, platform)]
  w <- dcast(m, pixel + year ~ platform, value.var = "y"); w[, diff := `landsat-8` - `landsat-7`]
  list(d = w[!is.na(diff), .(diff, mode = mode)], o = if (mode == "none") o else NULL)
}
dn <- pair_diff("none"); dr <- pair_diff("roy"); Sys.setenv(CFF_LS_XCAL = "local")
dd <- rbind(dn$d, dr$d); dd[, mode := factor(mode, c("none", "roy"), c("native reflectance", "Roy et al. harmonisation"))]
md <- dd[, .(m = median(diff)), by = mode]
pb <- ggplot(dd, aes(diff, fill = mode)) + geom_vline(xintercept = 0, linewidth = 0.4) +
  geom_histogram(binwidth = 0.004, position = "identity", alpha = 0.55, colour = NA) +
  geom_vline(data = md, aes(xintercept = m, colour = mode), linetype = 2, linewidth = 0.6) +
  geom_text(data = md, aes(x = m, y = Inf, label = sprintf("%+.3f", m), colour = mode), vjust = 1.4, hjust = -0.1, size = 2.6, show.legend = FALSE) +
  scale_fill_manual(NULL, values = unname(CFF_CAT[c("blue", "orange")])) + scale_colour_manual(NULL, values = unname(CFF_CAT[c("blue", "orange")]), guide = "none") +
  coord_cartesian(xlim = c(-0.12, 0.12)) +
  labs(x = "Landsat 8 minus Landsat 7 leaf-on NDMI (same pixel and year, 2013-2016)", y = "pixel-years",
       title = "b  Cross-sensor calibration",
       subtitle = sprintf("Roy coefficients over-correct NDMI here; the local offset (%+.3f) shifts the native median to 0.\nSame for Landsat 5 and 9; Landsat 7 after 2016 (orbital drift) dropped.", -md[mode == "native reflectance", m])) +
  th + theme(legend.position = c(0.25, 0.75))

## ---- c, d: one cell ----
o <- landsat_xcal(dn$o)$obs
oc <- o[pixel == pick$pixel]
oc[, period := fifelse(year %in% 1986:1997, "early", fifelse(year %in% 2008:2019, "late", NA_character_))]
cv <- curves[pixel == pick$pixel & index == "ndmi"]
pk <- cv[, .SD[which.max(value)], by = period]; tr_ <- cv[, .SD[which.min(value)], by = period]
pc <- ggplot() + geom_point(data = oc[!is.na(period)], aes(doy, ndmi, colour = period), size = 0.8, alpha = 0.55) +
  geom_line(data = cv, aes(doy, value, colour = period), linewidth = 0.9) +
  geom_segment(data = merge(pk[, .(period, doy, hi = value)], tr_[, .(period, lo = value)], by = "period"),
               aes(x = doy, xend = doy, y = lo, yend = hi, colour = period), linetype = 3, linewidth = 0.5) +
  annotate("rect", xmin = 121, xmax = 273, ymin = -Inf, ymax = Inf, fill = "grey60", alpha = 0.08) +
  annotate("text", x = 197, y = Inf, label = "leaf-on (May-Sep)", vjust = 1.5, size = 2.5, colour = "grey30") +
  scale_colour_manual(NULL, values = col_p, labels = c(early = "1986-1997", late = "2008-2019")) +
  labs(x = "Day of year", y = "NDMI", title = sprintf("c  Seasonal cycle of the outlined cell (Taxodium %.0f%%)", 100 * pick$tax_share),
       subtitle = "Two-harmonic curve per period, all screened observations.\nDotted: seasonal range at the peak day. H1 relates their change to Taxodium share.") +
  th + theme(legend.position = c(0.86, 0.9))
an <- oc[month %in% 5:9, .(ndmi = median(ndmi)), by = year]
b <- an[year >= 1996 & year <= 2017]; k <- combn(nrow(b), 2)
sl <- median((b$ndmi[k[2, ]] - b$ndmi[k[1, ]]) / (b$year[k[2, ]] - b$year[k[1, ]])); ic <- median(b$ndmi - sl * b$year)
pd <- ggplot(an, aes(year, ndmi)) +
  annotate("rect", xmin = 1985.5, xmax = 1997.5, ymin = -Inf, ymax = Inf, fill = col_p[["early"]], alpha = 0.15) +
  annotate("rect", xmin = 2007.5, xmax = 2019.5, ymin = -Inf, ymax = Inf, fill = col_p[["late"]], alpha = 0.15) +
  geom_line(colour = "grey50", linewidth = 0.4) + geom_point(size = 1.4) +
  geom_segment(aes(x = 1996, xend = 2017, y = ic + sl * 1996, yend = ic + sl * 2017), colour = CFF_CAT[["orange"]], linewidth = 0.9) +
  annotate("text", x = 2006.5, y = max(an$ndmi), label = sprintf("Sen slope 1996-2017: %+.3f per decade", 10 * sl), size = 2.6, colour = CFF_CAT[["orange"]], vjust = -0.3) +
  labs(x = NULL, y = "Leaf-on NDMI (annual median)", title = "d  Trend and central tendency of the same cell",
       subtitle = "Shaded: early and late periods (leaf-on means, quantiles). Line: Sen slope between surveys.\nCell tests: within-transect regressions, null by circular shift along each line.") + th
g <- (pa | pb) / (pc | pd) + plot_layout(heights = c(1, 1))
ggsave(file.path(figd, "fM0_methods.png"), g, width = 11, height = 8.2, dpi = 250, bg = "white")
cat("wrote", file.path(figd, "fM0_methods.png"), "; example cell", pick$pixel, "\n")
