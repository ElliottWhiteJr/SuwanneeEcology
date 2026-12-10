## Maps and summary figures for the Landsat results (branch rs-ground-link; after
## R/landsat_composites.R and R/rs_ground_link.R, both with the local cross-sensor calibration).
##
## Base map: Landsat 8 surface reflectance of 2014-08-28 (paths/rows 017/039 and 017/040, leaf-on,
## 1.7% cloud), false colour SWIR1 / NIR / red (forest green, water dark, marsh and open ground
## light), read once from Planetary Computer for the study area and cached as
## data/landsat/basemap_LC08_20140828.tif.
## Figures (cff_outputs/landsat/):
##   fM1_overview_map.png      the 12 transects on the base map, coloured by the 1996-2017 leaf-on NDMI
##                              trend and by the 1986-97 -> 2008-19 shift of the median leaf-on NDMI and EVI
##   fM2_cells_ndmi.png         30 m cells crossed by each belt: change of the leaf-on NDMI mean
##                              (2008-19 minus 1986-97), Taxodium share of 1996 basal area as circles
##   fM3_cells_evi.png          the same for EVI
##   fM4_gradient_summary.png   along the river: early and late leaf-on levels, median shift, 1996-2017 trend
suppressPackageStartupMessages({ library(data.table); library(sf); library(terra); library(ggplot2); library(patchwork); library(ggrepel); library(httr) })
source(file.path("R", "palette.R"))   # shared colour-blind-safe palette
out <- file.path("data", "landsat"); figd <- file.path("cff_outputs", "landsat")
utm <- 32617

## ---- inputs ----
ln <- st_transform(st_read(file.path("data", "rs_aoi", "rs_transects.geojson"), quiet = TRUE), utm)
ln$section[is.na(ln$section)] <- ""
lxy <- rbindlist(lapply(seq_len(nrow(ln)), function(i) { c <- st_coordinates(ln[i, ]); data.table(transect = ln$transect[i], section = ln$section[i], x = c[, 1], y = c[, 2]) }))
area <- st_transform(st_read(file.path("data", "rs_aoi", "rs_study_area.geojson"), quiet = TRUE), utm)
tt <- fread(file.path(out, "landsat_trends.csv"))[grid == "primary" & zone == "all90"]
tq <- fread(file.path(out, "rs_transect_quantiles.csv"))
ts <- fread(file.path(out, "rs_transect_summary.csv"))
cells <- fread(file.path(out, "rs_cells.csv"))
xc <- fread(file.path(out, "landsat_sensor_offsets.csv"))
stopifnot(xc$mode[1] == "local")
tr <- unique(cells[, .(transect, name, rkm)])
lev <- tr[order(-rkm), transect]
cen <- lxy[, .(x = mean(x), y = mean(y)), by = transect]
cen <- merge(cen, tr, by = "transect")

## ---- base map ----
bm_file <- file.path(out, "basemap_LC08_20140828.tif")
if (!file.exists(bm_file)) {
  sc <- fread(file.path(out, "landsat_scenes.csv"))[platform == "landsat-8" & date == "2014-08-28" & path %in% c(17, "017")]
  stopifnot(nrow(sc) == 2)
  r <- GET("https://planetarycomputer.microsoft.com/api/sas/v1/token/landsat-c2-l2", timeout(60)); stop_for_status(r)
  tok <- content(r)$token
  e <- ext(vect(st_buffer(area, 2000)))
  rs <- lapply(seq_len(nrow(sc)), function(i) {
    b <- rast(lapply(c("swir16", "nir08", "red", "qa_pixel"), function(bd) crop(rast(paste0("/vsicurl/", sc[[bd]][i], "?", tok)), e, snap = "out")))
    names(b) <- c("swir16", "nir08", "red", "qa"); b })
  bm <- merge(rs[[1]], rs[[2]])
  writeRaster(bm, bm_file, overwrite = TRUE, datatype = "INT2U")
}
bm <- rast(bm_file)
## reflectance with one percentile stretch for the whole study area (so every crop has the same
## colours), desaturated and lightened so the data marks stand out
bands <- c("swir16", "nir08", "red")
q_all <- lapply(bands, function(b) quantile(values(bm[[b]]) * 2.75e-5 - 0.2, c(0.02, 0.98), na.rm = TRUE))
to_rgb <- function(r, lighten = 0.3, sat = 0.4) {
  a <- as.array(r[[bands]]) * 2.75e-5 - 0.2
  for (k in 1:3) { q <- q_all[[k]]; v <- pmin(pmax((a[, , k] - q[1]) / diff(q), 0), 1)^0.9; v[is.na(v)] <- 1; a[, , k] <- v }
  g <- (a[, , 1] + a[, , 2] + a[, , 3]) / 3
  for (k in 1:3) a[, , k] <- lighten + (1 - lighten) * (g + sat * (a[, , k] - g))
  a
}
bm_img <- to_rgb(bm); bm_ext <- as.vector(ext(bm))

pal_div <- c(low = CFF_DIV[["red"]], mid = CFF_DIV[["mid"]], high = CFF_DIV[["blue"]])   # decline red, gain blue (R/palette.R)
th <- theme_minimal(base_size = 9) + theme(panel.grid = element_blank(), axis.title = element_blank(),
  axis.text = element_text(size = 6.5, colour = "grey40"), plot.title = element_text(face = "bold", size = 9.5),
  plot.subtitle = element_text(size = 7.5, colour = "grey30"), legend.title = element_text(size = 7.5), legend.text = element_text(size = 7))
km_lab <- function(x) sprintf("%.0f", x / 1000)

## ---- fM1: overview ----
v1 <- merge(cen, tt[index == "ndmi", .(transect, trend = slope_per_decade)], by = "transect")
v1 <- merge(v1, tq[index == "ndmi", .(transect, ndmi_shift = dq50)], by = "transect")
v1 <- merge(v1, tq[index == "evi", .(transect, evi_shift = dq50)], by = "transect")
zx <- range(cen[rkm < 35, x]) + c(-2500, 2500); zy <- range(cen[rkm < 35, y]) + c(-2000, 2000)
ov <- function(col, title, subtitle, lim, leg, zoom = FALSE) {
  xl <- if (zoom) zx else bm_ext[1:2]; yl <- if (zoom) zy else bm_ext[3:4]
  sb <- if (zoom) 2000 else 10000
  sbar <- data.table(x = xl[1] + 0.06 * diff(xl), y = yl[1] + 0.04 * diff(yl)); sbar[, xend := x + sb]
  ggplot() + annotation_raster(bm_img, bm_ext[1], bm_ext[2], bm_ext[3], bm_ext[4]) +
    geom_path(data = lxy, aes(x, y, group = paste(transect, section)), colour = "black", linewidth = 0.8) +
    geom_point(data = v1, aes(x, y, fill = .data[[col]]), shape = 21, size = 3.6, stroke = 0.5, colour = "black") +
    geom_label_repel(data = v1, aes(x, y, label = transect), size = 2.6, label.size = 0, fill = alpha("white", 0.8),
                     label.padding = 0.12, box.padding = 0.5, min.segment.length = 0, segment.size = 0.3, seed = 1) +
    geom_segment(data = sbar, aes(x = x, xend = xend, y = y, yend = y), linewidth = 1) +
    geom_text(data = sbar, aes(x = (x + xend) / 2, y = y + 0.025 * diff(yl), label = paste(sb / 1000, "km")), size = 2.5) +
    annotate("text", x = xl[2] - 0.06 * diff(xl), y = yl[2] - 0.05 * diff(yl), label = "N\n\u2191", size = 3, lineheight = 0.8) +
    (if (!zoom) annotate("rect", xmin = zx[1], xmax = zx[2], ymin = zy[1], ymax = zy[2], fill = NA, colour = "grey20", linewidth = 0.35, linetype = "22")) +
    scale_fill_gradient2(leg, low = pal_div[["low"]], mid = pal_div[["mid"]], high = pal_div[["high"]], midpoint = 0,
                         limits = c(-lim, lim), oob = scales::squish) +
    scale_x_continuous(labels = km_lab, expand = c(0, 0)) + scale_y_continuous(labels = km_lab, expand = c(0, 0)) +
    guides(fill = guide_colourbar(title.position = "top", title.hjust = 0.5)) +
    coord_equal(xlim = xl, ylim = yl) + labs(title = title, subtitle = subtitle) + th +
    theme(legend.position = "bottom", legend.key.width = unit(1.1, "cm"), legend.key.height = unit(0.25, "cm"))
}
fl <- st_as_sf(maps::map("state", "florida", plot = FALSE, fill = TRUE))
bb <- st_as_sfc(st_bbox(st_transform(area, 4326)))
inset <- ggplot() + geom_sf(data = fl, fill = "grey88", colour = "grey50", linewidth = 0.2) +
  geom_sf(data = bb, fill = NA, colour = CFF_CAT[["red"]], linewidth = 0.6) + coord_sf(xlim = c(-87.7, -79.9), ylim = c(24.4, 31.1)) +
  theme_void() + theme(panel.background = element_rect(fill = "white", colour = "grey60", linewidth = 0.3))
p1a <- ov("trend", "a  NDMI trend, 1996-2017", "Leaf-on Sen slope per decade\n(pixels within 90 m)", 0.02, "NDMI per decade") +
  inset_element(inset, left = 0.62, bottom = 0.74, right = 0.99, top = 0.99)
p1b <- ov("ndmi_shift", "b  NDMI median shift", "Leaf-on observations,\n2008-19 minus 1986-97", 0.035, "NDMI change")
p1c <- ov("evi_shift", "c  EVI median shift", "Leaf-on observations,\n2008-19 minus 1986-97", 0.06, "EVI change")
z <- function(p) p + theme(legend.position = "none")
p1d <- z(ov("trend", "d  as a, tidal reach (dashed box)", NULL, 0.02, "", zoom = TRUE))
p1e <- z(ov("ndmi_shift", "e  as b, tidal reach", NULL, 0.035, "", zoom = TRUE))
p1f <- z(ov("evi_shift", "f  as c, tidal reach", NULL, 0.06, "", zoom = TRUE))
cap1 <- paste0("UTM 17N (km). Base map: Landsat 8, 2014-08-28 (SWIR1 / NIR / red). Sensors on the Landsat 7 scale with offsets estimated on the study pixels; ",
               "Landsat 7 after 2016 excluded.")
g1 <- (p1a | p1b | p1c) / (p1d | p1e | p1f) + plot_layout(heights = c(1.55, 1)) + plot_annotation(caption = cap1, theme = theme(plot.caption = element_text(size = 7, colour = "grey30", hjust = 0)))
ggsave(file.path(figd, "fM1_overview_map.png"), g1, width = 10, height = 11.5, dpi = 250, bg = "white")

## ---- fM2 / fM3: cell maps ----
ck <- cells[belt_m2 > 0]
cell_maps <- function(v, lim, title, file, leg) {
  ps <- lapply(lev, function(t) {
    d <- ck[transect == t]; l <- lxy[transect == t]
    rx <- range(c(d$cx, l$x)); ry <- range(c(d$cy, l$y)); pad <- 75
    w <- max(diff(rx), diff(ry) * 0.8) + 2 * pad; h <- max(diff(ry), diff(rx) / 1.25) + 2 * pad   # aspect about 1.25
    cxm <- mean(rx); cym <- mean(ry); ex <- c(cxm - w / 2, cxm + w / 2, cym - h / 2, cym + h / 2)
    crp <- crop(bm, ext(ex), snap = "out"); img <- to_rgb(crp, lighten = 0.4); ce <- as.vector(ext(crp))
    sb <- if (w > 1500) 500 else if (w > 600) 200 else 100
    ggplot() + annotation_raster(img, ce[1], ce[2], ce[3], ce[4]) +
      geom_tile(data = d, aes(cx, cy, fill = .data[[v]]), width = 30, height = 30, colour = "grey25", linewidth = 0.15) +
      geom_path(data = l, aes(x, y, group = section), colour = "black", linewidth = 0.35, linetype = "22") +
      geom_point(data = d[tax_share > 0], aes(cx, cy, size = tax_share), shape = 21, fill = NA, colour = "black", stroke = 0.45) +
      annotate("segment", x = ex[1] + 0.06 * w, xend = ex[1] + 0.06 * w + sb, y = ex[3] + 0.07 * h, yend = ex[3] + 0.07 * h, linewidth = 0.8) +
      annotate("text", x = ex[1] + 0.06 * w + sb / 2, y = ex[3] + 0.13 * h, label = paste(sb, "m"), size = 2.2) +
      scale_fill_gradient2(leg, low = pal_div[["low"]], mid = pal_div[["mid"]], high = pal_div[["high"]], midpoint = 0,
                           limits = c(-lim, lim), oob = scales::squish, na.value = "grey70") +
      scale_size_area("Taxodium share\nof basal area", max_size = 3.2, limits = c(0, 1), breaks = c(0.25, 0.5, 1)) +
      coord_equal(xlim = ex[1:2], ylim = ex[3:4], expand = FALSE) +
      labs(title = sprintf("%s  %s, rkm %.1f", t, tr[transect == t, name], tr[transect == t, rkm])) + th +
      theme(axis.text = element_blank(), plot.title = element_text(size = 7.5, face = "bold"), panel.border = element_rect(fill = NA, colour = "grey60", linewidth = 0.3))
  })
  g <- wrap_plots(ps, ncol = 4, guides = "collect") +
    plot_annotation(title = title,
      subtitle = "30 m Landsat cells crossed by each sampled belt (dashed line), upstream to coast. Fill: change of the cell's leaf-on (May-Sep) mean, 2008-19 minus 1986-97.\nCircles: Taxodium distichum share of the cell's 1996 basal area (Light et al. trees). Grey: too few observations. Scale bars differ between panels.",
      theme = theme(plot.title = element_text(face = "bold", size = 11), plot.subtitle = element_text(size = 8, colour = "grey30"))) &
    theme(legend.position = "right")
  ggsave(file.path(figd, file), g, width = 11, height = 8.6, dpi = 250, bg = "white")
}
cell_maps("ndmi_d_on", 0.06, "Leaf-on NDMI change in the cells crossed by the transect belts", "fM2_cells_ndmi.png", "NDMI change\n2008-19 minus\n1986-97")
cell_maps("evi_d_on", 0.08, "Leaf-on EVI change in the cells crossed by the transect belts", "fM3_cells_evi.png", "EVI change\n2008-19 minus\n1986-97")

## ---- fM4: along-river summary ----
lab <- c(evi = "EVI", ndmi = "NDMI")
col_p <- CFF_PERIOD; col_i <- setNames(CFF_INDEX[c("ndmi", "evi")], c("NDMI", "EVI"))
thg <- theme_classic(base_size = 9) + theme(plot.title = element_text(face = "bold", size = 9.5), legend.position = "top",
  legend.title = element_blank(), legend.text = element_text(size = 7.5), panel.grid.major.y = element_line(colour = "grey92"))
lvl <- rbindlist(lapply(names(lab), function(v) rbind(
  ts[, .(transect, rkm, index = lab[[v]], period = "early", value = get(paste0(v, "_on_early")))],
  ts[, .(transect, rkm, index = lab[[v]], period = "late", value = get(paste0(v, "_on_late")))])))
lw <- dcast(lvl, transect + rkm + index ~ period, value.var = "value")
lvl_plot <- function(ix, ttl) {
  ggplot() + geom_segment(data = lw[index == ix], aes(x = rkm, xend = rkm, y = early, yend = late), colour = "grey55", linewidth = 0.4,
                          arrow = arrow(length = unit(0.12, "cm"), type = "closed")) +
    geom_point(data = lvl[index == ix], aes(rkm, value, colour = period), size = 2) +
    geom_text_repel(data = lw[index == ix], aes(rkm, pmax(early, late), label = transect), size = 2.4, nudge_y = 0.006, seed = 2,
                    segment.size = 0.2, min.segment.length = 0.2, direction = "x") +
    scale_colour_manual(values = col_p, labels = c(early = "1986-1997", late = "2008-2019")) +
    scale_x_reverse("River km (upstream to coast)") + labs(y = paste("Leaf-on", ix, "(cell median)"), title = ttl) + thg
}
sh <- tq[, .(transect, rkm, index = lab[index], est = dq50, lo = dmed_lo, hi = dmed_hi)]
trd <- tt[index %in% names(lab), .(transect, rkm, index = lab[index], est = slope_per_decade, lo = lo95, hi = hi95)]
rng_plot <- function(d, ylab, ttl) {
  ggplot(d, aes(rkm, est, colour = index)) + geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.4) +
    geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(width = 2.2), size = 0.25, linewidth = 0.5) +
    geom_text_repel(data = d[index == "NDMI"], aes(rkm, hi, label = transect), colour = "black", size = 2.4, nudge_y = 0.004,
                    seed = 3, segment.size = 0.2, direction = "x") +
    scale_colour_manual(values = col_i) + scale_x_reverse("River km (upstream to coast)") + labs(y = ylab, title = ttl) + thg
}
gr <- fread(file.path(out, "landsat_trend_gradient.csv"))[zone == "all90"]
tests <- fread(file.path(out, "rs_ground_tests.csv"))
rho <- function(ix, k) tests[test == "H3_shift" & index == ix & response %like% paste0("^", k)]
g4 <- (lvl_plot("NDMI", "a  NDMI level: higher toward the coast") | lvl_plot("EVI", "b  EVI level: no gradient")) /
  (rng_plot(sh, "Median shift, 2008-19 minus 1986-97", sprintf("c  Shift of the leaf-on median (rho with rkm: NDMI %+.2f, EVI %+.2f)",
            rho("ndmi", "dq50")$estimate, rho("evi", "dq50")$estimate)) |
   rng_plot(trd, "Sen slope per decade, 1996-2017", sprintf("d  Leaf-on trend between surveys (rho: NDMI %+.2f, EVI %+.2f)",
            gr[index == "ndmi", rho], gr[index == "evi", rho]))) +
  plot_annotation(caption = paste("a, b: transect median of cell leaf-on means (cells crossed by the belt); arrows run early to late.",
    "c: 95% intervals from a year-block bootstrap. d: median of pixel slopes within 90 m, 95% intervals from 90 m along-line blocks",
    "(DM, SN and KI fit in one or two blocks). rho: Spearman with river km across the 12 transects; positive = larger drop toward the coast.", sep = "\n"),
    theme = theme(plot.caption = element_text(size = 7, colour = "grey30", hjust = 0)))
ggsave(file.path(figd, "fM4_gradient_summary.png"), g4, width = 10, height = 7.4, dpi = 250, bg = "white")
cat("figures in", figd, ": fM1_overview_map.png, fM2_cells_ndmi.png, fM3_cells_evi.png, fM4_gradient_summary.png\n")
