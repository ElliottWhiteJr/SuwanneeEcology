## Landsat test 4, geometry: mainstems of the Suwannee and five neighbouring Big Bend rivers from NHDPlus HR,
## distance from the mouth, measured channel width, and a check of the width ~ Strahler order rule
## W = 0.542 exp(0.824 order).
##
##   Rscript R/build_bigbend_rivers.R
## Input: data/raw_nhd/NHDPLUS_H_0311_HU4_GDB.gdb (USGS NHDPlus HR beta, HU4 0311, from
## prd-tnm.s3.amazonaws.com/StagedProducts/Hydrography/NHDPlusHR/Beta/GDB/NHDPLUS_H_0311_HU4_GDB.zip).
##
## Mainstem: every flowline on the level path of the river's most downstream named flowline. Distance from
## the mouth (river km, `rkm_nhd`) from NHDPlus PathLength (km from the network terminus to the flowline's
## downstream end) plus the position within the flowline (flowlines are digitised downstream). For the
## Suwannee it is compared with Light et al.'s rkm at the 12 transects; the other rivers have no other scale.
## Measured width: stations every 250 m along the mainstem; a 3 km cross-section perpendicular to the
## local flow direction is clipped to the mapped channel (NHDArea StreamRiver, FType 460, dissolved), and
## the piece holding the station is the width. Stations outside a mapped polygon have no measured width
## (narrow channels are mapped as lines only). Formula width: W = 0.542 exp(0.824 StreamOrde) as metres,
## compared with the measured width per order; the corridor uses the measured width where mapped.
## Outputs (data/bigbend/): rivers_mainstem.gpkg (lines, rkm), rivers_stations.csv (station x/y in UTM 17N,
## rkm, order, measured and formula width), rivers_width_check.csv, rivers_light_rkm.csv, channel.gpkg.
suppressPackageStartupMessages({ library(sf); library(data.table) }); sf_use_s2(FALSE)
g <- "data/raw_nhd/NHDPLUS_H_0311_HU4_GDB.gdb"; od <- file.path("data", "bigbend"); dir.create(od, showWarnings = FALSE)
riv <- c(Suwannee = "Suwannee River", Waccasassa = "Waccasassa River", Steinhatchee = "Steinhatchee River",
         Fenholloway = "Fenholloway River", Econfina = "Econfina River", Aucilla = "Aucilla River")
max_rkm <- c(Suwannee = 110, Waccasassa = 40, Steinhatchee = 50, Fenholloway = 50, Econfina = 50, Aucilla = 50)
wformula <- function(o) 0.542 * exp(0.824 * o)

fl <- st_zm(st_read(g, "NHDFlowline", quiet = TRUE))
vaa <- as.data.table(st_read(g, "NHDPlusFlowlineVAA", quiet = TRUE))[, .(NHDPlusID, StreamOrde, PathLength, LevelPathI, TotDASqKm)]
fl <- suppressWarnings(st_cast(st_transform(merge(fl, vaa, by = "NHDPlusID"), 32617), "LINESTRING"))
ms <- do.call(rbind, lapply(names(riv), function(r) { d <- fl[fl$GNIS_Name %in% riv[[r]], ]; m <- d[which.min(d$PathLength), ]
  x <- fl[fl$LevelPathI == m$LevelPathI & fl$PathLength <= max_rkm[[r]] + 5, ]; x$river <- r; x }))
ms <- ms[, c("river", "NHDPlusID", "GNIS_Name", "FType", "StreamOrde", "PathLength", "LengthKM", "TotDASqKm")]
st_write(ms, file.path(od, "rivers_mainstem.gpkg"), delete_dsn = TRUE, quiet = TRUE)

ar <- st_zm(st_read(g, "NHDArea", quiet = TRUE)); ar <- st_transform(ar[ar$FType == 460, ], 32617)
ch <- st_union(st_make_valid(st_buffer(st_make_valid(ar), 0)))
st_write(st_sf(geometry = ch), file.path(od, "channel.gpkg"), delete_dsn = TRUE, quiet = TRUE)

## stations every 250 m with local direction
st <- rbindlist(lapply(seq_len(nrow(ms)), function(i) { l <- st_geometry(ms)[[i]]; cs <- st_coordinates(l)[, 1:2]
  seg <- sqrt(rowSums(diff(cs)^2)); cum <- c(0, cumsum(seg)); L <- max(cum); if (L < 1) return(NULL)
  s <- if (L > 250) seq(125, L, by = 250) else L / 2
  rbindlist(lapply(s, function(a) { k <- min(findInterval(a, cum, rightmost.closed = TRUE), length(seg)); f <- (a - cum[k]) / seg[k]
    p <- cs[k, ] + f * (cs[k + 1, ] - cs[k, ]); i0 <- max(1, which.min(abs(cum - (a - 100)))); i1 <- min(nrow(cs), which.min(abs(cum - (a + 100))))
    dv <- cs[i1, ] - cs[i0, ]; if (sum(dv^2) == 0) dv <- cs[nrow(cs), ] - cs[1, ]; dv <- dv / sqrt(sum(dv^2))
    data.table(river = ms$river[i], NHDPlusID = ms$NHDPlusID[i], order = ms$StreamOrde[i], x = p[1], y = p[2], dx = dv[1], dy = dv[2],
               rkm_nhd = ms$PathLength[i] + (L - a) / 1000) })) }))
st <- st[rkm_nhd <= max_rkm[river] & is.finite(dx)][order(river, rkm_nhd)]
## measured width across the mapped channel
xs <- st_sfc(lapply(seq_len(nrow(st)), function(i) st_linestring(rbind(c(st$x[i] + 1500 * st$dy[i], st$y[i] - 1500 * st$dx[i]),
                                                                   c(st$x[i] - 1500 * st$dy[i], st$y[i] + 1500 * st$dx[i])))), crs = 32617)
pts <- st_as_sf(st, coords = c("x", "y"), crs = 32617, remove = FALSE)
inch <- lengths(st_intersects(pts, ch)) > 0
st[, width_m := NA_real_]
iw <- which(inch)
cl <- st_intersection(xs[iw], ch)
st$width_m[iw] <- vapply(seq_along(iw), function(j) { pc <- suppressWarnings(st_cast(st_sfc(cl[[j]], crs = 32617), "LINESTRING"))
  k <- which(lengths(st_intersects(pc, st_buffer(st_geometry(pts)[iw[j]], 1))) > 0); if (length(k)) as.numeric(st_length(pc[k[1]])) else NA_real_ }, 0)
st[, width_formula_m := wformula(order)]
st[, c("dx", "dy") := NULL]
fwrite(st, file.path(od, "rivers_stations.csv"))
wc <- st[, .(stations = .N, mapped = sum(!is.na(width_m)), width_med = median(width_m, na.rm = TRUE), width_q10 = quantile(width_m, 0.1, na.rm = TRUE),
             width_q90 = quantile(width_m, 0.9, na.rm = TRUE), formula = wformula(order[1])), by = .(river, order)][order(river, order)]
wc[, ratio := width_med / formula]
fwrite(wc, file.path(od, "rivers_width_check.csv"))
print(wc, digits = 3)
## order-level fit of log measured width (stations with a mapped channel), for comparison with 0.542 exp(0.824 w)
f <- lm(log(width_m) ~ order, st[!is.na(width_m) & width_m > 0])
cat(sprintf("fit on mapped stations: W = %.3f exp(%.3f order); formula 0.542 exp(0.824 order)\n", exp(coef(f)[1]), coef(f)[2]))

## Light transects on the NHD scale
mk <- fread("data/light_transect_markers.csv"); tr <- fread("data/light_transects.csv")[nchar(transect) == 2, .(transect, rkm_light = suppressWarnings(as.numeric(rkm)))]
m1 <- mk[, .SD[1], by = transect]
p <- st_transform(st_as_sf(m1, coords = c("lon_nad27", "lat_nad27"), crs = 4267), 32617)
sw <- st[river == "Suwannee"]; sp <- st_as_sf(sw, coords = c("x", "y"), crs = 32617)
nn <- st_nearest_feature(p, sp)
lr <- data.table(transect = m1$transect, rkm_nhd = sw$rkm_nhd[nn], dist_to_channel_m = as.numeric(st_distance(p, sp[nn, ], by_element = TRUE)))
lr <- merge(lr, tr, by = "transect")[order(-rkm_light)][, diff_km := rkm_nhd - rkm_light]
fwrite(lr, file.path(od, "rivers_light_rkm.csv")); print(lr, digits = 3)
