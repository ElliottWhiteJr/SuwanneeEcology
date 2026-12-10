## Landsat test 4, pixel sample: floodplain-forest pixels along the Suwannee and five neighbouring Big Bend rivers.
##
##   Rscript R/build_bigbend_sample.R
## After R/build_bigbend_rivers.R. Reads from Planetary Computer: LCMAP CONUS v1.3 (1996 primary / secondary
## land cover, 30 m, Albers), USGS 3DEP 1 arc-second DEM (hydro-flattened), JRC Global Surface Water occurrence
## (1984-2021, % of valid months with water). Cached in data/bigbend/aux/.
##
## Candidates: every Landsat pixel centre (UTM 17N grid, centres on multiples of 30 m) within CFF_BB_CORRIDOR_M
## (default 1500) of a mainstem, between the mouth and the river's rkm limit. Per pixel:
##   distance to the mapped channel edge (NHDArea StreamRiver) and to the flowline;
##   rkm_nhd of the nearest station;
##   LCMAP 1996 primary and secondary class (1 developed, 2 cropland, 3 grass/shrub, 4 tree, 5 water, 6 wetland, 8 barren);
##   height above the channel: DEM minus the channel's DEM elevation at the nearest station (running median
##   over 2 km of stations, since the DEM is hydro-flattened to the water surface);
##   JRC water occurrence.
## Water rule (pixel's own record, not a buffer): JRC occurrence <= CFF_BB_MAXWATER (default 10%) and LCMAP 1996
## not water. The width-formula buffer (W/2 = 0.542 exp(0.824 order) / 2 from the flowline) and the mapped
## channel are compared with it: pixels each rule would drop that the water record keeps ("lost") and keeps that
## the record calls water ("included water").
## Floodplain forest: the LCMAP 1996 primary x secondary class pairs (primary tree or wetland) that hold >= 5% of the
## Light transect pixels (printed), and height above the channel
## <= CFF_BB_MAXHAND (default: 95th percentile at the transect pixels).
## Sample: per river and 1 km rkm bin, up to CFF_BB_PER_KM (default 40) floodplain-forest pixels at random
## (seed fixed). Outputs: data/bigbend/bb_candidates.csv (all candidates with attributes),
## bb_sample.csv (the sample), bb_sample_fitwidth.csv (sensitivity sample, below), bb_mask_check.csv (lost / included-water counts per rule and river),
## bb_transect_check.csv (attributes of the Light transect pixels).
suppressPackageStartupMessages({ library(sf); library(terra); library(data.table); library(httr); library(jsonlite) })
sf_use_s2(FALSE); set.seed(20261209)
od <- file.path("data", "bigbend"); ax <- file.path(od, "aux"); dir.create(ax, showWarnings = FALSE)
corr <- as.numeric(Sys.getenv("CFF_BB_CORRIDOR_M", "1500")); maxw <- as.numeric(Sys.getenv("CFF_BB_MAXWATER", "10"))
per_km <- as.integer(Sys.getenv("CFF_BB_PER_KM", "40")); maxhand_env <- Sys.getenv("CFF_BB_MAXHAND", "")
Sys.setenv(GDAL_DISABLE_READDIR_ON_OPEN = "EMPTY_DIR", CPL_VSIL_CURL_ALLOWED_EXTENSIONS = ".tif,.TIF",
           GDAL_HTTP_MAX_RETRY = "5", GDAL_HTTP_RETRY_DELAY = "3")
terraOptions(progress = 0)
stac <- "https://planetarycomputer.microsoft.com/api/stac/v1"
srch <- function(col, bbox, dt = NULL) { b <- list(collections = list(col), bbox = bbox, limit = 200); if (!is.null(dt)) b$datetime <- dt
  r <- RETRY("POST", paste0(stac, "/search"), body = b, encode = "json", times = 5); stop_for_status(r)
  fromJSON(content(r, "text", encoding = "UTF-8"), simplifyVector = FALSE)$features }
tok <- function(col) { r <- RETRY("GET", paste0("https://planetarycomputer.microsoft.com/api/sas/v1/token/", col), times = 5); content(r)$token }

ms <- st_read(file.path(od, "rivers_mainstem.gpkg"), quiet = TRUE)
ch <- st_read(file.path(od, "channel.gpkg"), quiet = TRUE)
stn <- fread(file.path(od, "rivers_stations.csv"))
lim <- stn[, .(rkm_max = max(rkm_nhd)), by = river]

## ---- auxiliary rasters, cropped to the study bbox and cached ----
area_utm <- st_buffer(st_union(st_as_sf(stn, coords = c("x", "y"), crs = 32617)), corr + 500)
bb_ll <- as.numeric(st_bbox(st_transform(area_utm, 4326)))
get_aux <- function(name, col, asset, dt = NULL, gsd = NULL) {
  f <- file.path(ax, paste0(name, ".tif")); if (file.exists(f)) return(rast(f))
  it <- srch(col, bb_ll, dt); if (!is.null(gsd)) it <- Filter(function(x) identical(as.numeric(x$properties$gsd), gsd), it); tk <- tok(col)
  rs <- lapply(it, function(x) { r <- rast(paste0("/vsicurl/", x$assets[[asset]]$href, "?", tk))
    e <- project(ext(bb_ll[c(1, 3, 2, 4)]), "EPSG:4326", crs(r)); e <- intersect(e, ext(r)); if (is.null(e)) NULL else crop(r, e) })
  rs <- Filter(Negate(is.null), rs); r <- if (length(rs) > 1) do.call(merge, unname(rs)) else rs[[1]]
  writeRaster(r, f, overwrite = TRUE); rast(f) }
lc_pri <- get_aux("lcmap_1996_lcpri", "usgs-lcmap-conus-v13", "lcpri", "1996-01-01/1996-12-31")
lc_sec <- get_aux("lcmap_1996_lcsec", "usgs-lcmap-conus-v13", "lcsec", "1996-01-01/1996-12-31")
dem <- get_aux("dem_3dep_1as", "3dep-seamless", "data", gsd = 30)
jrc <- get_aux("jrc_occurrence", "jrc-gsw", "occurrence")

## ---- candidate pixel centres ----
rv <- unique(stn$river)
cand <- rbindlist(lapply(rv, function(r) {
  l <- ms[ms$river == r, ]; s <- stn[river == r]
  cb <- st_buffer(st_union(l), corr)
  b <- st_bbox(cb); xs <- seq(ceiling(b$xmin / 30) * 30, b$xmax, by = 30); ys <- seq(ceiling(b$ymin / 30) * 30, b$ymax, by = 30)
  g <- CJ(x = xs, y = ys)
  p <- st_as_sf(g, coords = c("x", "y"), crs = 32617, remove = FALSE)
  keep <- lengths(st_intersects(p, cb)) > 0; g <- g[keep]; p <- p[keep, ]
  sp <- st_as_sf(s, coords = c("x", "y"), crs = 32617); nn <- st_nearest_feature(p, sp)
  g[, `:=`(river = r, rkm_nhd = s$rkm_nhd[nn], order = s$order[nn], dist_flowline_m = as.numeric(st_distance(p, sp[nn, ], by_element = TRUE)))]
  g[, in_channel := lengths(st_intersects(p, ch)) > 0]
  ## distance to the mapped channel edge (0 inside); NA-free: if no channel is mapped nearby, use the flowline
  chl <- st_crop(ch, st_bbox(cb)); g[, dist_channel_m := if (nrow(chl)) as.numeric(st_distance(p, st_union(chl))) else dist_flowline_m]
  g[dist_channel_m > dist_flowline_m, dist_channel_m := dist_flowline_m]
  g[rkm_nhd <= lim[river == r, rkm_max]]
}))
cand[, pixel := sprintf("32617_%.0f_%.0f", x, y)]
cand <- cand[order(dist_flowline_m)][!duplicated(pixel)]          # where rivers' corridors touch, nearest river
cat(sprintf("%d candidate pixels\n", nrow(cand)))

ext_at <- function(r, x, y) { v <- vect(cbind(x, y), crs = "EPSG:32617"); v <- project(v, crs(r)); extract(r, v, ID = FALSE)[[1]] }
cand[, `:=`(lc_pri = ext_at(lc_pri, x, y), lc_sec = ext_at(lc_sec, x, y), dem_m = ext_at(dem, x, y), jrc_occ = ext_at(jrc, x, y))]
cand[is.na(jrc_occ), jrc_occ := 0]                                  # JRC NA = never observed as water
## channel reference elevation per station (DEM at the station; running median over ~2 km)
stn[, dem_ch := ext_at(dem, x, y)]
stn[order(rkm_nhd), dem_ref := frollapply(dem_ch, 9, median, align = "center", na.rm = TRUE), by = river]
stn[is.na(dem_ref), dem_ref := dem_ch]
cand <- merge(cand, stn[, .(river, rkm_nhd, dem_ref)][!duplicated(paste(river, rkm_nhd))], by = c("river", "rkm_nhd"), all.x = TRUE)
cand[, hand_m := dem_m - dem_ref]

## ---- what the Light transect pixels look like ----
lp <- fread(file.path("data", "landsat", "landsat_pixels.csv"))[epsg == 32617 & within30 == TRUE]
lp[, `:=`(lc_pri = ext_at(lc_pri, x, y), lc_sec = ext_at(lc_sec, x, y), dem_m = ext_at(dem, x, y), jrc_occ = ext_at(jrc, x, y))]
lp[is.na(jrc_occ), jrc_occ := 0]
sw <- stn[river == "Suwannee"]; nn <- st_nearest_feature(st_as_sf(lp, coords = c("x", "y"), crs = 32617), st_as_sf(sw, coords = c("x", "y"), crs = 32617))
lp[, hand_m := dem_m - sw$dem_ref[nn]]
fwrite(lp, file.path(od, "bb_transect_check.csv"))
cat("Light transect pixels (within 30 m), LCMAP 1996 primary x secondary:\n"); print(lp[, .N, by = .(lc_pri, lc_sec)][order(-N)])
print(lp[, .(n = .N, hand_med = median(hand_m, na.rm = TRUE), hand_q95 = quantile(hand_m, 0.95, na.rm = TRUE), jrc_gt10 = sum(jrc_occ > 10)), by = transect])
## floodplain forest = the class pairs holding >= 5% of transect pixels and not water
cls <- lp[, .N, by = .(lc_pri, lc_sec)][, share := N / sum(N)][share >= 0.05 & lc_pri %in% c(4, 6)]
cat("forest class pairs kept:\n"); print(cls)
maxhand <- if (nzchar(maxhand_env)) as.numeric(maxhand_env) else unname(quantile(lp$hand_m, 0.95, na.rm = TRUE))
cat(sprintf("height above channel limit %.2f m\n", maxhand))

## ---- water rules compared ----
cand[, water_record := jrc_occ > maxw | lc_pri %in% 5]
cand[, w_formula := 0.542 * exp(0.824 * order)]
cand[, drop_formula := dist_flowline_m < w_formula / 2]
cand[, drop_mapped := in_channel]
cand[, forest := paste(lc_pri, lc_sec) %in% paste(cls$lc_pri, cls$lc_sec) & !is.na(hand_m) & hand_m <= maxhand]
mk <- rbindlist(lapply(c("drop_formula", "drop_mapped"), function(rr) cand[, .(rule = rr,
  dropped = sum(get(rr)), lost_dry = sum(get(rr) & !water_record), lost_forest = sum(get(rr) & !water_record & forest),
  kept_water = sum(!get(rr) & water_record), kept_water_within_60m = sum(!get(rr) & water_record & dist_channel_m <= 60)), by = river]))
fwrite(mk, file.path(od, "bb_mask_check.csv")); cat("mask comparison (pixels):\n"); print(mk)

cand[, eligible := forest & !water_record]
fwrite(cand, file.path(od, "bb_candidates.csv"))
cat("eligible floodplain-forest pixels by river:\n"); print(cand[, .(candidates = .N, water = sum(water_record), forest = sum(forest), eligible = sum(eligible),
                                                                    km_with = uniqueN(floor(rkm_nhd[eligible]))), by = river])
## ---- stratified sample ----
el <- cand[eligible == TRUE][, km := floor(rkm_nhd)]
smp <- el[, .SD[sample(.N, min(.N, per_km))], by = .(river, km)]
fwrite(smp, file.path(od, "bb_sample.csv"))
cat(sprintf("sample: %d pixels\n", nrow(smp))); print(smp[, .(n = .N, km_bins = uniqueN(km), rkm_max = max(rkm_nhd)), by = river])

## ---- sensitivity sample: fitted width buffer instead of the pixel water record ----
## W = a exp(b order), fitted to the mapped channel widths (log width ~ order over the stations with a mapped
## channel); pixels within W/2 of the flowline are dropped, and the water record is ignored. Drawn per 1 km bin
## as a random sample of that rule's eligible set, stratified by the water flag: the number of water-flagged
## pixels is drawn binomially from their share of the bin, they are drawn new, and the rest of the bin's quota is
## taken from the main sample's pixels that the rule still admits (topped up at random if too few), so only the
## water-flagged pixels need fetching.
stw <- stn[!is.na(width_m) & width_m > 0]; fw <- lm(log(width_m) ~ order, stw)
cand[, w_fit := exp(coef(fw)[1] + coef(fw)[2] * order)][, drop_fit := dist_flowline_m < w_fit / 2]
cat(sprintf("fitted width: W = %.3f exp(%.3f order)\n", exp(coef(fw)[1]), coef(fw)[2]))
ef <- cand[forest & !drop_fit][, km := floor(rkm_nhd)]
set.seed(20261212)
sf2 <- ef[, { nw <- rbinom(1, min(.N, per_km), mean(water_record)); w <- .SD[water_record == TRUE]; d <- .SD[water_record == FALSE]
  a <- w[sample(.N, min(.N, nw))]; m <- d[pixel %in% smp$pixel]; m <- m[sample(.N, min(.N, min(.N, per_km) - nrow(a)))]
  rest <- min(.N, per_km) - nrow(a) - nrow(m); t <- d[!pixel %in% m$pixel]; t <- t[sample(.N, min(.N, max(0, rest)))]
  rbind(a, m, t) }, by = .(river, km)]
fwrite(sf2, file.path(od, "bb_sample_fitwidth.csv"))
cat(sprintf("fitted-width sample: %d pixels, %d not in the main sample (%d water-flagged)\n", nrow(sf2), sum(!sf2$pixel %in% smp$pixel), sum(sf2$water_record)))
print(sf2[, .(n = .N, new = sum(!pixel %in% smp$pixel), water_flagged = sum(water_record)), by = river])

## ---- sensitivity sample: NOAA C-CAP 1996 palustrine forested (13) and scrub/shrub (14) wetland as forest ----
## C-CAP 1996 (30 m, CONUS Albers) read from coast.noaa.gov and cached in data/bigbend/aux/ccap_1996.tif.
## Forest = C-CAP 13 or 14 and <= maxhand above the channel; water = JRC occurrence > CFF_BB_MAXWATER or C-CAP
## water (21-23); LCMAP is not used. Drawn per 1 km bin like the fitted-width sample: the quota is the bin's
## min(eligible, per_km); the number of pixels outside the LCMAP-eligible set is drawn hypergeometrically and
## drawn new; the rest are taken from the main sample's pixels that are C-CAP eligible (a random sample of the
## overlap), topped up at random from the overlap if too few.
ccap_f <- file.path(ax, "ccap_1996.tif")
if (!file.exists(ccap_f)) {
  cr <- rast("/vsicurl/https://coast.noaa.gov/htdata/raster1/landcover/bulkdownload/30m_lc/conus_1996_ccap_landcover_20200311.tif")
  writeRaster(crop(cr, project(ext(bb_ll[c(1, 3, 2, 4)]), "EPSG:4326", crs(cr)), snap = "out"), ccap_f, datatype = "INT1U", overwrite = TRUE) }
ccap <- rast(ccap_f)
cand[, ccap := ext_at(ccap, x, y)]
lp[, ccap := ext_at(ccap, x, y)]
cat("Light transect pixels (within 30 m), C-CAP 1996 class:\n"); print(lp[, .N, by = ccap][order(-N)])
cat(sprintf("height above channel at C-CAP 13/14 transect pixels: 95th percentile %.2f m (limit kept at %.2f m)\n",
            quantile(lp[ccap %in% 13:14, hand_m], 0.95, na.rm = TRUE), maxhand))
cand[, water_ccap := jrc_occ > maxw | ccap %in% 21:23]
cand[, elig_ccap := ccap %in% 13:14 & !is.na(hand_m) & hand_m <= maxhand & !water_ccap]
cat("C-CAP eligible pixels by river (and overlap with the LCMAP-eligible set):\n")
print(cand[, .(lcmap = sum(eligible), ccap = sum(elig_ccap), both = sum(eligible & elig_ccap), ccap_only = sum(elig_ccap & !eligible),
               ccap14 = sum(elig_ccap & ccap == 14)), by = river])
ec <- cand[elig_ccap == TRUE][, km := floor(rkm_nhd)]
set.seed(20261213)
sc3 <- ec[, { q <- min(.N, per_km); A <- .SD[eligible == TRUE]; B <- .SD[eligible == FALSE]
  nb <- rhyper(1, nrow(B), nrow(A), q); b <- B[sample(.N, nb)]
  m <- A[pixel %in% smp$pixel]; m <- m[sample(.N, min(.N, q - nb))]
  t <- A[!pixel %in% m$pixel]; t <- t[sample(.N, min(.N, q - nb - nrow(m)))]
  rbind(b, m, t) }, by = .(river, km)]
fwrite(sc3, file.path(od, "bb_sample_ccap.csv"))
cat(sprintf("C-CAP sample: %d pixels, %d not in the main sample (%d C-CAP 14)\n", nrow(sc3), sum(!sc3$pixel %in% smp$pixel), sum(sc3$ccap == 14)))
print(sc3[, .(n = .N, new = sum(!pixel %in% smp$pixel), ccap14 = sum(ccap == 14), km_bins = uniqueN(km)), by = river])
fwrite(lp, file.path(od, "bb_transect_check.csv"))
