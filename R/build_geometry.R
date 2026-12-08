## =============================================================================
##  STAGE 0 - TRANSECT GEOMETRY: markers, blocks, elevation, wells
## -----------------------------------------------------------------------------
##  Inputs (data/, not committed):
##    transect_markers.csv    transect, marker, dist_m, lat_nad27, lon_nad27
##    transect_elevation.csv  transect, dist_m, z_ngvd29_m
##        both from: python3 tools/digitize_transect_profiles.py \
##                   data/Lewis_transects.pdf data/transect_elevation.csv data/transect_markers.csv
##        (Lewis et al., USGS OFR 01-410: Tables 5, 8, 12; Figs 15, 21, 28)
##    trees.csv               to place stems in blocks (distances share the
##                            report's origin: the workbook's marker rows match
##                            Tables 5, 8, 12 exactly)
##    well_locations.csv      transect, well, water_col, lat, lon, coord_datum
##                            (WGS84 / NAD83 / NAD27), dist_m (optional, instead
##                            of or as a check on GPS), notes. Wells have no
##                            surveyed elevation. A template is written on the
##                            first run; fill it in.
##  Outputs (data/):
##    transect_blocks.csv     one row per block (marker interval): transect,
##                            block_id, block, marker_from, marker_to, from_m,
##                            to_m, length_m, area_ha, belt_width_m (mean over the
##                            block), belt (description), z_mean_m,
##                            z_min_m, z_max_m, z_sd_m, n_stems_t1, n_stems_t2
##    tree_geometry.csv       tree_id, block_id, z_ground_m (profile elevation at
##                            the stem; NA where the position is unknown)
##    transect_markers_gps.csv  marker coordinates in NAD27 (report) and NAD83
##                            (NADCON5), UTM 17N easting/northing, and the
##                            profile elevation at each marker
##    well_positions.csv      wells with distance along the line (from GPS by
##                            snapping to the marker polyline), offset from the
##                            line, block and profile ground elevation
##  Run from the project root:  Rscript R/build_geometry.R
##
##  Blocks are the intervals between consecutive survey markers, within the
##  sampled stretch: Upper was sampled from 140 m onward only, so the line before
##  140 m is dropped and the 140-150.5 m stub joins the 150.5-200 m block (marker
##  69 -> 71). Where the line continues past the last marker (Upper: marker 94
##  at 1003.7 m, line 1009.0 m) the tail joins the last block.
##  Belt width varies along Upper: 10 m (5 m each side) at 5.3-413 m and
##  825.6-902.2 m; 5 m on the west side only at 413-825.6 m and 902.2-1009 m.
##  Block area integrates the belt width, so a block that spans a change in
##  width gets the matching mixed area. The belt runs to the end of the line (1009 m). Distances: from the upland end at Upper and
##  Middle, from the riverbank at Lower (as in the report). Elevations: m NGVD29.
## =============================================================================

geom <- data.frame(transect = c("Upper", "Middle", "Lower"), site = c("MS", "TK", "LK"),
                   length_m = c(1009.0, 411.9, 145.5),
                   sampled_from_m = c(140, 0, 0))   # Upper: trees sampled from 140 m onward only

## Sampled belt along each line (field notes). width_m = total width; sides =
## "both" (half each side of the line) or "W" (west side only).
belt <- data.frame(
  transect = c("Upper", "Upper", "Upper", "Upper", "Middle", "Lower"),
  from_m   = c(5.3,   413.0, 825.6, 902.2,  0.0,   0.0),
  to_m     = c(413.0, 825.6, 902.2, 1009.0, 411.9, 145.5),
  width_m  = c(10,    5,     10,    5,      5,     10),
  sides    = c("both", "W",  "both", "W",   "W",   "both"))
## sampled area (m2) between a and b: overlap of [a, b] with each belt stretch,
## clipped to the sampled start
belt_area <- function(t, a, b) {
  k <- belt[belt$transect == t, ]
  a <- max(a, geom$sampled_from_m[geom$transect == t])
  sum(pmax(0, pmin(b, k$to_m) - pmax(a, k$from_m)) * k$width_m)
}
belt_desc <- function(t, a, b) {
  k <- belt[belt$transect == t, ]; k <- k[pmin(b, k$to_m) > pmax(a, k$from_m), ]
  paste(sprintf("%g m %s", k$width_m, ifelse(k$sides == "both", "both sides", "west side")), collapse = " + ")
}

mk <- read.csv(file.path("data", "transect_markers.csv"))
el <- read.csv(file.path("data", "transect_elevation.csv"))
tr <- read.csv(file.path("data", "trees.csv"), stringsAsFactors = FALSE)
stopifnot(all(geom$transect %in% mk$transect), all(geom$transect %in% el$transect))
z_at <- function(t, x) { e <- el[el$transect == t, ]; approx(e$dist_m, e$z_ngvd29_m, x, rule = 2, ties = mean)$y }

## ---- blocks ---------------------------------------------------------------------
blocks <- do.call(rbind, lapply(seq_len(nrow(geom)), function(i) {
  g <- geom[i, ]; m <- mk[mk$transect == g$transect, ]; m <- m[order(m$dist_m), ]
  stopifnot(!anyDuplicated(m$dist_m), m$dist_m[1] == 0, max(m$dist_m) <= g$length_m)
  n <- nrow(m) - 1
  from <- m$dist_m[1:n]; to <- m$dist_m[2:(n + 1)]
  to[n] <- g$length_m                                  # tail past the last marker joins the last block
  mf <- m$marker[1:n]; mt <- m$marker[2:(n + 1)]
  ## clip to the sampled stretch; a clipped stub shorter than half the median
  ## block joins the next block
  keep <- to > g$sampled_from_m
  from <- pmax(from[keep], g$sampled_from_m); to <- to[keep]; mf <- mf[keep]; mt <- mt[keep]
  if (length(to) > 1 && (to[1] - from[1]) < 0.5 * median(to - from)) {
    to <- to[-1]; from <- from[-2]; mt <- mt[-1]; mf <- mf[-2]
  }
  n <- length(from)
  zs <- lapply(seq_len(n), function(k) z_at(g$transect, seq(from[k], to[k], length.out = 101)))
  data.frame(transect = g$transect, block_id = sprintf("%s_B%02d", g$site, seq_len(n)), block = seq_len(n),
             marker_from = mf, marker_to = mt,
             from_m = from, to_m = to, length_m = to - from,
             area_ha = mapply(belt_area, g$transect, from, to) / 1e4,
             belt_width_m = mapply(belt_area, g$transect, from, to) / (to - from),
             belt = mapply(belt_desc, g$transect, from, to),
             z_mean_m = sapply(zs, mean), z_min_m = sapply(zs, min),
             z_max_m = sapply(zs, max), z_sd_m = sapply(zs, sd))
}))

## ---- stems -> blocks -----------------------------------------------------------------
assign_block <- function(t, x) {
  b <- blocks[blocks$transect == t, ]
  k <- findInterval(x, c(b$from_m, Inf), rightmost.closed = TRUE)
  ifelse(is.na(x), NA, b$block_id[pmax(1, pmin(k, nrow(b)))])
}
tr$block_id <- NA_character_
for (t in geom$transect) { s <- tr$transect == t; tr$block_id[s] <- assign_block(t, tr$dist_m[s]) }
tr$z_ground_m <- NA_real_
for (t in geom$transect) { s <- tr$transect == t & !is.na(tr$dist_m); tr$z_ground_m[s] <- z_at(t, tr$dist_m[s]) }
belt_end <- tapply(belt$to_m, belt$transect, max)
out_of_line <- with(tr, !is.na(dist_m) & (dist_m < geom$sampled_from_m[match(transect, geom$transect)] |
                                           dist_m > belt_end[transect]))
if (any(out_of_line)) {
  warning(sum(out_of_line), " stems lie outside the sampled belt of their transect (kept in the nearest block)")
  print(tr[out_of_line, c("tree_id", "transect", "species", "dist_m", "status")], row.names = FALSE)
}

t1 <- tr$status != "recruit"; t2 <- tr$status %in% c("survivor", "recruit")
blocks$n_stems_t1 <- as.integer(table(factor(tr$block_id[t1], blocks$block_id)))
blocks$n_stems_t2 <- as.integer(table(factor(tr$block_id[t2], blocks$block_id)))
write.csv(blocks, file.path("data", "transect_blocks.csv"), row.names = FALSE)
write.csv(tr[, c("tree_id", "block_id", "z_ground_m")], file.path("data", "tree_geometry.csv"), row.names = FALSE)

## ---- marker coordinates: NAD27 -> NAD83, UTM 17N -----------------------------------
## The report gives marker coordinates in NAD27; GPS (WGS84 / NAD83) differs by
## ~30 m here, so they are converted with NOAA's NADCON5 grid (0.15 m accuracy).
## The grid is cached in data/proj/ (downloaded from cdn.proj.org on first use).
proj_dir <- normalizePath(file.path("data", "proj"), mustWork = FALSE)
dir.create(proj_dir, showWarnings = FALSE)
for (f in c("us_noaa_nadcon5_nad27_nad83_1986_conus.tif", "us_noaa_conus.tif")) {
  if (!file.exists(file.path(proj_dir, f)))
    download.file(paste0("https://cdn.proj.org/", f), file.path(proj_dir, f), mode = "wb", quiet = TRUE)
}
stopifnot(file.exists(file.path(proj_dir, "us_noaa_nadcon5_nad27_nad83_1986_conus.tif")))
Sys.setenv(PROJ_DATA = paste(proj_dir, Sys.getenv("PROJ_DATA", "/usr/share/proj"), sep = .Platform$path.sep),
           PROJ_NETWORK = "OFF")
suppressPackageStartupMessages(library(sf))
crs_in <- c(NAD27 = 4267, NAD83 = 4269, WGS84 = 4326)
utm <- 26917                                          # NAD83 / UTM zone 17N (m)
mk83 <- st_transform(st_as_sf(mk, coords = c("lon_nad27", "lat_nad27"), crs = 4267, remove = FALSE), 4269)
mk$lat_nad83 <- st_coordinates(mk83)[, 2]; mk$lon_nad83 <- st_coordinates(mk83)[, 1]
xy <- st_coordinates(st_transform(mk83, utm)); mk$utm17n_e <- xy[, 1]; mk$utm17n_n <- xy[, 2]
pl <- sf_proj_pipelines("EPSG:4267", "EPSG:4269", AOI = c(-83.2, 29.2, -82.9, 29.6))
pl <- pl[pl$instantiable, ]
if (!nrow(pl) || !grepl("nadcon|us_noaa", pl$definition[1]))
  stop("NAD27 -> NAD83 would not use the NADCON grid; check data/proj/")
nad_shift_m <- with(mk, sqrt(((lat_nad83 - lat_nad27) * 110860)^2 + ((lon_nad83 - lon_nad27) * 96900)^2))
mk$z_ngvd29_m <- mapply(z_at, mk$transect, mk$dist_m)
mk$site <- geom$site[match(mk$transect, geom$transect)]
mk_out <- mk[, c("transect", "site", "marker", "dist_m", "lat_nad27", "lon_nad27", "lat_nad83", "lon_nad83",
                 "utm17n_e", "utm17n_n", "z_ngvd29_m")]
write.csv(mk_out, file.path("data", "transect_markers_gps.csv"), row.names = FALSE)
gps_check <- do.call(rbind, lapply(split(mk, mk$transect), function(m) {
  m <- m[order(m$dist_m), ]; d <- sqrt(diff(m$utm17n_e)^2 + diff(m$utm17n_n)^2)
  data.frame(transect = m$transect[1], gps_path_m = sum(d), tabulated_m = max(m$dist_m),
             max_interval_diff_m = max(abs(d - diff(m$dist_m))))
}))

## ---- wells: GPS position -> distance along the line, offset, profile elevation ---------
## The marker polyline (UTM) carries the tabulated distances; a well is snapped to
## the nearest point on it, and its distance is interpolated between the two
## markers of that interval (so it is on the same scale as the tree distances).
## The well has no surveyed elevation: its ground elevation is the profile
## elevation at that distance (on the centre line; offset reported).
wf <- file.path("data", "well_locations.csv")
tmpl <- data.frame(transect = c("Lower", "Lower", "Upper", "Upper"), well = c("HL1", "HL2", "MS1", "MS2"),
                   water_col = c("HL1", "HL2", "MS1", "MS2"), lat = NA, lon = NA, coord_datum = "WGS84",
                   dist_m = NA, notes = "")
if (!file.exists(wf) || !"lat" %in% names(read.csv(wf))) {
  write.csv(tmpl, wf, row.names = FALSE, na = "")
  cat("Wrote template", wf, "- enter lat, lon (decimal degrees) and coord_datum (WGS84, NAD83 or NAD27),",
      "or dist_m directly\n")
}
wl <- read.csv(wf, stringsAsFactors = FALSE)
snap <- function(t, e, n) {
  m <- mk[mk$transect == t, ]; m <- m[order(m$dist_m), ]
  best <- list(d2 = Inf)
  for (k in seq_len(nrow(m) - 1)) {
    ax <- m$utm17n_e[k]; ay <- m$utm17n_n[k]; bx <- m$utm17n_e[k + 1] - ax; by <- m$utm17n_n[k + 1] - ay
    f <- max(0, min(1, ((e - ax) * bx + (n - ay) * by) / (bx^2 + by^2)))
    px <- ax + f * bx; py <- ay + f * by; d2 <- (e - px)^2 + (n - py)^2
    if (d2 < best$d2) best <- list(d2 = d2, k = k, f = f, cross = bx * (n - ay) - by * (e - ax), dx = e - px)
  }
  ## past the last marker (Upper's line runs 5.3 m beyond marker 94): extend along the last interval
  data.frame(dist_m = m$dist_m[best$k] + best$f * (m$dist_m[best$k + 1] - m$dist_m[best$k]),
             offset_m = sqrt(best$d2), offset_dir = ifelse(sqrt(best$d2) < 0.5, "on line", ifelse(best$dx < 0, "W", "E")),
             at_end = best$f %in% c(0, 1) && best$k %in% c(1, nrow(m) - 1))
}
has_gps <- !is.na(wl$lat) & !is.na(wl$lon)
if (any(has_gps | !is.na(wl$dist_m))) {
  wl$offset_m <- NA; wl$offset_dir <- NA; wl$dist_source <- ifelse(is.na(wl$dist_m), NA, "entered")
  for (i in which(has_gps)) {
    dat <- toupper(ifelse(is.na(wl$coord_datum[i]) || wl$coord_datum[i] == "", "WGS84", wl$coord_datum[i]))
    stopifnot(dat %in% names(crs_in))
    p <- st_coordinates(st_transform(st_sfc(st_point(c(wl$lon[i], wl$lat[i])), crs = crs_in[[dat]]), utm))
    sn <- snap(wl$transect[i], p[1], p[2])
    if (!is.na(wl$dist_m[i]) && abs(wl$dist_m[i] - sn$dist_m) > 5)
      warning(wl$well[i], ": entered dist_m ", wl$dist_m[i], " differs from the GPS position (", round(sn$dist_m, 1), " m)")
    if (is.na(wl$dist_m[i])) { wl$dist_m[i] <- sn$dist_m; wl$dist_source[i] <- "GPS" }
    wl$offset_m[i] <- sn$offset_m; wl$offset_dir[i] <- sn$offset_dir
    if (sn$offset_m > 15) warning(wl$well[i], " lies ", round(sn$offset_m), " m from the transect line - check the coordinates or datum")
  }
  ok <- !is.na(wl$dist_m)
  wl$block_id <- NA; wl$z_ground_ngvd29_m <- NA
  for (i in which(ok)) {
    wl$block_id[i] <- assign_block(wl$transect[i], wl$dist_m[i])
    wl$z_ground_ngvd29_m[i] <- z_at(wl$transect[i], wl$dist_m[i])
  }
  write.csv(wl, file.path("data", "well_positions.csv"), row.names = FALSE, na = "")
  cat("\nWells (ground elevation = profile at the well's distance along the line):\n")
  print(wl[, c("transect", "well", "dist_m", "dist_source", "offset_m", "offset_dir", "block_id", "z_ground_ngvd29_m")],
        row.names = FALSE, digits = 3)
} else cat("\nWell locations not yet entered in", wf, "\n")

## ---- report -------------------------------------------------------------------------
cat("\nBlocks per transect:\n")
print(do.call(rbind, lapply(split(blocks, blocks$transect), function(b) data.frame(
  transect = b$transect[1], blocks = nrow(b), length_m = sprintf("%.1f-%.1f (median %.1f)", min(b$length_m), max(b$length_m), median(b$length_m)),
  area_ha = round(sum(b$area_ha), 3), z_range_m = sprintf("%.2f-%.2f", min(b$z_mean_m), max(b$z_mean_m)),
  blocks_with_t1_stems = sum(b$n_stems_t1 > 0), stems_t1 = sum(b$n_stems_t1), stems_t2 = sum(b$n_stems_t2)))), row.names = FALSE)
cat(sprintf("\nStems without a position (no block): %d (%s)\n", sum(is.na(tr$block_id)),
            paste(names(table(tr$status[is.na(tr$block_id)])), table(tr$status[is.na(tr$block_id)]), sep = " ", collapse = ", ")))
cat("\nMarker coordinates vs tabulated distances (UTM 17N, NAD83):\n"); print(gps_check, digits = 4, row.names = FALSE)
cat("Wrote data/transect_blocks.csv, data/tree_geometry.csv and data/transect_markers_gps.csv\n")
