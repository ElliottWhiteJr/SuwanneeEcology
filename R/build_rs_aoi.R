## Remote-sensing areas of interest for the canopy-change analysis (branch remote-sensing).
##
## Writes the geometry a satellite time series is sampled on, from the Light/Lewis
## marker coordinates already in data/:
##   data/rs_aoi/rs_transects.geojson         one line per transect section (marker order)
##   data/rs_aoi/rs_transect_buffers.geojson  30 m and 90 m buffers around each transect
##                                            (1 and 3 Landsat pixels either side)
##   data/rs_aoi/rs_study_area.geojson        convex hull of all markers, buffered 5 km
##   data/rs_aoi/rs_aoi_summary.csv           length, buffer areas, approximate pixel counts
## Coordinates: NAD27 markers -> NAD83 with the NADCON5 grid (as R/build_geometry.R;
## the shift is ~30 m, one Landsat pixel), written as EPSG:4326 (NAD83 and WGS84 agree
## within ~1 m here) with UTM 17N used for lengths and buffers.
## Run from the repository root:  Rscript R/build_rs_aoi.R
suppressPackageStartupMessages(library(sf))

## ---- NADCON5 grid (same cache and check as R/build_geometry.R) ----
proj_dir <- normalizePath(file.path("data", "proj"), mustWork = FALSE)
dir.create(proj_dir, showWarnings = FALSE, recursive = TRUE)
for (f in c("us_noaa_nadcon5_nad27_nad83_1986_conus.tif", "us_noaa_conus.tif")) {
  if (!file.exists(file.path(proj_dir, f)))
    download.file(paste0("https://cdn.proj.org/", f), file.path(proj_dir, f), mode = "wb", quiet = TRUE)
}
stopifnot(file.exists(file.path(proj_dir, "us_noaa_nadcon5_nad27_nad83_1986_conus.tif")))
Sys.setenv(PROJ_DATA = paste(proj_dir, Sys.getenv("PROJ_DATA", "/usr/share/proj"), sep = .Platform$path.sep),
           PROJ_NETWORK = "OFF")
sf_proj_network(FALSE)
pl <- sf_proj_pipelines(st_crs(4267), st_crs(4269))
if (!nrow(pl) || !grepl("nadcon|us_noaa", pl$definition[1]))
  stop("NAD27 -> NAD83 would not use the NADCON grid; check data/proj/")
utm <- 26917   # NAD83 / UTM 17N

## ---- markers and transect attributes ----
mk <- read.csv("data/light_transect_markers.csv")
tr <- read.csv("data/light_transects.csv")
stopifnot(all(c("transect", "lewis_segment", "marker", "dist_m", "lat_nad27", "lon_nad27") %in% names(mk)),
          all(mk$transect %in% tr$transect), !anyNA(mk$lat_nad27), !anyNA(mk$lon_nad27))
resurveyed <- c(MS = "Upper", TK = "Middle", LK = "Lower")
pts <- st_transform(st_transform(st_as_sf(mk, coords = c("lon_nad27", "lat_nad27"), crs = 4267), 4269), utm)

## ---- one line per transect section, in distance order ----
key <- unique(mk[, c("transect", "lewis_segment")])
lines <- do.call(rbind, lapply(seq_len(nrow(key)), function(i) {
  k <- key[i, ]; p <- pts[pts$transect == k$transect & pts$lewis_segment == k$lewis_segment, ]
  p <- p[order(p$dist_m), ]
  if (nrow(p) < 2) return(NULL)
  xy <- st_coordinates(p); fixed <- character(0)
  ## A marker whose position disagrees with its tabulated distance (step off by > 15 m and
  ## > 50%) is a coordinate error (KN 121 and SN 145 sit ~1.6 km west of their lines):
  ## place it along the previous bearing at the tabulated distance.
  for (j in 2:nrow(xy)) {
    step <- sqrt(sum((xy[j, ] - xy[j - 1, ])^2)); tab <- p$dist_m[j] - p$dist_m[j - 1]
    if (abs(step - tab) > 15 && abs(step - tab) > 0.5 * tab) {
      stopifnot(j >= 3)
      b <- xy[j - 1, ] - xy[j - 2, ]; b <- b / sqrt(sum(b^2))
      xy[j, ] <- xy[j - 1, ] + b * tab; fixed <- c(fixed, p$marker[j])
    }
  }
  if (length(fixed)) message(sprintf("%s %s: marker(s) %s placed by tabulated distance", k$transect, k$lewis_segment, paste(fixed, collapse = ", ")))
  st_sf(transect = k$transect, section = k$lewis_segment, n_markers = nrow(p),
        markers_placed = paste(fixed, collapse = " "),
        geometry = st_sfc(st_linestring(xy[, 1:2]), crs = utm))
}))
a <- tr[match(lines$transect, tr$transect), ]
lines$name <- a$name; lines$reach <- a$reach; lines$rkm <- suppressWarnings(as.numeric(a$rkm))
lines$resurvey <- unname(ifelse(lines$transect %in% names(resurveyed), resurveyed[lines$transect], NA))
lines$length_m <- as.numeric(st_length(lines))

## ---- buffers (flat ends would clip the line ends; round is the conservative choice) ----
buf <- do.call(rbind, lapply(c(30, 90), function(w) {
  b <- st_buffer(lines, w); b$buffer_m <- w; b$area_ha <- as.numeric(st_area(b)) / 1e4; b }))

## ---- study area: hull of all markers + 5 km ----
hull <- st_buffer(st_convex_hull(st_union(pts)), 5000)
area <- st_sf(name = "Lower Suwannee study area (marker hull + 5 km)", area_km2 = as.numeric(st_area(hull)) / 1e6,
              geometry = hull)

## ---- write ----
out <- file.path("data", "rs_aoi"); dir.create(out, showWarnings = FALSE)
w <- function(x, f) { f <- file.path(out, f); if (file.exists(f)) file.remove(f)
  x <- st_transform(x, 4269); st_crs(x) <- 4326   # NAD83 -> WGS84 relabelled (< ~1 m here), avoids a grid-less datum step
  st_write(x, f, quiet = TRUE, layer_options = "COORDINATE_PRECISION=7") }
w(lines, "rs_transects.geojson"); w(buf, "rs_transect_buffers.geojson"); w(area, "rs_study_area.geojson")

sm <- aggregate(cbind(length_m, n_markers) ~ transect + name + reach + rkm, st_drop_geometry(lines), sum)
for (wd in c(30, 90)) {
  ab <- aggregate(area_ha ~ transect, st_drop_geometry(buf[buf$buffer_m == wd, ]), sum)
  sm[[paste0("buffer", wd, "_ha")]] <- ab$area_ha[match(sm$transect, ab$transect)]
  sm[[paste0("buffer", wd, "_landsat_px")]] <- round(sm[[paste0("buffer", wd, "_ha")]] / 0.09)
}
sm$resurvey <- unname(ifelse(sm$transect %in% names(resurveyed), resurveyed[sm$transect], ""))
sm <- sm[order(-sm$rkm), ]
write.csv(sm, file.path(out, "rs_aoi_summary.csv"), row.names = FALSE)
print(sm, row.names = FALSE, digits = 3)
cat(sprintf("study area %.0f km2; files in %s\n", area$area_km2, out))
