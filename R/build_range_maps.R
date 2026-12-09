## Little (1971-78) range maps vs the Lower Suwannee study area: is each species near a range limit?
## Rscript R/build_range_maps.R [out_dir = cff_outputs/ranges]   (run from the repository root)
## Needs data/little_ranges/<code>.geojson (tools/fetch_range_data.sh) and tools/little_species_map.csv.
suppressPackageStartupMessages({ library(sf); library(maps) })
sf_use_s2(FALSE)
arg <- function(i, def) { a <- commandArgs(TRUE); if (length(a) >= i && nzchar(a[i])) a[i] else def }
d <- arg(1, "cff_outputs/ranges"); dir.create(d, FALSE, TRUE); raw <- Sys.getenv("CFF_LITTLE_DIR", "data/little_ranges")
mp <- read.csv("tools/little_species_map.csv", stringsAsFactors = FALSE)
AEA <- 5070                                                   # CONUS Albers, metres
mk <- read.csv("data/light_transect_markers.csv")
tr <- aggregate(cbind(lat_nad27, lon_nad27) ~ transect, mk, mean)
site <- st_transform(st_as_sf(tr, coords = c("lon_nad27", "lat_nad27"), crs = 4267), AEA)
hull <- st_convex_hull(st_union(site)); cen <- st_centroid(hull)
## coastline: boundary of the US land polygon; range edges within 25 km of it are coast, not range limits
us <- st_transform(st_as_sf(maps::map("usa", plot = FALSE, fill = TRUE)), AEA) |> st_make_valid() |> st_union()
coast_buf <- st_buffer(st_cast(st_boundary(us), "MULTILINESTRING"), 25000)
st_lab <- function(g) { b <- st_bbox(g); b }
res <- list(); geoms <- list()
for (i in seq_len(nrow(mp))) {
  code <- mp$code[i]; lc <- mp$little[i]
  if (lc == "" || !file.exists(file.path(raw, paste0(lc, ".geojson")))) {
    res[[code]] <- data.frame(code = code, little = lc, in_range = NA, dist_in_km = NA, dist_limit_km = NA, limit_dir = NA,
                              part_area_km2 = NA, range_area_km2 = NA, south_lat = NA, note = mp$note[i]); next }
  x <- st_read(file.path(raw, paste0(lc, ".geojson")), quiet = TRUE)
  if (is.na(st_crs(x))) st_crs(x) <- 4267
  x <- st_make_valid(st_transform(x, AEA))
  pres <- st_union(x[x$CODE == 1, ]); hole <- x[x$CODE == 0, ]
  if (nrow(hole)) pres <- st_difference(pres, st_union(hole))
  pres <- st_make_valid(pres); geoms[[code]] <- pres
  parts <- st_cast(pres, "POLYGON")
  dsite <- as.numeric(st_distance(site, pres))                 # 0 when a transect is inside
  inside <- dsite <= 10000                                      # 10 km tolerance for the coarse coastline
  ## nearest non-coastal range limit from the study-area centroid
  ## drop small holes (lakes such as Okeechobee, < 10,000 km2) so their shores are not counted as range limits
  fill <- st_sfc(lapply(st_geometry(parts), function(g) { r <- unclass(g)
    keep <- c(TRUE, vapply(r[-1], function(h) as.numeric(st_area(st_sfc(st_polygon(list(h)), crs = AEA))) >= 1e10, logical(1)))
    st_polygon(r[keep]) }), crs = AEA)
  fill <- fill[as.numeric(st_area(fill)) >= 1e9]                # and slivers < 1,000 km2 (digitising islands)
  bd <- st_difference(st_cast(st_boundary(st_union(fill)), "MULTILINESTRING"), coast_buf)
  if (length(bd) && !st_is_empty(bd)) {
    dl <- as.numeric(st_distance(cen, bd)) / 1000
    np <- st_cast(st_nearest_points(cen, bd), "POINT")[2]
    v <- st_coordinates(st_transform(np, 4326)) - st_coordinates(st_transform(cen, 4326))
    ang <- (atan2(v[1] * cos(29.4 * pi / 180), v[2]) * 180 / pi) %% 360
    dir <- c("N", "NE", "E", "SE", "S", "SW", "W", "NW")[(round(ang / 45) %% 8) + 1]
  } else { dl <- NA; dir <- NA }
  hit <- which(lengths(st_intersects(parts, st_buffer(hull, 10000))) > 0)
  bb <- st_bbox(st_transform(pres, 4326))
  res[[code]] <- data.frame(code = code, little = lc, in_range = sum(inside) / length(inside),
    dist_in_km = min(dsite) / 1000, dist_limit_km = dl, limit_dir = dir,
    part_area_km2 = if (length(hit)) sum(as.numeric(st_area(parts[hit]))) / 1e6 else 0,
    range_area_km2 = as.numeric(st_area(pres)) / 1e6, south_lat = unname(bb["ymin"]), note = mp$note[i])
}
out <- do.call(rbind, res)
## edge classes
out$edge <- with(out, ifelse(is.na(in_range), "no map",
  ifelse(in_range == 0, "outside mapped range",
  ifelse(dist_limit_km <= 50 | part_area_km2 < 5e4, "at range limit (≤ 50 km or small outlier)",
  ifelse(dist_limit_km <= 150, "near range limit (50–150 km)", "interior (> 150 km)")))))
print(out[order(out$dist_limit_km), c("code", "in_range", "dist_in_km", "dist_limit_km", "limit_dir", "part_area_km2", "edge")], row.names = FALSE)
write.csv(out, file.path(d, "range_position.csv"), row.names = FALSE)
saveRDS(list(out = out, geoms = geoms, site = site, cen = cen, us = us), file.path(d, "ranges.rds"))
