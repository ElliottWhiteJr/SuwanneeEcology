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
##    well_locations.csv      transect, well, water_col, dist_m, ground_z_ngvd29_m,
##                            notes. A template with dist_m = NA is written on
##                            the first run; fill it in.
##  Outputs (data/):
##    transect_blocks.csv     one row per block (marker interval): transect,
##                            block_id, block, marker_from, marker_to, from_m,
##                            to_m, length_m, belt_width_m, area_ha, z_mean_m,
##                            z_min_m, z_max_m, z_sd_m, n_stems_t1, n_stems_t2
##    tree_geometry.csv       tree_id, block_id, z_ground_m (profile elevation at
##                            the stem; NA where the position is unknown)
##  Run from the project root:  Rscript R/build_geometry.R
##
##  Blocks are the intervals between consecutive survey markers, within the
##  sampled stretch: Upper was sampled from 140 m onward only, so the line before
##  140 m is dropped and the 140-150.5 m stub joins the 150.5-200 m block (marker
##  69 -> 71). Where the line continues past the last marker (Upper: marker 94
##  at 1003.7 m, line 1009.0 m) the tail joins the last block. Distances: from the upland end at Upper and
##  Middle, from the riverbank at Lower (as in the report). Elevations: m NGVD29.
## =============================================================================

geom <- data.frame(transect = c("Upper", "Middle", "Lower"), site = c("MS", "TK", "LK"),
                   length_m = c(1009.0, 411.9, 145.5), belt_width_m = c(10, 5, 10),
                   sampled_from_m = c(140, 0, 0))   # Upper: trees sampled from 140 m onward only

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
             from_m = from, to_m = to, length_m = to - from, belt_width_m = g$belt_width_m,
             area_ha = (to - from) * g$belt_width_m / 1e4,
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
out_of_line <- with(tr, !is.na(dist_m) & (dist_m < geom$sampled_from_m[match(transect, geom$transect)] |
                                           dist_m > geom$length_m[match(transect, geom$transect)]))
if (any(out_of_line)) warning(sum(out_of_line), " stems lie outside the sampled stretch of their transect")

t1 <- tr$status != "recruit"; t2 <- tr$status %in% c("survivor", "recruit")
blocks$n_stems_t1 <- as.integer(table(factor(tr$block_id[t1], blocks$block_id)))
blocks$n_stems_t2 <- as.integer(table(factor(tr$block_id[t2], blocks$block_id)))
write.csv(blocks, file.path("data", "transect_blocks.csv"), row.names = FALSE)
write.csv(tr[, c("tree_id", "block_id", "z_ground_m")], file.path("data", "tree_geometry.csv"), row.names = FALSE)

## ---- wells --------------------------------------------------------------------------
wf <- file.path("data", "well_locations.csv")
if (!file.exists(wf)) {
  write.csv(data.frame(transect = c("Lower", "Lower", "Upper", "Upper"), well = c("HL1", "HL2", "MS1", "MS2"),
                       water_col = c("HL1", "HL2", "MS1", "MS2"), dist_m = NA, ground_z_ngvd29_m = NA, notes = ""),
            wf, row.names = FALSE, na = "")
  cat("Wrote template", wf, "- fill in dist_m (and ground_z_ngvd29_m if surveyed)\n")
}
wl <- read.csv(wf, stringsAsFactors = FALSE)
if (any(!is.na(wl$dist_m))) {
  wl$block_id <- NA; wl$z_profile_m <- NA
  for (i in which(!is.na(wl$dist_m))) {
    wl$block_id[i] <- assign_block(wl$transect[i], wl$dist_m[i])
    wl$z_profile_m[i] <- z_at(wl$transect[i], wl$dist_m[i])
  }
  cat("\nWells (profile elevation at the stated position; compare with surveyed ground_z):\n")
  print(wl[, c("transect", "well", "dist_m", "block_id", "z_profile_m", "ground_z_ngvd29_m")], row.names = FALSE, digits = 3)
} else cat("\nWell locations not yet entered in", wf, "\n")

## ---- report -------------------------------------------------------------------------
cat("\nBlocks per transect:\n")
print(do.call(rbind, lapply(split(blocks, blocks$transect), function(b) data.frame(
  transect = b$transect[1], blocks = nrow(b), length_m = sprintf("%.1f-%.1f (median %.1f)", min(b$length_m), max(b$length_m), median(b$length_m)),
  area_ha = round(sum(b$area_ha), 3), z_range_m = sprintf("%.2f-%.2f", min(b$z_mean_m), max(b$z_mean_m)),
  blocks_with_t1_stems = sum(b$n_stems_t1 > 0), stems_t1 = sum(b$n_stems_t1), stems_t2 = sum(b$n_stems_t2)))), row.names = FALSE)
cat(sprintf("\nStems without a position (no block): %d (%s)\n", sum(is.na(tr$block_id)),
            paste(names(table(tr$status[is.na(tr$block_id)])), table(tr$status[is.na(tr$block_id)]), sep = " ", collapse = ", ")))
cat("Wrote data/transect_blocks.csv and data/tree_geometry.csv\n")
