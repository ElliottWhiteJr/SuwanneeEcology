## Transect and sampled-belt definitions shared by R/build_geometry.R and
## R/build_block_hydro.R (field notes; see CLAUDE.md "Belt").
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
## sampled belt width (m) at distances x (0 outside the belt or before the sampled start)
belt_width_at <- function(t, x) {
  k <- belt[belt$transect == t, ]
  w <- vapply(x, function(xi) { j <- which(xi >= k$from_m & xi < k$to_m); if (length(j)) k$width_m[j[1]] else 0 }, 0)
  w[x == max(k$to_m)] <- k$width_m[which.max(k$to_m)]
  w * (x >= geom$sampled_from_m[geom$transect == t])
}
belt_desc <- function(t, a, b) {
  k <- belt[belt$transect == t, ]; k <- k[pmin(b, k$to_m) > pmax(a, k$from_m), ]
  paste(sprintf("%g m %s", k$width_m, ifelse(k$sides == "both", "both sides", "west side")), collapse = " + ")
}

