## Tropical-cyclone exposure at each Big Bend river mouth, 1984-2025 (branch regional-drought-decline).
##
##   Rscript R/build_bigbend_storms.R
## After R/build_storm_events.R (data/storm_tracks.csv: HURDAT2 best tracks of storms within 200 statute miles of the
## Suwannee study boundary, which reaches every Big Bend mouth within ~70 mi) and R/build_bigbend_sample.R.
## Mouth = the sample pixel nearest the mouth on each river (UTM 17N). Tracks are interpolated at 15 min; per storm and
## river: closest approach (statute miles), time, wind (kt) and category there, and side (the mouth to the right of the
## track, the onshore-wind side of a north-moving storm in the northern hemisphere, gets the larger surge).
## Output: data/bigbend/bb_storm_exposure.csv (storms within 100 mi of at least one mouth).
suppressPackageStartupMessages({ library(data.table); library(sf) })
od <- file.path("data", "bigbend")
tr <- fread(file.path("data", "storm_tracks.csv"))[, t := as.POSIXct(time_utc, tz = "UTC")][as.integer(format(t, "%Y")) >= 1984]
smp <- fread(file.path(od, "bb_sample.csv"))
mouth <- smp[order(rkm_nhd), .SD[1], by = river][, .(river, x, y, rkm_nhd)]
ll <- st_coordinates(st_transform(st_as_sf(mouth, coords = c("x", "y"), crs = 32617), 4326)); mouth[, `:=`(lon = ll[, 1], lat = ll[, 2])]
print(mouth)
hav <- function(lat1, lon1, lat2, lon2) { r <- pi / 180; a <- sin((lat2 - lat1) * r / 2)^2 + cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2
  2 * 3958.8 * asin(sqrt(pmin(1, a))) }
cat_of <- function(w) as.character(cut(w, c(-Inf, 34, 64, 83, 96, 113, 137, Inf), c("TD", "TS", "1", "2", "3", "4", "5"), right = FALSE))
res <- tr[order(storm_id, t), {
  tt <- seq(min(t), max(t), by = 900); f <- function(v) approx(as.numeric(t), v, as.numeric(tt))$y
  la <- f(lat); lo <- f(lon); wk <- f(wind_kt)
  rbindlist(lapply(seq_len(nrow(mouth)), function(i) { d <- hav(la, lo, mouth$lat[i], mouth$lon[i]); k <- which.min(d)
    ## side: sign of the cross product of the track direction and the vector to the mouth (negative = mouth to the right)
    k2 <- min(length(tt), k + 1); k1 <- max(1, k - 1)
    cr <- (lo[k2] - lo[k1]) * (mouth$lat[i] - la[k]) - (la[k2] - la[k1]) * (mouth$lon[i] - lo[k])
    data.table(river = mouth$river[i], closest_mi = d[k], closest_time_utc = format(tt[k], "%Y-%m-%d %H:%M"), wind_kt = wk[k],
               category = cat_of(wk[k]), side = fifelse(cr < 0, "right", "left")) })) }, by = .(storm_id, name)]
res <- res[, if (min(closest_mi) <= 100) .SD, by = .(storm_id, name)]
setorder(res, closest_time_utc, river)
fwrite(res, file.path(od, "bb_storm_exposure.csv"))
w <- dcast(res[closest_mi <= 60], storm_id + name ~ river, value.var = "closest_mi", fun.aggregate = function(z) if (length(z)) round(min(z)) else NA_real_, fill = NA)
print(merge(w, res[, .(year = substr(min(closest_time_utc), 1, 4), max_wind_kt = round(max(wind_kt[closest_mi <= 60]))), by = .(storm_id, name)], by = c("storm_id", "name"))[order(year)])
