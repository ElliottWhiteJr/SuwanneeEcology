## Ground observations scaled to Landsat pixels, and what EVI / NDMI phenology and trends say about them
## (branch rs-ground-link; after R/fetch_landsat.R, R/build_full_hydro.R and R/build_full_resurvey.R).
##
## Cells: the 30 m Landsat cells (UTM 17N grid, EPSG 32617; pixel centres on multiples of 30 m)
## crossed by each transect's sampled belt. Belt area per cell from a 0.5 m point grid along and
## across the belt:
##   - MS, TK, LK: belt from R/geometry_defs.R (field notes; Light's 1996 survey from 5.3 m, the
##     resurvey from MS's sampled start at 140 m);
##   - the other nine Light transects: sides with >= 5% of the trees in the section; a one-sided
##     section is a 5 m strip (LL, TK, KN and FK East: area / length = 5.0-5.1 m), and a two-sided
##     section gets the rest of the transect's area spread over both sides (CF, KI, SH, BC, DM 10 m;
##     SN 13 m; FK West 10 m).
## Trees: placed at their distance along the line (interpolated between markers by tabulated
## distance, extrapolated along the end bearing), offset to the middle of their recorded side's
## strip; resurvey trees at Upper and Lower have no side and sit on the centre line in two-sided
## stretches, on the west strip in one-sided ones. Recruits have no positions and are left out.
##
## Ground metrics per cell (Light 1996, live trees): basal area per ha of belt, Taxodium distichum
## and evergreen shares of basal area, river-stage hydroperiod 1996-2016 (R/build_full_hydro.R,
## tree mean), projected 1996-2017 basal-area change (species x transect ratio from
## full_resurvey_species.csv applied to the cell's composition, so within a transect it varies
## only by composition). Resurvey (MS, TK, LK): observed basal-area change and stem mortality.
##
## Cross-sensor calibration: landsat_xcal() in R/landsat_screen.R (CFF_LS_XCAL; default "local":
## Landsat 7 dropped after 2016 and each index put on the Landsat 7 scale with offsets estimated on
## the whole 90 m sample, the same offsets as R/landsat_composites.R; "roy" as sensitivity run).
## Remote-sensing metrics per cell (screened as R/landsat_composites.R, R/landsat_screen.R):
##   - leaf-on (May-Sep) annual medians: Sen slope 1996-2017 (>= 12 years), early (1986-1997)
##     and late (2008-2019) means of the annual medians;
##   - two-harmonic seasonal curve fitted to every screened observation in each period (>= 40
##     observations in >= 8 months, both seasons covered; one refit after dropping residuals
##     beyond 4 MAD): seasonal range (max - min of the curve), peak day of year, annual mean;
##     changes late - early.
## Tests (each can reject):
##   H1  cells with more Taxodium change their seasonal cycle least: |delta range| and |delta peak
##       DOY| ~ Taxodium share + evergreen share + transect; null: circular shift of the ground
##       values along each line within its transect (keeps the spatial autocorrelation of both).
##   H2  Taxodium cells have non-negative EVI and NDMI trends: median Sen slope of cells with
##       Taxodium share >= 0.5 (transect-cluster bootstrap) and the within-transect slope on share.
##   H3  leaf-on EVI falls and NDMI rises toward the coast (Spearman of transect means with river km) and
##       their central tendency shifted lower (late - early quantiles of all leaf-on observations
##       in the belt cells, by transect; year-block bootstrap), more so toward the coast.
##   G   ground link: cell index change against observed basal-area change and mortality (MS, TK,
##       LK) and against projected change (12 transects), within transect, circular-shift null;
##       and transect medians against projected change across the 12 transects.
## Outputs: data/landsat/rs_cells.csv, rs_cell_curves.csv, rs_transect_quantiles.csv,
## rs_ground_tests.csv; figures cff_outputs/landsat/fL3-fL6.
suppressPackageStartupMessages({ library(data.table); library(sf); library(ggplot2) })
source(file.path("R", "palette.R"))   # shared colour-blind-safe palette
source(file.path("R", "landsat_screen.R")); source(file.path("R", "geometry_defs.R"))
set.seed(20261210)
out <- file.path("data", "landsat"); figd <- file.path("cff_outputs", "landsat"); dir.create(figd, showWarnings = FALSE, recursive = TRUE)
utm <- 32617; cs <- 30
min_belt <- as.numeric(Sys.getenv("CFF_RS_MIN_BELT_M2", "60"))   # belt area a cell needs to enter the cell tests
n_perm <- as.integer(Sys.getenv("CFF_N_PERM", "999"))
yr_env <- function(k, d) { v <- as.integer(strsplit(Sys.getenv(k, d), ":")[[1]]); v[1]:v[2] }
early <- yr_env("CFF_RS_EARLY", "1986:1997"); late <- yr_env("CFF_RS_LATE", "2008:2019"); t1 <- 1996; t2 <- 2017
xcal <- Sys.getenv("CFF_LS_XCAL", "local"); l7_end <- as.integer(Sys.getenv("CFF_LS_L7_END", if (xcal == "local") "2016" else "2100"))
tag <- Sys.getenv("CFF_RS_TAG", ""); sfx <- if (nzchar(tag)) paste0("_", tag) else ""
cat(sprintf("periods early %d-%d, late %d-%d; cross-sensor calibration %s; Landsat 7 to %d; min belt %g m2\n",
            min(early), max(early), min(late), max(late), xcal, l7_end, min_belt))
on_m <- 5:9
idx <- c("evi", "ndmi")
evergreen <- c("sabpal", "magvir", "perpal", "junsil", "pintae", "quevir", "quelau", "ilecas", "ileopa", "myrcer", "cyrrac")
resurveyed <- c(Upper = "MS", Middle = "TK", Lower = "LK")

## ---- lines and marker distances ----
ln <- st_transform(st_read(file.path("data", "rs_aoi", "rs_transects.geojson"), quiet = TRUE), utm)
ln$section[is.na(ln$section)] <- ""
mk <- fread(file.path("data", "light_transect_markers.csv")); mk[is.na(lewis_segment), lewis_segment := ""]
tr <- fread(file.path("data", "light_transects.csv"))[!is.na(suppressWarnings(as.numeric(rkm))) & transect %in% ln$transect,
       .(transect, name, reach, rkm = as.numeric(rkm), area_m2)]
geo <- lapply(seq_len(nrow(ln)), function(i) {
  xy <- st_coordinates(ln[i, ])[, 1:2]
  d <- sort(mk[transect == ln$transect[i] & lewis_segment == ln$section[i], dist_m])
  stopifnot(length(d) == nrow(xy))
  list(transect = ln$transect[i], section = ln$section[i], xy = xy, d = d)
})
names(geo) <- paste(ln$transect, ln$section)
sec_len <- sapply(geo, function(g) max(g$d))
## position (x, y) and left normal at distance d along a section
along <- function(g, d) {
  j <- pmin(pmax(findInterval(d, g$d, all.inside = TRUE), 1), length(g$d) - 1)
  v <- g$xy[j + 1, , drop = FALSE] - g$xy[j, , drop = FALSE]; L <- sqrt(rowSums(v^2)); u <- v / L
  f <- (d - g$d[j]) / (g$d[j + 1] - g$d[j])
  p <- g$xy[j, , drop = FALSE] + v * f
  list(x = p[, 1], y = p[, 2], nx = -u[, 2], ny = u[, 1])
}
compass <- list(n = c(0, 1), s = c(0, -1), e = c(1, 0), w = c(-1, 0), N = c(0, 1), S = c(0, -1), E = c(1, 0), W = c(-1, 0))
## sign that turns the left normal toward a compass side
side_sign <- function(a, side) {
  u <- t(sapply(side, function(s) compass[[s]]))
  sign(a$nx * u[, 1] + a$ny * u[, 2])
}

## ---- belts ----
lt <- fread(file.path("data", "light_trees.csv")); lt[is.na(lewis_segment), lewis_segment := ""]
lt[, tree_id := sprintf("L_%s_%04d", transect, seq_len(.N)), by = transect]   # as R/build_full_hydro.R
lt <- lt[live == TRUE]
## Light belt pieces: transect, section, from, to, side, inner, outer offset (m)
belt_light <- rbindlist(lapply(geo, function(g) {
  t <- g$transect; s <- g$section; L <- max(g$d)
  if (t %in% resurveyed) {
    k <- belt[belt$transect == names(resurveyed)[resurveyed == t], ]
    return(rbindlist(lapply(seq_len(nrow(k)), function(j) {
      if (k$sides[j] == "both") data.table(from = k$from_m[j], to = k$to_m[j], side = c("L", "R"), inner = 0, outer = k$width_m[j] / 2)
      else data.table(from = k$from_m[j], to = k$to_m[j], side = "W", inner = 0, outer = k$width_m[j]) }))[, `:=`(transect = t, section = s)])
  }
  sd <- lt[transect == t & lewis_segment == s, table(tolower(side))]; sd <- names(sd)[sd >= 0.05 * sum(sd)]
  data.table(transect = t, section = s, from = 0, to = L, side = sd, inner = 0, outer = NA_real_)
}), use.names = TRUE)
for (t in setdiff(unique(belt_light$transect), resurveyed)) {
  b <- belt_light[transect == t]; ns <- b[, .N, by = section]
  one <- ns[N == 1, section]; two <- ns[N == 2, section]
  len1 <- if (length(one)) sum(sec_len[paste(t, one)]) else 0; len2 <- if (length(two)) sum(sec_len[paste(t, two)]) else 0
  w2 <- if (length(two)) (tr[transect == t, area_m2] - 5 * len1) / len2 else NA
  belt_light[transect == t & section %in% one, outer := 5]
  if (length(two)) belt_light[transect == t & section %in% two, outer := w2 / 2]
}
belt_survey <- copy(belt_light[transect %in% resurveyed])
belt_survey[transect == "MS", from := pmax(from, geom$sampled_from_m[geom$transect == "Upper"])]
belt_survey <- belt_survey[to > from]
cat("Light belt widths (total, m):\n"); print(belt_light[, .(width = sum(outer - inner)), by = .(transect, section, from)][, .(width = paste(unique(round(width, 1)), collapse = "/")), by = transect])

## belt point grid -> belt area per cell
belt_cells <- function(b) {
  rbindlist(lapply(seq_len(nrow(b)), function(i) {
    r <- b[i]; g <- geo[[paste(r$transect, r$section)]]
    d <- seq(r$from + 0.25, r$to - 0.25, by = 0.5); o <- seq(r$inner + 0.25, r$outer - 0.25, by = 0.5)
    a <- along(g, d)
    sg <- if (r$side %in% c("L", "R")) rep(if (r$side == "L") 1 else -1, length(d)) else side_sign(a, rep(r$side, length(d)))
    pts <- CJ(k = seq_along(d), o = o)
    x <- a$x[pts$k] + sg[pts$k] * a$nx[pts$k] * pts$o; y <- a$y[pts$k] + sg[pts$k] * a$ny[pts$k] * pts$o
    data.table(transect = r$transect, section = r$section, d = d[pts$k], cx = round(x / cs) * cs, cy = round(y / cs) * cs)
  }))[, .(belt_m2 = .N * 0.25, d_mid = mean(d)), by = .(transect, section, cx, cy)]
}
cl <- belt_cells(belt_light); cr <- belt_cells(belt_survey)
cat(sprintf("Light belt: %.0f m2 in %d cells (Light's tabulated area %.0f m2)\n", sum(cl$belt_m2), nrow(cl), sum(tr$area_m2)))

## ---- trees to cells ----
place <- function(t, s, d, side, offset) {
  g <- geo[[paste(t, s)]]; a <- along(g, d)
  sg <- numeric(length(d)); has <- !is.na(side) & side != ""
  if (any(has)) sg[has] <- side_sign(lapply(a, `[`, has), side[has])
  list(cx = round((a$x + sg * a$nx * offset) / cs) * cs, cy = round((a$y + sg * a$ny * offset) / cs) * cs)
}
## strip-centre offset for each Light tree
lt[, offset := {
  b <- belt_light[transect == .BY$transect & section == .BY$lewis_segment]
  sapply(dist_m, function(x) { j <- which(x >= b$from & x < b$to | x >= max(b$to) & b$to == max(b$to)); if (length(j)) (b$outer[j[1]] + b$inner[j[1]]) / 2 else 2.5 })
}, by = .(transect, lewis_segment)]
lt[, c("cx", "cy") := place(.BY$transect, .BY$lewis_segment, dist_m, tolower(side), offset), by = .(transect, lewis_segment)]
hy <- fread(file.path("data", "full_tree_hydro.csv"))[window == "between"]
lt[, hp := hy$hydroperiod[match(tree_id, hy$tree_id)]]
fr <- fread(file.path("data", "full_resurvey_species.csv"))
fr_t <- fr[, .(ratio_t = sum(ba_2017_mean) / sum(ba_1996_m2)), by = transect]
lt[, ratio := fr$ba_2017_mean[match(paste(transect, code), paste(fr$transect, fr$species))] /
              fr$ba_1996_m2[match(paste(transect, code), paste(fr$transect, fr$species))]]
lt[is.na(ratio), ratio := fr_t$ratio_t[match(transect, fr_t$transect)]]
gl <- lt[, .(n_trees = .N, ba_m2 = sum(ba_m2), tax_share = sum(ba_m2[code == "taxdis"]) / sum(ba_m2),
             evg_share = sum(ba_m2[code %in% evergreen]) / sum(ba_m2), nysaqu_share = sum(ba_m2[code == "nysaqu"]) / sum(ba_m2),
             hydroperiod = mean(hp, na.rm = TRUE), proj_change = sum(ba_m2 * ratio) / sum(ba_m2) - 1),
         by = .(transect, cx, cy)]
cells <- merge(cl[, .(belt_m2 = sum(belt_m2), d_mid = weighted.mean(d_mid, belt_m2), section = section[which.max(belt_m2)]), by = .(transect, cx, cy)],
               gl, by = c("transect", "cx", "cy"), all.x = TRUE)
lost <- lt[!cells, on = .(transect, cx, cy)]
cat(sprintf("Light trees placed outside a belt cell: %d of %d (edge rounding); kept in their cell's totals\n", nrow(lost), nrow(lt)))
if (nrow(lost)) cells <- rbind(cells, lost[, .(belt_m2 = 0, d_mid = mean(dist_m), section = lewis_segment[1], n_trees = .N, ba_m2 = sum(ba_m2),
  tax_share = sum(ba_m2[code == "taxdis"]) / sum(ba_m2), evg_share = sum(ba_m2[code %in% evergreen]) / sum(ba_m2),
  nysaqu_share = sum(ba_m2[code == "nysaqu"]) / sum(ba_m2), hydroperiod = mean(hp, na.rm = TRUE),
  proj_change = sum(ba_m2 * ratio) / sum(ba_m2) - 1), by = .(transect, cx, cy)])
cells[is.na(n_trees), `:=`(n_trees = 0L, ba_m2 = 0)]
cells[, ba_m2_ha := fifelse(belt_m2 > 0, ba_m2 / belt_m2 * 1e4, NA_real_)]

## resurvey trees
rt <- fread(file.path("data", "trees.csv"))[!is.na(dist_m) & status != "recruit" & !(multistem %in% TRUE)]
rt[, site := resurveyed[transect]]
rt[, side2 := fifelse(!is.na(side) & side != "", side,
      fifelse(belt_width_at(transect[1], dist_m) == 5, "W", NA_character_)), by = transect]
rt[, offset := fifelse(is.na(side2), 0, 2.5)]
rt[, c("cx", "cy") := place(.BY$site, "", dist_m, side2, offset), by = site]
rt[, `:=`(ba1 = pi * (dbh1 / 200)^2, ba2 = fifelse(status == "survivor", pi * (dbh2 / 200)^2, 0))]
gr <- rt[, .(n_t1 = .N, ba_t1 = sum(ba1), ba_t2 = sum(ba2), mortality = mean(status == "dead"),
             tax_share_t1 = sum(ba1[species == "taxdis"]) / sum(ba1)), by = .(transect = site, cx, cy)]
gr[, obs_change := ba_t2 / ba_t1 - 1]
## ---- the same belts and trees on the Sentinel-2 10 m grid (edges on multiples of 10 m), for R/sentinel2_check.R ----
s2c <- function(v) floor(v / 10) * 10 + 5
belt10 <- function(b, set) rbindlist(lapply(seq_len(nrow(b)), function(i) {
  r <- b[i]; g <- geo[[paste(r$transect, r$section)]]
  d <- seq(r$from + 0.25, r$to - 0.25, by = 0.5); o <- seq(r$inner + 0.25, r$outer - 0.25, by = 0.5); a <- along(g, d)
  sg <- if (r$side %in% c("L", "R")) rep(if (r$side == "L") 1 else -1, length(d)) else side_sign(a, rep(r$side, length(d)))
  pts <- CJ(k = seq_along(d), o = o)
  data.table(transect = r$transect, section = r$section, x = s2c(a$x[pts$k] + sg[pts$k] * a$nx[pts$k] * pts$o), y = s2c(a$y[pts$k] + sg[pts$k] * a$ny[pts$k] * pts$o), d = d[pts$k]) }))[
  , .(belt_m2 = .N * 0.25, d_mid = mean(d), set = set), by = .(transect, section, x, y)]
xy <- function(t, s, d, side, offset) { g <- geo[[paste(t, s)]]; a <- along(g, d)
  sg <- numeric(length(d)); has <- !is.na(side) & side != ""; if (any(has)) sg[has] <- side_sign(lapply(a, `[`, has), side[has])
  list(x = a$x + sg * a$nx * offset, y = a$y + sg * a$ny * offset) }
if (sfx == "") {
  fwrite(rbind(belt10(belt_light, "light"), belt10(belt_survey, "survey")), file.path(out, "rs_belt_s2cells.csv"))
  t10 <- rbind(lt[, c(list(set = "light", tree_id = tree_id, species = code, dist_m = dist_m, ba1 = ba_m2, ba2 = NA_real_, status = "live1996"), xy(.BY$transect, .BY$lewis_segment, dist_m, tolower(side), offset)), by = .(transect, lewis_segment)][, lewis_segment := NULL],
               rt[, c(list(set = "survey", tree_id = tree_id, species = species, dist_m = dist_m, ba1 = ba1, ba2 = ba2, status = status), xy(.BY$transect, "", dist_m, side2, offset)), by = .(transect = site)])
  t10[, `:=`(s2x = s2c(x), s2y = s2c(y))]
  fwrite(t10, file.path(out, "rs_trees_s2cells.csv")) }
crs <- cr[, .(belt_survey_m2 = sum(belt_m2)), by = .(transect, cx, cy)]
cells <- merge(cells, merge(crs, gr, by = c("transect", "cx", "cy"), all = TRUE), by = c("transect", "cx", "cy"), all = TRUE)
cells[is.na(belt_m2), belt_m2 := 0]
cells[, pixel := sprintf("%d_%d_%d", utm, as.integer(cx), as.integer(cy))]
cells <- merge(cells, tr[, .(transect, name, reach, rkm)], by = "transect")
## along-line order for the circular shifts (sections in file order)
off <- cumsum(c(0, head(sec_len, -1))); names(off) <- names(sec_len)
cells[is.na(section), section := ""]
cells[is.na(d_mid), d_mid := 0]
cells[, pos := d_mid + off[paste(transect, section)]]
setorder(cells, -rkm, pos)

## ---- Landsat observations in the cells ----
obs <- readRDS(file.path(out, "landsat_obs.rds"))
px <- fread(file.path(out, "landsat_pixels.csv"))
scr <- landsat_screened(obs, px); obs <- scr$obs; rm(scr)
xc <- landsat_xcal(obs); obs <- xc$obs[pixel %in% cells$pixel]; xc <- xc$offsets
cat("cross-sensor offsets (added to each index; estimated on the whole 90 m sample):\n"); print(xc[index %in% idx])
miss <- setdiff(cells$pixel, unique(obs$pixel))
cat(sprintf("cells: %d (%d with belt >= %g m2); %d observations kept; %d cells outside the 90 m sample\n",
            nrow(cells), sum(cells$belt_m2 >= min_belt), min_belt, nrow(obs), length(miss)))

## leaf-on annual medians
lo <- obs[month %in% on_m, c(.(n = .N), lapply(.SD, median)), by = .(pixel, year), .SDcols = idx]
sen <- function(y, x) { if (length(x) < 2) return(NA_real_); k <- combn(length(x), 2); median((y[k[2, ]] - y[k[1, ]]) / (x[k[2, ]] - x[k[1, ]])) }
rs1 <- lo[, {
  b <- year >= t1 & year <= t2; e <- year %in% early; l <- year %in% late
  r <- list(n_years_trend = sum(b), n_years_early = sum(e), n_years_late = sum(l))
  for (v in idx) {
    y <- get(v)
    r[[paste0(v, "_slope_dec")]] <- if (sum(b) >= 12) 10 * sen(y[b], year[b]) else NA_real_
    r[[paste0(v, "_on_early")]] <- if (sum(e) >= 6) mean(y[e]) else NA_real_
    r[[paste0(v, "_on_late")]] <- if (sum(l) >= 6) mean(y[l]) else NA_real_
  }
  r }, by = pixel]

## harmonic seasonal curves
doys <- 1:365
harm_fit <- function(y, doy, mon) {
  if (length(y) < 40 || length(unique(mon)) < 8 || !any(mon %in% c(12, 1, 2)) || !any(mon %in% 6:8)) return(NULL)
  w <- 2 * pi * doy / 365.25
  X <- cbind(1, cos(w), sin(w), cos(2 * w), sin(2 * w))
  f <- lm.fit(X, y); r <- f$residuals; keep <- abs(r - median(r)) <= 4 * mad(r)
  f <- lm.fit(X[keep, , drop = FALSE], y[keep])
  wd <- 2 * pi * doys / 365.25
  cv <- drop(cbind(1, cos(wd), sin(wd), cos(2 * wd), sin(2 * wd)) %*% f$coefficients)
  list(curve = cv, range = max(cv) - min(cv), peak = doys[which.max(cv)], trough = doys[which.min(cv)],
       mean = mean(cv), n = sum(keep), rmse = sqrt(mean(f$residuals^2)))
}
obs[, period := fifelse(year %in% early, "early", fifelse(year %in% late, "late", NA_character_))]
hf <- list(); curves <- list()
for (v in idx) for (p in c("early", "late")) {
  o <- obs[period == p]
  res <- o[, { h <- harm_fit(get(v), doy, month)
               if (is.null(h)) list(range = NA_real_, peak = NA_integer_, mean = NA_real_, n = .N, rmse = NA_real_)
               else { curves[[length(curves) + 1]] <<- data.table(pixel = .BY$pixel, index = v, period = p, doy = doys, value = h$curve)
                      list(range = h$range, peak = h$peak, mean = h$mean, n = h$n, rmse = h$rmse) } }, by = pixel]
  setnames(res, c("range", "peak", "mean", "n", "rmse"), paste(v, c("range", "peak", "mean", "nobs", "rmse"), p, sep = "_"))
  hf[[paste(v, p)]] <- res
}
rs2 <- Reduce(function(a, b) merge(a, b, by = "pixel", all = TRUE), hf)
curves <- rbindlist(curves)
cells <- merge(cells, merge(rs1, rs2, by = "pixel", all = TRUE), by = "pixel", all.x = TRUE)
circ <- function(a, b) { d <- (b - a) %% 365; ifelse(d > 182.5, d - 365, d) }
for (v in idx) {
  cells[, paste0(v, "_d_range") := get(paste0(v, "_range_late")) - get(paste0(v, "_range_early"))]
  cells[, paste0(v, "_d_peak") := circ(get(paste0(v, "_peak_early")), get(paste0(v, "_peak_late")))]
  cells[, paste0(v, "_d_mean") := get(paste0(v, "_mean_late")) - get(paste0(v, "_mean_early"))]
  cells[, paste0(v, "_d_on") := get(paste0(v, "_on_late")) - get(paste0(v, "_on_early"))]
}
setorder(cells, -rkm, pos)
fwrite(cells, file.path(out, paste0("rs_cells", sfx, ".csv")))
fwrite(curves, file.path(out, paste0("rs_cell_curves", sfx, ".csv"))); fwrite(xc, file.path(out, paste0("rs_sensor_offsets", sfx, ".csv")))

## ---- tests ----
tests <- list()
add <- function(...) tests[[length(tests) + 1]] <<- data.table(...)
## within-transect regression with circular-shift null: the ground columns (g) are shifted
## together along each transect's cell order; returns estimate, SE and two-sided / one-sided p
shift_test <- function(d, y, x, covs = character(0), alt = c("two", "less", "greater")) {
  alt <- match.arg(alt)
  d <- d[!is.na(get(y)) & !is.na(get(x)) & Reduce(`&`, lapply(covs, function(cv) !is.na(get(cv))), init = TRUE)]
  if (nrow(d) < 10) return(list(n = nrow(d), est = NA, se = NA, p = NA, p2 = NA, p_lm = NA))
  multi <- uniqueN(d$transect) > 1
  fml <- as.formula(paste(y, "~", paste(c(x, covs, if (multi) "transect"), collapse = " + ")))
  fit <- lm(fml, data = d); est <- coef(fit)[[x]]; se <- summary(fit)$coefficients[x, 2]
  g <- c(x, covs); ix <- split(seq_len(nrow(d)), d$transect)
  null <- replicate(n_perm, {
    dd <- copy(d)
    for (k in ix) if (length(k) > 2) { s <- sample(seq_len(length(k) - 1), 1); kk <- k[(seq_along(k) + s - 1) %% length(k) + 1]
      for (cv in g) set(dd, i = k, j = cv, value = d[[cv]][kk]) }
    coef(lm(fml, data = dd))[[x]] })
  p2 <- (1 + sum(abs(null) >= abs(est))) / (n_perm + 1)
  p <- switch(alt, two = p2, less = (1 + sum(null <= est)) / (n_perm + 1), greater = (1 + sum(null >= est)) / (n_perm + 1))
  list(n = nrow(d), est = est, se = se, p = p, p2 = p2, p_lm = summary(fit)$coefficients[x, 4])
}
ck <- cells[belt_m2 >= min_belt & n_trees >= 1]
cat(sprintf("cells in the tests: %d (%s)\n", nrow(ck), paste(ck[, .N, by = transect][, paste(transect, N)], collapse = ", ")))

## H1: change of the seasonal cycle vs Taxodium share
for (v in idx) ck[, paste0(v, "_rel_range") := get(paste0(v, "_d_range")) / get(paste0(v, "_range_early"))]
for (v in idx) for (m in c("d_range", "rel_range", "d_peak")) {
  ck[, aval := abs(get(paste0(v, "_", m)))]
  r <- shift_test(ck, "aval", "tax_share", "evg_share", alt = "less")
  add(test = "H1", index = v, response = paste0("abs_", m), predictor = "tax_share", adjust = "evergreen share + transect",
      n = r$n, estimate = r$est, se = r$se, p_shift = r$p, p_shift_2sided = r$p2, p_lm = r$p_lm, note = "one-sided: smaller change with more Taxodium")
  r <- shift_test(ck, paste0(v, "_", m), "tax_share", "evg_share")
  add(test = "H1_signed", index = v, response = m, predictor = "tax_share", adjust = "evergreen share + transect",
      n = r$n, estimate = r$est, se = r$se, p_shift = r$p, p_shift_2sided = r$p2, p_lm = r$p_lm, note = "two-sided, signed change")
}
ck[, aval := NULL]
## descriptive: Taxodium-dominated vs other cells
ck[, tax_class := fifelse(tax_share >= 0.5, "taxodium", fifelse(tax_share == 0, "none", "mixed"))]
desc <- ck[, c(.(cells = .N, transects = uniqueN(transect)), lapply(.SD, median, na.rm = TRUE)), by = tax_class,
           .SDcols = c(paste0(idx, "_d_range"), paste0(idx, "_d_peak"), paste0(idx, "_slope_dec"), paste0(idx, "_d_on"), paste0(idx, "_range_early"))]
cat("\nmedians by Taxodium class (cells with belt):\n"); print(desc)

## H2: trends of Taxodium cells
boot_med <- function(d, v, B = 2000) {   # resample transects, then cells within them
  s <- split(d[[v]], d$transect)
  bt <- replicate(B, { ss <- s[sample(length(s), replace = TRUE)]; median(unlist(lapply(ss, function(z) z[sample(length(z), replace = TRUE)]))) })
  quantile(bt, c(0.025, 0.975), na.rm = TRUE)
}
for (v in idx) {
  tx <- ck[tax_class == "taxodium" & !is.na(get(paste0(v, "_slope_dec")))]
  q <- boot_med(tx, paste0(v, "_slope_dec"))
  add(test = "H2", index = v, response = "slope_dec_1996_2017", predictor = "cells with Taxodium share >= 0.5",
      adjust = "transect-cluster bootstrap", n = nrow(tx), estimate = median(tx[[paste0(v, "_slope_dec")]]), se = NA,
      p_shift = NA, p_lm = NA, lo = q[[1]], hi = q[[2]], share_nonneg = mean(tx[[paste0(v, "_slope_dec")]] >= 0),
      transects = paste(tx[, .N, by = transect][, paste(transect, N)], collapse = " "), note = "prediction: >= 0")
  ot <- ck[tax_class != "taxodium" & !is.na(get(paste0(v, "_slope_dec")))]
  q <- boot_med(ot, paste0(v, "_slope_dec"))
  add(test = "H2_other", index = v, response = "slope_dec_1996_2017", predictor = "cells with Taxodium share < 0.5",
      adjust = "transect-cluster bootstrap", n = nrow(ot), estimate = median(ot[[paste0(v, "_slope_dec")]]), se = NA,
      p_shift = NA, p_lm = NA, lo = q[[1]], hi = q[[2]], share_nonneg = mean(ot[[paste0(v, "_slope_dec")]] >= 0), note = "")
  r <- shift_test(ck, paste0(v, "_slope_dec"), "tax_share", "evg_share", alt = "greater")
  add(test = "H2_within", index = v, response = "slope_dec_1996_2017", predictor = "tax_share", adjust = "evergreen share + transect",
      n = r$n, estimate = r$est, se = r$se, p_shift = r$p, p_shift_2sided = r$p2, p_lm = r$p_lm, note = "one-sided: higher slope with more Taxodium")
}

## H3: transect means vs river km (EVI lower, NDMI higher toward the coast), and the shift of the distribution
pred_level <- c(evi = "prediction: rho > 0 (EVI lower toward the coast)", ndmi = "prediction: rho < 0 (NDMI higher toward the coast)")
spear <- function(x, y, B = 9999) { ok <- !is.na(x) & !is.na(y); x <- x[ok]; y <- y[ok]; r <- cor(x, y, method = "spearman")
  nul <- replicate(B, cor(x, sample(y), method = "spearman")); list(rho = r, p = (1 + sum(abs(nul) >= abs(r))) / (B + 1), n = length(x)) }
tm <- ck[, c(.(cells = .N, rkm = rkm[1], proj_t = sum(ba_m2 * (1 + proj_change)) / sum(ba_m2) - 1,
               tax_t = sum(ba_m2 * tax_share) / sum(ba_m2)),
             lapply(.SD, median, na.rm = TRUE)), by = transect,
         .SDcols = c(paste0(idx, "_on_early"), paste0(idx, "_on_late"), paste0(idx, "_d_on"), paste0(idx, "_slope_dec"),
                     paste0(idx, "_mean_early"), paste0(idx, "_mean_late"), paste0(idx, "_range_early"), paste0(idx, "_range_late"),
                     paste0(idx, "_d_range"))]
## quantiles of all leaf-on observations in the belt cells
qs <- c(0.1, 0.25, 0.5, 0.75, 0.9)
ob <- merge(obs[month %in% on_m & !is.na(period), c("pixel", "year", "period", idx), with = FALSE], ck[, .(pixel, transect, rkm)], by = "pixel")
tq <- rbindlist(lapply(idx, function(v) ob[, {
  e <- get(v)[period == "early"]; l <- get(v)[period == "late"]; ye <- year[period == "early"]; yl <- year[period == "late"]
  qe <- quantile(e, qs); ql <- quantile(l, qs)
  ## year-block bootstrap of the late - early median
  bt <- replicate(1000, { se <- sample(unique(ye), replace = TRUE); sl <- sample(unique(yl), replace = TRUE)
    median(l[unlist(lapply(sl, function(k) which(yl == k)))]) - median(e[unlist(lapply(se, function(k) which(ye == k)))]) })
  c(list(index = v, rkm = rkm[1], n_early = length(e), n_late = length(l), mean_early = mean(e), mean_late = mean(l)),
    setNames(as.list(qe), paste0("q", qs * 100, "_early")), setNames(as.list(ql), paste0("q", qs * 100, "_late")),
    setNames(as.list(ql - qe), paste0("dq", qs * 100)),
    list(dmed_lo = quantile(bt, 0.025), dmed_hi = quantile(bt, 0.975))) }, by = transect]))
setorder(tq, index, -rkm)
fwrite(tq, file.path(out, paste0("rs_transect_quantiles", sfx, ".csv")))
for (v in idx) {
  for (p in c("early", "late")) {
    s <- spear(tm$rkm, tm[[paste0(v, "_on_", p)]])
    add(test = "H3_level", index = v, response = paste0("leaf-on mean, ", p, " (cell median)"), predictor = "rkm", adjust = "12 transects",
        n = s$n, estimate = s$rho, se = NA, p_shift = NA, p_lm = s$p, note = pred_level[[v]])
    s <- spear(tm$rkm, tm[[paste0(v, "_mean_", p)]])
    add(test = "H3_level", index = v, response = paste0("annual mean of seasonal curve, ", p), predictor = "rkm", adjust = "12 transects",
        n = s$n, estimate = s$rho, se = NA, p_shift = NA, p_lm = s$p, note = pred_level[[v]])
  }
  q <- tq[index == v]
  for (k in c("dq10", "dq50", "dq90")) {
    s <- spear(q$rkm, q[[k]])
    add(test = "H3_shift", index = v, response = paste0(k, " of leaf-on observations (late - early)"), predictor = "rkm", adjust = "12 transects",
        n = s$n, estimate = s$rho, se = NA, p_shift = NA, p_lm = s$p, note = "prediction: rho > 0 (larger drop toward the coast)")
  }
  add(test = "H3_shift_count", index = v, response = "transects with late median below early (95% interval below 0)",
      predictor = "", adjust = "year-block bootstrap", n = nrow(q), estimate = sum(q$dq50 < 0), se = NA, p_shift = NA, p_lm = NA,
      note = sprintf("%d of %d intervals below 0; %s", sum(q$dmed_hi < 0), nrow(q), paste(q[dmed_hi < 0, transect], collapse = " ")))
}

## G: ground link
for (v in idx) for (m in c("d_on", "slope_dec")) {
  y <- paste0(v, "_", m)
  r <- shift_test(ck[transect %in% resurveyed & n_t1 >= 1], y, "obs_change", alt = "greater")
  add(test = "G_observed", index = v, response = m, predictor = "observed basal-area change (MS, TK, LK)", adjust = "transect",
      n = r$n, estimate = r$est, se = r$se, p_shift = r$p, p_shift_2sided = r$p2, p_lm = r$p_lm, note = "one-sided: index falls where basal area fell")
  r <- shift_test(ck[transect %in% resurveyed & n_t1 >= 1], y, "mortality", alt = "less")
  add(test = "G_mortality", index = v, response = m, predictor = "stem mortality (MS, TK, LK)", adjust = "transect",
      n = r$n, estimate = r$est, se = r$se, p_shift = r$p, p_shift_2sided = r$p2, p_lm = r$p_lm, note = "one-sided")
  r <- shift_test(ck, y, "proj_change", alt = "greater")
  add(test = "G_projected", index = v, response = m, predictor = "projected basal-area change (composition only)", adjust = "transect",
      n = r$n, estimate = r$est, se = r$se, p_shift = r$p, p_shift_2sided = r$p2, p_lm = r$p_lm, note = "one-sided")
  r <- shift_test(ck, y, "hydroperiod", alt = "less")
  add(test = "G_hydroperiod", index = v, response = m, predictor = "river-stage hydroperiod 1996-2016", adjust = "transect",
      n = r$n, estimate = r$est, se = r$se, p_shift = r$p, p_shift_2sided = r$p2, p_lm = r$p_lm, note = "one-sided: larger decline in wetter cells")
  s <- spear(tm$proj_t, tm[[y]])
  add(test = "G_transect", index = v, response = paste(m, "(transect median)"), predictor = "projected transect basal-area change",
      adjust = "12 transects", n = s$n, estimate = s$rho, se = NA, p_shift = NA, p_lm = s$p, note = "prediction: rho > 0")
}
tests <- rbindlist(tests, fill = TRUE)
fwrite(tests, file.path(out, paste0("rs_ground_tests", sfx, ".csv")))
fwrite(tm, file.path(out, paste0("rs_transect_summary", sfx, ".csv")))
cat("\n"); print(tests[, .(test, index, response = substr(response, 1, 40), predictor = substr(predictor, 1, 30), n,
                          estimate = signif(estimate, 3), se = signif(se, 2), p_shift = signif(p_shift, 2), p_lm = signif(p_lm, 2),
                          lo = signif(lo, 2), hi = signif(hi, 2), share_nonneg = signif(share_nonneg, 2))], nrows = 200)
cat("\ntransect summary:\n"); print(tm[order(-rkm), .(transect, rkm, cells, tax_t = round(tax_t, 2), proj_t = round(proj_t, 2),
  evi_on_early = round(evi_on_early, 3), evi_on_late = round(evi_on_late, 3), ndmi_on_early = round(ndmi_on_early, 3), ndmi_on_late = round(ndmi_on_late, 3),
  evi_d_range = round(evi_d_range, 3), ndmi_d_range = round(ndmi_d_range, 3), evi_slope = round(evi_slope_dec, 4), ndmi_slope = round(ndmi_slope_dec, 4))])

## ---- figures (default run only) ----
if (nzchar(tag)) { cat("\nsensitivity run", tag, ": no figures\n"); quit(save = "no") }
lev <- tr[order(-rkm), transect]
ck[, transect := factor(transect, levels = lev)]
pal_p <- CFF_PERIOD
th <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"))
lab <- c(evi = "EVI", ndmi = "NDMI")
## fL3: change in seasonal range vs Taxodium share
d3 <- rbindlist(lapply(idx, function(v) ck[, .(transect, tax_share, evg_share, d = get(paste0(v, "_d_range")), index = lab[v])]))
p3 <- ggplot(d3[!is.na(d)], aes(tax_share, d)) + geom_hline(yintercept = 0, colour = "grey60") +
  geom_point(aes(colour = evg_share), size = 1.6, alpha = 0.8) + geom_smooth(method = "lm", formula = y ~ x, colour = "black", linewidth = 0.6, se = FALSE) +
  scale_colour_gradient(low = CFF_SEQ[[1]], high = CFF_SEQ[[7]], name = "Evergreen\nshare") +
  facet_wrap(~index, scales = "free_y") + labs(x = "Taxodium share of 1996 basal area in the cell", y = "Change in seasonal range\n(2008-19 minus 1986-97)") + th
ggsave(file.path(figd, "fL3_season_change_vs_taxodium.png"), p3, width = 7, height = 3.4, dpi = 200)
## fL4: leaf-on distributions early vs late by transect
d4 <- rbindlist(lapply(idx, function(v) ob[, .(transect, period, value = get(v), index = lab[v])]))
d4[, transect := factor(transect, levels = lev)]
p4 <- ggplot(d4, aes(transect, value, fill = period)) + geom_boxplot(outlier.shape = NA, linewidth = 0.3, width = 0.7, position = position_dodge(0.8)) +
  scale_fill_manual(values = pal_p, labels = c(early = "1986-1997", late = "2008-2019"), name = NULL) +
  facet_wrap(~index, ncol = 1, scales = "free_y") + labs(x = "Transect (upstream to coast)", y = "Leaf-on (May-Sep) observations in belt cells") +
  coord_cartesian(ylim = NULL) + th + theme(legend.position = "top")
ggsave(file.path(figd, "fL4_leafon_distributions.png"), p4, width = 7, height = 5.5, dpi = 200)
## fL5: mean seasonal curves, Taxodium-dominated vs other cells, by reach
cv <- merge(curves, ck[, .(pixel, tax_class, reach_g = fifelse(rkm >= 40, "Riverine and MS (rkm >= 40)", fifelse(rkm >= 19, "Upper tidal (KN, KI, TK)", "Lower tidal (rkm < 19)")))], by = "pixel")
cv <- cv[tax_class != "mixed", .(value = mean(value), cells = uniqueN(pixel)), by = .(index, period, doy, tax_class, reach_g)]
cv[, index := lab[index]]; cv[, reach_g := factor(reach_g, levels = c("Riverine and MS (rkm >= 40)", "Upper tidal (KN, KI, TK)", "Lower tidal (rkm < 19)"))]
cv[, tax_class := factor(tax_class, levels = c("taxodium", "none"), labels = c("Taxodium share >= 0.5", "No Taxodium"))]
p5 <- ggplot(cv, aes(doy, value, colour = period, linetype = tax_class)) + geom_line(linewidth = 0.6) +
  scale_colour_manual(values = pal_p, labels = c(early = "1986-1997", late = "2008-2019"), name = NULL) +
  scale_linetype_manual(values = c("solid", "22"), name = NULL) +
  facet_grid(index ~ reach_g, scales = "free_y") + labs(x = "Day of year", y = "Fitted seasonal curve (cell mean)") + th + theme(legend.position = "top")
ggsave(file.path(figd, "fL5_seasonal_curves.png"), p5, width = 8, height = 4.8, dpi = 200)
## fL6: ground link at the resurvey transects
d6 <- rbindlist(lapply(idx, function(v) ck[transect %in% resurveyed & n_t1 >= 1, .(transect, obs_change, d = get(paste0(v, "_d_on")), index = lab[v])]))
p6 <- ggplot(d6[!is.na(d) & !is.na(obs_change)], aes(obs_change, d, colour = transect)) + geom_hline(yintercept = 0, colour = "grey60") +
  geom_vline(xintercept = 0, colour = "grey60") + geom_point(size = 1.8) +
  scale_colour_manual(values = CFF_SITE3, name = NULL) +
  facet_wrap(~index, scales = "free_y") + labs(x = "Observed basal-area change in the cell, 1996 to resurvey (proportion)", y = "Leaf-on mean, late minus early") + th
ggsave(file.path(figd, "fL6_ground_link_resurvey.png"), p6, width = 7, height = 3.4, dpi = 200)
cat("\nwrote", file.path(out, c("rs_cells.csv", "rs_cell_curves.csv", "rs_transect_quantiles.csv", "rs_transect_summary.csv", "rs_ground_tests.csv")), "\nfigures in", figd, "\n")
