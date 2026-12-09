## Species range position from recent USFS Forest Inventory and Analysis (FIA) plots (FL, GA, AL, SC; measured 2012+),
## compared with Little's maps. Rscript R/build_fia_ranges.R [out_dir = cff_outputs/fia] [ranges_dir = cff_outputs/ranges]
## Run from the repository root after R/build_range_maps.R; needs data/fia/<ST>_PLOT.csv and <ST>_tree_sel.csv.gz (tools/fetch_range_data.sh).
suppressPackageStartupMessages({ library(sf); library(maps) })
sf_use_s2(FALSE)
arg <- function(i, def) { a <- commandArgs(TRUE); if (length(a) >= i && nzchar(a[i])) a[i] else def }
fd <- arg(1, "cff_outputs/fia"); rdir <- arg(2, "cff_outputs/ranges"); dir.create(fd, FALSE, TRUE); fraw <- Sys.getenv("CFF_FIA_DIR", "data/fia")
AEA <- 5070; R_KM <- 40; MIN_PLOTS <- 15; YR0 <- 2012
spcd <- c(acerub = "316", betnig = "373", caraqu = "401", carcar = "391", cargla = "403", cellae = "461", cepocc = "5432",
          cyrrac = "6862", diovir = "521", fracar = "548", frapro = "545", gleaqu = "551", ilecas = "7455", ileopa = "591",
          junsil = "67", liqsty = "611", magvir = "653", myrcer = "7845", nysaqu = "691", nysbif = "694", nyssyl = "693",
          ostvir = "701", perpal = "6511", pintae = "131", plaaqu = "722", quelau = "820", quelyr = "822", quenig = "827",
          quevir = "838", sabpal = "912", salnig = "922", salcar = "925", taxdis = "221", ulmala = "971", ulmame = "972", ulmcra = "973")
## plots: one location per STATECD/UNITCD/COUNTYCD/PLOT; forest condition sampled, measured YR0 or later
pl <- do.call(rbind, lapply(c("FL", "GA", "AL", "SC"), function(s) {
  x <- read.csv(file.path(fraw, paste0(s, "_PLOT.csv")), colClasses = c(CN = "character"))
  x[, c("CN", "STATECD", "UNITCD", "COUNTYCD", "PLOT", "INVYR", "LAT", "LON", "PLOT_STATUS_CD")] }))
pl <- pl[pl$INVYR >= YR0 & pl$INVYR < 9000 & pl$PLOT_STATUS_CD == 1 & !is.na(pl$LAT), ]
pl$loc <- paste(pl$STATECD, pl$UNITCD, pl$COUNTYCD, pl$PLOT, sep = "_")
tr <- do.call(rbind, lapply(c("FL", "GA", "AL", "SC"), function(s)
  read.csv(file.path(fraw, paste0(s, "_tree_sel.csv.gz")), colClasses = c(PLT_CN = "character", SPCD = "character"))))
tr <- tr[tr$PLT_CN %in% pl$CN, ]; tr$loc <- pl$loc[match(tr$PLT_CN, pl$CN)]
loc <- aggregate(cbind(LAT, LON) ~ loc, pl, function(v) v[length(v)])   # fuzzed coordinates (±1.6 km); stable across visits
cat(nrow(loc), "forested FIA plot locations measured", YR0, "or later;", nrow(tr), "live stems of the study species\n")
pts <- st_transform(st_as_sf(loc, coords = c("LON", "LAT"), crs = 4269), AEA); xy <- st_coordinates(pts) / 1000
## study area
mk <- read.csv("data/light_transect_markers.csv"); tc <- aggregate(cbind(lat_nad27, lon_nad27) ~ transect, mk, mean)
site <- st_transform(st_as_sf(tc, coords = c("lon_nad27", "lat_nad27"), crs = 4267), AEA)
cen <- st_coordinates(st_centroid(st_union(site))) / 1000
## land grid (10 km) inside the four states
stt <- st_transform(st_as_sf(maps::map("state", c("florida", "georgia", "alabama", "south carolina"), plot = FALSE, fill = TRUE)), AEA) |> st_make_valid() |> st_union()
grd <- st_coordinates(st_centroid(st_make_grid(stt, cellsize = 10000, what = "polygons")[stt]))
grd <- grd[lengths(st_intersects(st_as_sf(as.data.frame(grd), coords = c("X", "Y"), crs = AEA), stt)) > 0, ] / 1000
## plots within R_KM of each grid point (sparse neighbour lists)
nb <- lapply(seq_len(nrow(grd)), function(i) which((xy[, 1] - grd[i, 1])^2 + (xy[, 2] - grd[i, 2])^2 <= R_KM^2))
nplot <- lengths(nb); ok <- nplot >= MIN_PLOTS
dcen <- sqrt((grd[, 1] - cen[1])^2 + (grd[, 2] - cen[2])^2)
near_study <- which((xy[, 1] - cen[1])^2 + (xy[, 2] - cen[2])^2 <= 50^2)
cat("forest plots within 50 km of the study area:", length(near_study), "\n")
res <- do.call(rbind, lapply(names(spcd), function(s) {
  pres <- unique(tr$loc[tr$SPCD == spcd[s]]); ip <- loc$loc %in% pres
  f <- vapply(nb, function(j) if (length(j)) mean(ip[j]) else NA_real_, numeric(1))
  f95 <- if (any(ip)) quantile(f[ok], 0.95, na.rm = TRUE) else 0
  ## a sampled absence: no occurrence within R_KM although >= 3 were expected at the species' typical (95th pct) frequency
  absent <- ok & nplot * f95 >= 3 & vapply(nb, function(j) !any(ip[j]), logical(1))
  i_lim <- if (any(absent)) which(absent)[which.min(dcen[absent])] else NA
  v <- if (!is.na(i_lim)) grd[i_lim, ] - cen else c(NA, NA)
  ang <- (atan2(v[1], v[2]) * 180 / pi) %% 360
  ## frequency at the study area vs the species' upper regional frequency (95th percentile of sampled cells)
  f_loc <- mean(ip[near_study])
  data.frame(code = s, spcd = spcd[s], n_plots = sum(ip), f_local = f_loc, f95 = unname(f95), rel_freq = f_loc / unname(f95),
             n_near = sum(ip[near_study]), exp_near = length(near_study) * unname(f95),
             dist_absent_km = if (is.na(i_lim)) NA else dcen[i_lim],
             dir_absent = if (is.na(i_lim)) NA else c("N", "NE", "E", "SE", "S", "SW", "W", "NW")[(round(ang / 45) %% 8) + 1])
}))
res$fia_edge <- with(res, ifelse(n_plots == 0, "not recorded by FIA",
  ifelse(n_near == 0 & exp_near >= 3, "beyond (no FIA record within 50 km)",
  ifelse(n_near == 0 | is.na(dist_absent_km), "too sparse in FIA to place",
  ifelse(dist_absent_km <= 50, "at limit (sampled absence ≤ 50 km)",
  ifelse(dist_absent_km <= 150, "near limit (50–150 km)", "interior (> 150 km)"))))))
lit <- read.csv(file.path(rdir, "range_position.csv"))
res <- merge(res, lit[, c("code", "edge", "dist_limit_km", "limit_dir", "in_range", "dist_in_km")], by = "code", all.x = TRUE)
names(res)[names(res) %in% c("edge", "dist_limit_km", "limit_dir")] <- c("little_edge", "little_dist_km", "little_dir")
res <- res[order(res$dist_absent_km), ]
print(res[, c("code", "n_plots", "n_near", "exp_near", "f_local", "rel_freq", "dist_absent_km", "dir_absent", "fia_edge", "little_dist_km", "little_dir")], row.names = FALSE, digits = 3)
write.csv(res, file.path(fd, "fia_range_position.csv"), row.names = FALSE)
occ <- lapply(names(spcd), function(s) loc[loc$loc %in% unique(tr$loc[tr$SPCD == spcd[s]]), c("LON", "LAT")]); names(occ) <- names(spcd)
saveRDS(list(res = res, occ = occ, loc = loc[, c("LON", "LAT")], R_KM = R_KM, MIN_PLOTS = MIN_PLOTS, YR0 = YR0,
             n_near_total = length(near_study)), file.path(fd, "fia_ranges.rds"))
