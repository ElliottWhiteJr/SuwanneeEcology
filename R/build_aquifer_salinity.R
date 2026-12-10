## Is brackish water moving into the aquifer around the lower Suwannee?
## Groundwater chloride and specific conductance from the Water Quality Portal (SRWMD, FDEP,
## SWFWMD, USGS wells and springs), within CFF_WQP_BBOX (default 28.95-29.85 N, 82.70-83.50 W).
##
##   Rscript R/build_aquifer_salinity.R
## Needs www.waterqualitydata.us (allowed in the SuwanneeEcology environment); downloads are cached
## in data/raw_wqp/ (delete them to refresh). Reads data/landsat/landsat_timing_drivers.csv
## (R/landsat_timing.R) for the water-year discharge index.
##
## Steps
##   - Units harmonised: chloride mg/L; conductance uS/cm (mS/cm x 1000, with mislabelled units fixed:
##     "mS/cm" > 60 taken as uS/cm, "uS/cm" < 5 as mS/cm; < 10 uS/cm dropped). Values <= 0 dropped;
##     one value per well, date and variable (median).
##   - Wells: SRWMD lists the same well under up to three identifiers (21FLSUW--<9 digits>,
##     21FLSUW_WQX-S<9 digits>, 21FLSUW_WQX-<serial> named S<9 digits>), merged on the 9-digit
##     station number, also when FDEP (21FLGW) lists it; coded spring vents (e.g. MAN010C1) on the code;
##     other agencies by identifier.
##   - Distance to the Gulf: to the mapdata worldHires coastline (~1 km), study area only.
##   - Well trends: Sen slope of annual medians of log10 chloride (and conductance) for wells with
##     >= 6 sampled years spanning >= 8 years; Mann-Kendall p (no autocorrelation correction:
##     annual medians of sparse samples).
##   - Paired periods: wells sampled in both 2000-2006 and 2017-2026; change in median log10
##     chloride; median and sign test with a cluster bootstrap over 5 km grid cells (wells near
##     each other are not independent; Manatee Springs alone has ~20 sites).
##   - Front: share of the same paired wells above 250 mg/L chloride (drinking-water limit;
##     brackish) by distance band, early vs late.
##   - Drought: log10 chloride anomaly (well median removed) ~ water-year discharge z (qz) and its
##     3-year mean (qz3), pooled, with a cluster bootstrap over grid cells; samples 1984-2024.
## Outputs: data/aquifer_salinity_samples.csv, _wells.csv, _trends.csv, _paired.csv, _tests.csv;
##          cff_outputs/aquifer/fA1_aquifer_salinity.png

suppressPackageStartupMessages({ library(data.table); library(sf); library(ggplot2); library(patchwork) })
source(file.path("R", "palette.R"))   # shared colour-blind-safe palette
sf_use_s2(FALSE)
set.seed(20261209)
nboot <- as.integer(Sys.getenv("CFF_N_BOOT", "999"))
raw <- file.path("data", "raw_wqp"); dir.create(raw, showWarnings = FALSE, recursive = TRUE)
fd <- file.path("cff_outputs", "aquifer"); dir.create(fd, showWarnings = FALSE, recursive = TRUE)
bbox <- Sys.getenv("CFF_WQP_BBOX", "-83.50,28.95,-82.70,29.85")
chars <- "characteristicName=Specific%20conductance&characteristicName=Chloride&characteristicName=Salinity"
wqp_get <- function(kind, f, extra = "") {
  p <- file.path(raw, f)
  if (!file.exists(p) || file.size(p) < 1000) {
    url <- sprintf("https://www.waterqualitydata.us/data/%s/search?bBox=%s&siteType=Well&siteType=Spring&%s&mimeType=csv%s",
                   kind, bbox, chars, extra)
    for (k in 1:4) { ok <- tryCatch({ download.file(url, p, quiet = TRUE, method = "libcurl"); TRUE }, error = function(e) FALSE)
                     if (ok && file.size(p) > 1000) break; Sys.sleep(2^k) }
  }
  fread(p, colClasses = "character")
}
st <- wqp_get("Station", "wqp_stations.csv")
rs <- wqp_get("Result", "wqp_results.csv", "&dataProfile=narrowResult")
cat(sprintf("Water Quality Portal: %d stations, %d results\n", nrow(st), nrow(rs)))

## ---- harmonise -------------------------------------------------------------------------------
rs[, v := suppressWarnings(as.numeric(ResultMeasureValue))]
rs[, u := tolower(`ResultMeasure/MeasureUnitCode`)]
rs <- rs[!is.na(v) & v > 0]
rs[CharacteristicName == "Chloride" & u %in% c("mg/l", ""), `:=`(var = "cl_mgL", val = v)]
rs[CharacteristicName == "Specific conductance" & grepl("^(umho|us)/cm", u), `:=`(var = "spc_uScm", val = v)]
rs[CharacteristicName == "Specific conductance" & u == "ms/cm", `:=`(var = "spc_uScm", val = fifelse(v > 60, v, v * 1000))]
## mislabelled units: "mS/cm" above 60 is already uS/cm (seawater ~55 mS/cm; 2002-05 spring-vent series),
## "uS/cm" below 5 is mS/cm (two FDEP spring samples, 2004); anything still below 10 uS/cm is dropped
rs[var == "spc_uScm" & u != "ms/cm" & v < 5, val := v * 1000]
rs <- rs[!(var %in% "spc_uScm" & val < 10)]
rs <- rs[!is.na(var)]
st[, num := { a <- regmatches(MonitoringLocationIdentifier, regexpr("[0-9]{9}$", MonitoringLocationIdentifier))
              b <- regmatches(MonitoringLocationName, regexpr("[0-9]{9}", MonitoringLocationName))
              if (length(a)) a else if (length(b)) b else NA_character_ }, by = MonitoringLocationIdentifier]
st[, code := { a <- regmatches(paste(MonitoringLocationIdentifier, MonitoringLocationName), regexpr("[A-Z]{3}[0-9]{3}C[0-9]", paste(MonitoringLocationIdentifier, MonitoringLocationName)))
               if (length(a)) a else NA_character_ }, by = MonitoringLocationIdentifier]
## SRWMD (21FLSUW) and FDEP groundwater (21FLGW) both sample SRWMD-numbered wells and coded spring vents
fl <- startsWith(st$OrganizationIdentifier, "21FLSUW") | startsWith(st$OrganizationIdentifier, "21FLGW")
st[, well := MonitoringLocationIdentifier]
st[fl & !is.na(num), well := paste0("SRWMD-", num)]
st[fl & is.na(num) & !is.na(code), well := paste0("SPRING-", code)]
st[, `:=`(lat = as.numeric(LatitudeMeasure), lon = as.numeric(LongitudeMeasure),
          depth_ft = suppressWarnings(as.numeric(`WellDepthMeasure/MeasureValue`)))]
x <- merge(rs[, .(MonitoringLocationIdentifier, date = as.IDate(ActivityStartDate), var, val)],
           st[, .(MonitoringLocationIdentifier, well)], by = "MonitoringLocationIdentifier")
x <- x[!is.na(date), .(val = median(val)), by = .(well, date, var)][, year := year(date)]
wl <- st[, .(name = MonitoringLocationName[which.max(nchar(MonitoringLocationName))], type = MonitoringLocationTypeName[1],
             org = OrganizationIdentifier[1], lat = mean(lat), lon = mean(lon), depth_ft = suppressWarnings(max(depth_ft, na.rm = TRUE)),
             aquifer = AquiferName[nchar(AquiferName) > 0][1], ids = paste(MonitoringLocationIdentifier, collapse = ";")), by = well]
wl[!is.finite(depth_ft), depth_ft := NA]
wl <- wl[well %in% x$well]

## ---- distance to the Gulf -------------------------------------------------------------------
suppressPackageStartupMessages(library(mapdata))
cst <- st_as_sf(maps::map("worldHires", "USA", plot = FALSE, fill = TRUE, xlim = c(-84.2, -82.2), ylim = c(28.6, 30.2)))
cst <- st_transform(st_make_valid(cst), 32617)
land <- st_union(cst)
coast <- st_intersection(st_cast(st_boundary(land), "MULTILINESTRING"),
                         st_as_sfc(st_bbox(c(xmin = -84.0, ymin = 28.7, xmax = -82.4, ymax = 30.1), crs = 4326)) |> st_transform(32617))
wp <- st_transform(st_as_sf(wl, coords = c("lon", "lat"), crs = 4326, remove = FALSE), 32617)
wl[, coast_km := as.numeric(st_distance(wp, coast)) / 1000]
wl[, on_land := as.logical(st_intersects(wp, land, sparse = FALSE))]
wl[on_land == FALSE, coast_km := 0]
xy <- st_coordinates(wp); wl[, cell5 := paste(floor(xy[, 1] / 5000), floor(xy[, 2] / 5000))]
x <- merge(x, wl[, .(well, coast_km, cell5)], by = "well")
fwrite(x, "data/aquifer_salinity_samples.csv")
cat(sprintf("%d wells and springs with chloride or conductance; %d chloride samples, %d conductance\n",
            nrow(wl), x[var == "cl_mgL", .N], x[var == "spc_uScm", .N]))

## ---- per-well trends ---------------------------------------------------------------------------
sen <- function(t, y) { k <- combn(length(t), 2); s <- (y[k[2, ]] - y[k[1, ]]) / (t[k[2, ]] - t[k[1, ]]); median(s[is.finite(s)]) }
mk_p <- function(y) { n <- length(y); s <- 0; for (i in 1:(n - 1)) s <- s + sum(sign(y[(i + 1):n] - y[i]))
  t <- table(y); vs <- (n * (n - 1) * (2 * n + 5) - sum(t * (t - 1) * (2 * t + 5))) / 18
  z <- if (s > 0) (s - 1) / sqrt(vs) else if (s < 0) (s + 1) / sqrt(vs) else 0; 2 * pnorm(-abs(z)) }
ann <- x[, .(val = median(val)), by = .(well, var, year)][order(well, var, year)]
tr <- ann[, if (.N >= 6 && diff(range(year)) >= 8) .(n_years = .N, y0 = min(year), y1 = max(year),
            median = median(val), slope_log10_per_decade = 10 * sen(year, log10(val)), p_mk = mk_p(log10(val))), by = .(well, var)]
tr[, pct_per_decade := 100 * (10^slope_log10_per_decade - 1)]
tr <- merge(tr, wl[, .(well, name, type, coast_km, depth_ft, lat, lon, cell5)], by = "well")
fwrite(tr, "data/aquifer_salinity_trends.csv")

## ---- paired periods ----------------------------------------------------------------------------
early <- 2000:2006; late <- 2017:2026
pr <- x[var == "cl_mgL", .(e = median(val[year %in% early]), l = median(val[year %in% late]),
                          ne = sum(year %in% early), nl = sum(year %in% late)), by = .(well, coast_km, cell5)][ne > 0 & nl > 0]
pr[, d_log10 := log10(l) - log10(e)]
pr <- merge(pr, wl[, .(well, name, type, lat, lon)], by = "well")
fwrite(pr, "data/aquifer_salinity_paired.csv")
cb <- function(d, f) { cl <- unique(d$cell5); vapply(seq_len(nboot), function(i) { s <- sample(cl, replace = TRUE); f(rbindlist(lapply(s, function(c) d[cell5 == c]))) }, numeric(1)) }
band <- function(km) cut(km, c(-Inf, 10, 20, Inf), labels = c("< 10 km", "10-20 km", "> 20 km"))
pr[, dist_band := band(coast_km)]
tests <- list()
for (b in c("all", levels(pr$dist_band))) {
  d <- if (b == "all") pr else pr[dist_band == b]
  if (nrow(d) < 3) next
  bt <- cb(d, function(z) median(z$d_log10))
  tests[[length(tests) + 1]] <- data.table(test = "paired_change", subset = b, n_wells = nrow(d), n_cells = uniqueN(d$cell5),
    estimate = median(d$d_log10), pct = 100 * (10^median(d$d_log10) - 1), lo95 = quantile(bt, 0.025), hi95 = quantile(bt, 0.975),
    share_up = mean(d$d_log10 > 0), p_sign = binom.test(sum(d$d_log10 > 0), sum(d$d_log10 != 0))$p.value)
}
s1 <- suppressWarnings(cor.test(pr$d_log10, pr$coast_km, method = "spearman", exact = FALSE))
bt <- cb(pr, function(z) suppressWarnings(cor(z$d_log10, z$coast_km, method = "spearman")))
tests[[length(tests) + 1]] <- data.table(test = "paired_change_vs_coast_km", subset = "all", n_wells = nrow(pr), n_cells = uniqueN(pr$cell5),
  estimate = unname(s1$estimate), lo95 = quantile(bt, 0.025, na.rm = TRUE), hi95 = quantile(bt, 0.975, na.rm = TRUE), p_sign = s1$p.value)
fr <- pr[, .(n = .N, brackish_early = sum(e > 250), brackish_late = sum(l > 250), over100_early = sum(e > 100), over100_late = sum(l > 100)), by = dist_band][order(dist_band)]
tc <- tr[var == "cl_mgL"]
if (nrow(tc) >= 5) {
  s2 <- suppressWarnings(cor.test(tc$slope_log10_per_decade, tc$coast_km, method = "spearman", exact = FALSE))
  tests[[length(tests) + 1]] <- data.table(test = "well_trend_vs_coast_km", subset = "chloride", n_wells = nrow(tc), n_cells = uniqueN(tc$cell5),
    estimate = unname(s2$estimate), p_sign = s2$p.value, share_up = mean(tc$slope_log10_per_decade > 0))
}

tc[, dist_band := band(coast_km)]
for (b in levels(tc$dist_band)) { d <- tc[dist_band == b]; if (nrow(d) < 3) next
  bt <- cb(d, function(z) median(z$slope_log10_per_decade))
  tests[[length(tests) + 1]] <- data.table(test = "well_trend_by_band", subset = b, n_wells = nrow(d), n_cells = uniqueN(d$cell5),
    estimate = median(d$slope_log10_per_decade), pct = 100 * (10^median(d$slope_log10_per_decade) - 1),
    lo95 = quantile(bt, 0.025), hi95 = quantile(bt, 0.975), share_up = mean(d$slope_log10_per_decade > 0),
    p_sign = binom.test(sum(d$slope_log10_per_decade > 0), sum(d$slope_log10_per_decade != 0))$p.value) }

## ---- drought -----------------------------------------------------------------------------------
drv <- fread("data/landsat/landsat_timing_drivers.csv")
xd <- x[var == "cl_mgL" & year %in% 1984:2024]
xd[, a := log10(val) - median(log10(val)), by = well]
xd <- merge(xd, drv[, .(year, qz, qz3)], by = "year")[well %in% xd[, .N, by = well][N >= 5, well]]
for (dv in c("qz", "qz3")) {
  f <- function(z) { z <- z[!is.na(get(dv))]; unname(coef(lm(z$a ~ z[[dv]] + z$year))[2]) }
  est <- f(xd); bt <- cb(xd, f)
  tests[[length(tests) + 1]] <- data.table(test = paste0("drought_", dv), subset = "chloride, wells >= 5 samples", n_wells = uniqueN(xd$well),
    n_cells = uniqueN(xd$cell5), estimate = est, pct = 100 * (10^est - 1), lo95 = quantile(bt, 0.025), hi95 = quantile(bt, 0.975),
    p_sign = 2 * min(mean(bt <= 0), mean(bt >= 0)))
}
tests <- rbindlist(tests, fill = TRUE)
fwrite(tests, "data/aquifer_salinity_tests.csv")
fwrite(wl, "data/aquifer_salinity_wells.csv")

cat("\n== well chloride trends (>= 6 years over >= 8) ==\n")
print(tr[var == "cl_mgL"][order(coast_km), .(well, name = substr(name, 1, 26), coast_km, y0, y1, n_years, median,
                                             pct_per_decade, p_mk)], digits = 3)
cat(sprintf("conductance trends: %d wells, %d rising, %d with p < 0.05 (rising %d)\n", tr[var == "spc_uScm", .N],
            tr[var == "spc_uScm", sum(slope_log10_per_decade > 0)], tr[var == "spc_uScm", sum(p_mk < 0.05)],
            tr[var == "spc_uScm", sum(p_mk < 0.05 & slope_log10_per_decade > 0)]))
cat("\n== tests ==\n"); print(tests, digits = 3)
cat("\n== paired wells above 100 / 250 mg/L chloride, 2000-06 vs 2017-26 ==\n"); print(fr)

## ---- figure ------------------------------------------------------------------------------------
fl <- st_transform(land, 4326)
bb <- as.numeric(strsplit(bbox, ",")[[1]])
tm <- fread("data/light_transect_markers.csv")[transect %in% c("MS", "TK", "LK"), .(lat = mean(lat_nad27), lon = mean(lon_nad27)), by = transect]
lv <- x[var == "cl_mgL" & year >= 2000, .(cl = median(val), n = .N), by = well][wl, on = "well", nomatch = 0]
base <- function(t) ggplot() + geom_sf(data = fl, fill = "grey96", colour = "grey55", linewidth = 0.25) +
  coord_sf(xlim = bb[c(1, 3)], ylim = bb[c(2, 4)], expand = FALSE) + labs(x = NULL, y = NULL, title = t) + theme_bw(9) +
  theme(panel.background = element_rect(fill = CFF_WASH), panel.grid = element_blank())
tlay <- list(geom_point(data = tm, aes(lon, lat), shape = 4, size = 2.5, stroke = 1),
             geom_text(data = tm, aes(lon, lat, label = transect), nudge_x = 0.045, size = 2.8, fontface = "bold"))
clb <- c(3, 10, 30, 100, 250, 1000, 3000)
ga <- base("a  Chloride since 2000 (well median)") +
  geom_point(data = lv[order(cl)], aes(lon, lat, fill = pmin(cl, 3000)), shape = 21, colour = "grey25", stroke = 0.15, size = 1.9) +
  scale_fill_gradientn("Chloride\n(mg/L)", colours = CFF_SEQ_ORANGE, trans = "log10",
                       breaks = clb, limits = c(2, 3000), oob = scales::squish) + tlay
gb <- base("b  Change, 2000-06 to 2017-26 (same wells)") +
  geom_point(data = wl, aes(lon, lat), colour = "grey75", size = 0.4) +
  geom_point(data = pr, aes(lon, lat, fill = pmax(-0.3, pmin(0.3, d_log10))), shape = 21, colour = "grey20", stroke = 0.2, size = 2.6) +
  scale_fill_gradient2("Change in\nlog10 chloride", low = CFF_DIV[["blue"]], mid = CFF_DIV[["mid"]], high = CFF_DIV[["red"]], limits = c(-0.3, 0.3),
                       breaks = c(-0.3, 0, 0.3), labels = c("-0.3 (-50%)", "0", "+0.3 (x2)")) + tlay
gc <- ggplot(pr, aes(coast_km, d_log10)) + geom_hline(yintercept = 0, linetype = 2, colour = "grey40") +
  geom_point(shape = 21, fill = CFF_CAT[["orange"]], colour = "grey20", size = 2, alpha = 0.85) +
  geom_smooth(method = "loess", se = FALSE, colour = CFF_INK, formula = y ~ x, span = 1, linewidth = 0.8) +
  labs(x = "Distance to the Gulf coast (km)", y = "Change in log10 chloride",
       title = sprintf("c  Rise is region-wide, not coastward\n(median %+.0f%%, %d of %d wells up; rho with distance %+.2f)",
                       100 * (10^median(pr$d_log10) - 1), sum(pr$d_log10 > 0), nrow(pr), s1$estimate)) + theme_classic(9)
cw <- ann[var == "cl_mgL" & year >= 2000, .(n = .N, med = median(val)), by = well][n >= 6][wl, on = "well", nomatch = 0][coast_km < 10][order(-med)][1:min(6, .N)]
dd <- x[var == "cl_mgL" & well %in% cw$well & year >= 2000][, lab := factor(sprintf("%s (%.0f km)", substr(wl$name[match(well, wl$well)], 1, 24), coast_km),
                                                                          levels = sprintf("%s (%.0f km)", substr(cw$name, 1, 24), cw$coast_km))]
gd <- ggplot(dd, aes(date, val)) + geom_hline(yintercept = 250, linetype = 3) + geom_point(size = 0.9, colour = "grey25") +
  geom_smooth(method = "lm", se = FALSE, colour = CFF_INK, formula = y ~ x, linewidth = 0.7) + scale_y_log10() +
  facet_wrap(~ lab, scales = "free_y", nrow = 2) + labs(x = NULL, y = "Chloride (mg/L, log)", title = "d  Saltiest coastal wells (< 10 km) with >= 6 years since 2000 (dotted: 250 mg/L)") +
  theme_classic(8) + theme(strip.background = element_blank())
g <- (ga | gb) / gc / gd + plot_layout(heights = c(1.3, 0.75, 0.9))
ggsave(file.path(fd, "fA1_aquifer_salinity.png"), g, width = 10, height = 13, dpi = 200)
cat("wrote", file.path(fd, "fA1_aquifer_salinity.png"), "\n")
