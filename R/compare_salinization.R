## Surface vs groundwater salinization: do the tidal river, the floodplain water table and the
## Upper Floridan aquifer salinize the same way?
##
##   Rscript R/compare_salinization.R
## After R/fetch_gage_data.R, R/build_well_15min.R, R/landsat_timing.R (discharge index) and
## R/build_aquifer_salinity.R. Fetches Gopher River specific conductance for 2015-10 to 2024 from
## waterservices.usgs.gov (cached in data/raw_gage/; USGS has no daily values for 2015-10 to 2019-09).
##
## Tiers (each as a water-year series, Oct-Sep, log10 scale, so effects read as % change):
##   surface    Gopher River (rkm 9.1) specific conductance, mean of top and bottom sensors:
##              water-year mean of log10 SpC (>= 250 days) and share of days above 1,000 uS/cm.
##   floodplain Lower transect water table: observed 15-min wells 2016-18 (Hermine response) and
##              the leaky-reservoir hindcast 1990-2018 (R/build_well_15min.R). The hindcast is driven
##              by discharge and sea level, so its discharge response is built in: reported, not tested.
##   aquifer    Water Quality Portal wells and springs: per-well annual median log10 chloride (and
##              conductance) minus the well's own median; inland (> 20 km from the Gulf) and coastal
##              (< 10 km) separately.
## For each tier: anomaly ~ year + qz (water-year Wilcox discharge z, 1932-94 reference), and the same
## with qz3 (3-year mean). Uncertainty: surface by a moving-block bootstrap over years (block 3);
## aquifer by a cluster bootstrap over 5 km grid cells (wells resampled with all their years).
## Also: share of interannual variance explained by discharge (partial R2 of qz).
## Sea level (surface tier): Cedar Key (NOAA 8727520) water-year mean of daily means (hourly heights, MSL;
## cached noaa_8727520_<y>.csv from R/landsat_timing.R). Annual models: + detrended sea level (trend still
## includes sea-level rise), + raw sea level (trend net of sea level), and sea level in place of year.
## Daily model: log10 SpC ~ log10 30-day mean discharge + 30-day mean sea level (+ year; + two seasonal
## harmonics as a check), whole water
## years resampled (daily values are strongly autocorrelated). Year and sea level are collinear, so the
## net-of-sea-level trend is reported with that correlation.
## Outputs: data/salinization_annual.csv, data/salinization_tests.csv, data/salinization_sealevel.csv, cff_outputs/aquifer/fA2_surface_vs_groundwater.png

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
source(file.path("R", "palette.R"))   # shared colour-blind-safe palette
set.seed(20261210)
nboot <- as.integer(Sys.getenv("CFF_N_BOOT", "999"))
fd <- file.path("cff_outputs", "aquifer"); dir.create(fd, showWarnings = FALSE, recursive = TRUE)
wy <- function(d) year(d) + (month(d) >= 10)

## ---- surface: Gopher River conductance ------------------------------------------------------
p <- file.path("data", "raw_gage", "usgs_02323592_00095_2015_2024.rdb")
if (!file.exists(p) || file.size(p) < 1000)
  download.file(paste0("https://waterservices.usgs.gov/nwis/dv/?format=rdb&sites=02323592&parameterCd=00095",
                       "&statCd=00003&startDT=2015-10-01&endDT=2024-12-31&siteStatus=all"), p, quiet = TRUE, method = "libcurl")
l <- readLines(p, warn = FALSE); l <- l[!startsWith(l, "#")]
d2 <- fread(text = paste(l[-2], collapse = "\n"), colClasses = "character")
vc <- grep("_00095_00003$", names(d2), value = TRUE)
d2 <- data.table(date = as.IDate(d2$datetime), sc = rowMeans(sapply(vc, function(v) suppressWarnings(as.numeric(d2[[v]]))), na.rm = TRUE))
g <- fread("data/gage_daily.csv")[, .(date = as.IDate(date), sc = sc_gr_uScm)]
sc <- rbind(g[!is.na(sc) & date < as.IDate("2015-10-01")], d2[is.finite(sc)])[sc > 0]
surf <- sc[, .(n = .N, val = mean(log10(sc)), share_brackish = mean(sc > 1000), max_sc = max(sc)), by = .(year = wy(date))][n >= 250]
cat(sprintf("Gopher River conductance: %d water years (%s)\n", nrow(surf), paste(range(surf$year), collapse = "-")))

## Cedar Key sea level (daily mean, cm MSL) and Wilcox discharge (daily)
ck <- rbindlist(lapply(1998:2024, function(y) { f <- file.path("data", "raw_gage", sprintf("noaa_8727520_%d.csv", y))
  if (!file.exists(f)) return(NULL); d <- tryCatch(fread(f, strip.white = TRUE), error = function(e) NULL)
  if (is.null(d) || !"Water Level" %in% names(d)) return(NULL)
  d[, .(date = as.IDate(substr(`Date Time`, 1, 10)), wl = suppressWarnings(as.numeric(`Water Level`)))] }))
ckd <- ck[!is.na(wl), .(sl = 100 * mean(wl), n = .N), by = date][n >= 20, .(date, sl)]
qq <- fread("data/wilcox_q_long.csv")[, .(date = as.IDate(date), Q = Q_cms)]
l <- readLines(file.path("data", "raw_gage", "usgs_02323500_00060_2020_2024.rdb"), warn = FALSE); l <- l[!startsWith(l, "#")]
q2 <- fread(text = paste(l[-2], collapse = "\n"), colClasses = "character")
q2 <- q2[, .(date = as.IDate(datetime), Q = 0.0283168 * suppressWarnings(as.numeric(get(grep("_00060_00003$", names(q2), value = TRUE)[1]))))]
qq <- rbind(qq, q2[date > max(qq$date)])[!is.na(Q)][order(date)]
day <- merge(data.table(date = seq(as.IDate("1998-01-01"), as.IDate("2024-12-31"), by = 1)), qq, by = "date", all.x = TRUE)
day <- merge(day, ckd, by = "date", all.x = TRUE)
day[, `:=`(lq30 = frollmean(log10(Q), 30, na.rm = TRUE), sl30 = frollmean(sl, 30, na.rm = TRUE),
           nsl = frollsum(!is.na(sl), 30))]
day <- merge(day, sc[, .(date, lsc = log10(sc))], by = "date")[!is.na(lq30) & nsl >= 20]
day[, year := wy(date)]
slw <- ckd[, .(sl = mean(sl), n = .N), by = .(year = wy(date))][n >= 300, .(year, sl)]

## ---- floodplain: Lower water table ------------------------------------------------------------
gw <- fread("data/gw_salinity_daily.csv")[, date := as.IDate(date)]
fp <- gw[, .(n = .N, val = mean(log10(gw_sal_ppt))), by = .(year = wy(date))][n >= 300]
obs <- gw[!is.na(observed_ppt)]
herm <- obs[date >= as.IDate("2016-08-20") & date <= as.IDate("2016-11-15")]
pre <- herm[date < as.IDate("2016-09-01"), median(observed_ppt)]
pk <- herm[which.max(observed_ppt)]
half <- herm[date > pk$date & observed_ppt <= pre + (pk$observed_ppt - pre) / 2][1, date]
cat(sprintf("Lower water table: Hermine %.2f -> %.2f ppt (%s), halfway back on %s (%d days)\n",
            pre, pk$observed_ppt, pk$date, half, as.integer(half - pk$date)))

## ---- aquifer ----------------------------------------------------------------------------------
x <- fread("data/aquifer_salinity_samples.csv")[, date := as.IDate(date)]
aq <- x[, .(val = median(log10(val))), by = .(well, var, coast_km, cell5, year = wy(date))]
aq[, a := val - median(val), by = .(well, var)]
aq <- aq[aq[, .N, by = .(well, var)][N >= 5], on = .(well, var)]
aq[, zone := fifelse(coast_km > 20, "inland", fifelse(coast_km < 10, "coastal", "middle"))]

## ---- tests ------------------------------------------------------------------------------------
drv <- fread("data/landsat/landsat_timing_drivers.csv")[, .(year, qz, qz3)]
fit <- function(z, dv) { z <- z[!is.na(get(dv))]; m <- lm(z$a ~ z$year + z[[dv]])
  m0 <- lm(z$a ~ z$year); c(trend = 10 * unname(coef(m)[2]), q = unname(coef(m)[3]),
                             r2q = 1 - sum(resid(m)^2) / sum(resid(m0)^2)) }
yboot <- function(z, dv, b = 3) { yrs <- sort(unique(z$year)); n <- length(yrs)
  t(vapply(seq_len(nboot), function(i) { st <- sample(n - b + 1, ceiling(n / b), replace = TRUE)
    ys <- yrs[as.vector(outer(0:(b - 1), st, "+"))][1:n]
    fit(rbindlist(lapply(ys, function(y) z[year == y])), dv) }, numeric(3))) }
cboot <- function(z, dv) { cl <- unique(z$cell5)
  t(vapply(seq_len(nboot), function(i) fit(rbindlist(lapply(sample(cl, replace = TRUE), function(c) z[cell5 == c])), dv), numeric(3))) }
row <- function(tier, what, z, dv, bt, n_units) { e <- fit(z, dv)
  data.table(tier = tier, series = what, driver = dv, n_years = uniqueN(z$year), years = paste(range(z$year), collapse = "-"), n_units = n_units,
    trend_pct_decade = 100 * (10^e[["trend"]] - 1), trend_lo = 100 * (10^quantile(bt[, 1], 0.025) - 1), trend_hi = 100 * (10^quantile(bt[, 1], 0.975) - 1),
    q_pct_per_sd = 100 * (10^e[["q"]] - 1), q_lo = 100 * (10^quantile(bt[, 2], 0.025) - 1), q_hi = 100 * (10^quantile(bt[, 2], 0.975) - 1),
    p_q = 2 * min(mean(bt[, 2] <= 0), mean(bt[, 2] >= 0)), p_trend = 2 * min(mean(bt[, 1] <= 0), mean(bt[, 1] >= 0)), r2_discharge = e[["r2q"]]) }
res <- list()
s <- merge(surf, drv, by = "year")[, a := val - median(val)]
fpz <- merge(fp, drv, by = "year")[, a := val - median(val)]
for (dv in c("qz", "qz3")) {
  res[[length(res) + 1]] <- row("surface", "Gopher River SpC", s, dv, yboot(s, dv), nrow(s))
  e <- fit(fpz, dv)
  res[[length(res) + 1]] <- data.table(tier = "floodplain", series = "Lower water table (hindcast, discharge-driven)", driver = dv,
    n_years = nrow(fpz), years = paste(range(fpz$year), collapse = "-"), n_units = 1, trend_pct_decade = 100 * (10^e[["trend"]] - 1),
    q_pct_per_sd = 100 * (10^e[["q"]] - 1), r2_discharge = e[["r2q"]])
  for (zn in c("inland", "coastal")) for (v in c("cl_mgL", "spc_uScm")) {
    z <- merge(aq[zone == zn & var == v], drv, by = "year")[year >= 1990]
    if (uniqueN(z$cell5) < 3) next
    res[[length(res) + 1]] <- row(paste("aquifer", zn), paste(sub("_.*", "", v), "wells"), z, dv, cboot(z, dv), uniqueN(z$well))
  }
}
res <- rbindlist(res, fill = TRUE)
## same window as the surface record
for (v in c("cl_mgL", "spc_uScm")) {
  z <- merge(aq[zone == "inland" & var == v & year %in% surf$year], drv, by = "year")
  res <- rbind(res, row("aquifer inland", paste(sub("_.*", "", v), "wells, surface years only"), z, "qz", cboot(z, "qz"), uniqueN(z$well)), fill = TRUE)
}
## ---- surface, adjusted for sea level -----------------------------------------------------------
ss <- merge(s, slw, by = "year")
ss[, sl_dt := resid(lm(sl ~ year))]
r_ys <- cor(ss$year, ss$sl)
slfit <- function(z, form) { m <- lm(form, data = z); cf <- coef(m)
  c(trend = if ("year" %in% names(cf)) 10 * unname(cf["year"]) else NA_real_, q = unname(cf["qz"]),
    sl10 = if ("sl" %in% names(cf)) 10 * unname(cf["sl"]) else if ("sl_dt" %in% names(cf)) 10 * unname(cf["sl_dt"]) else NA_real_,
    aic = AIC(m)) }
syb <- function(z, form, b = 3) { yrs <- sort(unique(z$year)); n <- length(yrs)
  t(vapply(seq_len(nboot), function(i) { st <- sample(n - b + 1, ceiling(n / b), replace = TRUE)
    ys <- yrs[as.vector(outer(0:(b - 1), st, "+"))][1:n]; slfit(rbindlist(lapply(ys, function(y) z[year == y])), form) }, numeric(4))) }
pc <- function(v) 100 * (10^v - 1)
q95 <- function(v, p) if (all(is.na(v))) NA_real_ else pc(quantile(v, p, na.rm = TRUE))
pp <- function(v) if (all(is.na(v))) NA_real_ else 2 * min(mean(v <= 0, na.rm = TRUE), mean(v >= 0, na.rm = TRUE))
forms <- list(annual_no_sea_level = a ~ year + qz, annual_detrended_sea_level = a ~ year + qz + sl_dt,
              annual_net_of_sea_level = a ~ year + qz + sl, annual_sea_level_for_year = a ~ qz + sl)
sl_res <- rbindlist(lapply(names(forms), function(nm) { e <- slfit(ss, forms[[nm]]); bt <- syb(ss, forms[[nm]])
  data.table(model = nm, scale = "water year", n = nrow(ss), trend_pct_decade = pc(e[["trend"]]), trend_lo = q95(bt[, 1], 0.025), trend_hi = q95(bt[, 1], 0.975),
             p_trend = pp(bt[, 1]), q_pct_per_sd = pc(e[["q"]]), sl_pct_per_10cm = pc(e[["sl10"]]), sl_lo = q95(bt[, 3], 0.025), sl_hi = q95(bt[, 3], 0.975),
             p_sl = pp(bt[, 3]), aic = e[["aic"]]) }))
## daily: 30-day discharge and sea level, whole water years resampled
day[, `:=`(c1 = cos(2 * pi * yday(date) / 365.25), s1 = sin(2 * pi * yday(date) / 365.25),
           c2 = cos(4 * pi * yday(date) / 365.25), s2 = sin(4 * pi * yday(date) / 365.25))]
dfit <- function(z, with_sl, with_year = TRUE, seas = FALSE) { f <- paste("lsc ~ lq30", if (with_sl) "+ sl30", if (with_year) "+ year",
                                                                  if (seas) "+ c1 + s1 + c2 + s2")
  cf <- coef(lm(as.formula(f), data = z))
  c(trend = if (with_year) 10 * unname(cf["year"]) else NA_real_, q = unname(cf["lq30"]), sl10 = if (with_sl) 10 * unname(cf["sl30"]) else NA_real_) }
dboot <- function(with_sl, with_year = TRUE, seas = FALSE) { yrs <- unique(day$year)
  t(vapply(seq_len(nboot), function(i) dfit(rbindlist(lapply(sample(yrs, replace = TRUE), function(y) day[year == y])), with_sl, with_year, seas), numeric(3))) }
## seasonal harmonics guard against the seasonal sea-level cycle standing in for other seasonal drivers
for (cfg in list(c(FALSE, TRUE, FALSE), c(TRUE, TRUE, FALSE), c(TRUE, FALSE, FALSE), c(FALSE, TRUE, TRUE), c(TRUE, TRUE, TRUE))) {
  e <- dfit(day, cfg[1], cfg[2], cfg[3]); bt <- dboot(cfg[1], cfg[2], cfg[3])
  sl_res <- rbind(sl_res, data.table(model = paste0("daily_", if (!cfg[1]) "no_sea_level" else if (cfg[2]) "net_of_sea_level" else "sea_level_for_year",
                                                    if (cfg[3]) "_seasonal" else ""),
    scale = "day (30-day means)", n = nrow(day), trend_pct_decade = pc(e[["trend"]]), trend_lo = q95(bt[, 1], 0.025), trend_hi = q95(bt[, 1], 0.975), p_trend = pp(bt[, 1]),
    q_pct_per_log10Q = pc(e[["q"]]), sl_pct_per_10cm = pc(e[["sl10"]]), sl_lo = q95(bt[, 3], 0.025), sl_hi = q95(bt[, 3], 0.975), p_sl = pp(bt[, 3])), fill = TRUE) }
sl_res[, `:=`(cor_year_sea_level = r_ys, sl_trend_cm_decade = 10 * unname(coef(lm(sl ~ year, ss))[2]))]
fwrite(sl_res, "data/salinization_sealevel.csv")
cat(sprintf("\nCedar Key water-year sea level vs year: r %.2f, %+.1f cm per decade (surface years)\n", r_ys, sl_res$sl_trend_cm_decade[1]))
print(sl_res[, .(model, n, trend = round(trend_pct_decade, 1), tlo = round(trend_lo, 1), thi = round(trend_hi, 1), p_trend = round(p_trend, 3),
                 sl10 = round(sl_pct_per_10cm, 1), slo = round(sl_lo, 1), shi = round(sl_hi, 1), p_sl = round(p_sl, 3), aic = round(aic, 1))])
## the figure and comparison table carry the net-of-sea-level surface trend too
## (the annual net-of-sea-level trend is unidentifiable: year and sea level r ~0.95 over 15 years; the daily
## model with season is used instead, and its discharge term is per log10 of 30-day discharge, so not plotted)
ad <- sl_res[model == "daily_net_of_sea_level_seasonal"]
res <- rbind(res, data.table(tier = "surface", series = "Gopher River SpC, net of sea level (daily, seasonal)", driver = "qz", n_years = uniqueN(day$year),
  years = paste(range(day$year), collapse = "-"), n_units = nrow(day), trend_pct_decade = ad$trend_pct_decade, trend_lo = ad$trend_lo, trend_hi = ad$trend_hi,
  p_trend = ad$p_trend), fill = TRUE)
fwrite(res, "data/salinization_tests.csv")
ann <- rbind(s[, .(tier = "surface", year, a, n_units = 1)], fpz[, .(tier = "floodplain", year, a, n_units = 1)],
             aq[var == "cl_mgL" & zone != "middle" & year >= 1990, .(a = median(a), n_units = .N), by = .(tier = paste("aquifer", zone), year)])
fwrite(ann, "data/salinization_annual.csv")
options(width = 220); print(res[, .(tier, series, driver, years, n_units, trend = round(trend_pct_decade, 1), tlo = round(trend_lo, 1), thi = round(trend_hi, 1),
                                    q = round(q_pct_per_sd, 1), qlo = round(q_lo, 1), qhi = round(q_hi, 1), p_q = round(p_q, 3), r2q = round(r2_discharge, 2))])
cat("\nGopher River share of days > 1000 uS/cm vs qz: rho", round(cor(s$share_brackish, s$qz, method = "spearman"), 2), "\n")

## ---- figure -----------------------------------------------------------------------------------
cols <- c(surface = CFF_CAT[["blue"]], `surface (net of sea level)` = CFF_SEQ[[3]], floodplain = CFF_CAT[["aqua"]], `aquifer coastal` = CFF_CAT[["orange"]], `aquifer inland` = CFF_CAT[["yellow"]])
lab <- c(surface = "Tidal river (Gopher River SpC)", `surface (net of sea level)` = "Tidal river, daily: sea level and season held", floodplain = "Floodplain water table, Lower (hindcast)",
         `aquifer coastal` = "Upper Floridan, < 10 km (chloride)", `aquifer inland` = "Upper Floridan, > 20 km (chloride)")
dr <- fread("data/landsat/landsat_timing_drivers.csv")[year %in% 1990:2026 & qz < -1]
an2 <- ann[year >= 1990][order(tier, year)][, run := cumsum(c(1, diff(year) > 1)), by = tier]
an2[, tier := factor(tier, c("surface", "floodplain", "aquifer coastal", "aquifer inland"))]
fc <- cols[names(cols) != "surface (net of sea level)"]
ga <- ggplot(an2, aes(year, 100 * (10^a - 1), colour = tier, group = interaction(tier, run))) +
  geom_rect(data = dr, aes(xmin = year - 0.5, xmax = year + 0.5, ymin = -Inf, ymax = Inf), inherit.aes = FALSE, fill = "grey88") +
  geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) + geom_line(linewidth = 0.7) + geom_point(size = 1.2) +
  facet_wrap(~ tier, ncol = 1, scales = "free_y", labeller = as_labeller(lab)) + scale_colour_manual(values = fc, guide = "none") +
  labs(x = "Water year", y = "Anomaly from the series median (%)", title = "a  Annual salinity anomalies (grey: dry water years, discharge < -1 SD)") +
  theme_classic(9) + theme(strip.background = element_blank(), strip.text = element_text(hjust = 0, face = "bold"))
res[grepl("net of sea level", series), tier := "surface (net of sea level)"]
cf <- res[!grepl("surface years", series) & (!startsWith(tier, "aquifer") | grepl("^cl", series))]
cf <- rbind(cf[driver == "qz", .(tier, what = "Trend at fixed discharge\n(% per decade)", est = trend_pct_decade, lo = trend_lo, hi = trend_hi)],
            cf[driver == "qz", .(tier, what = "Wetter water year\n(% per SD of discharge)", est = q_pct_per_sd, lo = q_lo, hi = q_hi)],
            cf[driver == "qz3", .(tier, what = "Wetter 3 years\n(% per SD of 3-year mean)", est = q_pct_per_sd, lo = q_lo, hi = q_hi)])
cf[, what := factor(what, unique(what))]
cf[, tier := factor(tier, rev(names(cols)))]
gb <- ggplot(cf, aes(est, tier, colour = tier)) + geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.2, na.rm = TRUE) + geom_point(size = 2.5) +
  facet_wrap(~ what, scales = "free_x") + scale_colour_manual(values = cols, guide = "none") + scale_y_discrete(labels = lab) +
  labs(x = NULL, y = NULL, title = "b  Trend and discharge response (95% intervals)", caption = "Floodplain: hindcast driven by discharge, so its response is built in (no interval). Aquifer: chloride.") +
  theme_classic(9) + theme(strip.background = element_blank())
ggsave(file.path(fd, "fA2_surface_vs_groundwater.png"), ga / gb + plot_layout(heights = c(2.4, 1)), width = 9.5, height = 10.5, dpi = 200)
cat("wrote", file.path(fd, "fA2_surface_vs_groundwater.png"), "\n")
