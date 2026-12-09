## Landsat test 2: is canopy loss timed to drought (low Wilcox discharge) and storm surges
## (Hermine 2016-09-02, Idalia 2023-08-30), or is it steady?
##
## Run after R/landsat_composites.R (local cross-sensor calibration):
##   Rscript R/landsat_timing.R
## Extends Wilcox discharge (USGS 02323500) to 2024 and Cedar Key hourly heights (NOAA 8727520)
## to 1984-2024, cached in data/raw_gage/ (waterservices.usgs.gov, api.tidesandcurrents.noaa.gov).
##
## Response: per pixel (primary grid, within 90 m), leaf-on annual median minus that pixel's
## median over 1984-2024; transect series = median over pixels of these anomalies, so years with
## partial coverage (SLC-off, cloud) are not biased by which pixels are present.
## Drivers per leaf-on year y: water-year (Oct y-1 to Sep y) mean log discharge, standardised
## against water years 1932-1994 (qz; negative = dry), its 3-year mean (qz3, y-2..y: drought
## legacy), low-flow months per water year (monthly mean > 1 SD below the 1931-94 mean for the
## month), and the largest Cedar Key daily high.
## Tests (each per transect, then Spearman with river km across the 12 transects):
##   drought   anomaly ~ year + qz (and + qz3); null: circular shift of the driver series in time
##             (same shift for every transect), which keeps both autocorrelations.
##   surge     mean of the 3 leaf-on years after the storm year minus the 3 before (Hermine:
##             2017-19 vs 2013-15; Idalia: 2024 vs 2020-22, one year after, and 2024 also has
##             Debby and Helene in Aug-Sep); rank against the same contrast at every other year.
##   breaks    continuous hinge (slope change) and step (level shift, common slope) at every year
##             1990-2020; best by RSS, against a straight line by BIC; 90% interval for the break
##             year from a moving-block (3 yr) residual bootstrap.
## Outputs: data/landsat/landsat_timing_{drivers,series,tests,breaks,gradient}.csv,
##          cff_outputs/landsat/fL7_timing.png

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
dd <- "data/landsat"; fd <- "cff_outputs/landsat"; raw <- file.path("data", "raw_gage")
dir.create(fd, showWarnings = FALSE, recursive = TRUE)
nperm <- as.integer(Sys.getenv("CFF_N_PERM", "999")); nboot <- as.integer(Sys.getenv("CFF_N_BOOT", "999"))
set.seed(20261209)
off <- fread(file.path(dd, "landsat_sensor_offsets.csv"))
if (!all(off$mode == "local")) stop("composites are not on the local calibration; rerun R/landsat_composites.R")
idx <- c("ndmi", "evi", "tcw")

## ---- drivers ----------------------------------------------------------------------------
fetch <- function(url, f) {
  p <- file.path(raw, f)
  if (!file.exists(p) || file.size(p) < 100)
    for (k in 1:4) { ok <- tryCatch({ download.file(url, p, quiet = TRUE, method = "libcurl"); TRUE }, error = function(e) FALSE)
                     if (ok && file.size(p) > 100) break; Sys.sleep(2^k) }
  p
}
q <- fread("data/wilcox_q_long.csv")[, date := as.IDate(date)]
qf <- fetch(paste0("https://waterservices.usgs.gov/nwis/dv/?format=rdb&sites=02323500&parameterCd=00060",
                   "&statCd=00003&startDT=2020-01-01&endDT=2024-12-31&siteStatus=all"), "usgs_02323500_00060_2020_2024.rdb")
ql <- readLines(qf); ql <- ql[!startsWith(ql, "#")]
qn <- fread(text = paste(ql[-2], collapse = "\n"), colClasses = "character")
vc <- grep("_00060_00003$", names(qn), value = TRUE)[1]
qn <- qn[, .(date = as.IDate(datetime), Q_cms = suppressWarnings(as.numeric(get(vc))) * 0.0283168)][!is.na(Q_cms)]
q <- rbind(q, qn[date > max(q$date)])
q[, `:=`(m = month(date), wy = year(date) + (month(date) >= 10))]
mon <- q[, .(Q = mean(Q_cms)), by = .(wy, y = year(date), m)]
ref <- mon[y >= 1931 & y <= 1994, .(mu = mean(log(Q)), s = sd(log(Q))), by = m]
mon <- merge(mon, ref, by = "m")[, low := log(Q) < mu - s]
wyq <- q[, .(lq = mean(log(Q_cms)), n = .N), by = wy][n >= 360]
wref <- wyq[wy >= 1932 & wy <= 1994, .(mu = mean(lq), s = sd(lq))]
wyq[, qz := (lq - wref$mu) / wref$s]
wyq <- merge(wyq, mon[, .(low_months = sum(low)), by = wy], by = "wy")

ck <- rbindlist(lapply(1984:2024, function(y) {
  p <- fetch(sprintf(paste0("https://api.tidesandcurrents.noaa.gov/api/prod/datagetter?product=hourly_height",
                            "&station=8727520&begin_date=%d0101&end_date=%d1231&datum=MSL&units=metric",
                            "&time_zone=lst&format=csv&application=cff_analysis"), y, y), sprintf("noaa_8727520_%d.csv", y))
  d <- tryCatch(fread(p, strip.white = TRUE), error = function(e) NULL)
  if (is.null(d) || !"Water Level" %in% names(d)) return(NULL)
  d[, .(date = as.IDate(substr(`Date Time`, 1, 10)), wl = suppressWarnings(as.numeric(`Water Level`)))]
}))
ckd <- ck[!is.na(wl), .(hi_cm = 100 * max(wl), n = .N), by = date][n >= 20]
ckd[, wy := year(date) + (month(date) >= 10)]
ckw <- ckd[, .(ck_max_hi_cm = max(hi_cm), ck_max_date = date[which.max(hi_cm)], ck_days = .N), by = wy]
drv <- merge(wyq[, .(year = wy, qz, low_months)], ckw[, .(year = wy, ck_max_hi_cm, ck_max_date, ck_days)], by = "year", all.x = TRUE)
setorder(drv, year)
drv[, qz3 := frollmean(qz, 3)]
drv <- drv[year >= 1984 & year <= 2024]
fwrite(drv, file.path(dd, "landsat_timing_drivers.csv"))
cat("water-year discharge z (1984-2024; dry < -1):", paste(drv[qz < -1, year], collapse = " "), "\n")
cat("largest Cedar Key daily highs:\n"); print(ckd[order(-hi_cm)][!duplicated(wy)][1:6, .(date, hi_cm)])

## ---- response series ----------------------------------------------------------------------
## The river-wide offsets of landsat_xcal() leave a sensor step in each transect's series: the
## Landsat 8 minus 7 NDMI difference (same pixel and year, 2013-16) ranges from -0.024 (FK) to
## +0.049 (KI) around the river-wide +0.011, as large as the effects tested here. Timing tests
## therefore use offsets estimated per transect (CFF_LS_TIMING_XCAL=transect, default; same
## overlap years and rule as landsat_xcal, falling back to the river-wide offset with < 30 pairs);
## "global" uses the composites of R/landsat_composites.R. Single-sensor checks are written too.
source("R/landsat_screen.R")
pp <- unique(fread(file.path(dd, "landsat_annual_pixel.csv"))[grid == "primary", .(pixel, transect)])
tr <- unique(fread(file.path(dd, "landsat_annual_transect.csv"))[, .(transect, rkm)])
xmode <- Sys.getenv("CFF_LS_TIMING_XCAL", "transect")
ob <- landsat_screened(readRDS(file.path(dd, "landsat_obs.rds")), fread(file.path(dd, "landsat_pixels.csv")))$obs
ob <- merge(ob[month %in% 5:9 & platform != "landsat-4"], pp, by = "pixel")
ps <- ob[, lapply(.SD, median), by = .(pixel, transect, year, platform), .SDcols = idx]
## single-sensor checks: pixel anomalies within each sensor, transect medians
sa <- melt(ps, id.vars = c("pixel", "transect", "year", "platform"), variable.name = "index", variable.factor = FALSE)
sa[, a := value - median(value), by = .(pixel, platform, index)]
sa <- sa[, .(a = median(a), n = .N), by = .(transect, platform, index, year)][n >= 5]
w3 <- function(a, yy, pre, post) mean(a[yy %in% post]) - mean(a[yy %in% pre])
win <- list(`landsat-5` = 2003:2011, `landsat-7` = 2003:2013, `landsat-8` = 2013:2024, `landsat-9` = 2022:2024)
sc <- rbindlist(lapply(names(win), function(pl) sa[platform == pl & year %in% win[[pl]],
  .(span = paste(range(win[[pl]]), collapse = "-"), years = .N, slope_per_decade = if (.N >= 3) 10 * coef(lm(a ~ year))[2] else NA_real_,
    hermine_L8 = if (pl == "landsat-8") w3(a, year, 2013:2015, 2017:2019) else NA_real_,
    idalia_L8 = if (pl == "landsat-8") w3(a, year, 2020:2022, 2024) else NA_real_), by = .(transect, index, platform)]))
sc <- merge(sc, tr, by = "transect"); setorder(sc, index, platform, -rkm)
fwrite(sc, file.path(dd, "landsat_timing_sensor_check.csv"))

if (xmode == "transect") {
  pd <- function(ix, a, b, yrs) {
    w <- dcast(ps[platform %in% c(a, b) & year %in% yrs], pixel + transect + year ~ platform, value.var = ix)
    if (!all(c(a, b) %in% names(w))) return(data.table(transect = character(), d = numeric(), n = integer()))
    w[!is.na(get(a)) & !is.na(get(b)), .(d = median(get(b) - get(a)), n = .N), by = transect]
  }
  toff <- rbindlist(lapply(idx, function(ix) {
    g <- off[index == ix]
    d5 <- pd(ix, "landsat-7", "landsat-5", 1999:2011); d8 <- pd(ix, "landsat-7", "landsat-8", 2013:2016); d9 <- pd(ix, "landsat-8", "landsat-9", 2021:2024)
    rbindlist(lapply(tr$transect, function(t) {
      gl <- function(p) g[platform == p, offset]
      o5 <- if (isTRUE(d5[transect == t, n] >= 30)) -d5[transect == t, d] else gl("landsat-5")
      o8 <- if (isTRUE(d8[transect == t, n] >= 30)) -d8[transect == t, d] else gl("landsat-8")
      o9 <- if (isTRUE(d9[transect == t, n] >= 30)) o8 - d9[transect == t, d] else gl("landsat-9")
      data.table(index = ix, transect = t, platform = c("landsat-5", "landsat-7", "landsat-8", "landsat-9"),
                 offset = c(o5, 0, o8, o9), pairs = c(d5[transect == t, n][1], NA, d8[transect == t, n][1], d9[transect == t, n][1]))
    }))
  }))
  fwrite(toff, file.path(dd, "landsat_timing_offsets.csv"))
  cat("per-transect NDMI offsets onto the Landsat 7 scale:\n")
  print(dcast(toff[index == "ndmi"], transect ~ platform, value.var = "offset")[order(-tr$rkm[match(transect, tr$transect)])], digits = 3)
  ## composite = median over the scenes of the year, all sensors, after the offsets
  ob2 <- melt(ob[!(platform == "landsat-7" & year > 2016), c("pixel", "transect", "year", "platform", idx), with = FALSE],
              id.vars = c("pixel", "transect", "year", "platform"), variable.name = "index", variable.factor = FALSE)
  ob2 <- merge(ob2, toff[, .(index, transect, platform, offset)], by = c("index", "transect", "platform"))
  lp <- ob2[, .(value = median(value + offset)), by = .(pixel, transect, year, index)]
} else {
  px <- fread(file.path(dd, "landsat_annual_pixel.csv"))[season == "leaf_on" & grid == "primary"]
  lp <- melt(px[, c("pixel", "transect", "year", idx), with = FALSE], id.vars = c("pixel", "transect", "year"),
             variable.name = "index", variable.factor = FALSE)[!is.na(value)]
}
sfx <- if (xmode == "transect") "" else paste0("_", xmode)
lp[, anom := value - median(value), by = .(pixel, transect, index)]
ser <- lp[, .(anom = median(anom), pixels = .N), by = .(transect, index, year)]
ser <- merge(ser, tr, by = "transect")[pixels >= 5]
ser <- merge(ser, drv[, .(year, qz, qz3, low_months, ck_max_hi_cm)], by = "year", all.x = TRUE)
setorder(ser, index, -rkm, year)
fwrite(ser, file.path(dd, sub(".csv", paste0(sfx, ".csv"), "landsat_timing_series.csv", fixed = TRUE)))
lev <- tr[order(-rkm), transect]

## ---- drought: regression with circular-shift null ----------------------------------------
yrs <- 1985:2024
D <- drv[match(yrs, year)]
coef_q <- function(a, yy, z) { ok <- !is.na(a) & !is.na(z); if (sum(ok) < 15) return(NA_real_)
  unname(coef(lm(a[ok] ~ yy[ok] + z[ok]))[3]) }
shift <- function(z, k) { n <- length(z); z[((seq_len(n) - 1 + k) %% n) + 1] }
ks <- 3:(length(yrs) - 3)
dt <- rbindlist(lapply(idx, function(ix) rbindlist(lapply(c("qz", "qz3"), function(dv) {
  z <- D[[dv]]
  A <- sapply(lev, function(t) { s <- ser[index == ix & transect == t]; s$anom[match(yrs, s$year)] })
  obs <- apply(A, 2, coef_q, yy = yrs, z = z)
  nul <- sapply(ks, function(k) apply(A, 2, coef_q, yy = yrs, z = shift(z, k)))
  rk <- tr$rkm[match(lev, tr$transect)]
  rho <- suppressWarnings(cor(obs, rk, method = "spearman", use = "complete.obs"))
  rho0 <- apply(nul, 2, function(b) suppressWarnings(cor(b, rk, method = "spearman", use = "complete.obs")))
  coastal <- rk < 21   # TK and downstream
  dcoast <- mean(obs[coastal]) - mean(obs[!coastal]); d0 <- colMeans(nul[coastal, ]) - colMeans(nul[!coastal, ])
  rbind(data.table(test = "drought", index = ix, driver = dv, transect = lev, rkm = rk, estimate = obs,
                   p = sapply(seq_along(obs), function(i) (1 + sum(abs(nul[i, ]) >= abs(obs[i]))) / (1 + ncol(nul)))),
        data.table(test = "drought_gradient", index = ix, driver = dv, transect = c("rho_rkm", "coast_minus_up"), rkm = NA,
                   estimate = c(rho, dcoast), p = c((1 + sum(abs(rho0) >= abs(rho))) / (1 + length(rho0)),
                                                  (1 + sum(abs(d0) >= abs(dcoast))) / (1 + length(d0)))))
}))))

## ---- surges: step contrast ranked against every other year ------------------------------
stp <- function(a, yy, y0, pre, post) mean(a[yy %in% (y0 + post)], na.rm = TRUE) - mean(a[yy %in% (y0 - pre)], na.rm = TRUE)
ev <- list(Hermine = list(y = 2016, pre = 1:3, post = 1:3), Idalia = list(y = 2023, pre = 1:3, post = 1))
st <- rbindlist(lapply(idx, function(ix) rbindlist(lapply(names(ev), function(en) {
  e <- ev[[en]]
  rbindlist(lapply(lev, function(t) {
    s <- ser[index == ix & transect == t]
    o <- stp(s$anom, s$year, e$y, e$pre, e$post)
    cand <- setdiff(1988:2021, c(2013:2019, 2020:2024))  # pseudo-events whose windows avoid both storms
    cand <- cand[cand + max(e$post) <= 2024 & cand - max(e$pre) >= 1984]
    n0 <- sapply(cand, function(y0) stp(s$anom, s$year, y0, e$pre, e$post))
    data.table(test = "surge", index = ix, driver = en, transect = t, rkm = s$rkm[1], estimate = o,
               p = (1 + sum(n0 <= o, na.rm = TRUE)) / (1 + sum(!is.na(n0))),   # one-sided: loss
               null_q05 = quantile(n0, 0.05, na.rm = TRUE), null_q50 = median(n0, na.rm = TRUE), null_n = sum(!is.na(n0)))
  }))
}))))
sg <- st[, { s <- suppressWarnings(cor.test(estimate, rkm, method = "spearman", exact = FALSE))
  .(test = "surge_gradient", transect = "rho_rkm", estimate = unname(s$estimate), p = s$p.value) }, by = .(index, driver)]

## ---- breaks ---------------------------------------------------------------------------------
bic <- function(r, k) { n <- length(r); n * log(sum(r^2) / n) + k * log(n) }
fitb <- function(a, yy, tau, type) {
  X <- if (type == "hinge") cbind(1, yy, pmax(0, yy - tau)) else cbind(1, yy, as.numeric(yy >= tau))
  f <- lm.fit(X, a); list(r = f$residuals, b = f$coefficients, fit = a - f$residuals)
}
best <- function(a, yy, type, taus = 1990:2020) {
  rss <- sapply(taus, function(t) sum(fitb(a, yy, t, type)$r^2)); taus[which.min(rss)]
}
br <- rbindlist(lapply(idx, function(ix) rbindlist(lapply(lev, function(t) {
  s <- ser[index == ix & transect == t & year %in% 1985:2024]; a <- s$anom; yy <- s$year
  lin <- lm.fit(cbind(1, yy), a)
  rbindlist(lapply(c("hinge", "step"), function(type) {
    tau <- best(a, yy, type); f <- fitb(a, yy, tau, type)
    ## moving-block residual bootstrap around the fitted break model
    bt <- replicate(nboot, { n <- length(a); idb <- unlist(lapply(sample(n - 2, ceiling(n / 3), TRUE), function(i) i:(i + 2)))[1:n]
                             best(f$fit + f$r[idb], yy, type) })
    data.table(index = ix, transect = t, rkm = s$rkm[1], type = type, break_year = tau,
               lo90 = quantile(bt, 0.05), hi90 = quantile(bt, 0.95),
               slope_before = f$b[2] * 10, change = if (type == "hinge") f$b[3] * 10 else f$b[3],
               dBIC_vs_linear = bic(f$r, 4) - bic(lin$residuals, 2))   # break year counts as a parameter
  }))
}))))
fwrite(br, file.path(dd, sub(".csv", paste0(sfx, ".csv"), "landsat_timing_breaks.csv", fixed = TRUE)))
tests <- rbind(dt, st, fill = TRUE)
fwrite(tests, file.path(dd, sub(".csv", paste0(sfx, ".csv"), "landsat_timing_tests.csv", fixed = TRUE)))
grad <- rbind(dt[test == "drought_gradient"], sg, fill = TRUE)
fwrite(grad, file.path(dd, sub(".csv", paste0(sfx, ".csv"), "landsat_timing_gradient.csv", fixed = TRUE)))

cat("\n== drought coefficient per transect (anomaly per SD of water-year log discharge) ==\n")
print(dcast(dt[test == "drought"], transect + rkm ~ index + driver, value.var = "estimate")[order(-rkm)], digits = 2)
print(dcast(dt[test == "drought"], transect + rkm ~ index + driver, value.var = "p")[order(-rkm)], digits = 2)
cat("\n== gradients ==\n"); print(grad, digits = 3)
cat("\n== surge steps (post minus pre; p = rank among pseudo-events, one-sided loss) ==\n")
print(dcast(st, transect + rkm ~ index + driver, value.var = "estimate")[order(-rkm)], digits = 2)
print(dcast(st, transect + rkm ~ index + driver, value.var = "p")[order(-rkm)], digits = 2)
cat("\n== breaks (NDMI) ==\n"); print(br[index == "ndmi"][order(type, -rkm)], digits = 3)

## ---- figure -------------------------------------------------------------------------------
pal_t <- setNames(colorRampPalette(c("#2b6a99", "#9bb7cc", "#d9b48f", "#8c510a"))(length(lev)), lev)
dry <- drv[qz < -1, year]
ga <- ggplot(drv, aes(year, qz)) + geom_col(aes(fill = qz < -1), width = 0.8) +
  scale_fill_manual(values = c(`TRUE` = "#b2702d", `FALSE` = "#9aa9b6"), guide = "none") +
  geom_vline(xintercept = c(2016.67, 2023.66), linetype = 2, colour = "grey30") +
  annotate("text", x = c(2016.67, 2023.66), y = max(drv$qz) * 0.95, label = c("Hermine", "Idalia"), hjust = 1.05, size = 3) +
  labs(x = NULL, y = "Water-year discharge (SD)", title = "a  Wilcox discharge, water year (Oct-Sep), vs 1932-1994") + theme_classic(10)
f <- ser[index == "ndmi"][, transect := factor(transect, levels = lev)]
fb <- br[index == "ndmi" & type == "hinge" & dBIC_vs_linear < -2][, transect := factor(transect, levels = lev)]
gb <- ggplot(f, aes(year, anom)) +
  annotate("rect", xmin = dry - 0.5, xmax = dry + 0.5, ymin = -Inf, ymax = Inf, fill = "#f1e1cf") +
  geom_vline(xintercept = 2016.67, linetype = 2, colour = "#8c510a", linewidth = 0.4) +
  geom_vline(xintercept = 2023.66, linetype = 2, colour = "#5e3c99", linewidth = 0.4) +
  geom_hline(yintercept = 0, colour = "grey70") + geom_line(colour = "grey30", linewidth = 0.4) + geom_point(size = 0.7) +
  geom_rect(data = fb, aes(xmin = lo90, xmax = hi90, ymin = -Inf, ymax = Inf), inherit.aes = FALSE, fill = "#2b6a99", alpha = 0.12) +
  geom_vline(data = fb, aes(xintercept = break_year), colour = "#2b6a99", linewidth = 0.7) +
  facet_wrap(~ transect, nrow = 2) +
  labs(x = NULL, y = "Leaf-on NDMI anomaly", title = "b  Transect leaf-on NDMI anomaly, upstream to coast. Tan: dry water years (< -1 SD). Dashed: Hermine (brown), Idalia (purple).\n    Blue: slope break supported against a straight line (BIC lower by > 2), with its 90% bootstrap interval") +
  theme_classic(9) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))
fc <- dt[test == "drought" & driver == "qz"]
gc <- ggplot(fc, aes(rkm, estimate, colour = index)) + geom_hline(yintercept = 0, linetype = 2) +
  geom_point(aes(shape = p < 0.05), size = 2) + geom_line(alpha = 0.4) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), name = "p < 0.05") + scale_x_reverse() +
  scale_colour_manual(values = c(ndmi = "#2b6a99", evi = "#4c9a52", tcw = "#b2702d"), name = NULL) +
  labs(x = "River km (coast at right)", y = "Anomaly per SD of discharge", title = "c  Anomaly per SD of water-year discharge\n    (+ = lower in dry years)") + theme_classic(10)
fs <- st[index == "ndmi"]
gd <- ggplot(fs, aes(rkm, estimate, colour = driver)) + geom_hline(yintercept = 0, linetype = 2) +
  geom_linerange(aes(ymin = null_q05, ymax = null_q50), alpha = 0.3, linewidth = 2) +
  geom_point(aes(shape = p < 0.05), size = 2) + scale_x_reverse() +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), name = "p < 0.05") +
  scale_colour_manual(values = c(Hermine = "#8c510a", Idalia = "#5e3c99"), name = NULL) +
  labs(x = "River km (coast at right)", y = "NDMI after minus before",
       title = "d  NDMI 3 yr after minus 3 yr before (Idalia: 1 yr after)\n    bar: 5th-50th pct of the contrast at other years") + theme_classic(10)
g <- ga / gb / (gc | gd) + plot_layout(heights = c(1, 2.2, 1.4))
if (xmode == "transect") ggsave(file.path(fd, "fL7_timing.png"), g, width = 11, height = 10, dpi = 200)
cat("wrote", file.path(fd, "fL7_timing.png"), "\n")
