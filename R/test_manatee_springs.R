## Manatee Springs test: is the Upper (MS) floodplain groundwater salinity spring water?
##
##   Rscript R/test_manatee_springs.R
## After R/build_well_15min.R. Downloads (cached in data/raw_gage/): USGS 02323566 Manatee Spring near Chiefland,
## daily specific conductance (00095; the vent's three sensor series, averaged), discharge (00060) and stage
## (00065), 2014-07 onward (waterservices.usgs.gov). Gopher River conductance has no USGS values for 2015-10 to
## 2019-09, so the tidal comparison uses the Lower wells, Gopher River stage and Cedar Key.
##
## Upper groundwater salinity (MSS, mean of the two Upper wells, ppt, 2017-05 to 2018-07) is the transect's only
## salinity record (median 0.48 ppt), and Stage 6e uses Upper as the control without a tidal salinity source.
## Hypotheses and what each predicts for the Upper wells:
##   spring  - Upper Floridan water from the spring (or the same aquifer under the floodplain): conductance at or
##             below the spring's (dilution by river or rain only lowers it); follows the spring's conductance; no
##             tidal-frequency signal; no response to surges.
##   tidal   - salt carried up the river: a semidiurnal (M2, 12.42 h) and spring-neap signal, a response to
##             Cedar Key highs and surges (Irma 2017-09-11 passed during the record), co-variation with the
##             Lower wells.
##   evapoconcentration - ET concentrating floodplain water: conductance above the spring's, rising as the water
##             table falls (dry season), a diurnal (24 h) signal.
## Conductance-salinity: practical salinity (PSS-78 with the Hill et al. 1986 low-salinity extension) at 25 C,
## inverted to give each well salinity's specific conductance. The loggers' own conversion is not documented, so
## levels are compared on both scales and the result is checked against a +-20% conversion error.
## Tests (daily series; inference by moving-block bootstrap of 30-day blocks, 999): (1) level: Upper well vs the
## spring over the same days; (2) co-variation: Upper well daily salinity ~ spring SpC, well water level, Wilcox log discharge, Cedar Key daily high, each standardised;
## the same for the Lower wells as the positive control for a tidal source; (3) spectra of the 15-min salinity:
## amplitude at 12.42 h (M2) and 24 h (S1) from harmonic regression on 30-day windows; (4) Irma: mean salinity in
## the 10 days after 2017-09-11 minus the 10 days before, against all other 20-day windows (rank).
## The vent record has one excursion (2017-10-02 to 10-18, up to 13,800 uS/cm, discharge normal); days above
## 1,000 uS/cm are left out.
## Outputs: data/manatee_springs_daily.csv, manatee_springs_tests.csv, figure cff_outputs/aquifer/fA3_manatee_springs.png.
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
source(file.path("R", "palette.R"))   # shared colour-blind-safe palette
set.seed(20261210)
nb <- as.integer(Sys.getenv("CFF_N_BOOT", "999"))
rg <- file.path("data", "raw_gage")
get_dv <- function(site, p, start = "2014-07-01", end = "2024-12-31") {
  f <- file.path(rg, sprintf("usgs_%s_%s.rdb", site, p))
  if (!file.exists(f)) download.file(sprintf("https://waterservices.usgs.gov/nwis/dv/?format=rdb&sites=%s&parameterCd=%s&startDT=%s&endDT=%s&statCd=00003",
                                             site, p, start, end), f, quiet = TRUE)
  l <- readLines(f, warn = FALSE); l <- l[!startsWith(l, "#")]; d <- fread(text = paste(l[-2], collapse = "\n"), sep = "\t", colClasses = "character")
  vc <- grep(paste0("_", p, "_00003$"), names(d), value = TRUE)
  out <- d[, .(date = as.Date(datetime))]
  out[, value := rowMeans(sapply(vc, function(v) suppressWarnings(as.numeric(d[[v]]))), na.rm = TRUE)]
  out[is.finite(value)] }
spc <- get_dv("02323566", "00095")[, .(date, spring_spc = value)]
## 2017-10-02 to 10-18 the vent record reads 729-13,800 uS/cm (approved) while discharge stays normal; no other
## day exceeds ~600. Treated as a sensor excursion: days above 1,000 uS/cm are listed and left out.
cat("spring SpC above 1000 uS/cm (left out):\n"); print(spc[spring_spc > 1000, .(days = .N, from = min(date), to = max(date), max = max(spring_spc))])
spc <- spc[spring_spc <= 1000]
sq  <- get_dv("02323566", "00060")[, .(date, spring_q_cfs = value)]
sst <- get_dv("02323566", "00065")[, .(date, spring_stage_ft = value)]

## ---- PSS-78 with the Hill et al. (1986) extension, from specific conductance (uS/cm at 25 C) ----
pss <- function(sc, t = 25) {
  R <- sc / 53087; a <- c(0.0080, -0.1692, 25.3851, 14.0941, -7.0261, 2.7081); b <- c(0.0005, -0.0056, -0.0066, -0.0375, 0.0636, -0.0144)
  k <- 0.0162; ft <- (t - 15) / (1 + k * (t - 15)); r <- sqrt(R)
  S <- a[1] + a[2] * r + a[3] * R + a[4] * r^3 + a[5] * R^2 + a[6] * r^5 + ft * (b[1] + b[2] * r + b[3] * R + b[4] * r^3 + b[5] * R^2 + b[6] * r^5)
  X <- 400 * R; Y <- 100 * R
  S - a[1] / (1 + 1.5 * X + X^2) - b[1] * ft / (1 + sqrt(Y) + Y^1.5) }
spc_from_sal <- function(s) vapply(s, function(z) if (!is.finite(z)) NA_real_ else uniroot(function(c) pss(c) - z, c(1, 60000))$root, 0)
stopifnot(abs(pss(53087) - 35) < 0.01)

## ---- wells: daily per well (Salinity.csv via wells_daily.csv; levels from Water.csv, cm relative to ground) ----
## Upper: MS1 at 238 m (block MS_B03), MS2 at 970 m (MS_B24); Lower: HL1 28.7 m, HL2 145.5 m. The vent is ~2.4 km
## south of MS1 (USGS 02323566 at 29.4897 N).
w15 <- fread(file.path("data", "wells_15min.csv"))[, time := as.POSIXct(time_est, tz = "Etc/GMT+5")]
wdl <- fread(file.path("data", "wells_daily.csv"))[, date := as.Date(date)]
sal <- rbind(wdl[transect == "Upper", .(date, MS1 = well_a_ppt, MS2 = well_b_ppt)][, melt(.SD, id.vars = "date", variable.name = "well", value.name = "sal")],
             wdl[transect == "Lower", .(date, HL1 = well_a_ppt, HL2 = well_b_ppt)][, melt(.SD, id.vars = "date", variable.name = "well", value.name = "sal")])
wa <- fread(file.path("data", "Water.csv"), select = 1:5)[, date := as.Date(Date, "%m/%d/%Y")][, Date := NULL]
wl <- melt(wa, id.vars = "date", variable.name = "well", value.name = "wl")
g <- fread(file.path("data", "gage_daily.csv"))[, date := as.Date(date)]
dl <- merge(sal[is.finite(sal)], wl, by = c("date", "well"), all.x = TRUE)
dl <- Reduce(function(a, b) merge(a, b, by = "date", all.x = TRUE), list(dl, spc, sq, sst, g[, .(date, Q_cms, sl_hi_cm, stage_gr_hi_cm)]))
dl[, `:=`(spring_sal = pss(spring_spc), spc_well = spc_from_sal(sal), logQ = log(Q_cms), doy = as.integer(format(date, "%j")))]
dl[, transect := fifelse(well %in% c("MS1", "MS2"), "Upper", "Lower")]
fwrite(dl, file.path("data", "manatee_springs_daily.csv"))
cat("per well:\n"); print(dl[, .(days = .N, from = min(date), to = max(date), sal_med = median(sal), sal_q05 = quantile(sal, 0.05), sal_q95 = quantile(sal, 0.95),
                                 spc_med = median(spc_well), wl_med = median(wl, na.rm = TRUE)), by = well])

## ---- (1) levels ----
res <- list()
bb <- function(n, L = 30) { s <- sample(seq_len(max(1, n - L + 1)), ceiling(n / L), replace = TRUE); head(unlist(lapply(s, function(i) i:min(n, i + L - 1))), n) }
lev <- function(x, y, lab) { d <- x - y; bs <- replicate(nb, { i <- bb(length(d)); median(d[i]) })
  data.table(test = "level", what = lab, estimate = median(d), lo = quantile(bs, 0.025), hi = quantile(bs, 0.975), n = length(d)) }
for (wv in c("MS1", "MS2")) { u <- dl[well == wv & is.finite(spring_spc)][order(date)]
  res[[paste0("l", wv)]] <- rbind(lev(u$spc_well, u$spring_spc, paste(wv, "minus spring, SpC (uS/cm)")),
    lev(u$spc_well * 0.8, u$spring_spc, paste(wv, "minus spring, SpC, conversion x 0.8")), lev(u$spc_well * 1.2, u$spring_spc, paste(wv, "minus spring, SpC, conversion x 1.2")),
    data.table(test = "level", what = paste(wv, "share of days above the spring"), estimate = mean(u$spc_well > u$spring_spc), n = nrow(u)), fill = TRUE) }
u <- dl[well == "MS1" & is.finite(spring_spc)]
cat(sprintf("spring SpC over the well period: median %.0f (range %.0f-%.0f) uS/cm = %.2f ppt; 2014-2024 median %.0f, 5-95%% %.0f-%.0f\n",
            median(u$spring_spc), min(u$spring_spc), max(u$spring_spc), median(u$spring_sal), median(spc$spring_spc), quantile(spc$spring_spc, 0.05), quantile(spc$spring_spc, 0.95)))

## ---- (2) co-variation per well (standardised daily predictors) and the seasonal cycle ----
cov_test <- function(d, yv, xs, lab) {
  d <- d[complete.cases(d[, c(yv, xs), with = FALSE])][order(date)]
  z <- function(v) (v - mean(v)) / sd(v)
  X <- as.data.table(lapply(d[, xs, with = FALSE], z)); y <- d[[yv]]
  fit <- function(i) coef(lm(y[i] ~ ., data = X[i]))[-1]
  est <- fit(seq_len(nrow(d))); bs <- matrix(replicate(nb, fit(bb(nrow(d)))), nrow = length(est))
  data.table(test = "covariation", what = paste(lab, xs, sep = ": "), estimate = est, lo = apply(bs, 1, quantile, 0.025), hi = apply(bs, 1, quantile, 0.975),
             p = apply(bs, 1, function(b) 2 * min(mean(b <= 0), mean(b >= 0))), n = nrow(d), r2 = summary(lm(y ~ ., data = X))$r.squared) }
for (wv in c("MS1", "MS2", "HL1", "HL2")) {
  d <- dl[well == wv]; xs <- c("spring_spc", "wl", "logQ", "sl_hi_cm")
  res[[paste0("c", wv)]] <- cov_test(d, "sal", xs, paste(wv, "salinity (ppt per SD)"))
  d[, `:=`(c1 = cos(2 * pi * doy / 365.25), s1 = sin(2 * pi * doy / 365.25))]
  f <- lm(sal ~ c1 + s1, d); a <- sqrt(sum(coef(f)[2:3]^2)); pk <- (atan2(coef(f)[3], coef(f)[2]) / (2 * pi) * 365.25) %% 365.25
  res[[paste0("s", wv)]] <- data.table(test = "season", what = paste(wv, "annual-cycle amplitude (ppt; peak day of year in n)"), estimate = a,
                                       lo = NA, hi = NA, n = round(pk), r2 = summary(f)$r.squared) }
## Upper wells together and with Lower: shared variation
ww <- dcast(dl, date ~ well, value.var = "sal")
res$cx <- data.table(test = "cross-well", what = c("MS1 vs MS2", "MS2 vs HL1", "MS2 vs HL2", "MS1 vs HL2"),
  estimate = c(ww[, cor(MS1, MS2, use = "complete", method = "spearman")], ww[, cor(MS2, HL1, use = "complete", method = "spearman")],
               ww[, cor(MS2, HL2, use = "complete", method = "spearman")], ww[, cor(MS1, HL2, use = "complete", method = "spearman")]), n = NA)

## ---- (3) tidal (M2) and diurnal (S1) amplitude of 15-min salinity, 30-day windows ----
harm <- function(d) { t <- as.numeric(d$time) / 3600; om <- 2 * pi / c(M2 = 12.4206, S1 = 24)
  X <- cbind(cos(om[1] * t), sin(om[1] * t), cos(om[2] * t), sin(om[2] * t), poly(t, 2)); f <- lm(d$sal_ppt ~ X)
  cf <- coef(f)[2:5]; c(M2 = sqrt(cf[1]^2 + cf[2]^2), S1 = sqrt(cf[3]^2 + cf[4]^2), sd = sd(resid(f))) }
hs <- w15[is.finite(sal_ppt)][, win := as.integer(floor(as.numeric(difftime(time, min(time), units = "days")) / 30)), by = transect][
  , if (.N > 2000) as.list(harm(.SD)), by = .(transect, win)]
setnames(hs, c("transect", "win", "M2_ppt", "S1_ppt", "resid_sd"))
print(hs[, .(windows = .N, M2_med = median(M2_ppt), S1_med = median(S1_ppt), resid_sd = median(resid_sd)), by = transect])
res$h <- hs[, .(test = "harmonic", what = paste(transect, c("M2 amplitude (ppt)", "S1 amplitude (ppt)", "M2 amplitude / daily SD")),
               estimate = c(median(M2_ppt), median(S1_ppt), median(M2_ppt / resid_sd)), lo = NA_real_, hi = NA_real_, n = .N), by = transect][, transect := NULL]

## ---- (4) Irma (2017-09-11) ----
irma <- as.Date("2017-09-11")
ev <- function(s, lab) { s <- s[is.finite(y)][order(date)]
  step <- function(t0) s[date > t0 & date <= t0 + 10, mean(y)] - s[date > t0 - 10 & date <= t0, mean(y)]
  e <- step(irma); others <- sapply(s$date[s$date > min(s$date) + 10 & s$date < max(s$date) - 10 & abs(s$date - irma) > 20], step)
  data.table(test = "Irma", what = paste(lab, "10 days after minus before"), estimate = e, p = mean(abs(others) >= abs(e), na.rm = TRUE), n = length(others)) }
res$i <- rbind(rbindlist(lapply(c("MS1", "MS2", "HL1", "HL2"), function(wv) ev(dl[well == wv, .(date, y = sal)], wv))),
               ev(spc[, .(date, y = spring_spc)], "spring SpC"))
cat(sprintf("Cedar Key daily high 2017-09-09 to 09-12: %s cm (Irma's offshore winds drew the water down)\n", paste(round(g[date >= irma - 2 & date <= irma + 1, sl_hi_cm]), collapse = ", ")))

out <- rbindlist(res, fill = TRUE)
fwrite(out, file.path("data", "manatee_springs_tests.csv"))
options(width = 200); print(out, digits = 3)

## ---- figure ----
dir.create(file.path("cff_outputs", "aquifer"), showWarnings = FALSE, recursive = TRUE)
cols <- c(MS1 = CFF_CAT[["blue"]], MS2 = CFF_SEQ[[7]], HL1 = CFF_CAT[["orange"]], HL2 = CFF_SEQ_ORANGE[[5]], `Manatee Spring vent` = CFF_INK)
lg <- rbind(dl[, .(date, series = as.character(well), value = spc_well)], spc[date >= min(dl$date) & date <= max(dl$date), .(date, series = "Manatee Spring vent", value = spring_spc)])
ga <- ggplot(lg[is.finite(value)], aes(date, value, colour = series)) + geom_vline(xintercept = as.Date(c("2016-09-02", "2017-09-11")), colour = "grey75", linetype = 2) +
  geom_line(linewidth = 0.5) + scale_colour_manual(values = cols, name = NULL) + scale_y_log10() +
  labs(x = NULL, y = "Specific conductance (uS/cm, log)", title = "a  Floodplain wells (logger salinity converted, PSS-78) and the spring vent; dashed: Hermine, Irma") +
  theme_classic(9) + theme(legend.position = "top")
gb <- ggplot(dl[transect == "Upper" & is.finite(wl)], aes(wl, spc_well, colour = well)) + geom_point(size = 0.8, alpha = 0.7) + scale_colour_manual(values = cols, name = NULL) +
  geom_hline(yintercept = median(u$spring_spc), linetype = 2) + labs(x = "Well water level (cm, 0 = ground)", y = "SpC (uS/cm)", title = "b  Upper wells vs water level (dashed: spring)") + theme_classic(9)
gc <- ggplot(melt(hs, id.vars = c("transect", "win"), measure.vars = c("M2_ppt", "S1_ppt")), aes(transect, value, colour = variable)) +
  geom_point(position = position_jitter(width = 0.1, height = 0), size = 1.5) + scale_y_log10() + scale_colour_manual(values = c(M2_ppt = CFF_CAT[["orange"]], S1_ppt = CFF_CAT[["blue"]]), labels = c("M2 (12.42 h)", "S1 (24 h)"), name = NULL) +
  labs(x = NULL, y = "Amplitude of 15-min salinity (ppt, log)", title = "c  Tidal vs daily cycle (two-well mean), 30-day windows") + theme_classic(9) + theme(legend.position = "top")
ggsave(file.path("cff_outputs", "aquifer", "fA3_manatee_springs.png"), ga / (gb | gc), width = 10, height = 8, dpi = 200)
cat("wrote cff_outputs/aquifer/fA3_manatee_springs.png\n")
