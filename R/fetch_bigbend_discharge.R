## Daily discharge on the six Big Bend rivers and a water-year drought index per river (branch regional-drought-decline).
##
##   Rscript R/fetch_bigbend_discharge.R
## USGS daily values (parameter 00060) from waterservices.usgs.gov, cached in data/raw_gage/usgs_<site>_00060_dv.rdb:
##   Suwannee 02323500 (near Wilcox), Waccasassa 02313700 (near Gulf Hammock), Steinhatchee 02324000 (near Cross City;
##   record ends 2025-12), Fenholloway 02324400 (near Foley), Econfina 02326000 (near Perry), Aucilla 02326500 (at Lamont).
## Water year Oct-Sep. Per river: mean log(Q + 0.1 m3/s) (the Waccasassa and Aucilla have zero-flow days; negative Waccasassa values, tidal reversals, count as 0), standardised against the river's own 1951-1994 water years (qz),
## its 3-year running mean (qz3, the drought legacy of R/landsat_timing.R), low-flow months (monthly mean more than
## 1 SD below that calendar month's 1951-1994 mean of log discharge), and the share of days below the 1951-1994 Q10.
## Water years with < 330 days are left out. CFF_Q_END (default 2026-11-30).
## Outputs: data/bigbend/bb_discharge_daily.csv, bb_water_years.csv.
suppressPackageStartupMessages({ library(data.table); library(httr) })
end <- Sys.getenv("CFF_Q_END", "2026-11-30")
gages <- data.table(river = c("Aucilla", "Econfina", "Fenholloway", "Steinhatchee", "Suwannee", "Waccasassa"),
                    site = c("02326500", "02326000", "02324400", "02324000", "02323500", "02313700"))
rd <- file.path("data", "raw_gage"); dir.create(rd, showWarnings = FALSE)
get_dv <- function(site) {
  f <- file.path(rd, sprintf("usgs_%s_00060_dv.rdb", site))
  if (!file.exists(f)) {
    u <- sprintf("https://waterservices.usgs.gov/nwis/dv/?format=rdb&sites=%s&parameterCd=00060&statCd=00003&startDT=1950-01-01&endDT=%s", site, end)
    r <- RETRY("GET", u, times = 5, pause_base = 2, timeout(300)); stop_for_status(r)
    writeLines(content(r, "text", encoding = "UTF-8"), f)
  }
  x <- fread(f, skip = "agency_cd", sep = "\t", colClasses = "character")[-1]
  vc <- grep("_00060_00003$", names(x), value = TRUE)[1]
  data.table(date = as.Date(x$datetime), q_cms = suppressWarnings(as.numeric(x[[vc]])) * 0.0283168)[is.finite(q_cms)]
}
q <- rbindlist(lapply(seq_len(nrow(gages)), function(i) get_dv(gages$site[i])[, `:=`(river = gages$river[i], site = gages$site[i])]))
q <- q[date <= as.Date(end)]
fwrite(q, file.path("data", "bigbend", "bb_discharge_daily.csv"))
print(q[, .(first = min(date), last = max(date), days = .N, zero_days = sum(q_cms <= 0), median_cms = median(q_cms)), by = .(river, site)])

q[, `:=`(lq = log(pmax(q_cms, 0) + 0.1), wy = as.integer(format(date, "%Y")) + (as.integer(format(date, "%m")) >= 10), ym = format(date, "%Y-%m"))]
ref <- q[wy %in% 1951:1994]
q10 <- ref[, .(q10 = quantile(q_cms, 0.10)), by = river]
mm <- q[, .(lqm = mean(lq), days = .N), by = .(river, ym, wy)][days >= 20]
mm[, month := as.integer(substr(ym, 6, 7))]
mref <- mm[wy %in% 1951:1994, .(mu = mean(lqm), sdv = sd(lqm)), by = .(river, month)]
mm <- merge(mm, mref, by = c("river", "month")); mm[, low := lqm < mu - sdv]
wy <- q[, .(days = .N, mean_lq = mean(lq), mean_cms = mean(q_cms)), by = .(river, wy)][days >= 330]
wy <- merge(wy, q[q10, on = "river"][, .(share_below_q10 = mean(q_cms < q10)), by = .(river, wy)], by = c("river", "wy"))
wy <- merge(wy, mm[, .(low_flow_months = sum(low)), by = .(river, wy)], by = c("river", "wy"), all.x = TRUE)
wy[, qz := (mean_lq - mean(mean_lq[wy %in% 1951:1994])) / sd(mean_lq[wy %in% 1951:1994]), by = river]
setorder(wy, river, wy)
wy[, qz3 := { z <- rep(NA_real_, .N); for (i in seq_len(.N)) { k <- which(wy %in% (wy[i] - 2):wy[i]); if (length(k) == 3) z[i] <- mean(qz[k]) }; z }, by = river]
fwrite(wy, file.path("data", "bigbend", "bb_water_years.csv"))
w <- dcast(wy[wy >= 1984], wy ~ river, value.var = "qz"); print(w, digits = 2)
cat("correlation of qz among rivers, water years 1984 onward:\n"); print(round(cor(w[, -1], use = "pairwise"), 2))
cat("mean qz by period:\n")
print(dcast(wy[, .(period = cut(wy, c(1983, 1995, 2012, 2024, 2027), c("1984-95", "1996-2012", "2013-24", "2025-26")), river, qz)][!is.na(period),
  .(qz = round(mean(qz), 2)), by = .(river, period)], river ~ period, value.var = "qz"))
