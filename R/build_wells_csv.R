## =============================================================================
##  BUILD data/wells_daily.csv FROM data/Salinity.csv
## -----------------------------------------------------------------------------
##  Input (not committed): data/Salinity.csv, daily groundwater salinity (ppt)
##    col 1 Date (m/d/Y)
##    cols 2-3 Lower (Lock) wells at opposite ends of the transect, col 4 their mean
##    cols 5-6 Upper (Manatee Springs) wells at opposite ends,     col 7 their mean
##    (later columns hold summary statistics and are ignored)
##  Output: data/wells_daily.csv with date, transect, sal_ppt, n_wells,
##          well_a_ppt, well_b_ppt
##
##  The transect value is recomputed as the mean of the two wells. By default it
##  is kept only on days when BOTH wells report (require_both_wells): the two
##  ends of a transect differ (at Upper the wells average ~0.28 and ~0.65 ppt),
##  so a single-well day is not comparable with a two-well day.
##  Run from the project root:  Rscript R/build_wells_csv.R
## =============================================================================

require_both_wells <- TRUE

s <- read.csv(file.path("data", "Salinity.csv"), stringsAsFactors = FALSE, check.names = FALSE)
s <- s[, 1:7]
names(s) <- c("date", "lk_a", "lk_b", "lk_mean", "ms_a", "ms_b", "ms_mean")
s$date <- as.Date(s$date, "%m/%d/%Y")
s <- s[!is.na(s$date), ]
stopifnot(!anyDuplicated(s$date))

one <- function(tr, a, b, given) {
  n <- (!is.na(a)) + (!is.na(b))
  v <- ifelse(n > 0, rowMeans(cbind(a, b), na.rm = TRUE), NA)
  ok <- !is.na(given) & !is.na(v)
  stopifnot(all(abs(v[ok & n == 2] - given[ok & n == 2]) < 1e-6))   # matches the sheet's average
  if (require_both_wells) v[n < 2] <- NA
  data.frame(date = s$date, transect = tr, sal_ppt = v, n_wells = n, well_a_ppt = a, well_b_ppt = b)
}
w <- rbind(one("Lower", s$lk_a, s$lk_b, s$lk_mean), one("Upper", s$ms_a, s$ms_b, s$ms_mean))
w <- w[!is.na(w$sal_ppt), ]
write.csv(w, file.path("data", "wells_daily.csv"), row.names = FALSE)

cat("Wrote data/wells_daily.csv\n")
print(do.call(rbind, lapply(split(w, w$transect), function(d) data.frame(
  transect = d$transect[1], days = nrow(d), first = min(d$date), last = max(d$date),
  mean_ppt = round(mean(d$sal_ppt), 3), sd_ppt = round(sd(d$sal_ppt), 3),
  well_a_mean = round(mean(d$well_a_ppt), 3), well_b_mean = round(mean(d$well_b_ppt), 3)))), row.names = FALSE)
