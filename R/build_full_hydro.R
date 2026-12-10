## =============================================================================
##  RIVER-STAGE INUNDATION FOR ALL 12 LEWIS ET AL. TRANSECTS, 1990-2018
## -----------------------------------------------------------------------------
##  For the theoretical full resurvey (R/build_full_resurvey.R): one flooding
##  measure computed the same way at all 12 transects and for every tree, the
##  three resurveyed ones included, so demographic models fitted on the
##  resurvey transfer to the others.
##
##  River water surface (m NGVD29) at each transect's river km is interpolated
##  linearly in rkm between anchors (Light et al. 2002 table 3 rkm):
##    Branford  122.5  USGS 02320500 daily mean stage + 4.81 ft (NGVD29)
##    Bell       90.9  USGS 02323000 daily mean stage + 0.00 ft (NGVD29)
##    Wilcox     53.8  USGS 02323500 daily mean stage - 0.53 ft; 1999-09-01..28
##                     and gaps replaced from the discharge rating, as in
##                     R/build_hydro_csv.R
##    TK         19.8  river daily HIGH at Turkey Island (Fowlers Bluff /
##                     Gopher River interpolation, R/build_hydro_csv.R)
##    LK          5.1  river daily HIGH at Lock: the Gopher River daily high
##                     (datum + SLR as in R/build_hydro_csv.R) + 5 cm
##                     (CFF_FULL_LK_OFFSET_CM, default 5). The Lower high-tide
##                     offset (-6 cm, 15-min wells) describes the floodplain at
##                     the wells, not the channel, and is removed here. Checked
##                     against Light et al. (2002) records below TK, with the
##                     Gopher River datum at -13.1 cm NGVD29: App. III visit-day
##                     daily highs at LK RMS 2.9 cm (0 cm: 6.1, bias -5.4),
##                     App. I median daily high at SN/SH, Gopher River and Upper
##                     West Pass gages RMS 3.4 cm (0 cm: 2.4). The visit days are
##                     the direct record at LK, so they decide. With the earlier
##                     datum (-8.2 cm) the same channel level was the 0 cm
##                     anchor (visit RMS 3.0, App. I 3.3).
##  Above Wilcox the daily mean is used (the reach is not tidal; Light et al.
##  put the tidal limit near rkm 50); below it the daily high, since tidal
##  inundation is what Light recorded as "inundated" in the tidal reach. Days
##  with Bell missing interpolate Branford-Wilcox directly.
##
##  Per tree: depth = water surface - ground elevation (profile from
##  data/light_transect_elevation.csv at the tree's App. 1 distance; resurvey
##  trees from data/tree_geometry.csv), and per window: hydroperiod (share of
##  days depth > 0), growing-season hydroperiod (Mar-Nov), mean depth, longest
##  flooded run. Windows: pre_t1 1990-1995, between 1996-2016.
##
##  This is a RIVER-STAGE index: it ignores floodplain storage, so water held
##  in backswamps after the river falls (Middle: +5 cm pool offset; Upper:
##  water table above the river at the wells) and rain-fed saturation are
##  missed, and ground below the river at low stage reads as always flooded.
##  It is used because it can be built identically at all 12 transects; the
##  calibrated block hydrology (R/build_block_hydro.R) stays the measure for
##  the three resurvey transects. Check: median daily high against Light et
##  al. (2002) App. I at MS, KN/KI, TK, SN/SH (TK is not independent: the
##  Fowlers Bluff datum was set there).
##
##  Inputs:  data/gage_daily.csv, data/hydro_wse_daily.csv, data/light_trees.csv,
##           data/light_transect_elevation.csv, data/light_transects.csv,
##           data/trees.csv, data/tree_geometry.csv; Branford and Bell stage
##           (fetched, cached in data/raw_gage/)
##  Outputs: data/full_river_wse_daily.csv (date, transect, rkm, wse_m),
##           data/full_tree_hydro.csv (one row per tree x window)
##  Run:     Rscript R/build_full_hydro.R
## =============================================================================

raw_dir <- file.path("data", "raw_gage")
start <- as.Date("1990-01-01"); end <- as.Date("2018-12-31")
gs_months <- 3:11
fetch_dv <- function(site, parm) {
  path <- file.path(raw_dir, sprintf("usgs_%s_%s.rdb", site, parm))
  if (!file.exists(path) || file.size(path) < 100)
    download.file(sprintf(paste0("https://waterservices.usgs.gov/nwis/dv/?format=rdb&sites=%s&parameterCd=%s",
                                 "&statCd=00003&startDT=%s&endDT=%s&siteStatus=all"), site, parm, start, end),
                  path, quiet = TRUE, method = "libcurl")
  L <- readLines(path, warn = FALSE); L <- L[!startsWith(L, "#")]
  d <- read.delim(text = paste(L[-2], collapse = "\n"), colClasses = "character")
  v <- grep(paste0("_", parm, "_00003$"), names(d), value = TRUE)[1]
  data.frame(date = as.Date(d$datetime), x = suppressWarnings(as.numeric(d[[v]])))
}
days <- seq(start, end, by = "day")
br <- fetch_dv("02320500", "00065"); be <- fetch_dv("02323000", "00065")
anch <- data.frame(date = days)
anch$Branford <- (br$x[match(days, br$date)] + 4.81) * 0.3048
anch$Bell     <- (be$x[match(days, be$date)] + 0.00) * 0.3048

g <- read.csv(file.path("data", "gage_daily.csv")); g$date <- as.Date(g$date)
g <- g[match(days, g$date), ]
bad <- g$date >= as.Date("1999-09-01") & g$date <= as.Date("1999-09-28")
g$stage_wr_cm[bad] <- NA
ok <- !is.na(g$stage_wr_cm) & !is.na(g$Q_cms)
rating <- smooth.spline(log(g$Q_cms[ok]), g$stage_wr_cm[ok], df = 8)
S <- ifelse(is.na(g$stage_wr_cm), predict(rating, log(g$Q_cms))$y, g$stage_wr_cm)
anch$Wilcox <- (S - 0.53 * 30.48) / 100
hw <- read.csv(file.path("data", "hydro_wse_daily.csv")); hw$date <- as.Date(hw$date)
anch$TK <- hw$river_hi_m[hw$transect == "Middle"][match(days, hw$date[hw$transect == "Middle"])]
## LK channel anchor: undo the floodplain offset that build_hydro_csv.R applied to river_hi_m
ms <- read.csv(file.path("data", "hydro_model_summary.csv"))
lk_fp_off <- ms$lk_hi_offset_cm[ms$transect == "Lower"]
if (length(lk_fp_off) != 1 || is.na(lk_fp_off)) stop("no Lower lk_hi_offset_cm in hydro_model_summary.csv; rerun R/build_hydro_csv.R")
lk_ch_off <- as.numeric(Sys.getenv("CFF_FULL_LK_OFFSET_CM", "5"))
anch$LK <- hw$river_hi_m[hw$transect == "Lower"][match(days, hw$date[hw$transect == "Lower"])] +
  (lk_ch_off - lk_fp_off) / 100
cat(sprintf("LK anchor: Gopher River daily high %+.1f cm (floodplain offset %+.1f cm removed)\n", lk_ch_off, lk_fp_off))
rk <- c(Branford = 122.5, Bell = 90.9, Wilcox = 53.8, TK = 19.8, LK = 5.1)
cat("Anchor coverage 1990-2018 (share of days):\n"); print(round(colMeans(!is.na(anch[, names(rk)])), 3))

lx <- read.csv(file.path("data", "light_transects.csv"), stringsAsFactors = FALSE)
lx <- lx[!is.na(suppressWarnings(as.numeric(lx$rkm))) & nchar(lx$transect) == 2, ]
lx$rkm <- as.numeric(lx$rkm)
wse_at <- function(r) {
  A <- as.matrix(anch[, names(rk)])
  apply(A, 1, function(a) { k <- !is.na(a); if (sum(k) < 2) return(NA_real_)
    approx(rk[k], a[k], xout = r, rule = 2)$y })
}
W <- sapply(lx$rkm, wse_at); colnames(W) <- lx$transect
wse <- do.call(rbind, lapply(seq_len(nrow(lx)), function(i)
  data.frame(date = days, transect = lx$transect[i], rkm = lx$rkm[i], wse_m = W[, i])))
write.csv(wse, file.path("data", "full_river_wse_daily.csv"), row.names = FALSE)

## check against Light et al. App. I (median daily high; 1990s)
chk <- lx[!is.na(lx$mdh_m), c("transect", "rkm", "mmh_m", "mdh_m", "mdl_m")]
k90 <- days >= as.Date("1990-01-01") & days <= as.Date("1999-09-30")
chk$hindcast_median_m <- sapply(chk$transect, function(t) median(W[k90, t], na.rm = TRUE))
chk$diff_cm <- round(100 * (chk$hindcast_median_m - chk$mdh_m), 1)
cat("\nMedian daily water surface 1990-1999 vs Light App. I median daily high (m NGVD29):\n")
print(chk, row.names = FALSE)

## ---- trees ---------------------------------------------------------------------
lt <- read.csv(file.path("data", "light_trees.csv"), stringsAsFactors = FALSE)
pe <- read.csv(file.path("data", "light_transect_elevation.csv"), stringsAsFactors = FALSE)
pe$lewis_segment[is.na(pe$lewis_segment)] <- ""; lt$lewis_segment[is.na(lt$lewis_segment)] <- ""
lt$z_m <- NA_real_
for (key in unique(paste(lt$transect, lt$lewis_segment))) {
  i <- which(paste(lt$transect, lt$lewis_segment) == key); p <- pe[paste(pe$transect, pe$lewis_segment) == key, ]
  if (nrow(p) < 2) next
  p <- p[order(p$dist_m), ]; inr <- lt$dist_m[i] >= min(p$dist_m) & lt$dist_m[i] <= max(p$dist_m)
  lt$z_m[i[inr]] <- approx(p$dist_m, p$z_ngvd29_m, lt$dist_m[i[inr]], ties = mean)$y
}
lt$tree_id <- sprintf("L_%s_%04d", lt$transect, ave(seq_len(nrow(lt)), lt$transect, FUN = seq_along))
cat(sprintf("\nLight trees with ground elevation: %d of %d (the rest lie off the drawn profile)\n",
            sum(!is.na(lt$z_m)), nrow(lt)))
tr <- read.csv(file.path("data", "trees.csv"), stringsAsFactors = FALSE)
geo <- read.csv(file.path("data", "tree_geometry.csv"), stringsAsFactors = FALSE)
tr$z_m <- geo$z_ground_m[match(tr$tree_id, geo$tree_id)]
code <- c(Upper = "MS", Middle = "TK", Lower = "LK")
trees <- rbind(data.frame(source = "light1996", tree_id = lt$tree_id, transect = lt$transect, z_m = lt$z_m),
               data.frame(source = "resurvey", tree_id = tr$tree_id, transect = code[tr$transect], z_m = tr$z_m))
yr <- as.integer(format(days, "%Y")); gs <- as.integer(format(days, "%m")) %in% gs_months
win <- list(pre_t1 = yr >= 1990 & yr <= 1995, between = yr >= 1996 & yr <= 2016)
max_run <- function(v) { v[is.na(v)] <- FALSE; r <- rle(v); if (any(r$values)) max(r$lengths[r$values]) else 0L }
out <- list()
for (t in unique(trees$transect)) {
  i <- which(trees$transect == t & !is.na(trees$z_m)); w <- W[, t]
  for (wn in names(win)) {
    k <- win[[wn]] & !is.na(w)
    D <- outer(w[k], trees$z_m[i], "-")                 # days x trees, m
    out[[paste(t, wn)]] <- data.frame(trees[i, ], window = wn, hydroperiod = colMeans(D > 0),
      hydroperiod_gs = colMeans(D[gs[k], , drop = FALSE] > 0), mean_depth_cm = 100 * colMeans(D),
      max_run_d = apply(D > 0, 2, max_run), n_days = sum(k))
  }
}
th <- do.call(rbind, out); rownames(th) <- NULL
write.csv(th, file.path("data", "full_tree_hydro.csv"), row.names = FALSE)
s <- th[th$window == "between", ]
cat("\nRiver-stage hydroperiod 1996-2016 by transect (tree median, IQR):\n")
print(do.call(rbind, lapply(split(s, paste(s$source, s$transect)), function(x) data.frame(
  source = x$source[1], transect = x$transect[1], trees = nrow(x), z_median = round(median(x$z_m), 2),
  hp_median = round(median(x$hydroperiod), 3), hp_q25 = round(quantile(x$hydroperiod, .25), 3),
  hp_q75 = round(quantile(x$hydroperiod, .75), 3)))), row.names = FALSE)
cat("Wrote data/full_river_wse_daily.csv, data/full_tree_hydro.csv\n")
