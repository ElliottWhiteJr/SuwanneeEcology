## Section 1: data (simulate or read) and preparation
## Sourced in order by R/cff_tolerance_filter_workflow.R; uses objects from the earlier files.

## -----------------------------------------------------------------------------
## 1. DATA: simulate or read
## -----------------------------------------------------------------------------
simulate_cff <- function(transects, scenario = c("salinity", "succession")) {
  ## Synthetic data with a known answer. The tolerance distributions mimic the
  ## real pool: shade and flood on a 3-level scale, flood almost invariant (one
  ## intolerant species), and salinity skewed (most species "none"/"low", one
  ## "high"). SP01 plays the role of a dominant, salt-tolerant, flood-tolerant
  ## canopy species that is abundant at every transect.
  ##   scenario "salinity":   a salinity filter on mortality and recruitment,
  ##                          strengthening toward the coast (Figure 1 true).
  ##   scenario "succession": NO salinity filter anywhere. SP01 simply survives
  ##                          better at every transect (autogenic succession),
  ##                          so composition still drifts toward the
  ##                          "salt-tolerant" end. The tests must NOT read this
  ##                          as salinity filtering (Figure 1 false).
  ## Run both before trusting any stage on the real data.
  scenario <- match.arg(scenario)
  n_sp <- 30
  sp <- sprintf("SP%02d", 1:n_sp)
  sal   <- c(4, 3, 3, sample(c(rep(1, 18), rep(2, 9))))
  shade <- c(2, 1, 3, sample(rep(1:3, length.out = n_sp - 3)))
  flood <- c(3, 3, 3, sample(c(1, rep(2, 16), rep(3, 10))))
  rng <- function(x, top) list(lo = pmax(1, x - rbinom(length(x), 1, .3)),
                               hi = pmin(top, x + rbinom(length(x), 1, .3)))
  r_sh <- rng(shade, 3); r_fl <- rng(flood, 3); r_sa <- rng(sal, 4)
  traits <- data.frame(species = sp, shade, flood, salinity = sal,
                       shade_min = r_sh$lo, shade_max = r_sh$hi,
                       flood_min = r_fl$lo, flood_max = r_fl$hi,
                       salinity_min = r_sa$lo, salinity_max = r_sa$hi)

  zc <- function(x) (x - mean(x)) / sd(x)
  S <- cbind(shade = zc(shade), flood = zc(flood), sal = zc(sal))
  dom <- c(2.5, rnorm(n_sp - 1, 0, 0.6))          # SP01 dominant everywhere
  b_comp <- list(Upper = c(-0.5, 0.3, -0.6), Middle = c(-0.2, 0.1, 0), Lower = c(0, 0, 0.6))
  b_mort <- if (scenario == "salinity")
    list(Upper = c(0.3, -0.2, 0), Middle = c(0, 0, -0.4), Lower = c(0, 0, -0.7))
  else list(Upper = c(0.3, -0.2, 0), Middle = c(0, 0, 0), Lower = c(0, 0, 0))
  sp_mort <- if (scenario == "succession") c(-1.5, rep(0, n_sp - 1)) else rep(0, n_sp)
  base_h <- c(Upper = 0.012, Middle = 0.02, Lower = 0.03)
  dens   <- c(Upper = 450, Middle = 600, Lower = 900)          # stems per ha
  rec    <- c(Upper = 0, Middle = 1.5, Lower = 3)              # recruits per ha per yr

  trees <- list()
  for (i in seq_len(nrow(transects))) {
    tr <- transects$transect[i]; L <- transects$length_m[i]; Tt <- transects$interval_yr[i]
    area_ha <- L * transects$belt_width_m[i] / 1e4
    n <- rpois(1, dens[tr] * area_ha)
    w <- as.vector(exp(S %*% b_comp[[tr]] + dom))
    spp <- sample(sp, n, TRUE, prob = w / sum(w)); idx <- match(spp, sp)
    dbh1 <- 10 + rlnorm(n, 2.4, 0.7)
    h <- base_h[tr] * as.vector(exp(S[idx, ] %*% b_mort[[tr]] + sp_mort[idx]))
    dead <- rbinom(n, 1, 1 - exp(-h * Tt))
    rgr <- pmax(0, rnorm(n, ifelse(tr == "Upper", 0.012, 0.007), 0.005))
    d <- data.frame(transect = tr, species = spp, dist_m = runif(n, 0, L),
                    side = sample(c("E", "W"), n, TRUE), dbh1 = dbh1,
                    dbh2 = ifelse(dead == 1, NA, dbh1 * exp(rgr * Tt)),
                    status = ifelse(dead == 1, "dead", "survivor"))
    n_rec <- rpois(1, rec[tr] * area_ha * Tt)
    if (n_rec > 0) {
      present <- unique(spp)
      wr <- if (scenario == "salinity") exp(1.0 * S[match(present, sp), "sal"])
            else exp(dom[match(present, sp)])
      d <- rbind(d, data.frame(transect = tr,
                               species = present[sample.int(length(present), n_rec, TRUE, prob = wr)],
                               dist_m = runif(n_rec, 0, L), side = sample(c("E", "W"), n_rec, TRUE),
                               dbh1 = NA, dbh2 = 10 + rexp(n_rec, 1 / 3), status = "recruit"))
    }
    trees[[tr]] <- d
  }
  trees <- do.call(rbind, trees)
  trees$tree_id <- seq_len(nrow(trees))
  trees$reloc_ambiguous <- trees$status == "dead" & runif(nrow(trees)) < 0.15
  trees$multistem <- runif(nrow(trees)) < 0.04

  dates <- seq(as.Date("1990-01-01"), as.Date("2018-12-31"), by = "day")
  nd  <- length(dates); doy <- as.numeric(format(dates, "%j"))
  yr  <- as.numeric(format(dates, "%Y")) + (doy - 1) / 365
  ar  <- function(n, sd, phi = 0.95)
    as.numeric(stats::filter(rnorm(n, 0, sd * sqrt(1 - phi^2)), phi, method = "recursive"))
  season <- exp(-((doy - 90) / 35)^2)                       # spring pulse, ~1 April
  logQ <- 5.5 + 1.0 * season - 0.006 * (yr - 1990) + ar(nd, 0.6)
  sl   <- 0.213 * (yr - 1990) + ar(nd, 8, 0.8)                # cm; 2.13 mm/yr
  hydro <- rbind(
    data.frame(date = dates, transect = "Upper",  wl_cm = 6 + 34 * season + 12 * (logQ - 5.5) + ar(nd, 5), wl_se = 6),
    data.frame(date = dates, transect = "Middle", wl_cm = -16 + 10 * season + 6 * (logQ - 5.5) + 0.3 * sl + ar(nd, 8), wl_se = 12),
    data.frame(date = dates, transect = "Lower",  wl_cm = -4 + 0.6 * sl + 3 * (logQ - 5.5) + ar(nd, 6, 0.7), wl_se = 5))
  sal_gr <- exp(-2 - 0.9 * (logQ - 5.5) + 0.01 * sl + ar(nd, 0.4, 0.8))
  sal_gr[dates < as.Date("1999-06-24") | dates > as.Date("2015-09-30")] <- NA
  sal_wp <- exp(-0.2 - 1.1 * (logQ - 5.5) + 0.015 * sl + ar(nd, 0.5, 0.8))   # West Pass: saltier, same drivers
  sal_wp[dates < as.Date("1995-08-24") | dates > as.Date("2000-10-24")] <- NA
  gage <- data.frame(date = dates, Q_cms = exp(logQ), sal_gr_ppt = sal_gr, sal_wp_ppt = sal_wp, sl_cm = sl)
  wl <- dates >= as.Date("2016-06-01") & dates <= as.Date("2018-07-31")
  wu <- dates >= as.Date("2017-05-01") & dates <= as.Date("2018-07-31")
  wells <- rbind(
    data.frame(date = dates[wl], transect = "Lower",
               sal_ppt = 0.86 - 0.2 * (logQ[wl] - 5.5) + 0.006 * sl[wl] + ar(sum(wl), 0.07, 0.9)),
    data.frame(date = dates[wu], transect = "Upper",
               sal_ppt = 0.47 - 0.03 * (logQ[wu] - 5.5) + ar(sum(wu), 0.02, 0.9)))
  list(trees = trees, traits = traits, hydro = hydro, gage = gage, wells = wells)
}

if (SIMULATE) {
  dat <- simulate_cff(transects, SIM_SCENARIO)
  cat("\nSIMULATED DATA, scenario =", SIM_SCENARIO, "\n")
} else {
  rd <- function(f) read.csv(file.path(data_dir, f), stringsAsFactors = FALSE)
  dat <- list(trees = rd("trees.csv"), traits = rd("traits.csv"),
              hydro = rd("hydro_daily.csv"), gage = rd("gage_daily.csv"),
              wells = rd("wells_daily.csv"))
  for (k in c("hydro", "gage", "wells")) dat[[k]]$date <- as.Date(dat[[k]]$date)
  for (k in c("reloc_ambiguous", "multistem"))
    dat$trees[[k]] <- as.logical(dat$trees[[k]])
  ## CFF_SALINITY_CODING=usda: the manuscript (USDA) salinity scores without the
  ## Darst floor. The floor rests on where species grow, so it is partly
  ## circular for a salinity-filter test. Before the floor no species had a
  ## salinity range (all sources agreed), so min = max = the USDA score.
  if (Sys.getenv("CFF_SALINITY_CODING", "darst") == "usda") {
    stopifnot("salinity_usda" %in% names(dat$traits))
    n_ch <- sum(dat$traits$salinity != dat$traits$salinity_usda)
    dat$traits$salinity <- dat$traits$salinity_min <- dat$traits$salinity_max <- dat$traits$salinity_usda
    cat("\nSalinity coding: USDA scores without the Darst floor (", n_ch, "species lowered).\n")
  }
}

## Basic integrity checks: every species needs tolerance scores, statuses must
## be the three expected values, and DBH must be present where it should be.
## Tolerance scores are ordinal: 1-3 for shade and flood and 1-4 for salinity in
## the current compilation (Supp. Tables 2-3); any integer scale from 1 to 4 is
## accepted, and every score must sit inside its plausible range.
for (v in c("shade", "flood", "salinity")) {
  x <- dat$traits[[v]]; lo <- dat$traits[[paste0(v, "_min")]]; hi <- dat$traits[[paste0(v, "_max")]]
  stopifnot(all(x %in% 1:4), all(lo <= x), all(x <= hi), all(lo >= 1), all(hi <= 4))
}
stopifnot(all(dat$trees$side %in% c("E", "W", NA)),
          all(dat$trees$transect %in% lev),
          !anyDuplicated(dat$trees$tree_id))
missing_sp <- setdiff(unique(dat$trees$species), dat$traits$species)
if (length(missing_sp))
  stop("Species in trees.csv without tolerance scores in traits.csv: ",
       paste(missing_sp, collapse = ", "))
stopifnot(!anyDuplicated(dat$traits$species),
          all(unique(dat$trees$species) %in% dat$traits$species),
          all(dat$trees$status %in% c("survivor", "dead", "recruit")),
          all(!is.na(dat$trees$dbh1[dat$trees$status != "recruit"])),
          all(!is.na(dat$trees$dbh2[dat$trees$status != "dead"])))

## -----------------------------------------------------------------------------
## 1b. PREPARATION: segments, basal area, community tables
## -----------------------------------------------------------------------------
prep_trees <- function(trees, transects, seg_len, include_multistem = FALSE, unit = UNIT) {
  tr <- trees
  if (!include_multistem) tr <- tr[!tr$multistem, ]
  tr <- left_join(tr, transects[, c("transect", "rkm", "length_m", "belt_width_m", "interval_yr")], by = "transect")
  if (unit == "block") {
    ## Marker blocks: seg = block number along the line, segment_id keeps the
    ## "<transect>_<NNN>" form the rest of the script parses; block_id is the
    ## geometry ID (e.g. MS_B03). Trees without a position have no block.
    geo <- read.csv(file.path(data_dir, "tree_geometry.csv"), stringsAsFactors = FALSE)
    blk <- read.csv(file.path(data_dir, "transect_blocks.csv"), stringsAsFactors = FALSE)
    tr$block_id <- geo$block_id[match(tr$tree_id, geo$tree_id)]
    tr$block_id[is.na(tr$dist_m)] <- NA
    k <- match(tr$block_id, blk$block_id)
    tr$seg <- blk$block[k]
    tr$segment_id <- ifelse(is.na(tr$seg), NA_character_, paste(tr$transect, sprintf("%03d", tr$seg), sep = "_"))
    tr$seg_area_ha <- blk$area_ha[k]
    tr$z_ground_m <- geo$z_ground_m[match(tr$tree_id, geo$tree_id)]
    hs <- read.csv(file.path(data_dir, "block_hydro_summary.csv"), stringsAsFactors = FALSE)
    hs <- hs[hs$period == "between_surveys", ]
    j <- match(tr$block_id, hs$block_id)
    tr$block_hp_gs <- hs$hydroperiod_gs[j]          # headline measure (Lower at high tide)
    tr$block_depth_cm <- hs$depth_mean_cm[j]
    if (any(!is.na(tr$dist_m) & is.na(tr$seg)))
      warning(sum(!is.na(tr$dist_m) & is.na(tr$seg)), " positioned trees fall in no block")
    tr$ba1 <- ifelse(is.na(tr$dbh1), 0, pi * (tr$dbh1 / 200)^2)
    tr$ba2 <- ifelse(is.na(tr$dbh2), 0, pi * (tr$dbh2 / 200)^2)
    tr$transect <- factor(tr$transect, levels = lev)
    return(tr)
  }
  ## Equal-length segments that tile each transect exactly (no partial end
  ## segment). The Lower transect yields few segments at any length; report
  ## that imbalance rather than letting pooled statistics hide it.
  n_seg   <- pmax(1, round(tr$length_m / seg_len))
  eff_len <- tr$length_m / n_seg
  ## Trees without a recorded position (dist_m NA; e.g. recruits in the
  ## current data) get no segment: they count in transect-level analyses and
  ## are left out of segment-level ones.
  tr$seg  <- pmin(n_seg, floor(tr$dist_m / eff_len) + 1)
  tr$segment_id  <- ifelse(is.na(tr$seg), NA_character_,
                           paste(tr$transect, sprintf("%03d", tr$seg), sep = "_"))
  tr$seg_area_ha <- eff_len * tr$belt_width_m / 1e4
  tr$ba1 <- ifelse(is.na(tr$dbh1), 0, pi * (tr$dbh1 / 200)^2)   # m^2
  tr$ba2 <- ifelse(is.na(tr$dbh2), 0, pi * (tr$dbh2 / 200)^2)
  tr$transect <- factor(tr$transect, levels = lev)
  tr
}

community_long <- function(tr) {
  ## t1 community = everything alive at t1 (later survivors + later dead).
  ## t2 community = survivors + recruits.
  t1 <- tr |> filter(status %in% c("survivor", "dead")) |>
    group_by(transect, segment_id, seg, species) |>
    summarise(ba = sum(ba1), n = n(), .groups = "drop") |> mutate(survey = "t1")
  t2 <- tr |> filter(status %in% c("survivor", "recruit")) |>
    group_by(transect, segment_id, seg, species) |>
    summarise(ba = sum(ba2), n = n(), .groups = "drop") |> mutate(survey = "t2")
  bind_rows(t1, t2)
}

comm_matrix <- function(cl, level = c("segment", "transect"), weight = "ba", pool) {
  level <- match.arg(level)
  if (level == "segment") cl <- cl[!is.na(cl$segment_id), ]
  key <- if (level == "segment") paste(cl$segment_id, cl$survey, sep = "|")
         else paste(cl$transect, cl$survey, sep = "|")
  M <- tapply(cl[[weight]], list(key, factor(cl$species, levels = pool)), sum)
  M[is.na(M)] <- 0
  M <- M[rowSums(M) > 0, , drop = FALSE]
  meta <- data.frame(community = rownames(M),
                     unit = sub("\\|.*$", "", rownames(M)),
                     survey = sub("^.*\\|", "", rownames(M)))
  meta$transect <- factor(sub("_.*$", "", meta$unit), levels = lev)
  if (level == "segment") meta$seg <- as.integer(sub("^.*_", "", meta$unit))
  list(P = M / rowSums(M), M = M, meta = meta)
}

tr_main <- prep_trees(dat$trees, transects, seg_len_m, include_multistem)
cl_main <- community_long(tr_main)
no_pos <- table(tr_main$transect, factor(tr_main$status, c("survivor", "dead", "recruit")),
                is.na(tr_main$dist_m))
if (sum(is.na(tr_main$dist_m)) > 0) {
  cat("\nTrees WITHOUT a position (used at transect level only; not in segments,",
      "crowding, or the tree-level models):\n")
  print(no_pos[, , "TRUE"])
  if (any(tr_main$status == "recruit" & is.na(tr_main$dist_m)))
    warning("Recruits lack positions: segment-level t2 communities contain survivors only, ",
            "and recruitment is modelled at transect level.")
}
pool    <- sort(unique(tr_main$species))
Tr      <- as.matrix(dat$traits[match(pool, dat$traits$species), c("shade", "flood", "salinity")])
rownames(Tr) <- pool

cat(if (UNIT == "block") "\nMarker blocks per transect:\n" else paste("\nSegments per transect (target length", seg_len_m, "m):\n"))
print(tapply(tr_main$seg, tr_main$transect, max, na.rm = TRUE))

results <- list()

## Draw each species' tolerance scores uniformly within its plausible range
## (used in Stages 3d and 7c).
draw_traits <- function(tt) {
  for (v in c("shade", "flood", "salinity")) {
    lo <- tt[[paste0(v, "_min")]]; hi <- tt[[paste0(v, "_max")]]
    tt[[v]] <- lo + vapply(hi - lo, function(w) sample.int(w + 1, 1) - 1L, integer(1))
  }
  tt
}
