## =============================================================================
##  FOREST TYPES BY BLOCK (Darst et al. 2003 rules) AND THE TRAIT CLUSTERS
##
##  Classifies each survey-marker block at t1 (1996) and t2 (resurvey) with the
##  basal-area rules of Darst et al. 2003 (WRIR 03-4008, table 2, from Light et
##  al. 2002): first the floodplain reach (riverine / upper tidal / lower
##  tidal) from indicator species, then the forest type within the reach. The
##  rules use relative basal area (rba) only, no tolerance scores, so they give
##  an assemblage classification that is independent of the traits.
##
##  It then compares that classification with the tolerance-score clusters
##  (published memberships, data/species_clusters.csv, and the algorithmic
##  Ward partition on the current scores): each block's rba per cluster, and
##  the cluster with the largest rba, against the Darst reach. If the trait
##  clusters capture the riverine-to-tidal assemblages, Riverine should
##  dominate riverine blocks, Transition upper tidal and Tidal lower tidal.
##
##  Inputs:  data/trees.csv, data/tree_geometry.csv, data/transect_blocks.csv,
##           data/species_clusters.csv, data/traits.csv
##  Outputs: data/block_forest_types.csv   one row per block x survey
##           data/block_forest_cluster_check.csv  cross-tabulation summary
##  Run from the project root:  Rscript R/build_forest_types.R
##
##  NOTES
##  - Canopy plants are stems >= 10 cm dbh and >= 3 m tall, as in Darst; all
##    stems with a block are used, multi-stemmed ones included (Darst summed
##    trunks of multi-stemmed trees). CFF_FT_DROP_MULTISTEM=TRUE drops them.
##  - t2 has survivors only at Middle and Lower (recruits have no positions);
##    Upper had no recruits, so its t2 composition is complete.
##  - Darst analysed forest types on >= 314 m2 (swamps) / 500 m2 (hardwoods);
##    many blocks are smaller (Lower and Middle belts are 5-10 m wide), so
##    block types are noisier than Darst's and transect-level types are given too.
##  - Nyssa biflora counts as swamp in tidal reaches and high bottomland
##    hardwood in the riverine reach (Darst footnotes 1-2). Magnolia virginiana
##    and Salix caroliniana are in no category; they count only toward total
##    basal area (Magnolia also in the lower tidal rules that name it).
##  - Light reach classes (the framing used for the transects) are taken per
##    mapped segment (Light et al. 2002 Fig. 15): Upper's riverine bottomland
##    hardwood is four segments, 5-210, 553-583, 818-923 and 940-1004 m (the
##    upland edge, then levee and ridges near the river; ~414 m in all, the
##    figure in Darst 2003 table 1), with upper tidal swamp between. Middle and
##    Lower are lower tidal. Upper was sampled from 140 m by design, to leave
##    out the upland forest.
## =============================================================================

suppressPackageStartupMessages(library(stats))
drop_ms <- toupper(Sys.getenv("CFF_FT_DROP_MULTISTEM", "FALSE")) == "TRUE"

## ---- Darst categories (table 2), keyed by this project's species codes --------
cat_tidal <- c(cepocc = "sw", fracar = "sw", frapro = "sw", nysaqu = "sw", nysbif = "sw",
               plaaqu = "sw", taxdis = "sw",
               acerub = "blh_low", betnig = "blh_low", caraqu = "blh_low", corfoe = "blh_low",
               cravir = "blh_low", foracu = "blh_low", gleaqu = "blh_low", quelau = "blh_low",
               quelyr = "blh_low", ulmame = "blh_low",
               carcar = "blh_high", cellae = "blh_high", crafla = "blh_high", diovir = "blh_high",
               liqsty = "blh_high", quevir = "blh_high",
               ilecas = "ham", junsil = "ham", myrcer = "ham", perpal = "ham", sabpal = "ham",
               magvir = "none", salcar = "none",
               ## species outside the study pool, on the other Light transects (~2% of basal area)
               quenig = "blh_high", iledec = "blh_high", ileopa = "blh_high", ulmcra = "blh_low", vitcin = "blh_low",
               nyssyl = "up", cargla = "up", ulmala = "up", pintae = "ham", vibobo = "ham",
               ostvir = "none", salnig = "none", cyrrac = "none")
cat_riverine <- cat_tidal; cat_riverine["nysbif"] <- "blh_high"; cat_riverine["pintae"] <- "up"
## Light et al. 2002 Fig. 15 forest-type segments (data/light_forest_segments.csv,
## tools/transcribe_light_forest.py), on the Lewis Appendix 1 distance axis,
## which trees.csv shares at MS, TK and LK
seg <- read.csv(file.path("data", "light_forest_segments.csv"), stringsAsFactors = FALSE)
code_of <- c(Upper = "MS", Middle = "TK", Lower = "LK")
light_at <- function(transect, from, to, what = "reach") {          # majority by overlap
  sg <- seg[seg$transect == code_of[[transect]], ]
  ov <- pmax(0, pmin(to, sg$app1_to_m) - pmax(from, sg$app1_from_m))
  if (!any(ov > 0)) return(NA_character_)
  v <- tapply(ov, sg[[what]], sum); names(v)[which.max(v)]
}

## rba (%) by category and of named species
rba_summary <- function(sp, ba, reach_for_nysbif = "tidal") {
  tot <- sum(ba); if (tot == 0) return(NULL)
  cats <- if (reach_for_nysbif == "riverine") cat_riverine else cat_tidal
  cc <- cats[sp]; if (anyNA(cc)) stop("species without a Darst category: ", paste(unique(sp[is.na(cc)]), collapse = ", "))
  f <- function(k) 100 * sum(ba[cc %in% k]) / tot
  g <- function(s) 100 * sum(ba[sp %in% s]) / tot
  list(sw = f("sw"), blh = f(c("blh_low", "blh_high")), blh_high = f("blh_high"), ham = f("ham"), up = f("up"),
       sabpal = g("sabpal"), magvir = g("magvir"), junsil = g("junsil"), frapro = g("frapro"),
       nysbif = g("nysbif"), nysaqu = g("nysaqu"), plaaqu = g("plaaqu"))
}
## reach rule (Nyssa biflora counted as swamp, "sw (including Nyssa biflora)")
darst_reach <- function(r) {
  if (r$sabpal >= 60) return("lower tidal")
  if (r$magvir > 0 || r$junsil > 0) return("lower tidal")
  if (r$sw >= 40) {
    if (r$nysbif + r$frapro >= 1) {
      if (r$nysaqu >= 5) return("upper tidal")
      return(if (r$frapro + r$nysbif >= 40) "lower tidal" else "upper tidal")
    }
    return(if (r$sabpal >= 2) "upper tidal" else "riverine")
  }
  if (r$sabpal >= 2) return("upper tidal")
  if (r$frapro >= 1) "upper tidal" else "riverine"
}
darst_type <- function(r, reach) {
  if (reach == "riverine") {
    if (r$sw > 50) return(if (r$plaaqu >= 50) "Rsw2" else if (r$blh < 15) "Rsw1" else "Rsw2")
    if (r$blh > 50) return(if (r$sw >= 1) "Rblh1" else if (r$blh_high + r$up < 85) "Rblh2" else "Rblh3")
    return("oak/pine")
  }
  if (reach == "upper tidal") {
    if (r$sw >= 85) return("UTsw1")
    if (r$sw >= 60) return("UTsw2")
    if (r$up <= 50) return(if (r$ham + r$blh < 75) "UTmix" else "UTblh")
    return("oak/pine")
  }
  if (r$sw > 70) {
    if (r$frapro + r$nysbif >= 60) return(if (r$ham < 10 && r$magvir < 6) "LTsw1" else "LTsw2")
    if (r$frapro >= 20) return(if (r$ham < 10 && r$magvir < 6 && r$blh < 15) "LTsw1" else "LTsw2")
    return("LTsw2")
  }
  if (r$up < 50) return(if (r$ham + r$blh < 75) "LTmix" else "LTham")
  "oak/pine"
}
classify <- function(sp, ba, light_reach) {
  r_t <- rba_summary(sp, ba, "tidal"); if (is.null(r_t)) return(NULL)
  reach <- darst_reach(r_t)
  r <- if (reach == "riverine") rba_summary(sp, ba, "riverine") else r_t
  r_l <- if (light_reach == "riverine") rba_summary(sp, ba, "riverine") else r_t
  c(r[c("sw", "blh", "blh_high", "ham", "up")], reach = reach, forest_type = darst_type(r, reach),
    forest_type_light_reach = darst_type(r_l, light_reach))
}

## ---- data ---------------------------------------------------------------------
tr  <- read.csv(file.path("data", "trees.csv"), stringsAsFactors = FALSE)
geo <- read.csv(file.path("data", "tree_geometry.csv"), stringsAsFactors = FALSE)
blk <- read.csv(file.path("data", "transect_blocks.csv"), stringsAsFactors = FALSE)
pub <- read.csv(file.path("data", "species_clusters.csv"), stringsAsFactors = FALSE)
tra <- read.csv(file.path("data", "traits.csv"), stringsAsFactors = FALSE)
tr$block_id <- geo$block_id[match(tr$tree_id, geo$tree_id)]
if (drop_ms) tr <- tr[!tr$multistem %in% TRUE, ]
ba <- function(d) pi * (d / 200)^2                                 # m2 from dbh in cm
stems <- rbind(
  data.frame(tr[!is.na(tr$dbh1), c("tree_id", "transect", "species", "dist_m", "block_id")], survey = "t1", ba = ba(tr$dbh1[!is.na(tr$dbh1)])),
  data.frame(tr[!is.na(tr$dbh2), c("tree_id", "transect", "species", "dist_m", "block_id")], survey = "t2", ba = ba(tr$dbh2[!is.na(tr$dbh2)])))

## tolerance-score clusters: published, and algorithmic (Ward + k-means on the
## current scores, as workflow Stage 3d)
Tm <- as.matrix(tra[, c("shade", "flood", "salinity")]); rownames(Tm) <- tra$species
Z <- scale(Tm); cl <- cutree(hclust(dist(Z), "ward.D2"), 3)
set.seed(1); cl <- kmeans(Z, apply(Z, 2, function(z) tapply(z, cl, mean)), iter.max = 50)$cluster
o <- rank(tapply(Tm[, "salinity"], cl, mean) + 1e-9 * (1:3), ties.method = "first"); alg <- setNames(as.integer(o[as.character(cl)]), tra$species)
lab3 <- c("Riverine", "Transition", "Tidal")
stems$cl_pub <- lab3[pub$cluster[match(stems$species, pub$species)]]
stems$cl_alg <- lab3[alg[stems$species]]

## ---- classify blocks and whole transects ------------------------------------------
one <- function(d, unit, light_reach) {
  k <- classify(d$species, d$ba, light_reach); if (is.null(k)) return(NULL)
  rp <- tapply(d$ba, factor(d$cl_pub, lab3), sum); rp[is.na(rp)] <- 0; rp <- 100 * rp / sum(rp)
  ra <- tapply(d$ba, factor(d$cl_alg, lab3), sum); ra[is.na(ra)] <- 0; ra <- 100 * ra / sum(ra)
  data.frame(unit, n_stems = nrow(d), ba_m2 = sum(d$ba), pct_ba_with_cluster = 100 * sum(d$ba[!is.na(d$cl_pub)]) / sum(d$ba),
             rba_sw = k$sw, rba_blh = k$blh, rba_blh_high = k$blh_high, rba_ham = k$ham, rba_up = k$up,
             reach_darst = k$reach, forest_type = k$forest_type, light_reach = light_reach,
             forest_type_light_reach = k$forest_type_light_reach,
             rba_pub_riverine = rp[["Riverine"]], rba_pub_transition = rp[["Transition"]], rba_pub_tidal = rp[["Tidal"]],
             dominant_pub = lab3[which.max(rp)],
             rba_alg_riverine = ra[["Riverine"]], rba_alg_transition = ra[["Transition"]], rba_alg_tidal = ra[["Tidal"]],
             dominant_alg = lab3[which.max(ra)], stringsAsFactors = FALSE)
}
res <- list()
for (i in seq_len(nrow(blk))) for (sv in c("t1", "t2")) {
  b <- blk[i, ]; d <- stems[stems$block_id %in% b$block_id & stems$survey == sv, ]
  if (!nrow(d)) next
  lr <- light_at(b$transect, b$from_m, b$to_m, "reach")
  res[[length(res) + 1]] <- one(d, data.frame(level = "block", transect = b$transect, block_id = b$block_id,
                                               from_m = b$from_m, to_m = b$to_m, area_ha = b$area_ha, survey = sv,
                                               light_forest_type = light_at(b$transect, b$from_m, b$to_m, "forest_type")), lr)
}
## Light's segments on our transects (our trees, sampled stretch only), and
## Upper's two reaches pooled
for (tt in names(code_of)) {
  sg <- seg[seg$transect == code_of[[tt]], ]
  for (j in seq_len(nrow(sg))) for (sv in c("t1", "t2")) {
    d <- stems[stems$transect == tt & stems$survey == sv & !is.na(stems$dist_m) &
               stems$dist_m >= sg$app1_from_m[j] & stems$dist_m < sg$app1_to_m[j], ]
    if (nrow(d) < 3) next
    res[[length(res) + 1]] <- one(d, data.frame(level = "light_segment", transect = tt, block_id = paste0(code_of[[tt]], "_S", sg$seg_no[j]),
      from_m = sg$app1_from_m[j], to_m = sg$app1_to_m[j], area_ha = NA, survey = sv, light_forest_type = sg$forest_type[j]), sg$reach[j])
  }
}
for (rr in c("riverine", "upper tidal")) for (sv in c("t1", "t2")) {
  sg <- seg[seg$transect == "MS" & seg$reach == rr, ]
  inn <- sapply(stems$dist_m, function(x) !is.na(x) && any(x >= sg$app1_from_m & x < sg$app1_to_m))
  d <- stems[stems$transect == "Upper" & stems$survey == sv & inn, ]
  res[[length(res) + 1]] <- one(d, data.frame(level = "transect_part", transect = "Upper", block_id = paste("Upper", rr),
                                               from_m = NA, to_m = NA, area_ha = NA, survey = sv, light_forest_type = NA), rr)
}
for (tt in c("Middle", "Lower")) for (sv in c("t1", "t2")) {
  d <- stems[stems$transect == tt & stems$survey == sv, ]
  res[[length(res) + 1]] <- one(d, data.frame(level = "transect_part", transect = tt, block_id = tt,
                                               from_m = NA, to_m = NA, area_ha = NA, survey = sv, light_forest_type = NA), "lower tidal")
}
ft <- do.call(rbind, res)
write.csv(ft, file.path("data", "block_forest_types.csv"), row.names = FALSE)

## ---- full river: all 12 Light transects, 1996, by Fig. 15 segment -------------------
## Lewis OFR 01-410 Appendix 1 trees (data/light_trees.csv): live canopy stems
lt <- read.csv(file.path("data", "light_trees.csv"), stringsAsFactors = FALSE)
lt <- lt[lt$live %in% c("True", TRUE) & lt$canopy %in% c("True", TRUE) & !is.na(lt$seg_no), ]
lt$cl_pub <- lab3[pub$cluster[match(lt$code, pub$species)]]
lt$cl_alg <- lab3[alg[lt$code]]
tsx <- read.csv(file.path("data", "light_transects.csv"), stringsAsFactors = FALSE)
fr <- list()
for (k in seq_len(nrow(seg))) {
  d <- lt[lt$transect == seg$transect[k] & lt$seg_no == seg$seg_no[k], ]
  if (nrow(d) < 3) next
  d <- data.frame(species = d$code, ba = d$ba_m2, cl_pub = d$cl_pub, cl_alg = d$cl_alg)
  fr[[length(fr) + 1]] <- one(d, data.frame(level = "light_segment_1996", transect = seg$transect[k], block_id = paste0(seg$transect[k], "_S", seg$seg_no[k]),
    rkm = as.numeric(tsx$rkm[match(seg$transect[k], tsx$transect)]), from_m = seg$fig_from_m[k], to_m = seg$fig_to_m[k],
    area_ha = seg$area_m2[k] / 1e4, survey = "t1", light_forest_type = seg$forest_type[k]), seg$reach[k])
}
fr <- do.call(rbind, fr); fr <- fr[fr$light_reach != "upland", ]   # one oak/pine segment
write.csv(fr, file.path("data", "light_segment_forest_types.csv"), row.names = FALSE)

## ---- trait clusters vs Darst reach ------------------------------------------------
adj_rand <- function(a, b) { tab <- table(a, b); ch <- function(x) sum(x * (x - 1) / 2)
  s <- ch(tab); sa <- ch(rowSums(tab)); sb <- ch(colSums(tab)); e <- sa * sb / ch(length(a)); mx <- (sa + sb) / 2
  if (mx == e) 1 else (s - e) / (mx - e) }
expect <- c(riverine = "Riverine", "upper tidal" = "Transition", "lower tidal" = "Tidal")
check_one <- function(x, set) do.call(rbind, lapply(c("pub", "alg"), function(w) {
  dom <- x[[paste0("dominant_", w)]]; rr <- x$light_reach
  data.frame(set = set, clusters = ifelse(w == "pub", "published", "algorithmic (current scores)"), n = nrow(x),
             agreement = mean(dom == expect[rr]), ari = adj_rand(dom, rr),
             rho_balance_vs_reach = suppressWarnings(cor(x[[paste0("rba_", w, "_tidal")]] - x[[paste0("rba_", w, "_riverine")]],
                                                         match(rr, names(expect)), method = "spearman")),
             rule_type_matches_light = if (all(is.na(x$light_forest_type))) NA else
               mean(x$forest_type_light_reach == x$light_forest_type, na.rm = TRUE),
             rule_reach_matches_light = mean(x$reach_darst == rr))
}))
bl <- ft[ft$level == "block", ]
chk <- rbind(check_one(bl, "our blocks, t1 and t2"),
             check_one(ft[ft$level == "light_segment", ], "Light segments, our trees, t1 and t2"),
             check_one(fr, "Light segments, all 12 transects, 1996"))
write.csv(chk, file.path("data", "block_forest_cluster_check.csv"), row.names = FALSE)

## ---- report ---------------------------------------------------------------------
cat("Darst 2003 forest types by block (t1 / t2):\n")
w <- reshape(bl[, c("block_id", "transect", "from_m", "survey", "light_reach", "reach_darst", "forest_type", "rba_sw", "dominant_pub")],
             idvar = c("block_id", "transect", "from_m", "light_reach"), timevar = "survey", direction = "wide")
w <- w[order(match(w$transect, c("Upper", "Middle", "Lower")), w$from_m), ]
w$rba_sw.t1 <- round(w$rba_sw.t1); w$rba_sw.t2 <- round(w$rba_sw.t2)
print(w, row.names = FALSE)
cat("\nTransects (Upper split by Light's mapped reach segments):\n")
print(ft[ft$level == "transect_part", c("block_id", "survey", "n_stems", "light_reach", "reach_darst", "forest_type", "forest_type_light_reach",
                                         "rba_sw", "rba_blh", "rba_ham", "dominant_pub", "dominant_alg")], row.names = FALSE, digits = 3)
cat("\nFull river, 1996 (Light segments): Light reach vs dominant published cluster\n"); print(table(fr$light_reach, fr$dominant_pub))
cat("rules (in Light's reach) vs Light's forest-type label:\n"); print(table(light = fr$light_forest_type, rules = fr$forest_type_light_reach))
cat("\nShare of basal area by published cluster, by transect (1996, upstream to coast):\n")
agg <- do.call(rbind, lapply(split(fr, fr$transect), function(x) data.frame(transect = x$transect[1], rkm = x$rkm[1],
  riverine = weighted.mean(x$rba_pub_riverine, x$ba_m2), transition = weighted.mean(x$rba_pub_transition, x$ba_m2),
  tidal = weighted.mean(x$rba_pub_tidal, x$ba_m2), with_cluster = weighted.mean(x$pct_ba_with_cluster, x$ba_m2))))
print(agg[order(-agg$rkm), ], row.names = FALSE, digits = 3)
print(chk, row.names = FALSE, digits = 3)
cat("\nWrote data/block_forest_types.csv, data/light_segment_forest_types.csv and data/block_forest_cluster_check.csv\n")
