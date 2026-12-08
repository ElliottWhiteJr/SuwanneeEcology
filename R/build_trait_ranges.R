## =============================================================================
##  TOLERANCE-SCORE RANGES FROM PER-SOURCE RATINGS -> data/traits.csv min/max
## -----------------------------------------------------------------------------
##  The manuscript's Supp. Tables 2-3 give one consensus class per species and
##  axis. Where the literature disagrees, the workflow needs the plausible range
##  (shade_min/max, flood_min/max, salinity_min/max). This script derives those
##  ranges from the individual source ratings.
##
##  Input (data/, not committed):
##    traits.csv          species, shade, flood, salinity (consensus scores)
##    trait_sources.csv   one row per species x axis x source:
##                          species, trait (shade/flood/salinity), source,
##                          rating (wording as given by the source), score
##                          (optional: if blank, mapped from rating below),
##                          note (page/table, or why a rating is missing)
##                        A template with every species x axis x source and
##                        blank ratings is written on the first run.
##  Output:
##    traits.csv          *_min / *_max replaced by the range over sources
##                        (and the consensus score, so the range always
##                        contains it); consensus scores are not changed
##    trait_ranges_report.csv  per species x axis: consensus, min, max,
##                        n_sources, sources disagreeing, consensus outside the
##                        source range (flag)
##  Run from the project root:  Rscript R/build_trait_ranges.R
##
##  Theriot (1993) rates flood only, so it is not listed for shade.
##  Sources (manuscript Methods and Supp. Tables 2-3). Shade and flood: McKnight
##  et al. 1981, Theriot 1993 (cited as 1992 in the Methods), Jones et al. 2006,
##  Stoffella et al. 2010, Gilman and Watson 1994, Gilman et al. 2018, Wilhite
##  (1990 in the Methods; n.d. in Supp. Table 2). Salinity: USDA PLANTS (2013 in
##  the Methods; 2018 in Supp. Table 3) is the only source named for salinity,
##  so salinity ranges stay min = max (the EDIS fact sheets rate only aerosol,
##  i.e. salt-spray, tolerance). The open sources are coded by
##  tools/code_trait_sources.py; Theriot and Stoffella are entered by hand.
##  Rows from sources not listed for an axis below (e.g. USDA_PLANTS_extra
##  shade/anaerobic, Gilman_aerosol_extra) are kept in trait_sources.csv and
##  summarised, but do not enter the ranges.
##  A rating "A to B" (e.g. McKnight's "intermediate to intolerant") counts as
##  the range of the two classes.
## =============================================================================

sources <- list(
  shade    = c("McKnight1981", "Jones2006", "Stoffella2010", "GilmanWatson1994", "Gilman2018", "Wilhite"),
  flood    = c("McKnight1981", "Theriot1993", "Jones2006", "Stoffella2010", "GilmanWatson1994", "Gilman2018", "Wilhite"),
  salinity = c("USDA_PLANTS"))

## Wording -> score. Classes follow the manuscript: shade and flood 1 intolerant,
## 2 intermediate, 3 tolerant; salinity 1 none, 2 low, 3 medium, 4 high.
## Five-class flood systems (e.g. most / highly / moderately / weakly tolerant /
## intolerant) are collapsed as below; change here if the manuscript's coding
## differed. Matching is case-insensitive on the whole rating.
vocab <- list(
  shade = c("intolerant" = 1, "very intolerant" = 1, "shade intolerant" = 1, "full sun" = 1,
            "intermediate" = 2, "moderately tolerant" = 2, "moderate" = 2, "partial shade" = 2,
            "full sun to partial shade" = 2, "full sun, partial sun or partial shade" = 2,
            "full sun, partial sun, or partial shade" = 2,
            "tolerant" = 3, "very tolerant" = 3, "shade tolerant" = 3, "shade" = 3),
  flood = c("intolerant" = 1, "weakly tolerant" = 1, "not tolerant" = 1,
            "intermediate" = 2, "moderately tolerant" = 2, "somewhat tolerant" = 2, "moderate" = 2,
            "fairly tolerant" = 2,
            "tolerant" = 3, "highly tolerant" = 3, "most tolerant" = 3, "very tolerant" = 3),
  salinity = c("none" = 1, "poor" = 1, "low" = 2, "moderate" = 3, "medium" = 3, "good" = 4, "high" = 4))

tr <- read.csv(file.path("data", "traits.csv"), stringsAsFactors = FALSE)
## re-runs start from the USDA (manuscript) salinity score; the Darst floor
## below is applied afresh each time
if ("salinity_usda" %in% names(tr)) tr$salinity <- tr$salinity_usda
tr$salinity_usda <- NULL; tr$salinity_darst_group <- NULL
sf <- file.path("data", "trait_sources.csv")
if (!file.exists(sf)) {
  tmpl <- do.call(rbind, lapply(names(sources), function(a)
    expand.grid(species = tr$species, trait = a, source = sources[[a]], stringsAsFactors = FALSE)))
  tmpl$rating <- ""; tmpl$score <- NA; tmpl$note <- ""
  tmpl <- tmpl[order(tmpl$species, tmpl$trait, tmpl$source), ]
  write.csv(tmpl, sf, row.names = FALSE, na = "")
  cat("Wrote template", sf, "(", nrow(tmpl), "rows ) - enter each source's rating; leave blank if the source does not rate the species\n")
}
s <- read.csv(sf, stringsAsFactors = FALSE, na.strings = c("", "NA"))
stopifnot(all(s$trait %in% names(vocab)), all(s$species %in% tr$species))
s$used <- mapply(function(a, src) src %in% sources[[a]], s$trait, s$source)

## map wording to scores where score is blank; "A to B" gives lo = min, hi = max
map1 <- function(a, k) if (is.na(k) || !nzchar(k)) NA else unname(vocab[[a]][k])
lohi <- t(mapply(function(a, r) {
  if (is.na(r)) return(c(NA, NA))
  parts <- trimws(strsplit(tolower(trimws(r)), " to ", fixed = TRUE)[[1]])
  if (length(parts) == 2 && grepl("ly$", parts[1]) && grepl("tolerant", parts[2]))
    parts[1] <- paste(parts[1], "tolerant")            # "moderately to weakly tolerant"
  v <- if (!is.na(m <- map1(a, tolower(trimws(r))))) m else sapply(parts, function(p) map1(a, p))
  if (anyNA(v)) c(NA, NA) else range(v)
}, s$trait, s$rating))
s$lo <- ifelse(is.na(s$score), lohi[, 1], s$score)
s$hi <- ifelse(is.na(s$score), lohi[, 2], s$score)
unmapped <- !is.na(s$rating) & is.na(s$lo) & s$used
if (any(unmapped)) {
  cat("\nRatings with no mapping (add to `vocab` or fill `score`):\n")
  print(unique(s[unmapped, c("trait", "source", "rating")]), row.names = FALSE)
}
rated <- s[!is.na(s$lo) & s$used, ]

rep <- do.call(rbind, lapply(names(vocab), function(a) {
  do.call(rbind, lapply(tr$species, function(sp) {
    r <- rated[rated$species == sp & rated$trait == a, ]
    cons <- tr[[a]][tr$species == sp]
    if (!nrow(r)) return(data.frame(species = sp, trait = a, consensus = cons, min = cons, max = cons,
                                    n_sources = 0, disagreeing = "", consensus_outside = FALSE))
    dis <- r$lo != cons | r$hi != cons
    data.frame(species = sp, trait = a, consensus = cons,
               min = min(c(r$lo, cons)), max = max(c(r$hi, cons)), n_sources = nrow(r),
               disagreeing = paste(ifelse(r$lo[dis] == r$hi[dis], sprintf("%s=%g", r$source[dis], r$lo[dis]),
                                          sprintf("%s=%g-%g", r$source[dis], r$lo[dis], r$hi[dis])), collapse = "; "),
               consensus_outside = cons < min(r$lo) || cons > max(r$hi))
  }))
}))
write.csv(rep, file.path("data", "trait_ranges_report.csv"), row.names = FALSE)
for (a in names(vocab)) {
  x <- rep[rep$trait == a, ]
  tr[[paste0(a, "_min")]] <- x$min[match(tr$species, x$species)]
  tr[[paste0(a, "_max")]] <- x$max[match(tr$species, x$species)]
}
## Darst et al. 2002 (WRIR 02-4027, table 13) field groups as MINIMUM salinity
## scores. The groups say where species grow: "none" = upper tidal but not
## lower tidal swamps; "low" = lower tidal only upstream of Gopher River;
## "high" = lower tidal downstream of Gopher River, on surface soils of about
## 4.5 mmhos/cm (Light et al. 2002, table 11), USDA's "medium" band. So the
## floor is none 1, low 2, high 3 (CFF_DARST_HIGH=4 maps "high" to 4).
## A species growing in salty soil is at least that tolerant; where USDA rates
## it lower, the score is raised. CFF_SALINITY_FLOOR=none keeps USDA alone.
darst_group <- c(cravir = "none", salcar = "none",
                 cepocc = "low", gleaqu = "low", liqsty = "low", plaaqu = "low",
                 acerub = "high", diovir = "high", junsil = "high", myrcer = "high", perpal = "high",
                 sabpal = "high", taxdis = "high", ulmame = "high")
darst_floor <- c(none = 1, low = 2, high = as.numeric(Sys.getenv("CFF_DARST_HIGH", "3")))
tr$salinity_usda <- tr$salinity
tr$salinity_darst_group <- unname(darst_group[tr$species])
if (Sys.getenv("CFF_SALINITY_FLOOR", "darst") != "none") {
  fl <- unname(darst_floor[tr$salinity_darst_group]); fl[is.na(fl)] <- 1
  raised <- tr$species[fl > tr$salinity]
  tr$salinity <- pmax(tr$salinity, fl)
  tr$salinity_min <- pmax(tr$salinity_min, fl); tr$salinity_max <- pmax(tr$salinity_max, tr$salinity)
  cat(sprintf("\nDarst 2002 field groups as minimum salinity scores (high = %g): raised %d species: %s\n",
              darst_floor[["high"]], length(raised), paste(raised, collapse = ", ")))
}
stopifnot(with(tr, shade_min <= shade & shade <= shade_max, flood_min <= flood & flood <= flood_max,
               salinity_min <= salinity & salinity <= salinity_max))
write.csv(tr, file.path("data", "traits.csv"), row.names = FALSE)

cat("\nRatings entered:", nrow(rated), "of", nrow(s), "rows\n")
print(do.call(rbind, lapply(split(rep, rep$trait), function(x) data.frame(
  trait = x$trait[1], species_with_sources = sum(x$n_sources > 0), species_with_range = sum(x$max > x$min),
  consensus_outside_sources = sum(x$consensus_outside)))), row.names = FALSE)
if (any(rep$consensus_outside)) {
  cat("\nConsensus class lies outside every source's rating (check coding):\n")
  print(rep[rep$consensus_outside, c("species", "trait", "consensus", "min", "max", "disagreeing")], row.names = FALSE)
}
ex <- s[!s$used & !is.na(s$lo), ]
if (nrow(ex)) {
  cat("\nSupplementary sources (not used in ranges): agreement with consensus\n")
  ex$cons <- mapply(function(sp, a) tr[[a]][tr$species == sp], ex$species, ex$trait)
  print(aggregate(cbind(n = 1, agree = ex$lo <= ex$cons & ex$cons <= ex$hi) ~ source + trait, ex, sum), row.names = FALSE)
}
cat("Wrote data/traits.csv (ranges) and data/trait_ranges_report.csv\n")
