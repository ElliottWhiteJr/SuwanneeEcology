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
##  Sources (manuscript Methods and Supp. Tables 2-3). Shade and flood: McKnight
##  et al. 1981, Theriot 1993 (cited as 1992 in the Methods), Jones et al. 2006,
##  Stoffella et al. 2010, Gilman and Watson 1994, Gilman et al. 2018, Wilhite
##  (1990 in the Methods; n.d. in Supp. Table 2). Salinity: USDA PLANTS (2013 in
##  the Methods; 2018 in Supp. Table 3) is the only source named for salinity,
##  so salinity ranges stay min = max unless other salinity ratings are added
##  (e.g. the soil-salt tolerance in the Gilman fact sheets).
## =============================================================================

sources <- list(
  shade    = c("McKnight1981", "Theriot1993", "Jones2006", "Stoffella2010", "GilmanWatson1994", "Gilman2018", "Wilhite"),
  flood    = c("McKnight1981", "Theriot1993", "Jones2006", "Stoffella2010", "GilmanWatson1994", "Gilman2018", "Wilhite"),
  salinity = c("USDA_PLANTS", "GilmanWatson1994", "Gilman2018"))

## Wording -> score. Classes follow the manuscript: shade and flood 1 intolerant,
## 2 intermediate, 3 tolerant; salinity 1 none, 2 low, 3 medium, 4 high.
## Five-class flood systems (e.g. most / highly / moderately / weakly tolerant /
## intolerant) are collapsed as below; change here if the manuscript's coding
## differed. Matching is case-insensitive on the whole rating.
vocab <- list(
  shade = c("intolerant" = 1, "very intolerant" = 1, "shade intolerant" = 1, "full sun" = 1,
            "intermediate" = 2, "moderately tolerant" = 2, "moderate" = 2, "partial shade" = 2,
            "tolerant" = 3, "very tolerant" = 3, "shade tolerant" = 3, "shade" = 3),
  flood = c("intolerant" = 1, "weakly tolerant" = 1, "not tolerant" = 1,
            "intermediate" = 2, "moderately tolerant" = 2, "somewhat tolerant" = 2, "moderate" = 2,
            "tolerant" = 3, "highly tolerant" = 3, "most tolerant" = 3, "very tolerant" = 3),
  salinity = c("none" = 1, "poor" = 1, "low" = 2, "moderate" = 3, "medium" = 3, "good" = 4, "high" = 4))

tr <- read.csv(file.path("data", "traits.csv"), stringsAsFactors = FALSE)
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

## map wording to scores where score is blank
key <- tolower(trimws(s$rating))
mapped <- mapply(function(a, k) if (is.na(k)) NA else unname(vocab[[a]][k]), s$trait, key)
unmapped <- !is.na(s$rating) & is.na(s$score) & is.na(mapped)
if (any(unmapped)) {
  cat("\nRatings with no mapping (add to `vocab` or fill `score`):\n")
  print(unique(s[unmapped, c("trait", "source", "rating")]), row.names = FALSE)
}
s$score <- ifelse(is.na(s$score), mapped, s$score)
rated <- s[!is.na(s$score), ]

rep <- do.call(rbind, lapply(names(vocab), function(a) {
  do.call(rbind, lapply(tr$species, function(sp) {
    r <- rated[rated$species == sp & rated$trait == a, ]
    cons <- tr[[a]][tr$species == sp]
    if (!nrow(r)) return(data.frame(species = sp, trait = a, consensus = cons, min = cons, max = cons,
                                    n_sources = 0, disagreeing = "", consensus_outside = FALSE))
    data.frame(species = sp, trait = a, consensus = cons,
               min = min(c(r$score, cons)), max = max(c(r$score, cons)), n_sources = nrow(r),
               disagreeing = paste(sprintf("%s=%g", r$source[r$score != cons], r$score[r$score != cons]), collapse = "; "),
               consensus_outside = cons < min(r$score) || cons > max(r$score))
  }))
}))
write.csv(rep, file.path("data", "trait_ranges_report.csv"), row.names = FALSE)
for (a in names(vocab)) {
  x <- rep[rep$trait == a, ]
  tr[[paste0(a, "_min")]] <- x$min[match(tr$species, x$species)]
  tr[[paste0(a, "_max")]] <- x$max[match(tr$species, x$species)]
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
cat("Wrote data/traits.csv (ranges) and data/trait_ranges_report.csv\n")
