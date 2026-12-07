## =============================================================================
##  BUILD data/trees.csv FROM THE FIELD WORKBOOK
## -----------------------------------------------------------------------------
##  Input : data/Trees_Unaltered.xlsx (not committed), one sheet per transect:
##            MS = Manatee Springs (Upper), TK = Turkey Island (Middle),
##            LK = Lock (Lower)
##  Output: data/trees.csv               (data contract in CLAUDE.md)
##          data/trees_build_anomalies.csv  rows that needed a judgement call
##          data/trees_build_summary.csv    counts per transect, for checking
##                                          against the manuscript's Table 1
##
##  Run from the project root:  Rscript R/build_trees_csv.R
##
##  HOW THE WORKBOOK IS READ (check these against the field protocol)
##   - A row with a species code starts a new tree.
##   - "snag" rows are standing dead at the original survey. They are kept out
##     of trees.csv, along with any extra stems listed under them.
##   - A row with a DBH but no species code (in TK, also a "trunk" row with no
##     distance) is an extra stem of the tree above it. Such a tree is flagged
##     multistem = TRUE. Its dbh1 / dbh2 are basal-area-equivalent diameters,
##     sqrt(sum of squared stem DBHs), so basal area is conserved.
##   - Marker rows (marker number, no species) are skipped.
##   - The "Revisit" column holds the resurvey DBH. A tree with a resurvey DBH
##     on any stem is a survivor; otherwise it is scored dead.
##   - The workbook does not record side (except TK: west side only), so side
##     is NA for MS and LK. It does not record whether a dead tree was found as
##     a snag or simply not found, so reloc_ambiguous is NA throughout.
##   - The workbook contains no recruits (ingrowth). Add them before analysis.
##   - Trees whose original DBH is below 10 cm are dropped by default
##     (drop_below_10cm), matching the >=10 cm canopy definition, and listed in
##     the anomalies file.
## =============================================================================

suppressPackageStartupMessages({ library(readxl) })

in_file  <- file.path("data", "Trees_Unaltered.xlsx")
out_file <- file.path("data", "trees.csv")
drop_below_10cm <- TRUE

sheets <- list(
  MS = list(transect = "Upper",  skip = 1, side = NA_character_,
            cols = c("dist", "marker", "species", "dbh1", "dbh2")),
  TK = list(transect = "Middle", skip = 2, side = "W",
            cols = c("dist", "marker", "inter_marker", "side_raw", "species", "dbh1", "dbh2")),
  LK = list(transect = "Lower",  skip = 1, side = NA_character_,
            cols = c("dist", "marker", "species", "dbh1", "dbh2"))
)

num <- function(x) suppressWarnings(as.numeric(x))
anomalies <- list()
note <- function(sheet, row, issue, detail = "")
  anomalies[[length(anomalies) + 1]] <<- data.frame(sheet = sheet, excel_row = row,
                                                    issue = issue, detail = detail)

read_sheet <- function(sh) {
  cfg <- sheets[[sh]]
  raw <- read_excel(in_file, sheet = sh, col_names = FALSE, skip = cfg$skip,
                    col_types = "text", .name_repair = "minimal")
  raw <- as.data.frame(raw)[, seq_along(cfg$cols)]
  names(raw) <- cfg$cols
  raw$excel_row <- seq_len(nrow(raw)) + cfg$skip
  for (v in c("dist", "dbh1", "dbh2")) raw[[v]] <- num(raw[[v]])
  raw$species <- trimws(tolower(raw$species))
  raw$species[raw$species %in% c("", "na")] <- NA

  trees <- list(); cur <- NULL
  flush <- function() if (!is.null(cur)) trees[[length(trees) + 1]] <<- cur
  for (i in seq_len(nrow(raw))) {
    r <- raw[i, ]
    has_dbh <- !is.na(r$dbh1) || !is.na(r$dbh2)
    is_marker <- !is.na(r$marker) && nzchar(r$marker)
    if (is_marker) {
      if (has_dbh) note(sh, r$excel_row, "DBH on a marker row; row ignored",
                        sprintf("dbh1=%s dbh2=%s", r$dbh1, r$dbh2))
      next
    }
    starts_tree <- !is.na(r$species) && r$species != "trunk"
    if (starts_tree) {
      flush()
      cur <- list(species = r$species, dist = r$dist, row = r$excel_row,
                  d1 = r$dbh1, d2 = r$dbh2)
      if (is.na(r$dist)) note(sh, r$excel_row, "tree row without distance", r$species)
    } else if (has_dbh) {
      if (is.null(cur)) { note(sh, r$excel_row, "stem row before any tree; ignored"); next }
      if (!is.na(r$dist) && !is.na(cur$dist) && abs(r$dist - cur$dist) > 0.5)
        note(sh, r$excel_row, "extra stem far from its tree",
             sprintf("stem at %.1f m, tree at %.1f m (row %d)", r$dist, cur$dist, cur$row))
      cur$d1 <- c(cur$d1, r$dbh1); cur$d2 <- c(cur$d2, r$dbh2)
    }
  }
  flush()

  out <- do.call(rbind, lapply(trees, function(t) {
    if (all(is.na(t$d1)) && any(!is.na(t$d2)))
      note(sh, t$row, "no original DBH but a resurvey DBH (possible recruit)", t$species)
    if (any(is.na(t$d1) & !is.na(t$d2)) && any(!is.na(t$d1)))
      note(sh, t$row, "a stem has a resurvey DBH but no original DBH", t$species)
    eq <- function(d) if (all(is.na(d))) NA_real_ else sqrt(sum(d^2, na.rm = TRUE))
    data.frame(transect = cfg$transect, species = t$species, dist_m = t$dist,
               side = cfg$side, dbh1 = eq(t$d1), dbh2 = eq(t$d2),
               n_stems = length(t$d1), source_row = t$row)
  }))
  out$sheet <- sh
  out
}

all_rows <- do.call(rbind, lapply(names(sheets), read_sheet))
snags <- all_rows$species %in% c("snag")
trees <- all_rows[!snags, ]

trees$status <- ifelse(is.na(trees$dbh2), "dead", "survivor")
trees$multistem <- trees$n_stems > 1
trees$reloc_ambiguous <- NA
small <- !is.na(trees$dbh1) & trees$dbh1 < 10
for (i in which(small))
  note(trees$sheet[i], trees$source_row[i], "original DBH below 10 cm",
       sprintf("%s %.1f cm%s", trees$species[i], trees$dbh1[i],
               if (drop_below_10cm) " (dropped)" else " (kept)"))
if (drop_below_10cm) trees <- trees[!small, ]
noorig <- is.na(trees$dbh1)
if (any(noorig)) trees <- trees[!noorig, ]   # listed above as possible recruits
trees$tree_id <- sprintf("%s_%04d", trees$sheet, trees$source_row)

out <- trees[, c("tree_id", "transect", "species", "dist_m", "side", "dbh1", "dbh2",
                 "status", "reloc_ambiguous", "multistem", "n_stems")]
write.csv(out, out_file, row.names = FALSE)

an <- if (length(anomalies)) do.call(rbind, anomalies) else
  data.frame(sheet = character(), excel_row = integer(), issue = character(), detail = character())
write.csv(an, file.path("data", "trees_build_anomalies.csv"), row.names = FALSE)

lev <- c("Upper", "Middle", "Lower")
smry <- do.call(rbind, lapply(lev, function(tr) {
  d <- out[out$transect == tr, ]
  data.frame(transect = tr, trees_t1 = nrow(d), survivors_t2 = sum(d$status == "survivor"),
             recruits = sum(d$status == "recruit"),
             multistem_trees = sum(d$multistem), single_stem_t1 = sum(!d$multistem),
             single_stem_survivors = sum(!d$multistem & d$status == "survivor"),
             snags_excluded = sum(all_rows$transect == tr & snags),
             n_species = length(unique(d$species)))
}))
write.csv(smry, file.path("data", "trees_build_summary.csv"), row.names = FALSE)

cat("Wrote", out_file, "with", nrow(out), "trees.\n\n")
print(smry, row.names = FALSE)
cat("\nSpecies codes:\n"); print(table(out$species, out$transect))
cat("\nAnomalies (", nrow(an), "), see data/trees_build_anomalies.csv:\n", sep = "")
print(table(an$sheet, an$issue))
