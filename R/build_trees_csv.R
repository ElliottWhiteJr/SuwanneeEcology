## =============================================================================
##  BUILD data/trees.csv
## -----------------------------------------------------------------------------
##  Inputs (not committed):
##    data/newDBH.csv           the analysis dataset behind the manuscript's
##                              Table 1: Site (MS/TK/LK), Species, Original
##                              (DBH t1), Revisit (DBH t2), New (recruit DBH).
##                              AUTHORITATIVE for species, DBH and fate.
##    data/Trees_Unaltered.xlsx the field workbook (sheets MS, TK, LK), used
##                              ONLY to recover each tree's distance along the
##                              transect (and side at TK).
##  Outputs:
##    data/trees.csv                  data contract in CLAUDE.md
##    data/trees_build_anomalies.csv  trees that needed a judgement call
##    data/trees_build_summary.csv    counts per transect (check vs Table 1)
##
##  Run from the project root:  Rscript R/build_trees_csv.R
##
##  MATCHING. A tree in newDBH.csv is matched to a workbook stem with the same
##  transect, species, original DBH and revisit DBH (0.1 cm). Where several
##  trees share identical values, they are paired with the identical stems in
##  workbook order; because the trees are indistinguishable, any pairing gives
##  the same data. Trees with no exact match get dist_m = NA and are listed in
##  the anomalies file. Recruits have no position in either input, so their
##  dist_m is NA until resurvey positions are supplied (recruit_positions_csv).
##
##  OTHER RULES
##   - status: recruit if only "New" is filled; survivor if "Revisit" is
##     filled; otherwise dead. dbh2 = Revisit, or New for recruits.
##   - Trees with an original DBH below 10 cm are dropped (one at TK), which
##     reproduces the Table 1 counts.
##   - multistem = FALSE for every tree: newDBH.csv is already the manuscript's
##     analysis set. wb_multistem records whether the matched workbook stem
##     belonged to a multi-stem entry, for reference.
##   - reloc_ambiguous = NA (not recorded).
## =============================================================================

suppressPackageStartupMessages({ library(readxl) })

new_file <- file.path("data", "newDBH.csv")
wb_file  <- file.path("data", "Trees_Unaltered.xlsx")
out_file <- file.path("data", "trees.csv")
recruit_positions_csv <- file.path("data", "recruit_positions.csv")  # optional:
## tree_id, dist_m, side  (tree_id as written to trees.csv, e.g. "LK_R005")

site_info <- list(
  MS = list(transect = "Upper",  skip = 1, side = NA_character_,
            cols = c("dist", "marker", "species", "dbh1", "dbh2")),
  TK = list(transect = "Middle", skip = 2, side = "W",
            cols = c("dist", "marker", "inter_marker", "side_raw", "species", "dbh1", "dbh2")),
  LK = list(transect = "Lower",  skip = 1, side = NA_character_,
            cols = c("dist", "marker", "species", "dbh1", "dbh2"))
)
num <- function(x) suppressWarnings(as.numeric(x))
key <- function(sp, d1, d2) paste(sp, sprintf("%.1f", d1), ifelse(is.na(d2), "NA", sprintf("%.1f", d2)))

## ---- workbook stems with their positions ------------------------------------
wb_stems <- function(sh) {
  cfg <- site_info[[sh]]
  raw <- as.data.frame(read_excel(wb_file, sheet = sh, col_names = FALSE, skip = cfg$skip,
                                  col_types = "text", .name_repair = "minimal"))[, seq_along(cfg$cols)]
  names(raw) <- cfg$cols
  raw$excel_row <- seq_len(nrow(raw)) + cfg$skip
  for (v in c("dist", "dbh1", "dbh2")) raw[[v]] <- num(raw[[v]])
  raw$species <- trimws(tolower(raw$species)); raw$species[raw$species %in% c("", "na")] <- NA
  out <- list(); cur <- NULL
  for (i in seq_len(nrow(raw))) {
    r <- raw[i, ]
    if (!is.na(r$marker) && nzchar(r$marker)) next
    if (!is.na(r$species) && r$species != "trunk")
      cur <- list(species = r$species, dist = r$dist, row = r$excel_row, n = 0)
    if (is.null(cur) || (is.na(r$dbh1) && is.na(r$dbh2))) next
    out[[length(out) + 1]] <- data.frame(species = cur$species,
      dist = if (is.na(r$dist)) cur$dist else r$dist, entry_row = cur$row,
      excel_row = r$excel_row, dbh1 = r$dbh1, dbh2 = r$dbh2)
  }
  s <- do.call(rbind, out)
  s$wb_multistem <- ave(s$entry_row, s$entry_row, FUN = length) > 1
  s$site <- sh
  s
}
stems <- do.call(rbind, lapply(names(site_info), wb_stems))
stems <- stems[!is.na(stems$dbh1) & stems$species != "snag", ]
stems$key <- paste(stems$site, key(stems$species, stems$dbh1, stems$dbh2))
stems$used <- FALSE

## ---- the analysis dataset -----------------------------------------------------
nd <- read.csv(new_file, stringsAsFactors = FALSE, na.strings = c("", "NA"))
nd <- nd[!is.na(nd$Site) & nzchar(nd$Site), ]
nd$Species <- trimws(tolower(nd$Species))
stopifnot(all(nd$Site %in% names(site_info)),
          all(!is.na(nd$Original) | !is.na(nd$New)),
          all(is.na(nd$Original) | is.na(nd$New)))
nd$status <- ifelse(is.na(nd$Original), "recruit", ifelse(is.na(nd$Revisit), "dead", "survivor"))
nd$dbh1 <- nd$Original
nd$dbh2 <- ifelse(nd$status == "recruit", nd$New, nd$Revisit)
nd$transect <- vapply(nd$Site, function(s) site_info[[s]]$transect, "")
nd$side <- vapply(nd$Site, function(s) site_info[[s]]$side, "")
nd$tree_id <- ave(seq_len(nrow(nd)), nd$Site, nd$status == "recruit", FUN = seq_along)
nd$tree_id <- ifelse(nd$status == "recruit", sprintf("%s_R%03d", nd$Site, nd$tree_id),
                     sprintf("%s_%04d", nd$Site, nd$tree_id))

anom <- list()
note <- function(id, issue, detail = "") anom[[length(anom) + 1]] <<- data.frame(tree_id = id, issue = issue, detail = detail)

nd$dist_m <- NA_real_; nd$wb_row <- NA_integer_; nd$wb_multistem <- NA
for (i in which(nd$status != "recruit")) {
  k <- paste(nd$Site[i], key(nd$Species[i], nd$dbh1[i], nd$Revisit[i]))
  j <- which(stems$key == k & !stems$used)[1]
  if (is.na(j)) {
    note(nd$tree_id[i], "no workbook stem with the same species and DBHs; position unknown",
         sprintf("%s %s t1=%.1f t2=%s", nd$Site[i], nd$Species[i], nd$dbh1[i],
                 ifelse(is.na(nd$Revisit[i]), "dead", sprintf("%.1f", nd$Revisit[i]))))
    next
  }
  stems$used[j] <- TRUE
  nd$dist_m[i] <- stems$dist[j]; nd$wb_row[i] <- stems$excel_row[j]
  nd$wb_multistem[i] <- stems$wb_multistem[j]
}

## optional recruit positions
if (file.exists(recruit_positions_csv)) {
  rp <- read.csv(recruit_positions_csv, stringsAsFactors = FALSE)
  m <- match(rp$tree_id, nd$tree_id)
  stopifnot(!anyNA(m), all(nd$status[m] == "recruit"))
  nd$dist_m[m] <- rp$dist_m
  if ("side" %in% names(rp)) nd$side[m] <- rp$side
}
n_rec_nopos <- sum(nd$status == "recruit" & is.na(nd$dist_m))
if (n_rec_nopos) note(sprintf("(%d recruits)", n_rec_nopos), "recruit position not recorded",
                      "segment-level analyses will use survivors only at t2")

small <- !is.na(nd$dbh1) & nd$dbh1 < 10
for (i in which(small)) note(nd$tree_id[i], "original DBH below 10 cm; dropped",
                             sprintf("%s %.1f cm", nd$Species[i], nd$dbh1[i]))
nd <- nd[!small, ]

nd$species <- nd$Species
nd$multistem <- FALSE
nd$reloc_ambiguous <- NA
out <- nd[, c("tree_id", "transect", "species", "dist_m", "side", "dbh1", "dbh2",
              "status", "reloc_ambiguous", "multistem", "wb_multistem", "wb_row")]
write.csv(out, out_file, row.names = FALSE)
an <- if (length(anom)) do.call(rbind, anom) else data.frame(tree_id = character(), issue = character(), detail = character())
write.csv(an, file.path("data", "trees_build_anomalies.csv"), row.names = FALSE)

lev <- c("Upper", "Middle", "Lower")
smry <- do.call(rbind, lapply(lev, function(tr) {
  d <- out[out$transect == tr, ]
  data.frame(transect = tr,
             trees_t1 = sum(d$status != "recruit"), survivors = sum(d$status == "survivor"),
             recruits = sum(d$status == "recruit"),
             t1_trees_with_position = sum(d$status != "recruit" & !is.na(d$dist_m)),
             recruits_with_position = sum(d$status == "recruit" & !is.na(d$dist_m)),
             species_t1 = length(unique(d$species[d$status != "recruit"])),
             wb_multistem_matches = sum(d$wb_multistem %in% TRUE))
}))
write.csv(smry, file.path("data", "trees_build_summary.csv"), row.names = FALSE)

cat("Wrote", out_file, "with", nrow(out), "trees.\n\n"); print(smry, row.names = FALSE)
cat("\nAnomalies (", nrow(an), "), see data/trees_build_anomalies.csv:\n", sep = ""); print(an, row.names = FALSE)
