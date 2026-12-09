## Range-position table: species at or beyond a range limit by Little's maps or FIA, with 1996 abundance.
## Rscript R/build_range_table.R [demog_dir = cff_outputs/species_demog] [fia_dir = cff_outputs/fia]
## Writes <demog_dir>/range_table.csv and range_table.html. Run from the repository root.
arg <- function(i, def) { a <- commandArgs(TRUE); if (length(a) >= i && nzchar(a[i])) a[i] else def }
dd <- arg(1, "cff_outputs/species_demog"); fd <- arg(2, "cff_outputs/fia")
ex <- parse("R/species_demography_figs.R")
for (e in ex) if (is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("sp_name"))) eval(e)
rp <- readRDS(file.path(dd, "demog.rds"))$rp
fi <- read.csv(file.path(fd, "fia_range_position.csv"), stringsAsFactors = FALSE)
d <- merge(rp, fi[, c("code", "fia_edge", "f_local", "dist_absent_km", "dir_absent", "exp_near")], all.x = TRUE)
lcl <- ifelse(grepl("beyond", d$edge4), "beyond",
       ifelse(grepl("at limit", d$edge4), "at limit", ifelse(grepl("near", d$edge4), "near", "interior")))
lcl[is.na(d$dist_limit_km)] <- "not mapped"
fcl <- ifelse(is.na(d$fia_edge), "not tallied", sub(" \\(.*", "", d$fia_edge))
fcl[fcl == "too sparse in FIA to place"] <- "too sparse"; fcl[fcl == "near limit"] <- "near"; fcl[fcl == "interior"] <- "interior"
d$lcl <- lcl; d$fcl <- fcl
keep <- (d$lcl %in% c("beyond", "at limit") | d$fcl %in% c("beyond", "at limit"))
d <- d[keep, ]
km <- function(x, dir) ifelse(is.na(x), "", ifelse(x > 300, "> 300 km", paste0(round(x), " km ", dir)))
d$ltxt <- ifelse(d$lcl == "beyond", paste0("beyond (", round(d$dist_in_km), " km out)"),
          paste0(d$lcl, ifelse(d$lcl %in% c("at limit", "near"), paste0(", ", km(d$dist_limit_km, d$limit_dir)), "")))
d$ltxt[d$code == "frapro"] <- "at limit (small range part)"
d$ftxt <- ifelse(d$fcl %in% c("at limit", "near"), paste0(d$fcl, ", ", km(d$dist_absent_km, d$dir_absent)),
          ifelse(d$fcl == "beyond", sprintf("none &le; 50 km (%.1f expected)", d$exp_near), d$fcl))
both <- function(x) x %in% c("beyond", "at limit")
d$ag <- ifelse(both(d$lcl) & both(d$fcl), "both", ifelse(both(d$lcl), "Little only", ifelse(both(d$fcl), "FIA only", "&mdash;")))
d$ag[d$ag == "Little only" & d$fcl %in% c("not tallied", "not recorded by FIA", "too sparse")] <- "Little (FIA n/a)"
d <- d[order(-both(d$lcl) - both(d$fcl), -d$light_stems), ]
share <- ifelse(is.na(d$f_local), "&mdash;", sprintf("%.1f%%", 100 * d$f_local))
hd <- '<table class="ms"><caption>Species at or beyond the edge of their mapped range (Little 1971&ndash;78) or of their FIA (2012&ndash;present) distribution, with their abundance in the 1996 survey. Distances run from the study-area centre to the nearest non-coastal edge of the mapped range (Little) or to the nearest well-sampled land point with no FIA record (FIA). Local share = FIA plots within 50 km (n = 175) holding the species. Species near or inside the limit in both sources are omitted.</caption>
<thead><tr><th rowspan="2" class="l">Species</th><th colspan="2" class="span">1996 stems</th><th rowspan="2" class="l">Little range map</th><th rowspan="2" class="l">FIA sampled absence</th><th rowspan="2">FIA local<br>share</th><th rowspan="2">At/beyond<br>limit in</th></tr>
<tr><th>12 transects</th><th>Resurvey</th></tr></thead><tbody>'
rows <- sprintf('<tr><td class="l"><i>%s</i></td><td>%d</td><td>%d</td><td class="l">%s</td><td class="l">%s</td><td>%s</td><td>%s</td></tr>',
  sp_name[d$code], as.integer(d$light_stems), as.integer(d$res_stems), d$ltxt, d$ftxt, share, d$ag)
writeLines(c(hd, rows, "</tbody></table>"), file.path(dd, "range_table.html"))
write.csv(data.frame(species = sp_name[d$code], code = d$code, stems_light = d$light_stems, stems_resurvey = d$res_stems,
  little = gsub("&[a-z]+;", "", d$ltxt), fia = gsub("&le;", "<=", d$ftxt), fia_local_share = d$f_local, edge_in = gsub("&mdash;", "", d$ag)),
  file.path(dd, "range_table.csv"), row.names = FALSE)
print(d[, c("code", "ltxt", "ftxt", "ag", "light_stems", "res_stems")])
