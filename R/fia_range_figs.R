## FIA vs Little range position: maps, comparison, and the rarity / mortality tests redone with FIA classes.
## Figures D8-D9. Rscript R/fia_range_figs.R [fia_dir = cff_outputs/fia] [ranges_dir = cff_outputs/ranges] [demog_dir = cff_outputs/species_demog]
## Run from the repository root after R/build_fia_ranges.R and R/species_demography.R. CFF_NOCAP=1 as in R/species_demography_figs.R.
suppressPackageStartupMessages({ library(sf); library(ggplot2); library(ggrepel); library(patchwork); library(glmmTMB) })
source(file.path("R", "palette.R"))   # shared colour-blind-safe palette
sf_use_s2(FALSE)
arg <- function(i, def) { a <- commandArgs(TRUE); if (length(a) >= i && nzchar(a[i])) a[i] else def }
fd <- arg(1, "cff_outputs/fia"); rdir <- arg(2, "cff_outputs/ranges"); dd <- arg(3, "cff_outputs/species_demog")
F <- readRDS(file.path(fd, "fia_ranges.rds")); res <- F$res; L <- readRDS(file.path(rdir, "ranges.rds")); D <- readRDS(file.path(dd, "demog.rds"))
FONT <- "Liberation Sans"
sp_name <- c(acerub="Acer rubrum", frapro="Fraxinus profunda", nysbif="Nyssa biflora", quelau="Quercus laurifolia",
  taxdis="Taxodium distichum", ulmame="Ulmus americana", betnig="Betula nigra", caraqu="Carya aquatica",
  cepocc="Cephalanthus occidentalis", fracar="Fraxinus caroliniana", gleaqu="Gleditsia aquatica", plaaqu="Planera aquatica",
  quelyr="Quercus lyrata", liqsty="Liquidambar styraciflua", nysaqu="Nyssa aquatica", magvir="Magnolia virginiana",
  sabpal="Sabal palmetto", myrcer="Myrica cerifera", carcar="Carpinus caroliniana", cargla="Carya glabra", cellae="Celtis laevigata",
  cyrrac="Cyrilla racemiflora", diovir="Diospyros virginiana", ilecas="Ilex cassine", ileopa="Ilex opaca",
  junsil="Juniperus silicicola", nyssyl="Nyssa sylvatica", ostvir="Ostrya virginiana", perpal="Persea palustris", pintae="Pinus taeda",
  quenig="Quercus nigra", quevir="Quercus virginiana", salcar="Salix caroliniana", salnig="Salix nigra", ulmala="Ulmus alata",
  ulmcra="Ulmus crassifolia")
th <- theme_classic(base_size = 10.5, base_family = FONT) +
  theme(plot.title = element_text(face = "bold", size = 11), axis.title = element_text(face = "bold", size = 9.5),
        axis.text = element_text(colour = "black", size = 8.8), plot.tag = element_text(face = "bold", size = 12),
        legend.title = element_text(face = "bold", size = 9), legend.text = element_text(size = 8.8),
        strip.background = element_blank(), plot.caption = element_text(size = 7.8, hjust = 0, colour = "grey20"))
save <- function(g, f, w, h) { d <- dd; if (Sys.getenv("CFF_NOCAP") == "1") { d <- file.path(dd, "nocap"); dir.create(d, FALSE); g <- if (inherits(g, "patchwork")) (g & theme(plot.caption = element_blank())) + plot_annotation(theme = theme(plot.caption = element_blank())) else g + labs(caption = NULL) }; ggsave(file.path(d, f), g, width = w, height = h, dpi = 220, device = ragg::agg_png, bg = "white") }
CL <- c("beyond (no FIA record within 50 km)" = CFF_ORD[[4]], "at limit (sampled absence ≤ 50 km)" = CFF_ORD[[2]],
        "near limit (50–150 km)" = CFF_ORD[[1]], "interior (> 150 km)" = "#e3e3e3", "too sparse in FIA to place" = "#fff2cc", "not recorded by FIA" = "white")
res <- res[res$code != "nyssyl" | TRUE, ]
## ---- Figure D8: FIA occurrences with Little's range outline ----
show <- res$code[res$fia_edge %in% names(CL)[1:3] | res$little_edge %in% c("outside mapped range", "at range limit (≤ 50 km or small outlier)")]
show <- setdiff(show, "nyssyl")
show <- show[order(factor(res$fia_edge[match(show, res$code)], names(CL)), res$dist_absent_km[match(show, res$code)])]
states <- st_as_sf(maps::map("state", plot = FALSE, fill = TRUE)); st_crs(states) <- 4326
bb <- c(xmin = -88.6, xmax = -78.4, ymin = 24.4, ymax = 35.3)
plab <- function(s) { x <- res[res$code == s, ]
  fia <- if (x$n_plots == 0) "FIA: not tallied" else if (x$fia_edge == "too sparse in FIA to place") sprintf("FIA: %d plots, too sparse", x$n_plots) else if (x$n_near == 0) sprintf("FIA: none within 50 km (%.1f expected)", x$exp_near) else
    sprintf("FIA: absent %.0f km %s; %.0f%% of local plots", x$dist_absent_km, x$dir_absent, 100 * x$f_local)
  lit <- if (is.na(x$in_range)) "Little: not mapped" else if (x$in_range == 0) sprintf("Little: %.0f km beyond map", x$dist_in_km) else
    sprintf("Little: limit %.0f km %s", x$little_dist_km, x$little_dir)
  sprintf("%s\n%s\n%s", sp_name[s], fia, lit) }
labs_ <- setNames(sapply(show, plab), show)
occ <- do.call(rbind, lapply(show, function(s) if (nrow(F$occ[[s]])) data.frame(code = s, F$occ[[s]]) else NULL))
occ$panel <- factor(labs_[occ$code], labs_)
lit <- do.call(rbind, lapply(show, function(s) if (!is.null(L$geoms[[s]])) {
  g <- suppressWarnings(st_crop(st_make_valid(st_transform(L$geoms[[s]], 4326)), bb))
  if (!length(g) || all(st_is_empty(g))) NULL else st_sf(code = s, geometry = st_union(g)) }))
lit$panel <- factor(labs_[lit$code], labs_)
allp <- F$loc; site <- st_transform(L$site, 4326)
g8 <- ggplot() + geom_sf(data = states, fill = "grey98", colour = "grey75", linewidth = 0.2) +
  geom_sf(data = lit, fill = CFF_CAT[["blue"]], alpha = 0.12, colour = CFF_CAT[["blue"]], linewidth = 0.35, linetype = "dashed") +
  geom_point(data = occ, aes(LON, LAT), size = 0.35, colour = CFF_CAT[["aqua"]], alpha = 0.7) +
  geom_sf(data = site, shape = 21, size = 1.4, fill = CFF_CAT[["yellow"]], colour = "black", stroke = 0.3) +
  facet_wrap(~ panel, ncol = 4, drop = FALSE) +
  coord_sf(xlim = bb[c("xmin", "xmax")], ylim = bb[c("ymin", "ymax")], expand = FALSE) +
  labs(x = NULL, y = NULL, title = "FIA plot records (2012–present) against Little's mapped ranges",
       caption = sprintf("Red dots = forested FIA plots (FL, GA, AL, SC; measured %d or later; coordinates perturbed ≤ 1.6 km) with a live stem of the species. Dashed blue = Little's range. Yellow = Light et al.'s transects.\nFIA limit = distance from the study-area centre to the nearest land point with ≥ %d forested plots within %d km and none holding the species although ≥ 3 were expected at its typical frequency (a sampled absence).\nLocal share = plots within 50 km (n = %d) holding the species.\nFIA does not tally Forestiera acuminata, Ilex decidua, Cornus foemina, Viburnum obovatum or Crataegus flava / viridis. The four-state extent caps distances to the north and west.",
         F$YR0, F$MIN_PLOTS, F$R_KM, F$n_near_total)) +
  th + theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(),
             strip.text = element_text(size = 7.3, lineheight = 0.95), panel.border = element_rect(fill = NA, colour = "grey60", linewidth = 0.3))
save(g8, "fD8_fia_vs_little_maps.png", 12.5, 3.2 * ceiling(length(show) / 4) + 1.6)

## ---- Figure D9: the two sources compared, and the tests redone with FIA classes ----
rq <- res[res$code != "nyssyl" & res$fia_edge %in% names(CL)[1:4], ]
rq$lit_sd <- ifelse(is.na(rq$in_range), NA, ifelse(rq$in_range == 0, -rq$dist_in_km, pmin(rq$little_dist_km, 330)))
rq$fia_sd <- ifelse(rq$n_near == 0, -25, pmin(rq$dist_absent_km, 330))
rq$fia_edge <- factor(rq$fia_edge, names(CL)); rq$lab <- sp_name[rq$code]
d9a <- ggplot(rq, aes(lit_sd, fia_sd)) + geom_abline(colour = "grey70", linetype = "dashed") +
  annotate("rect", xmin = -Inf, xmax = 50, ymin = -Inf, ymax = 50, fill = "grey93") +
  geom_point(aes(fill = fia_edge), shape = 21, size = 3, colour = "grey20") +
  geom_text_repel(aes(label = lab), family = FONT, fontface = "italic", size = 2.5, max.overlaps = 50, seed = 5, segment.size = 0.2) +
  scale_x_continuous(trans = scales::pseudo_log_trans(sigma = 20), breaks = c(-700, -100, -20, 0, 20, 50, 150, 300), labels = c("−700", "−100", "−20", "0", "20", "50", "150", "≥ 300")) +
  scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 20), breaks = c(-25, 0, 20, 50, 150, 300), labels = c("none ≤ 50 km", "0", "20", "50", "150", "≥ 300")) +
  scale_fill_manual(values = CL, name = "FIA class", drop = TRUE) +
  labs(x = "Little: distance to mapped limit (km; negative = beyond map)", y = "FIA: distance to nearest sampled absence (km)", tag = "A",
       title = "Little (1971–78) vs FIA (2012–present)") + th + theme(legend.position = "bottom") + guides(fill = guide_legend(ncol = 1))
## agreement
lit_edge <- rq$lit_sd <= 50; fia_edge <- rq$fia_sd <= 50
agree <- table(Little = ifelse(lit_edge, "at/beyond", "not"), FIA = ifelse(fia_edge, "at/beyond", "not"), useNA = "ifany")
print(agree)
## rarity vs FIA class (Light stems)
lt <- read.csv("data/light_trees.csv"); lt <- lt[lt$live %in% c("True", "TRUE", TRUE), ]; ls_ <- table(lt$code)
rq$light_stems <- as.vector(ls_[rq$code]); rq$light_stems[is.na(rq$light_stems)] <- 0
e <- rq$fia_sd <= 50
w_obs <- median(log1p(rq$light_stems[e])) - median(log1p(rq$light_stems[!e]))
w_null <- replicate(9999, { x <- sample(e); median(log1p(rq$light_stems[x])) - median(log1p(rq$light_stems[!x])) })
p_rare <- (1 + sum(abs(w_null) >= abs(w_obs))) / 10000
rho_f <- cor(rq$f_local, log1p(rq$light_stems), method = "spearman")
p_rho <- (1 + sum(abs(replicate(9999, cor(sample(rq$f_local), log1p(rq$light_stems), method = "spearman"))) >= abs(rho_f))) / 10000
cat(sprintf("FIA edge vs interior: median Light stems %.0f vs %.0f, perm p %.3f; rho(local FIA share, Light stems) %.2f p %.4f\n",
            median(rq$light_stems[e]), median(rq$light_stems[!e]), p_rare, rho_f, p_rho))
d9b <- ggplot(rq, aes(100 * f_local, light_stems + 1)) + geom_point(aes(fill = fia_edge), shape = 21, size = 3, colour = "grey20") +
  geom_text_repel(aes(label = lab), family = FONT, fontface = "italic", size = 2.5, max.overlaps = 50, seed = 6, segment.size = 0.2) +
  scale_x_continuous(trans = scales::pseudo_log_trans(sigma = 1), breaks = c(0, 1, 2, 5, 10, 20, 50)) +
  scale_y_log10(breaks = c(1, 2, 6, 11, 31, 101, 301), labels = c(0, 1, 5, 10, 30, 100, 300)) +
  scale_fill_manual(values = CL, guide = "none") +
  annotate("text", x = 0, y = 600, hjust = 0, vjust = 1, family = FONT, size = 3,
           label = sprintf("Spearman ρ = %.2f (p %s)\nFIA at/beyond limit vs not: median %d vs %d stems, p = %.2f", rho_f,
                           ifelse(p_rho < 0.001, "< 0.001", sprintf("= %.3f", p_rho)), as.integer(median(rq$light_stems[e])), as.integer(median(rq$light_stems[!e])), p_rare)) +
  labs(x = "FIA plots within 50 km holding the species (%)", y = "Stems in Light et al. 1996 (12 transects)", tag = "B",
       title = "Regional frequency and rarity in the transects") + th
## mortality model with FIA classes (all 1996 resurvey stems; species and block random effects)
lev <- c("Upper", "Middle", "Lower"); Tint <- c(Upper = 21, Middle = 23, Lower = 21)
tt <- read.csv("data/trees.csv"); geo <- read.csv("data/tree_geometry.csv"); tt$block <- geo$block_id[match(tt$tree_id, geo$tree_id)]
tt <- tt[tt$status != "recruit", ]; tt$block[is.na(tt$block)] <- paste0("solo_", tt$tree_id[is.na(tt$block)])
tt$dead <- as.integer(tt$status == "dead"); tt$lT <- log(Tint[tt$transect]); tt$transect <- factor(tt$transect, lev); tt$ld <- scale(log(tt$dbh1))[, 1]
tt <- merge(tt, rq[, c("code", "fia_sd", "f_local")], by.x = "species", by.y = "code")
tt$edge <- tt$fia_sd <= 50; tt$lf <- log(tt$f_local + 0.005)
fit <- function(f) glmmTMB(f, family = binomial("cloglog"), data = tt)
## size slope per transect (DHARMa: size x transect LRT p 0.01 in these models)
m0 <- fit(dead ~ transect * ld + offset(lT) + (1 | species) + (1 | block))
m1 <- fit(dead ~ transect * ld + edge + offset(lT) + (1 | species) + (1 | block))
m2 <- fit(dead ~ transect * ld + lf + offset(lT) + (1 | species) + (1 | block))
lr <- function(a, b) pchisq(2 * (as.numeric(logLik(b)) - as.numeric(logLik(a))), 1, lower.tail = FALSE)
em <- rbind(edge = c(fixef(m1)$cond["edgeTRUE"], sqrt(diag(vcov(m1)$cond))["edgeTRUE"], lr(m0, m1)),
            log_local_share = c(fixef(m2)$cond["lf"], sqrt(diag(vcov(m2)$cond))["lf"], lr(m0, m2)))
colnames(em) <- c("est", "se", "p"); cat("mortality (", nrow(tt), "stems,", length(unique(tt$species)), "species)\n"); print(round(em, 3))
## per-species mortality vs local FIA share
sm <- aggregate(cbind(n = 1, dead) ~ species, tt, sum); sm$f <- rq$f_local[match(sm$species, rq$code)]; sm$edge <- factor(rq$fia_edge[match(sm$species, rq$code)], names(CL))
sm$lo <- qbeta(0.025, sm$dead + 0.5, sm$n - sm$dead + 0.5); sm$hi <- qbeta(0.975, sm$dead + 0.5, sm$n - sm$dead + 0.5)
d9c <- ggplot(sm, aes(100 * f, dead / n)) + geom_linerange(aes(ymin = lo, ymax = hi), colour = "grey60") +
  geom_point(aes(fill = edge, size = n), shape = 21, colour = "grey20") + scale_size_area(max_size = 6, name = "1996 stems") +
  geom_text_repel(aes(label = sp_name[species]), family = FONT, fontface = "italic", size = 2.4, max.overlaps = 50, seed = 7, segment.size = 0.2) +
  scale_x_continuous(trans = scales::pseudo_log_trans(sigma = 1), breaks = c(0, 1, 2, 5, 10, 20, 50)) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) + scale_fill_manual(values = CL, guide = "none") +
  labs(x = "FIA plots within 50 km holding the species (%)", y = "Resurvey stems dead by t2", tag = "C", title = "Mortality vs regional frequency",
       caption = sprintf("Mixed model (cloglog; size slope by transect; species and block random effects; %d stems, %d species):\nFIA at/beyond limit %+.2f ± %.2f (p = %.2f); log local FIA share %+.2f ± %.2f (p = %.2f).",
                         nrow(tt), length(unique(tt$species)), em[1, 1], em[1, 2], em[1, 3], em[2, 1], em[2, 2], em[2, 3])) + th
g9 <- (d9a | d9b | d9c) + plot_layout(widths = c(1.1, 1, 1))
save(g9, "fD9_fia_comparison.png", 15, 6.4)
saveRDS(list(rq = rq, agree = agree, em = em, p_rare = p_rare, rho_f = rho_f, p_rho = p_rho), file.path(fd, "fia_tests.rds"))
saveRDS(list(mort_fia_edge = m1, mort_fia_share = m2), file.path(fd, "fia_models.rds"))   # for R/dharma_diagnostics.R
cat("ok\n")
