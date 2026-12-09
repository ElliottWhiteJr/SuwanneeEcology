## Figures D1-D7 for the species-demography analysis (reads demog.rds and ranges.rds).
## Rscript R/species_demography_figs.R [out_dir = cff_outputs/species_demog] [ranges_dir = cff_outputs/ranges]
## CFF_NOCAP=1 writes caption-free copies to <out_dir>/nocap.
suppressPackageStartupMessages({ library(ggplot2); library(ggrepel); library(patchwork) })
arg <- function(i, def) { a <- commandArgs(TRUE); if (length(a) >= i && nzchar(a[i])) a[i] else def }
rdir <- arg(2, "cff_outputs/ranges")
out <- arg(1, "cff_outputs/species_demog"); r <- readRDS(file.path(out, "demog.rds")); p <- r$pops
FONT <- "Liberation Sans"; lev <- c("Upper", "Middle", "Lower"); code <- c(Upper = "MS", Middle = "TK", Lower = "LK")
lab_t <- c(Upper = "Upper (MS, 42.5 rkm)", Middle = "Middle (TK, 19.8)", Lower = "Lower (LK, 5.1)")
TCOL <- c(Upper = "#f47230", Middle = "#00b894", Lower = "#257de0"); TSHP <- c(Upper = 17, Middle = 16, Lower = 15)
sp_name <- c(acerub="Acer rubrum", frapro="Fraxinus profunda", nysbif="Nyssa biflora", quelau="Quercus laurifolia",
  taxdis="Taxodium distichum", ulmame="Ulmus americana", betnig="Betula nigra", caraqu="Carya aquatica",
  cepocc="Cephalanthus occidentalis", fracar="Fraxinus caroliniana", gleaqu="Gleditsia aquatica", plaaqu="Planera aquatica",
  quelyr="Quercus lyrata", liqsty="Liquidambar styraciflua", nysaqu="Nyssa aquatica", magvir="Magnolia virginiana",
  sabpal="Sabal palmetto", myrcer="Myrica cerifera", carcar="Carpinus caroliniana", cargla="Carya glabra", cellae="Celtis laevigata",
  corfoe="Cornus foemina", cyrrac="Cyrilla racemiflora", diovir="Diospyros virginiana", foracu="Forestiera acuminata",
  ilecas="Ilex cassine", iledec="Ilex decidua", ileopa="Ilex opaca", junsil="Juniperus silicicola", nyssyl="Nyssa sylvatica",
  ostvir="Ostrya virginiana", perpal="Persea palustris", pintae="Pinus taeda", quenig="Quercus nigra", quevir="Quercus virginiana",
  salcar="Salix caroliniana", salnig="Salix nigra", ulmala="Ulmus alata", ulmcra="Ulmus crassifolia", vibobo="Viburnum obovatum")
ECOL <- c("beyond mapped range" = "#0e3d7e", "at limit (≤ 50 km)" = "#2370cd", "near limit (50–150 km)" = "#84b9f3", "interior (> 150 km)" = "#e3e3e3")
th <- theme_classic(base_size = 10.5, base_family = FONT) +
  theme(plot.title = element_text(face = "bold", size = 11), axis.title = element_text(face = "bold", size = 9.5),
        axis.text = element_text(colour = "black", size = 8.8), plot.tag = element_text(face = "bold", size = 12),
        legend.title = element_text(face = "bold", size = 9), legend.text = element_text(size = 8.8),
        strip.background = element_blank(), strip.text = element_text(face = "bold", size = 9.5),
        panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.3))
save <- function(g, f, w, h) { d <- out; if (Sys.getenv("CFF_NOCAP") == "1") { d <- file.path(out, "nocap"); dir.create(d, FALSE); g <- if (inherits(g, "patchwork")) (g & theme(plot.caption = element_blank())) + plot_annotation(theme = theme(plot.caption = element_blank())) else g + labs(caption = NULL) }; ggsave(file.path(d, f), g, width = w, height = h, dpi = 220, device = ragg::agg_png, bg = "white") }
DIVF <- scale_fill_gradientn(colours = c("#b2182b", "#ef8a62", "#efefef", "#67a9cf", "#2166ac"), limits = c(-8, 8),
                             oob = scales::squish, name = "Net basal-area\nchange (%/yr)", breaks = c(-8, -4, 0, 4, 8),
                             labels = c("≤ −8", "−4", "0", "+4", "≥ +8"))
fp <- function(x) ifelse(x < 0.001, "< 0.001", sprintf("= %.3f", x))
p$tr <- factor(p$transect, lev)

## species order: mean net change of their populations (gainers on top)
so <- sort(tapply(p$dba, p$species, function(v) mean(pmax(v, -15))))
p$sp <- factor(p$species, names(so)); p$spn <- factor(sp_name[p$species], sp_name[names(so)])

## ---- Figure D1: 1996 range along the river + observed trend at each resurvey transect ----
rk <- r$rk; lsh <- r$lsh[names(so), , drop = FALSE]
rd <- do.call(rbind, lapply(rownames(lsh), function(s) data.frame(species = s, transect = colnames(lsh), share = lsh[s, ], rkm = rk[colnames(lsh)])))
nud <- c(DM = 4.55, BC = 10.5, SH = 12.3, SN = 14.3, KN = 29.8, KI = 32.6)       # separate transects at the same / near rkm
rd$rkm <- ifelse(rd$transect %in% names(nud), nud[rd$transect], rd$rkm)
rd <- rd[rd$share > 0, ]; rd$spn <- factor(sp_name[rd$species], levels(p$spn))
rd$res <- rd$transect %in% code
cen <- data.frame(spn = factor(sp_name[names(so)], levels(p$spn)), centre = r$rng$centre[match(names(so), r$rng$species)])
gA <- ggplot(rd, aes(rkm, spn)) +
  annotate("rect", xmin = c(4.4, 18.6, 40.2), xmax = c(5.9, 21.1, 45), ymin = -Inf, ymax = Inf, fill = "grey95") +
  geom_point(aes(size = share), shape = 21, fill = "grey78", colour = "grey35", stroke = 0.3) +
  geom_point(data = cen, aes(centre, spn), shape = 124, size = 4.2, colour = "black") +
  scale_x_continuous(trans = "sqrt", breaks = c(5, 10, 20, 40, 60, 100), limits = c(4, 110), expand = c(0, 0)) +
  scale_size_area(max_size = 7.5, breaks = c(0.05, 0.2, 0.4), labels = c("5%", "20%", "40%"), name = "Share of transect\nbasal area, 1996") +
  annotate("text", x = ifelse(names(rk) %in% names(nud), nud[names(rk)], rk), y = length(so) + ifelse(names(rk) == "DM", 1.35, 0.85), label = names(rk), family = FONT,
           fontface = ifelse(names(rk) %in% code, "bold", "plain"), size = ifelse(names(rk) %in% code, 3, 2.3), colour = ifelse(names(rk) %in% code, "black", "grey35")) +
  coord_cartesian(ylim = c(0.6, length(so) + 0.6), clip = "off") +
  labs(x = "River km (square-root scale; coast left)", y = NULL, tag = "A",
       title = "Range along the river (Light et al., 12 transects, 1996)") +
  th + theme(axis.text.y = element_text(face = "italic"), legend.position = "bottom", plot.margin = margin(14, 4, 4, 4))
p$lab <- ifelse(p$ns == 0, "all died", sprintf("%+.1f", p$dba))
p$sub <- ifelse(p$ns == 0, sprintf("n %d", p$n1), sprintf("n %d · m %.1f", p$n1, p$mort)); p$tc <- ifelse(abs(p$dba) > 5.5, "white", "black")
gB <- ggplot(p, aes(tr, spn)) +
  geom_tile(aes(fill = dba), colour = "white", linewidth = 1.2, width = 0.96, height = 0.92) +
  geom_text(aes(label = lab, colour = tc), family = FONT, fontface = "bold", size = 3, vjust = -0.15) +
  geom_text(aes(label = sub, colour = tc), family = FONT, size = 2.25, vjust = 1.35) + scale_colour_identity() +
  scale_x_discrete(labels = c(Upper = "Upper\nMS", Middle = "Middle\nTK", Lower = "Lower\nLK"), drop = FALSE, position = "top") +
  scale_y_discrete(drop = FALSE) + DIVF +
  labs(x = NULL, y = NULL, tag = "B", title = "Observed 1996 → 2017/19") +
  th + theme(axis.text.y = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(),
             panel.grid.major.y = element_blank(), legend.position = "bottom", legend.key.width = unit(0.9, "cm"))
rpp <- r$rp[r$rp$code %in% names(so), ]; rpp$spn <- factor(sp_name[rpp$code], levels(p$spn)); rpp$edge4 <- factor(rpp$edge4, names(ECOL))
rpp$lab <- ifelse(rpp$in_range == 0, sprintf("%.0f km out", rpp$dist_in_km), ifelse(rpp$dist_limit_km > 300, "> 300 km", sprintf("%.0f km %s", rpp$dist_limit_km, rpp$limit_dir)))
rpp$tc <- ifelse(rpp$edge4 %in% names(ECOL)[1:2], "white", "black")
gC <- ggplot(rpp, aes(1, spn)) + geom_tile(aes(fill = edge4), colour = "white", linewidth = 1.2, width = 0.96, height = 0.92) +
  geom_text(aes(label = lab, colour = tc), family = FONT, size = 2.6) + scale_colour_identity() +
  scale_fill_manual(values = ECOL, drop = FALSE, name = "Little's range map") + scale_y_discrete(drop = FALSE) +
  scale_x_continuous(breaks = 1, labels = "Nearest inland\nrange limit", position = "top") +
  labs(x = NULL, y = NULL, tag = "C", title = "Range position") + guides(fill = guide_legend(ncol = 1, title.position = "top")) +
  th + theme(axis.text.y = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(),
             panel.grid.major.y = element_blank(), legend.position = "bottom", legend.text = element_text(size = 7.6),
             legend.key.size = unit(0.35, "cm"))
g1 <- (gA | gB | gC) + plot_layout(widths = c(1.5, 1, 0.5)) +
  plot_annotation(caption = "A: circles = share of each transect's basal area (live trees ≥ 10 cm); bar = share-weighted range centre (log rkm). Shaded columns = resurvey transects; BC/SH/SN and KN/KI drawn slightly apart.\nB: tile = net basal-area change of the population (%/yr, survivors' growth and recruits minus deaths); n = stems in 1996, m = annual mortality (%/yr). Populations with ≥ 10 stems in 1996.\nC: distance from the study area to the nearest non-coastal edge of the species' mapped range (Little 1971–78) and its direction; 'at limit' also covers a small disjunct range part (< 50,000 km²).",
                  theme = theme(plot.caption = element_text(family = FONT, size = 8, hjust = 0, colour = "grey20")))
save(g1, "fD1_range_trends.png", 13.8, 7.4)

## ---- Figure D2: demographic rates by population with 95% bootstrap intervals ----
p$popl <- paste0(sp_name[p$species], "  ", code[p$transect])
p$popl <- factor(p$popl, p$popl[order(pmax(p$dba, -15))])
mk <- function(v, lo, hi, xl, tg, lim = NULL, note = NULL) {
  d <- p; d$v <- d[[v]]; d$lo <- d[[lo]]; d$hi <- d[[hi]]
  g <- ggplot(d, aes(v, popl, colour = tr, shape = tr)) +
    geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.4) +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.55) + geom_point(size = 2.3) +
    scale_colour_manual(values = TCOL, labels = lab_t, name = NULL) + scale_shape_manual(values = TSHP, labels = lab_t, name = NULL) +
    labs(x = xl, y = NULL, tag = tg) + th + theme(legend.position = "bottom")
  if (!is.null(lim)) g <- g + coord_cartesian(xlim = lim)
  g
}
d2a <- mk("mort", "mort_lo", "mort_hi", "Annual mortality (%/yr)", "A", c(0, 16)) + theme(axis.text.y = element_text(face = "italic"))
d2b <- mk("grow", "grow_lo", "grow_hi", "Survivor basal-area growth (%/yr)", "B", c(-0.5, 5)) + theme(axis.text.y = element_blank())
d2c <- mk("recr", "recr_lo", "recr_hi", "Recruitment (%/yr)", "C", c(0, 9)) + theme(axis.text.y = element_blank()) +
  annotate("text", x = 4.5, y = 2.2, label = "Upper: no recruits\nrecorded at all", family = FONT, size = 2.7, colour = TCOL["Upper"], hjust = 0)
d2d <- mk("dba", "dba_lo", "dba_hi", "Net basal-area change (%/yr)", "D", c(-16, 5)) + theme(axis.text.y = element_blank())
g2 <- (d2a | d2b | d2c | d2d) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
g2 <- g2 + plot_annotation(caption = "Points = population estimates; bars = 95% intervals from 2,000 block bootstrap resamples (marker blocks resampled within the transect with all their stems; recruits, which have no positions, Poisson). Rows ordered by net change.\nCephalanthus occidentalis at Upper (10 stems) all died; Myrica cerifera at Lower kept 1 of 11.",
  theme = theme(plot.caption = element_text(family = FONT, size = 8, hjust = 0, colour = "grey20")))
save(g2, "fD2_population_rates.png", 12, 7.2)

## ---- Figure D3: are there groups? ----
P1 <- p[r$cl_ok, ]; P1$grp <- factor(r$grp)
hl <- do.call(rbind, lapply(split(P1, P1$grp), function(d) if (nrow(d) >= 3) d[chull(d$mort, d$grow), ] else d))
d3a <- ggplot(P1, aes(mort, grow)) +
  geom_polygon(data = hl, aes(group = grp), fill = NA, colour = "grey55", linetype = "dashed", linewidth = 0.4) +
  geom_point(aes(colour = tr, shape = tr), size = 2.8) +
  geom_text_repel(aes(label = species), family = FONT, size = 2.7, fontface = "italic", seed = 4, box.padding = 0.3, max.overlaps = 40, segment.size = 0.25) +
  scale_colour_manual(values = TCOL, labels = lab_t, name = NULL) + scale_shape_manual(values = TSHP, labels = lab_t, name = NULL) +
  annotate("text", x = 11, y = 0.45, hjust = 1, family = FONT, size = 3, lineheight = 0.95,
           label = sprintf("Best split k = %d (dashed hulls)\nmean silhouette %.2f; shuffled scores p = %.2f\nbootstrap agreement (ARI) %.2f",
                           r$k, max(r$sk), r$p_struct, median(r$ari))) +
  labs(x = "Annual mortality (%/yr)", y = "Survivor basal-area growth (%/yr)", tag = "A",
       title = "Populations by demographic profile") + th + theme(legend.position = "bottom", panel.grid.major.y = element_blank())
d3b <- ggplot(data.frame(s = r$null_sil), aes(s)) + geom_histogram(bins = 30, fill = "grey80", colour = "white") +
  geom_vline(xintercept = max(r$sk), colour = "black", linewidth = 0.8) +
  annotate("text", x = max(r$sk), y = Inf, vjust = 1.4, hjust = -0.05, label = "observed", family = FONT, size = 3, fontface = "bold") +
  labs(x = "Best mean silhouette (k = 2–6)", y = "Shuffled datasets", tag = "B", title = "Grouping strength vs shuffled") + th
mt <- r$mort_tests
vp <- data.frame(term = factor(c("Species", "Transect"), c("Transect", "Species")),
                 lo = c(r$vp["species_after"], r$vp["transect_after"]), hi = c(r$vp["species_first"], r$vp["transect_first"]))
d3c <- ggplot(vp, aes(y = term)) + geom_segment(aes(x = lo, xend = hi, yend = term), linewidth = 5, colour = "grey60", lineend = "butt") +
  geom_text(aes(x = hi, label = sprintf("%.0f–%.0f%%", 100 * lo, 100 * hi)), hjust = -0.15, family = FONT, size = 3) +
  scale_x_continuous(limits = c(0, 1), labels = scales::percent) +
  labs(x = "Share of variance in net basal-area change", y = NULL, tag = "C",
       title = sprintf("Species or site? (%d species at ≥ 2 transects)", length(r$multi))) + th + theme(panel.grid.major.y = element_blank())
txt <- sprintf("Tree-level mortality (%d stems; cloglog, block random effect):\nspecies | transect  χ² %.0f, df %d, p %s\ntransect | species  χ² %.1f, df %d, p %s\nspecies × transect  χ² %.1f, df %d, p %s\nTree-level growth (block random effect):\nspecies p %s; transect p %s",
  sum(p$n1[p$species %in% r$multi]), mt[1, 1], mt[1, 2], fp(mt[1, 3]), mt[2, 1], mt[2, 2], fp(mt[2, 3]), mt[3, 1], mt[3, 2], fp(mt[3, 3]),
  fp(r$grow_tests[1, 3]), fp(r$grow_tests[2, 3]))
d3d <- ggplot() + annotate("text", x = 0, y = 1, label = txt, hjust = 0, vjust = 1, family = FONT, size = 3, lineheight = 1.05) +
  xlim(0, 1) + ylim(0, 1) + theme_void()
g3 <- d3a + (d3b / d3c / d3d + plot_layout(heights = c(1, 0.55, 0.9))) + plot_layout(widths = c(1.35, 1)) +
  plot_annotation(caption = paste0("A: ", sum(r$cl_ok), " populations (≥ 10 stems) with survivors (Cephalanthus at Upper excluded); recruitment is left out because Upper recorded none. Groups: Ward clustering of standardised mortality and growth; \nnull = each variable shuffled independently (999).\nC: range = species entered after vs before transect (sequential sums of squares). Tree-level tests: likelihood ratios from glmmTMB with a random effect for marker block,\nso stems sharing a block are not counted as independent. Stability: block bootstrap.  Population-level variance partition uses ", sum(p$species %in% r$multi), " populations."),
                  theme = theme(plot.caption = element_text(family = FONT, size = 8, hjust = 0, colour = "grey20")))
save(g3, "fD3_grouping_tests.png", 11.5, 7.2)

## ---- Figure D4: species followed across transects ----
pm <- p[p$species %in% r$multi, ]; pm$rkm <- c(Upper = 42.5, Middle = 19.8, Lower = 5.1)[pm$transect]
pm$spn2 <- sp_name[pm$species]
SCOL <- c(taxdis = "#f47230", nysaqu = "#257de0", frapro = "#00b894", nysbif = "#f2a600", magvir = "#ee7fac", ulmame = "#008a17")
sl <- function(v, lo, hi, yl, tg, lim) {
  d <- pm; d$v <- d[[v]]; d$lo <- d[[lo]]; d$hi <- d[[hi]]
  ends <- do.call(rbind, lapply(split(d, d$species), function(x) x[which.min(x$rkm), ]))
  ggplot(d, aes(rkm, v, colour = species, group = species)) +
    geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.4) +
    geom_linerange(aes(ymin = lo, ymax = hi), linewidth = 0.5, alpha = 0.6, position = position_dodge(width = 0.06)) +
    geom_line(linewidth = 0.9, position = position_dodge(width = 0.06)) + geom_point(size = 2.6, position = position_dodge(width = 0.06)) +
    geom_text_repel(data = ends, aes(label = spn2), family = FONT, fontface = "italic", size = 2.9, direction = "y", nudge_x = -0.35,
                    hjust = 1, seed = 2, segment.size = 0.25, show.legend = FALSE) +
    scale_x_continuous(trans = "log10", breaks = c(5.1, 19.8, 42.5), labels = c("Lower\nLK", "Middle\nTK", "Upper\nMS"), limits = c(1.6, 50)) +
    scale_colour_manual(values = SCOL, guide = "none") + coord_cartesian(ylim = lim) +
    labs(x = "Transect (river km, log scale; coast left)", y = yl, tag = tg) + th
}
g4 <- (sl("dba", "dba_lo", "dba_hi", "Net basal-area change (%/yr)", "A", c(-17, 5)) |
       sl("mort", "mort_lo", "mort_hi", "Annual mortality (%/yr)", "B", c(0, 14))) +
  plot_annotation(title = "Species resurveyed at two or three transects",
    caption = "Lines join the same species (populations with ≥ 10 stems); bars = 95% block bootstrap intervals (Lower has 5 blocks, so its intervals are coarse). Taxodium gains at all three transects; Nyssa biflora loses at both;\nFraxinus profunda is near zero. With the 10-stem threshold the earlier exceptions (Nyssa aquatica, Magnolia, Ulmus at Middle) drop out; species × transect in mortality p = 0.11 (block random effect).",
    theme = theme(plot.title = element_text(family = FONT, face = "bold", size = 11.5), plot.caption = element_text(family = FONT, size = 8, hjust = 0, colour = "grey20")))
save(g4, "fD4_species_across_transects.png", 11, 5.6)

## ---- Figure D5: projected trends across all 12 transects (model output) ----
fs <- r$fs; pp <- r$pp_df
gname <- c(`1` = "Declines toward the coast", `2` = "Little change", `3` = "Declines everywhere", `4` = "Declines upstream")
## name projected groups by mean / slope
gm <- aggregate(cbind(mean, slope) ~ pgroup, pp, mean)
nm <- sapply(gm$pgroup, function(g) { x <- gm[gm$pgroup == g, ]
  if (x$mean < -3) "Declines everywhere" else if (x$slope > 0.4) "Loses more toward the coast" else if (x$slope < -0.4) "Loses more upstream" else "Little change; no gradient" })
pp$gl <- nm[match(pp$pgroup, gm$pgroup)]
fs <- fs[fs$species %in% pp$species, ]; fs$gl <- pp$gl[match(fs$species, pp$species)]
ord <- pp$species[order(pp$gl, -pp$mean)]
fs$spn <- factor(sp_name[fs$species], rev(sp_name[ord]))
trs <- names(sort(r$rk)); fs$tx <- factor(fs$transect, trs)
obs <- p[p$species %in% pp$species, ]; obs$tx <- factor(code[obs$transect], trs); obs$spn <- factor(sp_name[obs$species], levels(fs$spn))
obs$gl <- pp$gl[match(obs$species, pp$species)]
g5 <- ggplot(fs, aes(tx, spn)) + geom_tile(aes(fill = dba), colour = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%+.1f", dba)), family = FONT, size = 2.5) +
  geom_tile(data = obs, fill = NA, colour = "black", linewidth = 0.7, width = 1, height = 1) +
  facet_grid(gl ~ ., scales = "free_y", space = "free_y") + DIVF +
  scale_x_discrete(labels = function(x) paste0(x, "\n", r$rk[x])) +
  labs(x = "Transect (river km; coast left)", y = NULL,
       title = "Projected 1996–2017 net basal-area change by species (theoretical resurvey, not observation)") +
  th + theme(axis.text.y = element_text(face = "italic"), strip.text.y = element_text(angle = 0, hjust = 0, size = 8.5),
             panel.grid.major.y = element_blank(), legend.position = "right")
g5 <- g5 + labs(caption = "From R/build_full_resurvey.R: mortality fitted on the resurvey trees (size, river-stage hydroperiod, flood score × hydroperiod, species and site random effects) and growth (size),\nsimulated on Light's 1996 trees; no recruitment. \nGroups: Ward clustering of each species' mean projected change and its Spearman correlation with log rkm (species at ≥ 3 transects with ≥ 5 stems). Outlined tiles = transects also observed (Figure D1B).") +
  theme(plot.caption = element_text(family = FONT, size = 7.8, hjust = 0, colour = "grey20"))
save(g5, "fD5_projected_12_transects.png", 11.5, 6.6)


## ---- Figure D6: Little's range maps with the study area ----
suppressPackageStartupMessages(library(sf)); sf_use_s2(FALSE)
R <- readRDS(file.path(rdir, "ranges.rds")); rp <- r$rp
states <- st_as_sf(maps::map("state", plot = FALSE, fill = TRUE)); st_crs(states) <- 4326
show <- rp$code[!is.na(rp$edge4) & rp$edge4 != "interior (> 150 km)" & rp$code != "nyssyl"]
show <- show[order(factor(rp$edge4[match(show, rp$code)], names(ECOL)), rp$dist_limit_km[match(show, rp$code)])]
bb <- c(xmin = -92.5, xmax = -77, ymin = 24.3, ymax = 36.8)
rg <- do.call(rbind, lapply(show, function(s) { g <- st_transform(R$geoms[[s]], 4326)
  g <- suppressWarnings(st_crop(st_make_valid(g), bb)); st_sf(code = s, geometry = st_union(g)) }))
lab <- function(s) { x <- rp[rp$code == s, ]
  sprintf("%s\n%s; %d Light stems", sp_name[s], ifelse(x$in_range == 0, sprintf("%.0f km beyond map", x$dist_in_km), sprintf("limit %.0f km %s", x$dist_limit_km, x$limit_dir)), x$light_stems) }
rg$panel <- factor(sapply(rg$code, lab), sapply(show, lab)); rg$edge4 <- factor(rp$edge4[match(rg$code, rp$code)], names(ECOL))
st_pts <- st_transform(R$site, 4326)
g6 <- ggplot() + geom_sf(data = states, fill = "grey97", colour = "grey70", linewidth = 0.2) +
  geom_sf(data = rg, aes(fill = edge4), colour = NA, alpha = 0.75) +
  geom_sf(data = states, fill = NA, colour = "grey55", linewidth = 0.15) +
  geom_sf(data = st_pts, shape = 21, size = 1.3, fill = "#f47230", colour = "black", stroke = 0.3) +
  facet_wrap(~ panel, ncol = 5) + scale_fill_manual(values = ECOL[1:3], name = "Study area relative to range") +
  coord_sf(xlim = bb[c("xmin", "xmax")], ylim = bb[c("ymin", "ymax")], expand = FALSE) +
  labs(title = "Species at or beyond a mapped range limit at the Lower Suwannee",
       caption = "Blue = mapped range (Little 1971, 1977, 1978; digitised USGS shapefiles, Petry clone, NAD27). Orange dots = Light et al.'s 12 transects. Limit = nearest non-coastal edge of the mapped range from the study-area centre.\nMaps are drawn at continental scale (tens of km): treat distances under ~25 km as 'at the limit', not as exact. Not mapped: Crataegus flava, C. viridis. Nyssa biflora and Persea palustris are mapped within N. sylvatica and P. borbonia.") +
  th + theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(), panel.grid.major.y = element_blank(),
             strip.text = element_text(size = 7.6, face = "plain", lineheight = 0.95), legend.position = "bottom",
             plot.caption = element_text(size = 7.8, hjust = 0, colour = "grey20"), panel.border = element_rect(fill = NA, colour = "grey60", linewidth = 0.3))
save(g6, "fD6_range_maps.png", 12.5, 2.35 * ceiling(length(show) / 5) + 1.3)

## ---- Figure D7: range position vs rarity and demography ----
rq <- rp[!is.na(rp$edge4) & rp$code != "nyssyl", ]; rq$edge4 <- factor(rq$edge4, names(ECOL))
rq$sd <- ifelse(rq$in_range == 0, -rq$dist_in_km, pmin(rq$dist_limit_km, 330))
rq$lab <- sp_name[rq$code]
d7a <- ggplot(rq, aes(sd, light_stems + 1)) +
  annotate("rect", xmin = -Inf, xmax = 50, ymin = 0, ymax = Inf, fill = "grey95") + geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.4) +
  geom_point(aes(fill = edge4), shape = 21, size = 3, colour = "grey20") +
  geom_text_repel(aes(label = lab), family = FONT, fontface = "italic", size = 2.5, max.overlaps = 40, seed = 3, segment.size = 0.2) +
  scale_x_continuous(trans = scales::pseudo_log_trans(sigma = 20), breaks = c(-700, -100, -20, 0, 20, 50, 150, 300), labels = c("−700", "−100", "−20", "0", "20", "50", "150", "≥ 300")) +
  scale_y_log10(breaks = c(1, 2, 3, 6, 11, 31, 101, 301), labels = c(0, 1, 2, 5, 10, 30, 100, 300)) +
  scale_fill_manual(values = ECOL, name = NULL) +
  annotate("text", x = -760, y = 420, hjust = 0, vjust = 1, family = FONT, size = 3,
           label = sprintf("At/beyond limit vs interior: median %d vs %d stems\npermutation p = %.2f", as.integer(median(rq$light_stems[rq$edge_any])), as.integer(median(rq$light_stems[!rq$edge_any])), r$p_rare_edge)) +
  labs(x = "Distance to nearest mapped inland range limit (km; negative = beyond the map)", y = "Stems in Light et al. 1996 (12 transects)", tag = "A",
       title = "Are rare species at their range limit?") + th + theme(legend.position = "bottom", panel.grid.major.y = element_blank())
rt <- r$rare_tab; rt$grp <- paste0(ifelse(rt$rare, "Rare (< 10 stems per transect)", "Common (≥ 10 stems somewhere)"), "\n", ifelse(rt$edge, "at/beyond limit", "near limit or interior"))
rt$lo <- qbeta(0.025, rt$died + 0.5, rt$stems - rt$died + 0.5); rt$hi <- qbeta(0.975, rt$died + 0.5, rt$stems - rt$died + 0.5)
em <- r$edge_mort
d7b <- ggplot(rt, aes(mort_int, grp)) + geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.6) +
  geom_point(aes(fill = edge), shape = 21, size = 3.2) + scale_fill_manual(values = c(`TRUE` = "#2370cd", `FALSE` = "#e3e3e3"), guide = "none") +
  geom_text(aes(label = sprintf("%d spp, %d stems", species, stems)), nudge_y = 0.3, family = FONT, size = 2.7) +
  scale_x_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(x = "Stems dead by the resurvey (pooled; 95% interval)", y = NULL, tag = "B", title = "Mortality by rarity and range position",
       caption = sprintf("Mixed model on all 1996 stems (cloglog; size slope by transect;\nspecies and block random effects): at/beyond limit %+.2f ± %.2f (p = %.2f);\nper 100 km from the limit %+.2f ± %.2f (p = %.2f).",
                           em[1, 1], em[1, 2], em[1, 5], em[2, 1], em[2, 2], em[2, 5])) + th +
  theme(plot.caption = element_text(size = 8.5, hjust = 0, colour = "grey15"))
g7 <- (d7a | d7b) + plot_layout(widths = c(1.35, 1))
save(g7, "fD7_range_rarity.png", 13, 6.2)
cat("ok\n")
