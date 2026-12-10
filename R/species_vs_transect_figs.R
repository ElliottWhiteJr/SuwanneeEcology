## Figure fT1 for R/species_vs_transect.R, drawn from its saved tables (so it can be redrawn without the refits).
##   Rscript R/species_vs_transect_figs.R [out_dir = cff_outputs/species_vs_transect]
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
if (!exists("CFF_CAT")) source(file.path("R", "palette.R"))

svt_figure <- function(out) {
  rd <- function(f) read.csv(file.path(out, f), stringsAsFactors = FALSE, check.names = FALSE)
  sh_ci <- rd("variance_partition.csv"); p2_ci <- rd("composition_site_decomposition.csv")
  sl <- rd("species_hp_slopes.csv"); em <- rd("environment_models.csv")
  th <- theme_classic(base_size = 10) + theme(plot.title = element_text(face = "bold", size = 10.5),
    legend.position = "bottom", strip.background = element_blank(), strip.text = element_text(face = "bold"))
  ## same colours for the same idea in a and b: species / composition blue, site aqua, species x site orange
  CMP <- c(species = CFF_CAT[["blue"]], `species:transect` = CFF_CAT[["orange"]], transect = CFF_CAT[["aqua"]],
           block = CFF_REF)
  lab <- c(species = "Species", `species:transect` = "Species\nx transect", transect = "Transect", block = "Marker\nblock")
  s1 <- sh_ci[sh_ci$component != "residual", ]
  s1$component <- factor(s1$component, names(CMP))
  s1$response <- factor(s1$response, c("mortality", "growth"), c("Mortality", "Growth"))
  pa <- ggplot(s1, aes(component, share, fill = component)) + geom_col(width = 0.65) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.2, colour = CFF_INK) + facet_wrap(~ response) +
    scale_fill_manual(values = CMP, guide = "none") + scale_x_discrete(labels = lab) +
    labs(x = NULL, y = "Share of latent variance\n(residual included)", title = "a  Variance components of tree demography") + th
  cols <- c("composition", "site_wide", "species_specific")
  d2 <- do.call(rbind, lapply(cols, function(k) data.frame(p2_ci[, c("from", "to", "response")], part = k,
    value = p2_ci[[k]], lo = p2_ci[[paste0(k, "_lo")]], hi = p2_ci[[paste0(k, "_hi")]])))
  pl <- c("Upper.Lower" = "Lower\n- Upper", "Middle.Lower" = "Lower\n- Middle", "Upper.Middle" = "Middle\n- Upper")
  d2$pair <- factor(pl[paste(d2$from, d2$to, sep = ".")], pl)
  d2$part <- factor(d2$part, cols)
  d2$response <- factor(d2$response, c("mort_stems", "mort_ba", "growth"),
    c("Mortality, stems (21 yr)", "Mortality, basal area (21 yr)", "Growth (log DBH ratio / yr)"))
  PCOL <- c(composition = CFF_CAT[["blue"]], site_wide = CFF_CAT[["aqua"]], species_specific = CFF_CAT[["orange"]])
  pb <- ggplot(d2, aes(pair, value, fill = part)) + geom_hline(yintercept = 0, colour = CFF_INK2) +
    geom_col(position = position_dodge(0.78), width = 0.72) +
    geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(0.78), width = 0.2, colour = CFF_INK) +
    facet_wrap(~ response, scales = "free_y") +
    scale_fill_manual(values = PCOL, name = NULL, labels = c(composition = "Composition (which trees)",
      site_wide = "Site, all species", species_specific = "Site, species-specific")) +
    labs(x = NULL, y = "Contribution to the difference", title = "b  Differences between transects: composition vs site (Shapley)") + th
  ## mortality only: the growth model with species hydroperiod slopes did not converge
  slm <- sl[sl$response == "mortality" & sl$n >= 10, ]
  fl <- c("-0.37" = "Intermediate", "0.63" = "Tolerant")
  slm$fclass <- factor(fl[sprintf("%.2f", slm$flood_c)], fl)
  set.seed(4); slm$x <- as.integer(slm$fclass) + runif(nrow(slm), -0.18, 0.18)
  pc <- ggplot(slm, aes(x, hp_slope, size = n)) + geom_hline(yintercept = 0, colour = CFF_INK2) +
    geom_point(shape = 21, fill = CFF_CAT[["blue"]], colour = "white", stroke = 0.6) +
    ggrepel::geom_text_repel(aes(label = species), size = 2.8, colour = CFF_INK, max.overlaps = 30, seed = 1) +
    scale_x_continuous(breaks = 1:2, labels = fl, limits = c(0.5, 2.5)) +
    scale_size_area(max_size = 6, name = "Stems") +
    labs(x = "Flood tolerance score", y = "Species slope of mortality on\nblock hydroperiod (cloglog)",
         title = "c  Species mortality responses to block hydroperiod (species with >= 10 stems)") + th
  ggsave(file.path(out, "fT1_species_vs_transect.png"), pa / pb / pc + plot_layout(heights = c(0.9, 1.1, 1)),
         width = 9, height = 10.5, dpi = 200, device = ragg::agg_png, bg = "white")
}

if (sys.nframe() == 0) {
  a <- commandArgs(TRUE)
  svt_figure(if (length(a)) a[1] else file.path("cff_outputs", "species_vs_transect"))
}
