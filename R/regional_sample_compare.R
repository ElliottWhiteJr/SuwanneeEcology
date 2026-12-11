## Compare the regional full-record results across the three forest samples
## (LCMAP main, C-CAP 13/14, fitted-width mask). Run from the repo root.
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
source(file.path("R", "palette.R"))
od <- file.path("data", "bigbend"); fd <- file.path("cff_outputs", "regional")
smp <- c(LCMAP = "", `C-CAP` = "_ccap", `fitted width` = "_fitwidth")
rd <- function(nm) rbindlist(lapply(names(smp), function(s)
  fread(file.path(od, paste0("rd_", nm, smp[[s]], ".csv")))[, sample := s]), fill = TRUE)

ph <- rd("phase_gradients")[season == "leaf-on" & river %in% c("Suwannee", "neighbours (mean)")]
ph[, stat := paste0("trend ", c(before_1984_1995 = "1984-95 (placebo)", decline_1996_2012 = "1996-2012 (drought)",
                                after_2013_2026 = "2013-26")[phase])]
lv <- rd("level_gradients")[season == "leaf-on" & river %in% c("Suwannee", "neighbours (mean)")]
lv[, stat := paste0("level ", c(drought_end_2008_2012 = "2008-12", recovery_2019_2023 = "2019-23",
                                post_helene_2025_2026 = "2025-26 (after Helene)")[window])]
ls <- rd("loss_gradients")[threshold == 0.05 & river %in% c("Suwannee", "neighbours (mean)")]
ls[, `:=`(stat = "persistent loss 2019-26", index = "ndmi + evi")]
g <- rbind(ph[, .(sample, river, index, stat, rho, p = p_two)], lv[, .(sample, river, index, stat, rho, p = p_two)],
           ls[, .(sample, river, index, stat, rho, p = p_two)])
lev <- c(unique(ph$stat)[order(match(unique(ph$stat), c("trend 1984-95 (placebo)", "trend 1996-2012 (drought)", "trend 2013-26")))],
         "level 2008-12", "level 2019-23", "level 2025-26 (after Helene)", "persistent loss 2019-26")
g[, stat := factor(stat, rev(lev))]
g[, river := factor(ifelse(river == "Suwannee", "Suwannee", "five neighbours (mean)"), c("five neighbours (mean)", "Suwannee"))]
g[, index := factor(toupper(sub("ndmi \\+ evi", "both", index)), c("NDMI", "EVI", "BOTH"))]
g[, sample := factor(sample, names(smp))]
fwrite(g[order(river, stat, index, sample)], file.path(od, "rd_sample_comparison.csv"))

jm <- rd("joint_model")[season == "leaf-on"]
jm[, phase := factor(c(before_1984_1995 = "1984-95", decline_1996_2012 = "1996-2012", after_2013_2026 = "2013-26")[phase],
                     c("1984-95", "1996-2012", "2013-26"))]
jm[, `:=`(index = toupper(index), sample = factor(sample, names(smp)), set = factor(set, c("all six", "neighbours")))]
fwrite(jm, file.path(od, "rd_sample_comparison_joint.csv"))

pal <- setNames(unname(CFF_CAT[c("blue", "orange", "aqua")]), names(smp))
th <- theme_classic(base_size = 10) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
  legend.position = "top", plot.title = element_text(size = 11), axis.text = element_text(colour = CFF_INK2))
pd <- position_dodge(width = 0.6)
pA <- ggplot(g, aes(rho, stat, colour = sample, shape = p < 0.05)) +
  geom_vline(xintercept = 0, colour = CFF_REF, linetype = 2) +
  geom_point(position = pd, size = 2.2, stroke = 0.9) +
  scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 16), name = "p < 0.05") +
  scale_colour_manual(values = pal, name = "forest sample") +
  facet_grid(index ~ river, scales = "free_y", space = "free_y") +
  labs(x = "Spearman with river km, 0-40 km bins (positive: lower / more decline toward the mouth)", y = NULL,
       title = "a  Leaf-on gradient tests by forest sample") + th
pB <- ggplot(jm, aes(gradient, phase, colour = sample, shape = p < 0.05)) +
  geom_vline(xintercept = 0, colour = CFF_REF, linetype = 2) +
  geom_errorbarh(aes(xmin = gradient - 1.96 * se, xmax = gradient + 1.96 * se), height = 0, position = pd, linewidth = 0.5) +
  geom_point(position = pd, size = 2.2, stroke = 0.9) +
  scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 16), guide = "none") +
  scale_colour_manual(values = pal, guide = "none") +
  facet_grid(set ~ index) + scale_y_discrete(limits = rev) +
  labs(x = "Joint pixel model: trend gradient per decade per 10 km (95% Wald interval)", y = NULL,
       title = "b  Joint model of the pixel slopes, leaf-on") + th
ggsave(file.path(fd, "fR4_sample_sensitivity.png"), pA / pB + plot_layout(heights = c(2.4, 1)), width = 9, height = 10, dpi = 200)
cat("written", file.path(fd, "fR4_sample_sensitivity.png"), "\n")
