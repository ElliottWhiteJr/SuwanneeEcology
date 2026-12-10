## Figures
## Sourced in order by R/cff_tolerance_filter_workflow.R; uses objects from the earlier files.

## =============================================================================
## FIGURES
## =============================================================================
theme_set(theme_bw(base_size = 11))
source(file.path("R", "palette.R"))   # shared colour-blind-safe palette

p1 <- ses_seg |> filter(metric == "CWM") |>
  ggplot(aes(transect, ses, fill = survey)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_hline(yintercept = c(-1.96, 1.96), linetype = 3, colour = "grey50") +
  geom_boxplot(outlier.shape = NA, alpha = .6) +
  geom_point(position = position_jitterdodge(jitter.width = .15), size = 1, alpha = .6) +
  facet_wrap(~ trait) + scale_fill_manual(values = unname(c(CFF_REF, CFF_CAT[["blue"]])), name = NULL) +
  labs(x = NULL, y = "SES of community-weighted tolerance",
       title = "Stage 4: filter strength by position and survey")
ggsave(file.path(out_dir, "fig_stage4_ses.png"), p1, width = 8, height = 3.5, dpi = 200)

p2 <- mort_slopes |> filter(term %in% lev) |>
  mutate(term = factor(term, levels = lev)) |>
  ggplot(aes(term, slope)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_pointrange(aes(ymin = lo95, ymax = hi95)) +
  facet_wrap(~ trait) +
  labs(x = NULL, y = "log annual-hazard slope per tolerance unit",
       title = "Stage 5: demographic filter selectivity (negative = filter acting)")
ggsave(file.path(out_dir, "fig_stage5_mortality_filters.png"), p2, width = 8, height = 3.5, dpi = 200)

p3 <- ggplot(delta, aes(salinity_t1, shade_t1)) +
  geom_segment(aes(xend = salinity_t2, yend = shade_t2, colour = transect),
               arrow = arrow(length = unit(0.12, "cm"))) + scale_colour_manual(values = CFF_TRANSECT) +
  labs(x = "Community-weighted salinity tolerance", y = "Community-weighted shade tolerance",
       colour = NULL, title = "Stage 6: segment trajectories t1 -> t2 (Panel B pathways)")
ggsave(file.path(out_dir, "fig_stage6_trajectories.png"), p3, width = 6, height = 4.5, dpi = 200)

p4 <- iv_ratio_test |>
  mutate(rkm = transects$rkm[match(transect, transects$transect)]) |>
  ggplot(aes(rkm, change_log_ratio)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_pointrange(aes(ymin = lo95, ymax = hi95)) +
  geom_text(aes(label = sprintf("%s\nperm p = %.2f", transect, p_perm_decline)),
            nudge_x = 2.5, hjust = 0, size = 3) +
  scale_x_continuous(limits = c(0, 52)) +
  labs(x = "Distance from river mouth (rkm)",
       y = "Change in log Riverine:Tidal IV ratio (t2 - t1)",
       title = "Stage 6f: cluster IV ratio change with 95% block-bootstrap CI")
ggsave(file.path(out_dir, "fig_stage6f_iv_ratio.png"), p4, width = 6, height = 4.5, dpi = 200)

## Stage 7f: distribution of species effects
if (!is.null(results$species_effects)) {
  se7_all <- results$species_effects
  ## species whose own effect is not estimable (all stems died or survived: SE explodes) are left out
  se7 <- se7_all[!is.na(se7_all$own_SE) & se7_all$own_SE < 5, ]
  sub7 <- if (nrow(se7) < nrow(se7_all)) paste("Not estimable (all stems died or survived), not shown:",
            paste(setdiff(se7_all$species, se7$species), collapse = ", ")) else NULL
  se7$label <- ifelse(rank(-abs(se7$own_effect / se7$own_SE)) <= 6 | rank(-abs(se7$d_sal_c_contrast)) <= 3, se7$species, "")
  p5 <- ggplot(se7, aes(ba_share, own_effect)) +
    geom_hline(yintercept = 0, colour = "grey50") +
    geom_pointrange(aes(ymin = own_effect - 1.96 * own_SE, ymax = own_effect + 1.96 * own_SE,
                        colour = factor(salinity)), size = .3) +
    geom_text(aes(label = label), size = 2.8, nudge_x = .006, hjust = 0) +
    scale_colour_manual(values = setNames(CFF_ORD, 1:4)) +
    scale_x_continuous(labels = scales::percent, expand = expansion(mult = c(0.03, 0.12))) +
    labs(x = "Share of pool t1 basal area", y = "Log-hazard departure from tolerance prediction",
         colour = "Salinity\nscore", title = "Stage 7f: each species' own mortality departure (95% CI)", subtitle = sub7)
  ggsave(file.path(out_dir, "fig_stage7f_species_effects.png"), p5, width = 7, height = 4.5, dpi = 200)
  p6 <- se7 |> select(species, ba_share, d_sal_c_contrast, d_shade_c_contrast, d_flood_c_contrast) |>
    pivot_longer(starts_with("d_"), names_to = "contrast", values_to = "change") |>
    mutate(contrast = sub("d_(.*)_c_contrast", "\\1", contrast),
           species = factor(species, levels = se7$species[order(se7$ba_share)])) |>
    ggplot(aes(change, species)) + geom_vline(xintercept = 0, colour = "grey50") +
    geom_col(width = .7) + facet_wrap(~ contrast) +
    labs(x = "Change in coast-minus-upstream mortality contrast with the species' survival free by transect",
         y = NULL, title = "Stage 7f: how much each species carries the tolerance contrasts", subtitle = sub7)
  ggsave(file.path(out_dir, "fig_stage7f_contrast_leverage.png"), p6, width = 8, height = 6, dpi = 200)
}
