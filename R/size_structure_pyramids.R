## Size structure in 1996 and at the resurvey: population pyramids of DBH classes per transect.
##   Rscript R/size_structure_pyramids.R [out_dir = cff_outputs/size_structure]
## Left: stems alive in 1996 by their 1996 DBH, split into those that survived to the resurvey and those that died.
## Right: stems alive at the resurvey by their resurvey DBH, split into survivors and recruits (ingrowth past 10 cm).
## Stems per hectare of sampled belt (Upper 0.607, Middle 0.206, Lower 0.146 ha), multi-stemmed trees excluded.
suppressPackageStartupMessages(library(ggplot2))
source(file.path("R", "palette.R"))
a <- commandArgs(TRUE); out <- if (length(a)) a[1] else file.path("cff_outputs", "size_structure")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
lev <- c("Upper", "Middle", "Lower")
area <- c(Upper = 0.607, Middle = 0.206, Lower = 0.146)
yr2 <- c(Upper = 2017, Middle = 2019, Lower = 2017)

tr <- read.csv("data/trees.csv", stringsAsFactors = FALSE)
tr <- tr[!tr$multistem, ]
stopifnot(all(tr$transect %in% lev), !anyNA(tr$dbh1[tr$status != "recruit"]), !anyNA(tr$dbh2[tr$status != "dead"]))
brk <- c(seq(10, 60, 5), Inf)
cls <- function(x) cut(x, brk, right = FALSE, labels = c(sprintf("%d–%d", brk[1:10], brk[2:11]), "60+"))
s1 <- tr[tr$status != "recruit", ]; s2 <- tr[tr$status != "dead", ]
d <- rbind(data.frame(transect = s1$transect, survey = "1996", fate = ifelse(s1$status == "dead", "Died", "Survived"), cls = cls(s1$dbh1)),
           data.frame(transect = s2$transect, survey = "Resurvey", fate = ifelse(s2$status == "recruit", "Recruit", "Survived"), cls = cls(s2$dbh2)))
tab <- as.data.frame(table(transect = d$transect, survey = d$survey, fate = d$fate, cls = d$cls))
tab <- tab[tab$Freq > 0 | (tab$survey == "1996" & tab$fate != "Recruit") | (tab$survey == "Resurvey" & tab$fate != "Died"), ]
tab <- tab[!(tab$survey == "1996" & tab$fate == "Recruit") & !(tab$survey == "Resurvey" & tab$fate == "Died"), ]
tab$per_ha <- tab$Freq / area[as.character(tab$transect)]
tab$x <- ifelse(tab$survey == "1996", -tab$per_ha, tab$per_ha)
tab$transect <- factor(tab$transect, lev)
tab$fate <- factor(tab$fate, c("Died", "Survived", "Recruit"))
write.csv(tab[, c("transect", "survey", "fate", "cls", "Freq", "per_ha")], file.path(out, "size_classes.csv"), row.names = FALSE)

## summaries per transect and survey
sm <- do.call(rbind, lapply(lev, function(t) {
  a1 <- s1[s1$transect == t, ]; a2 <- s2[s2$transect == t, ]
  ba <- function(x) sum(pi * (x / 200)^2) / area[t]
  data.frame(transect = t, resurvey_year = yr2[t], n_1996 = nrow(a1), n_resurvey = nrow(a2),
             stems_ha_1996 = nrow(a1) / area[t], stems_ha_resurvey = nrow(a2) / area[t],
             ba_m2ha_1996 = ba(a1$dbh1), ba_m2ha_resurvey = ba(a2$dbh2),
             median_dbh_1996 = median(a1$dbh1), median_dbh_resurvey = median(a2$dbh2),
             share_lt20_1996 = mean(a1$dbh1 < 20), share_lt20_resurvey = mean(a2$dbh2 < 20),
             mort_lt20 = mean(a1$status[a1$dbh1 < 20] == "dead"), mort_ge20 = mean(a1$status[a1$dbh1 >= 20] == "dead"),
             ks_p = suppressWarnings(ks.test(a1$dbh1, a2$dbh2)$p.value)) }))
rownames(sm) <- NULL
write.csv(sm, file.path(out, "size_structure_summary.csv"), row.names = FALSE)
print(sm, digits = 3)

## figure
FC <- c(Died = CFF_CAT[["orange"]], Survived = CFF_CAT[["blue"]], Recruit = CFF_CAT[["aqua"]])
lab <- sm; lab$transect <- factor(lab$transect, lev)
lab$txt1 <- sprintf("1996\n%.0f stems/ha\n%.1f m²/ha\nmedian %.1f cm", lab$stems_ha_1996, lab$ba_m2ha_1996, lab$median_dbh_1996)
lab$txt2 <- sprintf("%d\n%.0f stems/ha\n%.1f m²/ha\nmedian %.1f cm", lab$resurvey_year, lab$stems_ha_resurvey, lab$ba_m2ha_resurvey, lab$median_dbh_resurvey)
## bars drawn as rectangles so survivors sit next to the axis on both sides (died / recruits outside)
tab$y <- as.integer(tab$cls)
w <- reshape(tab[, c("transect", "survey", "fate", "y", "per_ha")], idvar = c("transect", "survey", "y"), timevar = "fate", direction = "wide")
w[is.na(w)] <- 0
r <- rbind(transform(w, fate = "Survived", x0 = 0, x1 = per_ha.Survived),
           transform(w[w$survey == "1996", ], fate = "Died", x0 = per_ha.Survived, x1 = per_ha.Survived + per_ha.Died),
           transform(w[w$survey == "Resurvey", ], fate = "Recruit", x0 = per_ha.Survived, x1 = per_ha.Survived + per_ha.Recruit))
sg <- ifelse(r$survey == "1996", -1, 1); r$x0 <- sg * r$x0; r$x1 <- sg * r$x1
r <- r[r$x1 != r$x0, ]; r$transect <- factor(r$transect, lev); r$fate <- factor(r$fate, c("Died", "Survived", "Recruit"))
lim <- max(abs(r$x1)) * 1.05
ylab <- levels(tab$cls)
p <- ggplot(r) +
  geom_rect(aes(xmin = pmin(x0, x1), xmax = pmax(x0, x1), ymin = y - 0.42, ymax = y + 0.42, fill = fate), colour = "white", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = CFF_INK, linewidth = 0.4) +
  facet_wrap(~ transect, nrow = 1) +
  geom_text(data = lab, aes(x = -lim, y = 14.4, label = txt1), inherit.aes = FALSE, hjust = 0, vjust = 1, size = 2.7, colour = CFF_INK, lineheight = 0.95) +
  geom_text(data = lab, aes(x = lim, y = 14.4, label = txt2), inherit.aes = FALSE, hjust = 1, vjust = 1, size = 2.7, colour = CFF_INK, lineheight = 0.95) +
  scale_x_continuous(limits = c(-lim, lim), labels = function(z) format(abs(z), big.mark = ","),
                     breaks = scales::pretty_breaks(5)) +
  scale_y_continuous(breaks = seq_along(ylab), labels = ylab, limits = c(0.5, 14.5), expand = c(0, 0)) +
  scale_fill_manual(values = FC, name = NULL, breaks = c("Died", "Survived", "Recruit"),
                    labels = c(Died = "1996 stems that died", Survived = "Survivors", Recruit = "Recruits (ingrowth past 10 cm)")) +
  labs(x = "Stems per hectare     ←  1996  |  resurvey  →", y = "DBH class (cm)",
       title = "Size structure in 1996 and at the resurvey, by transect",
       caption = "Stems ≥ 10 cm DBH and ≥ 3 m tall, multi-stemmed trees excluded; survivors at their 1996 DBH on the left and resurvey DBH on the right. Resurvey 2017 (Upper, Lower), 2019 (Middle).") +
  theme_classic(base_size = 10) +
  theme(legend.position = "bottom", strip.background = element_blank(), strip.text = element_text(face = "bold", size = 10.5),
        plot.title = element_text(face = "bold"), plot.caption = element_text(colour = CFF_INK2, size = 7.5, hjust = 0),
        panel.grid.major.x = element_line(colour = "#ececec", linewidth = 0.3))
ggsave(file.path(out, "fS1_size_pyramids.png"), p, width = 10, height = 5.6, dpi = 200, device = ragg::agg_png, bg = "white")
cat("done\n")
