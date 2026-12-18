# The bigger curve: our children's vocabulary at each CDI against published estimates at
# later ages, to see whether the model's top end is plausible on a lifetime scale.
#
#   Rscript scripts/28_bigger_curve.R <admin totals csv> <out png>
#
# <admin totals csv>: from scripts/27_admin_lollipops.R with ADMIN_TOTALS set (per CDI:
# fit, age in months, lemmas ticked, off-form lemmas with 2+ tokens, model off-form).
# Outside estimates: data-raw/later_vocab_estimates.csv (sources, units, receptive or
# productive, and whether the number was checked against the source). Units differ
# (words, lemmas, root meanings; German lemmas count compounds) and most later
# estimates are receptive; Brysbaert et al. (2016) put productive at under half of
# receptive. Speechome: one child's word births to 24 months (results/speechome_path.csv).
# Drafted with Claude Opus 5.5; not yet reviewed by a human.
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
d <- read.csv(args[1]); out <- args[2]
ext <- read.csv("data-raw/later_vocab_estimates.csv")
sp <- read.csv("results/speechome_path.csv")

ours <- rbind(
  data.frame(age = d$age / 12, y = d$on, what = "Checklist: lemmas ticked", fit = d$fit),
  data.frame(age = d$age / 12, y = d$on + d$heard2, what = "+ off-form lemmas with 2+ tokens", fit = d$fit),
  data.frame(age = d$age / 12, y = d$on + d$model, what = "+ off-form lemmas the model imputes", fit = d$fit))
ours <- ours[ours$y > 0 & (ours$what != "+ off-form lemmas the model imputes" | TRUE), ]
# the transcript floor and the checklist are the same for every fit: keep one copy
first <- levels(factor(d$fit))[1]
ours <- ours[ours$what == "+ off-form lemmas the model imputes" | ours$fit == first, ]
ours$series <- ifelse(ours$what == "+ off-form lemmas the model imputes", paste0("Model: ", ours$fit), ours$what)
sp <- data.frame(age = sp$age / 12, y = sp$on_form + sp$off_form)
sp <- sp[sp$y > 0, ]

ext$label <- paste0(ext$source, ifelse(ext$verified, "", " (unverified)"))
ext$kind <- ifelse(ext$modality == "receptive", "receptive", "productive or mixed")
SER <- c("Checklist: lemmas ticked" = "grey55", "+ off-form lemmas with 2+ tokens" = "#D95F02")
mods <- unique(ours$series[startsWith(ours$series, "Model: ")])
SER <- c(SER, stats::setNames(c("#2171B5", "#08306B")[seq_along(mods)], mods))

panel <- function(xlim, ylim, logged) {
  g <- ggplot() +
    geom_point(data = ours, aes(age, y, colour = series), size = 1.6, alpha = 0.55) +
    geom_line(data = sp, aes(age, y), colour = "#1B9E77", linewidth = 0.8) +
    geom_linerange(data = ext[!is.na(ext$lo), ], aes(age_years, ymin = lo, ymax = hi), colour = "grey30") +
    geom_point(data = ext, aes(age_years, estimate, shape = kind, fill = label), size = 3, colour = "grey15") +
    scale_colour_manual(values = SER, name = "BabyView single-child homes, at each CDI") +
    scale_shape_manual(values = c("productive or mixed" = 21, receptive = 24), name = "Published estimate") +
    scale_fill_brewer(palette = "Set3", name = "Source") +
    guides(fill = guide_legend(override.aes = list(shape = 21, size = 3), ncol = 2),
           colour = guide_legend(ncol = 1, override.aes = list(size = 2.5, alpha = 1))) +
    labs(x = "Age (years)", y = "Vocabulary size") +
    theme_minimal(base_size = 12) + theme(panel.grid.minor = element_blank())
  if (logged) g + scale_x_log10(breaks = c(1, 2, 3, 5, 10, 20, 50)) + scale_y_log10(breaks = 10^(1:5), labels = scales::comma) +
    coord_cartesian(xlim = xlim, ylim = ylim)
  else g + scale_y_continuous(labels = scales::comma) + scale_x_continuous(breaks = 1:7) + coord_cartesian(xlim = xlim, ylim = ylim)
}
a <- panel(c(0.8, 65), c(5, 1e5), TRUE) + ggtitle("Log scales, to adulthood")
b <- panel(c(0.8, 7.5), c(0, 6500), FALSE) + ggtitle("Linear scales, to age 7") + theme(legend.position = "none")
leg <- cowplot::get_legend(a + theme(legend.position = "bottom", legend.box = "vertical"))
top <- cowplot::plot_grid(a + theme(legend.position = "none"), b, nrow = 1)
title <- cowplot::ggdraw() + cowplot::draw_label(paste0(
  "Vocabulary across the lifespan: BabyView children at each CDI against published estimates\n",
  "Green line: Speechome child (word births). Triangles are receptive; Brysbaert et al. (2016) put productive at under half of receptive.\n",
  "Units differ: words, lemmas, root meanings; German lemmas count compounds. Grades put at age grade + 6."),
  x = 0.01, hjust = 0, size = 11)
cap <- cowplot::ggdraw() + cowplot::draw_label("Real children, no labels. Drafted with Claude Opus 5.5; not yet reviewed by a human.", x = 0.99, hjust = 1, size = 9)
fig <- cowplot::plot_grid(title, top, leg, cap, ncol = 1, rel_heights = c(0.12, 1, 0.42, 0.04))
ggsave(out, fig, width = 14, height = 9.5, dpi = 130, bg = "white")
cat("wrote", out, "\n")
