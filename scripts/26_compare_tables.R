# Model tables against the model-free estimates, single-child homes: one figure.
#
#   Rscript scripts/26_compare_tables.R [out png]
#
# Reads results/lemma_table_<tag>.csv for the fits named in FITS and the single-child rows
# of results/richness_bands_v6_acc.csv (scripts/24_richness_table.R): richness with rare
# tokens thinned by the hand check (hc_all, 90% interval over children) and the plain count
# of off-form lemmas with 2+ tokens so far. Pooled values only.
# Drafted with Claude Opus 5.5; not yet reviewed by a human.
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args) >= 1) args[1] else "figs/compare_tables_single.png"
FITS <- c("tb18_v4_acc_single" = "Model, v4 (tb18)",
          "tb21_v6_single_base3" = "Model, v6 with merges (tb21 baseline)",
          "tb21_v6_single_pred" = "Model, v6 + 8 difficulty predictors (tb21)")
mod <- do.call(rbind, lapply(names(FITS), function(f) {
  t <- read.csv(file.path("results", paste0("lemma_table_", f, ".csv")))
  data.frame(x = t$on_form_lemmas, y = t$off, lo = t$off_lo, hi = t$off_hi, src = FITS[[f]])
}))
r <- read.csv("results/richness_bands_v6_acc.csv"); r <- r[r$home == "one child", ]
obs <- rbind(data.frame(x = r$mean_ticked, y = r$hc_all, lo = r$hc_all_lo, hi = r$hc_all_hi,
                        src = "Tokens: richness, hand-check thinned"),
             data.frame(x = r$mean_ticked, y = r$heard2, lo = r$heard2_lo, hi = r$heard2_hi,
                        src = "Tokens: off-form lemmas with 2+ tokens"))
# Mayor & Plunkett at raw 50 / 300 / 630 put on the lemma scale (48 / 289 / 592; pooled fit, export v6)
checks <- data.frame(x = c(50, 300, 48, 289, 592), y = c(11, 164, 6, 186, 1216),
                     src = rep(c("Speechome child", "Mayor & Plunkett"), c(2, 3)))
cols <- c("#9ECAE1", "#2171B5", "#08306B", "#D95F02", "grey45")
names(cols) <- c(FITS, unique(obs$src))
fig <- ggplot(mapping = aes(x, y, colour = src)) +
  geom_ribbon(data = mod, aes(ymin = lo, ymax = hi, fill = src), colour = NA, alpha = 0.18, show.legend = FALSE) +
  geom_line(data = mod, linewidth = 0.9) +
  geom_linerange(data = obs, aes(ymin = lo, ymax = hi), alpha = 0.5) +
  geom_line(data = obs, linetype = "22") + geom_point(data = obs, size = 2.2) +
  geom_point(data = checks, aes(shape = src), colour = "black", size = 2.8, stroke = 1) +
  scale_colour_manual(values = cols, name = NULL, breaks = names(cols)) +
  scale_fill_manual(values = cols, guide = "none") +
  scale_shape_manual(values = c("Speechome child" = 4, "Mayor & Plunkett" = 2), name = "Outside checks") +
  labs(title = "Off-form lemmas by checklist score: model tables against the tokens, single-child homes",
       subtitle = "Model: posterior median and 90% band. Tokens: band means over children, 90% intervals over children",
       x = "On-form lemmas (ticked, or known in the model)", y = "Off-form lemmas",
       caption = "Drafted with Claude Opus 5.5; not yet reviewed by a human.") +
  theme_minimal(base_size = 12) + theme(panel.grid.minor = element_blank())
ggsave(out, fig, width = 10.5, height = 6, dpi = 130)
cat("wrote", out, "\n")
