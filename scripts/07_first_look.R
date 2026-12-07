# First look at the real paired data, without the Stan model.
#
# EXPLORATORY. A moment estimate ("rate mixing", see R/babyview_data.R) of how many
# off-form lemmas the BabyView children produce, with three figures:
#   figs/evidence_rates.png   child-labelled tokens per adult token, by group
#   figs/selection.png        share of children producing a lemma, by frequency rank
#   figs/sorted_curve.png     Mayor & Plunkett-style sorted curve with form lemmas marked
# and results/first_look_bins.csv, results/first_look_totals.csv.
# Run from the project root: Rscript scripts/07_first_look.R

suppressPackageStartupMessages(library(ggplot2))
for (f in c("lexicon.R", "simulate.R", "model_data.R", "babyview_data.R")) source(file.path("R", f))
set.seed(1)

lexm <- prep_lexicon(read.csv("data/lexicon.csv"), read.csv("data/on_form_delta.csv"))
bv <- load_babyview("data/babyview", lexm,
                    read.csv("data/childes_form_stem.csv", na.strings = NULL),
                    read.csv("data-raw/cdi_item_overrides.csv", na.strings = NULL))
d <- pair_table(bv, lexm)
BREAKS <- c(0, 9, 24, 49, 99, 199, 1e9)
LABELS <- c("1-9", "10-24", "25-49", "50-99", "100-199", "200+")
d$bin <- cut(d$A, BREAKS, labels = LABELS)       # lemmas the adults never said: no rate
kids <- unique(d$child)

totals <- function(dd) {
  rm <- rate_mixing(dd[!is.na(dd$bin), ])
  n_kids <- length(unique(dd$child))
  c(off_known = sum(pmin(pmax(rm$pi, 0), 1) * rm$n_off) / n_kids,
    on_known = sum(dd$group == "on-form, parent: yes") / n_kids)
}
boot <- replicate(1000, {
  s <- sample(kids, replace = TRUE)
  dd <- do.call(rbind, lapply(seq_along(s), function(j) transform(d[d$child == s[j], ], child = j)))
  rm <- rate_mixing(dd[!is.na(dd$bin), ])
  c(totals(dd), unlist(rm[c("rate_no", "rate_yes", "rate_off", "pi")]))
})
ci <- function(rows) t(apply(boot[rows, , drop = FALSE], 1, quantile, c(0.025, 0.975), na.rm = TRUE))

rm <- rate_mixing(d[!is.na(d$bin), ])
nb <- length(LABELS)
bins <- cbind(rm, pi_lo = ci(2 + 3 * nb + 1:nb)[, 1], pi_hi = ci(2 + 3 * nb + 1:nb)[, 2])
tot <- totals(d)
ratio_ci <- quantile(boot["off_known", ] / boot["on_known", ], c(0.025, 0.975))
tot_tab <- data.frame(
  quantity = c("on-form lemmas produced (parent report, last CDI)", "off-form lemmas produced (estimate)",
               "off-form / on-form"),
  estimate = round(c(tot["on_known"], tot["off_known"], tot["off_known"] / tot["on_known"]), 2),
  lo = round(c(ci(2)[1], ci(1)[1], ratio_ci[1]), 2), hi = round(c(ci(2)[2], ci(1)[2], ratio_ci[2]), 2))
dir.create("results", showWarnings = FALSE); dir.create("figs", showWarnings = FALSE)
write.csv(bins, "results/first_look_bins.csv", row.names = FALSE)
write.csv(tot_tab, "results/first_look_totals.csv", row.names = FALSE)
print(bins, digits = 3, row.names = FALSE); print(tot_tab, row.names = FALSE)

COL <- c("on-form, parent: yes" = "#2a78d6", "on-form, parent: no" = "#eb6834", "off-form" = "#1baf7a")
NOTE <- "Exploratory; figure drafted with Claude Fable 5.2, not yet reviewed. BabyView, 22 children."
base <- theme_minimal(base_size = 13) +
  theme(panel.grid.minor = element_blank(), legend.position = "none",
        plot.caption = element_text(colour = "grey40", size = 8, hjust = 0),
        plot.title.position = "plot", plot.caption.position = "plot")

# Figure 1: the evidence.
r <- data.frame(bin = factor(rep(LABELS, 3), LABELS),
                group = rep(c("on-form, parent: no", "on-form, parent: yes", "off-form"), each = nb),
                rate = c(rm$rate_no, rm$rate_yes, rm$rate_off),
                lo = ci(2 + 1:(3 * nb))[, 1], hi = ci(2 + 1:(3 * nb))[, 2])
lab <- r[r$bin == "200+", ]
p1 <- ggplot(r, aes(bin, rate, colour = group, group = group)) +
  geom_linerange(aes(ymin = lo, ymax = hi), linewidth = 0.6, alpha = 0.5,
                 position = position_dodge(width = 0.25)) +
  geom_line(linewidth = 0.8, position = position_dodge(width = 0.25)) +
  geom_point(size = 2.6, position = position_dodge(width = 0.25)) +
  geom_text(data = lab, aes(label = group), hjust = 0, nudge_x = 0.22, size = 3.8, colour = "grey20") +
  scale_colour_manual(values = COL) + scale_y_continuous(limits = c(0, NA)) +
  scale_x_discrete(expand = expansion(add = c(0.4, 2.2))) +
  labs(title = "Words the parent reports are said about twice as often; off-form words start at the floor",
       subtitle = "Child-labelled tokens per adult token of the same lemma, 17 months to last CDI (child bootstrap 95%)",
       x = "Adult tokens of the lemma around that child", y = "Child-labelled tokens per adult token",
       caption = NOTE) + base
ggsave("figs/evidence_rates.png", p1, width = 9.5, height = 5.2, dpi = 150, bg = "white")

# Per-lemma share of children producing it: observed on the form, estimated off it.
d$pi <- NA_real_
onf <- d$group != "off-form"
d$pi[onf] <- as.numeric(d$group[onf] == "on-form, parent: yes")
pi_bin <- pmin(pmax(rm$pi, 0), 1)
d$pi[!onf] <- ifelse(is.na(d$bin[!onf]), 0, pi_bin[as.integer(d$bin[!onf])])
lem <- aggregate(pi ~ lemma, d, mean)
lem <- merge(lem, lexm[c("lemma", "on_form", "p")], by = "lemma")
lem$freq_rank <- rank(-lem$p, ties.method = "first")
lem$where <- ifelse(lem$on_form, "on the form (parent report)", "off the form (estimate)")

# Figure 2: selection. Lines join means within bins of log frequency rank.
lem$rbin <- cut(log10(lem$freq_rank), seq(0, 4, by = 0.4), include.lowest = TRUE)
bm <- aggregate(cbind(pi, freq_rank) ~ rbin + where, lem, mean)
nn <- aggregate(pi ~ rbin + where, lem, length)
bm <- bm[nn$pi >= 5, ]
WCOL <- c("on the form (parent report)" = "#2a78d6", "off the form (estimate)" = "#1baf7a")
p2 <- ggplot(lem, aes(freq_rank, pi, colour = where)) +
  geom_point(data = lem[!lem$on_form, ], size = 0.7, alpha = 0.3) +
  geom_point(data = lem[lem$on_form, ], size = 1.2, alpha = 0.45) +
  geom_line(data = bm, linewidth = 1.2) + geom_point(data = bm, size = 3) +
  annotate("text", x = 420, y = 0.93, label = "on the form (parent report)", hjust = 0, size = 3.9) +
  annotate("text", x = 300, y = 0.03, label = "off the form (estimate)", hjust = 1, size = 3.9) +
  scale_colour_manual(values = WCOL) +
  scale_x_log10() + coord_cartesian(ylim = c(0, 1)) +
  labs(title = "Off the form, production falls steeply with rarity; on the form it barely depends on frequency",
       subtitle = "Each small point is a lemma; large points are means within frequency bands (5 or more lemmas).",
       x = "Frequency rank in child-directed speech (CHILDES, log scale)",
       y = "Share of children producing the lemma", caption = NOTE) + base +
  theme(plot.title = element_text(size = 13))
ggsave("figs/selection.png", p2, width = 9.5, height = 5.2, dpi = 150, bg = "white")

# Figure 3: sorted curve, form lemmas marked.
lem <- lem[order(-lem$pi, lem$freq_rank), ]
lem$idx <- seq_len(nrow(lem))
on_area <- sum(lem$pi[lem$on_form]); off_area <- sum(lem$pi[!lem$on_form])
p3 <- ggplot(lem, aes(idx, pi)) +
  geom_area(fill = "grey85") + geom_line(linewidth = 0.6, colour = "grey25") +
  geom_rug(data = lem[lem$on_form, ], sides = "b", colour = "#2a78d6", alpha = 0.35, length = unit(0.05, "npc")) +
  annotate("text", x = 1500, y = 0.75, hjust = 0, size = 3.9, lineheight = 1.1,
           label = sprintf("Area under the curve = mean vocabulary\n%.0f lemmas on the form (blue ticks)\n+ %.0f off the form = %.0f",
                           on_area, off_area, on_area + off_area)) +
  scale_x_continuous(limits = c(0, 3000)) + coord_cartesian(ylim = c(0, 1)) +
  labs(title = "Form lemmas crowd the top of the sorted curve; the off-form tail is long and low",
       subtitle = "All 5,737 lexicon lemmas sorted by the share of children producing them (first 3,000 shown)",
       x = "Lemma rank (sorted by share of children producing it)",
       y = "Share of children producing the lemma", caption = NOTE) + base
ggsave("figs/sorted_curve.png", p3, width = 9.5, height = 5.2, dpi = 150, bg = "white")
