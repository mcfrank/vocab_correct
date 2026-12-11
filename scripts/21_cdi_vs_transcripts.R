# Which words do the checklist and the transcripts each pick up? EXPLORATORY figures.
#
# At every CDI a lemma is "ticked" (the parent's answer) and/or "heard" (2+ accepted
# child-labelled tokens in the child's transcripts up to and including that month).
# Administrations are grouped by age and by how much had been recorded by then (other
# speakers' tokens so far, split at the median within the age group).
#   figs/cdi_vs_transcripts_counts.png   lemmas per administration: ticked and heard,
#                                        ticked only, heard only, off-form heard
#   figs/cdi_vs_transcripts_words.png    checklist lemmas: share of administrations ticked
#                                        against share heard, words named at the extremes
#   figs/cdi_vs_transcripts_offform.png  off-form lemmas heard most often
#   figs/children/cdi_vs_transcripts_children.png  the first figure child by child
# With LEMMA_MERGES set the files end in _merged.
# Children: homes with no known other child by default (the flag file's single-child homes
# plus children with no flag); HOMES=all takes everyone. Shares are pooled over
# administrations; a group needs 8+ administrations from 5+ children to be drawn.
#
#   Rscript scripts/21_cdi_vs_transcripts.R [export dir] [child count columns]
# Drafted with Claude Fable 5.2; not yet reviewed by a human.

suppressPackageStartupMessages({ library(ggplot2); library(ggrepel) })
for (f in c("lexicon.R", "simulate.R", "model_data.R", "babyview_data.R")) source(file.path("R", f))
args <- commandArgs(trailingOnly = TRUE)
bv_dir <- if (length(args) >= 1) args[1] else "data/babyview_v4"
child_n <- if (length(args) >= 2) strsplit(args[2], ",")[[1]] else c("n_s50", "n_s80")
lexm <- prep_lexicon(read.csv("data/lexicon.csv"), read.csv("data/on_form_delta.csv"))
merges <- read_merges()        # LEMMA_MERGES=data-raw/lemma_merges.csv folds variants into their lemma
if (!is.null(merges)) lexm <- merge_lexicon(lexm, merges)
bv <- load_babyview(bv_dir, lexm, read.csv("data/childes_form_stem.csv", na.strings = NULL),
                    read.csv("data-raw/cdi_item_overrides.csv", na.strings = NULL), child_n = child_n, merges = merges)
mt <- read.csv(file.path(bv_dir, "month_totals.csv"))
kids <- sort(unique(bv$cdi$child_id))
ff <- file.path(bv_dir, "child_flags.csv")
if (Sys.getenv("HOMES") != "all" && file.exists(ff)) {
  fl <- read.csv(ff)
  kids <- setdiff(kids, fl$child_id[fl$multi_child_home %in% c(TRUE, 1, "True", "TRUE", "true")])
}
who <- if (Sys.getenv("HOMES") == "all") "all children" else "homes with no known other child"
AGES <- c(-1, 16, 21, 26, 99); AGE_LABELS <- c("16 months and under", "17 to 21", "22 to 26", "27 and up")
CLS <- c("nouns", "predicates", "function words", "other")

# one row per administration and lemma
rows <- list()
for (id in kids) {
  cdi <- bv$cdi[bv$cdi$child_id == id, ]
  cc <- bv$child_counts[bv$child_counts$child_id == id & bv$child_counts$lemma %in% lexm$lemma, ]
  for (a in sort(unique(cdi$age_month))) {
    rec <- sum(mt$n_other_lexicon[mt$child_id == id & mt$age_month <= a])
    if (rec == 0) next
    k <- tapply(cc$n[cc$age_month <= a], cc$lemma[cc$age_month <= a], sum)
    cd <- cdi[cdi$age_month == a, ]
    rows[[length(rows) + 1]] <- data.frame(
      child = id, age = a, recorded = rec, lemma = lexm$lemma, on_form = lexm$on_form, cls = CLS[lexm$cls],
      ticked = cd$produces[match(lexm$lemma, cd$lemma)],
      heard = as.integer(!is.na(k[lexm$lemma]) & k[lexm$lemma] >= 2))
  }
}
d <- do.call(rbind, rows)
d <- d[!(d$on_form & is.na(d$ticked)), ]               # checklist lemmas this form did not ask
d$age_group <- cut(d$age, AGES, labels = AGE_LABELS)
adm <- unique(d[c("child", "age", "recorded", "age_group")])
adm$amount <- NA
for (g in AGE_LABELS) {
  i <- adm$age_group == g
  adm$amount[i] <- ifelse(adm$recorded[i] > stats::median(adm$recorded[i]), "More recorded", "Less recorded")
}
d <- merge(d, adm[c("child", "age", "amount")])
adm$one <- 1; d$one <- 1
size <- stats::aggregate(cbind(administrations = one) ~ age_group + amount, adm, sum)
size$children <- stats::aggregate(child ~ age_group + amount, adm, function(x) length(unique(x)))$child
size$median_recorded <- round(stats::aggregate(recorded ~ age_group + amount, adm, stats::median)$recorded)
cat("groups (", who, "):\n"); print(size, row.names = FALSE)
ok <- size[size$administrations >= 8 & size$children >= 5, c("age_group", "amount")]
d <- merge(d, ok); adm <- merge(adm, ok)
note <- sprintf("Exploratory; %s, accepted tokens. Heard = 2+ tokens so far. Drafted with Claude Fable 5.2; not yet reviewed by a human.", who)
base <- theme_minimal(base_size = 12) + theme(panel.grid.minor = element_blank(), plot.caption = element_text(colour = "grey40", size = 8))
dir.create("figs", showWarnings = FALSE)
sfx <- if (is.null(merges)) "" else "_merged"
n_adm <- stats::aggregate(cbind(n_adm = one) ~ age_group + amount, adm, sum)

# 1. lemmas per administration by kind
d$kind <- ifelse(!d$on_form, ifelse(d$heard == 1, "Off-form, heard", NA),
                 ifelse(d$ticked == 1 & d$heard == 1, "Ticked and heard",
                        ifelse(d$ticked == 1, "Ticked, not heard", ifelse(d$heard == 1, "Not ticked, heard", NA))))
KINDS <- c("Off-form, heard", "Not ticked, heard", "Ticked and heard", "Ticked, not heard")
cnt <- merge(stats::aggregate(cbind(n = one) ~ age_group + amount + kind, d[!is.na(d$kind), ], sum), n_adm)
cnt$per_adm <- cnt$n / cnt$n_adm; cnt$kind <- factor(cnt$kind, KINDS)
print(reshape(cnt[c("age_group", "amount", "kind", "per_adm")], idvar = c("age_group", "amount"), timevar = "kind", direction = "wide"), digits = 3, row.names = FALSE)
g1 <- ggplot(cnt, aes(amount, per_adm, fill = kind)) + geom_col(colour = "white", linewidth = 0.3) +
  facet_wrap(~age_group, nrow = 1) +
  scale_fill_manual(values = stats::setNames(c("#D55E00", "#E69F00", "#0072B2", "#9ecae1"), KINDS), name = NULL) +
  labs(title = "Lemmas per administration: checklist against transcripts", x = NULL, y = "Lemmas per administration", caption = note) +
  base + theme(axis.text.x = element_text(angle = 20, hjust = 1))
ggsave(sprintf("figs/cdi_vs_transcripts_counts%s.png", sfx), g1, width = 11, height = 5.5, dpi = 130)

# 2. checklist lemmas: share ticked against share heard
w <- stats::aggregate(cbind(ticked, heard, n = one) ~ lemma + cls + age_group + amount, d[d$on_form, ], sum)
w$p_ticked <- w$ticked / w$n; w$p_heard <- w$heard / w$n
w <- w[w$n >= 8, ]
w$gap <- w$p_heard - w$p_ticked
lab <- do.call(rbind, lapply(split(w, list(w$age_group, w$amount), drop = TRUE), function(x) {
  x[unique(c(order(-x$gap)[1:8], order(x$gap)[1:8])), ]
}))
g2 <- ggplot(w, aes(p_ticked, p_heard, colour = cls)) +
  geom_abline(colour = "grey60") + geom_jitter(width = 0.012, height = 0.012, alpha = 0.45, size = 0.9) +
  geom_text_repel(data = lab, aes(label = lemma), size = 2.9, max.overlaps = 30, show.legend = FALSE,
                  segment.colour = "grey60", min.segment.length = 0) +
  facet_grid(amount ~ age_group) + coord_equal() +
  scale_colour_manual(values = c(nouns = "#0072B2", predicates = "#D55E00", "function words" = "#009E73", other = "#CC79A7"), name = "Word class") +
  scale_x_continuous(breaks = c(0, 0.5, 1)) + scale_y_continuous(breaks = c(0, 0.5, 1)) +
  labs(title = "Checklist lemmas: how often ticked, how often heard in the transcripts",
       subtitle = "One dot per lemma. Above the line: heard more often than ticked. Named: the eight furthest each side.",
       x = "Share of administrations where the parent ticked it", y = "Share where it was heard", caption = note) + base
ggsave(sprintf("figs/cdi_vs_transcripts_words%s.png", sfx), g2, width = 14, height = 8, dpi = 130)

# 3. off-form lemmas heard most often
o <- stats::aggregate(cbind(heard, n = one) ~ lemma + cls + age_group + amount, d[!d$on_form, ], sum)
o$p_heard <- o$heard / o$n
top <- do.call(rbind, lapply(split(o, list(o$age_group, o$amount), drop = TRUE), function(x) x[order(-x$p_heard)[1:20], ]))
top$key <- paste(top$lemma, top$age_group, top$amount)
top$key <- factor(top$key, top$key[order(top$p_heard)])
g3 <- ggplot(top, aes(p_heard, key, fill = cls)) + geom_col() +
  facet_wrap(amount ~ age_group, scales = "free_y", nrow = 2) +
  scale_y_discrete(labels = function(k) sub(" .*", "", k)) +
  scale_fill_manual(values = c(nouns = "#0072B2", predicates = "#D55E00", "function words" = "#009E73", other = "#CC79A7"), name = "Word class") +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
  labs(title = "Off-form lemmas heard most often", subtitle = "The twenty with the highest share of administrations where heard",
       x = "Share of administrations where it was heard", y = NULL, caption = note) + base + theme(axis.text.y = element_text(size = 8))
ggsave(sprintf("figs/cdi_vs_transcripts_offform%s.png", sfx), g3, width = 14, height = 9, dpi = 130)
cat(sprintf("wrote figs/cdi_vs_transcripts_{counts,words,offform}%s.png\n", sfx))

# 4. the same four kinds, child by child, at each of the child's administrations: the six
#    children with most accepted tokens and 3+ administrations. Real children: the figure
#    goes under figs/children/ (git-ignored).
tok <- tapply(bv$child_counts$n, bv$child_counts$child_id, sum)[as.character(kids)]
n_adm_child <- table(factor(adm$child, kids))
tok[is.na(tok) | n_adm_child < 3] <- -1
dense <- kids[order(-tok)][seq_len(min(6, sum(tok >= 0)))]
pc <- stats::aggregate(cbind(n = one) ~ child + age + kind, d[d$child %in% dense & !is.na(d$kind), ], sum)
pc$kind <- factor(pc$kind, KINDS)
pc$panel <- factor(sprintf("Child %s", LETTERS[match(pc$child, dense)]))
g4 <- ggplot(pc, aes(age, n, fill = kind)) + geom_col(colour = "white", linewidth = 0.3, width = 1.6) +
  facet_wrap(~panel, scales = "free") +
  scale_fill_manual(values = stats::setNames(c("#D55E00", "#E69F00", "#0072B2", "#9ecae1"), KINDS), name = NULL) +
  labs(title = "Checklist against transcripts, child by child", subtitle = "One bar per CDI administration; the six children with most accepted tokens",
       x = "Age at the CDI (months)", y = "Lemmas", caption = paste("Real children; not for the repository.", note)) + base
dir.create("figs/children", showWarnings = FALSE)
ggsave(sprintf("figs/children/cdi_vs_transcripts_children%s.png", sfx), g4, width = 13, height = 7.5, dpi = 130)
cat(sprintf("wrote figs/children/cdi_vs_transcripts_children%s.png\n", sfx))
