# Off-form difficulties against parent report: the TEDS age-3 checklist (2026-12-19).
#
# The model places off-form lemmas on the checklist's difficulty scale from tokens alone.
# The TEDS study's 100-word checklist at age 3 (British English; Dale et al. 2003; in
# Wordbank as English (British) "TEDS Threes", CC-BY) has parent report for words on the
# Words & Sentences form and for words off it. So:
#   1. item difficulties for the 100 words from the TEDS answers (conditional maximum
#      likelihood, no assumption about abilities; R/rasch.R);
#   2. the words also on Words & Sentences put the two scales together: one shift, the
#      mean difference from their Wordbank (Thal) difficulties (one-parameter models on
#      both sides, so the slope should be 1; it is reported as a check);
#   3. the off-form words' difficulties on that scale, against the fit's mean line for
#      their word class and rarity.
# The model's off-form difficulties are for knowing a word and TEDS's for a parent's tick.
# They are comparable if parents miss off-form words as they miss checklist words of the
# same difficulty (the on-form difficulties the model fixes are themselves fitted to ticks).
#
# Writes data/teds_threes_{items,scores}.csv (item totals and score counts, the only
# things read from Wordbank), results/teds_threes_{items,summary,link,table,like}.csv,
# figs/teds_threes.png.
#
#   Rscript scripts/34_teds_threes.R [fit summary rds] [Wordbank tables dir]
#
# The Wordbank directory (parquet tables as fetched by wordbank-datapage; v3.5 here) is
# needed only when the two files in data/ are missing.

suppressPackageStartupMessages(library(ggplot2))
source("R/fit_lemma.R"); source("R/estimand.R"); source("R/rasch.R")
args <- commandArgs(trailingOnly = TRUE)
fit_file <- if (length(args) >= 1) args[1] else "fits/lemma_tb25_s1/real_summary.rds"
wb_dir <- if (length(args) >= 2) args[2] else "~/Projects/wordbank/wordbank-datapage/data"

# ---- TEDS item totals and score counts -------------------------------------------------
if (!file.exists("data/teds_threes_items.csv")) {
  it <- as.data.frame(arrow::read_parquet(file.path(wb_dir, "items.parquet")))
  it <- it[it$language == "English (British)" & it$form == "TEDS Threes" & it$item_kind == "word", ]
  r <- as.data.frame(arrow::read_parquet(
    file.path(wb_dir, "item_responses", "english_british_teds_threes.parquet"),
    col_select = c("data_id", "item_id", "produces")))
  r <- r[r$item_id %in% it$item_id, ]
  stopifnot(!anyNA(r$produces), all(table(r$data_id) == nrow(it)))       # complete forms
  it$n_yes <- as.integer(tapply(r$produces, r$item_id, sum)[it$item_id])
  it$n <- length(unique(r$data_id))
  sc <- tabulate(tapply(r$produces, r$data_id, sum) + 1, nrow(it) + 1)
  utils::write.csv(it[c("item_definition", "uni_lemma", "n_yes", "n")],
                   "data/teds_threes_items.csv", row.names = FALSE)
  utils::write.csv(data.frame(score = 0:nrow(it), n = sc), "data/teds_threes_scores.csv",
                   row.names = FALSE)
}
teds <- utils::read.csv("data/teds_threes_items.csv")
scores <- utils::read.csv("data/teds_threes_scores.csv")
teds$delta_teds <- rasch_cml(teds$n_yes, scores$n)

# ---- match to the lexicon --------------------------------------------------------------
s <- readRDS(fit_file)
L <- s$lemmas; sc <- stats::setNames(s$scalars$median, s$scalars$variable)
lp <- log(L$p); lp0 <- stats::median(lp[!L$on_form])
teds$lemma <- tolower(trimws(gsub("\\s*\\(.*\\)|\\*", "", teds$item_definition)))
# Forms the rule above leaves unmatched. Left out: "kate" (no gloss, not identifiable),
# multi-word and British-only items (cream cracker, plaster/bandage, settee/sofa, on top of)
# and "were" / "those" (inflected forms of lemmas the form asks in several items).
fix <- c(beads = "bead", "forget/forgot" = "forget", "hose/hose-pipe" = "hose", "need to" = "need",
         tyre = "tire", lost = "lose")
teds$lemma[teds$lemma %in% names(fix)] <- fix[teds$lemma[teds$lemma %in% names(fix)]]
teds$lemma[teds$lemma %in% c("kate", "were", "those")] <- NA
m <- match(teds$lemma, L$lemma)
teds$status <- ifelse(is.na(m), "unmatched", ifelse(L$on_form[m], "on-form", "off-form"))
teds$cls <- L$cls[m]; teds$rarity <- lp0 - lp[m]
d <- utils::read.csv("data/on_form_delta.csv")
teds$delta_ws <- ifelse(teds$status == "on-form", d$delta[match(teds$lemma, d$lemma)], NA)
teds$model_line <- ifelse(teds$status == "off-form",
  sc[paste0("a_off[", teds$cls, "]")] + sc[paste0("beta_off[", teds$cls, "]")] * teds$rarity, NA)
off_ix <- match(teds$lemma, L$lemma[!L$on_form])                     # position among off-form
teds$model_lemma <- teds$model_line + sc[["tau_off"]] * unname(s$z_off)[off_ix]

# ---- link the scales through the on-form words -----------------------------------------
on <- teds[teds$status == "on-form" & !is.na(teds$delta_ws), ]
shift <- mean(on$delta_ws - on$delta_teds)
teds$linked <- teds$delta_teds + shift
on$linked <- on$delta_teds + shift
link <- c(n = nrow(on), shift = shift, cor = stats::cor(on$delta_ws, on$delta_teds),
          sd_ws = stats::sd(on$delta_ws), sd_teds = stats::sd(on$delta_teds),
          resid_sd = stats::sd(on$delta_ws - on$linked),
          slope_teds_on_ws = stats::coef(stats::lm(delta_teds ~ delta_ws, on))[[2]])
# The other standard link: match mean and sd (lets the units differ).
ms <- function(x) mean(on$delta_ws) + stats::sd(on$delta_ws) / stats::sd(on$delta_teds) * (x - mean(on$delta_teds))
teds$linked_ms <- ms(teds$delta_teds)

# ---- compare ---------------------------------------------------------------------------
off <- teds[teds$status == "off-form", ]
cmp <- function(x, label, col = "linked") {
  dif <- x[[col]] - x$model_line
  # se: the words' scatter and the link's own uncertainty (the shift is a mean of nrow(on))
  data.frame(set = label, link = col, n = nrow(x), teds_mean = mean(x[[col]]),
             model_line_mean = mean(x$model_line), diff = mean(dif),
             se = sqrt(stats::var(dif) / nrow(x) + link[["resid_sd"]]^2 / link[["n"]]),
             diff_lemma = mean(x[[col]] - x$model_lemma), sd_diff = stats::sd(dif),
             cor_with_line = stats::cor(x[[col]], x$model_line),
             cor_with_lemma = stats::cor(x[[col]], x$model_lemma))
}
british <- c("pavement", "trolley", "football")
summ <- rbind(cmp(off, "all off-form"), cmp(off, "all off-form", "linked_ms"),
              cmp(off[off$cls == 1, ], "off-form nouns"),
              cmp(off[off$cls != 1, ], "off-form other classes"),
              cmp(off[!off$lemma %in% british, ], "without British-only words"),
              cmp(off[off$rarity < stats::median(off$rarity), ], "commoner half"),
              cmp(off[off$rarity >= stats::median(off$rarity), ], "rarer half"))
cat("Link through", link[["n"]], "on-form words: shift", round(link[["shift"]], 2), "| cor",
    round(link[["cor"]], 2), "| sd W&S", round(link[["sd_ws"]], 2), "TEDS", round(link[["sd_teds"]], 2),
    "| residual sd", round(link[["resid_sd"]], 2), "| slope TEDS on W&S", round(link[["slope_teds_on_ws"]], 2), "\n")
rk <- rank(-L$p[!L$on_form])[match(off$lemma, L$lemma[!L$on_form])]
cat("Off-form test words by frequency rank among the", sum(!L$on_form), "off-form lemmas:",
    paste(names(table(cut(rk, c(0, 500, 1000, 2000, 3000, 6000)))), table(cut(rk, c(0, 500, 1000, 2000, 3000, 6000))), collapse = "  "), "\n")
cat("On-form link words, W&S difficulty: range", round(range(on$delta_ws), 1), "; off-form words, TEDS on the W&S scale:",
    round(range(off$linked), 1), "; model line:", round(range(off$model_line), 1), "\n\n")
num <- vapply(summ, is.numeric, TRUE)
print(cbind(summ[!num], round(summ[num], 2)), row.names = FALSE)

# ---- what the difference would do to the table, if these words stood for all ------------
# Off-form lemmas a parent would tick at a given number of on-form lemmas ticked, on the tick
# scale (ability at which the expected ticks equal the score, Thal difficulties), with the
# whole off-form mean line moved by the difference found above.
on_all <- d$delta[match(L$lemma[L$on_form], d$lemma)]
on_all[is.na(on_all)] <- stats::median(on_all, na.rm = TRUE)
TICKED <- c(100, 200, 300, 400, 500, 560)
th <- score_abilities(on_all, TICKED)
mu <- sc[paste0("a_off[", L$cls[!L$on_form], "]")] + sc[paste0("beta_off[", L$cls[!L$on_form], "]")] * (lp0 - lp)[!L$on_form]
gh <- statmod::gauss.quad.prob(40, "normal")
off_count <- function(shift_by) vapply(th, function(t)
  sum(gh$weights * vapply(gh$nodes, function(z) sum(stats::plogis(t - mu - shift_by - sc[["tau_off"]] * z)), 0)), 0)
dd <- summ$diff[1]; se <- summ$se[1]
tab <- data.frame(ticked = TICKED, as_fitted = off_count(0), shifted = off_count(dd),
                  shifted_lo = off_count(dd + 2 * se), shifted_hi = off_count(dd - 2 * se))
cat("\nOff-form lemmas at each ticked count, mean line as fitted and moved by", round(dd, 2), "(2 se either way):\n")
print(round(tab), row.names = FALSE)

utils::write.csv(teds[order(teds$status, teds$linked),
                      c("item_definition", "lemma", "status", "cls", "rarity", "n_yes", "n", "delta_teds",
                        "linked", "linked_ms", "delta_ws", "model_line", "model_lemma")],
                 "results/teds_threes_items.csv", row.names = FALSE)
utils::write.csv(summ, "results/teds_threes_summary.csv", row.names = FALSE)

# ---- the same question without assuming the two scales share a unit (added 2026-12-20) ---
# Over the range of model difficulty that on-form and off-form words share: are off-form
# words as easy in TEDS as on-form words of the same model difficulty? (R/rasch.R)
known <- teds$status != "unmatched"
like <- do.call(rbind, lapply(c("model_line", "model_lemma"), function(v) cbind(
  off_form_difficulty = c(model_line = "class and rarity line", model_lemma = "lemma estimate")[[v]],
  like_with_like(-teds$delta_teds[known], ifelse(teds$status == "off-form", teds[[v]], teds$delta_ws)[known],
                 (teds$status == "off-form")[known]))))
cat("\nOff-form against on-form words at the same model difficulty (step: TEDS logits, off minus on):\n")
print(cbind(like[1], round(like[-1], 2)), row.names = FALSE)
utils::write.csv(like, "results/teds_threes_like.csv", row.names = FALSE)
utils::write.csv(as.data.frame(t(link)), "results/teds_threes_link.csv", row.names = FALSE)
utils::write.csv(tab, "results/teds_threes_table.csv", row.names = FALSE)

# ---- figure ----------------------------------------------------------------------------
pl <- rbind(data.frame(x = on$delta_ws, y = on$linked, word = on$lemma,
                       set = "on Words & Sentences: Wordbank (Thal) difficulty"),
            data.frame(x = off$model_line, y = off$linked, word = off$lemma,
                       set = "off the form: the fit's line for its class and rarity"))
p <- ggplot(pl, aes(x, y, colour = set)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey60", linetype = 2) +
  geom_point(size = 1.2) +
  ggrepel::geom_text_repel(aes(label = word), size = 2.3, max.overlaps = 30, segment.size = 0.15,
                           show.legend = FALSE) +
  scale_colour_manual(values = c("#D55E00", "#0072B2")) +
  labs(x = "difficulty the model uses (logits)", y = "difficulty from TEDS parent report at age 3, on the same scale",
       colour = NULL, title = "Off-form difficulties against parent report: TEDS age-3 checklist",
       subtitle = sprintf("%d words on Words & Sentences set the scale (one shift); %d off-form words are the test. Dashed: equal.",
                          nrow(on), nrow(off)),
       caption = "Wordbank v3.5, TEDS (Dale et al. 2003). Drafted with Claude Fable 5.2; not yet reviewed by a human.") +
  theme_minimal(base_size = 9) + theme(legend.position = "bottom", panel.grid.minor = element_blank())
ggsave("figs/teds_threes.png", p, width = 8, height = 7, dpi = 150)
