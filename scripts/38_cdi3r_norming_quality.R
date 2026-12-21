# Is the CDI-IIIR norming sample sound? (2026-12-20)
#
# scripts/37 found the pilot's ticks following Words & Sentences difficulty weakly, and
# shared words ticked less often than in Wordbank. Before reading anything into a
# comparison with the fit, the larger sample (the norming study, 100-word v2 form, a
# Prolific sample) is checked on its own:
#   A. do scores rise with age, and how reliable is the score;
#   B. do the items behave (every item's tick rate against age, item-rest correlations,
#      which words are easiest and hardest, shared words against Wordbank Words &
#      Sentences at the ages the two overlap);
#   C. careless or random responding: forms with nothing ticked, forms that do not tick
#      the easiest words, and person fit (does a form's pattern follow the sample's own
#      item order as well as answers from a Rasch model at the same score would);
#   D. does leaving the screened forms out change the comparison with the fit.
# Reads the de-identified export and the word table in data/cdi3/ (git-ignored); rows are
# never printed. Aggregates go to results/cdi3r_norming_{age,wordbank,screen,sensitivity}.csv
# (Mike, 2026-12-21: the pilot's aggregate results can be in the repository); the per-word
# and per-form tables (cdi3r_norming_{items,flags}.csv; copyrighted form) and the responses
# of the youngest screened forms (E) stay in data/cdi3/.
#
#   Rscript scripts/38_cdi3r_norming_quality.R [Wordbank tables dir]
# Drafted with Claude Fable 5.2; not yet reviewed by a human.

source("R/fit_lemma.R"); source("R/estimand.R"); source("R/rasch.R")
args <- commandArgs(trailingOnly = TRUE)
wb_dir <- if (length(args) >= 1) args[1] else "~/Projects/wordbank/wordbank-datapage/data"
show <- function(x) { num <- vapply(x, is.numeric, TRUE); print(cbind(x[!num], round(x[num], 2)), row.names = FALSE) }

r <- utils::read.csv("data/cdi3/cdi3r_pilot_responses.csv"); r <- r[r$form == "English_CDI3Rv2", ]
w <- utils::read.csv("data/cdi3/cdi3_words.csv"); w <- w[w$form == "CDI-IIIR v2", ]
d <- utils::read.csv("data/on_form_delta.csv")
w$delta_ws <- ifelse(w$status == "on-form", d$delta[match(w$lemma, d$lemma)], NA)
Y <- tapply(r$produces, list(r$admin_row, r$itemID), sum)[, as.character(w$item_id)]
stopifnot(!anyNA(Y), all(Y %in% 0:1))
age_all <- tapply(r$age_months, r$admin_row, function(a) a[1])[rownames(Y)]
blank <- rowSums(Y) == 0
Y <- Y[!blank, ]; age <- age_all[!blank]; sc <- rowSums(Y); J <- ncol(Y)
on <- w$status == "on-form" & !is.na(w$delta_ws); off <- w$status == "off-form"

# ---- A. age ------------------------------------------------------------------------------
ab <- cut(age, c(27, 30, 33, 36, 39, 42, 45, 50))
age_tab <- data.frame(age = levels(ab), forms = as.vector(table(ab)), blank = as.vector(table(cut(age_all[blank], c(27, 30, 33, 36, 39, 42, 45, 50)))),
                      mean = tapply(sc, ab, mean), q25 = tapply(sc, ab, stats::quantile, .25), median = tapply(sc, ab, stats::median),
                      q75 = tapply(sc, ab, stats::quantile, .75), shared_words = tapply(rowMeans(Y[, on]), ab, mean),
                      off_form_words = tapply(rowMeans(Y[, off]), ab, mean), row.names = NULL)
cat("A. Score (of", J, ") by age in months; share ticking the shared and the off-form words:\n"); show(age_tab)
fit_age <- summary(stats::lm(sc ~ age))
cat(sprintf("score and age: correlation %.2f, %.2f words a month (se %.2f) | split-half reliability (odd and even items) %.2f\n\n",
            stats::cor(sc, age), fit_age$coefficients[2, 1], fit_age$coefficients[2, 2],
            stats::cor(rowSums(Y[, c(TRUE, FALSE)]), rowSums(Y[, c(FALSE, TRUE)]))))

# ---- B. items ----------------------------------------------------------------------------
w$share <- colMeans(Y)
w$age_slope <- apply(Y, 2, function(y) stats::coef(stats::glm(y ~ age, family = stats::binomial))[2])
w$item_rest <- vapply(seq_len(J), function(j) stats::cor(Y[, j], rowSums(Y[, -j])), 0)
cat(sprintf("B. Items rising with age: %d of %d (median %.3f logits a month) | item-rest correlation: median %.2f, lowest %.2f | share ticking: %.2f to %.2f\n",
            sum(w$age_slope > 0), J, stats::median(w$age_slope), stats::median(w$item_rest), min(w$item_rest), min(w$share), max(w$share)))
o <- order(-w$share)
cat("most ticked: ", paste(w$item[o[1:10]], collapse = ", "), "\nleast ticked:", paste(w$item[rev(o)[1:10]], collapse = ", "), "\n")
cat(sprintf("logit share against model difficulty: shared words and Thal difficulty %.2f | off-form words and the fit's line %.2f, its lemma estimates %.2f\n",
            stats::cor(stats::qlogis(w$share[on]), w$delta_ws[on]), stats::cor(stats::qlogis(w$share[off]), w$line[off]),
            stats::cor(stats::qlogis(w$share[off]), w$delta[off])))
# Shared words against Wordbank Words & Sentences at 28-30 months, the ages the two overlap
wb <- as.data.frame(arrow::read_parquet(file.path(wb_dir, "item_summaries.parquet")))
wb <- wb[wb$language == "English (American)" & wb$form == "WS" & wb$measure == "produces" & wb$age %in% 28:30, ]
wb$lemma <- tolower(trimws(gsub("\\s*\\(.*\\)|\\*", "", wb$item_definition)))
ws <- vapply(split(wb, wb$lemma), function(g) sum(g$prop * g$n_children) / sum(g$n_children), 0)
k <- on & w$lemma %in% names(ws); w$wordbank_28_30 <- NA; w$wordbank_28_30[k] <- ws[w$lemma[k]]
same_age <- function(rows) {
  y <- (colSums(Y[rows, k]) + 0.5) / (sum(rows) + 1); f <- summary(stats::lm(stats::qlogis(y) ~ stats::qlogis(w$wordbank_28_30[k])))$coefficients
  data.frame(forms = sum(rows), words = sum(k), share = mean(y), wordbank_28_30 = mean(w$wordbank_28_30[k]),
             cor = stats::cor(y, w$wordbank_28_30[k]), logit_slope = f[2, 1], se_slope = f[2, 2])
}
wb_tab <- cbind(ages = c("28-30", "31-36", "37-42", "43-50"),
                rbind(same_age(age <= 30), same_age(age %in% 31:36), same_age(age %in% 37:42), same_age(age >= 43)))
cat("Shared words: share ticking against Wordbank Words & Sentences at 28-30 months (slope: logit on logit):\n"); show(wb_tab); cat("\n")

# ---- C. screening ------------------------------------------------------------------------
easy <- o[1:10]; n_easy <- rowSums(Y[, easy]); low <- n_easy <= 3
delta <- rasch_cml(colSums(Y), tabulate(sc + 1, J + 1))                  # the sample's own difficulties
pfit <- function(y) if (stats::sd(y) == 0) NA_real_ else stats::cor(y, -delta)
obs <- apply(Y, 1, pfit)
set.seed(1)
th <- score_abilities(delta, pmin(pmax(sc, 0.5), J - 0.5))
sim <- vapply(seq_along(sc), function(i) replicate(300, pfit(stats::rbinom(J, 1, stats::plogis(th[i] - delta)))), numeric(300))
pct <- vapply(seq_along(sc), function(i) mean(sim[, i] <= obs[i], na.rm = TRUE), 0)
testable <- sc >= 3 & sc <= J - 3
misfit <- testable & pct < 0.01
screen <- data.frame(
  check = c("forms", "nothing ticked (left out throughout)", "3 or fewer of the 10 most ticked words", "  of those, with more than 20 ticks",
            "person fit testable (3 to J - 3 ticks)", "below the 1st percentile of Rasch answers at their score", "  expected if all answered as the model says",
            "tick pattern unrelated to item order (correlation under 0.1)", "tick pattern weakly related (under 0.2)", "misfit and low together"),
  forms = c(length(blank), sum(blank), sum(low), sum(low & sc > 20), sum(testable), sum(misfit), round(0.01 * sum(testable)),
            sum(obs[testable] < 0.1), sum(obs[testable] < 0.2), sum(misfit & low)))
cat("C. Screening:\n"); print(screen, row.names = FALSE)
cat("correlation of a form's ticks with item easiness, quantiles 5% / 50% / 95%: forms",
    round(stats::quantile(obs[testable], c(.05, .5, .95)), 2), "| Rasch answers", round(stats::quantile(sim[, testable], c(.05, .5, .95), na.rm = TRUE), 2), "\n\n")

# ---- D. does screening change the comparison with the fit --------------------------------
known <- w$status != "not in lexicon"
compare <- function(keep, label) {
  Yk <- Y[keep, ]; dl <- rasch_cml(colSums(Yk), tabulate(rowSums(Yk) + 1, J + 1))
  kk <- stats::sd(w$delta_ws[on]) / stats::sd(dl[on])
  ease <- stats::qlogis((colSums(Yk) + 0.5) / (nrow(Yk) + 1))
  like <- function(v) like_with_like(ease[known], ifelse(off, w[[v]], w$delta_ws)[known], off[known])
  data.frame(forms_used = label, forms = nrow(Yk), score_age_cor = stats::cor(rowSums(Yk), age[keep]),
             shared_share = mean(Yk[, on]), off_share = mean(Yk[, off]),
             link_cor = stats::cor(dl[on], w$delta_ws[on]), sd_shared_here = stats::sd(dl[on]), sd_shared_ws = stats::sd(w$delta_ws[on]),
             off_minus_line_one_shift = mean(dl[off] + mean(w$delta_ws[on] - dl[on]) - w$line[off]),
             off_minus_line_mean_sd = mean(mean(w$delta_ws[on]) + kk * (dl[off] - mean(dl[on])) - w$line[off]),
             like_step_line = like("line")$step, se_line = like("line")$se_step,
             like_step_lemma = like("delta")$step, se_lemma = like("delta")$se_step)
}
sens <- rbind(compare(rep(TRUE, nrow(Y)), "all with a tick"), compare(!misfit, "without misfits"), compare(!low, "without low forms"),
              compare(!misfit & !low, "without either"), compare(!misfit & !low & age <= 36, "without either, to 36 months"),
              compare(!misfit & !low & age > 36, "without either, over 36 months"))
cat("D. The comparison with the fit, by which forms are used:\n"); show(sens)

utils::write.csv(age_tab, "results/cdi3r_norming_age.csv", row.names = FALSE)
utils::write.csv(w, "data/cdi3/cdi3r_norming_items.csv", row.names = FALSE)
utils::write.csv(wb_tab, "results/cdi3r_norming_wordbank.csv", row.names = FALSE)
utils::write.csv(screen, "results/cdi3r_norming_screen.csv", row.names = FALSE)
utils::write.csv(sens, "results/cdi3r_norming_sensitivity.csv", row.names = FALSE)
flags <- data.frame(admin_row = names(blank), blank = as.vector(blank), low = FALSE, misfit = FALSE)
flags$low[!blank] <- low; flags$misfit[!blank] <- misfit
utils::write.csv(flags, "data/cdi3/cdi3r_norming_flags.csv", row.names = FALSE)

# ---- E. the youngest forms, for scripts/37 ------------------------------------------------
# The shared words keep the Words & Sentences unit only near the ages that form covers (the
# slope in B falls with age), so the comparison that assumes a common unit is run on the
# youngest screened forms alone:
#   Rscript scripts/37_cdi3r_pilot.R fits/lemma_tb25_s1/real_summary.rds data/cdi3/cdi3r_norming_to33_responses.csv cdi3r_norming_to33
keep <- flags$admin_row[!flags$blank & !flags$low & !flags$misfit]
for (a in c(30, 33)) utils::write.csv(r[r$admin_row %in% keep & r$age_months <= a, ],
                                      sprintf("data/cdi3/cdi3r_norming_to%d_responses.csv", a), row.names = FALSE)
