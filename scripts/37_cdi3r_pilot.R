# Off-form difficulties against parent report: the CDI-IIIR pilot in Web-CDI (2026-12-19).
#
# The question of scripts/34_teds_threes.R, on a list that reaches rarer words: do parents
# tick off-form words as often as the fit's difficulties for them say? For each revised
# CDI-III form with pilot answers, on complete forms:
#   1. the words also on Words & Sentences, at their Wordbank (Thal) difficulties, give the
#      pilot children's abilities on the model's scale (normal; R/rasch.R ability_normal).
#      Any uniform difference in how readily these parents tick goes into the abilities;
#   2. the off-form words' ticks then give the mean shift and the spread of their
#      difficulties around the fit's values (difficulty_shift): around the fit's mean line
#      for their class and rarity, and around the fit's own estimate for each lemma.
# A positive shift means the words are harder for parents to tick than the fit has them
# (the fit makes them too easy); negative, that the fit makes them too hard.
# Unlike scripts/34 this does not estimate each word's difficulty first: with tens of forms
# many words are ticked by nobody or by everybody, and leaving those out biases the mean
# (about -0.2 logits at 60 forms in simulation).
# Standard errors: forms and off-form words resampled together, plus the link's (the spread
# of the on-form words around their Thal difficulties over the root of their number).
#
# Reads a de-identified export from Web-CDI (one row per administration x word item:
# admin, form, age, item_id, response), kept in data/cdi3/ (git-ignored), and the word
# table scripts/36_cdi3_coverage.R writes there. Rows are never printed. Word-level results
# go to data/cdi3/ (the forms are copyrighted); only summaries are written to results/.
#
#   Rscript scripts/37_cdi3r_pilot.R [fit summary rds] [responses csv] [output prefix]
# Drafted with Claude Fable 5.2; not yet reviewed by a human.

suppressPackageStartupMessages(library(ggplot2))
source("R/fit_lemma.R"); source("R/estimand.R"); source("R/rasch.R")
args <- commandArgs(trailingOnly = TRUE)
fit_file <- if (length(args) >= 1) args[1] else "fits/lemma_tb25_s1/real_summary.rds"
resp_file <- if (length(args) >= 2) args[2] else "data/cdi3/cdi3r_pilot_responses.csv"
prefix <- if (length(args) >= 3) args[3] else "cdi3r_pilot"
FORMS <- c(English_CDI3 = "CDI-III", English_CDI3R = "CDI-IIIR", English_CDI3Rv2 = "CDI-IIIR v2")
BANDS <- c(0, 1000, 2000, Inf)                  # frequency rank among off-form lemmas
MIN_FORMS <- 20                                 # fewer complete forms than this: not analysed
B <- 200; CORES <- max(1, parallel::detectCores() - 2)   # resamples of forms and words

s <- readRDS(fit_file); L <- s$lemmas
sc <- stats::setNames(s$scalars$median, s$scalars$variable)
d <- utils::read.csv("data/on_form_delta.csv")
words <- utils::read.csv("data/cdi3/cdi3_words.csv")
words$delta_ws <- ifelse(words$status == "on-form", d$delta[match(words$lemma, d$lemma)], NA)
r <- utils::read.csv(resp_file)
stopifnot(all(c("admin", "form", "age", "item_id", "response") %in% names(r)),
          all(r$form %in% names(FORMS)), all(r$response %in% c(0, 1, NA)))
r$form <- FORMS[r$form]

e_grid <- seq(-5, 5, length.out = 201); e_w <- stats::dnorm(e_grid) / sum(stats::dnorm(e_grid))
sets_of <- function(o) {
  band <- cut(o$rank_off, BANDS)
  c(list("all off-form" = rep(TRUE, nrow(o))),
    stats::setNames(lapply(levels(band), function(b) band == b), paste("rank", levels(band))),
    list(nouns = o$cls == 1, "other classes" = o$cls != 1))
}
# Abilities from the on-form words, then shift and spread of the off-form words by set.
estimate <- function(Y, on, off) {
  ab <- ability_normal(on$delta_ws, tabulate(rowSums(Y[, on$col, drop = FALSE]) + 1, nrow(on) + 1))
  y <- colSums(Y); n <- nrow(Y); share <- yes_share(ab)
  out <- lapply(sets_of(off), function(k) {
    o <- off[k, ]
    if (nrow(o) < 5) return(rep(NA_real_, 8))
    c(n = nrow(o), observed = mean(y[o$col]) / n, predicted_lemma = mean(share(o$delta)),
      predicted_line = mean(share(outer(o$line, sc[["tau_off"]] * e_grid, "+")) %*% e_w),
      difficulty_shift(y[o$col], n, o$line, ab), difficulty_shift(y[o$col], n, o$delta, ab))
  })
  out <- do.call(rbind, out)
  colnames(out) <- c("n", "observed", "predicted_lemma", "predicted_line", "shift_line", "spread_line",
                     "shift_lemma", "spread_lemma")
  list(ability = ab, link = difficulty_shift(y[on$col], n, on$delta_ws, ab), off = out)
}

one_form <- function(f) {
  w <- words[words$form == f, ]; x <- r[r$form == f & r$item_id %in% w$item_id, ]
  per <- tapply(!is.na(x$response), x$admin, sum)
  done <- names(per)[per == nrow(w)]                           # every word item answered
  if (length(done) < MIN_FORMS) return(NULL)
  x <- x[x$admin %in% done, ]
  Y <- tapply(x$response, list(x$admin, x$item_id), sum)[, as.character(w$item_id), drop = FALSE]
  stopifnot(!anyNA(Y), all(Y %in% 0:1))                        # one answer per item
  age <- tapply(x$age, x$admin, function(a) a[1])
  w$col <- seq_len(nrow(w)); w$n_yes <- colSums(Y); w$n <- nrow(Y)
  on <- w[w$status == "on-form" & !is.na(w$delta_ws), ]; off <- w[w$status == "off-form", ]
  est <- estimate(Y, on, off)
  boot <- parallel::mclapply(seq_len(B), function(b) {
    set.seed(b)
    # (not the on-form words: a word drawn twice makes the scores look more spread out)
    tryCatch(estimate(Y[sample(nrow(Y), replace = TRUE), ], on, off[sample(nrow(off), replace = TRUE), ])$off,
             error = function(e) NULL)
  }, mc.cores = CORES)
  boot <- simplify2array(Filter(Negate(is.null), boot))
  # plus the link's own uncertainty: how far the on-form words sit from their Thal difficulties
  se <- sqrt(apply(boot, 1:2, stats::var, na.rm = TRUE) + est$link[["spread"]]^2 / nrow(on))
  summ <- data.frame(form = f, set = rownames(est$off), est$off, row.names = NULL)
  summ$se_shift_line <- se[, "shift_line"]; summ$se_shift_lemma <- se[, "shift_lemma"]
  summ$se_spread_line <- apply(boot[, "spread_line", ], 1, stats::sd, na.rm = TRUE)
  link <- data.frame(
    form = f, forms = nrow(Y), age_min = min(age), age_median = stats::median(age), age_max = max(age),
    score_median = stats::median(rowSums(Y)), words = nrow(w), link_words = nrow(on), off_form_words = nrow(off),
    off_none = sum(off$n_yes == 0), off_all = sum(off$n_yes == nrow(Y)),
    ability_mean = est$ability[["mean"]], ability_sd = est$ability[["sd"]],
    link_shift = est$link[["shift"]], link_spread = est$link[["spread"]], boot_ok = dim(boot)[3])
  sh <- yes_share(est$ability)
  w$observed <- w$n_yes / w$n
  w$predicted <- ifelse(w$status == "on-form", sh(w$delta_ws), sh(w$delta))
  list(link = link, summ = summ[!is.na(summ$n), ], items = w)
}

res <- Filter(Negate(is.null), lapply(unique(r$form), one_form))
if (!length(res)) stop("no form has ", MIN_FORMS, " complete administrations")
link <- do.call(rbind, lapply(res, `[[`, "link"))
summ <- do.call(rbind, lapply(res, `[[`, "summ"))
items <- do.call(rbind, lapply(res, `[[`, "items"))
show <- function(x) { num <- vapply(x, is.numeric, TRUE); print(cbind(x[!num], round(x[num], 2)), row.names = FALSE) }
show(link); cat("\n"); show(summ)

# ---- what the difference would do to the table, if these words stood for all ------------
# As in scripts/34: off-form lemmas at each number of on-form lemmas ticked, the whole
# off-form mean line moved by the shift found for all off-form words (2 se either way).
off_l <- !L$on_form; lp <- log(L$p); lp0 <- stats::median(lp[off_l])
on_all <- d$delta[match(L$lemma[!off_l], d$lemma)]
on_all[is.na(on_all)] <- stats::median(on_all, na.rm = TRUE)
TICKED <- c(100, 200, 300, 400, 500, 560)
th <- score_abilities(on_all, TICKED)
mu <- sc[paste0("a_off[", L$cls[off_l], "]")] + sc[paste0("beta_off[", L$cls[off_l], "]")] * (lp0 - lp)[off_l]
gh <- statmod::gauss.quad.prob(40, "normal")
off_count <- function(by) vapply(th, function(t)
  sum(gh$weights * vapply(gh$nodes, function(z) sum(stats::plogis(t - mu - by - sc[["tau_off"]] * z)), 0)), 0)
tab <- do.call(rbind, lapply(which(summ$set == "all off-form"), function(i)
  data.frame(form = summ$form[i], ticked = TICKED, as_fitted = off_count(0), shifted = off_count(summ$shift_line[i]),
             shifted_lo = off_count(summ$shift_line[i] + 2 * summ$se_shift_line[i]),
             shifted_hi = off_count(summ$shift_line[i] - 2 * summ$se_shift_line[i]))))
cat("\nOff-form lemmas at each ticked count, mean line as fitted and moved by the shift:\n")
show(tab)

utils::write.csv(items, sprintf("data/cdi3/%s_items.csv", prefix), row.names = FALSE)
utils::write.csv(link, sprintf("results/%s_link.csv", prefix), row.names = FALSE)
utils::write.csv(summ, sprintf("results/%s_summary.csv", prefix), row.names = FALSE)
utils::write.csv(tab, sprintf("results/%s_table.csv", prefix), row.names = FALSE)

# ---- figure (no word labels: the lists are copyrighted) ----------------------------------
it <- items[items$status != "not in lexicon" & !is.na(items$predicted), ]
it$set <- ifelse(it$status == "on-form", "on Words & Sentences: Wordbank (Thal) difficulty",
                 "off the form: the fit's estimate for the lemma")
p <- ggplot(it, aes(predicted, observed, colour = set)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey60", linetype = 2) +
  geom_point(size = 1.2, alpha = 0.8) + facet_wrap(~form) + coord_equal(xlim = 0:1, ylim = 0:1) +
  scale_colour_manual(values = c("#D55E00", "#0072B2")) +
  labs(x = "share of forms expected to tick the word (model difficulty, pilot abilities)",
       y = "share of pilot forms ticking it", colour = NULL,
       title = "Off-form difficulties against parent report: CDI-IIIR pilot",
       subtitle = "Words on Words & Sentences set the children's abilities; off-form words are the test. Dashed: equal.",
       caption = "Web-CDI lab pilot. Drafted with Claude Fable 5.2; not yet reviewed by a human.") +
  theme_minimal(base_size = 9) + theme(legend.position = "bottom", panel.grid.minor = element_blank())
ggsave(sprintf("figs/%s.png", prefix), p, width = 1 + 4 * length(res), height = 5.5, dpi = 150)
