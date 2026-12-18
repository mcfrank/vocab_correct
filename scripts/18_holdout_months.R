# Does the fitted model predict the child-labelled tokens of months it did not use?
#
# The fit uses the infant months (11 and under, every token taken as false) and the
# window (17 months and up). Months 12 to 16 are left out, so they are a hold-out: this
# script sets what the fitted false-token and real-token streams expect there against
# what the transcripts show, pooled over children. types2_given: the same with the months'
# token volume scaled so the model expects the tokens the child actually produced (all
# lemmas), so it tests how many distinct lemmas those tokens should cover, not the rate. The infant months and the months from 17
# up are shown for comparison (they were fitted, except months after a child's last CDI).
#
#   Rscript scripts/18_holdout_months.R <real_summary.rds> <export dir> [out csv]
#
# Parameters are point values (lemma_point()): knowledge comes from each child's ability
# and the lemma's difficulty, not from the child's tokens, and a plug-in undercounts
# what the model expects of hard lemmas. Output: one row per stretch of months and
# on-/off-form, pooled counts only.

for (f in c("lexicon.R", "simulate.R", "model_data.R", "babyview_data.R", "recover.R",
            "fit_lemma.R", "predictors.R", "counts.R", "child_panels.R")) {
  source(file.path("R", f))
}
args <- commandArgs(trailingOnly = TRUE)
res <- readRDS(args[1]); bv_dir <- args[2]
out <- if (length(args) >= 3) args[3] else "results/holdout_months.csv"
dat <- lemma_data_of(res, bv_dir)
st <- dat$st; p <- lemma_point(res); kids <- dat$sd$info$kids
bv <- load_babyview(bv_dir, dat$sd$info$lexm,
                    read.csv("data/childes_form_stem.csv", na.strings = NULL),
                    read.csv("data-raw/cdi_item_overrides.csv", na.strings = NULL),
                    child_n = res$child_n)
mt <- read.csv(file.path(bv_dir, "month_totals.csv"))
stretches <- list("8 and under" = 0:8, "9 to 11" = 9:11, "12 to 14 (held out)" = 12:14,
                  "15 to 16 (held out)" = 15:16, "17 to 19" = 17:19, "20 to 22" = 20:22,
                  "23 to 26" = 23:26, "27 and up" = 27:60)

rows <- list()
for (nm in names(stretches)) for (i in seq_along(kids)) {
  mo <- mt[mt$child_id == kids[i] & mt$age_month %in% stretches[[nm]] & mt$n_other_lexicon > 0, ]
  if (!nrow(mo)) next
  d <- months_prediction(st, p, i, mo$age_month, mo$n_other_lexicon)
  cc <- bv$child_counts[bv$child_counts$child_id == kids[i] & bv$child_counts$age_month %in% mo$age_month, ]
  K <- as.numeric(tapply(cc$n, cc$lemma, sum)[dat$lemmas]); K[is.na(K)] <- 0
  # the same months with the token volume scaled so the model expects exactly the tokens
  # the child produced: types given tokens, which tests the vocabulary, not the rate
  sc <- sum(K) / sum(d$lam0 + d$lam1)
  ds <- if (sum(K) > 0) months_prediction(st, p, i, mo$age_month, mo$n_other_lexicon * sc) else d
  for (on in c(TRUE, FALSE)) {
    w <- d$on_form == on
    rows[[length(rows) + 1]] <- data.frame(
      months = nm, on_form = on, child = i, tokens = sum(K[w]), false_exp = sum(d$lam0[w]),
      real_exp = sum(d$lam1[w]), types2 = sum(K[w] >= 2), types2_false = sum(d$two0[w]),
      types2_model = sum(d$two[w]), known_exp = sum(d$known[w]),
      tokens_given = sum(ds$lam0[w] + ds$lam1[w]), types2_given = sum(ds$two[w]))
  }
}
r <- do.call(rbind, rows)
num <- c("tokens", "false_exp", "real_exp", "types2", "types2_false", "types2_model", "known_exp",
         "tokens_given", "types2_given")
tab <- aggregate(r[num], r[c("on_form", "months")], sum)
tab$children <- aggregate(child ~ on_form + months, r, length)$child
tab <- tab[order(!tab$on_form, match(tab$months, names(stretches))), ]
tab[num] <- round(tab[num])
tab$tokens_over_model <- round(tab$tokens / (tab$false_exp + tab$real_exp), 2)
tab$types_over_model <- round(tab$types2 / tab$types2_model, 2)
tab$types_over_given <- round(tab$types2 / tab$types2_given, 2)   # model held to the observed tokens
print(tab, row.names = FALSE)
write.csv(tab, out, row.names = FALSE)
cat("wrote", out, "\n")
