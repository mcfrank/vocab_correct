# The fit's reading of rarely caught words against the coders' (2026-12-19).
#
# The hand check (scripts/25_handcheck_sample.R; results in data/handcheck_units.csv) coded,
# for six children at their last CDI, lemmas with one or two accepted tokens: did the child
# say the word? The fit answers the same question for the same child x lemma pairs: given
# the tokens and the CDI answers, how many of the pair's tokens are real (R/counts.R,
# `real_split()`, summed over the onset probabilities of `child_lemma_table()`).
# Compared by score group x word group x one or two tokens: pairs with at least one real
# token, and with every token real.
#
# Two things to keep in mind when reading it:
#   - The coders' verdicts exist only as group totals, so the comparison is of group rates.
#   - The sample counted tokens from 12 months and the fit's window starts later
#     (`min_age`), so a sampled pair is used only if the fit sees the same number of tokens;
#     the coded rates are for all sampled pairs. The share used is printed.
#   - Parameters are point values from the fit's summary (`lemma_point()`), not posterior
#     draws (the sampler's files are not on this machine).
#
# Reads the restricted sample (<export dir>/handcheck_sample.csv, child ids); prints and
# writes group rates only: results/model_vs_handcheck.csv.
#   Rscript scripts/35_model_vs_handcheck.R <export dir> <summary.rds>=<label> ...
# Drafted with Claude Fable 5.2; not yet reviewed by a human.

for (f in c("lexicon.R", "simulate.R", "model_data.R", "babyview_data.R", "recover.R",
            "fit_lemma.R", "predictors.R", "counts.R", "child_panels.R")) source(file.path("R", f))
args <- commandArgs(trailingOnly = TRUE)
bv_dir <- args[1]
fits <- strsplit(args[-1], "=")
GROUPS <- c("off-form" = "off", "on-form, parent: yes" = "tick", "on-form, parent: no" = "no")

smp <- utils::read.csv(file.path(bv_dir, "handcheck_sample.csv"))
smp <- unique(smp[c("child_id", "score_group", "lemma_group", "lemma", "lemma_tokens")])
smp$lemma_group <- GROUPS[smp$lemma_group]
coded <- utils::read.csv("data/handcheck_units.csv")

one_fit <- function(file, label) {
  res <- readRDS(file); dat <- lemma_data_of(res, bv_dir); p <- lemma_point(res)
  kids <- dat$sd$info$kids
  rows <- do.call(rbind, lapply(intersect(unique(smp$child_id), kids), function(id) {
    d <- child_lemma_table(dat$st, p, match(id, kids), detail = TRUE)
    x <- smp[smp$child_id == id, ]
    w <- match(x$lemma, dat$lemmas)
    x$K_fit <- d$K[w]
    ok <- which(!is.na(w) & x$K_fit == x$lemma_tokens)
    x$any <- x$all <- x$share <- x$known <- NA_real_
    for (n in ok) {
      sp <- drop(real_split(x$K_fit[n], d$lam0[w[n]], attr(d, "lam1")[w[n], ], p$alpha_f, p$alpha_r) %*%
                   attr(d, "onset")[w[n], ])                      # P(j real), j = 0..K
      x$any[n] <- 1 - sp[1]; x$all[n] <- sp[length(sp)]
      x$share[n] <- sum(sp * (0:x$K_fit[n])) / x$K_fit[n]
      x$known[n] <- d$post[w[n]]
    }
    x[c("score_group", "lemma_group", "lemma_tokens", "K_fit", "any", "all", "share", "known")]
  }))
  cat("\n==", label, "\n")
  cat("sampled pairs:", nrow(smp), "| in fitted children:", nrow(rows), "| the fit sees the same tokens:",
      sum(!is.na(rows$any)), "| fewer (tokens before its window):", sum(rows$K_fit < rows$lemma_tokens, na.rm = TRUE),
      "| more:", sum(rows$K_fit > rows$lemma_tokens, na.rm = TRUE), "| lemma not in the fit:", sum(is.na(rows$K_fit)), "\n")
  r <- rows[!is.na(rows$any), ]
  g <- stats::aggregate(cbind(used = 1, model_any = any, model_all = all, model_known = known) ~
                          score_group + lemma_group + lemma_tokens, r, sum)
  g <- merge(coded, g, all.x = TRUE)
  out <- data.frame(fit = label, g[c("score_group", "lemma_group", "lemma_tokens", "units", "used")],
                    coded_any = g$any_a / g$units, model_any = g$model_any / g$used,
                    coded_all = g$all_a / g$units, model_all = g$model_all / g$used,
                    model_known = g$model_known / g$used)
  # per token: a one-token pair counts once, a two-token pair twice
  tok <- function(sel, cs = coded, rs = r) {
    cs <- cs[sel(cs), ]; rs <- rs[sel(rs), ]
    two <- cs$lemma_tokens == 2
    # coded: one-token pairs give any_a; two-token pairs any_a + all_a tokens said
    c(coded = (sum(cs$any_a[!two]) + sum(cs$any_a[two] + cs$all_a[two])) / sum(cs$units * cs$lemma_tokens),
      model = sum(rs$share * rs$lemma_tokens) / sum(rs$lemma_tokens), pairs_used = nrow(rs))
  }
  marg <- rbind("all" = tok(function(z) TRUE),
                "off-form" = tok(function(z) z$lemma_group == "off"),
                "ticked" = tok(function(z) z$lemma_group == "tick"),
                "unticked" = tok(function(z) z$lemma_group == "no"),
                "high scorers" = tok(function(z) z$score_group == "high"),
                "low scorers" = tok(function(z) z$score_group == "low"),
                "one token" = tok(function(z) z$lemma_tokens == 1),
                "two tokens" = tok(function(z) z$lemma_tokens == 2))
  cat("share of tokens that are the child saying the word:\n"); print(round(marg, 2))
  list(cells = out, marg = data.frame(fit = label, set = rownames(marg), marg, row.names = NULL))
}

res <- lapply(fits, function(f) one_fit(f[1], f[2]))
cells <- do.call(rbind, lapply(res, `[[`, "cells"))
num <- vapply(cells, is.numeric, TRUE)
cat("\nBy group (rates of pairs):\n")
print(cbind(cells[!num], round(cells[num], 2)), row.names = FALSE)
utils::write.csv(cells, "results/model_vs_handcheck.csv", row.names = FALSE)
utils::write.csv(do.call(rbind, lapply(res, `[[`, "marg")), "results/model_vs_handcheck_tokens.csv", row.names = FALSE)
