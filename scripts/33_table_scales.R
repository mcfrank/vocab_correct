# Two questions about how the score-to-total table is defined (2026-12-19).
#
# 1. Which total? At a given number of on-form lemmas ticked, three totals:
#      production  on-form lemmas known + off-form lemmas known (the model's latent count;
#                  known = produced, whether or not a parent would report it)
#      mixed       on-form lemmas ticked + off-form lemmas known (what figs/admin_lollipops_*
#                  draw)
#      report      on-form lemmas ticked + off-form lemmas a parent would tick if asked: the
#                  fit's CDI miss model applied to the off-form lemmas too (Mayor &
#                  Plunkett's scale, and what an extended checklist would measure)
#    Known and ticked counts are taken at the fitted children's CDIs (their fitted ability
#    paths, expected_ticks()), with the share of known lemmas missed smoothed against the
#    on-form count known, as in scripts/27_admin_lollipops.R. Off-form difficulty is the
#    fit's mean line with its word-to-word spread integrated out (as scripts/31).
#
# 2. One ability per score, or the expectation over abilities? Off-form lemmas known at a
#    given on-form count known: the inversion the table uses against E[off | count, age]
#    with the Thal population of abilities (R/estimand.R), also with that population moved
#    up one logit (the model's ability scale sits above Wordbank's, because the model puts
#    CDI misses on top of difficulties that were fitted to ticks).
#
# 3. The table itself (Mike, 2026-12-19: the primary total is the report one): by raw Words &
#    Sentences score, the off-form lemmas a parent would tick if asked and the totals. Raw
#    scores are put on the lemma scale with every Words & Sentences administration in the
#    export (score_map()). The first fit named is the table's; its 90% band is the
#    posterior band of the fit's off-form count at that many lemmas known, as a ratio to
#    its median, applied to the reported count (the miss model's own uncertainty is not in
#    it). The other fits' totals are given beside it. Rows stop at 560 lemmas ticked: 3 of
#    the fitted children's 44 Words & Sentences-sized CDIs are above that.
#
# Writes results/table_scales.csv, results/conditional_vs_inversion.csv and
# results/vocab_table.csv.
#
#   Rscript scripts/33_table_scales.R <export dir> <summary.rds>=<label> ...
for (f in c("lexicon.R", "simulate.R", "model_data.R", "babyview_data.R", "recover.R",
            "fit_lemma.R", "predictors.R", "counts.R", "child_panels.R", "estimand.R")) {
  source(file.path("R", f))
}
args <- commandArgs(trailingOnly = TRUE)
bv_dir <- args[1]
fits <- do.call(rbind, strsplit(args[-1], "=", fixed = TRUE))
TICKED <- c(50, 100, 200, 300, 400, 500, 560)
KNOWN <- c(50, 100, 200, 300, 400, 500, 550, 600, 630)
RAW <- seq(10, 680, by = 10); MAX_TICKED <- 560
gh <- statmod::gauss.quad.prob(40, "normal")
# Thal population (accelerating accumulator M3; mean and sds as in sim_params_rates())
sp <- sim_params_rates()
POP <- list(mu_xi = sp$mu_xi, kappa = sp$mu_kappa, sd_xi = sp$sd_xi, sd_kappa = sp$sd_kappa,
            rho = 0.10, a0 = sp$a0)

scales <- list(); cond <- list(); byraw <- list()
for (k in seq_len(nrow(fits))) {
  res <- readRDS(fits[k, 1]); lab <- fits[k, 2]
  dat <- lemma_data_of(res, bv_dir); st <- dat$st; p <- lemma_point(res)
  stopifnot(all(st$x_off == 0), !length(p$g_off))           # mean line: class and rarity only
  mu <- p$a_off[st$cls_off] + p$beta_off[st$cls_off] * st$rar_off
  d_off <- as.numeric(outer(mu, p$tau_off * gh$nodes, "+"))
  w_off <- rep(gh$weights, each = length(mu))

  # ---- 1. the three totals at each ticked count ---------------------------------------
  on <- expected_ticks(st, p)
  off <- expected_ticks(st, p, d_off, w_off, p$s_off)
  miss_on <- (on$known - (on$ticked - p$e0 * (st$J - on$known))) / on$known
  miss_off <- (off$known - (off$ticked - p$e0 * (st$W - off$known))) / off$known
  th <- seq(-8, 8, by = 0.01)
  C <- vapply(th, function(t) sum(stats::plogis(t - st$delta_on)), 0)
  O <- vapply(th, function(t) sum(w_off * stats::plogis((t - d_off) / p$s_off)), 0)
  smooth_at <- function(y) {
    sm <- stats::lowess(on$known, y, f = 0.3)
    stats::approx(sm$x, sm$y, C, rule = 2, ties = mean)$y
  }
  m_on <- smooth_at(miss_on); m_off <- smooth_at(miss_off)
  ticked <- (1 - m_on) * C + p$e0 * (st$J - C)
  at <- function(y) stats::approx(ticked, y, TICKED, ties = mean)$y
  scales[[k]] <- data.frame(
    fit = lab, ticked = TICKED, ability = at(th), on_known = at(C), miss_on = at(m_on),
    off_known = at(O), miss_off = at(m_off), off_report = at((1 - m_off) * O),
    total_production = at(C + O), total_mixed = TICKED + at(O),
    total_report = TICKED + at((1 - m_off) * O), max_ticked_fitted = max(on$ticked))

  # ---- 3. by raw score ----------------------------------------------------------------
  if (k == 1) {
    merges <- if (!is.null(res$merges_file) && nzchar(res$merges_file)) utils::read.csv(res$merges_file) else NULL
    bv <- load_babyview(bv_dir, dat$sd$info$lexm,
                        utils::read.csv("data/childes_form_stem.csv", na.strings = NULL),
                        utils::read.csv("data-raw/cdi_item_overrides.csv", na.strings = NULL),
                        child_n = res$child_n, merges = merges)
    pairs <- score_pairs(bv); map <- score_map(pairs)
    cat("Words & Sentences administrations:", nrow(pairs), " lemmas ticked at raw 50 / 300 / 630:",
        round(map$lemmas(c(50, 300, 630))), " largest miss of the curve:",
        round(max(abs(pairs$lemmas - map$lemmas(pairs$raw_score)))), "\n")
    raw <- RAW[map$lemmas(RAW) <= MAX_TICKED]
  }
  at_t <- function(y) stats::approx(ticked, y, map$lemmas(raw), ties = mean)$y
  q <- apply(unclass(res$table)[, sprintf("off_tab[%d]", seq_along(res$scores)), drop = FALSE],
             2, stats::quantile, c(0.05, 0.5, 0.95))
  rel <- function(i) stats::approx(res$scores, q[i, ] / q[2, ], at_t(C), rule = 2)$y
  byraw[[k]] <- data.frame(
    raw_score = raw, lemmas_ticked = map$lemmas(raw), off_report = at_t((1 - m_off) * O),
    lo = rel(1), hi = rel(3), total_production = at_t(C + O))

  # ---- 2. inversion against the expectation over abilities ----------------------------
  pm <- count_pmf(stats::plogis(outer(th, st$delta_on, "-")))
  inv <- stats::approx(C, O, KNOWN)$y
  cond[[k]] <- do.call(rbind, lapply(c(24, 30), function(age) do.call(rbind, lapply(c(0, 1), function(up) {
    pr <- ability_prior(th - up, age, POP, shift = 0.5)
    data.frame(fit = lab, age = age, prior_shift = up, known = KNOWN, inversion = inv,
               expected = expected_given(pm[, KNOWN + 1], pr, O))
  }))))
}
scales <- do.call(rbind, scales); cond <- do.call(rbind, cond)
cond$ratio <- cond$expected / cond$inversion
utils::write.csv(scales, "results/table_scales.csv", row.names = FALSE)
utils::write.csv(cond, "results/conditional_vs_inversion.csv", row.names = FALSE)
b <- byraw[[1]]
vt <- data.frame(
  raw_score = b$raw_score, lemmas_ticked = b$lemmas_ticked, off_form_reported = b$off_report,
  off_form_lo = b$off_report * b$lo, off_form_hi = b$off_report * b$hi,
  total = b$lemmas_ticked + b$off_report, total_lo = b$lemmas_ticked + b$off_report * b$lo,
  total_hi = b$lemmas_ticked + b$off_report * b$hi,
  total_with_raw_score = b$raw_score + b$off_report, total_production = b$total_production)
for (k in seq_len(nrow(fits))[-1]) {         # the other fits, beside it
  tag <- gsub("[^a-z0-9]+", "_", tolower(sub(" *\\(.*", "", fits[k, 2])))
  vt[[paste0("total_", tag)]] <- byraw[[k]]$lemmas_ticked + byraw[[k]]$off_report
  vt[[paste0("total_production_", tag)]] <- byraw[[k]]$total_production
}
utils::write.csv(round(vt), "results/vocab_table.csv", row.names = FALSE)
cat("\nresults/vocab_table.csv (", fits[1, 2], "):\n")
print(round(vt[vt$raw_score %% 50 == 0 | vt$raw_score == max(vt$raw_score), ]), row.names = FALSE)
num <- vapply(scales, is.numeric, TRUE)
print(cbind(scales[!num], round(scales[num], 2)), row.names = FALSE)
cat("\nExpected over abilities / single-ability inversion, off-form lemmas known:\n")
print(stats::reshape(transform(cond, ratio = round(ratio, 3))[c("fit", "age", "prior_shift", "known", "ratio")],
                     direction = "wide", idvar = c("fit", "age", "prior_shift"), timevar = "known"),
      row.names = FALSE)
