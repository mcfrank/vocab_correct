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
# Writes results/table_scales.csv and results/conditional_vs_inversion.csv.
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
gh <- statmod::gauss.quad.prob(40, "normal")
# Thal population (accelerating accumulator M3; mean and sds as in sim_params_rates())
sp <- sim_params_rates()
POP <- list(mu_xi = sp$mu_xi, kappa = sp$mu_kappa, sd_xi = sp$sd_xi, sd_kappa = sp$sd_kappa,
            rho = 0.10, a0 = sp$a0)

scales <- list(); cond <- list()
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
num <- vapply(scales, is.numeric, TRUE)
print(cbind(scales[!num], round(scales[num], 2)), row.names = FALSE)
cat("\nExpected over abilities / single-ability inversion, off-form lemmas known:\n")
print(stats::reshape(transform(cond, ratio = round(ratio, 3))[c("fit", "age", "prior_shift", "known", "ratio")],
                     direction = "wide", idvar = c("fit", "age", "prior_shift"), timevar = "known"),
      row.names = FALSE)
