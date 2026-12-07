# One simulate-and-fit replicate, shared by the recovery scripts.

#' BabyView's design: real administration ages and monthly token counts.
#'
#' @param bv directory holding the aggregate export (child_totals.csv, cdi_admins.csv,
#'   child_summary.csv)
load_design <- function(bv) {
  tot <- read.csv(file.path(bv, "child_totals.csv"))
  adm <- read.csv(file.path(bv, "cdi_admins.csv"))
  summ <- read.csv(file.path(bv, "child_summary.csv"))
  list(
    months = data.frame(child_id = tot$child_id, age_month = tot$age_month,
                        n_tokens = tot$n_tokens_all),
    admins = adm[c("child_id", "age_month", "form")],
    adult = data.frame(child_id = summ$child_id,
                       n_adult = summ$n_words_all - summ$n_words_kchi)
  )
}

SCORES <- c(50, 100, 200, 300, 400, 500, 550, 600, 630)

#' Simulate, fit by optimisation, and compare the off-form curve with the truth.
#'
#' @param mod compiled cmdstanr model
#' @param par true parameters (`sim_params()`, possibly modified)
#' @param rho_shift error in the leak share the pilot hands us (logit units, added to
#'   the prior mean)
#' @return list: `pars` (truth and estimate), `table` (off-form lemmas at each on-form
#'   score), `est` (all point estimates)
run_recovery <- function(mod, design, lexm, par, seed = 1, rho_shift = 0, rho_sd = 0.3) {
  sim <- simulate_data(design, lexm, par, seed = seed)
  rho_prior <- c(rho0_mean = par$rho0 + rho_shift, rho0_sd = rho_sd,
                 rho1_mean = par$rho1, rho1_sd = rho_sd)
  sd <- make_stan_data(lexm, sim$months, sim$cdi, sim$child_counts, sim$adult_counts,
                       rho_prior)
  st <- sd$stan
  init <- function() list(
    xi = rep(-3, st$I), kappa = rep(11, st$I), a_off = rep(3, st$C), beta_off = 0.5,
    s_off = 1, c_prod_raw = rep(0, st$C - 1), b_prod = 1, alpha = 1, log_phi = 0,
    rho0 = st$rho0_mean, rho1 = st$rho1_mean, nu0 = -2.5, nu1 = 0, eta = 1, e0 = 0.02,
    e1 = 0.05)
  fit <- mod$optimize(data = st, init = init, seed = seed, iter = 5000,
                      algorithm = "lbfgs", refresh = 0)
  est <- fit$mle()

  scal <- c("beta_off", "s_off", "b_prod", "alpha", "phi", "rho0", "rho1", "nu0", "nu1",
            "eta", "e0", "e1", sprintf("a_off[%d]", 1:4))
  truth <- c(par$beta_off, par$s_off, par$b_prod, par$alpha, 1, par$rho0, par$rho1,
             par$nu0, par$nu1, par$asr_exp, par$e0, par$e1, par$a_off)
  pars <- data.frame(par = scal, truth = round(truth, 3), est = round(est[scal], 3),
                     row.names = NULL)

  th <- seq(-8, 10, by = 0.25)
  off <- !sd$info$lexm$on_form
  true_curve <- vocab_curve(th, st$delta_on, sim$truth$delta[off], par$s_off)
  fit_curve <- vocab_curve(th, st$delta_on, est[sprintf("mu_bin[%d]", 1:st$B)],
                           est[["s_off"]], st$n_bin)
  at <- function(curve) stats::approx(curve$on_form, curve$off_form, SCORES)$y
  tab <- data.frame(on_form_score = SCORES, off_true = round(at(true_curve)),
                    off_fit = round(at(fit_curve)))
  tab$ratio <- round(tab$off_fit / tab$off_true, 2)
  list(pars = pars, table = tab, est = est, n_detected = st$N1)
}

# ---- v2: rates per adult token ----------------------------------------------------

#' BabyView's design for the rate-based simulation, from the aggregate export.
load_design_rates <- function(dir) {
  mt <- read.csv(file.path(dir, "month_totals.csv"))
  it <- read.csv(file.path(dir, "cdi_items.csv"))
  list(other = data.frame(child_id = mt$child_id, age_month = mt$age_month,
                          n_tokens = mt$n_other_lexicon),
       admins = unique(it[c("child_id", "age_month", "form")]))
}

rates_init <- function(st) function() list(
  xi = rep(-3, st$I), kappa = rep(11, st$I), a_off = rep(4, st$C), beta_off = rep(0.5, st$C),
  s_off = 1, f0 = -2, f1 = 0.3, u = rep(0, st$I), h_raw = rep(0, 2 * st$C - 1),
  r0 = -2,
  r1 = 0, v = rep(0, st$I), c_raw = rep(0, st$C - 1), b = 1, alpha_f = 1, alpha_r = 1,
  e0 = 0.02, e1 = 0.05)

#' Fit stan/vocab_rates.stan by optimisation.
fit_rates <- function(mod, st, seed = 1) {
  fit <- mod$optimize(data = st, init = rates_init(st), seed = seed, iter = 10000,
                      algorithm = "lbfgs", refresh = 0)
  fit$mle()
}

#' Off-form lemmas known at each on-form score, from point estimates.
off_form_table <- function(est, st, scores = SCORES) {
  th <- seq(-8, 10, by = 0.25)
  cv <- vocab_curve(th, st$delta_on, est[sprintf("mu_bin[%d]", 1:st$B)], est[["s_off"]],
                    st$n_bin)
  stats::approx(cv$on_form, cv$off_form, scores)$y
}

#' Simulate under the rate-based process, fit, and compare the off-form curve.
run_recovery_rates <- function(mod, design, lexm, par, seed = 1, n_top = 1000) {
  sim <- simulate_rates(design, lexm, par, seed = seed)
  prior <- c(rho0_mean = 0, rho0_sd = 1, rho1_mean = 0, rho1_sd = 1)   # unused by this model
  sd <- make_stan_data(lexm, sim$months, sim$cdi, sim$child_counts, sim$adult_counts, prior,
                       other_months = sim$other_months)
  st <- sd$stan
  est <- fit_rates(mod, st, seed)
  scal <- c("s_off", "f0", "f1", "r0", "r1", "b", "alpha_r", "e0", "e1",
            sprintf("a_off[%d]", 1:4), sprintf("beta_off[%d]", 1:4))
  truth <- c(par$s_off, par$f0, par$f1, par$r0, par$r1, par$b, par$alpha, par$e0, par$e1,
             par$a_off, par$beta_off)
  # Compare at each on-form score: all off-form lemmas, and the `n_top` most frequent,
  # which are the ones the transcripts can speak to.
  th <- seq(-8, 10, by = 0.25)
  lx <- sd$info$lexm[!sd$info$lexm$on_form, ]
  d_true <- sim$truth$delta[!sd$info$lexm$on_form]
  d_fit <- est[sprintf("mu_bin[%d]", lx$bin)]
  top <- rank(-lx$p, ties.method = "first") <= n_top
  at <- function(delta, s, keep) {
    cv <- vocab_curve(th, st$delta_on, delta[keep], s)
    stats::approx(cv$on_form, cv$off_form, SCORES)$y
  }
  tab <- data.frame(on_form_score = SCORES,
                    off_true = round(at(d_true, par$s_off, TRUE)),
                    off_fit = round(at(d_fit, est[["s_off"]], TRUE)),
                    top_true = round(at(d_true, par$s_off, top)),
                    top_fit = round(at(d_fit, est[["s_off"]], top)))
  tab$ratio <- round(tab$off_fit / tab$off_true, 2)
  tab$top_ratio <- round(tab$top_fit / tab$top_true, 2)
  list(pars = data.frame(par = scal, truth = round(truth, 3), est = round(est[scal], 3),
                         row.names = NULL), table = tab, est = est)
}
