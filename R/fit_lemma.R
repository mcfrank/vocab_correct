# Data, initial values and summaries for stan/vocab_lemma.stan (word-level effects, MCMC).

#' Ability at which the expected on-form count equals each score.
#'
#' @param delta_on on-form difficulties
#' @param scores on-form lemma counts (not raw CDI item scores)
score_abilities <- function(delta_on, scores) {
  th <- seq(-12, 14, by = 0.01)
  on <- vapply(th, function(t) sum(stats::plogis(t - delta_on)), 0)
  stats::approx(on, th, scores)$y
}

#' Expected off-form lemmas known at each ability.
#'
#' @param keep logical or 0/1 vector: which off-form lemmas to count
off_at <- function(th_score, delta_off, s_off, keep = TRUE, pi = 1) {
  vapply(th_score, function(t) sum(pi * stats::plogis((t - delta_off) / s_off) * keep), 0)
}

#' Expected on-form count a parent reports at each ability.
#'
#' @param m persistent miss probability of each on-form lemma (never reported if missed)
#' @param e0,e1 one-off error rates: yes for an unknown lemma, no for a known one
reported_at <- function(th_score, delta_on, m = 0, e0 = 0, e1 = 0) {
  vapply(th_score, function(t) {
    p <- stats::plogis(t - delta_on)
    sum((1 - m) * (p * (1 - e1) + (1 - p) * e0))
  }, 0)
}

#' Off-form predictor from rated age of acquisition: the log rating, centred at the
#' median off-form lemma.
#'
#' A lemma without a rating gets the value predicted from its word class and log
#' frequency (fitted on the lemmas that have one), so for it the rating adds nothing to
#' what frequency says.
#'
#' @param lexm lexicon with `lemma`, `cls`, `lp`, `on_form`
#' @param ratings data frame with `lemma` and `aoa` (years), e.g. data/kuperman_aoa.csv
#' @return one value per row of `lexm`
aoa_feature <- function(lexm, ratings) {
  d <- data.frame(x = log(ratings$aoa[match(lexm$lemma, ratings$lemma)]),
                  cls = factor(lexm$cls), lp = lexm$lp)
  miss <- is.na(d$x)
  d$x[miss] <- stats::predict(stats::lm(x ~ cls + cls:lp, d[!miss, ]), d[miss, ])
  d$x - stats::median(d$x[!lexm$on_form])
}

#' Indices of an evenly spaced sample across the frequency ranking.
#'
#' @param p probabilities of the lemmas to sample from
#' @param n how many to keep (NULL or at least `length(p)`: all)
sample_by_rank <- function(p, n = NULL) {
  W <- length(p)
  if (is.null(n) || n >= W) return(seq_len(W))
  sort(order(-p)[floor((seq_len(n) - 0.5) * W / n) + 1])
}

#' Turn the output of `make_stan_data(..., other_months = )` into the data list for
#' stan/vocab_lemma.stan.
#'
#' Off-form (child, lemma) pairs are split into those with no child-labelled token in the
#' window (handled in closed form) and those with at least one.
#'
#' @param sd output of `make_stan_data()` with the rate-based fields
#' @param n_top how many of the most frequent off-form lemmas to report separately
#' @param scores on-form lemma counts at which to tabulate off-form vocabulary
#' @param n_off keep only this many off-form lemmas, evenly spaced across the frequency
#'   ranking (a small, fast version of the model for testing). The table then counts
#'   only the lemmas kept; `off_keep` in the result says which they are.
#' @param n_on keep only this many on-form lemmas, evenly spaced across the difficulty
#'   ranking (`on_keep`). `scores` are then scaled by the share kept, so that they stand
#'   for the same fractions of the form; the result's `scores` holds the ones used.
#' @param ratings rated ages of acquisition (`aoa_feature()`); NULL: the predictor
#'   `x_off` is 0 for every lemma, which switches it off
#' @param predictors names of columns of the lexicon given to `make_stan_data()` to use as
#'   further predictors of off-form difficulty (`add_predictors()`); NULL: none. Read by
#'   stan/vocab_lemma_conv.stan only.
#' @param g_off_sd sd of the normal(0, .) prior of their coefficients
#' @param fade 1: CDI misses fade with months since onset (stan/vocab_lemma_conv.stan only)
#' @param learn 1: a learnable fraction of off-form lemmas, falling with rarity
#'   (stan/vocab_lemma_conv.stan only); `l0_prior` (mean, sd) and `l1_sd` are its priors
make_lemma_data <- function(sd, n_top = 1000, scores = SCORES, n_off = NULL, n_on = NULL,
                            ratings = NULL, predictors = NULL, g_off_sd = 3, fade = 0,
                            learn = 0, l0_prior = c(3, 1.5), l1_sd = 1) {
  st <- sd$stan
  keep_on <- sample_by_rank(-st$delta_on, n_on)
  scores <- scores * length(keep_on) / st$J
  for (v in c("delta_on", "cls_on")) st[[v]] <- st[[v]][keep_on]
  for (v in c("K_on", "pA_on", "K0_on")) st[[v]] <- st[[v]][, keep_on, drop = FALSE]
  for (v in c("yk1", "yk0", "yu1", "yu0", "tk", "tu")) {
    st[[v]] <- lapply(st[[v]], function(m) m[keep_on, , drop = FALSE])
  }
  st$J <- length(keep_on)
  lx <- sd$info$lexm[!sd$info$lexm$on_form, ]
  keep_off <- sample_by_rank(lx$p, n_off)
  I <- st$I; W <- length(keep_off)
  by_child <- function(x) matrix(x, I, st$W_off, byrow = TRUE)[, keep_off, drop = FALSE]
  K <- by_child(st$po_K)
  zero <- lapply(seq_len(I), function(i) which(K[i, ] == 0))
  pos <- lapply(seq_len(I), function(i) which(K[i, ] > 0))
  ends <- function(l) cumsum(lengths(l))
  starts <- function(l) ends(l) - lengths(l) + 1L
  pos_on <- lapply(seq_len(I), function(i) which(st$K_on[i, ] > 0))
  keep <- c("I", "Gmax", "G", "age", "N", "a0", "C", "J", "delta_on", "cls_on", "K_on",
            "pA_on", "yk1", "yk0", "yu1", "yu0", "Cmax", "tk", "tu", "kp", "dm", "N0", "age0", "K0_on", "p0")
  c(st[keep], list(
    W = W, cls_off = lx$cls[keep_off], rar_off = (st$lp0 - lx$lp)[keep_off],
    x_off = if (is.null(ratings)) rep(0, W) else
      aoa_feature(sd$info$lexm, ratings)[!sd$info$lexm$on_form][keep_off],
    P = length(predictors), g_off_sd = g_off_sd, fade = as.integer(fade),
    learn = as.integer(learn), l0_prior = l0_prior, l1_sd = l1_sd,
    X_off = matrix(as.numeric(unlist(lx[keep_off, predictors])), W, length(predictors),
                   dimnames = list(NULL, predictors)),
    pA_off = by_child(st$po_pA),
    nZ = sum(lengths(zero)), zs = starts(zero), ze = ends(zero), z_lem = unlist(zero),
    nP = sum(lengths(pos)), ps = starts(pos), pe = ends(pos), p_lem = unlist(pos),
    p_K = unlist(lapply(seq_len(I), function(i) K[i, pos[[i]]])),
    K0_off = by_child(st$po_K0),
    # on-form pairs with tokens (read by stan/vocab_lemma_exact.stan only)
    nPn = sum(lengths(pos_on)), pns = starts(pos_on), pne = ends(pos_on),
    pn_lem = unlist(pos_on),
    pn_K = unlist(lapply(seq_len(I), function(i) st$K_on[i, pos_on[[i]]])),
    S = length(scores), th_score = score_abilities(st$delta_on, scores),
    top = as.numeric(rank(-lx$p, ties.method = "first") <= n_top)[keep_off],
    off_keep = keep_off, on_keep = keep_on, scores = scores))
}

#' Replace the estimated adult word probabilities in the data list by known ones.
#'
#' For simulated data only. The model treats each child's adult word probabilities as
#' known, but they are estimated from that child's adult counts (`eb_adult_probs()`).
#' Fitting with the true ones shows what the estimate costs.
#'
#' @param st output of `make_lemma_data()`
#' @param sd the `make_stan_data()` output it was built from
#' @param pA children x lemmas matrix with child ids and lemmas as dimnames
#'   (`simulate_rates()$truth$pA`)
use_true_pA <- function(st, sd, pA) {
  lx <- sd$info$lexm
  pA <- unname(pA[sd$info$kids, lx$lemma, drop = FALSE])
  st$pA_on <- pA[, lx$on_form, drop = FALSE][, st$on_keep, drop = FALSE]
  st$pA_off <- pA[, !lx$on_form, drop = FALSE][, st$off_keep, drop = FALSE]
  st
}

#' Initial values: the same sensible point for every chain, with a little jitter.
#'
#' @param model which Stan file: "vocab_lemma"; "vocab_lemma_pois" (no count spreads);
#'   "vocab_lemma_exact" (no `alpha_f`; a log taste for each pair with tokens) or
#'   "vocab_lemma_conv" (spreads `cv_r` and, unless `st$fix_f` is 1, `cv_f`) or
#'   "vocab_lemma_miss" (the same plus persistent CDI misses: `mu_m`, `sigma_m`, `eta_m`). In the
#'   last three `s_off` is `s_par`, present only when `st$fix_s` is 0.
lemma_init <- function(st, model = "vocab_lemma") function() {
  j <- function(n, sd = 0.1) stats::rnorm(n, 0, sd)
  init <- list(
    xi = -3 + j(st$I), kappa = 11 + j(st$I), a_off = 4 + j(st$C),
    beta_off = 0.5 + abs(j(st$C)), tau_off = 1, z_off = j(st$W), s_off = 1,
    f0 = -2 + j(1), f1 = if (is.null(st$f1_prior)) 0.3 else st$f1_prior[1], u = j(st$I), h_raw = j(2 * st$C - 1),
    sigma_psi = 0.5, psi_raw_on = j(st$J), psi_raw_off = j(st$W),
    r0 = -2 + j(1), r1 = 0, v = j(st$I), c_raw = j(st$C - 1), b = 1,
    alpha_f = 1, alpha_r = 1, e0 = 0.02, e1 = 0.05)
  if (model != "vocab_lemma") {
    init[c("alpha_f", "s_off")] <- NULL
    if (st$fix_s == 0) init$s_par <- array(1, dim = 1)
  }
  if (model == "vocab_lemma_pois") init$alpha_r <- NULL
  if (model == "vocab_lemma_exact") {
    init$lg_off <- j(st$nP)
    init$lg_on <- j(st$nPn)
  }
  if (model %in% c("vocab_lemma_conv", "vocab_lemma_miss")) {
    init$alpha_r <- NULL
    init$cv_r <- 1
    if (st$fix_f == 0) init$cv_f <- array(1, dim = 1)
  }
  if (model %in% c("vocab_lemma_conv", "vocab_lemma_miss")) init$g_aoa <- 3 + abs(j(1))
  if (model == "vocab_lemma_conv" && !is.null(st$P) && st$P > 0) init$g_off <- array(j(st$P), dim = st$P)
  if (model == "vocab_lemma_conv" && isTRUE(st$fade == 1)) {
    init$rho_par <- array(0.2, dim = 1); init$e1 <- 0.15
  }
  if (model == "vocab_lemma_conv" && isTRUE(st$learn == 1)) {
    init$l0_par <- array(3 + j(1), dim = 1); init$l1_par <- array(0.5, dim = 1)
  }
  if (model == "vocab_lemma_miss") {
    init$mu_m <- -2 + j(st$C)
    init$sigma_m <- 0.5
    init$eta_m <- j(st$I)
  }
  init
}

#' Starting values taken from one draw of another fit.
#'
#' @param init a list of starting values (`lemma_init(st, model)()`)
#' @param draw named numeric vector, one draw (names as in the sampler's files, `xi[3]`)
#' @return `init` with every parameter that the draw holds at the same length replaced,
#'   dimensions kept; the others (parameters the other fit did not have) are left alone
init_from_draw <- function(init, draw) {
  for (v in names(init)) {
    x <- draw[names(draw) == v | startsWith(names(draw), paste0(v, "["))]
    if (length(x) == length(init[[v]])) init[[v]][] <- unname(x)
  }
  init
}

LEMMA_SCALARS <- c("tau_off", "g_aoa", "g_off", "rho", "l0", "l1", "s_off", "sigma_psi", "f0", "f1", "r0", "r1", "b", "alpha_f",
                   "alpha_r", "cv_f", "cv_r", "e0", "e1", "m", "sigma_m", "a_off", "beta_off",
                   "h_raw", "c_raw")

#' The sampler CSVs of the newest run in a directory, sorted (so the k-th is chain k).
#'
#' A requeued fit starts again and leaves the first attempt's partial CSVs beside the new
#' ones; cmdstanr names both `<model>-<yyyymmddhhmm>-<chain>-<id>.csv`. Files not named that
#' way are all returned.
newest_csvs <- function(dir) {
  files <- sort(list.files(dir, "\\.csv$", full.names = TRUE))
  pat <- "^.*-([0-9]{12})-[0-9]+-[0-9a-f]+\\.csv$"
  if (!length(files) || !all(grepl(pat, basename(files)))) return(files)
  stamp <- sub(pat, "\\1", basename(files))
  files[stamp == max(stamp)]
}

#' Sample from the model.
#'
#' @param mod model compiled with `stanc_options = list("O1")` (see the model's header)
#' @param st output of `make_lemma_data()`
#' @param init starting values: a function, or one list per chain
sample_lemma <- function(mod, st, output_dir, seed = 1, chains = 4,
                         warmup = 1000, sampling = 1000, adapt_delta = 0.9,
                         max_treedepth = 10, refresh = 25, model = "vocab_lemma",
                         init = lemma_init(st, model)) {
  mod$sample(data = st, init = init, seed = seed, chains = chains,
             parallel_chains = chains, iter_warmup = warmup,
             iter_sampling = sampling, adapt_delta = adapt_delta,
             max_treedepth = max_treedepth, refresh = refresh, output_dir = output_dir,
             save_warmup = TRUE)   # so a long run's step size and tree depth can be watched
}

#' What to keep from a fit: scalar summaries with convergence diagnostics, the draws of
#' the score-to-total table, posterior means of the word-level effects, and sampler
#' diagnostics. Small enough to bring back from the cluster.
summarise_lemma <- function(fit) {
  sp <- posterior::as_draws_df(fit$sampler_diagnostics())
  lemma_mean <- function(v) colMeans(posterior::as_draws_matrix(fit$draws(v)))
  has <- function(v) intersect(v, fit$metadata()$stan_variables)
  tabs <- has(c("off_tab", "top_tab", "rep_tab"))
  list(
    scalars = fit$summary(has(LEMMA_SCALARS)),
    children = fit$summary(has(c("xi", "kappa", "u", "v", "eta_m"))),
    table = posterior::as_draws_matrix(fit$draws(tabs)),
    table_summary = fit$summary(tabs),
    by_chain = apply(posterior::as_draws_array(fit$draws(   # chain means: are there modes?
      c("lp__", has(c("l0", "l1", "alpha_f", "b", "f1", "tau_off", "e1")), tabs))), c(2, 3), mean),
    z_off = lemma_mean("z_off"), psi_raw_on = lemma_mean("psi_raw_on"),
    psi_raw_off = lemma_mean("psi_raw_off"),
    diagnostics = fit$diagnostic_summary(quiet = TRUE),
    leapfrog = tapply(sp$n_leapfrog__, sp$.chain, sum),
    time = tryCatch(fit$time(), error = function(e) NULL))   # absent for some CSV-only fits
}
