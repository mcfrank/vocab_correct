# Simulate paired CDI + transcript data from the full generative process.
#
# The simulator is deliberately richer than the fitted model (stan/vocab_changepoint.stan):
# off-form lemmas have their own word-level difficulty residuals, real child tokens are
# normalised over the lemmas the child actually knows, and invented tokens follow a
# different distribution from the one the model assumes. Recovery under this mismatch
# is the test.

CLASSES <- c("nouns", "predicates", "function_words", "other")

#' Default "true" parameters for simulation.
sim_params <- function() {
  list(
    a0 = 18,
    mu_xi = -2.88, sd_xi = 1.56,          # theta at 18 months (Thal fit)
    mu_kappa = 11.5, sd_kappa = 3.19,
    a_off = c(nouns = 4.5, predicates = 5.0, function_words = 4.5, other = 4.5),
    beta_off = 0.6,                       # logits harder per e-fold drop in frequency
    tau_off = 1.0,                        # word-level residual SD (not in the fitted model)
    s_off = 1.3,                          # child-by-word scale for off-form lemmas
    c_prod = c(nouns = 0, predicates = -0.3, function_words = 0.3, other = 0),
    b_prod = 0.8,                         # production weight ~ p^b_prod
    alpha = 0.7,                          # child-by-word usage heterogeneity (gamma shape)
    rho0 = qlogis(0.20), rho1 = -0.5,     # leak share: logit at 24 months, change per 6 months
    nu0 = qlogis(0.08), nu1 = -0.6,       # invention share of non-leaked tokens
    e0 = 0.01, e1 = 0.05,                 # CDI false alarms and misses
    asr_exp = 0.8,                        # invented tokens ~ p^asr_exp
    adult_sd = 0.7,                       # child-specific spread of adult log frequency
    lex_share = 0.85                      # share of child-labelled tokens that are lexicon lemmas
  )
}

#' Prepare the lexicon for modelling: non-proper lemmas, class index, renormalised p.
#'
#' @param lex data/lexicon.csv
#' @param on_form_delta data/on_form_delta.csv
#' @return data frame with lemma, p, lp, cls, on_form, delta (on-form only), on_wg
prep_lexicon <- function(lex, on_form_delta) {
  lex <- lex[!lex$proper | lex$on_form, ]
  cls <- lex$lexical_class
  cls[cls == "proper"] <- "other"         # on-form lemmas that CHILDES tags as proper
  out <- data.frame(lemma = lex$lemma, p = lex$n_input / sum(lex$n_input),
                    cls = match(cls, CLASSES), on_form = lex$on_form)
  out$lp <- log(out$p)
  m <- match(out$lemma, on_form_delta$lemma)
  out$delta <- on_form_delta$delta[m]
  out$on_wg <- !is.na(m) & on_form_delta$on_wg[m]
  # A few on-form lemmas have no fitted difficulty; give them the on-form median.
  out$delta[out$on_form & is.na(out$delta)] <- stats::median(out$delta, na.rm = TRUE)
  out
}

#' Simulate one data set.
#'
#' @param design list with `months` (child_id, age_month, n_tokens), `admins`
#'   (child_id, age_month, form) and `adult` (child_id, n_adult)
#' @param lexm output of `prep_lexicon()`
#' @param par output of `sim_params()`
#' @return list of tidy tables in the format `make_stan_data()` expects (months, cdi,
#'   child_counts, adult_counts) plus `truth`
simulate_data <- function(design, lexm, par = sim_params(), seed = 1) {
  set.seed(seed)
  W <- nrow(lexm)
  off <- !lexm$on_form
  delta <- lexm$delta
  delta[off] <- par$a_off[lexm$cls[off]] +
    par$beta_off * (stats::median(lexm$lp[off]) - lexm$lp[off]) +
    stats::rnorm(sum(off), 0, par$tau_off)
  s_w <- ifelse(off, par$s_off, 1)
  g_w <- exp(par$c_prod[lexm$cls] + par$b_prod * lexm$lp)
  p_asr <- lexm$p^par$asr_exp
  p_asr <- p_asr / sum(p_asr)

  kids <- sort(unique(design$months$child_id))
  months_out <- list(); cdi_out <- list(); cc_out <- list(); ac_out <- list()
  child_truth <- list()
  for (id in kids) {
    mo <- design$months[design$months$child_id == id, ]
    ad <- design$admins[design$admins$child_id == id, ]
    n_adult <- design$adult$n_adult[design$adult$child_id == id]
    xi <- stats::rnorm(1, par$mu_xi, par$sd_xi)
    kappa <- max(2, stats::rnorm(1, par$mu_kappa, par$sd_kappa))
    theta <- function(age) xi + kappa * log((age + 0.5) / par$a0)
    e <- stats::rlogis(W)                           # fixed child-by-word residual
    known_at <- function(age) theta(age) - delta >= s_w * e

    # CDI
    for (a in seq_len(nrow(ad))) {
      on <- if (ad$form[a] == "WG") lexm$on_wg else lexm$on_form
      z <- known_at(ad$age_month[a])[on]
      y <- ifelse(z, stats::runif(sum(on)) > par$e1, stats::runif(sum(on)) < par$e0)
      cdi_out[[length(cdi_out) + 1]] <- data.frame(
        child_id = id, age_month = ad$age_month[a], lemma = lexm$lemma[on],
        produces = as.integer(y))
    }

    # Adult speech around this child
    pA <- lexm$p * exp(stats::rnorm(W, 0, par$adult_sd))
    pA <- pA / sum(pA)
    A <- stats::rpois(W, n_adult * pA)
    ac_out[[length(ac_out) + 1]] <- data.frame(child_id = id, lemma = lexm$lemma, n = A)[A > 0, ]

    # Child-labelled tokens, month by month
    gam <- stats::rgamma(W, shape = par$alpha, rate = par$alpha)
    for (r in seq_len(nrow(mo))) {
      age <- mo$age_month[r]
      M <- round(par$lex_share * mo$n_tokens[r])
      rho <- stats::plogis(par$rho0 + par$rho1 * (age - 24) / 6)
      nus <- stats::plogis(par$nu0 + par$nu1 * (age - 24) / 6)
      z <- known_at(age)
      wt <- z * g_w * gam
      real <- if (sum(wt) > 0) stats::rpois(W, M * (1 - rho) * (1 - nus) * wt / sum(wt)) else 0L
      leak <- stats::rpois(W, M * rho * pA)
      inv <- stats::rpois(W, M * (1 - rho) * nus * p_asr)
      n <- real + leak + inv
      months_out[[length(months_out) + 1]] <- data.frame(
        child_id = id, age_month = age, n_tokens = M)
      cc_out[[length(cc_out) + 1]] <- data.frame(
        child_id = id, age_month = age, lemma = lexm$lemma, n = n, n_real = real)[n > 0, ]
    }
    child_truth[[length(child_truth) + 1]] <- data.frame(child_id = id, xi = xi, kappa = kappa)
  }
  list(months = do.call(rbind, months_out), cdi = do.call(rbind, cdi_out),
       child_counts = do.call(rbind, cc_out), adult_counts = do.call(rbind, ac_out),
       truth = list(par = par, delta = delta, children = do.call(rbind, child_truth)))
}

#' Expected vocabulary as a function of ability.
#'
#' @param theta abilities
#' @param delta_on on-form difficulties (one per form item or lemma)
#' @param mu_off off-form difficulties (one per lemma or bin)
#' @param s_off off-form scale
#' @param n_off lemmas per element of `mu_off`
#' @return data frame theta, on_form (expected CDI score), off_form, total
vocab_curve <- function(theta, delta_on, mu_off, s_off, n_off = rep(1, length(mu_off))) {
  on <- vapply(theta, function(t) sum(stats::plogis(t - delta_on)), 0)
  off <- vapply(theta, function(t) sum(n_off * stats::plogis((t - mu_off) / s_off)), 0)
  data.frame(theta = theta, on_form = on, off_form = off, total = on + off)
}

# ---- v2: rates per adult token (stan/vocab_rates.stan) ----------------------------

#' Default "true" parameters for the rate-based simulation. Rates are set near what the
#' BabyView export shows; the knowledge parameters are still a guess.
sim_params_rates <- function() {
  list(
    a0 = 18, mu_xi = -2.88, sd_xi = 1.56, mu_kappa = 11.5, sd_kappa = 3.19,
    a_off = c(nouns = 5.2, predicates = 5.8, function_words = 5.0, other = 4.0),
    beta_off = c(nouns = 0.9, predicates = 0.5, function_words = 0.6, other = 0.3),
    tau_off = 1.0, s_off = 1.3,
    f0 = log(0.15), f1 = 0.3, sd_u = 0.4,   # false tokens per adult token; child spread
    h_on = c(0, 0, 0.1, 0.2), h_off = c(0.1, 0, 0.2, 0.6),   # by class
    sd_false_word = 0.5,                    # the recogniser's favourite words (not in the model)
    r0 = log(0.15), r1 = 0.1, sd_v = 0.5,   # real tokens per adult token, once known
    c_real = c(0, -0.2, 0.2, 0), b = 0.95,
    alpha = 0.6,                            # gamma shape of a child's taste for a word (real tokens)
    alpha_f = Inf,                          # gamma shape of the false-token spread (Inf: Poisson)
    burst = 1, burst_false = 1,             # mean tokens per episode of real and of false
                                            #   tokens; 1: every token on its own (the model)
    infant_real = TRUE,                     # FALSE: no real tokens in the infant months
    e0 = 0.01, e1 = 0.05, adult_sd = 0.7, p0 = 1e-4,
    rho = 0,                                # CDI misses e1 exp(-rho x months since onset)
    l0 = Inf, l1 = 0,                       # off-form lemma learnable for a child with
                                            #   probability plogis(l0 - l1 x rarity); Inf: all
    g_aoa = 0,                              # off-form difficulty per unit of lexm$x_aoa (if present)
    g_off = numeric(0),                     # named: off-form difficulty per unit of those columns of lexm
    m_miss = c(0, 0, 0, 0),                 # persistent CDI miss rate of a typical parent, by class
    sd_m = 0,                               # spread of parents on the logit of that rate
    echo = 0,                               # tokens of any lemma, known or not, per adult token,
                                            #   after the infant months (not in the model)
    children = NULL                         # xi, kappa, u, v per child (rows in the order of
                                            #   sorted child ids) instead of drawing them
  )
}

#' Simulation parameters set to a fit's posterior medians.
#'
#' For a recovery study at the values the data gave, with the fitted children's ability
#' paths and rate effects. What the model does not estimate (`adult_sd`, `p0`, `a0`) is
#' kept from `par`.
#'
#' @param s a fit summary (`scripts/10_fit_lemma.R`): `scalars` and `children` with
#'   columns `variable` and `median`, and `learn`
#' @param par parameters to start from
sim_params_from_fit <- function(s, par = sim_params_rates()) {
  m <- stats::setNames(s$scalars$median, s$scalars$variable)
  k <- stats::setNames(s$children$median, s$children$variable)
  vec <- function(x, v) unname(x[startsWith(names(x), paste0(v, "["))])
  C <- length(par$a_off)
  h <- vec(m, "h_raw")
  stopifnot(length(vec(m, "a_off")) == C, length(h) == 2 * C - 1)
  par$a_off[] <- vec(m, "a_off")
  par$beta_off[] <- vec(m, "beta_off")
  for (v in c("tau_off", "s_off", "f0", "f1", "r0", "r1", "b", "alpha_f", "e0", "e1", "rho")) {
    par[[v]] <- m[[v]]
  }
  par$alpha <- m[["alpha_r"]]
  par$h_on <- c(0, h[seq_len(C - 1)])     # the model's h_raw: on-form classes 2..C, then off-form
  par$h_off <- h[C:(2 * C - 1)]
  par$sd_false_word <- m[["sigma_psi"]]
  par$c_real <- c(0, vec(m, "c_raw"))
  if (isTRUE(s$learn == 1)) {
    par$l0 <- m[["l0"]]; par$l1 <- m[["l1"]]
  }
  par$children <- data.frame(xi = vec(k, "xi"), kappa = vec(k, "kappa"), u = vec(k, "u"),
                             v = vec(k, "v"))
  par
}

#' Token counts with mean `mu`, in episodes of `burst` tokens on average (1: Poisson).
r_bursts <- function(mu, burst = 1) {
  n <- stats::rpois(length(mu), mu / burst)
  k <- n > 0                                # rnbinom gives NA at size 0
  if (burst > 1) n[k] <- n[k] + stats::rnbinom(sum(k), size = n[k], prob = 1 / burst)
  n
}

#' Simulate paired data under the rate-based process.
#'
#' @param design list with `other` (child_id, age_month, n_tokens: other speakers' lexicon
#'   tokens per month, all ages) and `admins` (child_id, age_month, form)
#' Real tokens of a (child, lemma) pair carry a gamma multiplier with shape `par$alpha`,
#' the same in every month. With a finite `par$alpha_f`, false tokens carry one too:
#' one draw for the infant months (up to `null_max_age`) and another for later months.
#' With `par$burst` above 1 real tokens come in episodes of 1 + geometric tokens, `burst` on
#' average, at a rate lower by that factor: the same expected tokens, said in fewer
#' months and by fewer children. `par$burst_false` is the same for false tokens. The model
#' has neither.
#' With `par$infant_real = FALSE` the real tokens of the infant months are dropped after
#' they are drawn, so every other count is the same as with the default.
#' With any `par$m_miss` above 0, each child's parent persistently misses some lemmas (no at
#' every administration): lemma of class c with probability
#' `plogis(qlogis(m_miss[c]) + eta_m)`, `eta_m ~ N(0, sd_m)` per child. With all `m_miss` at
#' 0 nothing extra is drawn, so the output is the same as before.
#' With `par$echo` above 0, the child also says lemmas whether or not they are known
#' (repeats of an adult, one-offs): `echo` tokens per adult token of the lemma in every
#' month after the infant months, the same for every child, lemma and age. They are in the
#' child's counts and change nothing else (not what is known, not the CDI). With
#' `par$children`, the children's `xi`, `kappa`, `u` and `v` are those rows.
#'
#' @param null_max_age last infant month, as in `make_stan_data()`
#' @return tidy tables as for `simulate_data()`, plus `other_months`; `truth$pA` holds each
#'   child's true adult word probabilities (children x lemmas, named) and `truth$eps` each
#'   child's quirk for each lemma (known at an age when ability - difficulty >= spread * eps)
simulate_rates <- function(design, lexm, par = sim_params_rates(), seed = 1, null_max_age = 11) {
  set.seed(seed)
  W <- nrow(lexm)
  off <- !lexm$on_form
  delta <- lexm$delta
  delta[off] <- par$a_off[lexm$cls[off]] +
    par$beta_off[lexm$cls[off]] * (stats::median(lexm$lp[off]) - lexm$lp[off]) +
    stats::rnorm(sum(off), 0, par$tau_off)
  if (!is.null(lexm$x_aoa)) delta[off] <- delta[off] + par$g_aoa * lexm$x_aoa[off]
  if (length(par$g_off)) {
    delta[off] <- delta[off] + drop(as.matrix(lexm[off, names(par$g_off), drop = FALSE]) %*% par$g_off)
  }
  s_w <- ifelse(off, par$s_off, 1)
  h_w <- ifelse(off, par$h_off[lexm$cls], par$h_on[lexm$cls]) +
    stats::rnorm(W, 0, par$sd_false_word)

  kids <- sort(unique(design$admins$child_id))
  months_out <- list(); cdi_out <- list(); cc_out <- list(); ac_out <- list(); kt <- list()
  pa_out <- list(); eps_out <- list()
  for (id in kids) {
    om <- design$other[design$other$child_id == id & design$other$n_tokens > 0, ]
    ad <- design$admins[design$admins$child_id == id, ]
    xi <- stats::rnorm(1, par$mu_xi, par$sd_xi)
    kappa <- max(2, stats::rnorm(1, par$mu_kappa, par$sd_kappa))
    u <- stats::rnorm(1, 0, par$sd_u); v <- stats::rnorm(1, 0, par$sd_v)
    if (!is.null(par$children)) {
      stopifnot(nrow(par$children) == length(kids))
      kid <- par$children[match(id, kids), ]
      xi <- kid$xi; kappa <- kid$kappa; u <- kid$u; v <- kid$v
    }
    e <- stats::rlogis(W)
    known_at <- function(age) xi + kappa * log((age + 0.5) / par$a0) - delta >= s_w * e
    if (is.finite(par$l0)) {                # unlearnable off-form lemmas are never known
      rar <- stats::median(lexm$lp[off]) - lexm$lp
      e[off & stats::runif(W) >= stats::plogis(par$l0 - par$l1 * rar)] <- Inf
    }
    eps_out[[length(eps_out) + 1]] <- e
    eta_m <- 0; missed <- rep(FALSE, W)
    if (any(par$m_miss > 0)) {
      eta_m <- stats::rnorm(1, 0, par$sd_m)
      missed <- stats::runif(W) < stats::plogis(stats::qlogis(par$m_miss[lexm$cls]) + eta_m)
    }

    for (a in seq_len(nrow(ad))) {
      on <- if (ad$form[a] == "WG") lexm$on_wg else lexm$on_form
      z <- known_at(ad$age_month[a])[on]
      miss <- par$e1
      if (isTRUE(par$rho > 0)) {               # months since onset of each known lemma
        onset <- par$a0 * exp((delta[on] + s_w[on] * e[on] - xi) / kappa) - 0.5
        miss <- par$e1 * exp(-par$rho * pmax(ad$age_month[a] - onset, 0))
      }
      y <- ifelse(z, stats::runif(sum(on)) > miss, stats::runif(sum(on)) < par$e0)
      y[missed[on]] <- FALSE
      cdi_out[[length(cdi_out) + 1]] <- data.frame(
        child_id = id, age_month = ad$age_month[a], lemma = lexm$lemma[on],
        produces = as.integer(y))
    }

    pA <- lexm$p * exp(stats::rnorm(W, 0, par$adult_sd))
    pA <- pA / sum(pA)
    A <- stats::rpois(W, sum(om$n_tokens) * pA)
    pa_out[[length(pa_out) + 1]] <- pA
    ac_out[[length(ac_out) + 1]] <- data.frame(child_id = id, lemma = lexm$lemma, n = A)[A > 0, ]

    gam <- stats::rgamma(W, shape = par$alpha, rate = par$alpha)
    real_w <- exp(par$c_real[lexm$cls]) * (pA / par$p0)^(par$b - 1) * gam
    false_w <- matrix(1, W, 2)              # columns: infant months, later months
    if (is.finite(par$alpha_f)) {
      false_w[] <- stats::rgamma(2 * W, shape = par$alpha_f, rate = par$alpha_f)
    }
    for (r in seq_len(nrow(om))) {
      age <- om$age_month[r]; t6 <- (age - 24) / 6
      expo <- om$n_tokens[r] * pA
      fw <- false_w[, if (age <= null_max_age) 1 else 2]
      n_false <- r_bursts(expo * exp(par$f0 + par$f1 * t6 + u + h_w) * fw, par$burst_false)
      n_real <- r_bursts(expo * exp(par$r0 + par$r1 * t6 + v) * real_w * known_at(age), par$burst)
      if (!par$infant_real && age <= null_max_age) n_real[] <- 0L
      n <- n_false + n_real
      if (isTRUE(par$echo > 0) && age > null_max_age) n <- n + stats::rpois(W, expo * par$echo)
      months_out[[length(months_out) + 1]] <- data.frame(
        child_id = id, age_month = age, n_tokens = sum(n))
      cc_out[[length(cc_out) + 1]] <- data.frame(
        child_id = id, age_month = age, lemma = lexm$lemma, n = n)[n > 0, ]
    }
    kt[[length(kt) + 1]] <- data.frame(child_id = id, xi = xi, kappa = kappa, u = u, v = v,
                                       eta_m = eta_m)
  }
  list(months = do.call(rbind, months_out), cdi = do.call(rbind, cdi_out),
       child_counts = do.call(rbind, cc_out), adult_counts = do.call(rbind, ac_out),
       other_months = design$other,
       truth = list(par = par, delta = delta, children = do.call(rbind, kt),
                    pA = matrix(unlist(pa_out), length(kids), W, byrow = TRUE,
                                dimnames = list(kids, lexm$lemma)),
                    eps = matrix(unlist(eps_out), length(kids), W, byrow = TRUE,
                                 dimnames = list(kids, lexm$lemma))))
}
