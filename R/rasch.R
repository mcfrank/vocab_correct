# One-parameter (Rasch) item difficulties by conditional maximum likelihood.

#' Rasch item difficulties from item totals and the distribution of scores.
#'
#' Conditional on each person's score, the likelihood of their answers does not involve
#' their ability, so no distribution of abilities is assumed. For complete data the
#' item totals and the score counts are all it needs. Persons with a score of zero or
#' the full score carry no information and may be left in.
#'
#' @param n_yes number of yes answers to each item
#' @param n_score number of persons at each score, 0 to `length(n_yes)`
#' @return difficulties, centred at mean zero, with the names of `n_yes`
rasch_cml <- function(n_yes, n_score) {
  J <- length(n_yes)
  stopifnot(length(n_score) == J + 1, sum(n_yes) == sum(n_score * 0:J))
  mid <- 2:J                                     # scores 1 to J - 1
  n_use <- n_yes - n_score[J + 1]                # full scores say yes to everything
  # log of the elementary symmetric functions: the score distribution at ability zero
  lgam <- function(d) log(count_pmf(matrix(stats::plogis(-d), 1))[1, ]) + sum(log1p(exp(-d)))
  nll <- function(d) sum(n_use * d) + sum(n_score[mid] * lgam(d)[mid])
  gr <- function(d) {
    p <- stats::plogis(-d); all <- count_pmf(matrix(p, 1))[1, ]
    # P(yes to j | score s) = p_j P(s - 1 yes among the others) / P(score s)
    cond <- matrix(vapply(seq_len(J), function(j)
      p[j] * count_pmf(matrix(p[-j], 1))[1, mid - 1] / all[mid], numeric(J - 1)), J - 1)
    n_use - colSums(n_score[mid] * cond)
  }
  start <- -stats::qlogis((n_use + 0.5) / (sum(n_score[mid]) + 1))
  fit <- stats::optim(start - mean(start), nll, gr, method = "BFGS",
                      control = list(maxit = 500, reltol = 1e-12))
  if (fit$convergence != 0) warning("rasch_cml: optim did not converge")
  stats::setNames(fit$par - mean(fit$par), names(n_yes))
}

#' Normal distribution of abilities from scores on items of known difficulty.
#'
#' Marginal maximum likelihood: the distribution of scores when abilities are normal.
#'
#' @param delta the items' difficulties
#' @param n_score number of persons at each score, 0 to `length(delta)`
#' @return c(mean, sd)
ability_normal <- function(delta, n_score) {
  stopifnot(length(n_score) == length(delta) + 1)
  z <- seq(-6, 6, length.out = 201); w <- stats::dnorm(z) / sum(stats::dnorm(z))
  seen <- n_score > 0
  nll <- function(par) {
    pmf <- count_pmf(stats::plogis(outer(par[1] + exp(par[2]) * z, delta, "-")))
    -sum(n_score[seen] * log(colSums(w * pmf)[seen]))
  }
  share <- sum(n_score * 0:length(delta)) / sum(n_score) / length(delta)
  start <- c(mean(delta) + stats::qlogis(min(max(share, 0.02), 0.98)), 0)
  fit <- stats::optim(start, nll, control = list(reltol = 1e-10, maxit = 1000))
  if (fit$convergence != 0) warning("ability_normal: optim did not converge")
  c(mean = fit$par[1], sd = exp(fit$par[2]))
}

#' Mean shift and spread of item difficulties around given values, from item totals.
#'
#' Item j's difficulty is taken to be `m[j] + shift + spread * e_j`, with e_j standard
#' normal, and abilities normal; the number of yes answers to an item is then binomial.
#' Items nobody or everybody said yes to are used like the rest. (They have no finite
#' difficulty of their own, so estimating each item's difficulty first and averaging
#' leaves them out, which selects on the answers.) Items share persons, so this is a
#' composite likelihood: get standard errors by resampling persons.
#'
#' @param n_yes number of yes answers to each item
#' @param n number of persons
#' @param m the difficulties the items are compared with
#' @param ability c(mean, sd) of the persons' abilities (`ability_normal()`)
#' @return c(shift, spread)
difficulty_shift <- function(n_yes, n, m, ability) {
  e <- seq(-5, 5, length.out = 401); we <- stats::dnorm(e) / sum(stats::dnorm(e))
  # the share is smooth in the difficulty: tabulate it once and interpolate
  grid <- ability[[1]] + seq(-40, 40, by = 0.05)
  share <- stats::splinefun(grid, yes_share(ability)(grid))
  nll <- function(par) {
    delta <- outer(m + par[1], exp(par[2]) * e, "+")
    P <- matrix(share(pmin(pmax(delta, grid[1]), grid[length(grid)])), length(m))
    -sum(log(drop(stats::dbinom(n_yes, n, pmin(pmax(P, 0), 1)) %*% we)))
  }
  fit <- stats::optim(c(0, 0), nll, control = list(reltol = 1e-10, maxit = 1000))
  if (fit$convergence != 0) warning("difficulty_shift: optim did not converge")
  c(shift = fit$par[1], spread = exp(fit$par[2]))
}

#' Share of persons saying yes to an item, as a function of its difficulty, when
#' abilities are normal.
#'
#' @param ability c(mean, sd)
#' @return function of difficulty
yes_share <- function(ability) {
  z <- seq(-6, 6, length.out = 201); w <- stats::dnorm(z) / sum(stats::dnorm(z))
  th <- ability[[1]] + ability[[2]] * z
  function(delta) {
    out <- drop(stats::plogis(outer(as.vector(delta), th, function(d, t) t - d)) %*% w)
    dim(out) <- dim(delta); out
  }
}

#' Off-form against on-form items at the same model difficulty.
#'
#' Regression of how easy an item is in some data on the difficulty a model gives it, with
#' one slope and a step for the off-form items, over the range of model difficulty that
#' both kinds of item cover. Nothing is assumed about how the data's scale and the model's
#' relate (the slope is free), and off-form items harder than every on-form item are left
#' out, since nothing on the form says how often such an item should be ticked.
#'
#' @param y how easy each item is in the data (logit of the share saying yes, or minus a
#'   difficulty estimated from the data)
#' @param m the model's difficulty for each item
#' @param off logical: the item is off-form
#' @return one-row data frame: items of each kind in the common range, off-form items above
#'   and below it, the slope, the step (off-form minus on-form at equal model difficulty, in
#'   the units of `y`) and how much the slope differs for off-form items, each with its
#'   standard error
like_with_like <- function(y, m, off) {
  ok <- !is.na(y) & !is.na(m); y <- y[ok]; m <- m[ok]; off <- as.logical(off[ok])
  lo <- max(min(m[off]), min(m[!off])); hi <- min(max(m[off]), max(m[!off]))
  d <- data.frame(y = y, m = m, off = as.numeric(off))[m >= lo & m <= hi, ]
  a <- summary(stats::lm(y ~ m + off, d))$coefficients
  b <- summary(stats::lm(y ~ m * off, d))$coefficients
  data.frame(n_on = sum(d$off == 0), n_off = sum(d$off == 1), n_off_harder = sum(off & m > hi),
             n_off_easier = sum(off & m < lo), slope = a["m", 1], se_slope = a["m", 2],
             step = a["off", 1], se_step = a["off", 2],
             slope_diff = b["m:off", 1], se_slope_diff = b["m:off", 2])
}
