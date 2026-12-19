# What a child knows beyond a checklist, given the checklist score: the expectation over
# the abilities a score is compatible with, instead of the single ability at which the
# expected score equals it (`score_abilities()` in R/fit_lemma.R).

#' Distribution of the number of yes answers among independent yes/no items.
#'
#' @param P matrix of probabilities of yes: one row per ability, one column per item
#' @return matrix with the rows of `P` and one column per count, 0 to `ncol(P)`
count_pmf <- function(P) {
  out <- matrix(0, nrow(P), ncol(P) + 1)
  out[, 1] <- 1
  for (j in seq_len(ncol(P))) {
    out[, 2:(j + 1)] <- out[, 2:(j + 1)] * (1 - P[, j]) + out[, 1:j] * P[, j]
    out[, 1] <- out[, 1] * (1 - P[, j])
  }
  out
}

#' Density of ability at an age in a population of accelerating accumulators,
#' ability = xi + kappa * log((age + shift) / a0), with xi and kappa bivariate normal.
#'
#' @param th abilities at which to evaluate the density
#' @param age age in months (one number)
#' @param pop list: `mu_xi` (mean ability at `a0`), `kappa` (mean growth rate), `sd_xi`,
#'   `sd_kappa`, `rho` (their correlation), `a0`
#' @param shift months added to age (0.5 in stan/vocab_lemma_conv.stan, 0 in the
#'   Wordbank fits)
ability_prior <- function(th, age, pop, shift = 0) {
  l <- log((age + shift) / pop$a0)
  stats::dnorm(th, pop$mu_xi + pop$kappa * l,
               sqrt(pop$sd_xi^2 + 2 * pop$rho * pop$sd_xi * pop$sd_kappa * l + (pop$sd_kappa * l)^2))
}

#' Expected value of a function of ability given what was observed, on a grid of
#' abilities.
#'
#' @param lik likelihood of each case's data at each grid ability: grid x cases (a vector
#'   is one case). For a checklist score `s`, column `s + 1` of `count_pmf()`.
#' @param prior density of ability on the grid: one vector for all cases, or grid x cases
#' @param g the function of ability, evaluated on the grid (e.g. expected words known
#'   beyond the checklist)
#' @return one value per case; NaN where prior and likelihood do not overlap on the grid
expected_given <- function(lik, prior, g) {
  w <- as.matrix(lik) * prior
  unname(colSums(w * g) / colSums(w))
}
