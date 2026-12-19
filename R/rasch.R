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
