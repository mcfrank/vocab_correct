# The count distribution of stan/vocab_lemma_conv.stan, in R: a reference for tests and
# for checking fits against data.

#' Log probability of a child's token count for one lemma.
#'
#' The count is the sum of two streams, each Poisson with a gamma multiplier of mean 1
#' (so each is negative binomial): false tokens with mean `lam0` and shape `alpha_f`,
#' real tokens with mean `lam1` and shape `alpha_r`. The probability of `K` is summed
#' over the K + 1 ways of splitting the tokens between the streams, with the same
#' arithmetic as the Stan model.
#'
#' @param K the count (one non-negative integer)
#' @param lam0 mean number of false tokens (one positive number)
#' @param lam1 mean number of real tokens; a vector gives one result per element (in the
#'   model, one per candidate onset). 0 means the child does not know the word.
#' @param alpha_f,alpha_r gamma shapes; a large value (the model uses 1e6) is Poisson
two_stream_lpmf <- function(K, lam0, lam1, alpha_f, alpha_r) {
  j <- 0:K
  coef <- function(n, a) lgamma(a + n) - lgamma(a) - lgamma(n + 1)
  lb <- log(lam0) - log(alpha_f + lam0)
  cj <- coef(j, alpha_r) + rev(coef(j, alpha_f) + lb * j)
  vapply(lam1, function(l1) {
    x <- cj + (log(l1 + 1e-12) - log(alpha_r + l1)) * j
    -alpha_f * log1p(lam0 / alpha_f) - alpha_r * log1p(l1 / alpha_r) +
      max(x) + log(sum(exp(x - max(x))))
  }, 0)
}
