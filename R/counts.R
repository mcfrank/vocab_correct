# The count distribution of stan/vocab_lemma_conv.stan, in R: a reference for tests and
# for checking fits against data.

#' Terms of the sum over the splits of `K` tokens between real and false.
#'
#' With fewer than `from` tokens: every split j = 0..K. Otherwise the `E` splits at
#' each end, and between them midpoint nodes for an integral over j, evenly spaced in
#' asin(sqrt(j / K)) with spacing `cc / sqrt(K)` (three quarters of the sd of a binomial
#' split at the default). The same rule as `pair_rows()` in stan/vocab_lemma_conv.stan.
#'
#' @return list: `x` real tokens, `lw` log weights (0 for an exact term)
split_rows <- function(K, from = 100, E = 16, cc = 0.375) {
  if (K < from) return(list(x = 0:K, lw = rep(0, K + 1)))
  lo <- asin(sqrt((E - 0.5) / K)); hi <- asin(sqrt((K - E + 0.5) / K))
  M <- ceiling((hi - lo) * sqrt(K) / cc); d <- (hi - lo) / M
  th <- lo + (seq_len(M) - 0.5) * d
  list(x = c(0:(E - 1), K * sin(th)^2, (K - E + 1):K),
       lw = c(rep(0, E), log(d * K * sin(2 * th)), rep(0, E)))
}

#' Log probability of a child's token count for one lemma.
#'
#' The count is the sum of two streams, each Poisson with a gamma multiplier of mean 1
#' (so each is negative binomial): false tokens with mean `lam0` and shape `alpha_f`,
#' real tokens with mean `lam1` and shape `alpha_r`. The probability of `K` is summed
#' over the ways of splitting the tokens between the streams, with the same arithmetic
#' as the Stan model.
#'
#' @param K the count (one non-negative integer)
#' @param lam0 mean number of false tokens (one positive number)
#' @param lam1 mean number of real tokens; a vector gives one result per element (in the
#'   model, one per candidate onset). 0 means the child does not know the word.
#' @param alpha_f,alpha_r gamma shapes; a large value (the model uses 1e6) is Poisson
#' @param thin_from counts from this size up use the thinned sum of `split_rows()`;
#'   the default sums every split
two_stream_lpmf <- function(K, lam0, lam1, alpha_f, alpha_r, thin_from = Inf) {
  rows <- split_rows(K, thin_from)
  j <- rows$x; m <- K - j
  cj <- lgamma(alpha_r + j) - lgamma(alpha_r) - lgamma(j + 1) +
    lgamma(alpha_f + m) - lgamma(alpha_f) - lgamma(m + 1) + rows$lw +
    m * (log(lam0) - log(alpha_f + lam0))
  vapply(lam1, function(l1) {
    x <- cj + (log(l1 + 1e-12) - log(alpha_r + l1)) * j
    -alpha_f * log1p(lam0 / alpha_f) - alpha_r * log1p(l1 / alpha_r) +
      max(x) + log(sum(exp(x - max(x))))
  }, 0)
}

#' How a pair's tokens split between real and false, given how many there are.
#'
#' @param K the count (one positive integer); every split is computed, so keep it small
#' @param lam0,lam1,alpha_f,alpha_r as for `two_stream_lpmf()`
#' @return matrix with a row for each number of real tokens j = 0..K and a column for
#'   each element of `lam1`: P(j real | K tokens)
real_split <- function(K, lam0, lam1, alpha_f, alpha_r) {
  j <- 0:K
  lp <- vapply(lam1, function(l1) stats::dnbinom(j, size = alpha_r, mu = l1, log = TRUE),
               numeric(K + 1)) + stats::dnbinom(K - j, size = alpha_f, mu = lam0, log = TRUE)
  w <- exp(lp - rep(apply(lp, 2, max), each = K + 1))
  w / rep(colSums(w), each = K + 1)
}
