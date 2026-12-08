source(file.path("..", "..", "R", "counts.R"))

# The sum written out with R's own negative binomial (in logs: some cases are below
# the smallest double).
direct <- function(K, lam0, lam1, af, ar) {
  x <- dnbinom(0:K, size = ar, mu = lam1, log = TRUE) + dnbinom(K:0, size = af, mu = lam0, log = TRUE)
  max(x) + log(sum(exp(x - max(x))))
}

test_that("two_stream_lpmf is the sum of two negative-binomial streams", {
  for (K in c(0, 1, 2, 7, 40, 600)) for (lam0 in c(1e-4, 0.3, 25)) for (lam1 in c(1e-3, 2, 300)) {
    expect_equal(two_stream_lpmf(K, lam0, lam1, 2, 0.6), direct(K, lam0, lam1, 2, 0.6),
                 tolerance = 1e-8)
  }
  # one result per onset
  expect_equal(two_stream_lpmf(5, 0.7, c(0.1, 3, 40), 1.5, 0.4),
               vapply(c(0.1, 3, 40), function(l) direct(5, 0.7, l, 1.5, 0.4), 0), tolerance = 1e-8)
})

test_that("two_stream_lpmf sums to one over counts", {
  p <- vapply(0:5000, function(K) two_stream_lpmf(K, 3, 8, 2, 0.6), 0)
  expect_equal(sum(exp(p)), 1, tolerance = 1e-4)
})

test_that("a word the child does not know has only false tokens", {
  expect_equal(two_stream_lpmf(4, 2.5, 0, 2, 0.6), dnbinom(4, size = 2, mu = 2.5, log = TRUE),
               tolerance = 1e-8)
  expect_equal(two_stream_lpmf(0, 2.5, 0, 2, 0.6), dnbinom(0, size = 2, mu = 2.5, log = TRUE),
               tolerance = 1e-8)
})

test_that("no token has the closed form used for pairs without tokens", {
  expect_equal(two_stream_lpmf(0, 1.2, c(0.5, 9), 2, 0.6),
               -2 * log1p(1.2 / 2) - 0.6 * log1p(c(0.5, 9) / 0.6), tolerance = 1e-10)
})

test_that("large shapes give Poisson counts", {
  for (K in c(0, 3, 30)) {
    expect_equal(two_stream_lpmf(K, 4, 9, 1e6, 1e6), dpois(K, 13, log = TRUE), tolerance = 1e-3)
  }
})

test_that("it matches simulated counts", {
  set.seed(4)
  n <- 2e5
  k <- rpois(n, 1.5 * rgamma(n, 2, 2)) + rpois(n, 4 * rgamma(n, 0.6, 0.6))
  for (K in c(0, 1, 5, 20)) {
    expect_equal(mean(k == K), exp(two_stream_lpmf(K, 1.5, 4, 2, 0.6)), tolerance = 0.05)
  }
})
