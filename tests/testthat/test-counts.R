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

test_that("the thinned sum for heavy counts is close to the full sum", {
  expect_equal(split_rows(99)$x, 0:99)
  expect_lt(length(split_rows(4000)$x), 320)
  err <- function(K, f0, f1, af, ar) {
    two_stream_lpmf(K, f0 * K, f1 * K, af, ar, thin_from = 100) - two_stream_lpmf(K, f0 * K, f1 * K, af, ar)
  }
  g <- expand.grid(K = c(100, 150, 1000, 4000), f0 = c(0.02, 0.1, 0.5, 1.2), f1 = c(0.02, 0.1, 0.5, 1.2))
  # spreads like those in the data
  expect_lt(max(abs(mapply(err, g$K, g$f0, g$f1, 2, 0.6))), 1e-3)
  # Poisson streams: the split is as sharp as it gets
  expect_lt(max(abs(mapply(err, g$K, g$f0, g$f1, 1e6, 1e6))), 1e-2)
})

test_that("real_split is Bayes' rule over the splits of a pair's tokens", {
  lam0 <- 0.3; lam1 <- c(0, 0.2, 5); af <- 2; ar <- 0.6
  r <- real_split(2, lam0, lam1, af, ar)
  expect_equal(dim(r), c(3, 3))
  expect_equal(colSums(r), rep(1, 3))
  expect_equal(r[, 1], c(1, 0, 0))                       # word not known: every token false
  by_hand <- dnbinom(0:2, size = ar, mu = 0.2) * dnbinom(2:0, size = af, mu = lam0)
  expect_equal(r[, 2], by_hand / sum(by_hand))
  expect_gt(r[3, 3], r[3, 2])                            # more real tokens expected, more real
  # the normalising constant is the count's probability
  expect_equal(log(sum(by_hand)), two_stream_lpmf(2, lam0, 0.2, af, ar), tolerance = 1e-8)
  # one token, by simulation
  set.seed(1); n <- 4e5
  a <- rnbinom(n, size = ar, mu = 0.2); b <- rnbinom(n, size = af, mu = lam0)
  expect_equal(real_split(1, lam0, 0.2, af, ar)[2, 1], mean(a[a + b == 1]), tolerance = 0.02)
})
