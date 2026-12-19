source(file.path("..", "..", "R", "estimand.R"))

test_that("count_pmf is the binomial when items are alike", {
  P <- matrix(c(0.2, 0.7), 2, 9)
  expect_equal(count_pmf(P), rbind(dbinom(0:9, 9, 0.2), dbinom(0:9, 9, 0.7)), tolerance = 1e-12)
})

test_that("count_pmf matches enumeration over every answer pattern", {
  p <- c(0.1, 0.5, 0.8, 0.33)
  pat <- as.matrix(expand.grid(rep(list(0:1), 4)))
  pr <- apply(pat, 1, function(y) prod(ifelse(y == 1, p, 1 - p)))
  expect_equal(count_pmf(matrix(p, 1))[1, ], as.numeric(tapply(pr, rowSums(pat), sum)),
               tolerance = 1e-12)
})

test_that("count_pmf rows sum to one and have the right mean, also for one item", {
  set.seed(1)
  P <- matrix(runif(3 * 200), 3)
  pm <- count_pmf(P)
  expect_equal(rowSums(pm), rep(1, 3), tolerance = 1e-10)
  expect_equal(as.numeric(pm %*% 0:200), rowSums(P), tolerance = 1e-8)
  expect_equal(count_pmf(matrix(0.3, 1, 1)), matrix(c(0.7, 0.3), 1))
})

test_that("ability_prior is a density with the population's mean and sd at that age", {
  pop <- list(mu_xi = -3, kappa = 11, sd_xi = 1.5, sd_kappa = 3, rho = 0.2, a0 = 18)
  th <- seq(-30, 40, by = 0.01)
  d <- ability_prior(th, 30, pop)
  l <- log(30 / 18)
  expect_equal(sum(d) * 0.01, 1, tolerance = 1e-6)
  expect_equal(sum(d * th) * 0.01, -3 + 11 * l, tolerance = 1e-6)
  expect_equal(sqrt(sum(d * th^2) * 0.01 - (-3 + 11 * l)^2),
               sqrt(1.5^2 + 2 * 0.2 * 1.5 * 3 * l + 9 * l^2), tolerance = 1e-5)
  expect_equal(ability_prior(0, 18, pop), dnorm(0, -3, 1.5))            # at a0: xi alone
  expect_equal(ability_prior(1, 17.5, pop, shift = 0.5), dnorm(1, -3, 1.5))
})

test_that("expected_given returns g where the data pin ability down", {
  th <- seq(-5, 5, by = 0.1)
  lik <- as.numeric(th == th[61])
  expect_equal(expected_given(lik, dnorm(th), th^2), th[61]^2)
  # two cases, one prior each
  expect_equal(expected_given(cbind(lik, as.numeric(th == th[11])),
                              cbind(dnorm(th), dnorm(th, 2)), th), th[c(61, 11)])
})

test_that("expected_given is calibrated on simulated children near the checklist ceiling", {
  set.seed(2)
  n <- 40000
  short <- seq(-3, 1, length.out = 30); held <- seq(1, 5, length.out = 40)
  theta <- rnorm(n, 1, 2)
  s <- rowSums(matrix(runif(n * 30), n) < plogis(outer(theta, short, "-")))
  h <- rowSums(matrix(runif(n * 40), n) < plogis(outer(theta, held, "-")))
  th <- seq(-12, 14, by = 0.02)
  pm <- count_pmf(plogis(outer(th, short, "-")))
  g <- rowSums(plogis(outer(th, held, "-")))
  est <- expected_given(pm[, c(25, 28, 30) + 1], dnorm(th, 1, 2), g)
  for (k in 1:3) {
    obs <- h[s == c(25, 28, 30)[k]]
    expect_lt(abs(mean(obs) - est[k]), 4 * sd(obs) / sqrt(length(obs)))
  }
  # the single-ability inversion is not: at a full score it has no finite answer, and
  # one below it overshoots
  inv <- approx(as.numeric(pm %*% 0:30), th, 29)$y
  expect_gt(approx(th, g, inv)$y, mean(h[s == 29]) + 4 * sd(h[s == 29]) / sqrt(sum(s == 29)))
})
