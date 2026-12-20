source(file.path("..", "..", "R", "estimand.R"))
source(file.path("..", "..", "R", "rasch.R"))

test_that("rasch_cml recovers difficulties whatever the abilities look like", {
  set.seed(3)
  n <- 20000; delta <- seq(-2.5, 2.5, length.out = 25)
  theta <- c(rexp(n / 2, 0.7), rnorm(n / 2, -1, 0.5))            # skewed, two groups
  y <- matrix(runif(n * 25), n) < plogis(outer(theta, delta, "-"))
  est <- rasch_cml(colSums(y), tabulate(rowSums(y) + 1, 26))
  expect_equal(mean(est), 0)
  expect_lt(max(abs(est - delta)), 0.08)
  expect_gt(cor(est, delta), 0.999)
})

test_that("rasch_cml is at a maximum of the conditional likelihood (two items by hand)", {
  # with two items only persons with score 1 count: P(item 1 | score 1) = 1 / (1 + exp(d1 - d2))
  est <- rasch_cml(c(a = 30 + 5, b = 10 + 5), c(7, 40, 5))
  expect_equal(unname(est[2] - est[1]), log(30 / 10), tolerance = 1e-5)
  expect_named(est, c("a", "b"))
})

test_that("rasch_cml refuses totals that do not match the scores", {
  expect_error(rasch_cml(c(3, 4), c(1, 2, 3)))
})

test_that("ability_normal recovers the mean and sd of abilities", {
  set.seed(3)
  delta <- stats::rnorm(50, 4, 1.5); th <- stats::rnorm(4000, 5, 1.3)
  score <- rowSums(matrix(stats::runif(4000 * 50), 4000) < stats::plogis(outer(th, delta, "-")))
  a <- ability_normal(delta, tabulate(score + 1, 51))
  expect_equal(unname(a), c(5, 1.3), tolerance = 0.05)
})

test_that("yes_share is the average of the item curve over abilities", {
  f <- yes_share(c(1, 2))
  expect_equal(f(1), 0.5)                                    # symmetric about the mean
  expect_equal(f(0.3), stats::integrate(function(t) stats::plogis(t - 0.3) * stats::dnorm(t, 1, 2), -Inf, Inf)$value,
               tolerance = 1e-6)
  expect_equal(dim(f(matrix(0, 2, 3))), c(2L, 3L))
})

test_that("difficulty_shift: one item gives the shift that matches its share", {
  ab <- c(5, 1.5)
  est <- suppressWarnings(difficulty_shift(30, 120, m = 4, ability = ab))
  expect_equal(yes_share(ab)(4 + est[["shift"]]), 0.25, tolerance = 1e-3)
  expect_lt(est[["spread"]], 0.3)
})

test_that("difficulty_shift recovers shift and spread and uses items nobody ticked", {
  set.seed(4)
  n <- 60; ab <- c(5, 1.5)
  est <- t(replicate(40, {
    m <- stats::rnorm(150, 7, 2); truth <- m + 0.8 + 1.5 * stats::rnorm(150)
    y <- colSums(matrix(stats::runif(n * 150), n) < stats::plogis(outer(stats::rnorm(n, ab[1], ab[2]), truth, "-")))
    c(difficulty_shift(y, n, m, ab), none = mean(y == 0))
  }))
  expect_gt(mean(est[, "none"]), 0.1)                        # the case the function is for
  expect_equal(mean(est[, "shift"]), 0.8, tolerance = 0.12)
  expect_equal(mean(est[, "spread"]), 1.5, tolerance = 0.12)
})

test_that("like_with_like recovers a step and keeps to the common range", {
  set.seed(5)
  m <- c(stats::runif(60, -2, 4), stats::runif(80, 1, 9)); off <- rep(c(FALSE, TRUE), c(60, 80))
  y <- 2 - 0.4 * m + 0.3 * off + stats::rnorm(140, 0, 0.2)
  r <- like_with_like(y, m, off)
  expect_equal(r$n_on + r$n_off + r$n_off_harder, sum(m >= min(m[off])))
  expect_equal(r$n_off_harder, sum(m[off] > max(m[!off])))
  expect_equal(r$slope, -0.4, tolerance = 0.1)
  expect_lt(abs(r$step - 0.3), 3 * r$se_step)
  expect_lt(abs(r$slope_diff), 3 * r$se_slope_diff)
  # a step that exists only beyond the common range is not seen
  y2 <- 2 - 0.4 * m + 3 * (off & m > max(m[!off])) + stats::rnorm(140, 0, 0.2)
  r2 <- like_with_like(y2, m, off)
  expect_lt(abs(r2$step), 3 * r2$se_step)
})
