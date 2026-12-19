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
