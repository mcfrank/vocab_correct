for (f in c("lexicon.R", "simulate.R", "model_data.R", "babyview_data.R")) source(file.path("..", "..", "R", f))

test_that("rate_mixing recovers a known share", {
  # One bin. Not-produced lemmas: 0.05 child tokens per adult token; produced: 0.15.
  # Off-form lemmas at 0.09 are therefore 40% produced.
  d <- data.frame(
    group = rep(c("on-form, parent: no", "on-form, parent: yes", "off-form"), each = 2),
    A = c(100, 100, 100, 100, 100, 100), K = c(4, 6, 14, 16, 8, 10),
    bin = factor("b", levels = "b"))
  rm <- rate_mixing(d)
  expect_equal(rm$rate_no, 0.05)
  expect_equal(rm$rate_yes, 0.15)
  expect_equal(rm$pi, 0.4)
  expect_equal(rm$n_off, 2)
})

test_that("pair_table windows child tokens and groups lemmas by the last CDI", {
  lexm <- data.frame(lemma = c("dog", "cat", "run"), on_form = c(TRUE, TRUE, FALSE))
  bv <- list(
    cdi = data.frame(child_id = "a", age_month = c(18, 18, 24, 24),
                     lemma = c("dog", "cat", "dog", "cat"), produces = c(0, 0, 1, 0)),
    child_counts = data.frame(child_id = "a", age_month = c(12, 20, 25, 30),
                              lemma = c("dog", "dog", "run", "dog"), n = c(9, 2, 1, 7)),
    adult_counts = data.frame(child_id = "a", lemma = c("dog", "run"), n = c(50, 5)))
  d <- pair_table(bv, lexm)
  expect_equal(d$K, c(2, 0, 1))            # months 17 to 25 only
  expect_equal(d$A, c(50, 0, 5))
  expect_equal(d$group, c("on-form, parent: yes", "on-form, parent: no", "off-form"))
})
