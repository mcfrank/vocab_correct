source(file.path("..", "..", "R", "predictors.R"))

test_that("add_predictors standardises over off-form lemmas, imputes and flags classes", {
  set.seed(1)
  n <- 40
  lexm <- data.frame(lemma = paste0("w", 1:n), cls = rep(1:2, n / 2), lp = -seq(2, 9, length.out = n),
                     on_form = rep(c(TRUE, FALSE), c(10, 30)))
  pred <- data.frame(lemma = lexm$lemma, concreteness = 5 + 0.3 * lexm$lp + rnorm(n, 0, 0.1),
                     n_phonemes = sample(2:8, n, TRUE), mlu = runif(n, 2, 9),
                     n_utt = 100, n_solo = rep(c(0, 10), n / 2), n_final = sample(5:60, n, TRUE))
  pred$concreteness[c(12, 30)] <- NA
  pred <- pred[-40, ]                                         # a lemma with no row at all
  lex <- data.frame(lemma = lexm$lemma, pos = "noun", n_child_u36 = 5, n_input = 50)
  lex$pos[c(11, 13)] <- c("num", "co"); lex$n_child_u36[20] <- 500
  x <- add_predictors(lexm, pred, lex)
  expect_true(all(PREDICTORS %in% names(x)))
  expect_false(anyNA(x[PREDICTORS]))
  off <- !lexm$on_form
  for (v in c("concreteness", "phonemes", "mlu", "solo", "final", "ratio")) {
    expect_equal(mean(x[[v]][off]), 0); expect_equal(stats::sd(x[[v]][off]), 1)
  }
  expect_equal(which(x$number == 1), 11); expect_equal(which(x$interjection == 1), 13)
  expect_equal(which.max(x$ratio), 20)
  expect_gt(x$solo[2], x$solo[1])                             # more often alone: higher
  # imputed values follow frequency: close to the lemma's own (hidden) value here
  full <- pred; full$concreteness[c(12, 30)] <- 5 + 0.3 * lexm$lp[c(12, 30)]
  expect_equal(x$concreteness[c(12, 30)], add_predictors(lexm, full, lex)$concreteness[c(12, 30)], tolerance = 0.1)
})
