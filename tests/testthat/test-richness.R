source(file.path("..", "..", "R", "richness.R"))

test_that("chao1 adds the unseen types implied by singletons and doubletons", {
  expect_equal(chao1(c(0, 0, 5, 3)), 2)                       # nothing seen once: nothing added
  expect_equal(chao1(c(1, 1, 1, 1, 2, 2, 9, 0)), 7 + 4 * 3 / (2 * 3))
  expect_equal(chao1(integer(0)), 0)
})

test_that("split_half and chao1 come close to the truth for equally common types", {
  set.seed(1)
  K <- stats::rpois(500, 1.2)                                 # 500 types, about 30% unseen
  expect_lt(abs(chao1(K) - 500), 60)
  expect_lt(abs(split_half(K, 100) - 500), 60)
  expect_equal(split_half(c(0, 0)), 0)
})

test_that("calibrated_richness scales the off-form estimate by what the ticked lemmas show", {
  set.seed(3)
  # 300 ticked lemmas and 200 off-form lemmas the child says, all at the same low rate,
  # 400 off-form lemmas never said, 50 unticked checklist lemmas with no tokens
  K <- c(stats::rpois(300, 0.7), stats::rpois(200, 0.7), rep(0, 400), rep(0, 50))
  g <- rep(c("on-form, parent: yes", "off-form", "off-form", "on-form, parent: no"), c(300, 200, 400, 50))
  r <- calibrated_richness(K, g)
  expect_equal(r[["ticked"]], 300)
  expect_equal(r[["off"]], r[["off_raw"]] * r[["factor"]])
  expect_lt(abs(r[["off"]] - 200), 50)
  expect_lt(r[["off_seen"]], 130)                             # about half are seen
  # false tokens on the never-said lemmas inflate the count; taking their expected
  # numbers off brings it back
  Kf <- K; Kf[501:900] <- stats::rpois(400, 0.3)
  lam <- rep(c(0, 0.3, 0.3, 0), c(300, 200, 400, 50))
  expect_gt(calibrated_richness(Kf, g)[["off"]], 280)
  expect_lt(abs(calibrated_richness(Kf, g, lambda = lam)[["off"]] - 200), 60)
  expect_true(is.na(calibrated_richness(c(0, 3), c("on-form, parent: yes", "off-form"))[["off"]]))
  expect_equal(calibrated_richness(c(1, 4), rep("on-form, parent: yes", 2), lambda = 0.1)[["off_raw"]], 0)   # no off-form lemmas
})

test_that("checked_richness thins singletons and doubletons by the hand-check rates", {
  set.seed(4)
  K <- c(stats::rpois(300, 0.7), stats::rpois(200, 0.7), rep(0, 50))
  g <- rep(c("on-form, parent: yes", "off-form", "on-form, parent: no"), c(300, 200, 50))
  one <- rbind(tick = c(p1 = 1, any2 = 1, all2 = 1), off = c(p1 = 1, any2 = 1, all2 = 1))
  expect_equal(checked_richness(K, g, one), calibrated_richness(K, g))   # nothing thinned
  # by hand: off-form counts 5, 1, 1, 2, 2 with p1 0.5, any2 0.8, all2 0.6
  r <- rbind(tick = c(p1 = 1, any2 = 1, all2 = 1), off = c(p1 = 0.5, any2 = 0.8, all2 = 0.6))
  e <- checked_richness(c(3, 1, 5, 1, 1, 2, 2), c("on-form, parent: yes", "on-form, parent: yes", rep("off-form", 5)), r)
  seen <- 1 + 0.5 * 2 + 0.8 * 2; g1 <- 0.5 * 2 + 0.2 * 2; g2 <- 0.6 * 2
  expect_equal(e[["off_seen"]], seen)
  expect_equal(e[["off_raw"]], seen + g1 * (g1 - 1) / (2 * (g2 + 1)))
  expect_equal(e[["factor"]], 2 / chao1(c(3, 1)))
})

test_that("handcheck_rates pools units by word group and token count", {
  u <- data.frame(score_group = rep(c("high", "low"), each = 4), lemma_group = rep(c("tick", "tick", "off", "off"), 2),
                  lemma_tokens = rep(1:2, 4), units = c(10, 5, 20, 10, 10, 5, 20, 10),
                  any_a = c(8, 5, 15, 9, 6, 5, 13, 7), all_a = c(8, 4, 15, 6, 6, 3, 13, 5))
  r <- handcheck_rates(u)
  expect_equal(r["tick", "p1"], 14 / 20)
  expect_equal(r["off", "any2"], 16 / 20)
  expect_equal(r["off", "all2"], 11 / 20)
})
