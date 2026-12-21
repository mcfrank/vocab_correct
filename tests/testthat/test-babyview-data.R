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

test_that("admin_pair_table windows tokens and exposure around each CDI", {
  lexm <- data.frame(lemma = c("dog", "cat", "run", "cow"), on_form = c(TRUE, TRUE, FALSE, TRUE))
  bv <- list(
    cdi = data.frame(child_id = "a", age_month = c(18, 18, 24, 24),
                     lemma = c("dog", "cat", "dog", "cat"), produces = c(0, 0, 1, 0)),
    child_counts = data.frame(child_id = "a", age_month = c(12, 19, 25, 30),
                              lemma = c("dog", "dog", "run", "dog"), n = c(9, 2, 1, 7)),
    adult_counts = data.frame(child_id = "a", lemma = c("dog", "run"), n = c(60, 40)))
  other <- data.frame(child_id = "a", age_month = c(17, 19, 22, 25), n_tokens = c(100, 100, 500, 50))
  d <- admin_pair_table(bv, lexm, other)
  expect_equal(nrow(d), 6)                                   # cow was not asked: dropped
  first <- d[d$age == 18, ]; second <- d[d$age == 24, ]
  expect_equal(first$K, c(2, 0, 0))                          # months 17 to 19
  expect_equal(first$A, c(120, 0, 80))                       # 200 tokens x shares 0.6, 0, 0.4
  expect_equal(second$K, c(0, 0, 1))                         # months 23 to 25
  expect_equal(second$A, c(30, 0, 20))
  expect_equal(second$group, c("on-form, parent: yes", "on-form, parent: no", "off-form"))
  expect_equal(unique(first$score), 0); expect_equal(unique(second$score), 1)
  expect_equal(nrow(admin_pair_table(bv, lexm, other[0, ])), NULL)   # no exposure: nothing
  far <- admin_pair_table(bv, lexm, other, since = 12)        # everything from month 12 on
  expect_equal(far$K[far$age == 18], c(11, 0, 0))             # months 12 to 19
  expect_equal(far$K[far$age == 24], c(11, 0, 1))             # months 12 to 25
  expect_equal(far$A[far$age == 24], c(450, 0, 300))          # 750 tokens x shares
})

test_that("load_babyview sums the chosen child-count columns and drops empty rows", {
  d <- tempfile(); dir.create(d)
  write.csv(data.frame(child_id = "a", age_month = 20, n_child = 9, n_child_lexicon = 9,
                       n_other = 50, n_other_lexicon = 50), file.path(d, "month_totals.csv"), row.names = FALSE)
  write.csv(data.frame(child_id = "a", age_month = 20, lemma = c("dog", "cat"), n = c(5, 4),
                       n_unjudged = c(1, 0), n_s0 = c(1, 4), n_s20 = 0, n_s50 = c(1, 0), n_s80 = c(2, 0)),
            file.path(d, "child_lemma_counts.csv"), row.names = FALSE)
  write.csv(data.frame(child_id = "a", lemma = "dog", n_adult = 40, n_other = 10),
            file.path(d, "other_lemma_counts.csv"), row.names = FALSE)
  write.csv(data.frame(child_id = "a", age_month = 20, form = "WS", item_kind = "word",
                       category = "animals", item_definition = c("dog", "cat"), value = c("produces", "")),
            file.path(d, "cdi_items.csv"), row.names = FALSE)
  lexm <- data.frame(lemma = c("dog", "cat"), on_form = TRUE)
  forms <- data.frame(form = c("dog", "cat"), stem = c("dog", "cat"), n = 1)
  ov <- data.frame(item_definition = character(0), lemma = character(0))
  all <- load_babyview(d, lexm, forms, ov)
  expect_equal(all$child_counts$n, c(5, 4))
  acc <- load_babyview(d, lexm, forms, ov, child_n = c("n_s50", "n_s80"))
  expect_equal(acc$child_counts$lemma, "dog")
  expect_equal(acc$child_counts$n, 3)
  expect_error(load_babyview(d, lexm, forms, ov, child_n = "nope"))
})

test_that("merge_lexicon folds variants into their lemma", {
  lexm <- data.frame(lemma = c("dog", "doggie", "run", "mommy", "mama"), p = c(.4, .1, .2, .2, .1),
                     cls = 1, on_form = c(TRUE, FALSE, FALSE, TRUE, TRUE), lp = 0,
                     delta = c(1, NA, NA, 2, 3), on_wg = c(FALSE, FALSE, FALSE, FALSE, TRUE))
  mg <- data.frame(lemma = c("doggie", "mama", "absent"), into = c("dog", "mommy", "dog"))
  m <- merge_lexicon(lexm, mg)
  expect_equal(m$lemma, c("dog", "run", "mommy"))
  expect_equal(m$p, c(.5, .2, .3))
  expect_equal(m$delta, c(1, NA, 2))                 # the joined lemma keeps its difficulty
  expect_equal(m$on_wg, c(FALSE, FALSE, TRUE))
  expect_equal(m$lp, log(m$p))
  expect_equal(merged_lemma(c("doggie", "cat"), mg), c("dog", "cat"))
  expect_error(merge_lexicon(lexm, data.frame(lemma = c("doggie", "dog"), into = c("dog", "run"))))
})

test_that("load_babyview counts variants under their lemma when given merges", {
  d <- tempfile(); dir.create(d)
  write.csv(data.frame(child_id = "a", age_month = 20, n_child = 9, n_child_lexicon = 9,
                       n_other = 50, n_other_lexicon = 50), file.path(d, "month_totals.csv"), row.names = FALSE)
  write.csv(data.frame(child_id = "a", age_month = 20, lemma = c("dog", "doggie"), n = c(5, 4)),
            file.path(d, "child_lemma_counts.csv"), row.names = FALSE)
  write.csv(data.frame(child_id = "a", lemma = c("dog", "doggie"), n_adult = c(40, 7), n_other = c(10, 3)),
            file.path(d, "other_lemma_counts.csv"), row.names = FALSE)
  write.csv(data.frame(child_id = "a", age_month = 20, form = "WS", item_kind = "word",
                       category = "animals", item_definition = "dog", value = "produces"),
            file.path(d, "cdi_items.csv"), row.names = FALSE)
  lexm <- data.frame(lemma = "dog", on_form = TRUE)
  forms <- data.frame(form = "dog", stem = "dog", n = 1)
  ov <- data.frame(item_definition = character(0), lemma = character(0))
  bv <- load_babyview(d, lexm, forms, ov, merges = data.frame(lemma = "doggie", into = "dog"))
  expect_equal(bv$child_counts$lemma, "dog"); expect_equal(bv$child_counts$n, 9)
  expect_equal(bv$adult_counts$n, 60)
})

test_that("subset_children keeps the chosen children in every table", {
  bv <- list(
    cdi = data.frame(child_id = c("a", "b", "c"), age_month = 18, lemma = "dog", produces = 1),
    months = data.frame(child_id = c("a", "a", "b"), age_month = c(18, 19, 18), n_tokens = 5),
    adult_counts = data.frame(child_id = c("b", "c"), lemma = "dog", n = 3))
  s <- subset_children(bv, c("a", "c"))
  expect_equal(names(s), names(bv))
  expect_equal(s$cdi$child_id, c("a", "c"))
  expect_equal(nrow(s$months), 2)
  expect_equal(s$adult_counts$child_id, "c")
})

test_that("cap_administrations drops CDIs above the cap and keeps each child's last month", {
  lexm <- data.frame(lemma = c("a", "b", "c", "x"), on_form = c(TRUE, TRUE, TRUE, FALSE))
  cdi <- data.frame(child_id = rep(c("k1", "k2"), c(8, 4)),
                    age_month = c(rep(c(18, 24), each = 4), rep(20, 4)),
                    lemma = rep(c("a", "b", "c", "x"), 3),
                    produces = c(1, 0, 0, 1,  1, 1, 1, 1,  1, 1, 0, 0))
  bv <- list(cdi = cdi, months = data.frame(child_id = "k1", age_month = 18))
  cp <- cap_administrations(bv, lexm, cap = 2)
  expect_equal(cp$dropped, 1)                                   # k1 at 24 has 3 on-form
  expect_equal(sort(unique(paste(cp$bv$cdi$child_id, cp$bv$cdi$age_month))), c("k1 18", "k2 20"))
  expect_equal(cp$end_age, c(k1 = 25, k2 = 21))
  expect_equal(cp$bv$months, bv$months)
})

test_that("score_pairs and score_map link raw scores and lemmas ticked", {
  bv <- list(
    admins = data.frame(child_id = c("a", "a", "b"), age_month = c(12, 24, 24),
                        form = c("WG", "WS", "WS"), raw_score = c(5, 3, 2)),
    cdi = data.frame(child_id = c("a", "a", "a", "b", "b"), age_month = c(12, 24, 24, 24, 24),
                     lemma = c("dog", "dog", "cat", "dog", "cat"), produces = c(1, 1, 1, 1, 0)))
  pr <- score_pairs(bv)
  pr <- pr[order(pr$raw_score), ]                    # Words & Sentences only
  expect_equal(pr$raw_score, c(2, 3))
  expect_equal(pr$lemmas, c(1, 2))
  raw <- seq(20, 680, by = 20)
  m <- score_map(data.frame(raw_score = raw, lemmas = 0.97 * raw - 5e-5 * raw^2))
  expect_equal(m$lemmas(300), 0.97 * 300 - 5e-5 * 300^2)
  expect_equal(m$raw(m$lemmas(c(50, 300, 630))), c(50, 300, 630))
  expect_equal(score_map(data.frame(raw_score = raw, lemmas = 0.9 * raw))$raw(90), 100)
})
