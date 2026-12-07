source(file.path("..", "..", "R", "lexicon.R"))

test_that("valid_stem keeps words and drops junk", {
  expect_true(all(valid_stem(c("dog", "merry-go-round", "o'clock"))))
  expect_false(any(valid_stem(c("do you", "", "abc1", "-a", "cname", "xxx"))))
})

test_that("item_candidates strips CDI notation", {
  expect_equal(item_candidates("chicken (animal)"), "chicken")
  expect_equal(item_candidates("mommy*"), "mommy")
  expect_equal(item_candidates("soda/pop"), c("soda", "pop"))
  expect_equal(item_candidates("ice cream"), c("icecream", "ice-cream"))
  expect_equal(item_candidates("woof woof"), c("woof", "woofwoof"))
  expect_equal(item_candidates("TV"), "tv")
})

counts <- data.frame(
  stem = c("dog", "dog", "be", "sam", "sam", "do you", "zzq", "bean"),
  part_of_speech = c("noun", "verb", "aux", "propn", "noun", "aux pron", "bab", "noun"),
  n_input = c(90, 10, 500, 30, 5, 7, 3, 20),
  n_child = c(9, 1, 50, 3, 0, 0, 1, 2),
  n_child_u36 = c(5, 0, 20, 1, 0, 0, 1, 1),
  n_children = c(4, 1, 6, 2, 0, 0, 1, 2),
  n_children_u36 = c(3, 0, 5, 1, 0, 0, 1, 1),
  n_corpora = c(5, 2, 8, 3, 1, 1, 1, 1)
)

test_that("build_lexicon collapses parts of speech and flags proper names", {
  lex <- build_lexicon(counts)
  expect_setequal(lex$lemma, c("dog", "be", "sam", "bean"))
  dog <- lex[lex$lemma == "dog", ]
  expect_equal(dog$n_input, 100)
  expect_equal(dog$pos, "noun")
  expect_equal(dog$lexical_class, "nouns")
  expect_equal(dog$n_children, 4)
  expect_true(lex$proper[lex$lemma == "sam"])
  expect_true(is.na(lex$rank[lex$lemma == "sam"]))
  expect_equal(lex$rank[lex$lemma == "be"], 1)
  expect_equal(sum(lex$p_input), 1)
})

test_that("build_lexicon applies the corpus filter", {
  expect_false("bean" %in% build_lexicon(counts, min_corpora = 3)$lemma)
})

test_that("map_items lemmatises, honours overrides and reports misses", {
  items <- data.frame(item_id = 1:5, item_definition = c(
    "beans", "is", "dog", "peanut butter", "pet's name"))
  stems <- dominant_stem(data.frame(
    form = c("beans", "is", "is"), stem = c("bean", "be", "it"), n = c(9, 50, 2)))
  ov <- data.frame(item_definition = c("peanut butter", "pet's name"),
                   lemmas = c("dog;be", ""))
  m <- map_items(items, c("dog", "be", "bean"), stems, ov)
  expect_equal(m$lemma[m$item_id == 1], "bean")
  expect_equal(m$lemma[m$item_id == 2], "be")
  expect_equal(m$lemma[m$item_id == 4], c("dog", "be"))
  expect_true(is.na(m$lemma[m$item_id == 5]))
})
