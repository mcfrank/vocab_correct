# One hand-checked child against the score-to-total table.
#
# The Speechome child's word births (Roy et al. 2015; 679 words with age of first
# production, 9-25 months) are mapped onto the project lexicon. For each month this gives
# how many of the child's lemmas are on the CDI form and how many are off it: one real
# path through the table, with no parent report and no transcript counts involved.
#
# Input:  data-raw/speechome/roy_2015_words.csv (see the README there)
# Output: results/speechome_words.csv (each word's lemma and status),
#         results/speechome_path.csv (counts by month),
#         results/speechome_vs_table.csv (off-form lemmas at the table's scores)
# Run from the project root: Rscript scripts/13_speechome_path.R

for (f in c("lexicon.R", "simulate.R")) source(file.path("R", f))
lexm <- prep_lexicon(read.csv("data/lexicon.csv"), read.csv("data/on_form_delta.csv"))
stem <- dominant_stem(read.csv("data/childes_form_stem.csv", na.strings = NULL))
w <- read.csv("data-raw/speechome/roy_2015_words.csv", na.strings = NULL)

# A word is a lexicon lemma itself, or a form whose dominant CHILDES stem is one.
w$lemma <- ifelse(w$word %in% lexm$lemma, w$word, unname(stem[w$word]))
w$lemma[!(w$lemma %in% lexm$lemma)] <- NA
w$status <- ifelse(is.na(w$lemma), "not in lexicon",
                   ifelse(lexm$on_form[match(w$lemma, lexm$lemma)], "on-form", "off-form"))
write.csv(w[order(w$aoa), ], "results/speechome_words.csv", row.names = FALSE)
cat("words:", nrow(w), "\n"); print(table(w$status))
cat("not in lexicon:", paste(sort(w$word[w$status == "not in lexicon"]), collapse = " "), "\n")

# First production of each lemma is the earliest of its words.
lem <- stats::aggregate(aoa ~ lemma + status, w[!is.na(w$lemma), ], min)
cat("lemmas:", nrow(lem), "\n"); print(table(lem$status))
ages <- 10:25
path <- data.frame(
  age = ages,
  on_form = vapply(ages, function(a) sum(lem$aoa <= a & lem$status == "on-form"), 0),
  off_form = vapply(ages, function(a) sum(lem$aoa <= a & lem$status == "off-form"), 0),
  not_in_lexicon = vapply(ages, function(a) sum(w$aoa <= a & w$status == "not in lexicon"), 0))
path$off_per_on <- round(path$off_form / path$on_form, 2)
write.csv(path, "results/speechome_path.csv", row.names = FALSE)
print(path, row.names = FALSE)

# Off-form lemmas when the on-form count passes each of the table's scores, ordering
# lemmas by first production. Tables: the 34-child fit and the simulation's assumed truth.
lem <- lem[order(lem$aoa), ]
on_cum <- cumsum(lem$status == "on-form"); off_cum <- cumsum(lem$status == "off-form")
scores <- c(50, 100, 200, 300, 400)
at <- function(s) if (max(on_cum) >= s) off_cum[which(on_cum >= s)[1]] else NA
fit <- read.csv("results/lemma_table_v3c.csv")
rec <- read.csv("results/recovery_lemma.csv")
cmp <- data.frame(
  on_form_lemmas = scores, speechome = vapply(scores, at, 0),
  age = vapply(scores, function(s) if (max(on_cum) >= s) round(lem$aoa[which(on_cum >= s)[1]], 1) else NA, 0),
  fit_34_children = fit$off[match(scores, fit$on_form_lemmas)],
  simulation_truth = rec$off_true[rec$sim == rec$sim[1]][match(scores, rec$on_form_lemmas[rec$sim == rec$sim[1]])])
write.csv(cmp, "results/speechome_vs_table.csv", row.names = FALSE)
print(cmp, row.names = FALSE)
