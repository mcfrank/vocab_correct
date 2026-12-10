# Rated age of acquisition for the lexicon's lemmas, from Kuperman, Stadthagen-Gonzalez &
# Brysbaert (2012), "Age-of-acquisition ratings for 30,000 English words", Behavior
# Research Methods 44, 978-990 (the authors' file AoA_ratings_Kuperman_et_al_BRM.xlsx).
#
#   Rscript data-raw/build_aoa.R <path to the xlsx>     writes data/kuperman_aoa.csv
#
# Output: lemma, aoa (mean rated age in years) for lexicon lemmas that have a rating.
args <- commandArgs(trailingOnly = TRUE)
k <- as.data.frame(readxl::read_excel(args[1]))
k <- data.frame(lemma = tolower(k$Word), aoa = suppressWarnings(as.numeric(k$Rating.Mean)))
k <- k[!is.na(k$aoa) & !duplicated(k$lemma), ]
lex <- read.csv("data/lexicon.csv")
out <- k[k$lemma %in% lex$lemma, ]
out <- out[order(out$lemma), ]
write.csv(out, "data/kuperman_aoa.csv", row.names = FALSE)
cat("lexicon lemmas:", nrow(lex), " with a rating:", nrow(out), "\n")
