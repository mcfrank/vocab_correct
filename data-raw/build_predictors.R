# Predictors of word difficulty for the lexicon's lemmas, after Braginsky et al. (2019,
# "Consistency and variability in children's word learning across languages", Open Mind):
#   concreteness  mean rating, Brysbaert, Warriner & Kuperman (2014), Behavior Research
#                 Methods 46, 904-911 (the authors' file, as csv with Word and Conc.M)
#   n_phonemes    phonemes in the first pronunciation in the CMU Pronouncing Dictionary
#                 (cmudict-0.7b); Braginsky et al. used eSpeak
#   mlu, n_utt, n_solo, n_final   from data/childes_lemma_mlu.csv
#                 (scripts/22_pull_childes_mlu.R): mean length in words of the utterances
#                 the lemma occurs in, how many there are, and how many have it as the
#                 only word or as the last word
#
#   Rscript data-raw/build_predictors.R <concreteness csv> <cmudict txt>
#
# Output: data/difficulty_predictors.csv, one row per lexicon lemma, NA where a source
# has no entry.
args <- commandArgs(trailingOnly = TRUE)
lex <- read.csv("data/lexicon.csv")
conc <- read.csv(args[1]); conc$Word <- tolower(conc$Word)
cmu <- readLines(args[2], encoding = "latin1", warn = FALSE)
cmu <- iconv(cmu[!startsWith(cmu, ";;;")], "latin1", "UTF-8", sub = "")
word <- tolower(sub("[ \t].*$", "", cmu))              # word, then spaces or a tab, then phones
keep <- !grepl("\\(", word) & !duplicated(word)          # first pronunciation only
n_ph <- stats::setNames(lengths(strsplit(trimws(sub("^\\S+\\s+", "", cmu[keep])), "\\s+")), word[keep])
mlu <- read.csv("data/childes_lemma_mlu.csv")
m <- match(lex$lemma, mlu$stem)
out <- data.frame(lemma = lex$lemma,
                  concreteness = conc$Conc.M[match(lex$lemma, conc$Word)],
                  n_phonemes = unname(n_ph[lex$lemma]),
                  mlu = round(mlu$mlu[m], 4), n_utt = mlu$n_utt[m], n_solo = mlu$n_solo[m],
                  n_final = mlu$n_final[m])
write.csv(out, "data/difficulty_predictors.csv", row.names = FALSE)
cat("lexicon lemmas:", nrow(out), "\n")
for (v in c("concreteness", "n_phonemes", "mlu")) {
  cat(sprintf("  %-13s on-form %d of %d, off-form (not proper) %d of %d\n", v,
              sum(!is.na(out[[v]]) & lex$on_form), sum(lex$on_form),
              sum(!is.na(out[[v]]) & !lex$on_form & !lex$proper), sum(!lex$on_form & !lex$proper)))
}
