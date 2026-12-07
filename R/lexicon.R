# Building the bounded lexicon and mapping CDI items onto it.
#
# Unit of the lexicon: a lemma string (childes-db `stem`, lower-cased), collapsed
# over part of speech. See docs/DECISIONS.md for why.

# childes-db part-of-speech tags that are not words of the language
# (babble, child-invented forms, phonological fragments, letters, test words ...).
JUNK_POS <- c("", "bab", "chi", "phon", "x", "meta", "wplay", "neo", "unk", "dia",
              "uni", "test", "punct", "sing", "fam", "n:let", "c", "k", "wp")

# Coarse word class from the dominant part of speech.
POS_CLASS <- c(
  noun = "nouns", verb = "predicates", adj = "predicates",
  adv = "function_words", pron = "function_words", det = "function_words",
  aux = "function_words", adp = "function_words", cconj = "function_words",
  sconj = "function_words", part = "function_words", num = "function_words",
  intj = "other", on = "other", co = "other", propn = "proper"
)

# Anonymisation placeholders and speaker codes that childes-db tags as ordinary words.
STOP_LEMMAS <- c("cname", "targetchildname", "siblingname", "chi", "xxx", "yyy", "www")

#' Is a stem a usable lemma string? Letters, with internal hyphens or apostrophes.
valid_stem <- function(stem) {
  grepl("^[a-z]+([-'][a-z]+)*$", stem) & !(stem %in% STOP_LEMMAS)
}

#' Collapse (stem, part_of_speech) counts to one row per lemma.
#'
#' @param counts data frame from scripts/01_pull_childes.R
#' @param min_input drop lemmas with fewer input tokens than this
#' @param min_corpora drop lemmas heard in fewer corpora than this (a filter for
#'   transcriber typos and one-family words)
#' @return one row per lemma: counts summed over valid parts of speech, the dominant
#'   part of speech, a word class, `proper` (most tokens tagged as proper noun), input
#'   probability and rank among non-proper lemmas (NA for proper ones)
build_lexicon <- function(counts, min_input = 1, min_corpora = 1) {
  d <- counts
  d$stem <- gsub("–", "-", d$stem) # en dash, used for compounds in CHILDES
  d <- d[!(d$part_of_speech %in% JUNK_POS) & !grepl(" ", d$part_of_speech) &
           valid_stem(d$stem), ]
  num <- c("n_input", "n_child", "n_child_u36")
  lex <- stats::aggregate(d[num], list(lemma = d$stem), sum)
  # The distinct-count columns cannot be summed over parts of speech; take the largest.
  kids <- stats::aggregate(d[c("n_children", "n_children_u36", "n_corpora")],
                           list(lemma = d$stem), max)
  d <- d[order(d$stem, -d$n_input, d$part_of_speech), ]
  top <- d[!duplicated(d$stem), c("stem", "part_of_speech", "n_input")]
  names(top) <- c("lemma", "pos", "n_top")
  lex <- merge(merge(lex, kids, by = "lemma"), top, by = "lemma")
  lex$proper <- lex$pos == "propn"
  lex$lexical_class <- unname(POS_CLASS[lex$pos])
  lex$n_top <- NULL
  lex <- lex[lex$n_input >= min_input & lex$n_corpora >= min_corpora, ]
  lex <- lex[order(-lex$n_input, lex$lemma), ]
  lex$p_input <- lex$n_input / sum(lex$n_input)
  lex$rank <- NA_integer_
  lex$rank[!lex$proper] <- seq_len(sum(!lex$proper))
  rownames(lex) <- NULL
  lex
}

#' Candidate lemma strings for a CDI item definition.
#'
#' "chicken (animal)" -> "chicken"; "soda/pop" -> c("soda", "pop");
#' "ice cream" -> c("icecream", "ice-cream"); "mommy*" -> "mommy".
#' Multi-word items only yield joined forms; anything else needs an override.
item_candidates <- function(item_definition) {
  x <- tolower(item_definition)
  x <- gsub("\\(.*?\\)", "", x)
  x <- gsub("[*!]", "", x)
  alts <- trimws(strsplit(x, "/", fixed = TRUE)[[1]])
  out <- unlist(lapply(alts, function(a) {
    words <- strsplit(a, " +")[[1]]
    if (length(words) == 1) return(a)
    if (length(unique(words)) == 1) return(c(words[1], paste(words, collapse = "")))
    c(paste(words, collapse = ""), paste(words, collapse = "-"))
  }))
  unique(out[nzchar(out)])
}

#' Most frequent stem for each surface form.
#'
#' @param form_stem data frame `form`, `stem`, `n` (scripts/01_pull_childes.R)
#' @return named character vector, names = forms
dominant_stem <- function(form_stem) {
  f <- form_stem
  f$form <- gsub("–", "-", f$form)
  f$stem <- gsub("–", "-", f$stem)
  f <- f[valid_stem(f$stem), ]
  f <- f[order(f$form, -f$n, f$stem), ]
  f <- f[!duplicated(f$form), ]
  stats::setNames(f$stem, f$form)
}

#' Map CDI items to lexicon lemmas.
#'
#' Each candidate string is lemmatised with `stems` when it is a known surface form
#' ("beans" -> "bean", "is" -> "be"), and kept only if the result is in the lexicon.
#' Several items can share a lemma, and an item can have several lemmas.
#'
#' @param items data frame with `item_id` and `item_definition`
#' @param lemmas character vector of lexicon lemmas
#' @param stems named character vector from `dominant_stem()`, or NULL
#' @param overrides data frame with `item_definition` and `lemmas`
#'   (semicolon-separated; empty string = the item has no lemma)
#' @return long data frame `item_id`, `item_definition`, `lemma`; items with no lemma
#'   in the lexicon get one row with `lemma = NA`
map_items <- function(items, lemmas, stems = NULL, overrides = NULL) {
  rows <- lapply(seq_len(nrow(items)), function(i) {
    def <- items$item_definition[i]
    if (!is.null(overrides) && def %in% overrides$item_definition) {
      cand <- trimws(strsplit(overrides$lemmas[overrides$item_definition == def], ";")[[1]])
    } else {
      cand <- item_candidates(def)
      if (!is.null(stems)) {
        known <- cand %in% names(stems)
        cand[known] <- unname(stems[cand[known]])
      }
    }
    hit <- intersect(cand, lemmas)
    data.frame(item_id = items$item_id[i], item_definition = def,
               lemma = if (length(hit)) hit else NA_character_)
  })
  do.call(rbind, rows)
}
