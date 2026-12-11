# Predictors of how hard an off-form lemma is, after Braginsky et al. (2019): the model's
# off-form difficulty is a class intercept and frequency slope plus a coefficient on each
# of these (stan/vocab_lemma_conv.stan, `X_off` and `g_off`).

PREDICTORS <- c("concreteness", "phonemes", "mlu", "solo", "final", "ratio", "number", "interjection")

#' Add the difficulty predictors to the lexicon, one column each.
#'
#' concreteness (rated), phonemes (count), mlu (log mean length of the utterances the
#' lemma occurs in), solo and final (log share of those utterances in which it stands
#' alone, or last), ratio (log of children's tokens under 36 months over adults' tokens in
#' CHILDES): centred and scaled to mean 0 and sd 1 over the off-form lemmas. number and
#' interjection: 1 for number words and for interjections and communicators, else 0.
#'
#' A lemma without a value gets the one predicted from its word class and log frequency
#' (fitted on the lemmas that have one), so for it the predictor adds nothing to what
#' frequency says.
#'
#' @param lexm lexicon with `lemma`, `cls`, `lp`, `on_form` (`prep_lexicon()`, merged or not)
#' @param pred data/difficulty_predictors.csv: `lemma`, `concreteness`, `n_phonemes`, `mlu`,
#'   `n_utt`, `n_solo`, `n_final`
#' @param lex data/lexicon.csv: `lemma`, `pos`, `n_child_u36`, `n_input`
#' @return `lexm` with the columns named in `PREDICTORS`
add_predictors <- function(lexm, pred, lex) {
  k <- match(lexm$lemma, pred$lemma); m <- match(lexm$lemma, lex$lemma)
  stopifnot(!anyNA(m))
  share <- function(n) log((n[k] + 0.5) / (pred$n_utt[k] + 1))
  raw <- list(concreteness = pred$concreteness[k], phonemes = pred$n_phonemes[k], mlu = log(pred$mlu[k]),
              solo = share(pred$n_solo), final = share(pred$n_final),
              ratio = log((lex$n_child_u36[m] + 0.5) / (lex$n_input[m] + 1)))
  off <- !lexm$on_form
  for (v in names(raw)) {
    d <- data.frame(x = raw[[v]], cls = factor(lexm$cls), lp = lexm$lp)
    miss <- is.na(d$x)
    if (any(miss)) d$x[miss] <- stats::predict(stats::lm(x ~ cls + lp, d[!miss, ]), d[miss, ])
    lexm[[v]] <- (d$x - mean(d$x[off])) / stats::sd(d$x[off])
  }
  lexm$number <- as.numeric(lex$pos[m] == "num")
  lexm$interjection <- as.numeric(lex$pos[m] %in% c("intj", "co"))
  lexm
}
