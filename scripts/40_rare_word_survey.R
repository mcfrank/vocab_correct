# Candidate word list for the rare-word survey (2026-12-21).
#
# Plan (docs/DECISIONS.md, 2026-12-21): a one-time survey of current BabyView families in
# which parents tick words that are not on the Words & Sentences form, to test the
# off-form difficulties where no parent report reaches. This draws the candidate words.
#
#   - Pool: the fit's off-form lemmas that are nouns, predicates or function words (the
#     "other" class, interjections and sounds, is left out: 184 of 5,064), less a short
#     list of swear words and, when data/cdi3/cdi3_words.csv is there, the CDI-III words
#     (those are asked on that form).
#   - Bands: frequency rank among all off-form lemmas, as in the table of where the
#     off-form total comes from. Words are drawn at random within band, in proportion to
#     the band's word classes: the quantity tested is a band's mean rate, so nothing is
#     picked by hand. PER_VERSION says how many a parent sees from each band; the weight
#     is on the rare bands because the current families' children are 26 months and up
#     (25 children, median 29 months, 10 over 36; Airtable, counts only).
#   - Two versions (A, B), so twice the words for the same length of form. With about 25
#     families single words cannot be estimated either way; bands can.
#   - Reserves: each band's draw continues past the list. A word struck by hand (a
#     spelling variant of a form word, an inflected form, a transcription artefact) is
#     replaced by the band's next reserve, in order, which keeps the draw random.
#     `check` marks candidates for striking by rule; the striking itself is by hand.
#   - Catch words: adult words no child this age says, to measure false ticks.
#   - Anchors (Mike, 2026-12-21: some CDI-IIIR words, not the whole form): N_ANCHOR words
#     of the CDI-IIIR 100-word form, to place each child on a scale with outside data
#     (the norming sample's difficulties). Chosen from the norming responses by rule:
#     among the half of the words that go best with the rest of the form (item-rest
#     correlation), evenly spaced from the most to the least ticked. The form is
#     copyrighted, so the words go to data/cdi3/ (git-ignored) and only counts are printed.
#
# No per-word model output is written (the fit's lemma effects come from restricted
# data); the expected rates printed and written are band means from the fit's line.
# Writes results/rare_word_survey_candidates.csv and results/rare_word_survey_bands.csv,
# and data/cdi3/rare_word_survey_anchors.csv when the norming responses are there.
#   Rscript scripts/40_rare_word_survey.R [fit summary rds]
# Drafted with Claude Fable 5.2; not yet reviewed by a human.

source("R/fit_lemma.R")
args <- commandArgs(trailingOnly = TRUE)
fit_file <- if (length(args) >= 1) args[1] else "fits/lemma_tb25_s1/real_summary.rds"
BANDS <- c(0, 500, 1000, 2000, 3500, Inf)
PER_VERSION <- c(15, 25, 40, 40, 30)            # words a parent sees from each band
RESERVE <- 0.3                                  # reserves, as a share of a band's list
SWEAR <- c("fuck", "fucking", "shit", "bitch", "ass", "asshole", "damn", "goddamn", "bastard",
           "piss", "dick", "cock", "pussy", "crap")
CATCH <- c("amortize", "quorum", "fiduciary", "ombudsman", "annuity", "escrow")
KNOWN <- c(450, 550, 600)                       # on-form lemmas known, for the expected rates
FAMILIES <- 25
N_ANCHOR <- 30
set.seed(20261221)

s <- readRDS(fit_file); L <- s$lemmas
sc <- stats::setNames(s$scalars$median, s$scalars$variable)
lex <- utils::read.csv("data/lexicon.csv")
stopifnot(!any(CATCH %in% lex$lemma))
off <- L[!L$on_form, ]
off$rank_off <- rank(-off$p, ties.method = "first")
off$band <- cut(off$rank_off, BANDS, dig.lab = 5)
off[c("pos", "class", "n_input")] <- lex[match(off$lemma, lex$lemma), c("pos", "lexical_class", "n_input")]

# expected share of a band's words known, from the fit's line and spread (no lemma effects)
lp <- log(off$p)
line <- sc[paste0("a_off[", off$cls, "]")] + sc[paste0("beta_off[", off$cls, "]")] * (stats::median(lp) - lp)
d <- utils::read.csv("data/on_form_delta.csv")
on_delta <- d$delta[match(L$lemma[L$on_form], d$lemma)]
on_delta[is.na(on_delta)] <- stats::median(on_delta, na.rm = TRUE)
th <- score_abilities(on_delta, KNOWN)
gh <- statmod::gauss.quad.prob(40, "normal")
p_known <- vapply(th, function(t) vapply(line, function(m)
  sum(gh$weights * stats::plogis((t - m - sc[["tau_off"]] * gh$nodes) / sc[["s_off"]])), 0), line)

pool <- off$class != "other" & !off$lemma %in% SWEAR
cdi3 <- "data/cdi3/cdi3_words.csv"
if (file.exists(cdi3)) pool <- pool & !off$lemma %in% utils::read.csv(cdi3)$lemma else
  message("no ", cdi3, ": CDI-III words are not left out of the pool")

# ---- the draw: random order within band and class; classes in proportion ----------------
drawn <- do.call(rbind, lapply(seq_along(PER_VERSION), function(b) {
  x <- off[pool & as.integer(off$band) == b, ]
  n <- 2 * PER_VERSION[b]; total <- n + ceiling(RESERVE * n)
  x <- x[sample(nrow(x)), ]
  x$within <- stats::ave(seq_len(nrow(x)), x$class, FUN = seq_along) / as.numeric(table(x$class)[x$class])
  x <- x[order(x$within), ][seq_len(total), ]   # evenly through every class's random order
  x$role <- rep(c("list", "reserve"), c(n, total - n))
  x$version <- ifelse(x$role == "list", rep(c("A", "B"), length.out = total), NA)
  x$order <- seq_len(total)
  x
}))
stem_is_lemma <- function(w, suffix) {
  st <- sub(paste0(suffix, "$"), "", w)
  grepl(paste0(suffix, "$"), w) & (st %in% lex$lemma | paste0(st, "e") %in% lex$lemma)
}
drawn$check <- ifelse(stem_is_lemma(drawn$lemma, "ing") | stem_is_lemma(drawn$lemma, "ed"),
                      "inflected form of another lemma?", "")
out <- drawn[c("band", "order", "role", "version", "lemma", "class", "pos", "rank_off", "n_input", "check")]
names(out)[names(out) == "n_input"] <- "childes_adult_tokens"
catch <- data.frame(band = "catch", order = seq_along(CATCH), role = "catch", version = "A and B",
                    lemma = CATCH, class = NA, pos = NA, rank_off = NA, childes_adult_tokens = 0, check = "")
utils::write.csv(rbind(out, catch), "results/rare_word_survey_candidates.csv", row.names = FALSE, na = "")

# ---- what to expect ----------------------------------------------------------------------
in_pool <- tapply(pool, off$band, sum)
rate <- apply(p_known, 2, function(p) tapply(p[pool], off$band[pool], mean))
bands <- data.frame(band = levels(off$band), off_form_lemmas = as.numeric(table(off$band)),
                    in_pool = as.numeric(in_pool), per_version = PER_VERSION,
                    reserves = ceiling(RESERVE * 2 * PER_VERSION), flagged = as.numeric(tapply(
                      drawn$check != "", drawn$band, sum)))
bands[paste0("share_known_at_", KNOWN)] <- round(rate, 3)
bands[paste0("ticks_all_families_at_", KNOWN)] <- round(rate * PER_VERSION * FAMILIES)
utils::write.csv(bands, "results/rare_word_survey_bands.csv", row.names = FALSE)
print(bands, row.names = FALSE)
cat("\nwords a parent sees:", sum(PER_VERSION), "+", length(CATCH), "catch words;",
    "expected ticks per parent at", paste(KNOWN, collapse = " / "), "known:",
    paste(round(colSums(rate * PER_VERSION)), collapse = " / "), "\n")
cat("class shares, pool and list:\n")
print(round(rbind(pool = prop.table(table(off$class[pool])),
                  list = prop.table(table(drawn$class[drawn$role == "list"]))), 2))

# ---- anchors from the CDI-IIIR form --------------------------------------------------------
resp <- "data/cdi3/cdi3r_pilot_responses.csv"
if (file.exists(resp) && file.exists(cdi3)) {
  source("R/estimand.R"); source("R/rasch.R")
  r <- utils::read.csv(resp); r <- r[r$form == "English_CDI3Rv2", ]
  w <- utils::read.csv(cdi3); w <- w[w$form == "CDI-IIIR v2", ]
  Y <- tapply(r$produces, list(r$admin_row, r$itemID), sum)[, as.character(w$item_id)]
  Y <- Y[rowSums(Y) > 0, ]; J <- ncol(Y)
  w$share <- colMeans(Y)
  w$item_rest <- vapply(seq_len(J), function(j) stats::cor(Y[, j], rowSums(Y[, -j])), 0)
  good <- which(w$item_rest >= stats::median(w$item_rest))
  good <- good[order(-w$share[good])]
  a <- good[round(seq(1, length(good), length.out = N_ANCHOR))]
  utils::write.csv(w[a, c("item_id", "item", "lemma", "status", "share", "item_rest")],
                   "data/cdi3/rare_word_survey_anchors.csv", row.names = FALSE)
  dl <- rasch_cml(colSums(Y), tabulate(rowSums(Y) + 1, J + 1))
  sc <- rowSums(Y); sc <- sc[sc < J]
  th_n <- vapply(sc, function(k) stats::uniroot(function(t) sum(stats::plogis(t - dl)) - k, c(-12, 12))$root, 0)
  se <- function(items) 1 / sqrt(sum(stats::plogis(stats::median(th_n) - dl[items]) *
                                       stats::plogis(dl[items] - stats::median(th_n))))
  cat(sprintf(paste0("\nanchors: %d of the %d CDI-IIIR words (%d also on Words & Sentences), share ticking %.2f to %.2f in the ",
                     "norming sample (%d forms)\n  score on the anchors against the rest of the form: correlation %.2f | ",
                     "ability se at the median child: %.2f logits with the anchors, %.2f with the whole form (abilities' sd %.2f)\n"),
              N_ANCHOR, J, sum(w$status[a] == "on-form"), min(w$share[a]), max(w$share[a]), nrow(Y),
              stats::cor(rowSums(Y[, a]), rowSums(Y[, -a])), se(a), se(seq_len(J)), stats::sd(th_n)))
} else message("no norming responses in data/cdi3/: anchors not chosen")
