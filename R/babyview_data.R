# Read the BabyView aggregate export into the tidy tables `make_stan_data()` expects.

#' @param dir directory with child_lemma_counts.csv, other_lemma_counts.csv,
#'   month_totals.csv (scripts/export_babyview_counts.py) and cdi_items.csv
#'   (child_id, age_month, form, item_kind, item_definition, value)
#' @param lexm output of `prep_lexicon()`
#' @param forms data/childes_form_stem.csv
#' @param overrides data-raw/cdi_item_overrides.csv
#' @param child_n columns of child_lemma_counts.csv summed into the child-labelled count:
#'   "n" is every child-labelled token; with an export made with a checker score,
#'   c("n_s50", "n_s80") is the tokens the checker accepts (score 50 or more). Rows left
#'   with no token are dropped.
#' @return list: months, cdi, child_counts, adult_counts, admins (raw scores)
load_babyview <- function(dir, lexm, forms, overrides, child_n = "n", merges = NULL) {
  mt <- read.csv(file.path(dir, "month_totals.csv"))
  cc <- read.csv(file.path(dir, "child_lemma_counts.csv"))
  stopifnot(all(child_n %in% names(cc)))
  cc$n <- rowSums(cc[child_n])
  cc <- cc[cc$n > 0, c("child_id", "age_month", "lemma", "n")]
  oc <- read.csv(file.path(dir, "other_lemma_counts.csv"))
  if (!is.null(merges)) {                 # variants counted under their checklist lemma
    cc$lemma <- merged_lemma(cc$lemma, merges)
    cc <- stats::aggregate(n ~ child_id + age_month + lemma, cc, sum)
    oc$lemma <- merged_lemma(oc$lemma, merges)
    oc <- stats::aggregate(cbind(n_adult, n_other) ~ child_id + lemma, oc, sum)
  }
  it <- read.csv(file.path(dir, "cdi_items.csv"))
  it <- it[it$item_kind == "word", ]
  it$produces <- as.integer(!is.na(it$value) & it$value == "produces")

  # Item -> lemma for every item definition on either form; a lemma is produced if any
  # of its items is.
  defs <- data.frame(item_id = unique(it$item_definition),
                     item_definition = unique(it$item_definition))
  map <- map_items(defs, lexm$lemma[lexm$on_form], dominant_stem(forms), overrides)
  map <- map[!is.na(map$lemma), c("item_definition", "lemma")]
  cdi <- merge(it[c("child_id", "age_month", "item_definition", "produces")], map,
               by = "item_definition")
  cdi <- stats::aggregate(produces ~ child_id + age_month + lemma, cdi, max)

  admins <- stats::aggregate(produces ~ child_id + age_month + form, it, sum)
  names(admins)[4] <- "raw_score"
  list(
    months = data.frame(child_id = mt$child_id, age_month = mt$age_month,
                        n_tokens = mt$n_child_lexicon),
    cdi = cdi, child_counts = cc,
    adult_counts = data.frame(child_id = oc$child_id, lemma = oc$lemma,
                              n = oc$n_adult + oc$n_other),
    admins = admins)
}

#' The merge table to use: the file named by the environment variable LEMMA_MERGES
#' (normally data-raw/lemma_merges.csv), or NULL when it is not set.
read_merges <- function(path = Sys.getenv("LEMMA_MERGES")) {
  if (nzchar(path)) utils::read.csv(path) else NULL
}

#' The lemma each lemma is counted under.
#'
#' @param lemma character vector
#' @param merges data frame `lemma`, `into` (data-raw/lemma_merges.csv): variants of one
#'   word that are folded into a single lemma
merged_lemma <- function(lemma, merges) {
  m <- match(lemma, merges$lemma)
  ifelse(is.na(m), lemma, merges$into[m])
}

#' Fold lemma variants into one lemma in a prepared lexicon.
#'
#' The variant's row is dropped and its input share added to the lemma it joins, which
#' keeps its own class and difficulty and is on a form if either was. Pass the result to
#' `load_babyview()` together with the same `merges`.
#'
#' @param lexm output of `prep_lexicon()`
#' @param merges data frame `lemma`, `into`; rows naming a lemma not in `lexm` are ignored
merge_lexicon <- function(lexm, merges) {
  merges <- merges[merges$lemma %in% lexm$lemma & merges$into %in% lexm$lemma, ]
  stopifnot(!any(merges$into %in% merges$lemma), !anyDuplicated(merges$lemma))
  from <- match(merges$lemma, lexm$lemma); to <- match(merges$into, lexm$lemma)
  for (j in seq_along(from)) {
    lexm$p[to[j]] <- lexm$p[to[j]] + lexm$p[from[j]]
    lexm$on_form[to[j]] <- lexm$on_form[to[j]] || lexm$on_form[from[j]]
    lexm$on_wg[to[j]] <- lexm$on_wg[to[j]] || lexm$on_wg[from[j]]
  }
  lexm$lp <- log(lexm$p)
  out <- lexm[-from, ]
  rownames(out) <- NULL
  out
}

#' Keep only some children in the output of `load_babyview()`.
#'
#' @param bv output of `load_babyview()`
#' @param ids child ids to keep
#' Drop CDI administrations with more than `cap` on-form lemmas ticked.
#'
#' @param bv output of `load_babyview()`
#' @param lexm output of `prep_lexicon()`
#' @param cap largest on-form count kept
#' @param max_gap months after a child's last CDI (before the cap) that the fit uses
#' @return list: `bv` with those administrations' answers removed from `cdi`, and `end_age`,
#'   the last month to use per child, from all its CDIs (for `make_stan_data()`)
cap_administrations <- function(bv, lexm, cap, max_gap = 1) {
  ids <- sort(unique(bv$cdi$child_id))
  end_age <- vapply(ids, function(id) max(bv$cdi$age_month[bv$cdi$child_id == id]) + max_gap, 0)
  on <- bv$cdi$lemma %in% lexm$lemma[lexm$on_form]
  s <- stats::aggregate(list(score = bv$cdi$produces[on]),
                        list(child_id = bv$cdi$child_id[on], age_month = bv$cdi$age_month[on]), sum)
  drop <- paste(s$child_id, s$age_month)[s$score > cap]
  bv$cdi <- bv$cdi[!(paste(bv$cdi$child_id, bv$cdi$age_month) %in% drop), ]
  list(bv = bv, end_age = end_age, dropped = length(drop))
}

subset_children <- function(bv, ids) {
  lapply(bv, function(d) d[d$child_id %in% ids, , drop = FALSE])
}

#' One row per child and lemma: adult count, child-labelled count, last CDI answer.
#'
#' Uses the same window as `make_stan_data()`: months from `min_age` to `max_gap` months
#' after the child's last CDI. Adult counts cover all of the child's recordings.
#'
#' @param bv output of `load_babyview()`
#' @param lexm output of `prep_lexicon()`
#' @return data frame: child, last_cdi, lemma, group ("on-form, parent: yes",
#'   "on-form, parent: no", "off-form"), A (adult tokens), K (child-labelled tokens)
pair_table <- function(bv, lexm, min_age = 17, max_gap = 1) {
  rows <- lapply(sort(unique(bv$cdi$child_id)), function(id) {
    last <- max(bv$cdi$age_month[bv$cdi$child_id == id])
    cc <- bv$child_counts[bv$child_counts$child_id == id & bv$child_counts$age_month >= min_age &
                            bv$child_counts$age_month <= last + max_gap, ]
    if (!nrow(cc)) return(NULL)
    K <- as.numeric(tapply(cc$n, cc$lemma, sum)[lexm$lemma])
    K[is.na(K)] <- 0
    ac <- bv$adult_counts[bv$adult_counts$child_id == id, ]
    A <- ac$n[match(lexm$lemma, ac$lemma)]
    A[is.na(A)] <- 0
    cd <- bv$cdi[bv$cdi$child_id == id & bv$cdi$age_month == last, ]
    y <- cd$produces[match(lexm$lemma, cd$lemma)]
    group <- ifelse(!lexm$on_form, "off-form",
                    ifelse(y == 1, "on-form, parent: yes", "on-form, parent: no"))
    data.frame(child = id, last_cdi = last, lemma = lexm$lemma, group, A, K)
  })
  d <- do.call(rbind, rows)
  d[!is.na(d$group), ]
}

#' Child-labelled and expected other-speaker tokens per lemma around every CDI.
#'
#' One block of rows per administration, for `rate_mixing()` by score. The window is the
#' administration's month and `half_window` months either side. Other speakers' counts of
#' a lemma are known per child, not per month, so a lemma's exposure in the window is the
#' window's other-speaker tokens times the lemma's share of the child's other-speaker
#' tokens. Windows of administrations close together overlap.
#'
#' @param bv output of `load_babyview()`
#' @param lexm output of `prep_lexicon()`
#' @param other data frame child_id, age_month, n_tokens: other speakers' tokens by month
#' @param half_window months either side of the administration
#' @param since NULL, or a month: the window then runs from that month to `half_window`
#'   months after the CDI (everything recorded so far) instead of being centred on it
#' @return data frame: child, age, score (on-form lemmas ticked), lemma, group (as in
#'   `pair_table()`; on-form lemmas the form did not ask about are dropped), A_all (other
#'   speakers' tokens of the lemma over all the child's recordings), A (expected in the
#'   window), K (child-labelled tokens in the window). Administrations with no
#'   other-speaker tokens in the window are left out.
admin_pair_table <- function(bv, lexm, other, half_window = 1, since = NULL) {
  rows <- list()
  for (id in sort(unique(bv$cdi$child_id))) {
    ac <- bv$adult_counts[bv$adult_counts$child_id == id, ]
    A_all <- ac$n[match(lexm$lemma, ac$lemma)]
    A_all[is.na(A_all)] <- 0
    cdi <- bv$cdi[bv$cdi$child_id == id, ]
    for (a in sort(unique(cdi$age_month))) {
      win <- (if (is.null(since)) a - half_window else since):(a + half_window)
      N <- sum(other$n_tokens[other$child_id == id & other$age_month %in% win])
      if (N == 0 || sum(A_all) == 0) next
      cc <- bv$child_counts[bv$child_counts$child_id == id & bv$child_counts$age_month %in% win, ]
      K <- as.numeric(tapply(cc$n, cc$lemma, sum)[lexm$lemma])
      K[is.na(K)] <- 0
      cd <- cdi[cdi$age_month == a, ]
      y <- cd$produces[match(lexm$lemma, cd$lemma)]
      group <- ifelse(!lexm$on_form, "off-form",
                      ifelse(y == 1, "on-form, parent: yes", "on-form, parent: no"))
      d <- data.frame(child = id, age = a, score = sum(y[lexm$on_form], na.rm = TRUE),
                      lemma = lexm$lemma, group, A_all, A = N * A_all / sum(A_all), K)
      rows[[length(rows) + 1]] <- d[!is.na(d$group), ]
    }
  }
  do.call(rbind, rows)
}

#' Share of off-form lemmas known, by rate mixing.
#'
#' Within a bin of adult count, child-labelled tokens per adult token are f for lemmas
#' the child does not produce and f + r for lemmas the child does (both read off the
#' on-form lemmas, using the parent's answer). Off-form lemmas show f + pi * r, so
#' pi = (rate_off - rate_no) / (rate_yes - rate_no).
#'
#' @param d output of `pair_table()` with a factor column `bin`
#' @return data frame per bin: the three rates, pi (unclipped), and off-form pairs
rate_mixing <- function(d) {
  rate <- function(g) {
    x <- d[d$group == g, ]
    tapply(x$K, x$bin, sum) / tapply(x$A, x$bin, sum)
  }
  out <- data.frame(bin = levels(d$bin), rate_no = as.numeric(rate("on-form, parent: no")),
                    rate_yes = as.numeric(rate("on-form, parent: yes")),
                    rate_off = as.numeric(rate("off-form")))
  out$pi <- (out$rate_off - out$rate_no) / (out$rate_yes - out$rate_no)
  out$n_off <- as.numeric(table(d$bin[d$group == "off-form"]))
  out
}

#' Raw Words & Sentences score and on-form lemmas ticked, at each administration.
#'
#' The model counts lemmas; a CDI score counts items (680 on Words & Sentences, some with
#' no lemma and some sharing one).
#'
#' @param bv output of `load_babyview()`
#' @return data frame `raw_score`, `lemmas`, one row per Words & Sentences administration
score_pairs <- function(bv) {
  ws <- bv$admins[bv$admins$form == "WS", ]
  lem <- stats::aggregate(produces ~ child_id + age_month, bv$cdi, sum)
  m <- merge(ws, lem, by = c("child_id", "age_month"))
  data.frame(raw_score = m$raw_score, lemmas = m$produces)
}

#' On-form lemmas ticked at a raw Words & Sentences score, and the reverse.
#'
#' A quadratic through the origin fitted to the administrations (few lemmas are lost to
#' shared items at low scores, more at high ones).
#'
#' @param pairs output of `score_pairs()`
#' @return list of two functions: `lemmas(raw)` and `raw(lemmas)`
score_map <- function(pairs) {
  b <- stats::coef(stats::lm(lemmas ~ 0 + raw_score + I(raw_score^2), pairs))
  stopifnot(b[1] > 0, b[1] + 2 * b[2] * max(pairs$raw_score) > 0)   # rising over the data
  lemmas <- function(raw) unname(b[1] * raw + b[2] * raw^2)
  list(lemmas = lemmas,
       raw = function(l) if (abs(b[2]) < 1e-12) l / unname(b[1]) else
         unname((-b[1] + sqrt(b[1]^2 + 4 * b[2] * l)) / (2 * b[2])))
}
