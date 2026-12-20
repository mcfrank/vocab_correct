# What the CDI-III lists already cover of the off-form lexicon (2026-12-19).
#
# Planning for a validation of the off-form difficulties with parent report (see
# docs/DECISIONS.md, 2026-12-19). For the original CDI-III and the two revised lists in
# web-cdi (CDI-IIIR, 210 words; CDI-IIIR v2, 100 words): which words are lemmas of our
# lexicon, on or off the Words & Sentences form, where the off-form ones fall by
# frequency rank, and how hard the fit takes them to be.
#
# The forms are copyrighted and are read from a web-cdi checkout, not copied here. Word-
# level output goes to data/cdi3/ (git-ignored); only counts are printed and written to
# results/cdi3_coverage.csv.
#   Rscript scripts/36_cdi3_coverage.R [fit summary rds] [web-cdi forms dir]
# Drafted with Claude Fable 5.2; not yet reviewed by a human.

source("R/lexicon.R"); source("R/fit_lemma.R")
args <- commandArgs(trailingOnly = TRUE)
fit_file <- if (length(args) >= 1) args[1] else "fits/lemma_tb25_s1/real_summary.rds"
forms_dir <- if (length(args) >= 2) args[2] else "~/Projects/web-cdi/webcdi/cdi_form_csv/cdi_forms"
FORMS <- c("CDI-III" = "[English_CDI3].csv", "CDI-IIIR" = "[English_CDI3R].csv",
           "CDI-IIIR v2" = "[English_CDI3Rv2].csv")
BANDS <- c(0, 500, 1000, 2000, 3000, Inf)

s <- readRDS(fit_file); L <- s$lemmas
sc <- stats::setNames(s$scalars$median, s$scalars$variable)
off <- !L$on_form
lp <- log(L$p); lp0 <- stats::median(lp[off])
L$rank_off <- NA; L$rank_off[off] <- rank(-L$p[off])
L$line <- NA
L$line[off] <- sc[paste0("a_off[", L$cls[off], "]")] + sc[paste0("beta_off[", L$cls[off], "]")] * (lp0 - lp[off])
L$delta <- NA; L$delta[off] <- L$line[off] + sc[["tau_off"]] * unname(s$z_off)
d <- utils::read.csv("data/on_form_delta.csv")
on_delta <- d$delta[match(L$lemma[L$on_form], d$lemma)]
on_delta[is.na(on_delta)] <- stats::median(on_delta, na.rm = TRUE)
th <- stats::setNames(score_abilities(on_delta, c(300, 500, 600)), c("p300", "p500", "p600"))  # known on-form
stems <- dominant_stem(utils::read.csv("data/childes_form_stem.csv", na.strings = NULL))

words <- do.call(rbind, lapply(names(FORMS), function(f) {
  x <- utils::read.csv(file.path(forms_dir, FORMS[[f]]), check.names = FALSE)
  x <- x[x$item_type == "word", ]
  m <- map_items(data.frame(item_id = x$itemID, item_definition = x$definition), L$lemma, stems)
  m$on <- L$on_form[match(m$lemma, L$lemma)]
  m$p <- L$p[match(m$lemma, L$lemma)]
  m <- m[order(m$item_id, -m$on, -m$p), ]                 # one lemma an item: on-form first, then commonest
  m <- m[!duplicated(m$item_id), ]
  i <- match(m$lemma, L$lemma)
  data.frame(form = f, item_id = m$item_id, item = m$item_definition, lemma = m$lemma,
             status = ifelse(is.na(i), "not in lexicon", ifelse(L$on_form[i], "on-form", "off-form")),
             cls = L$cls[i], rank_off = L$rank_off[i], line = L$line[i], delta = L$delta[i])
}))
# Matches to an on-form lemma that is a different word or sense ("fry" on the form is french
# fries, "tear" and "nail" are the verb and the hardware, "wound" was read as a form of
# "wind", "best" as "good"): counted as not in the lexicon, so they do not link the scales.
OTHER_SENSE <- c("wound", "best", "fry/fried", "tears", "nails")
words[words$item %in% OTHER_SENSE & words$status == "on-form", c("lemma", "cls", "rank_off", "line", "delta")] <- NA
words$status[words$item %in% OTHER_SENSE & words$status == "on-form"] <- "not in lexicon"
for (n in names(th)) words[[n]] <- stats::plogis(th[[n]] - words$delta)

dir.create("data/cdi3", showWarnings = FALSE)
utils::write.csv(words, "data/cdi3/cdi3_words.csv", row.names = FALSE)

cover <- do.call(rbind, lapply(names(FORMS), function(f) {
  w <- words[words$form == f, ]; o <- w[w$status == "off-form", ]
  b <- table(cut(o$rank_off, BANDS))
  data.frame(form = f, words = nrow(w), on_form = sum(w$status == "on-form"), off_form = nrow(o),
             not_in_lexicon = sum(w$status == "not in lexicon"), t(as.matrix(b)), check.names = FALSE,
             nouns = sum(o$cls == 1), median_line = stats::median(o$line), median_delta = stats::median(o$delta),
             known_at_300 = mean(o$p300), known_at_500 = mean(o$p500), known_at_600 = mean(o$p600))
}))
all_off <- table(cut(L$rank_off[off], BANDS))
cat("Off-form lexicon:", sum(off), "lemmas; by rank band:", paste(names(all_off), all_off, collapse = "  "), "\n")
cat("Off-form lemmas known at 630 on-form known, by band (fit, word spread integrated):\n")
gh <- statmod::gauss.quad.prob(40, "normal")
pk <- vapply(L$line[off], function(m) sum(gh$weights * stats::plogis(score_abilities(on_delta, 630) - m - sc[["tau_off"]] * gh$nodes)), 0)
print(round(tapply(pk, cut(L$rank_off[off], BANDS), sum)))
cat("\n"); num <- vapply(cover, is.numeric, TRUE)
print(cbind(cover[!num], round(cover[num], 2)), row.names = FALSE)
r2 <- words[words$form == "CDI-IIIR" & words$status == "off-form", ]
v2 <- words[words$form == "CDI-IIIR v2" & words$status == "off-form", ]
cat("\nOff-form lemmas on either revised list:", length(unique(c(r2$lemma, v2$lemma))),
    "| on both:", length(intersect(r2$lemma, v2$lemma)),
    "| also on TEDS age 3:", {
      t3 <- utils::read.csv("results/teds_threes_items.csv")
      length(intersect(unique(c(r2$lemma, v2$lemma)), t3$lemma[t3$status == "off-form"])) }, "\n")
utils::write.csv(cover, "results/cdi3_coverage.csv", row.names = FALSE)
