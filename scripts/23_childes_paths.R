# An outside check on the whole score-to-total table from human-transcribed child speech:
# for each densely recorded CHILDES child, the path of (checklist lemmas produced so far,
# off-form lemmas produced so far), as scripts/13_speechome_path.R does for one child.
#
# A lemma counts as produced from the month of the child's second token of it. Reading the
# off-form count when the on-form count passes each score of the table gives one row of
# the table per child. No parent report, no speaker classifier and no model are involved.
# Both counts are limited by how much was recorded, so this is a check, not a truth: rare
# (mostly off-form) lemmas are missed more often, which lowers the off-form count, while
# the on-form count also lags the child's real checklist score, which raises it.
#
# Source: childes-db (Redivis), North American and British English, target children under
# 60 months with at least MIN_TOKENS lexicon tokens. The pull is cached in
# data/childes_child_month_stem.csv (git-ignored).
# Output: results/childes_paths.csv (per child and score), results/childes_paths_summary.csv
#   Rscript scripts/23_childes_paths.R [LEMMA_MERGES is honoured]
# Drafted with Claude Fable 5.2; not yet reviewed by a human.

for (f in c("lexicon.R", "simulate.R", "model_data.R", "babyview_data.R", "recover.R")) source(file.path("R", f))
MIN_TOKENS <- 20000
cache <- "data/childes_child_month_stem.csv"
if (!file.exists(cache)) {
  suppressPackageStartupMessages(library(redivis))
  sql <- "
  SELECT target_child_id, collection_name, corpus_name, CAST(FLOOR(target_child_age / 30.44) AS INT64) AS age_month,
         LOWER(stem) AS stem, COUNT(*) AS n
  FROM token
  WHERE collection_name IN ('Eng-NA', 'Eng-UK') AND language = 'eng' AND speaker_role = 'Target_Child'
    AND target_child_age < 1826 AND stem IS NOT NULL AND stem != ''
  GROUP BY 1, 2, 3, 4, 5"
  ds <- redivis$organization("datapages")$dataset("childes_db:b6q6", version = "v1.4")
  write.csv(ds$query(sql)$to_tibble(), cache, row.names = FALSE)
}
x <- read.csv(cache)
lexm <- prep_lexicon(read.csv("data/lexicon.csv"), read.csv("data/on_form_delta.csv"))
merges <- read_merges()
if (!is.null(merges)) { lexm <- merge_lexicon(lexm, merges); x$stem <- merged_lemma(x$stem, merges) }
x <- x[x$stem %in% lexm$lemma, ]
x$on <- lexm$on_form[match(x$stem, lexm$lemma)]
tot <- tapply(x$n, x$target_child_id, sum)
keep <- names(tot)[tot >= MIN_TOKENS]
cat("children with", MIN_TOKENS, "+ lexicon tokens:", length(keep), "\n")

rows <- do.call(rbind, lapply(keep, function(id) {
  d <- x[x$target_child_id == id, ]
  d <- d[order(d$stem, d$age_month), ]
  cum <- stats::ave(d$n, d$stem, FUN = cumsum)
  first <- d[cum >= 2 & !duplicated(paste(d$stem, cum >= 2)), ]      # month of the second token
  first <- first[order(first$age_month), ]
  on_cum <- cumsum(first$on); off_cum <- cumsum(!first$on)
  at <- vapply(SCORES, function(s) if (max(on_cum) >= s) which(on_cum >= s)[1] else NA_integer_, 0L)
  data.frame(child = match(id, keep), collection = d$collection_name[1], corpus = d$corpus_name[1],
             tokens = sum(d$n), first_month = min(d$age_month), last_month = max(d$age_month),
             on_form_lemmas = SCORES, off_form = off_cum[at], age = first$age_month[at],
             tokens_by_then = vapply(seq_along(SCORES), function(j) if (is.na(at[j])) NA_real_ else sum(d$n[d$age_month <= first$age_month[at[j]]]), 0))
}))
rows <- rows[!is.na(rows$off_form), ]
write.csv(rows, "results/childes_paths.csv", row.names = FALSE)
q <- function(v, p) round(unname(stats::quantile(v, p)))
s <- do.call(rbind, lapply(SCORES, function(sc) { r <- rows[rows$on_form_lemmas == sc, ]
  if (!nrow(r)) return(NULL)
  data.frame(on_form_lemmas = sc, children = nrow(r), off_median = q(r$off_form, .5), off_lo = q(r$off_form, .25),
             off_hi = q(r$off_form, .75), off_min = min(r$off_form), off_max = max(r$off_form),
             median_age = q(r$age, .5), median_tokens_by_then = q(r$tokens_by_then, .5)) }))
write.csv(s, "results/childes_paths_summary.csv", row.names = FALSE)
print(s, row.names = FALSE)
