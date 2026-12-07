# Pull lemma-by-part-of-speech token counts from childes-db (Redivis).
#
# Source: North American English CHILDES, target children under 48 months.
# Output: data/childes_lemma_counts.csv, one row per (stem, part_of_speech):
#   n_input        tokens from everyone except the target child
#   n_child        tokens from the target child
#   n_child_u36    target-child tokens when the child is under 36 months
#   n_children     distinct target children who produced the stem
#   n_children_u36 the same, under 36 months
#   n_corpora      distinct corpora in which someone other than the target child said it
#
# Needs a (free) Redivis account; the client logs in on first use.
# Run from the project root: Rscript scripts/01_pull_childes.R

suppressPackageStartupMessages(library(redivis))

CHILDES_REF <- "childes_db:b6q6"
CHILDES_VERSION <- "v1.4"
MAX_AGE_DAYS <- 1461 # 48 months
U36_DAYS <- 1096

sql <- sprintf("
SELECT LOWER(stem) AS stem, part_of_speech,
  SUM(CASE WHEN speaker_role != 'Target_Child' THEN 1 ELSE 0 END) AS n_input,
  SUM(CASE WHEN speaker_role = 'Target_Child' THEN 1 ELSE 0 END) AS n_child,
  SUM(CASE WHEN speaker_role = 'Target_Child' AND target_child_age < %d
      THEN 1 ELSE 0 END) AS n_child_u36,
  COUNT(DISTINCT CASE WHEN speaker_role = 'Target_Child'
      THEN target_child_id END) AS n_children,
  COUNT(DISTINCT CASE WHEN speaker_role = 'Target_Child' AND target_child_age < %d
      THEN target_child_id END) AS n_children_u36,
  COUNT(DISTINCT CASE WHEN speaker_role != 'Target_Child' THEN corpus_id END) AS n_corpora
FROM token
WHERE collection_name = 'Eng-NA' AND language = 'eng' AND target_child_age < %d
  AND stem IS NOT NULL AND stem != ''
GROUP BY 1, 2", U36_DAYS, U36_DAYS, MAX_AGE_DAYS)

ds <- redivis$organization("datapages")$dataset(CHILDES_REF, version = CHILDES_VERSION)
d <- ds$query(sql)$to_tibble()
d <- d[order(-d$n_input, d$stem, d$part_of_speech), ]

dir.create("data", showWarnings = FALSE)
write.csv(d, "data/childes_lemma_counts.csv", row.names = FALSE)
cat(sprintf("%d rows; %d input tokens; %d target-child tokens (%d under 36 months)\n",
            nrow(d), sum(d$n_input), sum(d$n_child), sum(d$n_child_u36)))

# Surface form -> stem, all speakers. Used to lemmatise CDI item names ("beans" -> "bean")
# and as a fallback lemmatiser for transcripts that have no lemma column.
sql_forms <- sprintf("
SELECT LOWER(gloss) AS form, LOWER(stem) AS stem, COUNT(*) AS n
FROM token
WHERE collection_name = 'Eng-NA' AND language = 'eng' AND target_child_age < %d
  AND stem IS NOT NULL AND stem != '' AND gloss IS NOT NULL AND gloss != ''
GROUP BY 1, 2
HAVING COUNT(*) >= 2", MAX_AGE_DAYS)
f <- ds$query(sql_forms)$to_tibble()
f <- f[order(-f$n, f$form, f$stem), ]
write.csv(f, "data/childes_form_stem.csv", row.names = FALSE)
cat(sprintf("%d form-stem pairs\n", nrow(f)))
