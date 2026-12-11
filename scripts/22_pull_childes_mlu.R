# Pull, for every stem in North American English CHILDES, the mean length in words of the
# utterances it occurs in (MLU-w; Braginsky et al., 2019), from childes-db (Redivis).
#
# Speech from everyone except the target child, target children under 48 months, as in
# scripts/01_pull_childes.R. An utterance counts once per stem.
# Output: data/childes_lemma_mlu.csv, one row per stem:
#   n_utt    utterances that contain the stem
#   mlu      their mean length in words
#   n_solo   utterances in which it is the only word
#   n_final  utterances of two or more words in which it is the last word
# Run from the project root: Rscript scripts/22_pull_childes_mlu.R

suppressPackageStartupMessages(library(redivis))
CHILDES_REF <- "childes_db:b6q6"
CHILDES_VERSION <- "v1.4"
MAX_AGE_DAYS <- 1461 # 48 months

sql <- sprintf("
WITH s AS (
  SELECT LOWER(t.stem) AS stem, t.utterance_id, MAX(u.num_tokens) AS len,
         MAX(CASE WHEN t.token_order = u.num_tokens THEN 1 ELSE 0 END) AS last
  FROM token t JOIN utterance u ON t.utterance_id = u.id
  WHERE t.collection_name = 'Eng-NA' AND t.language = 'eng' AND t.target_child_age < %d
    AND t.speaker_role != 'Target_Child' AND t.stem IS NOT NULL AND t.stem != ''
    AND u.num_tokens > 0
  GROUP BY 1, 2)
SELECT stem, COUNT(*) AS n_utt, AVG(len) AS mlu,
       SUM(CASE WHEN len = 1 THEN 1 ELSE 0 END) AS n_solo,
       SUM(CASE WHEN len > 1 AND last = 1 THEN 1 ELSE 0 END) AS n_final
FROM s GROUP BY 1", MAX_AGE_DAYS)

ds <- redivis$organization("datapages")$dataset(CHILDES_REF, version = CHILDES_VERSION)
d <- ds$query(sql)$to_tibble()
d <- d[order(-d$n_utt, d$stem), ]
write.csv(d, "data/childes_lemma_mlu.csv", row.names = FALSE)
cat(sprintf("%d stems; %d stem-utterance pairs; overall mean length %.2f\n",
            nrow(d), sum(d$n_utt), sum(d$mlu * d$n_utt) / sum(d$n_utt)))
