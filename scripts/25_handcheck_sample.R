# Draw the sample for a hand-check of rarely caught words: for the three highest- and
# three lowest-scoring single-child-home children (last CDI, 2,000+ accepted tokens so
# far), lemmas with exactly one or two accepted tokens from 12 months to the month of
# that CDI: 50 off-form, 20 ticked and 20 unticked checklist lemmas per child, at random.
# The question for the coder: did the target child say this word here?
#
# The ticked lemmas are the benchmark (the parent says the child says them); the off-form
# lemmas are what the score-to-total table turns on (see scripts/24_richness_table.R).
#
# Output: <export dir>/handcheck_sample.csv, one row per child x month x export lemma,
# with child ids. It is restricted: the export folders are git-ignored and the file is
# never printed. Only counts by group are shown.
#   Rscript scripts/25_handcheck_sample.R [export dir] [child count columns]   (LEMMA_MERGES honoured)
# Drafted with Claude Fable 5.2; not yet reviewed by a human.

for (f in c("lexicon.R", "simulate.R", "model_data.R", "babyview_data.R")) source(file.path("R", f))
args <- commandArgs(trailingOnly = TRUE)
bv_dir <- if (length(args) >= 1) args[1] else "data/babyview_v6"
child_n <- if (length(args) >= 2) strsplit(args[2], ",")[[1]] else c("n_s50", "n_s80")
N_CHILDREN <- 3; N_SAMPLE <- c("off-form" = 50, "on-form, parent: yes" = 20, "on-form, parent: no" = 20)
MIN_TOKENS <- 2000; FROM <- 12
set.seed(20261211)

lexm <- prep_lexicon(read.csv("data/lexicon.csv"), read.csv("data/on_form_delta.csv"))
merges <- read_merges()
if (!is.null(merges)) lexm <- merge_lexicon(lexm, merges)
bv <- load_babyview(bv_dir, lexm, read.csv("data/childes_form_stem.csv", na.strings = NULL),
                    read.csv("data-raw/cdi_item_overrides.csv", na.strings = NULL), child_n = child_n, merges = merges)
mt <- read.csv(file.path(bv_dir, "month_totals.csv"))
d <- admin_pair_table(bv, lexm, data.frame(child_id = mt$child_id, age_month = mt$age_month,
                                           n_tokens = mt$n_other_lexicon), half_window = 0, since = FROM)
fl <- read.csv(file.path(bv_dir, "child_flags.csv"))
single <- fl$child_id[!(fl$multi_child_home %in% c(TRUE, 1, "True", "TRUE", "true"))]
d <- d[d$child %in% single, ]
d <- d[d$age == stats::ave(d$age, d$child, FUN = max), ]                 # each child's last CDI
tok <- tapply(d$K, d$child, sum); sc <- tapply(d$score, d$child, max)
ok <- names(tok)[tok >= MIN_TOKENS]
ord <- ok[order(sc[ok])]
pick <- c(stats::setNames(rep("low", N_CHILDREN), utils::head(ord, N_CHILDREN)),
          stats::setNames(rep("high", N_CHILDREN), utils::tail(ord, N_CHILDREN)))
stopifnot(length(ok) >= 2 * N_CHILDREN)

lem <- do.call(rbind, lapply(names(pick), function(id) {
  x <- d[d$child == id & d$K %in% 1:2, ]
  do.call(rbind, lapply(names(N_SAMPLE), function(g) {
    y <- x[x$group == g, ]
    y[sample(nrow(y), min(nrow(y), N_SAMPLE[[g]])), c("child", "age", "lemma", "group", "K")]
  }))
}))
lem$score_group <- pick[as.character(lem$child)]

# the export rows behind each sampled lemma, so the tokens can be found
raw <- read.csv(file.path(bv_dir, "child_lemma_counts.csv"))
raw$n_accepted <- rowSums(raw[child_n])
raw <- raw[raw$n_accepted > 0, ]
raw$merged <- if (is.null(merges)) raw$lemma else merged_lemma(raw$lemma, merges)
out <- merge(lem, raw[c("child_id", "age_month", "lemma", "merged", "n_accepted")],
             by.x = c("child", "lemma"), by.y = c("child_id", "merged"), suffixes = c("", "_export"))
out <- out[out$age_month >= FROM & out$age_month <= out$age, ]
out <- data.frame(child_id = out$child, score_group = out$score_group, lemma_group = out$group, lemma = out$lemma,
                  export_lemma = out$lemma_export, age_month = out$age_month, n_accepted = out$n_accepted,
                  lemma_tokens = out$K, last_cdi_month = out$age)
stopifnot(sum(out$n_accepted) == sum(lem$K))
write.csv(out[order(out$score_group, out$child_id, out$lemma_group, out$lemma), ], file.path(bv_dir, "handcheck_sample.csv"), row.names = FALSE)

cat("children:", length(pick), " lemmas:", nrow(lem), " tokens:", sum(lem$K), " rows written:", nrow(out), "\n")
print(stats::aggregate(cbind(lemmas = 1, tokens = K) ~ group + score_group, lem, sum), row.names = FALSE)
cat("mean ticked, low and high group:", round(mean(sc[names(pick)[pick == "low"]])), round(mean(sc[names(pick)[pick == "high"]])), "\n")
