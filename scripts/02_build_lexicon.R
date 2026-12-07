# Build the bounded lexicon and the CDI-item-to-lemma map.
#
# Inputs:  data/childes_lemma_counts.csv, data/childes_form_stem.csv (01_pull_childes.R)
#          data-raw/cdi_item_overrides.csv (hand map for multi-word items)
#          Wordbank English (American) Words & Sentences item list (wordbankr)
# Outputs: data/cdi_ws_items.csv   the 680 word items
#          data/cdi_item_lemma.csv item -> lemma (long; NA = no lemma in the lexicon)
#          data/lexicon.csv        one row per lemma, with `on_form` and `n_items`
#
# Run from the project root: Rscript scripts/02_build_lexicon.R

source("R/lexicon.R")

# A lemma must be heard in at least this many CHILDES corpora. This removes transcriber
# typos, one-family words and anonymisation codes, and it bounds the lexicon.
MIN_CORPORA <- 3

counts <- read.csv("data/childes_lemma_counts.csv", na.strings = NULL)
forms <- read.csv("data/childes_form_stem.csv", na.strings = NULL)
overrides <- read.csv("data-raw/cdi_item_overrides.csv", na.strings = NULL)

if (!file.exists("data/cdi_ws_items.csv")) {
  it <- wordbankr::get_item_data("English (American)", "WS")
  write.csv(it[it$item_kind == "word", ], "data/cdi_ws_items.csv", row.names = FALSE)
}
items <- read.csv("data/cdi_ws_items.csv")

lex <- build_lexicon(counts, min_corpora = MIN_CORPORA)
map <- map_items(items, lex$lemma, dominant_stem(forms), overrides)
map <- merge(map, items[c("item_id", "category", "lexical_category")], by = "item_id")

n_items <- table(map$lemma)
lex$on_form <- lex$lemma %in% names(n_items)
lex$n_items <- as.integer(n_items[lex$lemma])
lex$n_items[is.na(lex$n_items)] <- 0L

write.csv(map[order(map$item_id), ], "data/cdi_item_lemma.csv", row.names = FALSE)
write.csv(lex, "data/lexicon.csv", row.names = FALSE)

unmapped <- unique(map$item_definition[is.na(map$lemma)])
cat(sprintf("Lexicon: %d lemmas, %d proper (excluded off-form), %d on-form\n",
            nrow(lex), sum(lex$proper), sum(lex$on_form)))
cat(sprintf("Items: %d, of which %d have no lemma: %s\n", nrow(items), length(unmapped),
            paste(unmapped, collapse = " | ")))
off <- lex[!lex$proper & !lex$on_form, ]
for (k in c(1, 2, 5, 10, 20)) {
  cat(sprintf("off-form non-proper lemmas with >= %2d input tokens: %d\n", k,
              sum(off$n_input >= k)))
}
