# Attach Wordbank item difficulties to on-form lemmas and mark which are on the WG form.
#
# Difficulties (delta_j) come from the accelerating accumulator fit (M3) to the English
# (Thal) longitudinal sample: Frank (2026), fits archived at
# https://redivis.com/datasets/datapages.acceleration:a1c7 . Point ACCEL_SUMMARIES at a
# local copy of `fits/bayes_long/summaries/`.
#
# A lemma shared by several items gets the smallest (easiest) item difficulty, because
# the lemma is produced as soon as any of its items is.
#
# Output: data/on_form_delta.csv  lemma, delta, on_wg
# Run from the project root: Rscript scripts/03_item_difficulty.R

summaries <- Sys.getenv("ACCEL_SUMMARIES",
                        "~/Projects/acceleration/fits/bayes_long/summaries")
psi <- read.csv(file.path(summaries, "thal_a3_m3_psi.csv"))
items <- read.csv("data/cdi_ws_items.csv")
map <- read.csv("data/cdi_item_lemma.csv")

# Fit keys are "ul:<uni_lemma>" or, where an item has none, "id:<item_definition>".
key <- sub("^(ul|id):", "", psi$item)
is_ul <- grepl("^ul:", psi$item)
items$delta <- NA_real_
m_ul <- match(items$uni_lemma, key[is_ul])
items$delta <- psi$delta_j[is_ul][m_ul]
m_id <- match(items$item_definition, key[!is_ul])
items$delta[is.na(items$delta)] <- psi$delta_j[!is_ul][m_id][is.na(items$delta)]
cat(sprintf("%d of %d items matched to a difficulty\n", sum(!is.na(items$delta)), nrow(items)))

if (!file.exists("data/cdi_wg_items.csv")) {
  wg <- wordbankr::get_item_data("English (American)", "WG")
  write.csv(wg[wg$item_kind == "word", ], "data/cdi_wg_items.csv", row.names = FALSE)
}
wg <- read.csv("data/cdi_wg_items.csv")
items$on_wg <- items$item_definition %in% wg$item_definition |
  (!is.na(items$uni_lemma) & items$uni_lemma %in% wg$uni_lemma)

map <- merge(map[!is.na(map$lemma), c("item_id", "lemma")],
             items[c("item_id", "delta", "on_wg")], by = "item_id")
out <- merge(
  stats::aggregate(delta ~ lemma, map, min, na.action = stats::na.pass),
  stats::aggregate(on_wg ~ lemma, map, any), by = "lemma")
cat(sprintf("%d on-form lemmas; %d without a difficulty; %d on WG\n", nrow(out),
            sum(is.na(out$delta)), sum(out$on_wg)))
write.csv(out, "data/on_form_delta.csv", row.names = FALSE)
