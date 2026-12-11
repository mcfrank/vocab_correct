#!/bin/bash
# vocab-correct rebuild 5, 2026-12-11: the v4 token table (unchanged) exported again with
# --joins, so that checklist items the transcripts write as two words ("uh oh", "ice
# cream") count as one token of their lemma. Reads the protected table; only v6/export
# leaves the cluster. cdi_items.csv is copied from v4 (same children, same answers).
cd /data2/mcfrank/vocab_correct/v6
python3 export_babyview_counts.py ../v4/tokens.csv --out export \
  --lexicon ../v4/lexicon.csv --forms ../v4/childes_form_stem.csv \
  --child child_id --age-days age_days --speaker speaker --target-child-value KCHI \
  --adult-values FEM,MAL --word spacy_token_text --lemma spacy_token_lemma \
  --score kchi_score --joins token_joins.csv > export.log 2>&1
rc=$?
cp ../v4/export/cdi_items.csv export/ 2>/dev/null
echo "export rc=$rc" > DONE
