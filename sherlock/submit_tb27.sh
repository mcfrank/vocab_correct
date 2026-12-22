#!/bin/bash
# The test of 2026-12-22 (docs/DECISIONS.md): is the low learnable fraction the data or the
# model? The learnable-fraction model fitted to the tb26_rec simulations, in which every
# lemma is learnable, started as the real-data run tb26_learn_init was: each chain from a
# draw of the no-fraction fit of the same data, with the fraction near 1 (l0 6, l1 0.1).
# There the chains left for l0 about -1.3. If they do the same here, the model makes a
# low fraction out of any data of this shape; if they stay, the real data ask for it.
#   bash sherlock/submit_tb27.sh
# Run on a Sherlock login node from the tb26 code copy (same code and settings as
# submit_tb26.sh). 4 cores a job on the lab node; output in $SCRATCH/vocab-correct/tb27_rec_learn.
set -euo pipefail
S="$SCRATCH/vocab-correct"
FROM="$S/tb25_v6_single_fade_s1"
logs="$S/logs"; mkdir -p "$logs"
L="$logs/%x_%j.out"
test -f "$FROM/real_summary.rds"
test -x stan/vocab_lemma_conv
test -f data/babyview_v6/kids_single.txt
for s in 1 2; do test "$(ls "$S/tb26_rec/sim0${s}_csv"/*.csv | wc -l)" -ge 4; done
export LEMMA_DATA=data/babyview_v6 LEMMA_KIDS=data/babyview_v6/kids_single.txt
export LEMMA_MERGES=data-raw/lemma_merges.csv LEMMA_CHILD_N=n_s50,n_s80
export LEMMA_MODEL=vocab_lemma_conv LEMMA_FADE=1 LEMMA_FIX_S=1
export LEMMA_THIN_FROM=100 LEMMA_FIX_F=0 LEMMA_TREEDEPTH=8      # as submit_tb26.sh
export LEMMA_WARMUP="${LEMMA_WARMUP:-500}" LEMMA_SAMPLING="${LEMMA_SAMPLING:-500}"
sub() { sbatch --parsable -J "$1" -o "$L" -e "$L" --export=ALL sherlock/fit_lemma.slurm "${@:2}"; }
for s in 1 2; do
  LEMMA_RUN=tb27_rec_learn LEMMA_SIM_FROM="$FROM/real_summary.rds" LEMMA_LEARN=1 \
    LEMMA_INIT_FROM="$S/tb26_rec/sim0${s}_csv" LEMMA_INIT_L=6,0.1 sub "tb27_rl$s" sim "$s"
done
