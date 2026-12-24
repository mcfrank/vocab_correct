#!/bin/bash
# The test of 2026-12-24 (docs/DECISIONS.md): can bursts of repeats, which the model does not
# have, produce the low learnable fraction? Simulated data as in tb26_rec (every lemma
# learnable) but with tokens in episodes, and b and r0 set so that the counts look like the
# children's (scripts/41_burst_size.R): 2 real and 1.2 false tokens per episode, b 0.5,
# r0 -1.625. Two seeds. First the no-fraction model (what do bursts do to the table?), then
# the learnable-fraction model started from its draws with l0 6, l1 0.1, as the real-data
# run tb26_learn_init was. Read: l0, l1 and both tables against the simulations' truth.
#   bash sherlock/submit_tb28.sh
# Run on a Sherlock login node from the tb28 code copy. 4 cores a job on the lab node; output
# in $SCRATCH/vocab-correct/tb28_burst{,_learn}. The second pair waits for the first.
set -euo pipefail
S="$SCRATCH/vocab-correct"
FROM="$S/tb25_v6_single_fade_s1"
logs="$S/logs"; mkdir -p "$logs"
L="$logs/%x_%j.out"
test -f "$FROM/real_summary.rds"
test -x stan/vocab_lemma_conv
test -f data/babyview_v6/kids_single.txt
test ! -e "$S/tb28_burst"
export LEMMA_DATA=data/babyview_v6 LEMMA_KIDS=data/babyview_v6/kids_single.txt
export LEMMA_MERGES=data-raw/lemma_merges.csv LEMMA_CHILD_N=n_s50,n_s80
export LEMMA_MODEL=vocab_lemma_conv LEMMA_FADE=1 LEMMA_FIX_S=1
export LEMMA_THIN_FROM=100 LEMMA_FIX_F=0 LEMMA_TREEDEPTH=8      # as submit_tb26.sh
export LEMMA_WARMUP="${LEMMA_WARMUP:-500}" LEMMA_SAMPLING="${LEMMA_SAMPLING:-500}"
export LEMMA_SIM_FROM="$FROM/real_summary.rds"
export LEMMA_SIM_BURST=2,1.2 LEMMA_SIM_B=0.5 LEMMA_SIM_R0=-1.625
for s in 1 2; do
  a=$(LEMMA_RUN=tb28_burst sbatch --parsable -J "tb28_b$s" -o "$L" -e "$L" --export=ALL \
    sherlock/fit_lemma.slurm sim "$s")
  b=$(LEMMA_RUN=tb28_burst_learn LEMMA_LEARN=1 LEMMA_INIT_FROM="$S/tb28_burst/sim0${s}_csv" LEMMA_INIT_L=6,0.1 \
    sbatch --parsable -J "tb28_bl$s" -o "$L" -e "$L" --export=ALL --dependency="afterok:$a" \
    sherlock/fit_lemma.slurm sim "$s")
  echo "seed $s: no fraction $a, fraction $b (after it)"
done
