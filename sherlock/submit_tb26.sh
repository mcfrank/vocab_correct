#!/bin/bash
# The batch of 2026-12-21 (docs/DECISIONS.md): three questions about the fading-miss fit
# with s_off fixed (tb25_v6_single_fade_s1), each a fit of the same model.
#   bash sherlock/submit_tb26.sh
# Run on a Sherlock login node from a code copy that has data/babyview_v6 and the compiled
# stan/vocab_lemma_conv. 4 cores a job on the lab node; output in $SCRATCH/vocab-correct/<run>.
#   tb26_rec         simulated at that fit's medians (11 children, every lemma): does the fit
#                    return the table it was simulated with? Seeds 1 and 2.
#   tb26_echo        the same, and the child also says lemmas known or not (0.02 tokens per
#                    adult token after the infant months), which the model has no place for.
#   tb26_learn_init  real data with the learnable fraction, chains started from draws of that
#                    fit's better mode (its chains 2 to 4) with the fraction near 1.
set -euo pipefail
S="$SCRATCH/vocab-correct"
FROM="$S/tb25_v6_single_fade_s1"
logs="$S/logs"; mkdir -p "$logs"
L="$logs/%x_%j.out"
test -f "$FROM/real_summary.rds"
test "$(ls "$FROM"/real_csv/*.csv | wc -l)" -ge 4
test -x stan/vocab_lemma_conv
test -f data/babyview_v6/kids_single.txt
export LEMMA_DATA=data/babyview_v6 LEMMA_KIDS=data/babyview_v6/kids_single.txt
export LEMMA_MERGES=data-raw/lemma_merges.csv LEMMA_CHILD_N=n_s50,n_s80
export LEMMA_MODEL=vocab_lemma_conv LEMMA_FADE=1 LEMMA_FIX_S=1
export LEMMA_THIN_FROM=100 LEMMA_FIX_F=0 LEMMA_TREEDEPTH=8      # as that fit (submit_tb25.sh)
export LEMMA_WARMUP="${LEMMA_WARMUP:-500}" LEMMA_SAMPLING="${LEMMA_SAMPLING:-500}"
sub() { sbatch --parsable -J "$1" -o "$L" -e "$L" --export=ALL sherlock/fit_lemma.slurm "${@:2}"; }
for s in 1 2; do
  LEMMA_RUN=tb26_rec LEMMA_SIM_FROM="$FROM/real_summary.rds" sub "tb26_rec$s" sim "$s"
  LEMMA_RUN=tb26_echo LEMMA_SIM_FROM="$FROM/real_summary.rds" LEMMA_SIM_ECHO=0.02 \
    sub "tb26_echo$s" sim "$s"
done
LEMMA_RUN=tb26_learn_init LEMMA_LEARN=1 LEMMA_INIT_FROM="$FROM/real_csv" \
  LEMMA_INIT_CHAINS=2,3,4 LEMMA_INIT_L=6,0.1 sub tb26_learn real
