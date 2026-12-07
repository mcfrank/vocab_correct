#!/bin/bash
# Submit the word-level fits. Run on a Sherlock login node, from the code copy to use
# (~/vocab-correct, or a separate copy per run so that running jobs' code is not changed):
#   bash sherlock/submit_lemma.sh <run> [seed ...]
# Compiles the model once, then (after that succeeds) starts the real-data fit and one
# recovery fit per seed, 4 cores each on the lab node. Output: $SCRATCH/vocab-correct/<run>.
# LEMMA_WARMUP and LEMMA_SAMPLING (default 500 each) are passed through, as are LEMMA_DATA
# (the export directory, default data/babyview) and LEMMA_TRUE_PA (see
# scripts/10_fit_lemma.R), LEMMA_N_OFF and LEMMA_SIM_ALPHA (the test bed).
# LEMMA_NO_REAL=1 skips the real-data fit. LEMMA_COMPILE_JOB=<job id> waits for that
# compile job instead of starting another (for several runs from one code copy).
set -euo pipefail
run=$1; shift
logs="$SCRATCH/vocab-correct/logs"; mkdir -p "$logs"
L="$logs/%x_%j.out"
export LEMMA_RUN="$run" LEMMA_WARMUP="${LEMMA_WARMUP:-500}" LEMMA_SAMPLING="${LEMMA_SAMPLING:-500}"
if [ -n "${LEMMA_COMPILE_JOB:-}" ]; then
  c=$LEMMA_COMPILE_JOB
else
  c=$(sbatch --parsable -p mcfrank -c 2 --mem=8G -t 00:30:00 -J lemma_compile -o "$L" -e "$L" \
    --wrap 'module load R; Rscript -e "cmdstanr::cmdstan_model(\"stan/vocab_lemma.stan\", stanc_options = list(\"O1\"))"')
fi
echo "compile $c"
if [ "${LEMMA_NO_REAL:-0}" != 1 ]; then
  sbatch --dependency=afterok:"$c" -J lemma_real -o "$L" -e "$L" --export=ALL sherlock/fit_lemma.slurm real
fi
for s in "$@"; do
  sbatch --dependency=afterok:"$c" -J "lemma_sim$s" -o "$L" -e "$L" --export=ALL sherlock/fit_lemma.slurm sim "$s"
done
