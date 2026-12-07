#!/bin/bash
# Fit the word-level model on Sherlock.
#   L=$SCRATCH/vocab-correct/logs/%x_%j.out; mkdir -p $SCRATCH/vocab-correct/logs
#   LEMMA_RUN=<run> sbatch -o $L -e $L --export=ALL sherlock/fit_lemma.slurm sim <seed>
#   LEMMA_RUN=<run> sbatch -o $L -e $L --export=ALL sherlock/fit_lemma.slurm real
# One core per chain (the model is single-threaded), so several fits share the lab node.
# Output goes to $SCRATCH/vocab-correct/<run>, where <run> is LEMMA_RUN (default "run").
# The first job compiles the model; let it get past that before submitting others.
#SBATCH --job-name=vocab_lemma
#SBATCH --partition=mcfrank
#SBATCH --time=6-00:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --ntasks=1

set -euo pipefail
module load R
export LEMMA_OUT="$SCRATCH/vocab-correct/${LEMMA_RUN:-run}"
export LEMMA_CHAINS="${LEMMA_CHAINS:-$SLURM_CPUS_PER_TASK}"
mkdir -p "$LEMMA_OUT"
cd "${SLURM_SUBMIT_DIR:-$HOME/vocab-correct}"   # the code copy sbatch was called from
echo "host $(hostname)  job $SLURM_JOB_ID  cpus $SLURM_CPUS_PER_TASK  chains $LEMMA_CHAINS"
cat PROVENANCE 2>/dev/null || true
Rscript scripts/10_fit_lemma.R "$@"
