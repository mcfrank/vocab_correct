# vocab_correct

*README drafted with Claude Fable 5.2; not yet reviewed by a human.*

Estimating children's total productive vocabulary from a CDI score. A raw CDI score
undercounts, because the form lists only some of the words children say. The goal is a
table from raw Words & Sentences score to expected total vocabulary, calibrated on
children who have both CDIs and transcribed speech (BabyView), using the accelerating
accumulator model of vocabulary growth.

Start with `docs/HANDOFF_vocab_estimator.md` (background) and `docs/DECISIONS.md`
(what the code assumes and what still needs a human decision).

## Status

- Lexicon and form-item mapping: built from public data.
- Model: three versions so far. v1 (`vocab_changepoint.stan`) did not describe the real
  data; v2 (`vocab_rates.stan`, rates per adult token) fits by optimisation but its
  answer depends on how word-level false rates are handled. v3 (`vocab_lemma.stan`) adds
  word-level effects and is fitted by MCMC on Sherlock.
- BabyView export: 23 children in `data/babyview/`; rebuilt 2026-11-30 from the November
  webCDI export with no word minimum, 30 children in `data/babyview_v2/` (both
  git-ignored). `data/babyview_v3/` adds the 4 children with no birth date on file,
  using birth dates estimated from their CDIs (a stopgap; see `docs/DECISIONS.md`): 34
  children. The 30-child fit (`v3b`) was cancelled in favour of a 34-child one (`v3c`).
- v3 fits: the real-data fits (23 children, run `v3a`, `results/lemma_table.csv`; 34
  children, run `v3c`, `results/lemma_table_v3c.csv`) and four simulated fits finished by
  2026-12-01. **The simulated fits show the model does not recover a known table: it is
  too flat, about 3 times too high at 50 on-form lemmas and 17% too low at 630
  (`results/recovery_lemma.csv`, `docs/DECISIONS.md`). Do not use either table.** The
  tables are also in on-form lemma counts, not raw CDI scores.
  Giving the model the true adult word probabilities (run `v3d`,
  `results/recovery_lemma_v3d.csv`) removes about half of the error at low scores and
  none at high scores, so that is not the whole cause.
  A small test bed (`LEMMA_N_OFF`, `LEMMA_SIM_ALPHA`; "Test bed" in `docs/DECISIONS.md`)
  is being used to find the rest; the count formula for pairs with tokens is the
  current suspect.
- `docs/MODEL.md` describes the model step by step.
- A model-free first look (`scripts/07_first_look.R`, figures in `figs/`) gives a rough
  estimate in the meantime.

## Layout

| Path | What |
|---|---|
| `R/lexicon.R` | build the lexicon; map CDI items to lemmas |
| `R/simulate.R` | generative simulator; expected-vocabulary curve |
| `R/model_data.R` | tidy paired data to Stan data |
| `R/recover.R` | one simulate-and-fit replicate |
| `R/babyview_data.R` | read the BabyView export; rate-mixing estimate |
| `R/fit_lemma.R` | data, initial values and summaries for the word-level model |
| `R/counts.R` | the count distribution of `vocab_lemma_conv.stan` in R, as a tested reference |
| `stan/vocab_lemma.stan` | **the current model** (v3; documented in its header) |
| `stan/vocab_lemma_pois.stan`, `stan/vocab_lemma_exact.stan`, `stan/vocab_lemma_conv.stan` | v3 with other count distributions, under test (`docs/DECISIONS.md`, "Test bed"): plain Poisson; one taste parameter per pair; both spreads summed out exactly |
| `stan/vocab_rates.stan`, `stan/vocab_changepoint.stan` | v2 and v1, superseded, kept for reference |
| `scripts/01`–`05` | lexicon, item difficulties, v1 recovery |
| `scripts/06`–`09` | first real fits (v1, v2) and the model-free first look |
| `scripts/10_fit_lemma.R`, `sherlock/fit_lemma.slurm` | fit v3 by MCMC on Sherlock |
| `scripts/11_lemma_results.R` | summarise the fits brought back to `fits/lemma/` (or another directory) |
| `scripts/12_toy_count_likelihood.R` | toy check of the count formula against the exact distribution |
| `scripts/13_speechome_path.R` | one hand-checked child (Speechome word births) against the table |
| `scripts/14_infant_false_scatter.R` | model-free scatter of false tokens in the infant months |
| `scripts/bv_cdi_items.R` | local; webCDI export to a long item file (no demographics) |
| `scripts/bv_build_tokens.py` | runs on ccn2; token table and pseudonymised CDI items |
| `scripts/export_babyview_counts.py` | runs on ccn2; writes aggregate lemma counts |
| `data/` | derived public data (CHILDES counts, lexicon, item map) |
| `data-raw/` | hand-written inputs |
| `tests/testthat/` | unit tests |
| `vocab_correct.Rmd` | the 2015 attempt, kept for reference |

## Running

From the project root:

```
Rscript scripts/01_pull_childes.R      # needs a free Redivis account
Rscript scripts/02_build_lexicon.R
Rscript scripts/03_item_difficulty.R   # needs the acceleration fit summaries (ACCEL_SUMMARIES)
Rscript scripts/04_simulate_recover.R  # v1; needs the BabyView aggregate export in data/babyview
Rscript scripts/05_recovery_study.R
# v3, on Sherlock (see sherlock/submit_lemma.sh), then locally on the summaries:
Rscript scripts/11_lemma_results.R
Rscript -e 'testthat::test_dir("tests/testthat")'
```

Needs R with `cmdstanr`, `redivis`, `wordbankr` and `testthat`, and CmdStan.

## Data rules

BabyView transcripts are restricted. Only aggregate counts leave the cluster, and nothing
derived from BabyView is committed here (`data/babyview*/` are git-ignored).
