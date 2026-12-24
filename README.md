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

*As of 2026-12-24. `docs/DECISIONS.md` is the full record, newest entries last.*

- **The table**: `results/vocab_table.csv`, by raw Words & Sentences score: the on-form
  lemmas ticked, the off-form lemmas a parent would tick if asked, and their total, with
  the production total (words the child says, reported or not) beside it. It stops at 560
  lemmas ticked (raw score 590), above which there are 3 CDIs. **Provisional**: not yet
  reviewed by a human, and the checks below do not reach rare words.
  `figs/admin_lollipops_report.png` draws it against each child's CDIs and transcripts.
- **Model**: `stan/vocab_lemma_conv.stan` (documented in `docs/model.qmd`), fitted by MCMC
  on Sherlock to the 11 single-child homes of the BabyView export (`data/babyview_v6/`,
  git-ignored), with CDI misses that fade with time since a word was learned and one
  shared scale for checklist and off-form words (run `tb25_v6_single_fade_s1`). Earlier
  models and runs are superseded and kept for reference.
- **Which total**: parent report is the primary scale. On it, two different models of CDI
  misses agree within 4% at every score; on the production scale they differ by 9-46%.
- **Checks so far**:
  - Wordbank ceiling test (`scripts/32`): an ability read off a nearly full checklist
    predicts held-out harder words within a few percent.
  - Off-form difficulties against parent report: the TEDS age-3 checklist (`scripts/34`)
    and the CDI-IIIR norming sample (`scripts/37`, `38`) agree with the fit within about
    half a logit over the words they cover, which are mostly frequent ones.
  - Hand-coded rare tokens (`scripts/35`): the fit credits children with fewer real
    tokens than coders do, most at low scores.
- **Open**:
  - The posterior has two modes; they differ in the spread of the false tokens, and the
    infant months alone sit between them (`scripts/39`).
  - Batch `tb26` (2026-12-22): the fit recovers its own table from simulated data (within
    about 10%, inside its band). If children also say words they do not know, the table
    comes out far too low below about 400 lemmas known, with no warning. A model in which
    some rare words cannot yet be learned settles on a low learnable share from any start
    and halves the top of the table.
  - Batch `tb27` (2026-12-24): on simulated data where every word is learnable that model
    keeps the share high, so the low share comes from the real data. Whether that
    means unlearnable words is not settled.
  - Children say rare words in bursts, which the model does not have: its own simulations
    have too few repeats, by a wide margin (`scripts/41`). Batch `tb28` (running) asks what
    that does to the table and to the learnable share.
  - Rare words (beyond frequency rank 2,000 off the form) are untested by any parent
    report. Planned: a one-time survey of rare words with current BabyView families.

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
| `R/child_panels.R` | one child at a time: what the data say about each lemma and what the model concludes; expected ticks |
| `R/richness.R` | model-free counts of lemmas a child says, from the child's own tokens |
| `R/estimand.R` | what a child knows beyond a checklist, as an expectation over abilities |
| `R/rasch.R` | Rasch difficulties and links between checklists, for the parent-report checks |
| `R/predictors.R` | predictors of off-form difficulty (not in the current fit) |
| `stan/vocab_lemma_conv.stan` | **the current model** (both token spreads summed out exactly; fading misses; documented in its header and `docs/model.qmd`) |
| `stan/vocab_lemma.stan`, `stan/vocab_lemma_pois.stan`, `stan/vocab_lemma_exact.stan`, `stan/vocab_lemma_miss.stan` | earlier versions of the word-level model, kept for reference |
| `stan/vocab_rates.stan`, `stan/vocab_changepoint.stan` | v2 and v1, superseded, kept for reference |
| `scripts/01`–`05` | lexicon, item difficulties, v1 recovery |
| `scripts/06`–`09` | first real fits (v1, v2) and the model-free first look |
| `scripts/10_fit_lemma.R`, `sherlock/fit_lemma.slurm` | fit v3 by MCMC on Sherlock |
| `scripts/11_lemma_results.R` | summarise the fits brought back to `fits/lemma/` (or another directory) |
| `scripts/12_toy_count_likelihood.R` | toy check of the count formula against the exact distribution |
| `scripts/13_speechome_path.R` | one hand-checked child (Speechome word births) against the table |
| `scripts/14_infant_false_scatter.R` | model-free scatter of false tokens in the infant months |
| `scripts/15`, `16`, `19` | per-child panels, posteriors and vocabulary curves (real children: figures stay local) |
| `scripts/17_model_figures.R` | schematic figures for `docs/model.qmd` |
| `scripts/18_holdout_months.R` | does the fit predict months it did not use? |
| `scripts/20`, `24`, `26` | model-free score-to-total tables (rate mixing, richness) and their comparison with the model |
| `scripts/21`, `25`, `35` | checklist against transcripts; the hand-check sample; the fit against the coders |
| `scripts/22`, `23`, `28` | outside checks from CHILDES and published estimates |
| `scripts/27_admin_lollipops.R` | one stalk per CDI: checklist, transcripts and model, on the parent-report scale |
| `scripts/29`, `30` | how homes differ in their words, and whether word rates are stable or bursts |
| `scripts/31_levante_difficulty.R` | off-form difficulties: spread against ability; LEVANTE items |
| `scripts/32_ceiling_test.R` | artificial ceiling test on Wordbank |
| `scripts/33_table_scales.R` | **writes the table** (`results/vocab_table.csv`); production, mixed and report totals |
| `scripts/34_teds_threes.R` | off-form difficulties against the TEDS age-3 checklist |
| `scripts/36`–`38` | CDI-III / CDI-IIIR: what the lists cover, and the norming sample against the fit (word lists are read from a web-cdi checkout and not copied here) |
| `scripts/39_infant_false_tokens.R` | the false tokens' spread from the infant months alone |
| `scripts/41_burst_size.R` | the fit's simulated counts against the children's; the size of bursts that matches them |
| `sherlock/submit_tb26.sh`–`submit_tb28.sh` | the current batches of fits on Sherlock |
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
# the word-level model, on Sherlock (see sherlock/submit_lemma.sh), then locally on the summaries:
Rscript scripts/11_lemma_results.R
# the table and its figure, from two fit summaries (the first is the table's):
Rscript scripts/33_table_scales.R data/babyview_v6 "fits/lemma_tb25_s1/real_summary.rds=Fading misses (tb25_s1)" "fits/lemma_tb21_base3/real_summary.rds=Constant misses (tb21_base3)"
Rscript scripts/27_admin_lollipops.R data/babyview_v6 figs/admin_lollipops_report.png "fits/lemma_tb25_s1/real_summary.rds=Fading misses (tb25_s1)" "fits/lemma_tb21_base3/real_summary.rds=Constant misses (tb21_base3)"
Rscript -e 'testthat::test_dir("tests/testthat")'
```

Needs R with `cmdstanr`, `redivis`, `wordbankr` and `testthat`, and CmdStan.

## Data rules

BabyView transcripts are restricted. Only aggregate counts leave the cluster, and nothing
derived from BabyView is committed here (`data/babyview*/` are git-ignored).
