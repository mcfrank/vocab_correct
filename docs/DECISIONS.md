# Modelling decisions

*Drafted with Claude Fable 5.2; not yet reviewed by a human. Each item is a choice the
code makes that Mike has not explicitly signed off on unless marked "(Mike)".*

## Estimand

- **Total vocabulary = raw CDI score + off-form lemmas known**, where off-form lemmas are
  counted within a fixed lexicon. The deliverable is a table from raw Words & Sentences
  score to expected total. (Mike: bounded lexicon, no proper names, table first.)
- **Lexicon** (`data/lexicon.csv`): lemmas in North American English CHILDES (childes-db
  v1.4, target children under 48 months), spoken by someone other than the target child in
  **at least 3 corpora**. That leaves 5,737 non-proper lemmas, of which 657 are on the
  form and 5,080 are off it. The corpus filter is what bounds the lexicon; without it there
  are 13,800 lemmas, many of them transcriber typos.
- **Unit = lemma string, collapsed over part of speech.** "Drink" the noun and "drink" the
  verb are one lemma, although the CDI lists them separately. Reason: transcripts will be
  matched on lemma, and part-of-speech tags on automatic transcripts of child speech are
  not reliable. Consequence: 28 lemmas are shared by two or more form items, and
  inflected-form items ("is", "are", "was") all map to one lemma ("be").
- **Proper names** are lemmas that childes-db tags as proper nouns more often than
  anything else. This also removes days of the week and joined expressions CHILDES
  transcribes as one word ("thankyou", "byebye"). Lemmas mapped from a form item stay
  in regardless.
- **Family variants**: "mommy\*", "daddy\*", "grandma\*", "grandpa\*" each cover their
  common variants (mom, mama, mother ...), listed in `data-raw/cdi_item_overrides.csv`.
- **Not decided**: whether baby-talk variants (doggie, horsie) and fillers (mhm, uhhuh,
  oh) should count as words. They are in the lexicon now, as separate off-form lemmas.
- 13 form items have no lemma (multi-word routines such as "so big!", and the three
  name items). They count in the raw score but play no part in the transcript model.

## Model (`stan/vocab_changepoint.stan`)

- **Knowledge.** Each child-lemma pair has an onset time. P(onset by age t) =
  logistic((theta_i(t) - delta_w) / s_w), theta_i(t) = xi_i + kappa_i log(t / 18): the
  accelerating accumulator. Once known, always known.
- **On-form lemmas**: delta fixed at the Wordbank fit (Thal sample, model M3), s = 1.
  A lemma with several items takes the easiest item's difficulty. Three lemmas with no
  fitted difficulty get the on-form median.
- **Off-form lemmas**: delta = class intercept + beta_off x (log-frequency deficit), with
  a scale s_off. There are no word-level random effects: s_off absorbs word-to-word and
  child-by-word variation, which is all the table's expected value needs. Cost: the
  model's own uncertainty will be too narrow, so intervals should come from resampling
  children, not from the posterior alone.
- **CDI answers** equal "onset has passed", with a false-alarm rate and a miss rate that
  are estimated (so the estimand is the error-corrected checklist, not the raw one).
- **Transcript evidence is binary**: was the lemma ever among the child-labelled tokens.
  Counts and timing within the window are not used. This is robust to burstiness but
  throws information away.
- **Child-labelled tokens are a three-way mixture**: leaked adult speech, invented words,
  and real child speech.
  - Leak share by age: the pilot's estimate enters as a prior (logit-linear in age).
  - Leaked tokens follow that child's own adult word distribution, shrunk toward the
    pooled adult distribution (gamma-Poisson). Without shrinkage, leaked rare words were
    mistaken for child vocabulary and the off-form count was biased up by 10-100%.
  - Invented tokens follow p^eta over the lexicon, eta estimated. Fixing eta = 1 when
    the truth was 0.8 inflated the off-form count up to fourfold at low scores.
  - Real tokens are spread over known lemmas in proportion to p^b times a class factor
    times a child-by-lemma gamma factor (some children love some words).
- **Months used**: from 17 months to one month after the child's last CDI. Before 17
  months the pilot found transcribed words to be at chance against the audio; beyond the
  last CDI the child's ability is an extrapolation.
- **Fitting so far is by optimisation** (penalised maximum likelihood, about 15 seconds).
  No MCMC has been run.

## Simulation (`R/simulate.R`)

- Real: BabyView's 23 children, their administration ages and forms, monthly
  child-labelled token counts, adult token totals; the lexicon and on-form difficulties.
- Invented: everything about the children's knowledge and speech. In particular the true
  size of the correction (about 1,100 off-form lemmas at a score of 550) is a guess,
  loosely in line with Mayor & Plunkett.
- The simulator is richer than the model on purpose: word-level off-form residuals,
  normalisation over the lemmas a child actually knows, noisy adult counts.

## Status after the first real data (2026-11-29)

- **The export ran** (`scripts/export_babyview_counts.py` on ccn2): 23 children, 902k
  child-labelled tokens, 95.5% of them lexicon lemmas. Only lexicon lemmas left the
  cluster. Files are in `data/babyview/` (git-ignored).
- **The Stan model's first real fit is not credible** (`scripts/06_fit_babyview.R`).
  Rarer off-form lemmas came out easier, off-form knowledge barely depended on ability,
  and the usage-heterogeneity parameter collapsed toward zero, which lets the model
  assert knowledge with no detection consequences. Do not use `fits/babyview_fit.rds`.
- **Why**: the model's production layer (real tokens spread over known lemmas by CHILDES
  frequency) does not describe the data. What does: child-labelled tokens per *adult token
  of the same lemma around that child*. That rate is about 0.05-0.07 for lemmas the parent
  says the child does not produce and 0.12-0.21 for lemmas the parent says the child
  does, and both are close to flat across adult frequency.
- **First-look estimate** (`scripts/07_first_look.R`, no Stan): mixing those two rates,
  the BabyView children produce about 170 off-form lemmas on average (child-bootstrap 95%
  interval 73-408) against 297 on-form lemmas, a ratio of 0.57 (0.31-1.25). The share of
  off-form lemmas produced rises from about zero for lemmas the adults said fewer than
  10 times to about 0.8 for those said 200 or more times.
- **What that estimate assumes**: the parent's answer is correct; at the same adult
  count, off-form and on-form lemmas have the same false-token rate and the same
  real-token rate; lemmas the adults never said are not produced (a lower bound). It is
  an average over children with very different vocabulary sizes, not a score-to-total
  curve.
- **Pilot 2 finished the same day** (tolerance-principle repo): false child-labelled
  tokens are not a fixed rate per adult token across age, and parent-reported verbs get
  about twice the child-labelled tokens of unreported ones. Both agree with the above.
- **Next**: rebuild the transcript layer around rates per adult token (counts, not
  ever-detected), keep the accumulator for knowledge, and redo the recovery study with
  contamination at the level the real data show.

## Rate-based rebuild (2026-11-29, later the same day)

- **`stan/vocab_rates.stan`** replaces the transcript layer: counts, not ever-detected;
  exposure is the child's own adult count of the lemma; false and real tokens each have a
  rate per adult token with an age trend, a child effect and their own heterogeneity;
  class-specific frequency slopes for off-form difficulty; an "infant null" block (months
  under 12, when every child-labelled token is false). `stan/vocab_changepoint.stan` is
  superseded and kept only for reference.
- **It is not yet a usable estimator.** In simulation (8 data sets,
  `results/recovery_rates.csv` holds the latest variant) the off-form count depends
  heavily on how lemma-specific false rates (the recogniser's favourite words) are handled:
  - estimated freely from all the data: fitted / true = 0.71 at a score of 300, 0.53 at 500;
  - fixed from the infant months alone (the current code): 2.2 at 300, 1.24 at 500.
  The truth is bracketed, but a factor of three apart at mid scores.
- **Real data, same two variants**: off-form lemmas at a score of 300 are 345 or 589 over
  the whole lexicon, 139 or 254 among the 1,000 most frequent off-form lemmas. The
  model-free first look gave about 170 at a mean score of 297.
- **Fitting is by optimisation with thousands of lemma effects**, which is known to
  misallocate variance. The next step is a full Bayesian fit (MCMC, Sherlock) with
  lemma-level effects on both the false rate and difficulty, and a check of how infant
  false rates carry over to later ages using on-form lemmas the parent says no to.
- **Transcripts cannot see knowledge of rare lemmas** (adults say them fewer than about
  10 times per child): a known word then yields almost no child tokens. Report the
  1,000 most frequent off-form lemmas separately from the extrapolated tail.
- **On-form difficulty and frequency** (Thal fit, lemma frequencies): r = -0.70 nouns,
  -0.44 verbs, -0.32 adjectives, -0.49 function words, -0.07 other; -0.12 pooled. An
  earlier note in this project's discussion (0.25 logits per e-fold) was wrong within class.

## Word-level model, full Bayesian fit (2026-11-29, evening)

(Mike: "Let's do the full Bayesian fit.")

- **`stan/vocab_lemma.stan`** is the rate-based model with two word-level effects, both
  with an estimated spread: each off-form lemma's difficulty (`tau_off`) and each lemma's
  false-token rate (`sigma_psi`). `s_off` is now only the child-by-word spread. The
  infant-only shortcut for false rates is gone; infant months stay in the likelihood.
- **Difficulty is per lemma, not per frequency bin**: class intercept + class slope x
  rarity + the lemma's own residual.
- **Fitted by MCMC on Sherlock** (`sherlock/fit_lemma.slurm`, `scripts/10_fit_lemma.R`,
  submitted with `sherlock/submit_lemma.sh`), 4 chains, one core each. Nothing about this
  model runs on a laptop.
- **The Stan code is whole-matrix arithmetic on purpose** (see the model's header). The
  first version looped over lemmas inside `reduce_sum` and took 0.12 s per gradient on 6
  cores; a 90-minute timing job did not finish 60 iterations. The rewrite takes 0.17 s on
  one core and gives the same log density and gradients (checked on simulated data, 252
  gradient evaluations, identical to the 8 digits printed). It changes two things at the
  1e-12 level only: the last onset bin uses log(1 - F + 1e-12) rather than log1m(F).
- **Sampling settings for the first runs** (run `v3a`): 500 warmup + 500 sampling
  iterations per chain, adapt_delta 0.9, tree depth up to 10. Half the usual length,
  chosen for cost. Lengthen if convergence is poor.
- **Cost, measured on run `v3a`** (real data + 4 simulated data sets, 20 chains sharing
  the lab node, jobs 54140589-54140601, started 2026-11-29 21:35-21:39): 0.27 s per
  gradient per chain with the node shared (0.22 for the real data). The first 100
  iterations, before the first metric update, run at full tree depth (about 1,000
  gradients each) and take most of the time: 5.5 h for the real data, 7 h for the
  simulated sets. After that the cost falls to 100-250 gradients per iteration and to
  about 63 (depth 6, step size 0.05-0.06) by the end of warmup. Checked at 8.2 h: the real
  fit was 40-200 iterations into sampling with no divergences there (12-14 per chain in
  warmup); the simulated fits were at iterations 150-215. So a fit takes roughly 10-18 h,
  not the 3 days first feared. Cost scales with the number of
  children, so a 50-child fit as written is about twice that. If that is too slow, the
  options are: fit only the most frequent off-form lemmas and extrapolate the rest from
  the regression, a coarser onset grid for pairs with no tokens, or shorter chains.
- **Watching a run**: warmup draws are saved, so step size and tree depth are columns 3-4
  of `$SCRATCH/vocab-correct/v3a/<tag>_csv/*.csv` on Sherlock.
- **When they finish**: copy `$SCRATCH/vocab-correct/v3a/*_summary.rds` to `fits/lemma/`
  and run `Rscript scripts/11_lemma_results.R`. Scratch is purged after 90 days.
- **Real data, run `v3a`** (23 children, finished 2026-11-30 after 10.9 h; table in
  `results/lemma_table.csv`): off-form lemmas over the whole lexicon (5,080 off-form
  lemmas) are 228 (90% interval 209-247) at 100 on-form lemmas, 533 (497-570) at 300,
  949 (879-1,027) at 500 and 1,419 (1,299-1,547) at 600; among the 1,000 most frequent
  off-form lemmas, 101, 214, 345 and 471. No divergences or tree-depth hits in sampling.
  The table quantities, abilities (`xi`, `kappa`) and word-level parameters mixed well
  (R-hat at most 1.006 for the table). The false-rate intercept `f0` and the child
  false-rate effects `u` mixed slowly (R-hat 1.02-1.04, bulk ESS 120-170): the mean of
  `u` trades off against `f0`. Longer chains or a sum-to-zero `u` would fix it.
  **Not validated until the recovery fits are in.** The intervals are for the expected
  count given the model; they do not include variation between children with the same
  score, or model error.
- **The table is computed inside the model** for each posterior draw: expected off-form
  lemmas at the ability where the expected on-form count is 50 ... 630. Scores are on-form
  *lemma* counts (657 lemmas), not raw CDI item scores (680 items); the conversion is not
  done yet.
- **Priors on the new spreads**: `tau_off` half-normal(0, 1.5), `sigma_psi` half-normal(0, 1).
- **Not in the model**: a word-level effect on the real-token rate (a word said unusually
  often once known). On-form lemmas could identify it; for off-form lemmas it would trade
  off against difficulty. The simulator does not have it either, so the recovery study
  does not test this.
- **Data location**: the aggregate export (pseudonymised children, lemma counts, CDI
  answers) was copied to Sherlock (`~/vocab-correct/data/babyview`) for these fits.

## Rebuild with the November 2026 webCDI export (2026-11-30)

- **What the export holds**: 34 children with a completed English CDI (33 in June) and 181
  administrations (146 in June): 113 Words & Sentences, 68 Words & Gestures. It is not
  the "nearly 50 children" hoped for; 17 of the 51 children with 2026.1 transcripts have
  no CDI in it.
- **Build** (`scripts/bv_cdi_items.R` locally, then `scripts/bv_build_tokens.py` and
  `scripts/export_babyview_counts.py` on ccn2 in `/data2/mcfrank/vocab_correct/v2`; the
  tolerance-principle work directory was not touched). No minimum word count. The 23
  children of the first export keep their pseudonyms and their counts are identical in
  the new export (checked row by row); new children are `bv25`-`bv31`.
- **What came out** (`data/babyview_v2/`, git-ignored): **30 children**, 165
  administrations (63 WG, 102 WS), 927k child-labelled tokens. All 34 CDI children have
  transcripts, but 4 have no birth date in `demogs.csv`, so their recordings cannot be
  given ages and they are dropped (one of them has more than 100k words). The 7 new
  children have little transcript data: 10k-75k words from all speakers, 900-11,000
  child-labelled lexicon tokens each, and 1-6 administrations. 17 of the 41 new
  administrations belong to the original 23 children.
- **Fit** (run `v3b`, job 54187972, submitted 2026-11-30; **cancelled** the same day in
  favour of the 34-child run `v3c`, see the next section): same model file as `v3a`,
  500 warmup + 1,000 sampling iterations (sampling is the cheap part, and `v3a` had low
  effective sample sizes for `f0` and `u`). It runs from its own code copy,
  `~/vocab-correct-v3b` on Sherlock, because the `v3a` recovery fits were still running
  from `~/vocab-correct`. `LEMMA_DATA` selects the export directory.
- **Open**: the 2 children who also have Spanish CDIs are in the data as English
  learners. Mike confirmed (2026-11-30) that the 17 transcript children without a CDI in
  the export have none anywhere else, so 34 is the ceiling for now.

## Estimated birth dates for 4 children (2026-11-30, stopgap)

Mike: estimate for now; he will add the real dates to `demogs.csv` later. When he does,
rebuild without `--estimate-birth` and refit.

- **Estimate** (`scripts/bv_build_tokens.py --estimate-birth`, functions `month_offset`
  and `estimate_birth_day`, tested in `tests/test_build_tokens.py`): each administration
  implies a birth date, completion date - (reported age in months + offset) months; a
  child's estimate is the median over their administrations. The offset is the mean gap
  between true age and webCDI's whole-month age over the 165 administrations of the 30
  children with a known birth date: 0.27 months. Birth dates, estimated or not, stay in
  memory on ccn2 and are not written anywhere.
- **Accuracy**, from the same estimate applied to the 30 children whose date is known:
  median absolute error 8.5 days, 90% within 28 days, worst 45 days, mean error 0.3 days.
  This is worse than the "about half a month" first guessed. The error is mostly a
  consistent per-child gap (sd of per-child median gaps 0.56 months) rather than noise
  between administrations (sd 0.26 months within a child), so more administrations do
  not help much.
- **Data discrepancy this exposed**: for most children the webCDI age is 0.2-0.9 months
  below the age implied by `demogs.csv`, as expected if webCDI reports completed months.
  For about 3 of the 30, the webCDI age is consistently about a month *above* it (lowest
  per-child median gap -1.2 months). Either the birth date typed into webCDI or the one
  in `demogs.csv` is off for those children. Not resolved; it means their CDI ages and
  transcript ages disagree by about a month in every export so far.
- **What came out** (`data/babyview_v3/`, git-ignored; built in
  `/data2/mcfrank/vocab_correct/v3`): **34 children**, 181 administrations (68 WG, 113
  WS), 960k child-labelled tokens (917k in the lexicon). The 4 added children are
  `bv13` (a pseudonym already in the tolerance-principle key), `bv32`, `bv33`, `bv34`:
  2-5 administrations each, 1,200-16,900 child-labelled lexicon tokens, 2-6 recorded
  months starting at 9-16 months of age. The rows of the other 30 children are identical
  to `data/babyview_v2/` (checked for all four files).
- **Fit** (run `v3c`, job 54204035, submitted 2026-11-30 11:55 PST): same model file and
  settings as `v3b` (500 warmup + 1,000 sampling), from the code copy
  `~/vocab-correct-v3c` on Sherlock. On Mike's instruction the 30-child fit `v3b` (job
  54187972) was cancelled 2.5 h in and is not rerun; `v3c` replaces it.

## Recovery fits and the 34-child fit (2026-12-01)

**The model does not recover a known table. Neither real-data table should be used.**

- **Recovery** (run `v3a`, four simulated data sets on the 23-child design, 500 warmup +
  500 sampling; `results/recovery_lemma.csv`). Fitted / true off-form lemma count,
  median over the four (range), and how many 90% intervals contain the truth:

  | on-form lemmas | true off-form | fitted / true | covered |
  |---|---|---|---|
  | 50 | 8 | 3.3 (2.5-4.4) | 0 of 4 |
  | 100 | 22 | 2.6 (2.0-2.9) | 0 of 4 |
  | 200 | 68 | 1.8 (1.5-2.0) | 0 of 4 |
  | 300 | 149 | 1.4 (1.3-1.7) | 0 of 4 |
  | 400 | 290 | 1.2 (1.1-1.5) | 2 of 4 |
  | 500 | 572 | 1.0 (0.9-1.3) | 3 of 4 |
  | 600 | 1376 | 0.87 (0.70-1.09) | 2 of 4 |
  | 630 | 2058 | 0.83 (0.65-1.02) | 1 of 4 |

  The fitted table is too flat: too many off-form lemmas at low scores, too few at high
  scores. The same holds for the top-1,000 column (2.8 at 50, 0.79 at 630).
- **Where the bias sits**: `s_off` (child-by-word spread) is 1.7-2.1 in all four fits
  against a true 1.3, with intervals that exclude the truth. Also off: `r1` (-0.3 to 0.0
  against 0.1), `b` (0.90 against 0.95), `alpha_r` (0.85 against 0.6). Recovered well:
  children's `xi`, `kappa` and `u` (correlations 0.96-1.00 with the truth, no bias),
  `sigma_psi`, `f0`, `f1`, `e0`, `e1`.
- **Sampler** in the simulated fits: no divergences or treedepth hits, but worst R-hat
  1.06-1.12 (`h_raw`) and least ESS 26-121 with 500 sampling iterations. The table bias
  is far larger than that noise.
- **Leading explanation (not tested)**: the simulator makes child tokens from each
  child's true adult word probabilities, while the model plugs in the smoothed estimate
  from that child's adult counts (`eb_adult_probs`) as if it were exact. For rare lemmas
  and small transcripts the estimate is poor, and the mismatch looks like extra
  child-by-word variation, which `s_off` absorbs. The real data have the same feature, so
  the real `s_off` of 2.3 is probably inflated the same way. Test: refit one simulated
  data set giving the model the true probabilities.
- **34-child fit** (run `v3c`, 14.9 h; `results/lemma_table_v3c.csv`, summary in
  `fits/lemma_v3c/`): no divergences or treedepth hits; table R-hat at most 1.002; worst
  scalar R-hat 1.013 (`f0`, ESS 152); `u` ESS at least 155. The table is 4% below the
  23-child one at every score (512 off-form at 300 on-form, against 533), and the scalar
  parameters barely move (`s_off` 2.32, `tau_off` 3.44, `r1` -0.61, `b` 0.66). It shares
  the bias above.
- `scripts/11_lemma_results.R` takes the table file name as a second argument so that
  runs do not overwrite each other.

## Diagnostic: recovery with the true adult word probabilities (2026-12-01)

- **Run `v3d`** (jobs 54311476 and 54311477, submitted 2026-12-01 05:55 PST): simulated
  data sets 1 and 2 again, identical data to `v3a` (checked by checksum for seed 1), same
  model and sampler settings, but with `LEMMA_TRUE_PA=1`: the model is given each child's
  true adult word probabilities (`use_true_pA()` in `R/fit_lemma.R`) instead of the
  estimates. Code copy `~/vocab-correct-v3d`. Compare `s_off` and the table with `v3a`
  `sim01` and `sim02` (`s_off` 1.72 and 2.06 there; truth 1.3).
- **Reading the result**: if `s_off` comes back near 1.3 and the table is recovered, the
  bias comes from treating the estimated probabilities as exact, and the model needs to
  carry their uncertainty. If not, look next at the trade-off between the age trend of
  the production rate (`r1`) and the slope of the curve.
- **How poor the estimates are** (local check, simulated data set 1): for off-form
  lemmas, log(estimate / truth) has sd 0.76 (5%-95%: -0.93 to 1.24), about the size of
  the simulated child-to-child variation itself (0.7), so the estimate recovers almost
  none of a child's own deviation for these lemmas. In the real 34-child data the fitted
  between-child spread is larger (gamma shape 1.06, log-sd about 1.2, against 2.18 and
  0.76 in the simulation), so if this is the cause the real bias is probably worse than
  the simulated one.

- **Result (collected 2026-12-07): a contributor, not the cause.** Both fits finished
  cleanly (20.6 h and 18.9 h; no divergences; worst R-hat 1.05; least ESS 65).
  Summaries in `fits/lemma_v3d/`, table rows in `results/recovery_lemma_v3d.csv`.

  | | estimated probabilities (`v3a`) | true probabilities (`v3d`) | truth |
  |---|---|---|---|
  | `s_off`, data set 1 | 1.72 (1.52-1.95) | 1.49 (1.30-1.69) | 1.3 |
  | `s_off`, data set 2 | 2.06 (1.82-2.31) | 1.87 (1.67-2.10) | 1.3 |
  | fitted / true at 50, sets 1 and 2 | 3.49, 4.25 | 1.81, 2.87 | 1 |
  | fitted / true at 200 | 2.02, 1.87 | 1.38, 1.47 | 1 |
  | fitted / true at 400 | 1.47, 1.12 | 1.19, 0.98 | 1 |
  | fitted / true at 630 | 1.02, 0.65 | 1.02, 0.67 | 1 |

  The true probabilities remove about half of the excess at low scores and none of the
  error at high scores. Other parameters are still off with the true probabilities:
  `alpha_r` 0.84 and 0.91 (truth 0.6, intervals exclude it), `b` 0.93 and 0.92 (truth
  0.95), `r1` -0.29 and 0.00 (truth 0.1), and the noun intercept `a_off[1]` 4.7 and 7.0
  (truth 5.2). The two data sets disagree with each other by more than their intervals
  allow, so the table is both biased and over-confident.
- **Suspects not yet tested**: (1) the count likelihood for `K > 0` is a moment-matched
  negative binomial while `K = 0` is exact, so the two do not sum to one; `alpha_r` being
  wrong in every fit points here. (2) Off-form words are mostly unknown, so the data see
  only the lower tail of each word's curve, and location (`a_off`), word spread
  (`tau_off`) and child-by-word spread (`s_off`) may trade off with 23 children.
- **Next**: a small test bed (a few hundred off-form lemmas, so a fit takes minutes to an
  hour) to switch one suspect at a time, instead of more 20-hour fits.

## Test bed (2026-12-07)

- **What it is**: the same simulated data and model with only a sample of the off-form
  lemmas. `LEMMA_N_OFF=500` keeps 500 of the 5,080, evenly spaced across the frequency
  ranking (`sample_by_rank()`, `make_lemma_data(n_off = )`); all 657 on-form lemmas and
  all children stay. The likelihood is a product over lemmas, so dropping lemmas only
  drops data. The table then counts the 500 kept lemmas (true values at seed 1: 1, 2, 7,
  15, 28, 56, 82, 133, 199), so read `s_off` and the scores from 200 up; the low scores
  are too small to compare.
- **Poisson switch**: `LEMMA_SIM_ALPHA=10000` simulates real tokens with no extra spread.
  False tokens are already Poisson in the simulator, so the sum is Poisson and the
  model's count formula is exact. With the true adult probabilities as well, nothing in
  the model is then misspecified.
- **First batch (run names `tb1_true`, `tb1_pois`)**: jobs 55063965 and 55063969,
  submitted 13:41 PST, code copy `~/vocab-correct-tb1`, simulated data set 1, true adult
  probabilities, 400 warmup + 400 sampling, 3 chains each. Only 6 cores were free on the
  lab node (other jobs of Mike's hold 18), so the estimated-probability baseline and the
  second data set were not submitted.
- **How to read it**: `tb1_true` should reproduce the bias of the full-size fit (`s_off`
  1.49 there). If `tb1_pois` then recovers `s_off` 1.3 and the table, the count formula
  is the cause; if it does not, the problem is identification or the code.
- **Toy check in R** (`scripts/12_toy_count_likelihood.R`): one unknown onset per child
  and word, everything known except the difficulty intercept, the spread and the
  real-token shape; maximum likelihood with the exact count distribution and with the
  model's formula. Truth: intercept 5.2, spread 1.3, shape 0.6.

  | seed | exact: intercept, spread, shape | model's formula |
  |---|---|---|
  | 1 | 5.08, 1.36, 0.51 | 5.75, 1.62, 0.76 |
  | 2 | 4.82, 1.14, 0.54 | 5.53, 1.46, 0.78 |
  | 3 | 6.17, 1.89, 1.73 | 6.26, 1.90, 1.84 |

  In seeds 1 and 2 the model's formula moves all three the way the Stan fits are off
  (shape 0.8-0.9, spread too large, intercept too high). Seed 3 is wrong under both and
  is unexplained (possibly the optimiser; not rerun). The toy has many more pairs with
  tokens (60%) than the real off-form lemmas.
- **The first batch was not a test bed**: with all 657 on-form lemmas a fit still takes
  several hours. Each gradient takes about 70 ms, and the first ~100 warmup iterations
  ran at the cap of about 1,000 gradient evaluations each (130-250 later).
- **Small beds (run names `tb2a_*`, `tb2b_*`; code copy `~/vocab-correct-tb2`, commit
  197bb68)**: `LEMMA_N_ON` also samples the on-form lemmas, evenly across difficulty,
  and the table's scores scale with the share kept. Simulated data set 1, true adult
  probabilities, 2 chains, 400 + 400 iterations, no divergences. Medians with 90%
  intervals:

  | bed (on / off) | world | minutes | `s_off` (truth 1.3) | `alpha_r` | off-form at top score |
  |---|---|---|---|---|---|
  | 10 / 40 | gamma 0.6 | 4.5 | 0.86 (0.39-1.97) | 2.7 (1.3-5.9) | 17 (5-33), truth 14 |
  | 10 / 40 | Poisson | 4.5 | 0.97 (0.46-2.01) | 7.7 (2.6-23) | 16 (5-31), truth 14 |
  | 60 / 120 | gamma 0.6 | 21 | 0.84 (0.44-1.43) | 0.93 (0.73-1.17) | 29 (12-61), truth 48 |
  | 60 / 120 | Poisson | 31 | 0.96 (0.50-1.67) | 92 (48-195) | 31 (11-71), truth 48 |

  - The 10 / 40 bed says nothing: `s_off` and the class intercepts come back at their
    priors (`s_off` prior: 1.0, 0.44-2.28).
  - In the 60 / 120 bed `alpha_r` is well determined and too high in the gamma world
    (truth 0.6), as in the full-size fits (0.84-0.91) and the toy; in the Poisson world
    it is large, as it should be. So the 60 / 120 bed reproduces the `alpha_r` error in
    20 minutes.
  - `s_off` and the table are still vague there and sit below the truth in both worlds,
    the opposite direction from the full-size fits. One data set cannot separate bias
    (for example the pull of the `s_off` prior) from noise; data sets 2-4 were submitted
    for both worlds (jobs 55093154-55093165).
- **Four data sets on the 60 / 120 bed** (same settings; medians, 90% intervals for the
  parameters; table entries are fitted / true off-form lemmas known):

  | world | data set | `alpha_r` | `s_off` (truth 1.3) | middle score (500 of 657) | top score (630 of 657) |
  |---|---|---|---|---|---|
  | gamma 0.6 | 1 | 0.93 (0.73-1.17) | 0.84 (0.44-1.43) | 6 / 14 | 29 / 48 |
  | gamma 0.6 | 2 | 0.84 (0.67-1.05) | 1.48 (0.77-2.43) | 8 / 12 | 25 / 42 |
  | gamma 0.6 | 3 | 0.73 (0.57-0.91) | 1.29 (0.73-2.15) | 8 / 13 | 32 / 49 |
  | gamma 0.6 | 4 | 0.88 (0.70-1.09) | 1.65 (0.97-2.64) | 31 / 13 | 65 / 48 |
  | Poisson | 1 | 92 | 0.96 (0.50-1.67) | 6 / 14 | 31 / 48 |
  | Poisson | 2 | 87 | 1.95 (1.27-2.93) | 17 / 12 | 42 / 42 |
  | Poisson | 3 | 64 | 1.06 (0.57-1.88) | 23 / 13 | 62 / 49 |
  | Poisson | 4 | 101 | 0.93 (0.60-1.43) | 18 / 13 | 60 / 48 |

  - `alpha_r` is too high in every gamma-world data set (three of four intervals exclude
    0.6): a systematic error of the count formula for totals above zero.
  - `s_off` and the table swing between data sets by more than any bias we are looking
    for, in the Poisson world too, where nothing is misspecified. At this size the
    off-form part of the model is weakly identified: the data cannot tell a hard word
    from a known-but-unsaid one from a child who happens not to know it.
- **Decision (Mike, 2026-12-07)**: the model is too expressive for this many children.
  Drop `alpha_f` (child-by-word scatter of false tokens), at least for now, and start
  from the simplest count model, a sum of two Poisson streams; keep the per-lemma
  recogniser effect. Add spread back only if the bed shows the table needs it.
- **Plain-Poisson model** (`stan/vocab_lemma_pois.stan`, commit ea50113; code copy
  `~/vocab-correct-tb3`): no `alpha_f` or `alpha_r`; `LEMMA_FIX_S=1` fixes `s_off` at 1.
  Submitted on the 60 / 120 bed: gamma and Poisson worlds, `s_off` free and fixed, data
  sets 1 and 2 (compile job 55100018, fits 55100021-55100068). The gamma world is the
  misspecified case, as real data would be.
- **First batch, large bed, gamma world (`tb1_true`, 657 on / 500 off, 3 chains, about
  4.5 h, clean)**: `alpha_r` 0.81 (0.75-0.88; truth 0.6); `s_off` 1.19 (0.85-1.64), so
  the spread is fine here; yet the table over all 500 kept lemmas is 1.5-2 times too
  high (119 against 56 at the middle score, 298 against 199 at the top), while for the
  98 frequent lemmas it is close (35 against 27, 71 against 66). The class-1 intercept
  is 2.6 (1.8-3.7) against 5.2 and `tau_off` 0.34 against 1.0: the error sits in the
  rare lemmas, which have almost no tokens, not in `s_off`.
- **Overflow bug found (fixed in commit 6fdeb48, both Stan models)**: the sum over
  onsets was computed as log-sum-exp with a shift taken from the first and last onset
  only. When the largest term is at a middle onset and far above both ends, `exp()`
  overflows. That is rare with heavy-tailed counts and common with Poisson counts.
  Symptoms: chains frozen at their starting values with every transition divergent (5
  of the 8 plain-Poisson fits), and very probably the stuck chain of `tb1_pois` (step
  size 1e-14), which was cancelled after its other two chains finished (job 55063969;
  summarised from chains 1 and 2 by `LEMMA_REUSE_CHAINS`). The shift is now a smooth
  maximum over all onsets. Results of fits that mixed are unaffected (the shift does not
  change the value).
- **Plain-Poisson model, the three fits that ran** (60 / 120 bed):

  | world | `s_off` | data set | `r0` (truth -1.90) | middle score | top score |
  |---|---|---|---|---|---|
  | Poisson | fixed at 1 | 1 | -1.86 (-2.14 to -1.61) | 7 / 14 | 34 / 48 |
  | gamma 0.6 | fixed at 1 | 2 | -3.84 (-4.22 to -3.46) | 26 / 12 | 71 / 42 |
  | gamma 0.6 | free: 1.29 (0.88-1.96) | 2 | -3.84 (-4.20 to -3.44) | 23 / 12 | 61 / 42 |

  - Poisson world, data set 1: the same answer as the original model on the same data
    (6 / 14 and 31 / 48), so the two models agree where both are correctly specified.
  - Gamma world: the usage rate falls to a seventh of the truth, because that is the
    only way a Poisson model can explain known words with no tokens, and the table comes
    out 1.5-2 times too high. One data set, but the shift in `r0` is far outside its
    interval. So usage spread cannot be ignored if real children have it.
  - Rerun of all eight with the fix: code copy `~/vocab-correct-tb4`, jobs
    55107978-55107992 (compile 55107977).
- **Rerun with the fix** (no frozen chains, no divergences; the fix keeps the
  struct-of-arrays layout). Gamma world, all four fits: `r0` -3.4 to -3.8 (truth -1.90)
  and the table 1.4-1.9 times too high (top score 67 / 48 and 72 / 48 for data set 1,
  68 / 42 and 59 / 42 for data set 2; `s_off` fixed and free). `b` and `r0` mix badly
  there (R-hat up to 1.8). Poisson world, data set 1: `r0` -1.89 and -1.86, table 38 / 48
  and 37 / 48 (intervals 12-72), as before. **Plain Poisson is ruled out if usage is
  over-dispersed.**
- **Is it, in the real data?** The 34-child fit of the original model (`v3c`, not
  otherwise credible) has `alpha_r` 0.74 (0.70-0.78) and `alpha_f` 2.03 (1.96-2.10).
  So the real counts are over-dispersed in both streams; `alpha_f` is near Poisson only
  in the simulation, which generates false tokens that way. `alpha_f` is also the
  better-identified of the two: the infant months, where every token is false, measure
  it without any confound with knowledge.
- **Model-free check of that** (`scripts/14_infant_false_scatter.R`, local 23-child
  export, 17 children with infant-month recordings, 5,737 lemmas): expected count =
  the child's infant child-labelled tokens times the family's adult probability of the
  lemma, times a per-lemma effect shared by children. Share of zeros, observed /
  Poisson / gamma-Poisson of shape 2: expected 1-2 tokens, 38% / 26% / 35%; expected
  2-5, 14% / 6% / 17%; expected 5-20, 2.9% / 0.1% / 3.8%. Counts at least three times
  the expectation: 4.1% of the 2-5 cells against 0.3% under Poisson. Without the
  per-lemma effect the scatter is a little larger. So false tokens are clearly
  over-dispersed in the real data, about as a shape of 2 says for words expected a few
  times; a pooled moment estimate, dominated by the most frequent words, gives a larger
  shape (3.7 without and 12.7 with per-lemma effects), so one shape for all words is
  probably too simple.
- **Large bed, Poisson world (`tb1_pois`, original model; chain 1 only, because the job
  was cancelled before chain 2's last draw was written; the two chains' means agree)**:
  `s_off` 1.29 (0.94-1.73); table 72 (45-110) against 56 at the middle score and 240
  (166-319) against 199 at the top; frequent lemmas 67 (54-78) against 66. Everything
  is inside its interval, with medians 1.2-1.3 times high. Against the gamma world on
  the same bed (119 / 56, 298 / 199), the count formula accounts for most of the table
  error. One data set per world.
- **Exact-count model** (`stan/vocab_lemma_exact.stan`, commit 78fe473; code copy
  `~/vocab-correct-tb5`, compile 55113517, fits 55113520-55113534): false tokens
  Poisson; real tokens Poisson with a gamma "taste" multiplier per child and word of
  shape `alpha_r`. Pairs with no token integrate the taste out in closed form; pairs
  with tokens carry it as a parameter (on the log scale), so nothing is approximated.
  60 / 120 bed, 2 chains, 400 + 400, about 30 minutes a fit, no divergences.

  | gamma world, data set | `alpha_r` (truth 0.6) | `r0` (truth -1.90) | `s_off` (truth 1.3) | middle score | top score | original model, top |
  |---|---|---|---|---|---|---|
  | 1 (one chain) | 0.60 (0.48-0.73) | -2.05 | 0.79 (0.38-1.50) | 9 / 14 | 42 / 48 | 29 / 48 |
  | 2 | 0.58 (0.49-0.73) | -2.03 | 1.31 (0.57-2.43) | 11 / 12 | 33 / 42 | 25 / 42 |
  | 3 | 0.54 (0.44-0.65) | -1.95 | 1.28 (0.74-2.22) | 18 / 13 | 56 / 49 | 32 / 49 |
  | 4 | 0.60 (0.50-0.72) | -2.02 | 1.41 (0.83-2.38) | 33 / 13 | 71 / 48 | 65 / 48 |

  - `alpha_r` and `r0` are recovered in all four data sets (the original model gave
    0.73-0.93 for `alpha_r`; plain Poisson gave `r0` near -3.6). With `s_off` fixed at 1
    the same holds (data sets 1 and 2: `alpha_r` 0.59 and 0.59, top score 39 / 48 and
    30 / 42).
  - The table is closer than the original model's on data sets 1-3 and still high on
    data set 4, which is high under every model, the Poisson world included (class-1
    intercept 2.9 against 5.2). Intervals stay wide (for example 12-72 at the top
    score): this bed cannot settle the table.
  - Poisson world: the same answers as the other models on the same data (top score
    34 / 48, 42 / 42, 62 / 49, 61 / 48), with `alpha_r` large.
  - **Sampling is inefficient**: E-BFMI 0.03-0.17 in every fit, 14-40 effective draws
    for `alpha_r` in the gamma world, and R-hat for `alpha_r` up to 2.1 in the Poisson
    world (where the taste parameters collapse onto 1). The per-pair parameters need a
    better parameterisation, or numerical integration, before the model is scaled up.
  - One chain (data set 1, `s_off` free) ended without an error message near the end of
    sampling; the job reported success and used 0.3 GB. Cause unknown; not resubmitted.
    None of the other 23 chains did this.
- **Mike (2026-12-08)**: the spread on false tokens goes back in, given the
  infant-month check above.
- **Summed-out model** (`stan/vocab_lemma_conv.stan`, 2026-12-08; design notes written
  before any run, results in the next entry):
  - Likely cause of the poor sampling: most pairs with tokens have very few (median 3
    to 4), so their taste parameter is set by its prior, whose shape is `alpha_r`. A
    thousand or more such parameters tied to one hyperparameter is the standard funnel.
    This diagnosis is an inference from the diagnostics, not something tested directly.
  - Fix: no per-pair parameters. With a gamma multiplier on each stream, each stream is
    negative binomial and the count is their sum, so
    P(K | onset) = sum over j = 0..K of P(j real | onset) P(K - j false). The sum is
    computed in full: exact, and the false-token spread costs nothing extra.
  - Cost: one term per token and onset. Terms per gradient evaluation, in millions
    (pair terms only; before / after): 60/120 bed 0.02 / 0.9; 657/500 bed 0.16 / 7.2;
    real data, full lexicon 0.29 / 6.3. 90% of real pairs with tokens have 30 or fewer;
    4% have more than 100 (largest 3,881), and those carry most of the cost. If the
    full lexicon is too slow, the heavy pairs are where to save; nothing is decided.
  - Spreads are sampled as `cv_r` and `cv_f` (sd of the multiplier; shape = 1 / cv^2),
    prior half-normal(0, 1.5), lower bound 0.001, so that Poisson is cv = 0 and not an
    infinite shape (in the Poisson world `alpha_r` wandered between 35 and 94 with
    R-hat up to 2.1). `fix_f = 1` leaves the false tokens Poisson.
  - The infant months and the window get separate false-token multipliers for the same
    child and lemma, as in the original model. Whether one persistent multiplier is
    closer to the data is open.
  - Simulator: `alpha_f` (default infinite, which reproduces the earlier data sets
    exactly; `LEMMA_SIM_ALPHA_F` in `scripts/10_fit_lemma.R`).
  - `R/counts.R::two_stream_lpmf()` repeats the Stan arithmetic for one pair and is
    tested against R's negative binomial, simulated counts and the Poisson limit.
  - Planned check on the 60/120 bed: (a) false tokens Poisson in data and model, same
    data sets as the exact-count fits above, which this model should reproduce with
    better diagnostics; (b) the same data with `cv_f` free, which should come out near
    0; (c) data simulated with `alpha_f` = 2, `cv_f` free; (d) those data with the
    false tokens held Poisson, to see what ignoring the spread costs.
- **Summed-out model, results (2026-12-08)**. 60 / 120 bed, 2 chains, 400 + 400, true
  adult word probabilities, `owners` partition (Mike: other projects have priority on
  the lab node for now). Code copies `~/vocab-correct-tb7` (72bbb4d, full sum) and
  `~/vocab-correct-tb8` (a22d05f, thinned sum); fits 55167954-55168038 and
  55178352-55178404; summaries in `fits/lemma_tb7/`, `fits/lemma_tb8/`.
  - **Implementation.** The first build looped over pairs and read single cells of
    parameter-dependent matrices. Under `--O1` that moved every parameter out of the
    fast memory layout and a gradient took 57 ms. The current build stacks each child's
    pair terms in one matrix (rows = pair and split, columns = onsets) and takes one
    `log_sum_exp` per pair block; only two small vectors stay in the slow layout. The
    two builds give the same log density and summaries. Check the layout on the laptop
    before deploying: `stanc --O1 --debug-mem-patterns` (this also catches syntax
    errors; two compile jobs failed on errors it would have shown).
  - **Thinned sum** for pairs with `thin_from` = 100 tokens or more: the 16 splits at
    each end are kept and the middle is replaced by a midpoint rule on a grid even in
    asin(sqrt(j / K)), spacing 0.375 / sqrt(K) (about 4 sqrt(K) terms). Error in one
    pair's log probability against the full sum: median 1e-5, below 0.001 at shapes
    (2, 0.6), up to 0.005 when both streams are Poisson (`tests/testthat/test-counts.R`).
    On one node the log density at the starting point differed by 0.004 and 0.003
    (of about -8,400), and a gradient took 23 ms against 48 ms. The four full-model
    fits below agree with the full sum to the second decimal in `alpha_r`.
    `LEMMA_THIN_FROM=1000000000` gives the full sum.
  - **Run settings.** Newer `owners` nodes only (`-C "CPU_GEN:GEN|..."`; a gradient
    took 75 ms on the oldest nodes) and tree depth capped at 8 (255 steps). The cap
    bound once: one chain of the Poisson-false fit on data set 1 used 255 steps on
    every iteration.
  - **Full model** (data simulated with `alpha_f` = 2; both spreads free). Thinned
    build; the full sum in brackets where it differs in the last digit shown.

    | data set | `alpha_f` (truth 2) | `alpha_r` (truth 0.6) | `r0` (truth -1.90) | `s_off` (truth 1.3) | middle score | top score | E-BFMI | steps / draw | minutes |
    |---|---|---|---|---|---|---|---|---|---|
    | 1 | 2.07 (1.84-2.30) | 0.51 (0.35-0.68) [0.52] | -2.13 | 0.92 (0.44-1.79) | 26 / 14 | 65 (36-94) / 48 | 0.75, 0.68 | 31 | 20 [93] |
    | 2 | 2.14 (1.93-2.39) | 0.44 (0.29-0.61) | -2.15 | 1.22 (0.52-2.68) | 26 / 12 | 65 (37-90) / 42 | 0.86, 0.86 | 31 | 21 [122] |
    | 3 | 2.08 (1.87-2.30) | 0.46 (0.31-0.62) [0.45] | -2.24 | 0.87 (0.42-1.80) | 10 / 13 | 39 (13-76) / 49 | 0.94, 0.90 | 31 | 22 [98] |
    | 4 | 1.90 (1.71-2.08) | 0.43 (0.30-0.64) | -2.10 | 1.09 (0.51-2.26) | 17 / 13 | 49 (20-88) / 48 | 0.99, 0.80 | 53 | 24 [115] |

    The sampling problem is gone: E-BFMI 0.68-0.99 (it was 0.03-0.17), 31-53 steps a
    draw (255), no divergences, worst R-hat 1.03. `alpha_f` is recovered. Minutes are
    on different nodes and are not a clean comparison.
  - **Sixteen data sets** (the four above plus seeds 5-16, `tb9_gf_ffree`; the first
    four alone had suggested `alpha_r` was biased low, which was noise). No
    divergences, E-BFMI 0.65 or more, worst R-hat 1.03.

    | quantity | truth | mean of medians | medians below truth | 90% intervals covering |
    |---|---|---|---|---|
    | `alpha_f` | 2 | 2.01 | 7 | 13 |
    | `alpha_r` | 0.6 | 0.59 | 8 | 15 |
    | `r0` | -1.90 | -2.19 | 14 | 12 |
    | `f0` | -1.90 | -1.81 | 4 | 12 |
    | `s_off` | 1.3 | 1.01 | 15 | 16 |
    | `tau_off` | 1.0 | 0.97 | 9 | 16 |
    | `b` | 0.95 | 0.99 | 4 | 14 |
    | `a_off` (4 classes) | 4.0-5.8 | within 8% | 6-9 | 16 each |
    | table, middle score | 12-14 | 18 (ratio: mean 1.41, median 1.34) | 6 | 15 |
    | table, top score | 42-49 | 52 (ratio: mean 1.10, median 1.12, range 0.60-1.61) | 5 | 16 |

    - Both spreads are recovered without visible bias.
    - **`r0` is low by 0.29 on average** (real rate about 25% low), in 14 of 16; allowing
      for each data set's mean child effect it is low in 15 of 16. The Poisson-false
      fits and the exact-count fits above are low too, by about 0.13. Cause not found.
      `s_off` sits near its prior median of 1 in nearly every fit, so one candidate is
      the trade-off between how many off-form words are known and the rate per known
      word; another is a mismatch between the simulator's and the model's month of
      onset. Neither is tested.
    - The table is centred somewhat high (more at the middle score than the top) and
      its intervals cover the truth in 15 and 16 of 16, with widths of 50 words or more
      at the top score: coverage this complete on intervals this wide says the bed
      carries little information about the table, not that the table is right.
  - **Infant real speech does not explain anything in the full model**: with the
    infant months' real tokens removed from data sets 1-4 (`tb9_gfni_ffree`, every
    other count identical), `alpha_r` is 0.52, 0.44, 0.48, 0.47 (0.51, 0.44, 0.46,
    0.43 with them) and the top score 64, 65, 38, 50 (65, 65, 39, 49).
  - **Same data as the exact-count fits** (false tokens Poisson in data and model):

    | data set | `alpha_r` | exact-count model | `r0` | `s_off` | top score | exact-count, top | E-BFMI |
    |---|---|---|---|---|---|---|---|
    | 1 | 0.58 (0.46-0.72) | 0.60 | -2.02 | 0.84 (0.44-1.49) | 40 (18-74) / 48 | 42 | 0.92, 0.77 |
    | 2 | 0.57 (0.45-0.71) | 0.58 | -2.01 | 1.29 (0.59-2.41) | 32 (12-70) / 42 | 33 | 0.88, 0.91 |
    | 3 | 0.54 (0.45-0.64) | 0.54 | -1.93 | 1.31 (0.71-2.13) | 53 (29-82) / 49 | 56 | 1.04, 0.96 |
    | 4 | 0.58 (0.46-0.72) | 0.60 | -2.08 | 1.38 (0.79-2.19) | 71 (47-95) / 48 | 71 | 0.79, 0.79 |

    The two models give the same posterior and this one samples it properly. These fits
    are slower than the full model (128-191 steps a draw) and the false-token terms mix
    worst (R-hat up to 1.05-1.07, as few as 21-64 effective draws). The step cap bound
    on data set 1 (one chain, every draw) and data set 3 (187 of 800 draws), so read
    those two with care. Data set 3 and data set 2 of the `cv_f`-free set below were
    preempted at 84% and run again from the start (55178359, 55178399).
  - **Ignoring false-token scatter is costly** (data with `alpha_f` = 2, false tokens
    held Poisson in the model): `alpha_r` 1.28 (1.13-1.43) and 1.24 (1.13-1.37), `r0`
    -1.23 and -1.09, middle score 66 / 14 and 74 / 12, top score 100 (85-112) / 48 and
    102 (92-110) / 42 (data sets 1 and 2). The model reads false scatter as real
    words. Together with the infant-month check this settles that the spread stays in.
  - **False spread on Poisson-false data** (`cv_f` free). I predicted it would go to
    0. It did on data set 2 and not on data set 1, and on data set 1 the cause is real
    speech in the simulated infant months, which the model treats as all false (the
    expected real share of infant-month tokens is 1.0%, 0.6%, 3.2% and 1.5% in data
    sets 1-4, and 27% for one early talker in data set 3):

    | data set | infant real tokens | `alpha_f` | `alpha_r` | `r0` | top score |
    |---|---|---|---|---|---|
    | 1 | kept | 26.8 (21.8-33.0) | 0.54 (0.40-0.72) | -2.15 | 25 (9-61) / 48 |
    | 1 | removed | 4,146 (678 and up) | 0.60 (0.48-0.77) | -2.04 | 38 (14-70) / 48 |
    | 2 | kept | 1,196 (250 and up) | 0.56 (0.45-0.69) | -2.04 | 30 (12-67) / 42 |
    | 2 | removed | 1,949 (347 and up) | 0.59 (0.47-0.74) | -2.00 | 31 (12-66) / 42 |

    A shape in the thousands is a multiplier sd of about 0.03 or less, in effect Poisson for
    these counts. So when the false tokens really are Poisson, a 1% share of real speech
    in the infant months can be read as false scatter and move the table (38 to 25
    here); with false scatter of shape 2 it made no difference (above). Real infants
    do say some words before 12 months, so this is a reason to keep the infant window
    early, and it is one data set. These fits sample slowly near `cv_f` = 0: two
    chains hit the 255-step cap on most iterations (data set 2 kept, 321 of 800
    draws; data set 2 removed, 91).
  - **Not done**: the larger bed and the real data; the cost there (the thinned sum has
    about 350,000 stacked rows for a simulated full lexicon against 760,000 for the
    full sum); whether one persistent false multiplier per child and lemma fits better
    than separate infant and window draws. The 60 / 120 bed still cannot settle the
    table (top-score intervals span 50 or more words).
  - Code copy for the sixteen-data-set and infant-speech fits: `~/vocab-correct-tb9`
    (9c7d13e), fits 55188836-55188956; summaries in `fits/lemma_tb9/`.
- **Larger bed, full model (Mike, 2026-12-08: go ahead)**: 657 on-form / 500 off-form
  lemmas, data with `alpha_f` = 2 and `alpha_r` = 0.6, true adult probabilities, thinned
  sum, tree depth capped at 8, 2 chains, 400 + 400, `owners`, code copy
  `~/vocab-correct-tb9`. Smoke test (55197030, 30 + 20 iterations): 173 ms a gradient
  (23 ms on the small bed), 1.3 GB. Fits of data sets 1-4 submitted 13:44 PST
  (55197885-55197894, run `tb10_gf_ffree`); a few hours each if they need about 40
  steps a draw as on the small bed. The original model on this bed (data set 1, Poisson
  false tokens) gave 119 / 56 at the middle score and 298 / 199 at the top.
- **Larger bed, results (2026-12-08, data sets 1-4)**: the full model recovers the
  table. No divergences, no tree-depth hits, E-BFMI 0.70-0.90, 63-64 steps a draw,
  206-222 min a fit (2 chains). Off-form lemmas known, posterior median / truth, with
  the 90% interval at the top score:

  | on-form score | 50 | 100 | 200 | 300 | 400 | 500 | 550 | 600 | 630 | 90% at 630 |
  |---|---|---|---|---|---|---|---|---|---|---|
  | data set 1 | 0 / 1 | 2 / 2 | 6 / 7 | 13 / 15 | 28 / 28 | 62 / 56 | 100 / 82 | 178 / 133 | 267 / 199 | 185-356 |
  | data set 2 | 4 / 1 | 8 / 2 | 18 / 7 | 31 / 15 | 48 / 28 | 77 / 56 | 101 / 83 | 145 / 135 | 194 / 202 | 127-283 |
  | data set 3 | 1 / 1 | 3 / 2 | 9 / 7 | 17 / 14 | 31 / 28 | 56 / 55 | 79 / 82 | 121 / 133 | 178 / 199 | 114-257 |
  | data set 4 | 1 / 1 | 3 / 2 | 9 / 6 | 18 / 14 | 31 / 27 | 55 / 55 | 78 / 81 | 119 / 131 | 172 / 197 | 104-251 |

  All 36 cells are inside their 90% intervals. The table over the most frequent off-form
  lemmas (`top_tab`) is covered in 35 of 36 cells; its top-score medians are 71 / 66,
  54 / 65, 60 / 68 and 50 / 67. The original model's 119 / 56 and 298 / 199 were on data
  set 1 with Poisson false tokens, so the same lemmas but different counts.
  - Parameters (median; truth), data sets 1-4: `alpha_f` 2.01, 1.96, 2.05, 2.02 (2);
    `alpha_r` 0.50, 0.62, 0.56, 0.63 (0.6); `r0` -2.05, -2.11, -2.01, -1.78 (-1.90);
    `s_off` 0.86 (0.45-1.39), 1.81 (1.03-2.87), 1.34 (0.68-2.17), 1.45 (0.66-2.33)
    (1.3; prior median 1). Of eleven quantities checked (these, `f0`, `tau_off`, `b`,
    `a_off`), 42 of 44 truths are inside their 90% intervals; the misses are `alpha_r`
    in data set 1 (0.45-0.55) and `a_off[1]` in one fit.
  - `s_off` is informed by the data here (medians 0.86 to 1.81, mean 1.37), which it was
    not on the small bed (mean 1.01 over sixteen data sets, at the prior median). `r0`
    is below the truth in three of four (mean -1.99); the small bed's -2.19 is not
    repeated, but four fits cannot rule out a smaller bias.
  - Read with care: four data sets. The top-score ratio to truth is 1.34, 0.96, 0.89,
    0.87 (mean 1.02), so no direction. The middle-score median is at or above the truth
    in all four (ratios 1.11, 1.38, 1.02, 1.01; mean 1.13), as on the small bed (mean
    1.41): a possible upward lean at low and middle scores, not established. Intervals
    stay wide: about 150 words at the top score with 23 children.
  - Mixing of the slow directions is thin at 2 x 400 draws: worst R-hat 1.04-1.05 and
    bulk ESS 46-69, on `f0`, `r0` and the lemma-group offsets of the false rate
    (`h_raw`). The table itself has R-hat at most 1.014 and ESS of 389 or more.
  - Cost: 3.5 h a fit on `owners` at 173 ms a gradient. The full lexicon and the real
    data will be several times that unless the per-gradient cost comes down.

- **Real data, full model (Mike, 2026-12-08: "Let's go ahead and fit the full
  dataset")**: the 34-child export (`data/babyview_v3`), whole lexicon (657 on-form,
  5,080 off-form lemmas), `vocab_lemma_conv` with both spreads free, thinned sum, from
  the code copy `~/vocab-correct-tb9` (code as at 9c7d13e).
  - Smoke test first (job 55226440, run `tb11_real_smoke`, 20 + 10 iterations at tree
    depth 5, `owners`): time a gradient and memory decide the chains, iterations and
    time limit of the fit.
  - The real fit must use estimated adult word probabilities; every recovery fit of this
    model so far was given the true ones (`LEMMA_TRUE_PA=1`). So two larger-bed
    simulations without that setting run alongside (data sets 1 and 2, otherwise as
    `tb10_gf_ffree`; jobs 55226572 and 55226573, run `tb11_gf_estpa`). With the original
    model the estimates were a contributor to the table bias, not its cause (`v3d`).
  - Smoke test result: 290 ms a gradient (270 s for 930 steps a chain), 2.4 GB for two
    chains. That is 1.7 times the larger bed for 10 times the off-form lemmas, so the
    cost follows the pairs with tokens, not the lexicon. Its 30 unconverged iterations
    say nothing about the table.
  - Fit submitted about 20:40 PST (job 55227495, run `tb11_real`): 4 chains, 500 + 500, tree
    depth capped at 8, `owners` with `--requeue`, 2-day limit. About 7 h if it needs the
    larger bed's step counts, 20 h at the cap. A preemption restarts it from scratch.
  - It was preempted once and restarted from scratch at 00:50 PST on 2026-12-09
    (`sacct` start time); at 08:00 it was at iteration 850 of 1,000.
  - **A requeued fit leaves the first attempt's partial sampler CSVs in `<tag>_csv/`.**
    The fit summarises only its own chains, but `scripts/16_child_posterior.R` reads
    every CSV in that directory. Before the per-child job could start, the four partial
    files of the preempted attempt (`...-202612082040-*`, warmup only) were moved to
    `tb11_real/preempted_csv/`. To fix in the script: read only the files of the newest
    run stamp.
  - At 09:07 chain 1 had finished (7.8 h) and chains 2 and 4 were past 87%, at 56 to 63
    steps a draw. Chain 3 was at 69% with a smaller step size (0.050 against 0.054 to
    0.060) and 127 steps a draw, so it ends about three hours after the others.
  - **Estimated adult shares do not move the table** (`tb11_gf_estpa`, data sets 1 and
    2, against `tb10_gf_ffree` on the same data with the true shares). Off-form median
    (truth) at score 500: 73 against 62 (56) and 77 against 77 (56); at 630: 257 against
    267 (199) and 186 against 194 (202). All 36 table cells are inside their 90%
    intervals in both. `alpha_f` 1.95 and 1.90 (true shares: 2.01, 1.96; truth 2), so the
    estimation noise shows up as slightly more false-token dispersion, as it should;
    `alpha_r`, `r0`, `s_off` unchanged within their intervals. No divergences or
    tree-depth hits. Mixing of `f0` is thin with two chains (R-hat 1.05 and 1.11, ESS 62
    and 26); the table cells have R-hat at most 1.003. Two data sets only.

- **Real data, full model: result (2026-12-09; `tb11_real`, 11.9 h)**. Not a usable
  table yet.
  - **One chain stuck.** Chain 1 settled in another region during early warmup: log
    density about -151,020 against -149,400 for chains 2 to 4 (sd 87 within a chain), and
    all 153 divergences. There `alpha_r` is 7.9 and `alpha_f` 0.93; in the other three
    0.37 and 2.30. With all four chains R-hat is up to 1.65. Summarised again from
    chains 2 to 4 (`LEMMA_REUSE_CHAINS=2,3,4`, job 55302721; per-child job 55302722);
    the four-chain outputs are kept as `real_summary_4chain.rds` and
    `real_children_4chain.rds`.
  - **Three chains**: no divergences or tree-depth hits, E-BFMI 0.83 to 1.00, table
    R-hat at most 1.017 (ESS at least 437). `f0` mixes thinly (R-hat 1.12, ESS 20), and
    one child-level parameter has R-hat 1.13.
  - **Table** (`results/lemma_table_tb11_real.csv`), off-form lemmas at on-form scores
    50, 100, 200, 300, 630: 182, 288, 465, 632, 1,863 (90% at 300: 591 to 680). The
    original model (`v3c`) gave 134, 219, 366, 512, 1,684, and the Speechome child 11,
    38, 83, 164 up to 300. So the model that removed the recovery bias in simulation
    moves the real table up, further from the hand-checked child.
  - **Parameters**: `s_off` 2.27 (2.11 to 2.46), `tau_off` 3.89, `alpha_r` 0.37, `alpha_f`
    2.30, `r0` -1.11, `r1` -0.21, `b` 0.70, `e0` 0.009, `e1` 0.070. The simulations assumed
    `s_off` 1.3 and `tau_off` 1, with a table near the Speechome child, so they did not
    test this regime.
  - **Why the low end is not credible.** Six of the 34 children have no transcript
    tokens, among them four of the five lowest CDI scores, so the table below about 100
    is the fitted curve's tail, not data. With `s_off` 2.27 every one of the 5,080
    off-form lemmas keeps a small probability at any age: a child with 8 lemmas checked
    at 15 months is given 55 off-form lemmas.
  - **The tokens carry little information about knowledge** (per-child tables, pooled;
    `real_children.rds`, 100 draws from three chains):
    - Off-form child-lemma pairs with any token: 15,523. False-token types the model
      expects: about 14,100. Of the 26,035 expected known off-form pairs, 73% have no
      token; the per-child off-form total before and after seeing each lemma's own
      tokens is nearly the same.
    - Without the model, in the 22 children with at least 4,000 child-labelled tokens and
      for lemmas with adult share between 1e-5 and 1e-3: a lemma's share of
      child-labelled tokens over its share of other speakers' tokens is 1.24 if checked
      on the CDI, 0.82 if asked and not checked, 0.96 if off the form. The chance of any
      token is 0.73, 0.52 and 0.34 (the off-form lemmas are rarer within the band).
    - So the child-labelled stream follows the adult frequencies whether or not the
      child is reported to say the word, and a reported word gets about 1.5 times the
      tokens of an unreported one. The off-form count rests on that margin and on the
      model's form, not on seeing the words.
  - Real children's figures drawn (`figs/children/tb11_real_real_child*.png`, 34,
    git-ignored). In the two looked at, some of the off-form lemmas "most probably known"
    for a child with a low CDI score are not plausible early words: a rare lemma with a
    few child-labelled tokens is read as known, where a misattributed adult utterance or
    a transcription error is more likely. The false-token term treats lemmas as
    independent, so it cannot represent a whole misattributed utterance.
  - The model puts 81% of all child-labelled tokens down to other speakers (expected
    false tokens 414,539 of 513,038; the same share on and off the form). Whether that
    is true of these transcripts needs an outside check (hand-checked speaker labels or
    a diarisation confidence); nothing in the fit can tell a false token from a real one
    except the CDI.
  - `newest_csvs()` (`R/fit_lemma.R`) now picks the newest run's CSVs in both scripts.
  - Mike (2026-12-09): the child transcripts are being refined, with a model-based
    accuracy check of the child-labelled speech under way in a separate effort; it will
    take a while. So the outside check exists in progress, and no further real-data
    conclusions should be drawn from the current counts. Useful from that check, as
    aggregates or as rebuilt counts: for each child-labelled utterance a verdict (child,
    other speaker, unclear), giving the share confirmed by age and child (against the
    model's 81% false) and per-lemma counts from confirmed utterances only.
  - **What the transcript-check session reported (2026-12-09; preliminary, one coder,
    small samples)**: a pass over BabyView 2026.2 scores each child-labelled word 0-100
    for "the target child said it" (about 94% of child-labelled tokens are judged). At 18
    months and up about a third of child-labelled words are the target child's; judge
    precision 0.71-0.87, recall 0.80-0.87. Under 18 months 58-68% of accepted words are
    real. So the verdict is a noisy label, not a confirmation. It does not find child
    speech labelled as someone else. The model's 81% false is in the same range.
  - **The current counts are on old speaker labels.** The transcription pipeline fixed
    how words get speaker labels: 7% of the old child-labelled words lose the label and
    8% of the new set are new. Our export comes from the released 2026.1 table, so every
    real-data fit so far is on the old labels. 2026.2 also adds recordings.
  - **Planned hand-off** (proposed to that session): a private token-level table on
    ccn2 in the parsed-transcript layout with the score added; `bv_build_tokens.py` and
    `export_babyview_counts.py` extended to split child-labelled counts by score band,
    run there as before. Whether the verdict-split counts may leave ccn2 like the
    current export is Mike's decision (asked 2026-12-09).
  - **Hand-off agreed** (that session, 2026-12-09): a private table on ccn2,
    `/data2/mcfrank/tp_babyview/judge/full_2026_2/handoff_vocab/tokens_2026.2_judged.csv`
    (about 12.6M rows, all 51 children, one row per `video_id`, `token_id`), with the
    parsed-transcript columns on the fixed labels plus `kchi_score` (0-100, empty when
    not judged), `kchi_heard`, `kchi_said` and `part`. Judged: child-labelled rows that
    are alphabetic, have valid times and last 3 s or less (1.84M of about 1.97M), so
    clitics such as "n't" stay unjudged. Path and row count to be confirmed by them.
  - **Mike (2026-12-09): the score-split lemma counts may leave ccn2 the same way as the
    current count export** (pseudonymised children, lexicon lemmas only, by child and
    month, kept out of the repo).
  - **Scripts ready for it**: `bv_build_tokens.py --transcript <table> --keep-cols
    kchi_score` carries the score to `tokens.csv`; `export_babyview_counts.py --score
    kchi_score` keeps `n` in `child_lemma_counts.csv` and adds `n_unjudged`, `n_s0`,
    `n_s20`, `n_s50`, `n_s80` (bands by `--bands`, default 20, 50, 80). Without `--score`
    the output is unchanged. Tested on synthetic tokens; the build script's main part
    needs pandas and is exercised only on ccn2. Not yet run on real data. One recording
    in 2026.2 kept its old id after a date fix, so its age from the id is off; not
    handled.
  - **Sensitivity fit submitted** (job 55304826, run `tb13_real_s1`, about 13:43 PST,
    from `~/vocab-correct-tb9`): the same fit with `LEMMA_FIX_S=1`, the off-form spread
    fixed at the on-form value. It shows how much of the table, above all its low end,
    comes from the wide fitted spread. About 12 h, longer if preempted.

- **Rebuild on the judged 2026.2 table (2026-12-09; `data/babyview_v4/`, git-ignored;
  built in `/data2/mcfrank/vocab_correct/v4` on ccn2 with `run_v4.sh`)**:
  - Table confirmed complete by the transcript-check session: 12,575,011 rows, speaker
    values FEM, KCHI, MAL, OCH, unknown on the fixed labels, 1,839,032 child-labelled
    rows scored. Same 34 children and pseudonyms as v3, same birth-date estimates for
    four; CDI answers identical to v3.
  - **What came out**: 1,807,151 child-labelled tokens (v3: 960,121), 1,723,600 in the
    lexicon; other speakers 9.4M lexicon tokens (v3: 6.1M). Child-labelled lexicon
    tokens by score: under 20: 869,529; 20-50: 35,480; 50-80: 13,206; 80 and over:
    702,854; not judged: 102,531. Accepted (50 or more) of judged, by age: under 12
    months 21%, 12-17: 26%, 18-21: 32%, 22-25: 40%, 26-29: 54%, 30 and over: 65%.
  - **Ages agree with the checker's own table** (built from registry dates): scored
    tokens per child are equal for 29 of 34 children (the rest differ by 3 to 321 tokens
    with no age here); 6% of tokens fall in the neighbouring month; a child's mean month
    is 0 to 0.19 lower here. For the four children with estimated birth dates the
    difference is 0.01, -0.08, -0.13 and -0.57 months. So the registry has ages for
    those four; using it would replace the estimates (not done).
  - **Does the checker's verdict separate known from unknown words?** Child share of a
    lemma over its adult share, lemmas with adult share 1e-5 to 1e-3, children with at
    least 2,000 tokens in the stream, by the parent's answer at the last CDI:

    | stream | last CDI | checked | not checked | off-form | checked / not |
    |---|---|---|---|---|---|
    | all child-labelled | 28+ mo | 1.27 | 0.79 | 0.91 | 1.60 |
    | all child-labelled | under 28 | 1.44 | 0.89 | 0.96 | 1.62 |
    | accepted | 28+ mo | 1.55 | 0.73 | 0.89 | 2.11 |
    | accepted | under 28 | 1.89 | 1.01 | 0.93 | 1.88 |
    | rejected | 28+ mo | 0.99 | 0.78 | 0.92 | 1.27 |
    | rejected | under 28 | 1.12 | 0.86 | 0.95 | 1.31 |

    The verdict carries information (accepted separates better than rejected), but
    accepted tokens of words the parent does not check still come at 0.7 to 1.0 times
    the adult frequency. With a judge precision near 0.87 that cannot all be false
    accepts. Candidates: the child repeating words just heard, parents not checking
    words the child says, and transcribed words that follow adult frequency when the
    child said something else. Not resolved; it means even the accepted stream is far
    from a list of the child's own words as the CDI sees them.
  - **Human codes say parents under-report** (transcript-check session, 2026-12-09,
    from the tolerance-principle listening batch 2: one coder, 100 child-labelled
    CDI-verb clips at 22+ months, 14 children, old labels). For verbs the parent had not
    ticked, the coder heard the target child say that verb in 43% of clips (ticked
    verbs: 60%); 26 of 51 unticked child-verb pairs had at least one confirmed clip. So
    much of the "accepted but not checked" mass is real production the CDI misses. The
    fit's CDI miss rate `e1` is 0.07: the model takes the CDI as nearly exact and puts
    those tokens down to other speakers, which inflates its false-token share and
    weakens what tokens can say. Verbs only, so the size for other word classes is
    unknown. Imitation is not coded; a proxy is whether an adult said the same lemma
    just before the accepted child token (needs token times, on ccn2; not computed).
  - **Loader option** `child_n` (`load_babyview()`, env `LEMMA_CHILD_N`): which columns
    of `child_lemma_counts.csv` make the child-labelled count. Model data: v3 15,523
    child-lemma pairs with tokens; v4 all tokens 24,099; v4 accepted 11,832.
  - **Two refits submitted** (18:10 PST, code copy `~/vocab-correct-tb14`, same settings
    as `tb11_real`): `tb14_v4_all` (job 55338115, every child-labelled token) and
    `tb14_v4_acc` (job 55338116, `LEMMA_CHILD_N=n_s50,n_s80`). The first shows what the
    new labels and recordings change; the second what the checker adds. Accepted-only
    treats the verdict as right; a model that uses it as a noisy label is the later
    step. In the infant window the accepted tokens are still taken as all false.
  - **Imitation proxy: immediate imitation is small and does not explain the unticked
    words** (Mike asked for it, 2026-12-09). For each accepted child token,
    `scripts/bv_echo_gaps.py` finds the seconds since (and until) an adult's token of
    the same lexicon lemma in the same recording, from token start times in the two
    fixed-label 2026.2 tables (all 12,575,011 tokens matched to a time). The count
    export then splits accepted tokens by gap band (`--score pre_gap --bands 2,5,10,30`).
    Run on ccn2 in `/data2/mcfrank/vocab_correct/v5` (`run_v5.sh`); counts in
    `data/babyview_v5/` (git-ignored); children, months, lemmas and totals identical to
    v4. Pairing as before (tokens from 17 months to one month past the last CDI; 32
    children, 360,348 accepted tokens).
    - Adult said the same lemma in the 5 s before: 11.6% of accepted tokens of ticked
      words, 8.8% of unticked words, 11.3% off-form (within 10 s: 17.9%, 13.9%, 15.8%).
      Unticked is the lowest in every adult-frequency bin. Counting any other speaker
      as the model: 15.4%, 13.8%, 14.9% within 5 s.
    - An adult says the lemma in the 5 s *after* about twice as often: 22.1% ticked,
      14.4% unticked, 20.2% off-form. Adults repeat the child more than the reverse,
      and least for unticked words.
    - By child-lemma pair: of 3,593 unticked pairs with an accepted token, 93% have one
      with no adult token of that lemma in the previous 30 s, and 65% have two or more;
      3.6% have only tokens within 5 s of an adult's.
    - Dropping tokens near a model does not sharpen the streams. Child share over
      adult share (adult share 1e-5 to 1e-3, last CDI 28+ / under 28 months): all
      accepted, ticked 1.65 / 1.93, unticked 0.77 / 0.94; no adult within 30 s, 1.66 /
      1.90 and 0.78 / 0.98.
    - Among children with 1,000+ accepted tokens (28), 39% of all unticked on-form
      pairs have an accepted token and 25% have two or more with no adult model within
      30 s (ticked: 64%, 49%; off-form: 8%, 4%).
    - Limits: only immediate repetition of a transcribed, adult-labelled token;
      deferred imitation and routines are not caught, and "accepted" is not "really
      said" (checker precision 0.71-0.87 at 18+ months, probably lower for unticked
      words). No chance baseline beyond the after-gap and the frequency bins.
    - Reading: imitation does not rescue the CDI. Together with the human codes, the
      miss rate `e1` near 0.07 is too low; the remaining alternative for unticked
      accepted tokens is checker and transcription error, not imitation.
  - **Mayor & Plunkett and the Speechome child agree with each other, not with the
    fit** (Mike asked for the comparison, 2026-12-09). Their two corrections (b = 180,
    W = 680, alpha = 0.00174, as re-implemented in `docs/HANDOFF_vocab_estimator.md`)
    at the table's scores, as totals (on-form plus off-form), beside `tb11_real` and
    the Speechome word births:

    | score | M&P total | Speechome total | `tb11_real` total |
    |---|---|---|---|
    | 50 | 56 | 61 | 232 |
    | 100 | 121 | 138 | 388 |
    | 200 | 281 | 283 | 665 |
    | 300 | 486 | 464 | 932 |
    | 400 | 744 | | 1,221 |
    | 500 | 1,082 | | 1,574 |
    | 550 | 1,302 | | 1,808 |
    | 600 | 1,595 | | 2,147 |
    | 630 | 1,846 | | 2,493 |

    The fit is 3 to 4 times above both at 50-100 and 1.35 to 1.5 times above M&P from
    500 up. M&P's scale is CDI items (680), the fit's is on-form lemmas (657), so the
    top rows are not like for like. M&P's second correction is fit to one diary, and a
    diary is compared with what the parent reported, so it already absorbs parental
    misses; the Speechome on-form count is from the word births, not a parent's form.
  - **The one-off miss rate `e1` is set by the data, not its prior.** Posterior in
    `tb11_real`: 0.070, sd 0.003 (prior sd 0.04). Children have up to 8 administrations
    (25 of 34 have 5 or more), and a word ticked on one WS form is unticked on the next
    1,295 times in 13,477 (9.6%; forms 3 months apart). That inconsistency is what `e1`
    fits, and with repeated forms an independent miss cannot explain a word that is
    never ticked (`e1`^n). So a weaker prior on `e1` would change nothing. Mike had
    asked for the miss rate with a much weaker prior; this is the reason the build is
    a different parameter.
  - **Persistent misses: `stan/vocab_lemma_miss.stan`** (the full model plus one
    thing). The parent of child i persistently misses an on-form lemma of class c with
    probability `inv_logit(mu_m[c] + sigma_m * eta_m[i])` and then answers no at every
    administration; otherwise answers err one at a time as before. Only a lemma never
    ticked can be a persistent miss, so the term is a two-part mixture inside the sum
    over onsets. Parents differ (`eta_m`) because one rate for all would cap every
    child's score at (1 - m) of the form, and some children score near the top. Prior:
    `mu_m` normal(-1.5, 1.5) on the logit (median 0.18, 95% from 0.01 to 0.81;
    `LEMMA_M_PRIOR`), `sigma_m` half-normal(0, 1). What identifies it: lemmas never
    ticked whose tokens look like a known word's.
    - The table keeps its key (the ability at which the *true* on-form count is the
      score), so `off_tab` means what it did. New `rep_tab`: the count a typical parent
      would report there. A table keyed on the reported score, and averaged over
      parents, is built from these afterwards (not written yet).
    - Simulator: `par$m_miss` (by class), `par$sd_m`; `LEMMA_SIM_MISS`,
      `LEMMA_SIM_MISS_SD` (0.7). With no miss rate nothing extra is drawn.
    - Not done: `R/child_panels.R` still uses the one-off errors only, so per-child
      figures are not valid for this model yet.
    - Recovery runs (code copy `~/vocab-correct-tb15`, f4d2189; larger bed, 2 chains,
      400 + 400, as `tb11_gf_estpa`): smoke test 55349033, then, only if it succeeds,
      `tb15_miss25` (simulated miss rate 0.25, data sets 1 and 2; 55349035, 55349037),
      `tb15_miss0` (no misses simulated, data set 1; 55349039: does the model find
      none?) and `tb15_miss25_conv` (misses simulated, old model; 55349041: what
      ignoring them costs). No real-data fit of this model until these are read.
  - **The low end is the two off-form spreads** (2026-12-09, after Mike asked whether
    imputing difficulty from frequency is the flaw; `tb11_real` at posterior medians).
    At a score of 50 the 182 off-form lemmas are small probabilities over the whole
    lexicon: 8% each for the 250 most frequent, 0.5% each beyond rank 4,000; 47% of
    the total comes from beyond rank 1,000. The table is the prior-predictive of the
    lemma deviations: integrating `z_off` over N(0, 1) reproduces it (182, 629), and
    the posterior means of `z_off` have sd 0.49. The frequency slopes are steep
    (`beta_off` 1.34, 1.21, 1.09, 0.45 by class). Keeping the fitted intercepts and
    slopes and changing only the spreads (an illustration, not a refit), off-form at
    50 / 300 / 630:

    | `tau_off` | `s_off` | 50 | 300 | 630 |
    |---|---|---|---|---|
    | 3.9 (fitted) | 2.27 (fitted) | 180 | 628 | 1,860 |
    | 3.9 | 1 | 60 | 385 | 1,703 |
    | 1.7 | 2.27 | 82 | 396 | 1,685 |
    | 1.7 | 1 | 5 | 109 | 1,335 |

    Speechome: 11, 164. Mayor & Plunkett (total minus score): 6, 186, 1,216. On the
    form, difficulty regressed on class and log frequency leaves a residual sd of 1.71
    (n = 624), so `tau_off` = 3.9 is more than twice what frequency leaves unexplained
    where difficulty is known. The open question is why the fit wants both off-form
    spreads at more than twice the on-form values; misattributed tokens are the
    leading suspect.
  - **Kuperman age-of-acquisition ratings as a predictor** (Mike's suggestion; file
    found in another local project, 31,124 words). Coverage: 95% of on-form lemmas,
    81% of off-form (nouns 85%, predicates 86%, function words 58%, other 14%). On-form
    difficulty: class + frequency R2 0.39 (residual sd 1.71), class + rating 0.41
    (1.68), all three 0.48 (1.58); 0.80 logits per rated year with frequency in the
    model. Off-form lemmas beyond rank 1,000 are rated a median 7.3 years, on-form 4.3.
    So the rating is about as good as frequency on the form and adds a little; its
    main use would be to push the rare off-form lemmas later, and the on-form residual
    sd gives an informed prior for `tau_off`. Not built; Mike's call.
  - `docs/model.qmd` revised for Mike's queries: symbol table, slower steps 2, 3 and 5,
    three schematic figures (`scripts/17_model_figures.R`, `docs/model_figs/`), a plate
    diagram, and a section on the low end.
  - **Rating predictor and informed word spread: built** (Mike, 2026-12-09: "Yes,
    build it"). In `vocab_lemma_conv` and `vocab_lemma_miss`, off-form difficulty is now
    `a[class] + beta[class] * rarity + g_aoa * x + tau_off * z`, where x is the log of
    the Kuperman rating, centred at the median off-form lemma (`aoa_feature()`,
    `data/kuperman_aoa.csv` built by `data-raw/build_aoa.R`; 4,877 lexicon lemmas
    rated). An unrated lemma (19% off-form) gets the value predicted from its class and
    log frequency, so the rating adds nothing for it. Without `LEMMA_AOA` x is 0 and
    the model is the old one.
    - Log rating, not the raw rating: on the form, with class and frequency, R2 is 0.494
      against 0.476 (residual sd 1.555 against 1.581), and ability is linear in log
      age. Slope on the form 3.74 (se 0.33) per log year. Off-form x runs from -1.0 to
      0.7 (5% to 95%: -0.43 to 0.34), so at that slope the rating moves a typical lemma
      by about a logit; the on-form median is 0.49 below the off-form median (1.8
      logits). The rating's leverage is modest; the prior on the spread is the larger
      change.
    - Priors by setting: `LEMMA_G_PRIOR` (default normal(3.7, 1), at least 0) and
      `LEMMA_TAU_PRIOR` (default the old half-normal(0, 1.5); "1.55,0.3" is the on-form
      residual sd).
    - `data/kuperman_aoa.csv` (lemma and mean rating for the lexicon's lemmas, from
      Kuperman, Stadthagen-Gonzalez & Brysbaert 2012) is committed (Mike, 2026-12-09:
      "Yes, commit it").
    - Runs (code copy `~/vocab-correct-tb16`, e4ae257; smoke test 55360365, the rest
      start only if it succeeds): recovery on the larger bed with a simulated slope of
      3 and the default spread prior (`tb16_aoa_sim`, data sets 1 and 2: 55360371,
      55360373); real data, v4 accepted tokens, rating and spread prior
      normal(1.55, 0.3), with `s_off` free (`tb16_v4_acc_aoa`, 55360374) and fixed at 1
      (`tb16_v4_acc_aoa_s1`, 55360377). The second is the real-data version of the
      "on-form spreads" row of the illustration above. Compare both with
      `tb14_v4_acc` (same data, no rating, old prior).
    - Caveat: the old prior already put 3.9 at 2.6 sd, and the fit went there, so the
      tokens pull hard for a wide spread. An informed prior overrides that pull; it
      does not explain it. Watch where the fit strains instead (false-token rate,
      `alpha_r`, the per-child token fit).
    - Smoke test (55360365, 30 + 20 iterations, 38 min): compiled and sampled without
      errors, and the four runs started. Not converged (R-hat to 1.4), so not a
      recovery result: `g_aoa` 4.7 (3.6 to 5.8; simulated 3, prior mean 3.7),
      `tau_off` 1.0 (simulated 1.0), off-form table above the truth (265 against 204 at
      the top score). If the full simulations show the same two things, the slope is
      trading off against the frequency slopes and the prior on it needs rethinking.
  - **Results of the tb13 to tb16 runs** (collected 2026-12-10; summaries in
    `fits/lemma_tb16/`, tables in `results/lemma_table_<run>.csv` and
    `results/recovery_lemma_<run>.csv`). No divergences or treedepth hits anywhere.
    - *Persistent-miss model, simulated* (larger bed, miss rate 0.25, parent sd 0.7).
      `m` by class: 0.22 to 0.23 (data set 1) and 0.25 to 0.29 (data set 2); with no
      misses simulated, 0.002 to 0.006. `sigma_m` 0.77 and 0.71. The reported-score
      table is covered at every score in all three fits. Off-form and top-1,000
      tables covered in data set 1 and in the no-miss set; in data set 2 the off-form
      table is low at 500 to 600 (27, 40, 72 against 56, 83, 135; not covered).
      Fitting the old model to data with misses (`tb15_miss25_conv`): tables still
      covered, `e1` 0.061 for a simulated 0.05, `e0` 0.0064 for 0.01, `alpha_r` 0.28
      against 0.49 with the miss model. So the miss model recovers its rate, and
      ignoring misses costs the table little on this bed.
    - *Rating predictor, simulated* (slope 3): `g_aoa` 4.2 (2.6 to 5.7) and 3.5 (2.1
      to 5.0). Covered, but the posterior is not much narrower than the prior
      (3.7, sd 1): 500 off-form lemmas say little about the slope. Tables covered
      except the top-1,000 at 550 and 600 in data set 2. The smoke test's worry did
      not hold up.
    - Data set 2 is low in both models because it is the same simulated data (seed
      2); there are two independent data sets here, not four.
    - `s_off` (simulated 1.3) came out at 0.69 to 1.03 in all six simulated fits (truth
      inside the 90% interval in five). The estimator does not push `s_off` up, so
      the real-data values near 2 are not an artefact of it.
    - *Real data.* Off-form lemmas at 50 / 300 / 630 on-form:

      | run | what | `tau_off` | `s_off` | 50 | 300 | 630 |
      |---|---|---|---|---|---|---|
      | `tb11_real` | old counts, all tokens | 3.9 | 2.27 | 182 | 629 | 1,860 |
      | `tb14_v4_acc` | accepted tokens | 3.9 | 1.83 | 150 | 602 | 1,908 |
      | `tb16_v4_acc_aoa_s1` | accepted, rating, `tau_off` prior 1.55 (0.3), `s_off` = 1 | 2.9 | 1 | 78 | 672 | 2,794 |
      | `tb13_real_s1` | old counts, `s_off` = 1 | 3.1 | 1 | 123 | 904 | 3,188 |
      | Speechome | | | | 11 | 164 | |
      | Mayor & Plunkett | | | | 6 | 186 | 1,216 |

      `tb13_real_s1` mixed poorly (R-hat 1.19, ESS 16): not to be leaned on. The other
      two are fine (R-hat at most 1.06). `g_aoa` on real data 3.4 (2.8 to 3.9), close
      to the on-form 3.7: the rating predicts off-form difficulty as it does on-form.
      **The informed prior did not hold**: `tau_off` 2.9 (2.7 to 3.1) against a prior
      of 1.55 (sd 0.3). Fixing `s_off` at 1 halves the low end and raises the top by
      half. Neither the rating nor priors on the spreads bring the table near the
      outside checks. `tb14_v4_all` and `tb16_v4_acc_aoa` (rating and prior, `s_off`
      free) were still running.
  - **The low end is not extrapolation: the low-score months contain many accepted
    off-form tokens** (2026-12-10; v4 accepted tokens, pooled; model-implied score from
    each child's `xi`, `kappa` in `tb14_v4_acc`). This corrects the earlier statement
    that the lowest scorers have no tokens.
    - Transcript months at 17 months and up by implied score: 44 child-months (15
      children) at 50 or below, 57 (27) at 50 to 100; 405 in all. At 50 or below:
      18,306 accepted child tokens, 22% off-form.
    - Children with 300+ accepted tokens in a band, distinct off-form lemmas with 2+
      accepted tokens (median; quartiles): score 0 to 50, 53 (32, 58), n = 10; 50 to
      100, 23 (18, 51), n = 18; 100 to 200, 49; 200 to 300, 98; above 300, 256. With
      5+ tokens: 10, 7, 17, 38, 104. So the fitted 78 to 150 at a score of 50 is 1.5
      to 3 times what is directly in a sample of the labelled, accepted tokens.
    - The lemmas with 2+ accepted tokens in the most children at scores up to 100 are
      interjections and sound words (yeah, oh, okay, hey, whoa, beep, ow, yay, whee,
      wow), number words (one to six), fillers and babble (uh, mm, ba, ah, um), and
      adult-sounding words (know, let, right, just, well). By class the fitted count
      at 50 is mostly nouns (about two thirds), not the "other" class.
    - Accepted child tokens per 100 tokens of other speakers, by age: 0.6 (8 months
      and under), 1.7 (9 to 11), 2.1 (12 to 14), 2.7 (15 to 16), 4.0 (17 to 19), 6.4
      (20 to 22), 9.5 (23 to 26), 15.6 (27 to 30), 18.4 (31+). Off-form share 20 to
      26% at every age, infants included. Median lemmas with 2+ accepted tokens per
      child-month at 9 to 11 months: 11 on-form and 3 off-form, at an age when the
      model takes every token to be false and few children say any word. At 17 to
      19 months: 30 and 11.
    - Months 12 to 16, which the model does not use: 140 child-months, 32 children,
      54,662 accepted child tokens, implied scores 25 to 44 (quartiles).
    - Reading: the fit follows the tokens. Whether the low end is right depends on
      whether accepted child-labelled tokens of low-score children are the child's,
      and the infant months say many are not. The next check is whether the fitted
      false-token stream reproduces the infant months' lemma types (it is fitted to
      their counts, not to types) and what it predicts, as false tokens only, for
      months 12 to 16, which are held out.
  - `tb16_v4_acc_aoa` (rating, `tau_off` prior 1.55 (0.3), `s_off` free) finished:
    `tau_off` 3.3 (3.1 to 3.6), `g_aoa` 4.2, `s_off` 1.70; off-form 128 / 597 / 2,071 at
    50 / 300 / 630. Close to `tb14_v4_acc` (150 / 602 / 1,908): with the spread free
    the rating and the prior change little.
  - **Hold-out test on months 12 to 16** (2026-12-10; `scripts/18_holdout_months.R`,
    `months_prediction()`; `results/holdout_months_<run>.csv`; point values of
    `tb14_v4_acc`, knowledge from ability and difficulty alone, pooled over children).
    Accepted child-labelled tokens against what the fit expects:

    | months | on-form: seen | false | real | off-form: seen | false | real |
    |---|---|---|---|---|---|---|
    | 9 to 11 (fitted, all false) | 8,261 | 8,771 | 169 | 2,461 | 2,107 | 342 |
    | 12 to 14 (held out) | 22,196 | 24,280 | 2,021 | 6,103 | 5,382 | 2,292 |
    | 15 to 16 (held out) | 20,308 | 21,408 | 3,955 | 6,055 | 4,736 | 3,494 |
    | 17 to 19 | 51,989 | 49,242 | 13,119 | 15,096 | 10,772 | 8,563 |
    | 20 to 22 | 63,139 | 46,144 | 26,596 | 20,740 | 10,312 | 12,949 |
    | 23 to 26 | 81,858 | 53,286 | 28,979 | 25,156 | 11,931 | 12,847 |
    | 27 and up | 313,044 | 202,715 | 89,092 | 78,880 | 46,740 | 40,167 |

    - In the held-out months the false stream alone gives 78 to 109% of the tokens
      seen; adding the real tokens the fit expects over-predicts by 19 to 35%. The
      fitted months 17 to 22 show the same (13 to 28% over). So at low ability the
      fit expects more real tokens than there are: off-form at 15 to 16 months, 3,494
      expected against 1,319 left after the false stream. The fit also puts the
      average child at 12 to 14 months at 30 off-form and 14 on-form lemmas known.
    - The false stream is most of the tokens at every age in this fit, 65% of on-form
      tokens even at 27 months and up. That rests on `f1` = 0.54 (the false rate per
      other-speaker token grows 1.7 times per 6 months; 0.23 in the all-token fit
      `tb13_real_s1`), which only the contrast between infancy and the window pins.
      With accepted tokens the checker is part of the false rate, and it may accept
      more of an older child's tokens whoever said them.
    - Below 9 months the log-linear age trend over-predicts (570 seen, 1,062
      expected on-form). Off-form lemmas with 2+ tokens at 9 to 11 months: 373 seen,
      247 expected from false tokens: these months are fitted on counts, and the
      tokens are spread over more lemmas than the false stream makes.
    - Same test for `tb16_v4_acc_aoa_s1` (`s_off` = 1): off-form tokens in the
      held-out months are under-predicted instead (seen 1.10 to 1.13 of expected),
      on-form still over-predicted (0.77 to 0.82).
    - Caveat: point values, and knowledge not conditioned on each child's later
      tokens. A draw-based version would run on Sherlock.
  - **Graded variant** (Mike, 2026-12-10: do not use infancy as the control precisely;
    some infants may produce a few words and many other tokens are incorrect). Built
    as two settings of the existing model, not a new one: `LEMMA_MIN_AGE=0` puts every
    transcript month in the window and `LEMMA_NULL_MAX_AGE=-1` drops the infant term,
    so a child may know a lemma at any age with the probability the ability curve
    gives, false tokens follow other speakers' tokens at every age, and one multiplier
    per child and lemma covers all months. On the real data: 541 grid months instead
    of 391, 426,506 window tokens instead of 360,348 plus 11,496 infant tokens.
    - What it gives up: the infant months no longer fix the false rate on their own.
      False and real tokens are separated only by timing and by how unlikely a lemma
      is to be known early; with wide off-form spreads that is not very unlikely. The
      simulations say whether the table is still recovered.
    - What it does not change: the log-linear age trend of the false rate.
    - Runs (code copy `~/vocab-correct-tb17`, db28c7d; smoke test 55420200, the rest
      start if it succeeds): graded simulations on the larger bed, data sets 1 and 2
      (`tb17_graded_sim`, 55420203, 55420204; simulated with one false multiplier
      for all months); real data, v4 accepted tokens (`tb17_v4_acc_graded`,
      55420205), to set beside `tb14_v4_acc`.
    - First graded simulation (data set 1, 12.6 h; `results/recovery_lemma_tb17_graded_sim.csv`):
      no divergences, R-hat at most 1.03, but the off-form table runs high in the
      middle. Truth 1 / 15 / 56 / 199 off-form lemmas at 50 / 300 / 500 / 630;
      estimate 7 (0-28) / 54 (16-105) / 128 (61-189) / 262 (187-333), so the
      interval misses the truth at 300 to 600 (it covers at 50 to 200 and at 630).
      The standard layout on the same parameters gave 17 (5-43) at 300 and covered
      everywhere. Error rates and the false stream are recovered (`e1` 0.051,
      `f0` -1.86 against -1.90, `f1` 0.26 against 0.3); the real-token rate is low
      (`r0` -2.17 against -1.90) and the spreads are barely pinned (`tau_off`
      0.2-3.5, `s_off` 0.6-2.7). One data set; the second was preempted and is
      still running. As it stands, dropping the infant anchor costs accuracy in the
      part of the table that matters most.
    - Graded fit of the real data (`tb17_v4_acc_graded`, 34 children, 14.5 h, no
      divergences, R-hat at most 1.05; `results/lemma_table_tb17_v4_acc_graded.csv`,
      `results/holdout_months_tb17_v4_acc_graded.csv`): off-form lemmas 215
      (191-241) at 50, 669 (620-722) at 300, 1,808 (1,658-1,961) at 630, against
      150 / 602 / 1,908 with the infant anchor. The low end goes up, not down.
      `tau_off` 4.5, `s_off` 2.15, `f1` 0.83, `e1` 0.072. It reads part of the
      infant tokens as real: at 9 to 11 months it expects 686 real off-form tokens
      of 2,461 seen and 425 known off-form lemmas over 21 children's months. With
      the sibling finding below, those are mostly other children's speech, so the
      graded layout turns sibling tokens into infant vocabulary. Not a candidate
      for the table on these data; it may be worth another look on single-child
      homes only.
  - **The false tokens that survive the checker are mostly other children**
    (2026-12-10). The verb-analysis session reported that at 12 months and under
    accepted verb tokens per recorded hour are 0.8 in single-child homes and 15.3 in
    homes with another child, and that in sibling homes a ticked and an unticked
    checklist verb are equally likely to have an accepted token. Checked here on all
    lemmas, with that export's `multi_child_home` flag (a tenth or more of child speech
    is another child in a voice-type rerun; known for 23 of the 34 children: 11
    single, 12 multi). Accepted child-labelled tokens per 100 tokens of other
    speakers, and the median number of lemmas with 2+ accepted tokens in a
    child-month:

    | months | single: per 100 | lemmas | multi: per 100 | lemmas |
    |---|---|---|---|---|
    | 11 and under | 0.20 | 2 | 3.25 | 34.5 |
    | 12 to 16 | 1.14 | 10.5 | 3.02 | 40 |
    | 17 to 19 | 2.74 | 19 | 4.18 | 86 |
    | 20 to 22 | 8.27 | 68 | 5.64 | 78.5 |
    | 23 to 26 | 10.83 | 127 | 8.22 | 124 |

    Off-form lemmas with 2+ tokens at 17 to 19 months: 5.5 against 20.5. The fitted
    per-child false-rate offset `u` has median -0.73 in single-child homes and 0.55 in
    multi-child homes (a factor of 3.6; the infant rates differ by 16).
    - So in single-child homes the checker leaves almost nothing in infancy: it
      removes adult speech well. What it cannot remove is another child's speech
      labelled as this child's, because that is child speech.
    - This breaks the false-token stream's assumptions where it matters. A
      sibling's words are a child's words (easy ones, CDI words included), not a
      sample of adult speech; their rate follows the sibling's talking, not the
      target child's age; and they look exactly like knowledge. The low end of the
      table, the unticked CDI words with tokens, and the steep age trend of the
      false rate can all come from this.
    - Runs: the `tb14_v4_acc` model on the 11 single-child homes
      (`tb18_v4_acc_single`, 55439627) and on the 12 multi-child homes
      (`tb18_v4_acc_multi`, 55439628); code copy `~/vocab-correct-tb18`, 02dd018,
      new setting `LEMMA_KIDS`. If sibling speech drives the low end, the
      single-child table should come down toward the outside checks and the
      multi-child table should not.
    - The flag is from voice types, not from the family registry, and 11 children
      have none. A registry-based sibling indicator would be better.
  - **Single-child and multi-child homes fitted separately** (collected 2026-12-10;
    `fits/lemma_tb18/`, `results/lemma_table_tb18_v4_acc_{single,multi}.csv`; both
    converged, R-hat at most 1.06, no divergences). Off-form lemmas with 90% intervals:

    | fit | children | 50 | 300 | 630 | `s_off` | `tau_off` | `e1` | `f1` |
    |---|---|---|---|---|---|---|---|---|
    | all (`tb14_v4_acc`) | 34 | 150 (131-172) | 602 (565-641) | 1,908 | 1.83 | 3.9 | 0.073 | 0.54 |
    | multi-child | 12 | 145 (116-179) | 549 (477-626) | 1,705 | 1.73 | 4.6 | 0.075 | 0.18 |
    | single-child | 11 | 66 (44-95) | 437 (358-515) | 1,962 | 0.91 | 3.4 | 0.049 | 1.40 |
    | Speechome | 1 | 11 | 164 | | | | | |
    | Mayor & Plunkett | | 6 | 186 | 1,216 | | | | |

    - As predicted, the low end comes down in single-child homes (66 against 145)
      and not in multi-child homes. The child-by-word spread falls to 0.91 (0.64 to
      1.20), the on-form value. The one-off miss rate falls from 0.075 to 0.049 and
      the false-yes rate from 0.012 to 0.0065: in multi-child homes a sibling's
      tokens of unticked words read as words the parent missed.
    - It is still 6 times the Speechome child at 50 and 2.5 times at 300.
    - The single-child fit's false stream is not believable: `f1` = 1.40, the false
      rate per other-speaker token growing 4 times per 6 months (prior
      normal(0.3, 0.5)), `alpha_f` 0.40. It joins a near-zero infant rate to a false
      share of 35 to 45% of tokens at 20 to 26 months, and beyond the children's
      windows it predicts 3 times more false tokens than there are tokens
      (`results/holdout_months_tb18_v4_acc_single.csv`). Within the fitted months and
      the held-out months 12 to 16 the totals fit (0.67 to 1.06 of expected). So in
      these homes the split between false and real tokens after 17 months is set by
      the model's shape, not by data, and the table depends on it. The human
      validation of the checker at 18 months and over would pin it.
    - `tb14_v4_all` (all child-labelled tokens, 34 children) did not converge: 471
      divergences, R-hat 1.77. Not used.
  - **Single-child homes with the false rate held flat across age** (Mike,
    2026-12-10: "Yes, refit flat"). New setting `LEMMA_F1_PRIOR` (default the old
    normal(0.3, 0.5)); "0,0.02" makes the false rate per other-speaker token the same
    at every age, so the infant months set its level and nearly every later token in
    these homes is the child's. Run `tb19_v4_acc_single_flat` (55487987; code copy
    `~/vocab-correct-tb19`, d4cb4d8), to set beside `tb18_v4_acc_single`. This is one
    end of a range, not a belief: misattribution may well rise once a child talks.
    - Result (5.3 h, no divergences, R-hat at most 1.06 on `sigma_psi`, least ESS
      54; `results/lemma_table_tb19_v4_acc_single_flat.csv`,
      `results/holdout_months_tb19_v4_acc_single_flat.csv`). **The data overrode
      the prior**: `f1` 0.34 (0.31-0.38) against normal(0, 0.02), about 17 prior
      SDs out, so this is a flatter fit, not a flat one (the free fit had 1.40).
      Off-form lemmas 152 (126-181) at 50, 801 (739-868) at 300, 2,722 at 630,
      against 66 / 437 / 1,962 free: fewer tokens called false means more words
      known, at the low end too (`s_off` 1.39 against 0.91). It also describes the
      tokens badly: it expects 2 to 10 times the tokens seen before 20 months and
      about half of those seen from 27 months. Rejected as a description.
  - **Tokens of words the parent did not tick, without the model** (2026-12-11;
    `results/unticked_token_rates_v4_acc.csv`,
    `results/unticked_token_rates_by_class_v4_acc_single.csv`). For each transcript
    month, on-form lemmas split by the parent's answer on the next CDI at or after
    the month (median gap 1 month); accepted child-labelled tokens per 100
    other-speaker tokens of the same lemmas. Single-child homes, unticked: 0.17
    (11 months and under), 0.74 (12-16), 1.26 (17-19), 3.05 (20-22), 4.75 (23-26),
    6.90 (27+). Ticked: 3.2, 8.4, 9.0, 15.5, 15.9, 21.7. Multi-child homes,
    unticked: 3.5, 3.1, 3.5, 4.0, 5.0, 6.0 (nearly flat, as sibling speech would
    be).
    - The rise in single-child homes from infancy to 23-26 months is 1.29 log
      units per six months, which is the free fit's `f1` (1.40). So that slope is
      in the counts, not a product of the model's shape. An earlier entry called
      the free single-child fit's false stream not believable; that holds only for
      its extrapolation past the fitted months.
    - Not only function words: at 20 months and up the unticked rate is 6.5 for
      nouns, 5.5 for predicates, 3.8 for function words (which carry two thirds of
      the unticked tokens), against 24, 18 and 13 ticked. By type, 1.7% of unticked
      noun lemmas have 2+ tokens in a month against 14.9% of ticked ones.
    - A 5% one-off miss rate accounts for roughly 1.2 of the 6.5 for nouns. The rest
      is one of: words the child says and the parent does not report (misses far
      above 5%, or repetition of an adult's word that a parent does not count),
      or other people's speech attributed to the child at a rate that grows as the
      child talks. The counts cannot tell these apart; the checker's human
      validation by age could. The table falls if they are false (66 at 50) and
      rises if they are the child's (152 or more).
  - **Stock-take of the low end (2026-12-11), with per-child curves**
    (`scripts/19_child_curves.R`; figures of real children in `figs/children/`,
    git-ignored).
    - Transcripts against the checklist, without the model: at administrations with
      50 or fewer lemmas ticked, the number of off-form lemmas with 2+ accepted
      tokens so far is 9.5 at the median in single-child homes (28 administrations,
      10 children; quartiles 4 and 19), 43 in multi-child homes (33, 12 children),
      7.5 where the home is not known (20, 9 children). At 51-150 ticked: 48, 115,
      59. At 151-400: 152, 168, 176. Over 400: 273 and 223. These counts are neither
      a floor nor a ceiling (recordings sample the child's speech; some tokens are
      false), but in single-child homes they sit well under the table at every
      score.
    - What the single-child table's 66 at a score of 50 is made of: with every lemma
      at its median difficulty the count is 19 (201 at 300, 1,520 at 630); with the
      lemma deviations at their prior it is 62. Posterior medians of the deviations
      have SD 0.36 against a prior of 1, so most lemmas are barely informed and the
      table is close to the prior version. About 45 of the 66 are therefore the
      lower tail of a normal distribution of difficulty (`tau_off` 3.4) spread over
      3,041 nouns and 1,526 predicates, not lemmas the data pick out. In the
      34-child fit the same split is 93 of 150.
    - The lemmas the single-child fit does pick out at a score of 50 are plausible:
      interjections (oh, yeah, okay, wow, whoa), number words, and variants of
      checklist words (doggie, phone, yummy). Some of these an outside count may not
      treat as extra words.
    - Not yet tested: a difficulty distribution with a heavier tail or two groups,
      so that a few very easy off-form lemmas do not set the spread for all 5,080.
      The informed prior on `tau_off` did not hold (2.9 against 1.55), which is what
      a few outlying easy lemmas under a normal would do.
    - The middle of the table has no support from outside either: 437 (single) to
      602 (all) at 300, against 164 (Speechome), 186 (Mayor & Plunkett) and this
      project's own rate-mixing first look, 170 (73-408) at a mean score of 297.
    - Figures reworked at Mike's request (2026-12-11): three panels on linear axes
      (checklist curves, modelled total, off-form against on-form) and a second
      file of stacked areas for the six children with most accepted tokens (on-form;
      off-form with 2+ tokens so far; off-form with none). Model curves stop a
      month after the last CDI. Read off the single-child figures: the transcript
      counts run at roughly half the on-form count across the range and the table
      at two to three times that; by 25 to 30 months about half of a child's
      modelled vocabulary is off-form lemmas with no accepted token.
  - **Model-free table by score band** (Mike, 2026-12-11; `admin_pair_table()`,
    `scripts/20_rate_mixing_bands.R`, `results/rate_mixing_bands_v4_acc.csv` and
    `_rates.csv`). Rate mixing around each CDI (its month and one either side),
    v4 accepted tokens, three frequency bins, administrations pooled by score;
    90% intervals resample children. Two baselines for the false-token rate.
    Single-child homes (28, 12, 8, 10, 10 administrations), off-form lemmas per
    administration at mean ticked 20 / 89 / 223 / 363 / 520:
    - baseline = unticked checklist lemmas around the same CDI: 13 (8-23), 30
      (20-195), 42 (20-108), 83 (29-226), 244 (63-806);
    - baseline = the same children's infant months: 68 (47-124), 311 (222-440),
      793 (560-920), 818 (654-1,390), 1,587 (1,342-1,922);
    - the single-child model table at those scores: about 120 at 89, 314, 563,
      1,023 (66 at 50).
    - The infant baseline also says how many unticked checklist lemmas the child
      says: 25, 65, 142, 95, 61 per administration. At a mean of 20 ticked that
      would mean parents report under half of the checklist words their child
      says. Either that is so, or the false-token rate rises once the child talks
      and the infant months do not give its level. The unticked baseline is the
      opposite bound: it counts every token of an unticked word as false, and the
      estimate leans low besides (49% of off-form pairs have no other-speaker
      token and count as unknown; negative shares are zero).
    - The reason the first number is small: off-form lemmas get no more
      child-labelled tokens per other-speaker token than unticked checklist lemmas
      do, except among the most frequent lemmas (single-child homes, 0-50 band:
      0.59 against 1.86 per 100 for lemmas other speakers say under 50 times,
      1.87 against 0.67 for those said 200+ times; ticked 24.5 and 8.2).
    - All 34 children, unticked baseline: 2, 17, 25, 71, 136 at mean ticked 19,
      94, 223, 369, 533 (model table 240, 470, 738, 1,195 from 94 up).
    - So the outside checks (11 and 164; 6, 186, 1,216) lie between the two
      baselines, nearer the unticked one, and the model sits two to four times
      above the unticked-baseline estimate at every score. What separates the
      readings is one quantity: how many tokens of unticked words are the child's.
  - **Checklist against transcripts, word by word** (exploratory, 2026-12-11;
    `scripts/21_cdi_vs_transcripts.R`, figures `figs/cdi_vs_transcripts_*.png`).
    At each CDI a lemma is ticked and/or heard (2+ accepted tokens so far);
    administrations grouped by age and by other-speaker tokens recorded so far;
    homes with no known other child (22 children).
    - Lemmas per administration, less / more recorded. 16 months and under: ticked
      and heard 1 / 10, ticked not heard 7 / 19, heard not ticked 11 / 34, off-form
      heard 6 / 29. 17 to 21: 20 / 68, 67 / 68, 44 / 83, 34 / 116. 22 to 26: 62 /
      130, 151 / 106, 70 / 84, 77 / 165. 27 and up: 185 / 278, 197 / 163, 73 / 39,
      190 / 321. So before 22 months more checklist lemmas are heard without a
      tick than with one, and a third to two thirds of ticked lemmas are never
      heard.
    - Heard far more often than ticked: the most frequent function words (that,
      this, it, a, the, be, do, can, I, you, here), plus no, look, go, want. These
      are also the most frequent words of other speakers, so this is what
      misattributed speech would look like; it is also where parents' ticks are
      least reliable. The counts do not separate the two.
    - Ticked but never heard is partly a matching fault: 17 checklist lemmas have
      no token from any speaker in any child's recordings (uhoh, nightnight,
      icecream, choochoo, quackquack, woofwoof, baabaa, yumyum, pattycake,
      teddybear, bellybutton, greenbean, cockadoodledoo, hafta, lemme, glasses,
      scissors). The transcripts carry them as separate words, and several of the
      pieces are off-form lemmas with many accepted tokens (oh 6,781, uh 2,605,
      let 1,884, boo 863, cream 577, doo 458, bow 440, ba 418). Some of these are
      among the off-form lemmas the fits rate easiest. Not yet fixed: it needs
      counts with these items joined before lemmatising (transcripts session) or
      a mapping of the pieces.
    - Off-form lemmas heard most: interjections (yeah, okay, oh, uh, wow, whoa,
      hey, yay, mm), number words, and know, come, right, ready, again.
  - **Matching fixes (Mike, 2026-12-11: "let's start with the matching")**. Two
    faults, two mechanisms, both off by default so earlier fits rebuild unchanged.
    - *One checklist word counted as several lemmas, or its variant counted
      off-form.* `data-raw/lemma_merges.csv` (38 rows) folds variants into one
      lemma: the asterisk items (mommy, daddy, grandma, grandpa families), items
      mapped to two lemmas (baa/baabaa, choo/choochoo, ...), off-form variants of
      checklist words (phone, bike, fridge, television, doggie, ducky, teddy, ...).
      `merge_lexicon()`, `load_babyview(merges = )`, switched on with
      `LEMMA_MERGES=data-raw/lemma_merges.csv` in scripts 10, 20, 21; a fit records
      the file and `lemma_data_of()` reuses it. On-form lemmas 657 -> 635, off-form
      5,080 -> 5,064. The merges move 1,340 accepted off-form tokens to a checklist
      lemma (0.9% of accepted off-form tokens).
      - **yeah, yep and nope stay separate from yes and no (Mike, 2026-12-11:
        "let's keep yeah separate")**. They were the bulk of a first draft of the
        table (15,566 accepted tokens of "yeah"). They remain off-form lemmas.
    - *Checklist items the transcripts write as two words.*
      `data-raw/token_joins.csv` (33 rows) and `--joins` in
      `scripts/export_babyview_counts.py`: a run of consecutive tokens of one
      speaker that spells an item counts as one token of its lemma ("uh oh",
      "ice cream", "night night", "belly button", "let me" -> lemme, "have to" ->
      hafta, ...), hyphen tokens skipped, longest run wins; three single forms
      keep their own lemma (glasses, scissors, pants). A joined child token takes
      the lowest checker score of its pieces. Tested (`tests/test_export.py`).
    - **Export v6** = the v4 token table exported again with the joins (ccn2,
      `/data2/mcfrank/vocab_correct/v6`, `run_v6.sh`; counts in
      `data/babyview_v6/`, git-ignored). Same 11,616,033 token rows as v4; 42,566
      tokens made by joins (hafta 14,566, lemme 9,592, icecream 2,478, pants 2,390,
      yumyum 2,146, choochoo 1,777, quackquack 1,634, uhoh 1,517, ...). Of the 17
      checklist lemmas with no token in v4, 16 now have tokens from both sides
      (accepted child tokens: hafta 452 from 24 children, icecream 433, lemme 338,
      choochoo 264, yumyum 241, quackquack 132, glasses 128, uhoh 120, ...);
      cockadoodledoo still has none (the transcripts must spell it another way).
      - Judgment to check: "have to" and "let me" now count as hafta and lemme and
        no longer as have / to / let (accepted child tokens: have 4,772 -> 4,201,
        to 11,407 -> 10,800, let 1,884 -> 1,454). The form lists them as one item,
        but a parent may tick "have" for "I have to".
      - Mistake, repaired: the re-export was first launched in the existing `v5`
        folder on ccn2 (the imitation-proxy build). No token table or count folder
        there was touched; its run script and export script were restored and a
        note left in the folder; its `DONE` and `run.log` were overwritten and are
        lost. The local `data/babyview_v5/` was rebuilt from the saved copies.
    - Effect on the model-free summaries (v6 with merges against v4 without; homes
      with no known other child): ticked-not-heard lemmas per administration fall
      by 4 to 19 (17 to 21 months, less recorded: 67 -> 55; 27 and up: 197 -> 178
      and 163 -> 145); off-form lemmas heard barely move. The model-free table
      moves within its noise, partly because merged families lower the scores and
      shift administrations between bands (`results/rate_mixing_bands_v6_acc_merged.csv`;
      one child, unticked baseline: 13, 17, 98, 119, 76; infant baseline: 110, 585,
      662, 1,036, 1,487). So the matching fault was real but small, and it is not
      what inflates the low end. **No model refit on v6 yet** (Mike, 2026-12-11:
      think about the difficulty distribution first).
    - Per-child version of the ticked/heard counts:
      `figs/children/cdi_vs_transcripts_children_merged.png` (script 21).
  - **Where the off-form mass sits, and a screen of difficulty-distribution shapes
    (Mike, 2026-12-11: think about the form of the difficulty estimator before
    refitting; hypothesis: "LOTS of low-frequency words" at non-zero probability).**
    Single-child fit `tb18_v4_acc_single`; per-child posterior probabilities from
    100 draws (`scripts/16_child_posterior.R`, Sherlock job 55551134); four-panel
    figures for a low- and a high-score child in `figs/children/`.
    - Off-form lemmas in four groups by evidence (the child has 2+ accepted tokens;
      1 token; none, but another child has 2+; no child has 2+). The last group is
      about 3,500 to 3,800 of the 5,080 lemmas for every child. Its mean probability
      of being known is 0.02 to 0.04 for the children with under 300 ticked and 0.26
      for the highest-scoring child, where it supplies about half of the off-form
      total. So the hypothesis holds at the top of the table and not at the bottom.
    - Exploratory screen (scratch scripts, not in the repo): everything but the
      off-form difficulties held at the fit's point values; each lemma's difficulty
      likelihood computed on a grid from all children's tokens; hyperparameters of a
      difficulty prior then fitted by marginal likelihood. With the model's own
      normal prior it gives sd 3.10 and 51 / 382 / 1,891 off-form at 50 / 300 / 630
      (the fit: 3.44 and 66 / 437 / 1,962), so it is a usable screen, about 20% low.
      - At score 50, 40 of the 51 come from the 674 lemmas that 2+ children have 2+
        tokens of, and 5 from the 3,186 lemmas with no accepted token from any child.
      - Shape: a Student-t residual converges to the normal (df in the thousands);
        a two-piece normal is nearly symmetric (2.74 easier side, 3.76 harder side,
        log-likelihood +0.6). **The data do not ask for heavy or skewed tails.** This
        retracts the "leading candidate" of the stock-take above. (A two-group
        mixture collapsed to a spike narrower than the grid; not interpretable.)
      - Mean function: adding the CHILDES child-to-input token ratio under 36 months,
        a number-word indicator and an interjection indicator raises the
        log-likelihood by 267 for 3 parameters and cuts the residual sd from 3.10 to
        1.94 (number words 6.0 easier, interjections 1.3, ratio 2.6 per sd). The
        table does not fall: 52 / 431 / 2,069. Fewer lemmas carry the mass (80% of
        it at score 50 on 237 lemmas instead of 307).
    - Reading: sharper difficulties make panel 4 sparser but do not lower the
      totals. At the top the total is the mean function extrapolated to lemmas the
      transcripts say almost nothing about. Not yet tested in Stan; no refit run.
  - **Predictor suite for off-form difficulty, after Braginsky et al. (2019) (Mike,
    2026-12-11: "we'd want concreteness, MLU, and number of phonemes at least";
    the three above "sound good too").**
    - Correction: the fits since `tb14` (`tb14_v4_acc`, `tb18_*`, `tb19_*`) were run
      without `LEMMA_AOA`, so their off-form difficulty has only a class intercept and
      a frequency slope per class; the rated age of acquisition is not in them.
    - `data/difficulty_predictors.csv` (`data-raw/build_predictors.R`), one row per
      lexicon lemma: concreteness (Brysbaert et al., 2014), phonemes (CMU dictionary
      0.7b, first pronunciation; Braginsky et al. used eSpeak), and from CHILDES
      (`scripts/22_pull_childes_mlu.R`, `data/childes_lemma_mlu.csv`) the mean length
      of the utterances a lemma occurs in and its counts as the only and as the last
      word. Off-form coverage: concreteness 4,448 of 5,080, phonemes 4,593, MLU
      5,052; all three 4,317. Not used here: babiness (norms cover few words),
      valence, arousal, and the newer manuscript's sensorimotor, morphological and
      distributional predictors.
    - Screen as above (single-child fit, normal residual, main effects, predictors
      standardised over off-form lemmas, missing values imputed from class and
      frequency). Log-likelihood gain over class + frequency (-1,743.7, residual sd
      3.10), residual sd, and off-form at 50 / 300 / 630:
      - rated AoA alone: +38; 2.92; 51 / 377 / 1,883
      - concreteness, phonemes, MLU: +231; 2.12; 53 / 450 / 2,156 (per sd:
        concreteness 2.0 easier, MLU 1.8 harder, phonemes 0.5 harder; the signs of
        the paper)
      - with solo and final frequency: +246; 2.02; 52 / 442 / 2,188 (solo 0.6
        easier, final 0)
      - rated AoA on top of those five: +5 more
      - child-to-input ratio, number, interjection alone: +267; 1.94; 52 / 431 / 2,069
      - all nine: +339; 1.63; 52 / 450 / 2,217 (concreteness 1.0, MLU 0.9, phonemes
        0.3, solo 0.35, ratio 1.6, number 4.6, interjection 0.5, rated AoA 0.2)
      - concreteness and MLU by class on top: +6 for 6 parameters
    - Reading: the suite halves the unexplained spread and concentrates the mass
      (80% of it at score 50 on 212 lemmas, from 307), but the totals do not fall;
      the middle and top rise by about 15% (at 630, lemmas with no accepted token
      from any child: 775 -> 922). Rated AoA adds almost nothing once the five are
      in. The screen holds abilities and token rates at the fit's values; the Stan
      model still takes one predictor only.
  - **What the top end is doing: four checks (Mike, 2026-12-11).** Single-child
    homes, export v6 with merges unless noted. Scratch scripts except script 23.
    - The model against the outside checks, as a ratio: 6 to 11 at score 50 (66
      against 6 to 11), 2.3 to 2.7 at 300 (437 against 164 to 186), 1.6 at 630
      (1,962 against 1,216). Proportionally the top is the least inflated.
    - Raw transcripts: off-form lemmas with 2+ accepted tokens so far, mean per
      administration by score band (mean ticked 15 / 95 / 233 / 375 / 538): 14 /
      90 / 102 / 159 / 414. The model table is 2.5 to 4 times this from 233 up.
    - Rated AoA, no transcripts: within an administration, tick ~ log rated AoA
      (+ log frequency) over checklist lemmas, summed over the 4,121 rated off-form
      lemmas: 22 / 126 / 402 / 915 / 2,109 (with frequency 11 / 101 / 380 / 888 /
      1,699). Above the model in the middle. Not decisive: checklist words were
      chosen because children say them early, so it leans high, and near ceiling
      the slope is barely identified.
    - CHILDES paths (`scripts/23_childes_paths.R`, `results/childes_paths*.csv`):
      48 target children with 20,000+ lexicon tokens, human transcripts; off-form
      lemmas produced (2+ tokens so far) when checklist lemmas produced pass 50 /
      100 / 200 / 300 / 400 / 500 / 550: median 19 / 42 / 107 / 208 / 376 / 765
      (10 children) / 1,218 (2 children). Close to Speechome and Mayor & Plunkett.
      **But a random sample of adult speech traces nearly the same path** (CHILDES
      input: 11 / 32 / 94 / 183 / 327 / 585 / 815; BabyView other speakers: 11 / 33
      / 109 / 222 / 401 / 734 / 1,040), and so do BabyView children's accepted
      tokens (24 / 52 / 125 / 242 / 382). The path is mostly a property of word
      frequencies, so it cannot tell real vocabulary from sampling; it does show
      that BabyView accepted tokens have the on/off mix of CHILDES child speech.
    - Richness calibrated on the checklist: Chao1 (types + singletons^2 / (2 x
      doubletons)) on a child's accepted tokens, off-form, times ticked / Chao1 of
      the on-form lemmas, for the nine children with 3,000+ tokens against the
      model's per-child off-form total. Six children with 164 to 508 ticked:
      ratio to the model 0.76 to 1.12 (median 0.98). Three with 593 to 613 ticked:
      0.49, 0.58, 0.83 (870 to 1,590 off-form against 1,770 to 1,910).
    - Reading: up to about 500 ticked the model's totals are what the token counts
      themselves imply once coverage is corrected with the checklist, so the gap to
      Speechome and Mayor & Plunkett there is in the accepted tokens (false tokens
      on unknown words, or the outside numbers are low), not in the prior. At the
      top the model is 1.2 to 2 times the calibrated figure. Likely cause, not yet
      tested: the checklist is at ceiling, so ability above about 590 ticked is
      barely constrained (model ability at 550 / 600 / 630: 2.5 / 3.5 / 4.5) and
      rare words give no tokens to restrain it.
  - **Checklist-calibrated richness, built out (2026-12-11): it does not settle the
    top; the answer is set by the share of accepted tokens that are false.**
    `R/richness.R` (`chao1()`, `split_half()`, `calibrated_richness()`, tested),
    `scripts/24_richness_table.R`, `results/richness_bands_v6_acc.csv`,
    `admin_pair_table(since = )` for tokens-so-far. Off-form Chao1 on tokens from 12
    months to the CDI month, times ticked / Chao1 of the ticked lemmas. False tokens
    are handled by taking the expected numbers of lemmas seen, seen once and seen
    twice off the observed ones before Chao1. Administrations with 2,000+ accepted
    tokens and 20+ ticked; rows need 3+ children; export v6 with merges.
    - Single-child homes, by band (mean ticked 109 / 227 / 379 / 498 / 578; children
      4 / 5 / 6 / 3 / 3). Off-form lemmas:

      | assumption about false tokens | 109 | 227 | 379 | 498 | 578 |
      |---|---|---|---|---|---|
      | every accepted token real | 424 | 633 | 742 | 1,010 | 1,130 |
      | infant-month rate (3-9% of tokens) | 253 | 363 | 533 | 740 | 886 |
      | 13% of tokens false | 122 | 239 | 267 | 352 | 406 |
      | 29% of tokens false | 17 | 46 | 51 | 65 | 83 |
      | counted, 2+ tokens so far | 135 | 135 | 214 | 395 | 432 |
      | model table (`tb18_v4_acc_single`) | 150 | 320 | 595 | 925 | 1,370 |

      90% intervals over children are about +-25% (in the csv). 13% and 29% are the
      ends of the first human check of accepted tokens at 18+ months (precision 0.71
      to 0.87), spread over lemmas like other speakers' tokens. That spread is what
      the infant months show: 0.18 / 0.22 / 0.19 false tokens per 100 other-speaker
      tokens for rare / middle / common lemmas.
    - Why it is so sensitive: misattributed speech lands mostly as single tokens on
      rare lemmas, and the singletons are what Chao1 extrapolates from. A long tail of
      real rare words and a sprinkle of other people's speech look the same in the
      counts. The model reads the same tail through its difficulty prior.
    - Other versions: split-half capture-recapture, every token real: 336 / 447 / 612
      / 873 / 972. Calibrating within three frequency bands (rare ticked lemmas stand
      in for rare off-form ones) raises every-token-real to 480 / 1,216 / 1,000 /
      1,305 / 1,379; noisy below 300 ticked. False tokens at the rate of unticked
      checklist lemmas remove everything (rare unticked checklist lemmas get at
      least as many child-labelled tokens per other-speaker token as rare off-form
      lemmas): not a usable baseline. In homes with other children the infant rate
      also removes everything (sibling speech), so the method is for single-child
      homes only.
    - Checklist lemmas with 2+ accepted tokens so far, same bands: 180 / 199 / 287 /
      381 / 398, of which ticked 73 / 125 / 220 / 338 / 385. At 109 ticked the
      transcripts credit 107 checklist lemmas the parent did not tick. In the 0-50
      band (9 children, none from single-child homes; mean ticked 31): 175 checklist
      lemmas with 2+ tokens (20 ticked) and 130 off-form. So there is a layer of
      100 to 200 lemma types with 2+ accepted tokens at every score that is not the
      child's vocabulary as the parent reports it.
    - **Correction to the entry above.** Its calibration divided by Chao1 of all
      checklist lemmas, ticked or not, which takes every lemma found on an unticked
      word as false and scales off-form by the same share. The agreement with the
      model up to 500 ticked holds under that assumption only. With every token
      real, per-child richness over the fit's off-form total is 1.8 to 3.4 (3
      children, 300 or fewer ticked), 0.9 to 1.3 (3 children, 301-550), 0.5 to 0.9
      (3 children, 551+).
    - Reading: token-based estimates rise about 3 times from 109 to 578 ticked; the
      model rises 9 times and the outside checks more. The model is below
      every-token-real at the bottom and above it at the top, so at the top it
      credits more than the most generous reading of the tokens (Chao1 is a lower
      bound, so this is suggestive, not proof). No token-based estimate can pin the
      table until the false share is known by age and by how often the lemma was
      caught. The decisive measurement is small: for the three highest- and three
      lowest-scoring single-child-home children, hand-check off-form lemmas with
      exactly one or two accepted tokens (about 50 per child) for whether the child
      said the word.
  - **Hand-check of the rare tail requested (Mike approved, 2026-12-11).**
    `scripts/25_handcheck_sample.R` draws, for the three lowest- and three
    highest-scoring single-child-home children at their last CDI (2,000+ accepted
    tokens; mean ticked 207 and 578), lemmas with exactly one or two accepted
    tokens from 12 months to that CDI: 50 off-form, up to 20 ticked and up to 20
    unticked checklist lemmas per child. 507 lemmas, 661 tokens (300 off-form, 118
    ticked, 89 unticked). The sample has child ids and stays in the git-ignored
    export folder. Sent to the transcripts session, which decides how it is checked
    under its own data rules. Asked back, aggregates only: per token, whether the
    target child said the word, said something else, another speaker said it, or
    unclear, by score group x lemma group x one or two tokens. Ticked lemmas are the
    benchmark. Supersedes the open request for precision by age and home type.
  - **Reply from the transcripts session (2026-12-11): the hand-check needs a human
    listener and Mike's go-ahead; existing codes put single-child homes at 7% false.**
    - It cannot be done by that session (no reading or listening; a second model
      pass would not be independent of the judge). It is a listening batch for a lab
      coder, about 1.6 times the size of batch 4 (377 clips); the 378 off-form
      tokens alone are about one batch 4. Our token table is on the 2026.2 corrected
      labels, so the sampled tokens can be located as they are. The coders' columns
      map onto the four verdicts; "immediately repeats an adult" would be a new
      column.
    - Existing codes (first coder, as reported): accepted words at 18+ months are
      93% true in single-child homes and 79% in homes with other children; at 12 to
      18 months in single-child homes 31 of 37, with 5 of the 6 errors the target
      child saying something else. Coders agree well at 18+ (kappa 0.86) and poorly
      on accepted words at 12 to 18 months (0.29). By how many accepted tokens of
      the lemma the child has within 3 months: true in 4 of 5 (0-1 tokens), 17 of 20
      (2-4), 26 of 34 (5-19), 81 of 90 (20+), all homes pooled: no trend, but 25
      clips in the rare bins cannot tell 13% false from 29%.
    - So the right row of the richness table for single-child homes is about 7%
      false, not 13 to 29% (that range pooled the home types). Added as `s07`: 205 /
      369 / 418 / 544 / 625 off-form lemmas at 109 / 227 / 379 / 498 / 578 ticked
      (90% intervals about +-20%), against the model table's 150 / 320 / 595 / 925 /
      1,370. If precision in the rare tail is the same 93%, the model is at or below
      the tokens up to about 230 ticked and 1.4 to 2.2 times above them from 380 up.
      Still open: precision for one- and two-token off-form lemmas specifically, and
      Chao1 being a lower bound.
    - Hand-check batch drawn (transcripts session, 2026-12-11; not yet coded,
      waiting for Mike to ask a coder). All 578 sample rows resolved to their 661
      tokens in 487 recordings (the v4 token table matched the hand-off table row
      by row). Audio, 5 s each side, coder blind to score and word group; 100 clips
      double-coded; a `repeats_adult` column added. Results to come as the agreed
      aggregates plus age band x word group and age band x score group.
    - **Hand-check results (transcripts session, 2026-12-17; drafted with Claude
      Opus 5.5).** Of 661 tokens of lemmas with one or two accepted tokens, the
      target child said the word in 494 (75%, 71-78%). The speaker is right in 97%;
      the error is the word (babble 70, another word 54). Share said: off-form 75%,
      ticked 82%, unticked 66%; high-scoring children 83%, low 68%; one token 71%,
      two 79%; age 12-17 54% (almost all low-group), 18-23 73%, 24-29 77%, 30+ 89%.
      An adult said the word just before in 23% of the true tokens. Coders agree
      poorly (kappa 0.47 between coders, n 89): the share is 64% if both must agree,
      84% if either. Aggregates in `data/handcheck_units.csv` (child x lemma units:
      seen once, kept; seen twice, any and both kept, by score and word group).
    - Used in `checked_richness()` (`R/richness.R`): singletons and doubletons are
      thinned by these rates, on the ticked and the off-form side each with its own
      rates, lemmas with 3+ tokens taken as real. Pooled rates: seen once kept 0.71
      (ticked) and 0.72 (off-form); seen twice, both kept 0.80 and 0.67.
    - **Result: almost no change from "every token real"**, because rare ticked
      tokens are wrong as often as rare off-form ones, so the calibration factor
      rises as much as the off-form count falls. Single-child homes, at 109 / 227 /
      379 / 498 / 578 ticked: `hc_all` 400 / 590 / 709 / 976 / 1,092 (`none` 424 /
      633 / 742 / 1,010 / 1,130). Low-group rates, high-group rates and the two coder
      scalings stay within -10% / +7% of `hc_all`. The model table (tb14) at those
      scores is about 300 / 540 / 840 / 1,160 / 1,550: the tokens sit above it at the
      bottom, a little below in the middle and about 30% below at the top.
    - So the `s07` / `s13` / `s29` rows were the wrong model of error: they put all
      false tokens on lemmas the child does not say, spread like adult speech. The
      hand check shows errors land on known and unknown lemmas alike.
    - What is left at the top: Chao1's missed share is calibrated on ticked lemmas,
      which are commoner than off-form ones, so the off-form figure still leans low.
      The gap at 578 ticked (1,092 against about 1,550) is within what that could
      do; the check does not settle it. The rates come from six children at their
      last CDI and are applied to every CDI and, in the table, to the other home
      groups too (those rows are not backed by this check).
  - **Predictor suite in the model (Mike, 2026-12-11: "should go in the model";
    code only, no fit yet).** `stan/vocab_lemma_conv.stan` takes a matrix `X_off`
    (off-form lemmas x P predictors) with coefficients `g_off ~ normal(0,
    g_off_sd)`, added to off-form difficulty beside the class intercept, the
    frequency slope and the old single rating term (`x_off`, `g_aoa`, left as it
    was). P = 0 is the old model. The fast memory layout is kept (stanc --O1: the
    same four small vectors array-of-structs before and after).
    - `R/predictors.R`, `add_predictors()`: the eight from the screen. concreteness,
      phonemes, log MLU, log share of utterances where the lemma is alone / last,
      log CHILDES child-to-adult token ratio: mean 0, sd 1 over off-form lemmas,
      missing values imputed from class and log frequency. number and interjection:
      0 / 1 (31 and 130 off-form lemmas). No rated AoA (it added +5 log-likelihood
      on top of these in the screen).
    - Settings in `scripts/10_fit_lemma.R`: `LEMMA_PREDICTORS` (the predictor file),
      `LEMMA_PRED_COLS` (a subset), `LEMMA_G_OFF_SD` (3), `LEMMA_SIM_G_OFF`
      (simulated coefficients). The summary keeps the file and names, and
      `lemma_data_of()`, `lemma_rows()` and `simulate_rates()` use them.
      `vocab_lemma_miss.stan` is not changed.
    - Prior sd 3 on a logit scale: the screen's coefficients were up to 2.6 per sd
      for the continuous predictors and -4.6 to -6 for number words.
    - Next: recovery on the larger bed (500 off-form lemmas, so about 3 number words
      and 13 interjections: those two coefficients will be loose there), then, only
      when Mike says so, the real data on export v6 with merges.
    - **Real fits submitted (Mike, 2026-12-17: "Yes, fit it"; drafted with Claude Opus
      5.5).** Code copy `~/vocab-correct-tb21` (tb20 with its compiled model; R,
      scripts and data checksums match the laptop at 7983f63) plus export v6 and
      `data-raw/lemma_merges.csv`. Single-child homes (11), accepted tokens
      (`n_s50,n_s80`), the same settings as `tb18_v4_acc_single` (500 +
      500, depth 8, `owners`). Two fits, so the predictors' effect is not mixed up
      with the move to v6 and merges: `tb21_v6_single_pred` (56181916) and
      `tb21_v6_single_base` (56181917, no predictors), both after a smoke test
      (56181915, 30 + 20).
    - **Results (collected 2026-12-17; drafted with Claude Opus 5.5).** Both ran
      about 3.6 h, no divergences, no treedepth hits. Tables in
      `results/lemma_table_tb21_v6_single_{pred,base}.csv`, summaries in
      `fits/lemma_tb21_{pred,base}/` (git-ignored).
      - With predictors: converged (R-hat at most 1.06, min bulk ESS 61, on the
        false-token shape `alpha_f`). Coefficients per sd (90%): concreteness -1.15
        (-1.40, -0.93), phonemes 0.79 (0.60, 0.99), MLU 1.26 (1.01, 1.55), solo
        -0.49 (-0.68, -0.30), final 0.08 (-0.11, 0.27), CHILDES child/adult ratio
        -1.63 (-1.87, -1.39), number -4.4 (-6.1, -2.8), interjection 1.8 (-1.6, 4.9).
        Same signs as the screen. `s_off` 1.76, `tau_off` 1.89, `e1` 0.052.
      - Without predictors: **not converged** (R-hat up to 1.60, bulk ESS 7; `s_off`
        0.69 to 1.73 across chains, so chains sit in different places). Its table is
        not usable; median shown only for orientation.

      | score | 50 | 100 | 200 | 300 | 400 | 500 | 550 | 600 | 630 |
      |---|---|---|---|---|---|---|---|---|---|
      | tb21 with predictors | 230 | 374 | 625 | 871 | 1,155 | 1,546 | 1,843 | 2,349 | 3,218 |
      | tb21 without (not converged) | 85 | 158 | 305 | 471 | 686 | 1,019 | 1,296 | 1,807 | 2,803 |
      | tb18 single, v4, no merges | 66 | 135 | 277 | 437 | 637 | 931 | 1,161 | 1,537 | 1,962 |

      - Against the hand-checked richness rows (single-child homes, 400 / 590 / 709
        / 976 / 1,092 at 109 / 227 / 379 / 498 / 578 ticked), the predictor table is
        about the same at the bottom (about 397 at 109) and 1.2, 1.5, 1.6 and 1.9
        times above from 227 up. Richness leans low, so that gap is not decisive, but
        the predictor table is well above every model-free figure from 300 up and
        above the outside checks at 50 and 300.
      - Whether the rise from tb18 is the predictors or v6 with merges cannot be told
        until the baseline converges.
      - **Two modes (2026-12-17).** Per-chain sampling means (lp, `s_off`,
        `alpha_f`, `b`, off-form at score 400): baseline chains 1, 2, 4: about
        -50,590, 0.95, 0.40, 0.96, 660; chain 3: -50,762, 1.61, 0.57, 0.87, 813.
        The predictor fit's four chains: -50,910, 1.76, 0.65, 0.88, 1,155, i.e. the
        same region as baseline chain 3. So the predictor fit may sit in the poorer
        mode too (its lp is not directly comparable: different parameters). The
        modes trade the spread of off-form difficulty (`s_off`) against the false
        tokens' shape and the frequency exponent of real tokens, and they move the
        table a lot.
      - Runs: chains 1, 2, 4 of the baseline summarised (`LEMMA_REUSE_CHAINS`,
        56227548; the 4-chain summary kept as `real_summary_4chains.rds`), and the
        baseline rerun with 8 chains, 1,000 warmup, 500 draws
        (`tb21_v6_single_base8`, 56227549) to see how often each mode turns up.
      - Baseline from chains 1, 2, 4 (R-hat at most 1.08, min bulk ESS 37;
        `results/lemma_table_tb21_v6_single_base3.csv`): 78 / 147 / 289 / 449 / 659 /
        987 / 1,264 / 1,784 / 2,805 at 50 ... 630. Close to tb18 on v4 without merges
        up to 550 (66 ... 1,161), higher above. So v6 with merges moves the table
        little; the predictor fit's 1.5 to 3 times higher table is the predictors, the
        other mode, or both. `tau_off` 3.37 here against 1.89 with predictors: the
        predictors take up a good part of the word-to-word spread.
      - Hold-out months (`scripts/18_holdout_months.R`; observed over model,
        off-form lemmas with 2+ tokens, months 12-14 / 15-16 / 17-19 / 20-22): baseline
        1.55 / 1.17 / 1.26 / 1.64 (model too few), with predictors 0.71 / 0.53 / 0.67 /
        1.12 (model too many; off-form tokens 0.39 / 0.36 / 0.43 / 0.87). tb18 was
        1.54 / 1.17 / 1.26 / 1.64. The truth sits between the two fits.
      - `scripts/26_compare_tables.R`, `figs/compare_tables_single.png`: the three
        model tables against the hand-check-thinned richness and the 2+ token count.
        Baseline: below the tokens at 109 and 227 ticked (about 0.4 and 0.56 times),
        on them at 379 and 498, 1.4 times above at 578. Predictors: on the tokens at
        109, 1.2 to 1.9 times above from 227 up.
  - **The checklist ceiling (Mike, 2026-12-17: "Let's try the ceiling hypothesis";
    drafted with Claude Opus 5.5).**
    - The table's x-axis is on-form *lemmas* (657 after merges), not raw Words &
      Sentences items (680). Over the export's 113 W&S administrations, raw 50 / 100 /
      200 / 300 / 400 / 500 / 550 / 600 / 630 / 680 correspond to about 48 / 97 / 194 /
      289 / 383 / 475 / 520 / 565 / 592 / 636 lemmas (pooled quadratic fit). So the
      table's 630 is not Mayor & Plunkett's 630: at 592 lemmas the baseline gives
      about 1,700, not 2,805. All figure scripts now put Mayor & Plunkett at 48 / 289 /
      592 (scripts 19, 20, 24, 26, 27).
    - Only 7 of 113 W&S administrations have raw 550+; the most lemmas ticked anywhere
      is 612. The table above about 560 lemmas is extrapolation.
    - Part of the top end is mechanical: on-form lemmas saturate, so the ability that
      gives 550 / 600 / 630 / 650 lemmas is 2.48 / 3.50 / 4.53 / 6.09 (300: -0.38). The
      off-form count keeps growing with ability over that stretch.
    - Refits without CDIs above 400 lemmas ticked (`LEMMA_MAX_SCORE=400`: 11 of 68
      single-child administrations from 7 children; every transcript month kept):
      `tb22_cap400_base` (56255705) and `tb22_cap400_pred` (56255706); code copy
      `~/vocab-correct-tb22` (86e2a16). No smoke test: the change is only which CDIs
      enter, and the data path was run on the real data here (68 -> 57
      administrations, 129 -> 129 months).
  - **Per-CDI figure** (`scripts/27_admin_lollipops.R`, real children, written to
    `figs/children/`): one stalk per CDI at the ticked count, with the 2+ token count,
    the hand-check-thinned richness (where 2,000+ tokens) and the model (the child's
    ability through the table); outside checks dark. Model over richness, median per
    administration (ticked 150 or under / 151-300 / 301-450 / over 450): baseline 0.61
    / 0.62 / 0.89 / 1.30, with predictors 1.49 / 1.22 / 1.55 / 1.88.
    - Mike (2026-12-17): per-CDI scores may go in the repository, so this figure is
      committed as `figs/admin_lollipops_tb21.png` (linear axes, baseline only). The
      table is now drawn on the ticked scale: x = (1 - e1) known + e0 (657 - known).
  - **Why the top blows up (2026-12-17).** With the fitted CDI miss rate (`e1` 0.052,
    every known word equally likely to go unticked) and false-alarm rate (`e0` 0.006),
    a child who knows all 657 on-form lemmas is expected to tick only 602. So ticked
    counts near 600 can only be reached at extreme abilities: ticked 400 / 500 / 550 /
    570 / 590 / 600 imply known 421 / 527 / 580 / 601 / 622 / 633 and ability 1.07 /
    2.46 / 3.55 / 4.23 / 5.44 / 7.44 (baseline, tb21). Off-form lemmas keep growing
    with ability, so the off-form count at ticked 600 is 2,805 (1,784 if ticked were
    taken as known). Two parts, both built in: (1) the on-form ruler saturates (657
    lemmas, the last ones hard); (2) a constant miss rate moves the ceiling of the
    ticked scale below the number of words, so near-ceiling children are read as far
    above it. The most lemmas ticked in the export is 612, above what the model allows.
    - Candidate fixes: misses that fall with how well a word is known (recently
      learned words missed, long-known ones not), so a child who knows everything
      ticks nearly everything; or misses fitted per item (`vocab_lemma_miss.stan`);
      a check with `e1` fixed small; and in any case, stopping the table where the
      data stop (about 560 lemmas ticked) and calling anything above it extrapolation.
  - **Misses that fade with knowing (Mike, 2026-12-17: "Misses fade with knowing";
    drafted with Claude Opus 5.5).** `LEMMA_FADE=1` in `vocab_lemma_conv`: a known
    on-form lemma goes unticked with probability e1 exp(-rho d), d the months from the
    grid point at which it was first known to the CDI. rho is estimated, prior
    half-normal(0, 0.5) per month; with fading on, e1 is the miss rate at onset, prior
    beta(2, 8) (mean 0.2; beta(2, 30) as before when off). A child who has known
    everything for a while then ticks nearly everything, so the ticked scale is no
    longer capped below the number of words.
    - Choice: time since onset, not the margin of ability over difficulty. Onset is
      already in the model (the likelihood sums over it), so this needs no new latent
      quantity. d is counted from the grid point, so it is a lower bound (onset falls
      in the interval before), and onsets before the first grid month all count from
      it: early words are taken as more recent than they are, which leans toward more
      misses.
    - Data: per child, ticked and unticked answers (lemma x CDI) and, per CDI x
      first-known grid point, known-by-then and months since (`make_stan_data()`:
      `tk`, `tu`, `kp`, `dm`). Tested: summed over CDIs they give the old counts
      exactly, so `LEMMA_FADE=0` is the old likelihood. The simulator draws misses from
      each lemma's true onset (`LEMMA_SIM_E1`, `LEMMA_SIM_RHO`). The per-child code
      (`child_lemma_table()`) uses rho when the fit has it.
    - Not yet: `scripts/27_admin_lollipops.R` puts the table on the ticked scale with a
      constant e1; with fading that conversion is wrong and needs the onset spread.
    - Runs (code copy `~/vocab-correct-tb23`, 9f0e838): exactness, new model with
      fading off against the old one on the same simulated data, seed and inits
      (56265322 / 56265323, 10 + 10, 1 chain); recovery with e1 0.2 at onset and rho
      0.3 (`tb23_fade_sim`, two data sets, 56265324 / 56265334); real fit, single-child
      homes, v6 with merges, no predictors (`tb23_v6_single_fade`, 56265336).
    - Exactness result: the two short sampling runs started from different random
      inits (lp -76,532 vs -76,787 at draw 1), so they settle nothing. At one fixed point
      on the same simulated data (`sherlock/check_fade.R`, job 56268548) the new model
      with fading off and the old one give the same log density (-81,059.9) and the
      same gradient for all 1,780 parameters (max difference 0).
    - Recovery (simulated e1 0.2 at onset, rho 0.3; two data sets, no divergences,
      R-hat <= 1.01): rho 0.256 / 0.258 (90% 0.23-0.29), e1 0.122 / 0.126. Both low by
      the amount the grid convention predicts: d is counted from the grid point after
      onset, so the fitted e1 absorbs exp(-rho x lag), 0.2 exp(-0.3 x 1.6) = 0.12.
      Misses at a given d are still predicted right, which is what the table uses.
      Tables 0.7-1.3 x the truth, as before.
    - Real fit (`tb23_v6_single_fade`, 4 chains, 500 + 500, 3 h): not converged, the same
      two modes as the baseline. Chains 1 and 3: lp -50,443 / -50,451, s_off 1.0,
      alpha_f 0.36, off-form at 400 known 630; chains 2 and 4: lp -50,726 / -50,742,
      s_off 2.0, alpha_f 1.35, 815. Both modes agree on the new part: e1 0.42-0.47 at
      onset, rho 0.36-0.38 per month (half-life about 2 months). The high mode's lp is
      ~150 above the baseline's high mode (-50,590): not a formal comparison (one more
      parameter, another e1 prior), but a large gap.
    - The top is not fixed. With the fitted children's onset histories
      (`expected_ticks()`), the share of known on-form lemmas a parent misses is 0.36 at
      50 known, 0.21 at 300, 0.07 at 600, 0.064 at 630: above the constant model's 0.052
      everywhere, because children near the ceiling are still learning the hardest words.
      So 590 ticked still maps to about 630 known, and the table there is ~3,100 total
      (pooled modes). Fading raises the middle (more known per tick: ~1,000 total at 300
      ticked against ~760) and leaves the blow-up. The cap-400 fits (`tb22_cap400_*`)
      say the same from the other side: fitting only CDIs up to 400 ticked gives
      2,535 off-form at 630 known (baseline 2,805; with predictors 2,919). So the top is
      the on-form ruler saturating (ability needed for 630 of 657 lemmas is far out, and
      off-form counts grow exponentially in ability), not the miss model.
    - Figure: `figs/admin_lollipops_tb23.png`, constant and fading side by side; the
      table goes onto the ticked scale through the smoothed miss share.
  - **How wrong is the top? Types given tokens (2026-12-18; Mike: we have no ground truth
    at the top, so test what the data can test; drafted with Claude Opus 5.5).** The
    model's extra lemmas at the top are lemmas known but not yet recorded. That implies
    how many distinct lemmas a child's tokens should cover. `scripts/18_holdout_months.R`
    now also scales each child-stretch's token volume so the model expects exactly the
    tokens observed (both streams are linear in it), and reports the expected lemmas with
    2+ tokens (`types2_given`; `results/holdout_months_given_{base3,fade}.csv`).
    - Off-form, observed / expected given the tokens: 1.47-1.70 at 17-26 months for the
      baseline, 1.36-1.62 for the fading fit (1.4-1.8 in the held-out 12-16). On-form
      1.15-1.18 baseline, 1.00-1.04 fading. The children's tokens are spread over MORE
      distinct off-form lemmas than the model expects, at every age with usable data.
    - Not usable: 27 months and up, where 91-95% of the expected tokens are false tokens.
      The false-token age slope is extrapolated past the fitted months (mostly after the
      last CDI), expecting ~1,000,000 false tokens against 275,000 observed.
    - Caveats: plug-in point values (a plug-in undercounts hard lemmas; about 20% low in a
      simulated fit, less than the gap here); the test mixes vocabulary size with how
      clumped real tokens are (the overdispersion), and with the false-token share
      (40-50% of off-form tokens at 17-26 months).
    - Reading: the transcripts do not say the model's vocabulary is too big; where they
      can see, they push it up. What they cannot see is lemmas too rare to show up in the
      recordings, and that tail is what makes the top. Any constraint on it has to come
      from outside the transcripts (Mike: later-life vocabulary estimates).
  - **The bigger curve (Mike, 2026-12-18: "draw a bigger curve to get some clues";
    drafted with Claude Opus 5.5).** `scripts/28_bigger_curve.R` -> `figs/bigger_curve.png`:
    our children at each CDI by age (ticked, + 2+ token off-form, + model off-form for the
    constant and fading fits) against published estimates, `data-raw/later_vocab_estimates.csv`
    (source, unit, receptive or productive, verified against the source or not; gathered
    by a research subagent, Smith 1926 not verified). No source measures productive
    lemmas after about 3; later ones are receptive, in other units, or both.
    - What it shows: the model's top children at 2.3-2.7 years (2,300-2,600 total) sit
      at Smith's 6-year figure (2,562, unverified) and at about half of German first
      graders' receptive lemmas (5,925; Brysbaert et al. put productive under half of
      receptive). Most model points at 2-2.7 years (1,000-1,600) are above Smith's
      3-year 896 and Hart & Risley's 3-year 525-1,116 (a recording floor).
    - LEVANTE's vocabulary task is receptive picture choice (ages 2-12, Rasch); about 107
      of its 169 items are in our lexicon (21 on-form). It gives ability by age, not a
      size, and its items are not a sample of the lexicon. Not used yet.
    - DVAP (Libertus et al. 2015): 204 PPVT-4 words, copyrighted, no totals, no public
      data. Not usable.
    - Recovery runs (code copy `~/vocab-correct-tb20`, a523cc0; same bed as
      `tb16_aoa_sim`: 500 off-form lemmas, false-token shape 2, 2 chains, depth 8,
      `owners`; simulated coefficients concreteness -1, phonemes 0.3, MLU 0.9, solo
      -0.35, final 0, ratio -1.6, number -4.5, interjection -0.5). Smoke test
      55568826 (30 + 20 iterations, 36 min): compiled and sampled without errors;
      not converged (R-hat to 2.1), so not a result. Data sets 1 and 2
      (`tb20_pred_sim`, 55568827, 55568828) start after it.
    - Results (3.7 h each; summaries in `fits/lemma_tb20/`): no divergences, no
      tree-depth hits, R-hat at most 1.04, least bulk ESS 70. 90% intervals cover
      15 of the 16 simulated coefficients (data set 2 misses phonemes: 0.3 against
      -2.24 to 0.18). They are wide on this bed (2 to 3 logits for the continuous
      predictors, 5 to 8 for number and interjection), as expected with 500 lemmas.
      Off-form table covered at all nine scores in both data sets (data set 1:
      232 (175-287) against 220 at the top score; data set 2: 207 (145-274) against
      223). The table for the 1,000 most frequent lemmas is covered in data set 1
      but low in data set 2 at 7 of 9 scores (53 (44-63) against 64 at the top;
      10 (5-17) against 17 at score 200, the first miss). Reading: the predictor model
      runs and recovers what it should on the small bed; adding eight predictors did
      not destabilise the fit. Not yet checked whether earlier recoveries show the
      same low top-1000 table in data set 2.

- **Model write-up and single-child figure (Mike, 2026-12-08)**:
  - `docs/model.qmd` (PDF by `quarto render`, through Typst): the generative sequence,
    likelihood, priors and derived quantities of `vocab_lemma_conv` in math.
    `docs/MODEL.md` describes the earlier model.
  - Figure (`R/child_panels.R`, `scripts/15_child_panels.R`): four stacked panels with
    the lemmas in one order, most to least frequent in the speech around the child:
    adult shares; CDI answers at the last administration; the child-labelled token
    shares, with the false tokens the model expects; the probability that each lemma is
    known. Equal width per lemma, so the area of the last panel is the expected
    vocabulary. Output goes to `figs/children/`, git-ignored.
  - **Per-child probabilities must be averaged over posterior draws.** Plugging in
    posterior medians (and posterior means of the lemma effects) undercounts: the
    difficulty of a single off-form lemma is barely identified (the sd of the posterior
    means of `z_off` is 0.10, against 1 for the effects themselves), and the probability
    of knowing a hard lemma is convex in difficulty. In `tb10_gf_ffree` data set 3 the
    plug-in off-form total over the 23 children is 1,283, against 1,666 truly known
    (1,619 from the true parameters, so the calculation is right). Averaged over 100
    draws (`scripts/16_child_posterior.R`, job 55231309, under 7 min) it is 1,643;
    correlation with the truth across children 0.99, mean absolute error 8 lemmas, and
    the per-lemma probabilities are calibrated (lemmas given 0.2-0.4 are known 29% of
    the time, 0.6-0.8: 74%).
  - Seeing a lemma's own tokens moves single lemmas, not the total: the off-form total
    before and after is the same (1,643).
  - The simulator's truth now keeps each child's quirks (`truth$eps`), so a simulated
    child's figure can show what is truly known. No change to the random stream.
  - Code copy on Sherlock for this: `~/vocab-correct-tb12` (tb9 plus the new R and
    scripts).
  - Mike (2026-12-08): real children's figures may be rendered and looked at, with word
    labels. The figure names the off-form lemmas with most tokens (panel 3) and those
    most probably known (panel 4). They stay in `figs/children/`, out of the repo.
  - Per-child posteriors for the real fit are queued to start when it ends (job
    55232757, `--dependency=afterok:55227495`, from `~/vocab-correct-tb12`; do not change
    that copy while it is queued). Output: `tb11_real/real_children.rds` on scratch.
  - Real fit pace at 21:42 PST: iteration 50 of 1,000 after 61 min, still at the step
    cap (74 s an iteration). It ends between about 03:00 and 17:00 on 2026-12-09,
    depending on how far the step count falls after early warmup.

## One hand-checked child: the Speechome word births (2026-12-07)

- **What**: the 679 word births of the Speechome child (Roy et al. 2015, 9-25 months;
  `data-raw/speechome/`) mapped onto the lexicon with the same form-to-lemma rule as the
  CDI items (`scripts/13_speechome_path.R`). 381 words are on-form, 259 off-form and 39
  not in the lexicon (names, brands, days of the week); that is 363 on-form and 258
  off-form lemmas. No parent report and no token counts are involved.
- **Result** (`results/speechome_vs_table.csv`): off-form lemmas when the on-form count
  reaches each score.

  | on-form lemmas | Speechome child (age) | 34-child fit | simulation's assumed truth |
  |---|---|---|---|
  | 50 | 11 (15.8 mo) | 134 | 8 |
  | 100 | 38 (16.8 mo) | 219 | 22 |
  | 200 | 83 (18.4 mo) | 366 | 69 |
  | 300 | 164 (19.3 mo) | 512 | 151 |

  The real-data fit is 3 to 12 times above this child at these scores, the same
  direction as the recovery bias and larger. The simulation's guessed parameters are
  close to this child.
- **Caveats**: one child. Mike (2026-12-07): undercounting is probably small, because
  the transcripts were manual with strong coverage and the word births were hand-verified;
  the density of recordings and transcripts went down after about 20 months. That fits
  the list levelling off then (on-form lemmas 323 at 20 months, 362 at 23, 363 at 25), so
  only the path up to about 19 months is used here.
- **Use**: an outside check for any future table at low scores, not a calibration
  target.

## Speaker-error corrections in two drafts (read 2026-12-01)

Notes on two unpublished drafts are kept out of this public repo, in
`docs/NOTES_private.md` (git-ignored). Conclusion: their corrections work on summary
measures, not items, and do not transfer to this model.

## Things to check by hand

- `data/cdi_item_lemma.csv`: the item-to-lemma map, especially multi-word items.
- The top of the off-form list in `data/lexicon.csv` (okay, oh, yeah, one, right, know,
  let, come ...): are these the words you expect to be missing from the form?
- Whether CHILDES frequencies are the right reference for BabyView, whose lemmas come
  from a different transcription and lemmatisation pipeline.

## 2026-12-18 — How idiosyncratic are homes' word distributions? (Tarun's suggestion)

- `scripts/29_home_divergence.R` -> `results/home_divergence.csv`, `figs/home_divergence.png`.
  Adult (FEM/MAL) lexicon tokens per home, pooled over the recording window (export v6;
  34 homes, 5,376 lemmas, 7.2M tokens), against one shared distribution (leave-one-home-out
  shares). Aggregates over homes only.
- Homes hear 0.60-0.96 (median 0.80) of the distinct lemmas a shared distribution predicts;
  bigger homes come closer (cor of log tokens with the ratio 0.62).
- Two one-parameter departures per frequency band: gamma-varying home rates (negative
  binomial, shape k) beats "absent in a fraction a of homes" (zero-inflated) in every band,
  by a lot in the frequent bands. Zeros keep falling with expected count instead of
  levelling off, so the data look like graded home rates, not words missing from homes.
  k = 1.9 / 0.77 / 0.42 / 0.21 for 100+ / 10-100 / 1-10 / <1 per million: rarer words vary
  more across homes (sd of log rate 0.8 / 1.6 / 2.6 / 5.0; share of homes under a tenth of
  the shared rate 2% / 15% / 29% / 49%). The <1 band has almost no cells with expected count
  above 2, so its k is weakly identified.
- Pooled counts cannot separate stable home differences from bursts (a topic that comes up
  in a few sessions). The small homes' larger deficit fits bursts. Separating them needs
  adult counts by month (a re-export on ccn2).

## 2026-12-18 — Stable home rates vs bursts (time split)

- **Export v7** (ccn2, `/data2/mcfrank/vocab_correct/v7`, `run_v7.sh`; counts in
  `data/babyview_v7/`, git-ignored): the v6 export again (same v4 token table, same joins)
  with adult counts also by month of age, `other_month_lemma_counts.csv`. The other files are
  byte-identical to v6; the monthly counts sum to the pooled ones. Test added in
  `tests/test_export.py`.
- `scripts/30_home_time_split.R` -> `results/home_time_split.csv`, `figs/home_time_split.png`.
  Counts ~ Poisson(lam * G * B_half): G a stable home multiplier, B a burst multiplier per
  half. Across-half moment gives var(G), within-half moment the total. Splits: odd vs even
  months, and early vs late (token-weighted median month). Lemmas weighted equally within a
  band (token weighting, also in the csv, is dominated by the band's top lemmas). 90%
  intervals by resampling homes.
- Stable var(G): 0.34 / 0.71 / 0.72 / 0.13 (odd-even) and 0.26 / 0.55 / 0.47 / -0.31
  (early-late) for 100+ / 10-100 / 1-10 / <1 per million. Real for the three upper bands,
  about a twofold spread (sd of log rate 0.5-1.0; 0.1-5% of homes under a tenth of the
  shared rate), and not growing from 10-100 to 1-10. The <1 band is not identified
  (interval includes 0).
- Bursts grow steadily with rarity: 0.06 / 0.31 / 0.75 / 1.8 (odd-even), 0.19 / 0.56 / 1.2 /
  4.2 (early-late). So most of the pooled analysis's growth in spread with rarity is
  bursts, which average out over a childhood, not homes lacking words.
- Caveats: G is the home's rate during recorded hours; shares are pooled over ages, which
  matters for the early-late split only; nothing is said about the rare tail under 1 per
  million, which is where the table's top comes from.

## 2026-12-18 — Learnable fraction of off-form lemmas (LEMMA_LEARN; Mike chose it over pinning s_off)

- **Model** (`stan/vocab_lemma_conv.stan`, `learn = 1`): an off-form lemma is learnable for a
  child with probability pi = plogis(l0 - l1 x rar_off), independently across children
  (rar_off = median off-form log frequency minus the lemma's; about -8 to +2). A lemma that
  is not learnable is never known: onset probabilities are pi times the usual ones, the
  never-known cell 1 - pi F. The table becomes sum(pi x plogis(...)), so the off-form count
  stops at sum(pi). On-form lemmas are untouched. Priors: l0 ~ N(3, 1.5) (pi about 0.95 at
  median rarity), l1 ~ half-N(0, 1). `learn = 0` (default) is the old model.
- **Why per child and not per lemma**: the time split (above) found no words absent from
  homes, so this is not a model of input. It is a cap on what children reach in the age
  range, of the shape the outside anchors ask for. The home results say a home-specific
  version is not supported above 1 per million.
- **Identification worry**: away from the ceiling pi and difficulty trade off
  (pi plogis(theta - delta) is about exp(logit pi + theta - delta)); only children whose
  ability is well above a lemma's difficulty separate them. Recovery tests this.
- **Runs** (tb24 on Sherlock, `~/vocab-correct-tb24`, `submit_tb24.sh`): compile and a
  fixed-point exactness check against the tb23 build (`sherlock/check_learn.R`), recovery
  with pi = plogis(2 - 1 x rarity) on two simulated data sets (500 off-form lemmas), and
  the real fit (single-child homes, v6 with merges, fading misses on).
- Simulator: `par$l0`, `par$l1` (default Inf, 0: no draw, old output); tests added.
- **Results (collected 2026-12-18; drafted with Claude Opus 5.5).** All three jobs about
  3.9 h, no divergences, no tree-depth hits. Summaries in `fits/lemma_tb24_learn_sim/` and
  `fits/lemma_tb24_learn/` (git-ignored).
  - Recovery (true l0 2, l1 1): every scalar R-hat <= 1.02. l0 2.7 (0.5-5.2) and 1.0
    (-0.5-3.3); l1 0.6 (0.06-2.0) and 1.3 (0.3-2.7): covered but about as wide as the
    priors on this 500-lemma bed. The off-form table is covered at all nine scores in both
    data sets (medians up to 2x the truth below 300, 1.0-1.2x at the top).
  - Real fit: l0 -1.35 (-1.71 to -0.95), about 2.9 prior sds below the prior mean; l1 1.01
    (0.88-1.19). pi is 0.75 / 0.48 / 0.21 / 0.10 / 0.05 at the 10 / 25 / 50 / 75 / 90%
    rarity quantiles, and sum(pi) over the 5,064 off-form lemmas is about 1,570
    (1,320-1,870, plug-in at the l0 interval). `s_off` 0.86, `tau_off` 3.8, e1 0.47, rho
    0.38. R-hat 1.42 on `b` and 1.47 on `alpha_f` (bulk ESS 8), but the four chains agree
    (per-chain means incl. warmup: l0 -1.27 to -1.33, `b` 0.86-0.88, `alpha_f` 0.52-0.56,
    off-form at 630 1,366-1,399, lp -50,612 to -50,630): slow mixing in one direction, not
    the two modes of tb21/tb23. lp sits between tb23's modes (-50,443 / -50,726); not a
    formal comparison.

    | on-form lemmas known | 50 | 100 | 200 | 300 | 400 | 500 | 550 | 600 | 630 |
    |---|---|---|---|---|---|---|---|---|---|
    | tb24 learnable fraction | 149 | 240 | 388 | 522 | 664 | 839 | 959 | 1,130 | 1,355 |
    | tb23 fading (modes pooled) | 129 | 218 | 380 | 534 | 731 | 1,018 | 1,257 | 1,704 | 2,584 |
    | Speechome | 11 | | | 164 | | | | | |
    | Mayor & Plunkett (lemma scale) | 6 | | | 186 | | | | ~1,216 at 592 | |

    90% at 630: 1,185-1,560. The fraction takes off the top only; the bottom is unchanged.
  - Reading: the data push the fraction far below the prior, and the table top drops to
    about Mayor & Plunkett. But a low l0 also does what any mechanism leaving rare lemmas
    without tokens would do (bursty home input above, a too-light rare tail in the
    difficulty distribution), and the 500-lemma recovery shows little power, so "21% of
    median-rarity lemmas learnable" is not to be read literally. Untested: recovery on the
    full lexicon; whether the cap survives a model where rare-word input is bursty.

## 2026-12-18 — s_off fixed at 1 (Mike: "Pin down s_off")

- **What s_off is**: the slope linking off-form knowledge to checklist ability, off-form
  plogis((theta - delta) / s_off); on-form lemmas have 1. It is what separates the two modes
  of tb21 and tb23 (about 1.0 with the higher lp, about 2.0 with the lower). The learnable
  fit put it at 0.86 in a single mode.
- **Choice**: fix it at 1 (`LEMMA_FIX_S=1`, already in the model): one shared scale for
  checklist and off-form lemmas. Not a stronger prior or an ability-varying slope: fixing is
  the existing switch, and the free estimate in the better mode is already about 1, so this
  mostly removes the poorer mode rather than imposing a new value.
- **Runs** (tb25, `~/vocab-correct-tb25`, copy of tb24 with its compiled model; code
  unchanged): real data, single-child homes, v6 with merges, fading misses on;
  `tb25_v6_single_fade_s1` (56400588, no learnable fraction) and
  `tb25_v6_single_fade_learn_s1` (56400589, with it). Questions: does fading alone converge
  once the mode is removed, and what is its table; does l0 stay low when s_off cannot move.
- **Results (collected 2026-12-19; drafted with Claude Opus 5.5).** Both ran 4.6-5.4 h, no
  divergences. Summaries in `fits/lemma_tb25_s1/`, `fits/lemma_tb25_learn_s1/`; the 8-chain
  baseline rerun (`tb21_v6_single_base8`, 56227549, 12 h) in `fits/lemma_tb21_base8/`.
  Per-chain means below are over sampling draws for tb25 and include warmup for base8.
  - **Fixing s_off does not remove the second mode.** Without the fraction, 3 of 4 chains:
    lp -50,435 to -50,441, `alpha_f` 0.36, `b` 0.96, e1 0.47, off-form 624 at 400 and
    2,710-2,722 at 630 known; chain 1: lp -50,573, `alpha_f` 1.52, `b` 0.81, 1,083 at 400 and
    3,410 at 630. So the modes live in the false tokens' shape and the real tokens'
    frequency exponent; s_off follows them when free. The 8-chain baseline says the same:
    6 chains at s_off 0.90-1.04, `alpha_f` 0.40-0.42, lp -50,584 to -50,606; 2 at s_off
    1.67 / 1.93, `alpha_f` 0.61 / 1.25, lp -50,778 / -50,859. The better mode's table is
    nearly the same with or without fixing (2,790-2,820 at 630 in base8).
  - With the fraction and s_off fixed: the four chains agree (l0 -1.16 to -1.28, off-form at
    630 1,388-1,457); l0 -1.25 (-1.62 to -0.85), l1 1.02; table 151 / 243 / 392 / 529 / 674 /
    854 / 976 / 1,160 / 1,402. Same as tb24: the fraction does not depend on s_off.
  - **But the fraction's chains sit about 150 units of log density below the no-fraction
    better mode** (-50,567 to -50,597 against -50,435 to -50,441; tb24 -50,612 against tb23's
    -50,443). The fraction model contains the no-fraction model (l0 large: pi = 1; at l0 = 8,
    l1 = 0 the likelihood differs by about 1 and the l0 prior costs about 6), so it has a
    region near -50,445 that its chains never visit. Typical-set lp is not posterior mass,
    but a 150-unit gap with only two extra parameters very likely means the l0 ~ -1.3 result
    is a local mode, reached from inits (`alpha_f` 1, `b` 1) that start in the poorer
    basin. If so, the data do not ask for the fraction, and the halved table top is not
    supported. Check: start fraction chains in the better mode with l0 high and see
    whether they stay.

## 2026-12-19 — Where the top comes from; LEVANTE check; write-up for outside readers

- Mike: the learnable-fraction result is a local mode ("we know the answer"); the test
  from a good start was not run.
- `scripts/31_levante_difficulty.R` (fit `tb25_s1`, posterior medians):
  - **Spread vs ability.** Holding the fitted mean line and changing only tau_off
    (3.41 / 2.5 / 1.5), off-form at 50 known is 77 / 33 / 13, at 300 450 / 297 / 180,
    at 630 2,797 / 2,833 / 2,867. The spread sets the low end; the top is set by the
    ability at the top scores (2.0 / 2.9 / 4.2 / 6.5 at 500 / 550 / 600 / 630 of 635).
    Plug-in with tau 3.41 reproduces the fit's table (77 vs 78 ... 2,797 vs 2,784).
  - **LEVANTE** (en-US vocab, Rasch, registry v3.0, from levante-analysis'
    `levante_data_latest__v5_56__items.rds`): 96 of 157 items in the lexicon (17 on-form,
    85 nouns). Nouns: difficulty on rarity slope 0.37 (se 0.09), residual sd 1.34,
    R2 0.18, no curvature (quadratic -0.03, se 0.04). Residual sd in rarity units 3.6,
    against 2.6 for the model's off-form nouns and 1.6 for the CDI nouns (Wordbank). No
    scale link: LEVANTE on Wordbank difficulty for the 17 shared items, slope 0.12
    (se 0.14). In-lexicon items reach rarity ~2 of the lexicon's 7.8. Per-item file in
    `data/levante/` (git-ignored); figure `figs/spread_sensitivity_levante.png` has no word
    labels.
- 680 W&S items -> 635 lemmas: 13 items without a single lemma, 62 items sharing 28
  lemmas, 2 items split into two lemmas each.
- `docs/model.qmd` / `model.pdf`: new section 1, "Where things stand", for outside
  readers (evidence for the top, what was tried, the above, hypotheses, questions).

## 2026-12-19 — Outside review; artificial ceiling test; which total the table reports

*Drafted with Claude Fable 5.2; not yet reviewed by a human.*

- **Outside review** of `docs/model.pdf` by another model (`docs/vocabulary_estimation_review.pdf`,
  not in the repo). Taken from it: the table's estimand (expectation over abilities given the
  score, not one ability per score), an artificial ceiling test on Wordbank, and an extended
  checklist as the direct measurement of the top. Already covered here: Chao / accumulation
  curves, the hand check of rare tokens, the learnable fraction. Mike: CDI-III is being
  revised and is a good vehicle; stopping the table at about 560 ticked is reasonable.
- **Artificial ceiling test** (`scripts/32_ceiling_test.R`, `R/estimand.R`, tested;
  `results/ceiling_test.csv`, `figs/ceiling_test.png`). Words & Sentences items split by Thal
  difficulty: the easiest N are the checklist, the rest are held out and predicted from the
  checklist score. Thal (fitted sample, 1,278 complete W&S administrations), Smith (607) and
  Marchman (291) out of sample; 680 items, not lemmas. Predictions: the single-ability
  inversion the table uses, E[held-out | score], E[held-out | score, age] (Thal population of
  abilities), for the one- and two-parameter fits.
  - **The ruler holds.** Predicted over observed held-out words, administrations with 90%+ of
    the checklist ticked, one-parameter model, N = 200 / 340 / 480 / 580: Thal 1.00-1.04,
    Marchman 0.99-1.03, Smith 0.90-0.94 (Smith's children tick more hard words than Thal
    difficulties predict at every score). In the top bands of Thal (98% to all ticked) it
    is between 2% under and 8% over (e.g. N = 340, all ticked: 318 observed, 325-328
    predicted).
  - With the easiest 100 as checklist the one-parameter model under-predicts (0.78-0.94); the
    two-parameter fit repairs that in Thal and Marchman (1.02-1.04). So a saturated easy list
    reads ability too low, not too high.
  - Every other item by difficulty as the checklist (the hardest items on the ruler): from 90%
    ticked up, within 2 words of observed in Thal and within 6 in the smaller samples (bands
    of 3 to 22 administrations).
  - The hardest items are not poorer measures: median discrimination 1.01 for the hardest 30,
    0.97 for the next 70, 1.03 for the rest (two-parameter fit).
  - For N of 200 or more the three estimators agree to within about 2%. With every
    checklist item ticked the inversion has no answer (it is evaluated half a word below).
  - Reading: hypothesis 1 of the write-up (the checklist ruler is stretched at the top) can
    account for a few percent, not a factor of two. What this cannot test: off-form words have
    no parent report, so their difficulty relative to the checklist (the fit's mean line) is
    untouched by it. That is now where the top is or is not wrong.
- **One ability per score against the expectation over abilities**
  (`scripts/33_table_scales.R`, `results/conditional_vs_inversion.csv`). Off-form lemmas known
  at a given on-form count known, E[off | count, age] over the inversion: 1.02 at 50, within
  0.5% from 200 to 600, 0.97-1.00 at 630 (ages 24 and 30; the same with the population moved
  up one logit). The count of 635 lemmas pins ability to about 0.3-0.5 logits and the
  population at 30 months is wide (mean 3.2, sd 2.3), so 6.5 is 1.4 sd up. The expectation is
  the right definition and is finite at a full checklist; it does not lower the top.
- **Which total** (`results/table_scales.csv`; fitted children's ability paths,
  `expected_ticks()` extended to other lemma sets). At a given number of on-form lemmas
  ticked: production = on-form known + off-form known; mixed = ticked + off-form known (what
  the per-CDI figures draw); report = ticked + off-form lemmas a parent would tick if asked
  (the fit's miss model applied to off-form lemmas).

  | ticked | 50 | 100 | 200 | 300 | 400 | 500 | 560 |
  |---|---|---|---|---|---|---|---|
  | production, fading misses (`tb25_s1`) | 178 | 334 | 632 | 955 | 1,327 | 1,848 | 2,439 |
  | production, constant misses (`tb21_base3`) | 122 | 246 | 502 | 783 | 1,127 | 1,641 | 2,235 |
  | report, fading | 123 | 243 | 490 | 764 | 1,099 | 1,576 | 2,105 |
  | report, constant | 119 | 237 | 478 | 744 | 1,069 | 1,555 | 2,118 |

  - **On the report scale the two miss models agree within 4% at every score; on the
    production scale they differ by 9-46%.** The data fix how off-form tokens go with ticks.
    How many words lie behind a tick is the miss model's answer (fading: a third of known
    on-form lemmas unticked at 50 ticked, 7% at 560; e1 0.47 at onset, rho 0.38), and that
    rests on tokens seen before ticks in 11 children, where rare tokens of unticked lemmas
    were real 66% of the time in the hand check.
  - Off-form lemmas are missed more than on-form ones at the top (16% against 7% at 560
    ticked): they were learned more recently. Assumes parents report off-form words as they
    do checklist words.
  - The difficulties are fitted to ticks (accelerating accumulator, no miss layer) and the
    model then puts misses on top, so its ability scale sits above Wordbank's (0.55 logits at
    300 ticked, 0.45 at 560, fading against constant). A population of abilities taken from
    Wordbank is on the tick scale and cannot be used as it is with the model's abilities.
  - **The steep part starts below 560 ticked.** 560 ticked is 591-603 known (ability 3.9-4.3),
    off-form 1,645-1,836 known. The 11 single-child homes have 44 W&S-sized CDIs: 11 above 400
    lemmas ticked (7 children), 4 above 500 (3 children), 3 above 560, the most 591.
- **Decision (Mike, 2026-12-19): the table's primary total is the parent-report one**
  (ticked + off-form lemmas a parent would tick if asked). Production totals can be given
  beside it, with their dependence on the miss model stated. Not yet done: the table and
  figures still draw the mixed total (`scripts/27_admin_lollipops.R`), and tables are in
  on-form lemmas, not raw scores.

## 2026-12-19 — Off-form difficulties against parent report: the TEDS age-3 checklist

*Drafted with Claude Fable 5.2; not yet reviewed by a human.*

- **Why**: with the checklist ruler cleared (above), what can still make the top wrong is
  where the fit puts off-form lemmas on the checklist's difficulty scale. Wordbank has parent
  report on off-form words: the TEDS 100-word checklist at age 3 (English (British) "TEDS
  Threes", Dale et al. 2003, CC-BY; v3.5), 10,858 complete forms, ages mostly 34-37 months,
  median score 64.
- **Method** (`scripts/34_teds_threes.R`, `R/rasch.R` tested; item totals and score counts in
  `data/teds_threes_{items,scores}.csv`; `results/teds_threes_*.csv`, `figs/teds_threes.png`).
  Difficulties of the 100 words by conditional maximum likelihood (no assumption about
  abilities). 45 words are on-form lemmas, 47 off-form, 8 left out (multi-word, British-only
  or not identifiable). The on-form words put TEDS on the Words & Sentences scale with one
  shift. Each off-form word's difficulty on that scale is compared with the fit's mean line
  for its class and rarity (`tb25_s1`; `tb21_base3` has the same line, a_off 5.62 / 7.07
  against 5.64 / 7.08, so the line does not depend on the miss model).
- **Link**: shift 2.50; the two sets of difficulties have the same spread (sd 1.42 and 1.37)
  and correlate 0.68, residual sd 1.11. So a word's difficulty moves by about a logit between
  American children at 16-28 months and British three-year-olds; the shift itself is good to
  about 0.17.
- **Result**: TEDS minus the model's line, in logits (se includes the link).

  | off-form words | n | TEDS - model line | se |
  |---|---|---|---|
  | all | 47 | -0.71 | 0.30 |
  | commoner half | 23 | 0.01 | 0.35 |
  | rarer half | 24 | -1.39 | 0.37 |
  | nouns | 29 | -0.42 | 0.37 |
  | other classes | 18 | -1.16 | 0.41 |
  | without pavement, trolley, football | 44 | -0.50 | 0.29 |

  TEDS difficulty correlates 0.61 with the line and 0.72 with the fit's own estimate for each
  lemma (line plus the lemma's deviation; mean difference -0.60): the lemma-level estimates
  from tokens carry information that parent report confirms.
- **Reading**: nothing here says the fit makes off-form lemmas too easy. For the commoner
  words it agrees with parent report; for the rarer ones the fit has them harder than parents
  report. The second is what selection would produce: the list was written for three-year-olds,
  so its rare words are rare words children say. The test could have shown the line too easy
  and did not; it cannot show the line too hard.
- **What it does not reach**: 32 of the 47 words are among the 1,000 commonest off-form
  lemmas and 6 are beyond rank 2,000. At 630 known, 1,334 of the fit's 2,797 off-form lemmas
  come from beyond rank 2,000. Also: the comparison takes parents to miss off-form words as
  they miss checklist words of the same difficulty, and age 3 is beyond the table's ages.
- If the whole line moved by -0.71, off-form lemmas at 300 / 500 / 560 ticked would be 590 /
  1,220 / 1,610 instead of 450 / 987 / 1,336 (tick scale, `results/teds_threes_table.csv`).
  Not proposed, because of the selection.
- **For the CDI-III revision**: what would test the rest is a random sample of off-form
  lemmas stratified by frequency, weighted beyond rank 2,000, not words chosen as likely.

## 2026-12-19 — The fit against the hand check, pair by pair; what the CDI-III lists cover

*Drafted with Claude Fable 5.2; not yet reviewed by a human.*

### The fit's reading of rarely caught words against the coders'

- **Why**: the hand check (2026-12-17) coded whether the child said the word for 507
  child x lemma pairs with one or two accepted tokens. The fit has its own answer for the
  same pairs. Until now the two were compared only as overall shares (the fit calls 40-50%
  of off-form tokens false at 17-26 months; coders 25% for rare lemmas).
- **Method** (`scripts/35_model_vs_handcheck.R`; `real_split()` in `R/counts.R` and
  `child_lemma_table(detail = TRUE)`, both tested; `results/model_vs_handcheck*.csv`). For
  each sampled pair, the probability of each number of real tokens given the pair's tokens
  and, on-form, the CDI answers. Point values of the parameters (the sampler's files are on
  Sherlock). 408 of the 507 pairs are used: the fit sees fewer tokens in 30 (the sample
  counted from 12 months, the fit from 17) and more in 69. The coded rates are for all 507,
  and exist only as group totals.
- **Result**: share of tokens that are the child saying the word.

  | | coded | fading fit (tb25_s1) | constant fit (tb21_base3) |
  |---|---|---|---|
  | all | 0.75 | 0.44 | 0.38 |
  | off-form | 0.75 | 0.37 | 0.32 |
  | ticked | 0.82 | 0.76 | 0.72 |
  | unticked | 0.66 | 0.29 | 0.17 |
  | high scorers | 0.83 | 0.59 | 0.52 |
  | low scorers | 0.68 | 0.26 | 0.20 |

  One-token pairs, coded against the fading fit: low scorers, off-form 0.64 against 0.15
  (115 pairs coded, 92 used), unticked 0.71 against 0.20 (38, 28), ticked 0.55 against 0.79
  (33, 20); high scorers, off-form 0.79 against 0.50 (107, 100), unticked 0.65 against 0.43
  (20, 19), ticked 0.85 against 0.77 (40, 38).
- **Reading**:
  - The fit's real share follows its belief that the child knows the word (pairs' mean
    probability known, fading fit: low scorers' off-form 0.19, high scorers' 0.77), because
    a token of a word the child does not know can only be false. The coders' share hardly
    depends on the word group for low scorers (0.55 ticked, 0.71 unticked, 0.64 off-form).
  - So the fit has no place for a child saying a word that the ability scale, or the
    parent, says they do not have. The coders found an adult had just said the word in 23%
    of the true tokens.
  - Coders agree poorly (kappa 0.47; 64% if both must agree, 84% if either). The gap for
    low scorers' off-form and unticked words (0.15-0.20 against 0.64-0.71) is well outside
    that. The reversal for low scorers' ticked words (0.79 against 0.55, 33 pairs) is not.
  - Direction: the fit discards rare tokens the coders accept, most at low scores, so where
    the transcripts can see, it undercounts. This agrees with the types-given-tokens test
    (children's tokens cover 1.4-1.7 times the distinct off-form lemmas the fit expects) and
    with the checked richness sitting above the model at low scores. Nothing here lowers
    the top.
  - Not the same question: the coders judged "said the word here"; the table counts words
    a parent would report. A word said once after an adult may be neither known nor ticked.
- **What it picks for a misspecified simulation**: children who also say words they do not
  yet know (repeats and one-offs, at a rate that does not depend on ability), fitted with the
  current model. Does the off-form total move, and which way? Not run.

### What the CDI-III lists cover

- Mike (2026-12-19): the revised form is the CDI-IIIR; a study with it will take months, so
  this is planning, not a short-term fix. The lists are in the public web-cdi repo
  (`webcdi/cdi_form_csv/cdi_forms/`): original CDI-III (100 words), CDI-IIIR (210 words,
  January 2025), CDI-IIIR v2 (100 words, February 2025). The forms are copyrighted: they are
  read from the web-cdi checkout, word-level output stays in `data/cdi3/` (git-ignored), and
  only counts are here (`scripts/36_cdi3_coverage.R`, `results/cdi3_coverage.csv`).
  Not known: whether either revision is final and whether v2 replaces the 210-word list.

  | list | words | on-form | off-form | not in lexicon | off-form by rank: to 500 | to 1,000 | to 2,000 | to 3,000 | beyond |
  |---|---|---|---|---|---|---|---|---|---|
  | CDI-III | 100 | 50 | 47 | 3 | 22 | 12 | 10 | 2 | 1 |
  | CDI-IIIR | 210 | 59 | 144 | 7 | 58 | 25 | 29 | 16 | 16 |
  | CDI-IIIR v2 | 100 | 29 | 66 | 5 | 27 | 10 | 12 | 6 | 11 |
  | off-form lexicon | | | 5,064 | | 499 | 498 | 1,012 | 986 | 2,069 |

- **The TEDS age-3 list is the original CDI-III** (87 lemmas shared, 44 of the off-form
  ones). The check above was therefore the CDI-III check.
- **The revised lists reach the rare words**: 32 off-form lemmas beyond rank 2,000 on the
  210-word list (17 on v2), against 3 on the original; 11 of the 144 were on the TEDS list.
  They are chosen by topic (body, food, quantity, thinking; 103 of the 144 are predicates),
  not at random.
- **The fit's predictions, written before any CDI-IIIR data were seen**
  (`data/cdi3/cdi3_words.csv`): the 144 off-form words are known by 6% / 20% / 43% of
  children at 300 / 500 / 600 on-form lemmas known; the 32 beyond rank 2,000 by 0% / 3% /
  12%.
- **Design notes for the plan** (nothing decided):
  - Parent report on a random sample of off-form lemmas, stratified by frequency, is a
    direct survey estimate of the off-form total at each score: band size times the share
    ticked, summed. It gives the table on the parent-report scale with no production model.
    With the fit's own word spread, 200 random words measure a child group's off-form total
    to about 10% (se 66 at 473, 96 at 1,015, 121 at 1,801); 40 words a band gives the same.
  - It needs the Words & Sentences score from the same children (24-36 months), or the
    link through shared words that the TEDS check used.
  - The lexicon's lemmas need screening before parents see them, and a few words from
    beyond the lexicon's frequency cut would show whether the total converges.
  - Open: whether Web-CDI already holds CDI-IIIR administrations. If it does, the TEDS
    analysis runs on them as they are.

## 2026-12-20 — Parent-report checks read again: like with like; the CDI-IIIR pilot

*Drafted with Claude Fable 5.2; not yet reviewed by a human.*

**Bottom line.** Where off-form words can be set against on-form words of the same model
difficulty, parents tick them about as often: no difference on the TEDS age-3 list. The
earlier TEDS figure (off-form words 0.71 logits easier than the fit's line, 1.39 for the
rarer half) rested on taking a logit of the checklist's scale to be a logit of the Words &
Sentences scale, and on words harder than any shared word; it should not be read as
evidence that the fit makes rare words too hard. None of these lists can say anything
about off-form words harder than the hardest word they share with Words & Sentences,
which is where the top of the table comes from.

- **Why the earlier reading was too strong.** The link through shared words fixes one
  shift. If the checklist's ticks follow the model's difficulties less steeply than one
  logit per logit, hard words of both kinds are ticked more than expected, and a shift
  estimated from the (easier) shared words makes the (harder) off-form words look too
  easy to tick. On TEDS the slope of the checklist's easiness on model difficulty is
  -0.60 (se 0.10), not -1.
- **Like with like** (`like_with_like()` in `R/rasch.R`, tested; added to
  `scripts/34_teds_threes.R`, `results/teds_threes_like.csv`): regress each word's
  easiness in the data on its model difficulty (Wordbank Thal difficulty for on-form
  words, the fit's for off-form), one free slope and a step for off-form words, over the
  range of model difficulty both kinds cover.
  - TEDS, off-form difficulty from the class-and-rarity line: 39 on-form and 34 off-form
    words in the common range; step +0.06 TEDS logits (se 0.26). With the fit's lemma
    estimates: 45 and 30; +0.07 (se 0.26). 13 of the 47 off-form words are harder than
    every shared word and are left out.
- **CDI-IIIR pilot and norming responses from Web-CDI** (pulled 2026-12-20 by the web-cdi
  session on Mike's approval there; de-identified; several hundred forms on each of the
  two revised lists). Analysed with
  `scripts/37_cdi3r_pilot.R`. The data are unpublished norming data and the forms are
  copyrighted, so the export, the word-level table and the summaries are in `data/cdi3/`
  (git-ignored) and the numbers are in `docs/NOTES_private.md`, until Mike says the
  aggregates can be public. In words: the same like-with-like comparison gives a small
  step in the other direction (off-form words ticked a little less often than on-form
  words of equal model difficulty), and the shift that assumes a common unit is not
  interpretable there because the pilot's ticks follow Words & Sentences difficulty
  weakly.
- **Later the same day: is the larger sample sound?** Mike read the weak link as a red
  flag about the data. Taking the norming sample alone (`scripts/38_cdi3r_norming_quality.R`;
  numbers in the 2026-12-21 entry): scores and every item rise with age, the score is
  reliable, the easiest and hardest words are the ones one would expect, and few forms
  look randomly ticked. At the ages Words & Sentences covers, the shared words agree with
  Wordbank in level and in unit; the agreement falls off with age, so the weak link was
  an effect of pooling ages (and of the smaller 210-word sample, which is set aside), not
  of careless responding. On the youngest screened forms the fit's off-form difficulties
  are within about half a logit of parent report over the tested range, with the sign
  depending on the comparison and nothing beyond two standard errors.
- **Method notes.**
  - `ability_normal()` and `difficulty_shift()` (`R/rasch.R`, tested) estimate the mean
    shift of off-form difficulties from every word's ticks, including words nobody or
    everybody ticked. Estimating each word's difficulty first drops those words and came
    out about 0.2 logits low at 60 forms in simulation. Simulated exports from the fit
    recover a shift of 0 and of +1.
  - Resampling the link words biases the resamples (a word drawn twice makes the scores
    look more spread out); forms and off-form words are resampled and the link's
    uncertainty is added.
  - Five on-form matches on the revised lists were to a different word or sense and no
    longer link the scales (`scripts/36_cdi3_coverage.R`): CDI-IIIR is now 54 on-form /
    144 off-form / 12 not in the lexicon, v2 26 / 66 / 8. On the 100-word form, the
    three such words moved the common-unit shift a good deal, which is itself a measure
    of how fragile that link is.
- **What this leaves open.** The off-form difficulties of rare words (beyond the hardest
  shared word) have no parent-report check. That needs words sampled at random by
  frequency, with a Words & Sentences score from the same children (design notes in the
  2026-12-19 entry), and is the long-term CDI-IIIR study, not something existing lists
  can answer.

## 2026-12-21 — The table by raw score; CDI-IIIR norming results made public; infant-only false tokens; batch tb26

*Drafted with Claude Fable 5.2; not yet reviewed by a human.*

- **Mike (2026-12-21)**: the CDI-IIIR pilot's aggregate results can be in the repository;
  the 210-word sample is "probably old junk" and is dropped; go ahead with the table on the
  parent-report scale, the README and the Sherlock batch; plan a rare-word survey as a
  one-time push study to current BabyView families (two lines added to the BabyView
  running agenda, for after the winter break).
- **The table** (`results/vocab_table.csv`, `scripts/33_table_scales.R`). By raw Words &
  Sentences score, from the fading-miss fit (`tb25_s1`): on-form lemmas ticked, off-form
  lemmas a parent would tick if asked, their total, the total with the raw score in place
  of the lemma count, the production total, and the constant-miss fit's totals beside
  them. Rows every 10 raw points to 590 (556 lemmas ticked; the table stops at 560).

  | raw score | 50 | 100 | 200 | 300 | 400 | 500 | 550 | 590 |
  |---|---|---|---|---|---|---|---|---|
  | on-form lemmas ticked | 49 | 98 | 194 | 289 | 382 | 474 | 520 | 556 |
  | off-form reported | 72 | 140 | 280 | 442 | 651 | 954 | 1,194 | 1,499 |
  | total (90% band) | 121 (104-212) | 238 (211-396) | 474 (429-739) | 731 (665-1,088) | 1,033 (943-1,481) | 1,428 (1,302-1,977) | 1,714 (1,561-2,313) | 2,056 (1,872-2,711) |
  | total, constant misses | 117 | 231 | 463 | 712 | 1,005 | 1,402 | 1,700 | 2,065 |
  | production total | 176 | 327 | 614 | 918 | 1,256 | 1,686 | 2,000 | 2,383 |

  - Raw score to lemmas: a quadratic through the origin over the export's 113 Words &
    Sentences administrations (all homes; `score_map()`, tested); it misses no
    administration by more than 7 lemmas and gives 49 / 289 / 592 at raw 50 / 300 / 630.
  - The band is the fit's posterior band of the off-form count at that many lemmas known,
    as a ratio to its median, applied to the reported count. It is lopsided because the
    posterior pools two modes (one chain of four in the higher one). The miss model's own
    uncertainty is not in it.
  - Mayor & Plunkett's totals at raw 50 / 300 are 56 / 486; at raw 630 theirs is 1,846,
    where this table has stopped.
  - `figs/admin_lollipops_report.png` (`scripts/27`): the per-CDI figure with the model on
    the report scale, a raw-score axis on top and the stopping point marked. The transcript
    points still count lemmas said, reported or not.
- **CDI-IIIR norming sample: numbers** (`results/cdi3r_norming_*.csv`,
  `figs/cdi3r_norming_to3{0,3}.png`; words stay in `data/cdi3/`). 974 forms of the 100-word
  form, ages 28 to 50 months, a Prolific sample; 39 with nothing ticked are left out.
  - Age: mean score 30 of 100 at 28-30 months, 50 at 43-50; 1.17 words a month (se 0.11);
    split-half reliability 0.96; every item rises with age.
  - Items: item-rest correlations median 0.54; logit share ticking against model
    difficulty -0.65 for the words shared with Words & Sentences, -0.70 for off-form
    words against the fit's line.
  - Against Wordbank Words & Sentences at 28-30 months (23 shared words; Wordbank share
    0.71):

    | norming ages | forms | share | correlation across words | slope, logit on logit (se) |
    |---|---|---|---|---|
    | 28-30 | 110 | 0.64 | 0.84 | 0.87 (0.13) |
    | 31-36 | 345 | 0.69 | 0.87 | 0.83 (0.11) |
    | 37-42 | 230 | 0.74 | 0.80 | 0.66 (0.11) |
    | 43-50 | 250 | 0.82 | 0.72 | 0.58 (0.12) |

  - Screening: 59 forms tick 3 or fewer of the 10 most ticked words, none with more than
    20 ticks; of 926 forms that can be tested, 6 have a tick pattern unrelated to the
    sample's item order and 23 a weakly related one; 94 fall below the 1st percentile of
    Rasch answers at their score (9 expected). Leaving out misfits and low forms moves the
    like-with-like step from -0.47 (0.27) to -0.56 (0.31) (lemma estimates).
  - Youngest screened forms against the fit:

    | forms | like-with-like step, line (se) | lemma (se) | common-unit shift from line (se) | by rank band | share ticking off-form words: observed / line with spread / lemma |
    |---|---|---|---|---|---|
    | to 33 months, 239 | -0.61 (0.48) | -0.64 (0.36) | -0.42 (0.33) | +0.03 / -0.62 / -1.38 | 0.21 / 0.26 / 0.16 |
    | to 30 months, 92 | -0.59 (0.47) | -0.70 (0.36) | -0.61 (0.37) | -0.15 / -1.07 / -1.64 | 0.19 / 0.24 / 0.13 |

    The step says off-form words are ticked a little less than shared words of equal model
    difficulty; the shift says they are a little easier than the line. Opposite signs, each
    within 2 se of zero. Bands beyond rank 1,000 have 12 and 17 chosen words.
  - The 210-word form's results (the pilot and Tango Test studies, which the export
    cannot tell apart) are not published: Mike set that sample aside, and one of the two
    studies sits in a collaborator's Web-CDI account.
- **False tokens' spread from the infant months alone** (`scripts/39_infant_false_tokens.R`,
  `results/infant_false_tokens.csv`; local, glmmTMB). The model's infant term on its own:
  negative binomial counts with the adult exposure as offset, child and group effects and
  normal lemma effects. 8 children with infant months, 703 tokens in 292 of 45,592 cells.
  Shape 0.64 (0.47 to 0.88). Log likelihood against the best: -6.3 at 0.37 (the better
  mode), -0.1 at 0.6, -3.6 at 1, -11.9 at 1.5 (the poorer mode's chain in `tb25_s1`),
  -108 for Poisson. So the infant months sit between the modes and choose neither; the
  better mode's smaller shape comes from the later months. Lemma effects' sd 1.9 here
  against 1.37 in the fit.
- **Batch tb26** (`sherlock/submit_tb26.sh`; `~/vocab-correct-tb26` on Sherlock, a copy of
  tb25 with its compiled model, R / scripts / tests at 291cb0a; submitted 2026-12-21, 4
  cores each on the lab node, settings as `tb25_v6_single_fade_s1`).
  - `tb26_rec` (56644029, 56644034; seeds 1, 2): **recovery at the fit's values on the full
    design.** Simulated with that fit's posterior medians and its 11 children's ability
    paths and rate effects (`sim_params_from_fit()`, `LEMMA_SIM_FROM`), every lemma. The
    simulated table is the fit's (87 / 473 / 2,796 off-form at 50 / 300 / 630 known,
    seed 1). Does the fit give it back?
  - `tb26_echo` (56644030, 56644041): **the same, and the child also says lemmas known or
    not**: 0.02 tokens per adult token of the lemma in every month after the infant months,
    the same for every lemma and age (`LEMMA_SIM_ECHO`). The model can only call these
    false tokens, whose rate it ties to the infant months by one log-linear age slope and
    to lemma effects, or call the lemmas known. Which way does the off-form total move?
    The rate is my choice: about the fitted false rate at 24 months, and 18% more off-form
    child-lemma pairs with tokens than without it (12,036 against 10,161).
  - `tb26_learn_init` (56644043): **the learnable fraction from the better mode.** Real
    data, chains started from post-warmup draws of chains 2 to 4 of `tb25_s1` (lp about
    -50,440) with l0 6 and l1 0.1, where the fraction is near 1 (`LEMMA_INIT_FROM`,
    `LEMMA_INIT_L`). If the chains stay near that log density with l0 high, the l0 of
    about -1.2 found before was a local mode.
  - Checked before submitting: `LEMMA_DRY=1` (builds the data and stops) gives the same
    simulated counts on Sherlock as on the laptop; a 12-iteration fit with the new starts
    began at the better mode's values. Summaries now keep chain means (`by_chain`).
  - Simulated against real data at the fit's values: child-lemma pairs with tokens from 17
    months 14,996 against 13,070; tokens per pair agree to the 75th percentile (on-form
    3 / 10 / 44 against 3 / 10 / 33; off-form 1 / 2 / 6 against 1 / 2 / 7) and are heavier
    above it (99th percentile 5,177 against 1,353 on-form), so token totals are 4 to 5
    times the real ones. The fit's heavy-tailed spreads overshoot the most frequent pairs.
- **Rare-word survey** (planned, not designed): a one-time push study to current BabyView
  families, parents ticking a frequency-stratified sample of off-form words alongside the
  CDI. It is the only check here that reaches the words that drive the top of the table,
  and it is on the same children as the transcripts.
- **Rare-word survey: design and a candidate draw** (`scripts/40_rare_word_survey.R`,
  `results/rare_word_survey_{candidates,bands}.csv`; a proposal, nothing fielded).
  - Where the off-form total comes from (fading-miss fit, words known): at 550 on-form
    lemmas known, 60% is beyond frequency rank 1,000 among off-form lemmas and 36% beyond
    rank 2,000. The fit expects a child there to know 19% of ranks 2,000-3,500 and 10% of
    the rest; if rare words were mostly unlearnable at these ages the rates would be a
    few percent. That gap is what a survey can settle, by band and not by word.
  - Current families (Airtable demographics, counts only, 2026-12-21): 25 children with
    no end date or end reason, median age 29 months, 10 over 36 months, none under 21;
    22 hear English 75% of the time or more. So nearly all are at or past the top of
    Words & Sentences by the time a survey goes out, and the anchor has to be a harder
    list.
  - **Anchors: some CDI-IIIR words, not the whole form (Mike, 2026-12-21).** 30 of the
    100 words, chosen by rule from the norming responses: among the half that go best
    with the rest of the form, evenly spaced from the most to the least ticked (0.73 to
    0.13 of forms; 4 are also on Words & Sentences). In the norming sample the score on
    them correlates 0.93 with the score on the other 70, and the ability of the median
    child has a standard error of 0.44 logits against 0.29 with the whole form, where
    abilities' sd is 1.96. What is given up is a norm-referenced score on the form; the
    comparison with the norming sample word by word is kept. The words are in
    `data/cdi3/rare_word_survey_anchors.csv` (git-ignored; the form is copyrighted).
    Words & Sentences as usual for children still in range.
  - The draw: 150 words a parent (15 / 25 / 40 / 40 / 30 over ranks to 500 / 1,000 /
    2,000 / 3,500 / beyond), two versions, random within band in proportion to word
    class, 30% reserves in draw order for words struck by hand, six adult catch words.
    The "other" class (interjections, sounds), swear words and CDI-III words are out of
    the pool. Expected ticks per parent at 450 / 550 / 600 known: 26 / 41 / 58 of 150.
  - The CHILDES lexicon's noise shows in the draw (spelling variants, fused forms such as
    "sposta", fragments, inflected forms): roughly one word in eight needs striking by
    hand before use. Not yet done; the striking is Mike's or a lab member's.
  - Open, for Mike: says only or understands / says; one list or two versions; whether
    former families are asked too; which of the current children have transcripts (the
    check of parents' ticks against words recorded needs them).

## 2026-12-22 — Batch tb26: recovery holds; stray tokens break the low end; the learnable fraction comes back

*Drafted with Claude Fable 5.2; not yet reviewed by a human.*

All five jobs finished (5 to 6.7 hours each, no divergences, no tree-depth hits). Summaries
in `fits/lemma_tb26/` (git-ignored); `results/recovery_lemma_tb26_{rec,echo}.csv`,
`results/lemma_table_tb26_learn_init.csv`.

- **Recovery at the fit's own values (`tb26_rec`, 2 seeds): the table comes back.** Off-form
  at 50 / 300 / 550 / 630 known, posterior median over truth: seed 1 1.12 / 1.07 / 1.03 /
  1.00, seed 2 0.87 / 0.89 / 0.90 / 0.93. The 90% band holds the truth at every score in
  both. Opposite signs, so no bias is visible with two data sets; the size (about 10%) is
  the sampling error of an 11-child design, and the band is honest about it. Max rhat
  1.02; the four chains agree (no second mode in simulated data, so the two modes in the
  real data come from something the model does not describe).
  - Parameters off in the same direction in both seeds: `e1` 0.33 and 0.31 against 0.47
    (the fading miss rate at a word's birth), `f1` 1.29 / 1.30 against 1.37, `alpha_f`
    0.34 / 0.33 against 0.37, `r1` -0.31 / -0.38 against -0.53. **`e1` matters**: it
    enters the parent-report conversion. Not yet known whether the model underestimates
    it or the simulator's misses differ from the model's; to be checked before the
    report-scale table is called final.
- **Children also saying lemmas they do not know (`tb26_echo`, 0.02 tokens per adult
  token): the low end collapses and nothing warns of it.** Median over truth at 50 / 100 /
  200 / 300 / 400 / 500 / 550 / 600 / 630: seed 1 0.41 / 0.49 / 0.60 / 0.68 / 0.75 / 0.84 /
  0.89 / 0.97 / 1.06; seed 2 0.30 / 0.40 / 0.53 / 0.65 / 0.77 / 0.92 / 1.01 / 1.14 / 1.24.
  The band misses the truth at every score to 400 in both; rhat and the chains look fine.
  The fit takes the stray tokens as a higher, less dispersed false rate (`f0` -2.9 / -3.0
  against -3.64, `alpha_f` 0.72 / 0.66 against 0.37, `sigma_psi` 0.9 / 1.0 against 1.37)
  and a smaller lemma spread (`tau_off` 2.5 / 1.9 against 3.41), which reads low-scoring
  children's real tokens as false. So where speech of this kind exists, the table is too
  low below about 400 known and roughly right (within about 25%) above 500. The real
  fit's values (`tau_off` 3.4, `alpha_f` 0.37) do not look like these fits', which is
  weak evidence that stray tokens at this rate are not in the data; the hand check
  (the fit credits fewer real tokens than coders, most at low scores) points the same
  way as the simulation's error.
- **The learnable fraction from the better mode (`tb26_learn_init`): the chains did not
  stay.** Started from `tb25_s1` draws with l0 6 and l1 0.1 (log densities -50,395 to
  -50,635), all four went to l0 -1.30 (-1.62 to -0.92), l1 1.02 (0.89 to 1.18), lp about
  -50,590 to -50,604: the place found before from other starts (tb24, tb25 fraction run).
  So the low fraction is not a product of where the chains begin, and the 2026-12-18
  reading (a local mode) is not supported by this test. Its table: 153 / 245 / 394 /
  529 / 673 / 851 / 971 / 1,149 / 1,384 against the no-fraction 78 / 144 / 281 / 438 /
  645 / 967 / 1,242 / 1,756 / 2,784: twice as high at 50, equal near 400, 12% lower at
  500, 22% lower at 550, half at 630. Learnable share by frequency band at the medians:
  0.89 / 0.68 / 0.43 / 0.19 / 0.07 (ranks to 500 / 1,000 / 2,000 / 3,500 / beyond).
  - Not settled by this: `alpha_f`, `b` and `alpha_r` have rhat 1.11 to 1.12 (one chain
    apart; the tables agree to 4% across chains); log density is not a comparison of the
    two models; and a chain leaving a start does not show the model is right. **The test
    that would: fit the fraction model to the `tb26_rec` simulations, where every lemma
    is learnable.** If it finds l0 near -1.3 there too, the low fraction is something the
    model does to any data of this shape; if it finds l0 high, the real data are asking
    for it.
  - For the survey: per parent the two fits expect 42 against 35 ticks of 150 at 550
    known, and in the two rare bands (25 families, 70 words) 272 against 141 ticks at
    550, 149 against 108 at 450. The rare bands separate them for the more advanced
    children.
- **Where the table stands.** `results/vocab_table.csv` is the no-fraction fit. Between
  the two real-data fits the off-form count differs by a factor of 2 at 50 known and by
  22% at 550, more than the table's own band at the low end. The table is provisional
  until the fraction question is settled.
- **Submitted (Mike: yes), `tb27_rec_learn`** (`sherlock/submit_tb27.sh`; jobs 56729118,
  56729121): the fraction model on the two `tb26_rec` simulations (every lemma learnable),
  each chain started from a draw of the no-fraction fit of the same data with l0 6 and
  l1 0.1, as `tb26_learn_init` was on the real data. Read: l0 and l1, and the table against
  the simulations' truth.

## 2026-12-24 — tb27: the fraction model does not invent a low fraction

Drafted with Claude Opus 5.6; not yet reviewed by a human. Both jobs completed on
2026-12-22 (5.2 h each), no divergences or tree-depth hits, max rhat 1.007 / 1.011, chains
agree. Summaries in `fits/lemma_tb27/` (git-ignored); `results/recovery_lemma_tb27_rec_learn.csv`.

- **On data where every off-form lemma is learnable, the fraction stays high.** l0 2.24
  (0.73 to 5.05) and 2.54 (0.68 to 5.13), against -1.30 (-1.62 to -0.92) on the real data;
  prior N(3, 1.5). The simulations' posteriors for l0 are close to the prior (they say
  "not low", not how high), and the real one is far outside both. Learnable share by band
  (ranks to 500 / 1,000 / 2,000 / 3,500 / beyond) at the medians: 1.00 / 0.99 / 0.97 / 0.87 /
  0.59 and 0.99 / 0.98 / 0.96 / 0.92 / 0.83, against 0.89 / 0.68 / 0.43 / 0.19 / 0.07 on the
  real data. The start was the same kind (no-fraction draws, l0 6, l1 0.1).
- **What the fraction costs when it is not needed**: up to 12% at the very top. Median over
  truth at 50 / 300 / 550 / 630: 1.13 / 1.04 / 0.96 / 0.88 and 0.91 / 0.89 / 0.87 / 0.86 (the
  no-fraction fits: 1.12 / 1.07 / 1.03 / 1.00 and 0.87 / 0.89 / 0.90 / 0.93). The band misses
  the truth from 550 in the second. On the real data the fraction lowers the table by 22% at
  550 and 50% at 630, against 3-7% and 7-12% here.
- **Reading.** The low fraction on the real data is neither the starting point (tb26) nor
  something the model does to any data of this shape. The local-mode reading of 2026-12-18
  is dropped: the real data differ from the no-fraction model's own simulations in a way
  the fraction absorbs. **It does not follow that rare words are unlearnable.** Any reason
  for rare lemmas to leave fewer tokens than the no-fraction model expects would look the
  same: rare words used in bursts or by few homes (the home rates vary more for rarer
  words, 2026-12-18), rare words lost in transcription, a real-token spread that grows with
  rarity (`alpha_r` is one number here). Earlier notes said "if l0 stays high here, the real
  data are asking for the low fraction"; that is right only in this wider sense.
- **The table** is unchanged and still provisional; the no-fraction fit is no longer the
  safer of the two by default. The two agree within about 21% from 300 to 500 known and disagree
  below and above.
- **Next (not submitted, for Mike)**: simulate all-learnable data in which the spread of
  real-token use grows with rarity, at a size taken from the home-rate estimates, and fit
  the fraction model. If l0 goes low there, uneven use of rare words is enough to explain
  it; if not, that explanation is out. Needs a small change to the simulator, with a test.

## 2026-12-24 — The model misses bursts of repeats; tb28 tests what they do (Mike: "Build and submit")

Drafted with Claude Opus 5.6; not yet reviewed by a human.

- **What was planned and why it changed.** The plan was real tokens spread more unevenly over
  children for rarer words, by as much as adult use differs between homes. Before
  submitting, simulated counts were compared with the children's (single-child homes,
  months 17 to the last CDI, off-form). With that change, at either of two sizes, they
  were the same as without it, so the run could only have repeated tb27. Not run, and the
  code for it not kept.
- **The comparison shows a misfit of the model itself** (`scripts/41_burst_size.R`,
  `results/burst_size.csv`; means of 6 simulated data sets at the `tb25_s1` medians):

  | off-form frequency rank | 0-500 | 500-1,000 | 1,000-2,000 | 2,000-3,500 | 3,500+ |
  |---|---|---|---|---|---|
  | child-word pairs said, real / simulated | 2,085 / 2,154 | 1,031 / 965 | 1,077 / 918 | 610 / 490 | 254 / 177 |
  | tokens, real / simulated | 31,080 / 47,848 | 5,165 / 2,699 | 3,638 / 1,748 | 1,879 / 661 | 572 / 205 |
  | share of pairs said once | .28 / .30 | .38 / .53 | .48 / .68 | .53 / .81 | .59 / .89 |
  | said twice: both in one month | .38 / .17 | .49 / .13 | .52 / .12 | .61 / .13 | .67 / .12 |

  Children say rare words in bursts: several times in a month and then not again. The model
  takes every token as separate evidence at a steady rate. The low-fraction fit's
  simulations miss the first three rows in the same way (checked by hand, not in the csv).
- **Correction to the entry above**: it said the fraction absorbs rare words leaving *fewer*
  tokens than the model expects. They leave more pairs and nearly three times the tokens.
  What could push the fraction down is the clustering: a steady model of words said two or
  three times each has to give known rare words a high rate, and then silence on the
  others reads as "not learnable". A conjecture; tb28 tests it.
- **Simulator**: `par$burst`, `par$burst_false` (`r_bursts()`; 1, the default, is the old
  output draw for draw): tokens come in episodes of 1 + geometric tokens, same mean count.
- **Size, from the children's counts**: 2 real and 1.2 false tokens per episode, b 0.5 (fit:
  0.95), r0 -1.625 (fit: -2.03). Best of a 16-setting grid on the 20 numbers above; rms log
  ratio 0.14 against 0.83 at the fit. **Every word is learnable in it**, so the counts do not
  need unlearnable words; they do not exclude them either. b and r0 moved with the bursts, so
  tb28 differs from tb26/tb27 in all of these. Not matched: heavy use of the most frequent
  words (simulated children say them too much), and repeats among the 500 most frequent
  off-form words are a little too bursty.
- **Submitted, tb28** (`sherlock/submit_tb28.sh`, code copy `~/vocab-correct-tb28` at 1790c09),
  two seeds, same true table as tb26/tb27:
  - `tb28_burst` (56955024, 56955029): the no-fraction model. Added to what Mike approved,
    because the current table comes from this model and it has now been shown to miss the
    bursts. Read: the table against the truth.
  - `tb28_burst_learn` (56955027, 56955034; each waits for its pair): the fraction model,
    started from those draws with l0 6, l1 0.1. Read: l0, l1, table. Near -1.3: bursts
    alone can produce the real data's low fraction. High as in tb27: they do not, at
    this size.
- If the tables come out biased, the model needs bursts (for example counting episodes or
  months with a word instead of tokens) before the table can be called final.
