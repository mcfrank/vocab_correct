# Handoff: a generalized absolute vocabulary estimator from CDI data

*Drafted with Claude Fable 5.2; not yet reviewed by a human.*

This note starts a new project in its own repo. It is for a fresh agent session and for Mike.

## Bottom line

A raw CDI score undercounts vocabulary, and the undercount grows with the score. Mayor &
Plunkett (2011) corrected for this, but most of their correction at high scores rests on one
child's diary. The goal here is an estimator of a child's total productive vocabulary (and of
sub-vocabularies such as verbs) from a CDI, with stated uncertainty, calibrated on many
children. The first job is to find out whether the calibration data exist. Without them the
central correction cannot be estimated.

Why it matters:

- **Absolute scale.** CDI scores hit a ceiling near 30 months. Anything stated in "words" needs
  a count that does not.
- **Tolerance Principle.** The test of N / ln N needs N, the number of verbs a child knows, not
  the number on a checklist or the number seen in a transcript.
- **`standard_model_2`.** Its growth model is fit to CDI items. An absolute scale would let its
  rates be stated in real words.

## What Mayor & Plunkett did

Paper: `papers/Developmental Science - 2010 - Mayor - A statistical estimate of infant and toddler vocabulary size from CDI analysis.pdf`
in the tolerance-principle repo (Developmental Science 14:4, 769–785). I read the full text.

**Setup.** For one age group, sort the CDI words by the proportion of children reported to know
them. Model that proportion as a sigmoid in rank i with two parameters: a (location: how many
words half the children know) and b (slope: how much children's vocabularies overlap; larger b
means less overlap). The area under the curve is mean vocabulary. Data: the LEX2005 norming
database (about 1,800 children), Words & Sentences production at 16–30 months and Words &
Gestures comprehension at 8–18 months.

**First correction (idiosyncratic words).** The curve does not stop at the end of the form
(W = 680 words). Its tail past rank W is words known to few children. With b fixed, a raw score
V maps to a unique a, and the first-corrected vocabulary is the whole area:

- solve V = b·ln[(1 + e^(a/b)) / (1 + e^((a−W)/b))] for a
- first-corrected size y = b·ln(1 + e^(a/b))

They found b roughly constant with age and used b = 180 for production (over 20 months) and
b = 100 for comprehension (over 11 months). This step uses CDI data only.

**Second correction (common words left off the form).** They assume the share of omitted words
grows linearly with vocabulary, so total = y·(1 + α·V). The single parameter α is fit to
Robinson & Mervis (1999): one boy, diary and CDI compared monthly from about 10 to 24 months.
This step cannot be done from CDI data. The paper says so directly.

**Checks they report.**

- Fit to that child: RMS error 22.8 words; CDI 545 gives 1,277.9 against 1,275 in the diary.
- Leave-one-point-out on the same child: mean relative error 3.5%.
- The best-fitting b for that child is 180, the population value.
- Two other children are "consistent": the Speechome child (517 types at 24 months, 265 on the
  form) and Haggerty's 1929 one-day record (693 types, 302 on the form), each with large
  uncertainty.

**Headline numbers.** A CDI of 675 maps to 2,877 words. The mean at 30 months moves from 518.6
to 1,313.6. The first correction alone is about 18% at 30 months.

**Limits they state.** One child constrains α. Diaries undercount too, so the estimate is a
lower bound. The comprehension mapping borrows α from production. Typically developing
children only. The model cannot say which words are missing.

**Reimplementation check (mine).** With the formulas above and b = 180, a CDI of 545 gives a
first-corrected 656, so α ≈ 0.00174 reproduces 1,277.9. That α predicts 2,867 for a CDI of 675,
against their 2,877. So at 545 the first correction adds 20% and the single-child correction
nearly doubles the result. The printed sigmoid (their Equation 3) was garbled in text
extraction; I inferred it from the area formulas. Check it against the PDF.

## The generalization to evaluate

1. **Item-response model in place of the rank curve.** Fit item difficulties and child
   abilities on Wordbank. This uses word identity, gives per-child uncertainty, and removes the
   assumption that every age group shares one curve shape.
2. **Off-form words from frequency.** Estimate how item difficulty depends on child-directed
   frequency (CHILDES) and word class, then integrate over the lexicon of words not on the
   form.
3. **Calibration on paired children.** For children with both a CDI and speech samples, treat
   the two as imperfect lists of one vocabulary. On-form words give the detection rate of a
   known word in m tokens (capture–recapture). Off-form words seen in speech then give the
   off-form total (detection-weighted or unseen-species estimation).

Weak points, stated plainly:

- **Step 2 is not identified from CDI data.** Form words were chosen because children learn
  them early. A frequency-to-difficulty relation learned on them will not transfer to
  unselected words without an assumption about that selection. This is Mayor & Plunkett's
  second correction again.
- **Step 3 carries the project.** If paired data are scarce, the estimator is a model-based
  guess with a wider error bar than theirs, not a better answer.
- **Transcripts undercount.** Rare words need dense sampling, and children's usage is bursty
  and idiosyncratic. Detection rates for form words may not hold for off-form words.
- **Parent report has its own errors,** which capture–recapture must model, not assume away.
- **A simpler design may do.** Keeping their functional form and re-estimating α with
  uncertainty from several children would already be an advance. Evaluate that first.

Existing work to start from, both in the tolerance-principle repo:

- `notes/vocab_estimators.md`: a review of unseen-types estimators (Hidaka, Chao, Good–Toulmin,
  Horvitz–Thompson, detection models), with each claim tagged by how it was checked.
- `sims/paired_calibration.py`: a simulation of step 3 for verbs.

## Link to the BabyView work

Aim 1 of the tolerance-principle project is the verb-only case of step 3: 23 BabyView children
with CDIs and transcripts. Those transcripts are not yet usable for it. A substantial share of
tokens labelled as the child's look like adult speech, and many transcribed words have weak
acoustic support. Neither is confirmed by human listening yet; a listening check and a larger
pilot are in progress. This project must not depend on
BabyView detections at first. A leakage-corrected BabyView calibration may come later.

## Resources

- Skills: `cdi-vocabulary-data` (measurement, IRT, artifacts), `wordbank` (data access),
  `redivis`.
- `~/Projects/standard_model_2`: Wordbank IRT models (`model/stan/`, `model/R/helpers.R`,
  `model/README.md`).
- `~/Projects/tolerance-principle/data/babyview/`: aggregate, pseudonymized exports (CDI items
  and admins, verb counts). Public and safe to read.

## First tasks, in order

1. **Literature since 2011.** Find later work on total vocabulary from CDI scores and
   criticisms of this method. Nothing is asserted here: the earlier notes list leads seen only
   in search summaries (a 2014 Mayor & Plunkett follow-up, Segbers & Schroeder 2017). Verify
   before citing.
2. **Paired data.** List public datasets with a CDI plus dense human-transcribed speech or a
   diary for the same child. I have not checked which CHILDES corpora have CDIs. This decides
   feasibility.
3. **One sanity check.** On English Words & Sentences production in Wordbank, how well does
   child-directed frequency predict item difficulty, within word class?
4. **Design decision.** Write a one-page recommendation: full model, the simpler
   re-estimation, or stop.

## Data rules

- BabyView transcripts, audio and frames are restricted. A coding agent must not read or
  display them. Only schemas and aggregates may be inspected, and nothing raw goes in a repo.
- Wordbank and CHILDES are public.
- Lab policy: no paper prose from the agent; a disclosure line naming the model on anything
  generated; tests and readable docs for reusable functions; log decisions for Mike to check.

## Open questions for Mike

- Repo name and home, and whether it should be public from the start.
- Scope: English production first, or comprehension and other languages from the outset?
- Is the target a per-child estimate with uncertainty, or corrected population norms?
- Does the lab have unpublished paired CDI and transcript data that could calibrate this?
- Should the estimator live in the `standard_model_2` model as a component, or stand alone?
