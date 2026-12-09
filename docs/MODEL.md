# The word-level vocabulary model

*Drafted with Claude Fable 5.2 from the code; not yet reviewed by a human.*

**The current model is `stan/vocab_lemma_conv.stan`, written up in `docs/model.qmd`
(PDF: `docs/model.pdf`). This file describes the earlier one and is kept for the record.**

This describes `stan/vocab_lemma.stan` and the data that `R/model_data.R` and
`R/fit_lemma.R` build for it. Where this file and the code disagree, the code is right.

**Status (2026-12-07): the model does not recover a known score-to-total table from
simulated data. Do not use its tables.** See `docs/DECISIONS.md`.

## The idea in one paragraph

For every child and word there is one hidden quantity: the month the child first
produces the word. The CDI gives a noisy view of it for the words on the form. The
transcript gives a noisy view of it for every word, mixed with tokens the child never
said. The model describes both views, sums over the hidden month, and reads off how
many off-form words a child at a given CDI score is expected to know.

## Notation

| symbol | meaning |
|---|---|
| `i` | child (34 in the current data) |
| `w` | lemma; 657 on-form (on the CDI), 5,080 off-form |
| `class(w)` | nouns, predicates, function words, other |
| `t` | age in months |
| `k = 1 … G_i` | child `i`'s grid months (step 3) |
| `N_it` | lexicon tokens from everyone except the child in month `t` |
| `pA_iw` | lemma `w`'s share of the speech around child `i` |
| `K_iw` | child-labelled tokens of `w` in the child's window |
| `K0_iw` | the same in the infant months (11 months and under) |

## 1. Knowledge

Each child has an ability that grows with log age (the accelerating accumulator):

```text
θ_i(t) = ξ_i + κ_i · log((t + 0.5) / 18),      κ_i > 0
```

`ξ_i` is ability at about 18 months and `κ_i` the growth rate. Child `i` knows lemma `w`
at month `t` when

```text
θ_i(t) − δ_w ≥ s_w · ε_iw,      ε_iw ~ standard logistic, fixed over time
```

which gives

```text
P(known by t) = logistic((θ_i(t) − δ_w) / s_w)
```

- `δ_w`: the lemma's difficulty.
- `ε_iw`: this child's quirk for this word. It is fixed and ability only rises, so each
  word has a single onset time `T_iw`.
- `s_w`: the size of the quirks. It is 1 for on-form lemmas and `s_off` (estimated) for
  off-form lemmas.

## 2. Difficulty

- **On-form:** `δ_w` is fixed at its Wordbank value. This sets the scale of everything.
- **Off-form:** `δ_w` is estimated, with a regression on rarity within class:

```text
δ_w = a[class] + β[class] · rarity_w + τ_off · z_w,      z_w ~ N(0, 1),  β ≥ 0
rarity_w = (median log CHILDES frequency of off-form lemmas) − (log frequency of w)
```

## 3. Time grid and onset probabilities

Child `i`'s grid is their CDI months plus their transcript months from 17 months to one
month after the last CDI (the window). Write `F_k = P(known by grid month k)`. The
onset probabilities are

```text
q_1     = F_1                (already known at the first grid month)
q_k     = F_k − F_{k−1}      (k = 2 … G)
q_{G+1} = 1 − F_G            (not known by the end of the window)
```

## 4. CDI report (on-form lemmas only)

At each administration the parent's answer is the truth with two error rates:

```text
P(says "produces" | known)     = 1 − e1
P(says "produces" | not known) = e0
```

Given onset `k`, the word is known at an administration that falls on grid month `k` or
later. Items a form does not ask are skipped. `e0` and `e1` are the same for every item,
child and form.

## 5. False tokens

A false token is a child-labelled token the child did not say. The model treats these
as other people's speech landing in the child's channel, so the rate is per adult token
of the same lemma:

```text
λ0_iw = pA_iw · exp(h[group(w)] + σ_ψ · ψ_w) · Σ_t N_it · exp(f0 + f1·(t − 24)/6 + u_i)
```

- `f0`, `f1`: log false rate per adult token at 24 months, and its change per 6 months.
- `u_i ~ N(0, 0.5)`: child effect.
- `h`: seven offsets for on/off-form by class (on-form nouns are the reference).
- `ψ_w ~ N(0, 1)`: lemma effect, for words the recogniser favours; `σ_ψ` is its spread.

## 6. Real tokens

Real tokens exist only from the onset month on. For onset `k`:

```text
λ1_iw(k) = c_iw · Σ_{t ≥ k} N_it · exp(r0 + r1·(t − 24)/6 + v_i)
c_iw     = p0 · exp(c[class(w)]) · (pA_iw / p0)^b,      p0 = 1e-4
λ1_iw(G+1) = 0
```

- `r0`, `r1`: log real rate per adult token at 24 months, and its change per 6 months.
- `v_i ~ N(0, 0.7)`: child effect. `c`: class offsets (nouns are the reference).
- `b`: with `b = 1` a child says a known word in proportion to how often the adults say
  it; with `b < 1` the child's usage is flatter across frequency than the adults'.

## 7. From rates to counts

`K_iw` is false plus real tokens. Each part is a gamma-Poisson (negative binomial) count,
with shapes `α_f` and `α_r`. The extra spread matters for real tokens: a child can know
a word and rarely say it.

```text
P(K = 0 | onset k) = (1 + λ0/α_f)^(−α_f) · (1 + λ1(k)/α_r)^(−α_r)             exact
P(K > 0 | onset k) ≈ NegBin(mean μ = λ0 + λ1(k),  shape φ = μ² / (λ0²/α_f + λ1(k)²/α_r))
```

The second line is an approximation that matches the mean and variance of the sum.

## 8. Infant months

At 11 months and under, every child-labelled token is taken to be false:

```text
K0_iw ~ NegBin(mean = pA_iw · exp(h + σ_ψ ψ_w) · N0_i · exp(f0 + f1·(age0_i − 24)/6 + u_i),
               shape = α_f)
```

`N0_i` is the other speakers' tokens in those months and `age0_i` their token-weighted
mean age. This pins the false-token parameters without help from the knowledge model.
Months 12 to 16 are not used.

## 9. Likelihood

For each child and lemma, sum over the unknown onset:

```text
on-form:   L_iw = Σ_{k=1}^{G+1} q_k · P(CDI answers | k) · P(K_iw | k)
off-form:  L_iw = Σ_{k=1}^{G+1} q_k · P(K_iw | k)
```

The full likelihood is the product over children and lemmas, times the infant-month
terms. Most off-form pairs have `K = 0`, and their sum has a closed form that the Stan
code uses for speed.

The design is a chain:

1. CDI answers on words of known difficulty locate each child's `θ_i(t)`.
2. On-form words calibrate the production process (`r0`, `r1`, `b`, `α_r`), because we
   roughly know when each was learned.
3. Off-form words have only tokens, so the same production process is run backwards to
   infer `δ_w` and `s_off`.

What separates false from real tokens: a word the recogniser favours is over-produced
by every child, infants included; a word that is known is produced only by children
able enough to know it.

## 10. Priors

| parameter | prior |
|---|---|
| `ξ_i` | N(−3, 3) |
| `κ_i` | N(11, 5), positive |
| `a[class]` | N(4, 3) |
| `β[class]` | N(0.5, 0.5), positive |
| `τ_off` | N(0, 1.5), positive |
| `s_off` | LogNormal(0, 0.5) |
| `f0`, `r0` | N(−2, 1) |
| `f1` | N(0.3, 0.5) |
| `r1` | N(0, 0.5) |
| `u_i` | N(0, 0.5) |
| `v_i` | N(0, 0.7) |
| `h`, `c` | N(0, 0.5) |
| `σ_ψ` | N(0, 1), positive |
| `b` | N(1, 0.2) |
| `α_f`, `α_r` | LogNormal(0, 1) |
| `e0` | Beta(1, 30) |
| `e1` | Beta(2, 30) |

Children are not pooled: `ξ_i` and `κ_i` have fixed priors, and the spreads of `u_i`
and `v_i` are fixed, not estimated.

## 11. The table

For an on-form lemma count `s`, find the ability `θ*_s` at which the expected on-form
count equals `s`, then count the off-form lemmas expected to be known there:

```text
Σ_{on-form w} logistic(θ*_s − δ_w) = s
off(s) = Σ_{off-form w} logistic((θ*_s − δ_w) / s_off)
```

`top(s)` is the same sum over the 1,000 most frequent off-form lemmas. Scores are counts
of on-form lemmas out of 657, not raw CDI item scores.

A larger `s_off` flattens `off(s)`: more off-form words at low scores and fewer at high
ones.

## Inputs treated as known

- **On-form difficulties** from Wordbank, with spread 1.
- **Adult word shares** `pA_iw`. These are estimated from each child's adult counts
  `A_iw` (total `A_i`) by shrinking toward the pooled share `p_w`:

```text
pA_iw = (A_iw + k) / (A_i + k / p_w),      k fitted by maximum likelihood
```

  The model then uses them as if exact (`eb_adult_probs()` in `R/model_data.R`).

## Known gaps and approximations

- **Adult word shares are plugged in.** Run v3d showed this explains about half of the
  recovery error at low scores and none at high scores.
- **One kind of false token.** Step 5 covers speech that was not the child's. A token
  where the child spoke and the recogniser wrote a different word should scale with the
  child's own speech, and there is no term for it.
- **The false rate after infancy is extrapolated.** It is observed directly only at 11
  months and under, and carried to the window through `f1`.
- **Other children's speech** is counted with the adults' in `N_it`; siblings are not
  treated separately.
- **`K > 0` uses a moment-matched negative binomial**, not the exact distribution of
  the sum.
- **Monthly grid.** Onset falls on a grid month, and real tokens count from the whole
  onset month.
- **The table is evaluated at a single ability per score.** It ignores the spread of
  abilities among children with the same score.
