// Transcript-calibrated vocabulary model, v2: rates per adult token.
//
// Knowledge (unchanged from v1).  Child i first produces lemma w at a latent time T_iw:
//   P(T_iw <= t) = inv_logit((theta_i(t) - delta_w) / s_w),
//   theta_i(t)   = xi_i + kappa_i * log(t / a0)            (accelerating accumulator)
// On-form lemmas: delta_w fixed from Wordbank, s_w = 1.
// Off-form lemmas: delta_w = a_off[class] + beta_off[class] * (lp0 - log p_w), s_w = s_off.
//
// CDI (unchanged).  The parent's answer equals "T_iw has passed", with false-alarm
// rate e0 and miss rate e1.
//
// Transcript.  K_iw = child-labelled tokens of lemma w in the child's window. The
// exposure is how often the people around that child say the lemma: pA_iw (the lemma's
// share of their speech) times N_it (their tokens in month t).
//   false tokens  pA_iw * N_it * exp(f0 + f1 * age + u_i + h[group])
//                 * exp(psi_w); group = on/off form x class; psi_w is a lemma effect
//                 (the recogniser has favourite words), shared with the infant null
//   real tokens   the same exposure * exp(r0 + r1 * age + v_i + c[class]) * (pA_iw / p0)^(b - 1),
//                 only after T_iw
//   False and real counts are each gamma-Poisson, with shapes alpha_f and alpha_r
//   (a known word may still be said rarely by a given child).
// T_iw is summed out over the child's time grid.
//
// Infant null.  Before the child can talk every child-labelled token is false, so
//   K0_iw ~ NegBinomial2(pA_iw * N0_i * exp(f0 + f1 * age0_i + u_i + h[group]), alpha_f)
//   (times exp(psi_w))
// pins the false rate, its child effects and its group offsets. The lemma effects psi_w
// are computed from the same months before fitting and enter as data.

functions {
  // log P(K | false mean lam0, real mean lam1) for each candidate onset.
  // False and real tokens are each gamma-Poisson (shapes af, ar). K = 0 is exact; for
  // K > 0 the sum is approximated by a negative binomial with the same mean and variance.
  vector count_lp(int K, real lam0, vector lam1, real af, real ar) {
    if (K == 0) return -af * log1p(lam0 / af) - ar * log1p(lam1 / ar);
    {
      vector[rows(lam1)] mu = lam0 + lam1;
      vector[rows(lam1)] phi = square(mu) ./ (square(lam0) / af + square(lam1) / ar);
      return lgamma(K + phi) - lgamma(phi) - lgamma(K + 1) + phi .* log(phi)
             - (phi + K) .* log(phi + mu) + K * log(mu);
    }
  }
}

data {
  int<lower=1> I;
  int<lower=1> Gmax;
  array[I] int<lower=1> G;
  matrix[I, Gmax] age;
  matrix<lower=0>[I, Gmax] N;            // other speakers' lexicon tokens at each grid point
  real<lower=0> a0;
  int<lower=1> C;

  int<lower=1> J;                        // on-form lemmas
  vector[J] delta_on;
  array[J] int<lower=1, upper=C> cls_on;
  array[I, J] int<lower=0> K_on;         // child-labelled tokens in the window
  matrix<lower=0>[I, J] pA_on;
  array[I] matrix[J, Gmax + 1] yk1;
  array[I] matrix[J, Gmax + 1] yk0;
  array[I] matrix[J, Gmax + 1] yu1;
  array[I] matrix[J, Gmax + 1] yu0;

  int<lower=1> B;                        // off-form bins (class x frequency)
  vector[B] lp_bin;
  array[B] int<lower=1, upper=C> cls_bin;
  vector<lower=0>[B] n_bin;
  int<lower=1> P;                        // off-form (child, lemma) pairs, sorted by child
  array[I] int<lower=1> os;              // first and last pair of each child
  array[I] int<lower=0> oe;
  array[P] int<lower=1, upper=B> po_bin;
  vector<lower=0>[P] po_pA;
  array[P] int<lower=0> po_K;
  int<lower=1> W_off;                    // off-form lemmas
  array[P] int<lower=1, upper=W_off> po_lem;

  vector<lower=0>[I] N0;                 // infant null: other speakers' tokens
  vector[I] age0;                        // and their token-weighted mean age
  array[I, J] int<lower=0> K0_on;
  array[P] int<lower=0> po_K0;

  real lp0;
  real<lower=0> p0;                      // reference probability for the exponent b
  // Lemma effects on the log false rate, estimated beforehand from the infant months
  // alone (R/model_data.R). Left free, they absorb real tokens of widely known lemmas.
  vector[J] psi_on;
  vector[W_off] psi_off;
}

transformed data {
  array[P] int po_cls;
  vector[P] po_lpA = log(po_pA / p0);
  matrix[I, J] lpA_on = log(pA_on / p0);
  for (n in 1:P) po_cls[n] = cls_bin[po_bin[n]];
}

parameters {
  vector[I] xi;
  vector<lower=0>[I] kappa;
  vector[C] a_off;
  vector<lower=0>[C] beta_off;
  real<lower=0> s_off;
  real f0;                               // log false rate per adult token at 24 months
  real f1;                               // change per 6 months
  vector[I] u;                           // child effect on the false rate
  vector[2 * C - 1] h_raw;               // group offsets (on-form class 1 = 0)
  real r0;                               // log real rate per adult token at 24 months
  real r1;
  vector[I] v;                           // child effect on the real rate
  vector[C - 1] c_raw;
  real b;
  real<lower=0> alpha_f;
  real<lower=0> alpha_r;
  real<lower=0, upper=0.5> e0;
  real<lower=0, upper=0.5> e1;
}

transformed parameters {
  vector[2 * C] h = append_row(0, h_raw);   // 1..C on-form classes, C+1..2C off-form
  vector[C] cc = append_row(0, c_raw);
  vector[B] mu_bin = a_off[cls_bin] + beta_off[cls_bin] .* (lp0 - lp_bin);
}

model {
  real l1e1 = log1m(e1);
  real le1 = log(e1);
  real le0 = log(e0);
  real l1e0 = log1m(e0);
  vector[J] epsi_on = exp(psi_on);
  vector[W_off] epsi_off = exp(psi_off);

  xi ~ normal(-3, 3);
  kappa ~ normal(11, 5);
  a_off ~ normal(4, 3);
  beta_off ~ normal(0.5, 0.5);
  s_off ~ lognormal(0, 0.5);
  f0 ~ normal(-2, 1);
  f1 ~ normal(0.3, 0.5);
  u ~ normal(0, 0.5);
  h_raw ~ normal(0, 0.5);
  r0 ~ normal(-2, 1);
  r1 ~ normal(0, 0.5);
  v ~ normal(0, 0.7);
  c_raw ~ normal(0, 0.5);
  b ~ normal(1, 0.2);
  alpha_f ~ lognormal(0, 1);
  alpha_r ~ lognormal(0, 1);
  e0 ~ beta(1, 30);
  e1 ~ beta(2, 30);

  for (i in 1:I) {
    int g = G[i];
    vector[g] ag = age[i, 1:g]';
    vector[g] th = xi[i] + kappa[i] * log((ag + 0.5) / a0);
    vector[g] Ni = N[i, 1:g]';
    real F = dot_product(Ni, exp(f0 + f1 * (ag - 24) / 6 + u[i]));
    vector[g] rr = Ni .* exp(r0 + r1 * (ag - 24) / 6 + v[i]);
    vector[g + 1] R;                     // real-rate exposure from grid point k onward
    vector[C] er = exp(cc);
    vector[2 * C] Fh = F * exp(h);
    vector[C] h_off = h[(C + 1):(2 * C)];
    matrix[B, g] Foff = inv_logit((rep_matrix(th', B) - rep_matrix(mu_bin, g)) / s_off);
    matrix[B, g + 1] lq_off;
    R[g + 1] = 0;
    for (k in 1:g) {
      int kk = g + 1 - k;
      R[kk] = R[kk + 1] + rr[kk];
    }
    for (bb in 1:B) {
      lq_off[bb, 1] = log(Foff[bb, 1] + 1e-12);
      for (k in 2:g) lq_off[bb, k] = log(Foff[bb, k] - Foff[bb, k - 1] + 1e-12);
      lq_off[bb, g + 1] = log1m(Foff[bb, g]);
    }

    // Off-form lemmas
    for (n in os[i]:oe[i]) {
      int c = po_cls[n];
      real lam0 = po_pA[n] * Fh[C + c] * epsi_off[po_lem[n]] + 1e-12;
      vector[g + 1] lam1 = po_pA[n] * er[c] * exp((b - 1) * po_lpA[n]) * R;
      target += log_sum_exp(lq_off[po_bin[n]]' + count_lp(po_K[n], lam0, lam1, alpha_f, alpha_r));
    }

    // On-form lemmas
    {
      matrix[J, g] Fon = inv_logit(rep_matrix(th', J) - rep_matrix(delta_on, g));
      matrix[J, g + 1] lC = l1e1 * yk1[i][ : , 1:(g + 1)] + le1 * yk0[i][ : , 1:(g + 1)]
                            + le0 * yu1[i][ : , 1:(g + 1)] + l1e0 * yu0[i][ : , 1:(g + 1)];
      for (j in 1:J) {
        int c = cls_on[j];
        vector[g + 1] lq;
        real lam0 = pA_on[i, j] * Fh[c] * epsi_on[j] + 1e-12;
        vector[g + 1] lam1 = pA_on[i, j] * er[c] * exp((b - 1) * lpA_on[i, j]) * R;
        lq[1] = log(Fon[j, 1] + 1e-12);
        for (k in 2:g) lq[k] = log(Fon[j, k] - Fon[j, k - 1] + 1e-12);
        lq[g + 1] = log1m(Fon[j, g]);
        target += log_sum_exp(lq + lC[j]' + count_lp(K_on[i, j], lam0, lam1, alpha_f, alpha_r));
      }
    }

    // Infant null
    if (N0[i] > 0) {
      real base = N0[i] * exp(f0 + f1 * (age0[i] - 24) / 6 + u[i]);
      K0_on[i] ~ neg_binomial_2(base * pA_on[i]' .* exp(h[cls_on]) .* epsi_on + 1e-12, alpha_f);
      if (oe[i] >= os[i]) {
        po_K0[os[i]:oe[i]] ~ neg_binomial_2(
          base * po_pA[os[i]:oe[i]] .* exp(h_off[po_cls[os[i]:oe[i]]])
          .* epsi_off[po_lem[os[i]:oe[i]]] + 1e-12, alpha_f);
      }
    }
  }
}
