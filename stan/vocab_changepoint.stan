// Transcript-calibrated vocabulary model (v1).
//
// Knowledge.  Child i first produces lemma w at a latent time T_iw, with
//   P(T_iw <= t) = inv_logit((theta_i(t) - delta_w) / s_w),
//   theta_i(t)   = xi_i + kappa_i * log(t / a0)            (accelerating accumulator)
// On-form lemmas: delta_w fixed from Wordbank, s_w = 1.
// Off-form lemmas: delta_w = a_off[class] + beta_off * (lp0 - log p_w), s_w = s_off.
//   s_off absorbs word-to-word and child-by-word variation in off-form difficulty.
//
// CDI.  At each administration the parent's answer for an on-form lemma equals
// "T_iw has passed", with false-alarm rate e0 and miss rate e1.
//
// Transcript.  D_iw = 1 if lemma w appears at least once among child i's
// child-labelled tokens. Tokens labelled as the child are a mixture:
//   leak       share rho(age), drawn from the child's adult word distribution pA_iw
//   invention  share (1 - rho) * nu(age), drawn from p_w^eta (eta = 1: the reference
//              distribution; eta < 1: the recogniser favours rarer words)
//   real       the rest, spread over the lemmas the child knows in proportion to
//              gamma_iw * exp(c_prod[class] + b_prod * log p_w),
//              gamma_iw ~ Gamma(alpha, alpha) (a child's own favourite words)
// so P(D_iw = 0 | T_iw) = exp(-leak - invention) * (1 + phi * g_w * X_i(T) / alpha)^-alpha,
// where X_i(T) is the child's real-token exposure after T, normalised by the expected
// production weight of everything the child knows.
//
// T_iw is summed out over the child's time grid (months with tokens or a CDI).
// Off-form lemmas enter through frequency-by-class bins; lemmas never detected
// collapse to one term per (child, bin).

data {
  int<lower=1> I;                        // children
  int<lower=1> Gmax;                     // longest time grid
  array[I] int<lower=1> G;               // grid length per child
  matrix[I, Gmax] age;                   // age in months at each grid point
  matrix<lower=0>[I, Gmax] M;            // child-labelled lexicon tokens at each grid point
  real<lower=0> a0;                      // anchor age (months)
  int<lower=1> C;                        // word classes

  int<lower=1> J;                        // on-form lemmas
  vector[J] delta_on;
  vector[J] lp_on;                       // log reference probability
  array[J] int<lower=1, upper=C> cls_on;
  array[I, J] int<lower=0, upper=1> D_on;
  matrix<lower=0>[I, J] pA_on;           // child's adult probability of the lemma
  // CDI answers summarised for each candidate T (column g = "first known at grid
  // point g"; column G[i] + 1 = "not known by the end"):
  array[I] matrix[J, Gmax + 1] yk1;      // answered yes, known
  array[I] matrix[J, Gmax + 1] yk0;      // answered no, known   (miss)
  array[I] matrix[J, Gmax + 1] yu1;      // answered yes, unknown (false alarm)
  array[I] matrix[J, Gmax + 1] yu0;      // answered no, unknown

  int<lower=1> B;                        // off-form bins
  vector[B] lp_bin;
  array[B] int<lower=1, upper=C> cls_bin;
  vector<lower=0>[B] n_bin;              // lemmas per bin
  matrix<lower=0>[I, B] nz;              // lemmas never detected, per child and bin
  matrix<lower=0>[I, B] spA_z;           // sum of pA over those lemmas
  int<lower=0> N1;                       // detected off-form (child, lemma) pairs
  array[N1] int<lower=1, upper=I> i1;
  array[N1] int<lower=1, upper=B> b1;
  vector<lower=0>[N1] pA1;

  real lp0;                              // centring constant for log p
  real rho0_mean;                        // prior on leak share at 24 months (logit)
  real<lower=0> rho0_sd;
  real rho1_mean;                        // change in logit leak share per 6 months
  real<lower=0> rho1_sd;
}

parameters {
  vector[I] xi;
  vector<lower=0>[I] kappa;
  vector[C] a_off;
  real beta_off;
  real<lower=0> s_off;
  vector[C - 1] c_prod_raw;
  real b_prod;
  real<lower=0> alpha;
  real log_phi;
  real rho0;
  real rho1;
  real nu0;
  real nu1;
  real<lower=0> eta;
  real<lower=0, upper=0.5> e0;
  real<lower=0, upper=0.5> e1;
}

transformed parameters {
  vector[C] c_prod = append_row(0, c_prod_raw);
  vector[B] mu_bin = a_off[cls_bin] + beta_off * (lp0 - lp_bin);
  vector[J] gw_on = exp(c_prod[cls_on] + b_prod * (lp_on - lp0));
  vector[B] gw_bin = exp(c_prod[cls_bin] + b_prod * (lp_bin - lp0));
  real phi = exp(log_phi);
  // Distribution of invented tokens over the lexicon.
  vector[J] pinv_on = exp(eta * lp_on);
  vector[B] pinv_bin = exp(eta * lp_bin);
  {
    real Z = sum(pinv_on) + dot_product(n_bin, pinv_bin);
    pinv_on /= Z;
    pinv_bin /= Z;
  }
}

model {
  matrix[I, B] lmix0;                    // log P(no real token | child, bin)
  vector[I] R;                           // leaked tokens per unit pA
  vector[I] V;                           // invented tokens per unit p
  real l1e1 = log1m(e1);
  real le1 = log(e1);
  real le0 = log(e0);
  real l1e0 = log1m(e0);

  xi ~ normal(-3, 3);
  kappa ~ normal(11, 5);
  a_off ~ normal(3, 3);
  beta_off ~ normal(0.5, 1);
  s_off ~ lognormal(0, 0.5);
  c_prod_raw ~ normal(0, 1);
  b_prod ~ normal(1, 0.5);
  alpha ~ lognormal(0, 1);
  log_phi ~ normal(0, 0.5);
  rho0 ~ normal(rho0_mean, rho0_sd);
  rho1 ~ normal(rho1_mean, rho1_sd);
  nu0 ~ normal(-2.5, 1);
  nu1 ~ normal(0, 1);
  eta ~ normal(1, 0.3);
  e0 ~ beta(1, 30);
  e1 ~ beta(2, 30);

  for (i in 1:I) {
    int g = G[i];
    vector[g] ag = age[i, 1:g]';
    vector[g] th = xi[i] + kappa[i] * log((ag + 0.5) / a0);
    vector[g] rho = inv_logit(rho0 + rho1 * (ag - 24) / 6);
    vector[g] nus = inv_logit(nu0 + nu1 * (ag - 24) / 6);
    vector[g] Mi = M[i, 1:g]';
    vector[g] Mreal = Mi .* (1 - rho) .* (1 - nus);
    matrix[J, g] Fon = inv_logit(rep_matrix(th', J) - rep_matrix(delta_on, g));
    matrix[B, g] Foff = inv_logit((rep_matrix(th', B) - rep_matrix(mu_bin, g)) / s_off);
    // Expected production weight of everything the child knows at each grid point.
    row_vector[g] Gn = gw_on' * Fon + (n_bin .* gw_bin)' * Foff;
    vector[g + 1] X;                     // real-token exposure from grid point k onward
    R[i] = dot_product(Mi, rho);
    V[i] = dot_product(Mi, (1 - rho) .* nus);
    X[g + 1] = 0;
    for (k in 1:g) {
      int kk = g + 1 - k;
      X[kk] = X[kk + 1] + Mreal[kk] / Gn[kk];
    }

    for (b in 1:B) {
      vector[g + 1] lq;
      lq[1] = log(Foff[b, 1] + 1e-12);
      for (k in 2:g) lq[k] = log(Foff[b, k] - Foff[b, k - 1] + 1e-12);
      lq[g + 1] = log1m(Foff[b, g]);
      lmix0[i, b] = log_sum_exp(lq - alpha * log1p(phi * gw_bin[b] * X / alpha));
    }
    target += dot_product(nz[i], lmix0[i]) - R[i] * sum(spA_z[i])
              - V[i] * dot_product(nz[i], pinv_bin);

    {
      matrix[J, g + 1] lC = l1e1 * yk1[i][ : , 1:(g + 1)] + le1 * yk0[i][ : , 1:(g + 1)]
                            + le0 * yu1[i][ : , 1:(g + 1)] + l1e0 * yu0[i][ : , 1:(g + 1)];
      for (j in 1:J) {
        vector[g + 1] lq;
        vector[g + 1] lD0 = -alpha * log1p(phi * gw_on[j] * X / alpha)
                            - (pA_on[i, j] * R[i] + pinv_on[j] * V[i]);
        lq[1] = log(Fon[j, 1] + 1e-12);
        for (k in 2:g) lq[k] = log(Fon[j, k] - Fon[j, k - 1] + 1e-12);
        lq[g + 1] = log1m(Fon[j, g]);
        if (D_on[i, j] == 1) {
          target += log_sum_exp(lq + lC[j]' + log1m_exp(lD0));
        } else {
          target += log_sum_exp(lq + lC[j]' + lD0);
        }
      }
    }
  }

  for (n in 1:N1) {
    target += log1m_exp(lmix0[i1[n], b1[n]] - pA1[n] * R[i1[n]] - pinv_bin[b1[n]] * V[i1[n]]);
  }
}
