// Word-level vocabulary model with an exact count distribution.
//
// Same process and data as stan/vocab_lemma.stan (read its header first), except for
// the counts. For one child and one lemma:
//   false tokens ~ Poisson(lam0)            lam0 = false rate x adult probability x psi_w
//   real tokens  ~ Poisson(lam1(onset) * g) g ~ gamma(alpha_r, alpha_r), mean 1
// g is the child's own taste for the word (a favourite word has g well above 1), and
// alpha_r says how much children's tastes vary. The total is Poisson(lam0 + lam1 * g)
// given g, so nothing is approximated:
//   * pairs with no token: g is integrated out in closed form,
//       P(K = 0 | onset) = exp(-lam0) * (1 + lam1 / alpha_r)^(-alpha_r);
//   * pairs with tokens: g is a parameter (on the log scale: lg_off, lg_on), one per pair.
// vocab_lemma.stan also gives the false tokens a gamma spread (alpha_f) and then
// approximates the distribution of the sum; here false tokens are Poisson.
// fix_s = 1 fixes the child-by-word spread of off-form lemmas at 1, the on-form value.
// Like vocab_lemma.stan, the code is whole-matrix arithmetic for stanc --O1.

data {
  int<lower=1> I;
  int<lower=1> Gmax;
  array[I] int<lower=1> G;
  matrix[I, Gmax] age;
  matrix<lower=0>[I, Gmax] N;            // other speakers' lexicon tokens at each grid point
  real<lower=0> a0;
  int<lower=2> C;

  int<lower=1> J;                        // on-form lemmas
  vector[J] delta_on;
  array[J] int<lower=1, upper=C> cls_on;
  array[I, J] int<lower=0> K_on;         // child-labelled tokens in the window
  matrix<lower=0>[I, J] pA_on;
  array[I] matrix[J, Gmax + 1] yk1;
  array[I] matrix[J, Gmax + 1] yk0;
  array[I] matrix[J, Gmax + 1] yu1;
  array[I] matrix[J, Gmax + 1] yu0;

  int<lower=1> W;                        // off-form lemmas
  array[W] int<lower=1, upper=C> cls_off;
  vector[W] rar_off;                     // rarity: reference log frequency minus the lemma's
  matrix<lower=0>[I, W] pA_off;
  int<lower=0> nZ;                       // off-form pairs with no child-labelled token,
  array[I] int<lower=1> zs;              //   sorted by child; first and last pair of each
  array[I] int<lower=0> ze;
  array[nZ] int<lower=1, upper=W> z_lem;
  int<lower=0> nP;                       // off-form pairs with at least one
  array[I] int<lower=1> ps;
  array[I] int<lower=0> pe;
  array[nP] int<lower=1, upper=W> p_lem;
  array[nP] int<lower=1> p_K;

  int<lower=0> nPn;                      // on-form pairs with at least one child-labelled
  array[I] int<lower=1> pns;             //   token, sorted by child
  array[I] int<lower=0> pne;
  array[nPn] int<lower=1, upper=J> pn_lem;
  array[nPn] int<lower=1> pn_K;

  vector<lower=0>[I] N0;                 // infant null: other speakers' tokens
  vector[I] age0;                        // and their token-weighted mean age
  array[I, J] int<lower=0> K0_on;
  array[I, W] int<lower=0> K0_off;

  real<lower=0> p0;                      // reference probability for the exponent b

  int<lower=1> S;                        // score-to-total table
  vector[S] th_score;                    // ability at which the expected on-form count is each score
  vector<lower=0, upper=1>[W] top;       // 1 for the most frequent off-form lemmas
  int<lower=0, upper=1> fix_s;           // 1: s_off is 1; 0: estimated
}

transformed data {
  int H = 2 * C - 1;
  real lp0 = log(p0);
  vector[W] onesW = rep_vector(1, W);
  vector[J] onesJ = rep_vector(1, J);
  row_vector[Gmax + 1] onesG = rep_row_vector(1, Gmax + 1);
  vector[Gmax + 1] colG = rep_vector(1, Gmax + 1);
  vector[Gmax + 1] first = rep_vector(0, Gmax + 1);
  matrix[Gmax, Gmax + 1] last = rep_matrix(0, Gmax, Gmax + 1);   // row g: 1 in column g + 1
  matrix[Gmax + 1, Gmax] U = rep_matrix(0, Gmax + 1, Gmax);       // R = U * (rate by month)
  matrix[Gmax, Gmax + 1] Dq = rep_matrix(0, Gmax, Gmax + 1);      // F * Dq = F_k - F_{k-1}
  // class indicators
  matrix[W, C] Xa = rep_matrix(0, W, C);
  matrix[W, C] Xar = rep_matrix(0, W, C);
  matrix[W, H] Xh_off = rep_matrix(0, W, H);
  matrix[J, H] Xh_on = rep_matrix(0, J, H);
  matrix[W, C - 1] Xc_off = rep_matrix(0, W, C - 1);
  matrix[J, C - 1] Xc_on = rep_matrix(0, J, C - 1);
  // per child
  array[I] matrix[Gmax, I] Tx;           // picks the child's own effect
  array[I] matrix[Gmax, I] Tk;           // the same times log(age / a0)
  array[I] vector[Gmax] agc;             // (age - 24) / 6
  array[I] vector[Gmax] Nv;
  array[I] vector[W] pAo;
  array[I] vector[W] lpAo;
  array[I] vector[W] zmask;              // 1 where the pair has no child-labelled token
  array[I] vector[W] K0o;
  array[I] vector[J] pAn;
  array[I] vector[J] lpAn;
  array[I] vector[J] K0n;
  array[I] vector[J] zn;                 // 1 where the on-form pair has no token
  array[I] matrix[J * (Gmax + 1), 4] Yc; // CDI answer counts, one column per error term
  matrix[J, Gmax] DON = rep_matrix(delta_on, Gmax);
  vector[nP] p_Kv = to_vector(p_K);
  vector[nPn] pn_Kv = to_vector(pn_K);
  real cst = 0;                          // terms of the likelihood that are constant
  first[1] = 1;
  for (k in 1:Gmax) {
    last[k, k + 1] = 1;
    Dq[k, k] = 1;
    Dq[k, k + 1] = -1;
    for (j in k:Gmax) U[k, j] = 1;
  }
  for (w in 1:W) {
    Xa[w, cls_off[w]] = 1;
    Xar[w, cls_off[w]] = rar_off[w];
    Xh_off[w, C - 1 + cls_off[w]] = 1;
    if (cls_off[w] > 1) Xc_off[w, cls_off[w] - 1] = 1;
  }
  for (j in 1:J) {
    if (cls_on[j] > 1) {
      Xh_on[j, cls_on[j] - 1] = 1;
      Xc_on[j, cls_on[j] - 1] = 1;
    }
  }
  for (i in 1:I) {
    Tx[i] = rep_matrix(0, Gmax, I);
    Tk[i] = rep_matrix(0, Gmax, I);
    for (k in 1:Gmax) {
      Tx[i][k, i] = 1;
      Tk[i][k, i] = k <= G[i] ? log((age[i, k] + 0.5) / a0) : 0;
    }
    agc[i] = (age[i]' - 24) / 6;
    Nv[i] = N[i]';
    pAo[i] = pA_off[i]';
    lpAo[i] = log(pA_off[i]' / p0);
    pAn[i] = pA_on[i]';
    lpAn[i] = log(pA_on[i]' / p0);
    K0o[i] = to_vector(K0_off[i]);
    K0n[i] = to_vector(K0_on[i]);
    zmask[i] = rep_vector(0, W);
    for (n in zs[i]:ze[i]) zmask[i][z_lem[n]] = 1;
    for (j in 1:J) {
      zn[i][j] = K_on[i, j] == 0;
      cst -= lgamma(K_on[i, j] + 1);
    }
    Yc[i] = append_col(append_col(to_vector(yk1[i]), to_vector(yk0[i])),
                       append_col(to_vector(yu1[i]), to_vector(yu0[i])));
    if (N0[i] > 0) cst -= sum(lgamma(K0n[i] + 1)) + sum(lgamma(K0o[i] + 1));
  }
  cst -= sum(lgamma(p_Kv + 1));
}

parameters {
  vector[I] xi;
  vector<lower=0>[I] kappa;
  vector[C] a_off;
  vector<lower=0>[C] beta_off;
  real<lower=0> tau_off;                 // word-to-word spread of off-form difficulty
  vector[W] z_off;
  array[1 - fix_s] real<lower=0> s_par;  // child-by-word spread (on-form lemmas: 1)
  real f0;                               // log false rate per adult token at 24 months
  real f1;                               // change per 6 months
  vector[I] u;                           // child effect on the false rate
  vector[2 * C - 1] h_raw;               // group offsets (on-form class 1 = 0)
  real<lower=0> sigma_psi;               // spread of lemma effects on the false rate
  vector[J] psi_raw_on;
  vector[W] psi_raw_off;
  real r0;                               // log real rate per adult token at 24 months
  real r1;
  vector[I] v;                           // child effect on the real rate
  vector[C - 1] c_raw;
  real b;
  real<lower=0> alpha_r;                 // spread of children's taste for a word (gamma shape)
  vector[nP] lg_off;                     // log taste, off-form pairs with tokens
  vector[nPn] lg_on;                     // log taste, on-form pairs with tokens
  real<lower=0, upper=0.5> e0;
  real<lower=0, upper=0.5> e1;
}

transformed parameters {
  real<lower=0> s_off = 1;
  if (fix_s == 0) s_off = s_par[1];
}

model {
  vector[W] dS = (Xa * a_off + Xar * beta_off + tau_off * z_off) / s_off;
  vector[W] ef_off = exp(Xh_off * h_raw + sigma_psi * psi_raw_off);
  vector[J] ef_on = exp(Xh_on * h_raw + sigma_psi * psi_raw_on);
  vector[W] lc_off = lp0 + Xc_off * c_raw;
  vector[J] lc_on = lp0 + Xc_on * c_raw;
  vector[4] le = [log1m(e1), log(e1), log(e0), log1m(e0)]';

  xi ~ normal(-3, 3);
  kappa ~ normal(11, 5);
  a_off ~ normal(4, 3);
  beta_off ~ normal(0.5, 0.5);
  tau_off ~ normal(0, 1.5);
  z_off ~ std_normal();
  s_par ~ lognormal(0, 0.5);
  f0 ~ normal(-2, 1);
  f1 ~ normal(0.3, 0.5);
  u ~ normal(0, 0.5);
  h_raw ~ normal(0, 0.5);
  sigma_psi ~ normal(0, 1);
  psi_raw_on ~ std_normal();
  psi_raw_off ~ std_normal();
  r0 ~ normal(-2, 1);
  r1 ~ normal(0, 0.5);
  v ~ normal(0, 0.7);
  c_raw ~ normal(0, 0.5);
  b ~ normal(1, 0.2);
  alpha_r ~ lognormal(0, 1);
  // tastes of the pairs with tokens: gamma(alpha_r, alpha_r), written for the log
  target += (nP + nPn) * (alpha_r * log(alpha_r) - lgamma(alpha_r))
            + alpha_r * (sum(lg_off) + sum(lg_on) - sum(exp(lg_off)) - sum(exp(lg_on)));
  e0 ~ beta(1, 30);
  e1 ~ beta(2, 30);

  target += cst;
  for (i in 1:I) {
    int g = G[i];
    int g1 = g + 1;
    int np = pe[i] - ps[i] + 1;
    int npn = pne[i] - pns[i] + 1;
    vector[g] th = Tx[i][1:g] * xi + Tk[i][1:g] * kappa;
    real F = dot_product(Nv[i][1:g], exp(f0 + f1 * agc[i][1:g] + Tx[i][1:g] * u));
    vector[g] rr = Nv[i][1:g] .* exp(r0 + r1 * agc[i][1:g] + Tx[i][1:g] * v);
    vector[g1] R = U[1:g1, 1:g] * rr;      // real-rate exposure from grid point k onward

    // Off-form lemmas
    vector[W] lam0 = F * (pAo[i] .* ef_off) + 1e-12;
    vector[W] cw = exp(lc_off + b * lpAo[i]);
    matrix[W, g1] E = exp(-alpha_r * log1p((cw / alpha_r) * R'));
    matrix[W, g] Fm = inv_logit(onesW * (th / s_off)' - dS * onesG[1:g]);
    target += dot_product(zmask[i], log1m(rows_dot_product(Fm, E[ : , 2:g1] - E[ : , 1:g])))
              - dot_product(zmask[i], lam0);
    if (np > 0) {
      array[np] int ix = p_lem[ps[i]:pe[i]];
      matrix[np, g1] Km = p_Kv[ps[i]:pe[i]] * onesG[1:g1];
      matrix[np, g1] mu = lam0[ix] * onesG[1:g1] + (cw[ix] .* exp(lg_off[ps[i]:pe[i]])) * R';
      // log onset probability + log P(K | onset, taste): Poisson, mean false + real
      matrix[np, g1] M = log(Fm[ix,  : ] * Dq[1:g, 1:g1] + onesW[1:np] * last[g, 1:g1] + 1e-12)
                         + Km .* log(mu) - mu;
      // log of the row sums of exp(M). mr is a shift that keeps exp() in range: a smooth
      // maximum over all onsets (the largest term can be at an onset in the middle)
      vector[np] mr = M[ : , 1];
      for (k in 2:g1) mr = 0.5 * (mr + M[ : , k]) + 0.5 * sqrt(square(mr - M[ : , k]) + 1);
      target += sum(log(exp(M - mr * onesG[1:g1]) * colG[1:g1])) + sum(mr);
    }

    // On-form lemmas
    {
      vector[J] lam0n = F * (pAn[i] .* ef_on) + 1e-12;
      vector[J] cwn = exp(lc_on + b * lpAn[i]);
      matrix[J, g1] Fn = inv_logit(onesJ * th' - DON[ : , 1:g]);
      // log onset probability + CDI answers
      matrix[J, g1] B = log(Fn * Dq[1:g, 1:g1] + onesJ * last[g, 1:g1] + 1e-12)
                        + to_matrix(Yc[i][1:(J * g1)] * le, J, g1);
      // pairs with no token: no false token, and no real token from the onset on
      matrix[J, g1] M0 = B - alpha_r * log1p((cwn / alpha_r) * R');
      vector[J] mr0 = M0[ : , 1];
      for (k in 2:g1) mr0 = 0.5 * (mr0 + M0[ : , k]) + 0.5 * sqrt(square(mr0 - M0[ : , k]) + 1);
      target += dot_product(zn[i], log(exp(M0 - mr0 * onesG[1:g1]) * colG[1:g1]) + mr0 - lam0n);
      if (npn > 0) {
        array[npn] int ixn = pn_lem[pns[i]:pne[i]];
        matrix[npn, g1] mu = lam0n[ixn] * onesG[1:g1]
                             + (cwn[ixn] .* exp(lg_on[pns[i]:pne[i]])) * R';
        matrix[npn, g1] M = B[ixn,  : ] + (pn_Kv[pns[i]:pne[i]] * onesG[1:g1]) .* log(mu) - mu;
        vector[npn] mr = M[ : , 1];
        for (k in 2:g1) mr = 0.5 * (mr + M[ : , k]) + 0.5 * sqrt(square(mr - M[ : , k]) + 1);
        target += sum(log(exp(M - mr * onesG[1:g1]) * colG[1:g1])) + sum(mr);
      }

      // Infant null: every child-labelled token is false (Poisson)
      if (N0[i] > 0) {
        real base = N0[i] * exp(f0 + f1 * (age0[i] - 24) / 6 + dot_product(Tx[i][1], u));
        vector[J] mun = base * (pAn[i] .* ef_on) + 1e-12;
        vector[W] muo = base * (pAo[i] .* ef_off) + 1e-12;
        target += dot_product(K0n[i], log(mun)) - sum(mun)
                  + dot_product(K0o[i], log(muo)) - sum(muo);
      }
    }
  }
}

generated quantities {
  // Expected off-form lemmas known at each on-form score: whole lexicon, and the most
  // frequent off-form lemmas (the ones the transcripts can speak to).
  vector[S] off_tab;
  vector[S] top_tab;
  {
    vector[W] delta_off = a_off[cls_off] + beta_off[cls_off] .* rar_off + tau_off * z_off;
    for (s in 1:S) {
      vector[W] pk = inv_logit((th_score[s] - delta_off) / s_off);
      off_tab[s] = sum(pk);
      top_tab[s] = dot_product(pk, top);
    }
  }
}
