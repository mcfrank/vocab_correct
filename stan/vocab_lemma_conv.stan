// Word-level vocabulary model: counts with a spread in both token streams, summed exactly.
//
// Same process and data as stan/vocab_lemma.stan (read its header first), except for
// the counts. For one child and one lemma:
//   false tokens ~ Poisson(lam0 * gf)          gf ~ gamma, mean 1, sd cv_f
//   real tokens  ~ Poisson(lam1(onset) * gr)   gr ~ gamma, mean 1, sd cv_r
// gr is the child's own taste for the word (a favourite word has gr well above 1); gf is
// how far the false tokens of this child and lemma stray from what the adults' word
// probabilities predict. With gf and gr integrated out, each stream is negative binomial
// (shape alpha = 1 / cv^2), and the count K is the sum of the two streams:
//   P(K | onset) = sum over j = 0..K of P(j real tokens | onset) * P(K - j false tokens).
// No pair has a parameter of its own (stan/vocab_lemma_exact.stan samples one taste per
// pair with tokens, and mixes poorly). For pairs with fewer than thin_from tokens the sum
// is computed in full, one term per token and onset. For the others the 16 terms at each
// end are exact and the middle is an integral over j by the midpoint rule, on a grid that
// is even in asin(sqrt(j / K)) and fine enough for a Poisson split (about 4 sqrt(K)
// terms). R/counts.R has the same rule and tests of its error in a pair's log
// probability: 1e-5 at the median of the cases tried, below 0.001 with spreads like the
// simulated ones, up to 0.005 with Poisson streams. A large thin_from makes every sum
// exact.
// The spreads are sampled as cv (sd of the multiplier), so that "no spread" (Poisson) is
// cv = 0 and not an infinite shape.
// fix_f = 1 leaves the false tokens Poisson (shape 1e6); fix_s = 1 fixes the
// child-by-word spread of off-form lemmas at 1, the on-form value.
// The infant months and the window draw separate gf for the same child and lemma.
// learn = 1: an off-form lemma is learnable for a child with probability
// pi = inv_logit(l0 - l1 * rar_off) (independently across children); one that is not is
// never known. Its onset probabilities are pi times the usual ones, so the expected
// off-form count stops at sum(pi) however high the ability. learn = 0: pi = 1, the old
// model exactly.
// Like vocab_lemma.stan, the code is whole-matrix arithmetic for stanc --O1: the terms of
// all of a child's pairs are stacked in one matrix (a row for each pair and split j, a
// column for each onset), and each pair's block of rows is summed. Reading single cells
// of a parameter-dependent vector or matrix in a loop loses that layout for every
// parameter (it did, in the first version of this file).

functions {
  // How many terms the sum over splits of K tokens gets: all K + 1, or E exact terms at
  // each end and midpoint nodes between (spacing cc / sqrt(K) in asin(sqrt(j / K))).
  int n_rows(int K, int from, int E, data real cc) {
    if (K < from) return K + 1;
    return 2 * E + to_int(ceil((asin(sqrt((K - E + 0.5) / K)) - asin(sqrt((E - 0.5) / K)))
                               * sqrt(K) / cc));
  }
  // The terms: real tokens j, false tokens K - j, log weight (0 for an exact term)
  matrix pair_rows(int K, int from, int E, data real cc) {
    int n = n_rows(K, from, E, cc);
    matrix[n, 3] out;
    if (K < from) {
      for (j in 0:K) out[j + 1] = [j, K - j, 0];
    } else {
      int M = n - 2 * E;
      real lo = asin(sqrt((E - 0.5) / K));
      real d = (asin(sqrt((K - E + 0.5) / K)) - lo) / M;
      for (j in 0:(E - 1)) {
        out[j + 1] = [j, K - j, 0];
        out[n - j] = [K - j, j, 0];
      }
      for (m in 1:M) {
        real th = lo + (m - 0.5) * d;
        real x = K * square(sin(th));
        out[E + m] = [x, K - x, log(d * K * sin(2 * th))];
      }
    }
    return out;
  }
}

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
  // CDI answers: ticked and unticked (lemma x CDI, zero where not asked or padding), and
  // per CDI x first-known grid point, known by the CDI (kp) and months since (dm)
  int<lower=1> Cmax;
  array[I] matrix[J, Cmax] tk;
  array[I] matrix[J, Cmax] tu;
  array[I] matrix[Cmax, Gmax + 1] kp;
  array[I] matrix[Cmax, Gmax + 1] dm;
  int<lower=0, upper=1> fade;            // 1: misses fade with months since onset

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
  int<lower=0, upper=1> fix_f;           // 1: false tokens are Poisson; 0: cv_f estimated
  int<lower=64> thin_from;               // pairs with this many tokens or more: thinned sum
  vector[W] x_off;                       // off-form predictor of difficulty: centred log rated
                                         //   age of acquisition (all 0: not used)
  vector[2] g_prior;                     // normal prior (mean, sd) of its slope g_aoa
  int<lower=0> P;                        // further predictors of off-form difficulty (0: none)
  matrix[W, P] X_off;                    //   one column each (R/predictors.R)
  real<lower=0> g_off_sd;                // sd of the normal(0, .) prior of their coefficients
  vector[2] tau_prior;                   // normal prior (mean, sd) of tau_off
  vector[2] f1_prior;                    // normal prior (mean, sd) of f1, the change of the
                                         //   log false-token rate per 6 months of age
  int<lower=0, upper=1> learn;           // 1: a learnable fraction of off-form lemmas
  vector[2] l0_prior;                    // normal prior (mean, sd) of l0, its logit at rar_off 0
  real<lower=0> l1_sd;                   // half-normal prior sd of l1, its fall per unit rarity
}

transformed data {
  int H = 2 * C - 1;
  real lp0 = log(p0);
  vector[W] onesW = rep_vector(1, W);
  vector[J] onesJ = rep_vector(1, J);
  row_vector[Gmax + 1] onesG = rep_row_vector(1, Gmax + 1);
  vector[Gmax + 1] colG = rep_vector(1, Gmax + 1);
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
  matrix[J, Gmax] DON = rep_matrix(delta_on, Gmax);
  // infant-month counts 0..Kt-1 (jv), their log factorials (lfac), and how many
  // (child, lemma) cells have each count (n0)
  int Kt = 1 + max(append_array(to_array_1d(K0_on), to_array_1d(K0_off)));
  vector[Kt] jv = linspaced_vector(Kt, 0, Kt - 1);
  vector[Kt] lfac = lgamma(jv + 1);
  vector[Kt] n0 = rep_vector(0, Kt);
  // Stacked terms, off-form (t...) and on-form (u...): for each pair with tokens, a row
  // for each term of its sum over splits. For row t: the pair's place among the child's
  // pairs with tokens, the real tokens j, the false tokens K - j, and a constant (log
  // weight - log j! - log (K - j)!). Rows tsr[i]..ter[i] are child i's; rows
  // bs[n]..be[n] of the child's rows are pair n's.
  int nE = 16;                           // exact terms at each end of a thinned sum
  real cc = 0.375;
  int nT = 0;
  int nU = 0;
  for (n in 1:nP) nT += n_rows(p_K[n], thin_from, nE, cc);
  for (n in 1:nPn) nU += n_rows(pn_K[n], thin_from, nE, cc);
  array[nT] int t_pair;
  vector[nT] t_j;
  vector[nT] t_m;
  vector[nT] t_c;
  array[I] int tsr;
  array[I] int ter;
  array[nP] int bs;
  array[nP] int be;
  array[nU] int u_pair;
  vector[nU] u_j;
  vector[nU] u_m;
  vector[nU] u_c;
  array[I] int usr;
  array[I] int uer;
  array[nPn] int cs;
  array[nPn] int ce;
  {
    int t = 0;
    int r = 0;
    for (i in 1:I) {
      int tb = t;                        // rows before this child's
      int ub = r;
      tsr[i] = t + 1;
      for (n in ps[i]:pe[i]) {
        int nr = n_rows(p_K[n], thin_from, nE, cc);
        matrix[nr, 3] pr = pair_rows(p_K[n], thin_from, nE, cc);
        bs[n] = t - tb + 1;
        for (q in 1:nr) {
          t += 1;
          t_pair[t] = n - ps[i] + 1;
          t_j[t] = pr[q, 1];
          t_m[t] = pr[q, 2];
          t_c[t] = pr[q, 3] - lgamma(pr[q, 1] + 1) - lgamma(pr[q, 2] + 1);
        }
        be[n] = t - tb;
      }
      ter[i] = t;
      usr[i] = r + 1;
      for (n in pns[i]:pne[i]) {
        int nr = n_rows(pn_K[n], thin_from, nE, cc);
        matrix[nr, 3] pr = pair_rows(pn_K[n], thin_from, nE, cc);
        cs[n] = r - ub + 1;
        for (q in 1:nr) {
          r += 1;
          u_pair[r] = n - pns[i] + 1;
          u_j[r] = pr[q, 1];
          u_m[r] = pr[q, 2];
          u_c[r] = pr[q, 3] - lgamma(pr[q, 1] + 1) - lgamma(pr[q, 2] + 1);
        }
        ce[n] = r - ub;
      }
      uer[i] = r;
    }
  }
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
    for (j in 1:J) zn[i][j] = K_on[i, j] == 0;
    if (N0[i] > 0) {
      for (j in 1:J) n0[K0_on[i, j] + 1] += 1;
      for (w in 1:W) n0[K0_off[i, w] + 1] += 1;
    }
  }
}

parameters {
  vector[I] xi;
  vector<lower=0>[I] kappa;
  vector[C] a_off;
  vector<lower=0>[C] beta_off;
  real<lower=0> tau_off;                 // word-to-word spread of off-form difficulty
  real<lower=0> g_aoa;                   // difficulty per unit of x_off
  vector[P] g_off;                       // difficulty per unit of each column of X_off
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
  real<lower=0.001> cv_r;                // spread of children's taste for a word (sd of gr)
  array[1 - fix_f] real<lower=0.001> cv_f;   // spread of the false tokens (sd of gf)
  real<lower=0, upper=0.5> e0;
  real<lower=0, upper=0.5> e1;           // CDI miss rate (at onset, when misses fade)
  array[fade] real<lower=0> rho_par;     // fall of the miss rate per month since onset
  array[learn] real l0_par;              // logit learnable fraction at rar_off = 0
  array[learn] real<lower=0> l1_par;     // its fall per unit of rarity
}

transformed parameters {
  real<lower=0> s_off = 1;
  real<lower=0> alpha_r = inv_square(cv_r);   // gamma shapes
  real<lower=0> alpha_f = 1e6;
  if (fix_s == 0) s_off = s_par[1];
  if (fix_f == 0) alpha_f = inv_square(cv_f[1]);
  real<lower=0> rho = 0;
  if (fade == 1) rho = rho_par[1];
  real l0 = 0;                           // learn = 0: not used (every pi is 1)
  real l1 = 0;
  if (learn == 1) {
    l0 = l0_par[1];
    l1 = l1_par[1];
  }
}

model {
  vector[W] dS = (Xa * a_off + Xar * beta_off + g_aoa * x_off + tau_off * z_off) / s_off;
  if (P > 0) dS += X_off * g_off / s_off;
  vector[W] pi_off = rep_vector(1, W);
  if (learn == 1) pi_off = inv_logit(l0 - l1 * rar_off);
  vector[W] ef_off = exp(Xh_off * h_raw + sigma_psi * psi_raw_off);
  vector[J] ef_on = exp(Xh_on * h_raw + sigma_psi * psi_raw_on);
  vector[W] lc_off = lp0 + Xc_off * c_raw;
  vector[J] lc_on = lp0 + Xc_on * c_raw;
  // log negative-binomial coefficients of the infant-month counts:
  // gamma(alpha_f + n) / (gamma(alpha_f) n!), n = 0..Kt-1
  vector[Kt] LF = lgamma(alpha_f + jv) - lgamma(alpha_f) - lfac;
  real lga = lgamma(alpha_r) + lgamma(alpha_f);

  xi ~ normal(-3, 3);
  kappa ~ normal(11, 5);
  a_off ~ normal(4, 3);
  beta_off ~ normal(0.5, 0.5);
  tau_off ~ normal(tau_prior[1], tau_prior[2]);
  g_aoa ~ normal(g_prior[1], g_prior[2]);
  g_off ~ normal(0, g_off_sd);
  z_off ~ std_normal();
  s_par ~ lognormal(0, 0.5);
  f0 ~ normal(-2, 1);
  f1 ~ normal(f1_prior[1], f1_prior[2]);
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
  cv_r ~ normal(0, 1.5);
  cv_f ~ normal(0, 1.5);
  e0 ~ beta(1, 30);
  if (fade == 1) {
    e1 ~ beta(2, 8);
    rho_par ~ normal(0, 0.5);
  } else {
    e1 ~ beta(2, 30);
  }
  l0_par ~ normal(l0_prior[1], l0_prior[2]);
  l1_par ~ normal(0, l1_sd);

  target += dot_product(n0, LF);         // infant null: coefficients of every cell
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
    target += dot_product(zmask[i], log1m(pi_off .* rows_dot_product(Fm, E[ : , 2:g1] - E[ : , 1:g])))
              - alpha_f * dot_product(zmask[i], log1p(lam0 / alpha_f));
    if (np > 0) {
      array[np] int ix = p_lem[ps[i]:pe[i]];
      matrix[np, g1] lam1 = cw[ix] * R';
      // log onset probability + log P(no real token | onset)
      matrix[np, g1] Q = log((pi_off[ix] * onesG[1:g1]) .* (Fm[ix,  : ] * Dq[1:g, 1:g1])
                             + onesW[1:np] * last[g, 1:g1] + 1e-12)
                         - alpha_r * log1p(lam1 / alpha_r);
      // each further real token multiplies by pr, each false token by pf; here their logs
      matrix[np, g1] La = log(lam1 + 1e-12) - log(alpha_r + lam1);
      vector[np] lb = log(lam0[ix]) - log(alpha_f + lam0[ix]);
      // row: pair and split j; column: onset. Log of P(onset) P(j real | onset) P(K - j
      // false), apart from two factors that are the same for every row of a pair:
      // P(no false token) and 1 / (gamma(alpha_r) gamma(alpha_f))
      int nt = ter[i] - tsr[i] + 1;
      array[nt] int tp = t_pair[tsr[i]:ter[i]];
      matrix[nt, g1] X = Q[tp,  : ] + (t_j[tsr[i]:ter[i]] * onesG[1:g1]) .* La[tp,  : ]
                         + (lgamma(alpha_r + t_j[tsr[i]:ter[i]])
                            + lgamma(alpha_f + t_m[tsr[i]:ter[i]]) + t_c[tsr[i]:ter[i]]
                            + t_m[tsr[i]:ter[i]] .* lb[tp]) * onesG[1:g1];
      target += -alpha_f * sum(log1p(lam0[ix] / alpha_f)) - np * lga;
      for (n in ps[i]:pe[i]) target += log_sum_exp(X[bs[n]:be[n],  : ]);
    }

    // On-form lemmas
    {
      vector[J] lam0n = F * (pAn[i] .* ef_on) + 1e-12;
      vector[J] cwn = exp(lc_on + b * lpAn[i]);
      matrix[J, g1] Fn = inv_logit(onesJ * th' - DON[ : , 1:g]);
      // log onset probability + CDI answers
      matrix[Cmax, g1] K1 = kp[i][ : , 1:g1];
      matrix[Cmax, g1] Mi = e1 * exp(-rho * dm[i][ : , 1:g1]);
      matrix[Cmax, g1] A1 = K1 .* log1m(Mi) + (1 - K1) * log(e0);
      matrix[Cmax, g1] A0 = K1 .* log(Mi) + (1 - K1) * log1m(e0);
      matrix[J, g1] B = log(Fn * Dq[1:g, 1:g1] + onesJ * last[g, 1:g1] + 1e-12)
                        + tk[i] * A1 + tu[i] * A0;
      // log onset probability + CDI answers + log P(no real token | onset)
      matrix[J, g1] M0 = B - alpha_r * log1p((cwn / alpha_r) * R');
      vector[J] mr0 = M0[ : , 1];
      for (k in 2:g1) mr0 = 0.5 * (mr0 + M0[ : , k]) + 0.5 * sqrt(square(mr0 - M0[ : , k]) + 1);
      target += dot_product(zn[i], log(exp(M0 - mr0 * onesG[1:g1]) * colG[1:g1]) + mr0
                                   - alpha_f * log1p(lam0n / alpha_f));
      if (npn > 0) {
        array[npn] int ixn = pn_lem[pns[i]:pne[i]];
        matrix[npn, g1] Q = M0[ixn,  : ];
        matrix[npn, g1] La = log(cwn[ixn] * R' + 1e-12) - log(alpha_r + cwn[ixn] * R');
        vector[npn] lb = log(lam0n[ixn]) - log(alpha_f + lam0n[ixn]);
        int nu = uer[i] - usr[i] + 1;
        array[nu] int up = u_pair[usr[i]:uer[i]];
        matrix[nu, g1] X = Q[up,  : ] + (u_j[usr[i]:uer[i]] * onesG[1:g1]) .* La[up,  : ]
                           + (lgamma(alpha_r + u_j[usr[i]:uer[i]])
                              + lgamma(alpha_f + u_m[usr[i]:uer[i]]) + u_c[usr[i]:uer[i]]
                              + u_m[usr[i]:uer[i]] .* lb[up]) * onesG[1:g1];
        target += -alpha_f * sum(log1p(lam0n[ixn] / alpha_f)) - npn * lga;
        for (n in pns[i]:pne[i]) target += log_sum_exp(X[cs[n]:ce[n],  : ]);
      }

      // Infant null: every child-labelled token is false (the coefficients are added above)
      if (N0[i] > 0) {
        real base = N0[i] * exp(f0 + f1 * (age0[i] - 24) / 6 + dot_product(Tx[i][1], u));
        vector[J] mun = base * (pAn[i] .* ef_on) + 1e-12;
        vector[W] muo = base * (pAo[i] .* ef_off) + 1e-12;
        target += dot_product(K0n[i], log(mun) - log(alpha_f + mun))
                  - alpha_f * sum(log1p(mun / alpha_f))
                  + dot_product(K0o[i], log(muo) - log(alpha_f + muo))
                  - alpha_f * sum(log1p(muo / alpha_f));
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
    vector[W] delta_off = a_off[cls_off] + beta_off[cls_off] .* rar_off + g_aoa * x_off
                          + tau_off * z_off;
    if (P > 0) delta_off += X_off * g_off;
    vector[W] pi_off = rep_vector(1, W);
    if (learn == 1) pi_off = inv_logit(l0 - l1 * rar_off);
    for (s in 1:S) {
      vector[W] pk = pi_off .* inv_logit((th_score[s] - delta_off) / s_off);
      off_tab[s] = sum(pk);
      top_tab[s] = dot_product(pk, top);
    }
  }
}
