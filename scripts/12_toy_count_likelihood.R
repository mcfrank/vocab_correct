# Run from the project root: Rscript scripts/12_toy_count_likelihood.R  (about 25 CPU-seconds)
# Results of 2026-12-07 are in docs/DECISIONS.md.
#
# Toy check of the count likelihood: one unknown onset per (child, word), counts are
# Poisson false tokens + gamma-Poisson real tokens after onset. Everything is known
# except the difficulty intercept a, the spread s and the real-token shape alpha.
# Fit by maximum likelihood with (1) the exact count distribution and (2) the model's
# formula: exact for K = 0, moment-matched negative binomial for K > 0.
toy <- function(seed, I = 23, W = 300, G = 10, a = 5.2, s = 1.3, alpha = 0.6) {
  set.seed(seed)
  ages <- 17 + seq_len(G)
  xi <- rnorm(I, -2.9, 1.56); kappa <- pmax(2, rnorm(I, 11.5, 3.2))
  th <- xi + outer(kappa, log((ages + 0.5) / 18))              # I x G
  lp <- runif(W, log(2e-6), log(3e-4)); pA <- exp(lp)          # word frequency
  d <- 0.9 * (median(lp) - lp) + rnorm(W)                      # known part of difficulty
  N <- 30000
  fr <- sum(N * 0.15 * exp(0.3 * (ages - 24) / 6))             # false exposure
  rr <- N * 0.15 * exp(0.1 * (ages - 24) / 6)
  R <- c(rev(cumsum(rev(rr))), 0)                              # real exposure from onset k on
  cw <- pA * (pA / 1e-4)^(0.95 - 1)
  dat <- expand.grid(i = seq_len(I), w = seq_len(W))
  e <- rlogis(nrow(dat))
  known <- th[dat$i, ] - (a + d[dat$w]) >= s * e               # pairs x G
  k <- G + 1 - rowSums(known)                                  # onset index, G + 1 = never
  lam0 <- fr * pA[dat$w]
  K <- rpois(nrow(dat), lam0) + rpois(nrow(dat), cw[dat$w] * R[k] * rgamma(nrow(dat), alpha, alpha))
  list(dat = dat, th = th, d = d, lam0 = lam0, c = cw[dat$w], R = R, K = K, G = G)
}

negll <- function(par, t, exact) {
  a <- par[1]; s <- exp(par[2]); al <- exp(par[3]); G <- t$G
  Fk <- plogis((t$th[t$dat$i, ] - (a + t$d[t$dat$w])) / s)
  q <- cbind(Fk[, 1], Fk[, -1] - Fk[, -G], 1 - Fk[, G])        # pairs x (G + 1)
  lam1 <- outer(t$c, t$R)
  z <- t$K == 0
  ll <- sum(log(rowSums(q[z, ] * exp(-t$lam0[z]) * (1 + lam1[z, ] / al)^(-al))))
  for (p in which(!z)) {
    K <- t$K[p]; l0 <- t$lam0[p]; l1 <- lam1[p, ]
    if (exact) {
      j <- 0:K
      pk <- colSums(matrix(dpois(j, l0) * dnbinom(K - j, size = al, mu = rep(l1[-(G + 1)], each = K + 1)), K + 1))
      pk <- c(pk, dpois(K, l0))
    } else {
      mu <- l0 + l1
      pk <- c(dnbinom(K, size = mu[-(G + 1)]^2 / (l1[-(G + 1)]^2 / al), mu = mu[-(G + 1)]), dpois(K, l0))
    }
    ll <- ll + log(sum(q[p, ] * pk))
  }
  -ll
}

for (seed in 1:3) {
  t <- toy(seed)
  out <- sapply(c(exact = TRUE, model = FALSE), function(ex) {
    o <- optim(c(5, 0, 0), negll, t = t, exact = ex, control = list(reltol = 1e-7, maxit = 400))
    c(a = o$par[1], s = exp(o$par[2]), alpha = exp(o$par[3]))
  })
  cat(sprintf("seed %d: share of pairs with K > 0 %.2f, max K %d\n", seed, mean(t$K > 0), max(t$K)))
  print(round(out, 2))
}
cat("truth: a 5.2, s 1.3, alpha 0.6\n")
