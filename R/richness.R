# How many lemmas a child says, from the child's own token counts and the checklist.
#
# A recording catches only some of the lemmas a child says. Richness estimators guess the
# rest from how many lemmas were caught once or twice. They are lower bounds when lemmas
# differ a lot in how often they are said, so the estimate is calibrated on the checklist:
# the same estimator is applied to the lemmas the parent ticked, where the truth is the
# number ticked, and the off-form estimate is scaled by the factor that puts it right.

#' Chao1 estimate of the number of types (bias-corrected form).
#'
#' @param K token counts per type; zeros are types not seen
#' @return types seen + f1 (f1 - 1) / (2 (f2 + 1)), f1 and f2 being the types seen once
#'   and twice
chao1 <- function(K) {
  f1 <- sum(K == 1); f2 <- sum(K == 2)
  sum(K > 0) + f1 * (f1 - 1) / (2 * (f2 + 1))
}

#' Capture-recapture estimate of the number of types from two random halves of the tokens.
#'
#' Each token goes to one half at random; a type is "caught" in a half if it has a token
#' there. Chapman's estimator, (n1 + 1)(n2 + 1) / (m + 1) - 1, averaged over `reps` splits.
#'
#' @param K token counts per type
#' @param reps number of random splits
split_half <- function(K, reps = 50) {
  K <- K[K > 0]
  if (!length(K)) return(0)
  mean(replicate(reps, {
    a <- stats::rbinom(length(K), K, 0.5)
    n1 <- sum(a > 0); n2 <- sum(K - a > 0); m <- sum(a > 0 & K - a > 0)
    (n1 + 1) * (n2 + 1) / (m + 1) - 1
  }))
}

#' Off-form lemmas a child says at one CDI, calibrated on the ticked lemmas.
#'
#' False tokens: if lemma w gets Poisson(`lambda[w]`) tokens that are not the child's, the
#' off-form lemmas the child does not say add sum(1 - exp(-lambda)) lemmas seen,
#' sum(lambda exp(-lambda)) seen once and sum(lambda^2 exp(-lambda) / 2) seen twice. These
#' are taken off the observed numbers (not below zero) before Chao1, weighting each lemma
#' by the share of off-form lemmas not said, found by iteration. False tokens of lemmas the
#' child does say are ignored, on both sides, which makes the estimate lean slightly low.
#'
#' @param K tokens so far per lemma
#' @param group "on-form, parent: yes", "on-form, parent: no" or "off-form" per lemma
#' @param lambda expected false tokens per lemma (0: every token is the child's)
#' @return named vector: `ticked`; `factor` (ticked / Chao1 of the ticked lemmas: what
#'   Chao1 misses); `off_seen` (off-form lemmas with a token, less those put down to false
#'   tokens), `off_raw` (their Chao1) and `off` (`off_raw` x `factor`). `factor` and `off`
#'   are NA where no ticked lemma has a token.
calibrated_richness <- function(K, group, lambda = 0) {
  tick <- group == "on-form, parent: yes"; off <- group == "off-form"
  est_tick <- chao1(K[tick])
  f <- if (est_tick > 0) sum(tick) / est_tick else NA_real_
  lam <- rep_len(lambda, length(K))[off]
  obs <- c(sum(K[off] > 0), sum(K[off] == 1), sum(K[off] == 2))
  false <- c(sum(1 - exp(-lam)), sum(lam * exp(-lam)), sum(lam^2 * exp(-lam) / 2))
  u <- 1; raw <- NA
  for (it in 1:20) {
    n <- pmax(obs - u * false, 0)
    raw <- n[1] + n[2] * max(n[2] - 1, 0) / (2 * (n[3] + 1))
    u_new <- if (sum(off) == 0) 0 else max(1 - raw * (if (is.na(f)) 1 else f) / sum(off), 0)
    if (abs(u_new - u) < 1e-6) break
    u <- u_new
  }
  c(ticked = sum(tick), factor = f, off_seen = n[1], off_raw = raw, off = raw * f)
}

#' Off-form lemmas a child says at one CDI, with rare tokens thinned by a hand check.
#'
#' Listeners checked lemmas with one or two accepted tokens and said whether the child
#' really said the word. With those rates, a lemma seen once stays with probability `p1`;
#' a lemma seen twice keeps both tokens with probability `all2`, one with `any2 - all2`
#' and none with `1 - any2`. Lemmas seen three or more times are taken as real. Chao1 runs
#' on the expected numbers seen, once and twice, for the ticked and the off-form lemmas
#' each with its own rates, and the off-form estimate is calibrated as in
#' `calibrated_richness()`.
#'
#' @param K tokens so far per lemma
#' @param group "on-form, parent: yes", "on-form, parent: no" or "off-form" per lemma
#' @param rates matrix with rows "tick" and "off" and columns "p1", "any2", "all2"
#' @return named vector as `calibrated_richness()`
checked_richness <- function(K, group, rates) {
  thin <- function(k, r) {
    f1 <- sum(k == 1); f2 <- sum(k == 2)
    seen <- sum(k >= 3) + r[["p1"]] * f1 + r[["any2"]] * f2
    g1 <- r[["p1"]] * f1 + (r[["any2"]] - r[["all2"]]) * f2; g2 <- r[["all2"]] * f2
    c(seen = seen, est = seen + g1 * max(g1 - 1, 0) / (2 * (g2 + 1)))
  }
  tick <- group == "on-form, parent: yes"; off <- group == "off-form"
  t <- thin(K[tick], rates["tick", ]); o <- thin(K[off], rates["off", ])
  f <- if (t[["est"]] > 0) sum(tick) / t[["est"]] else NA_real_
  c(ticked = sum(tick), factor = f, off_seen = o[["seen"]], off_raw = o[["est"]], off = o[["est"]] * f)
}

#' Hand-check rates in the form `checked_richness()` takes.
#'
#' @param u rows of data/handcheck_units.csv: lemma_group ("tick", "no", "off"),
#'   lemma_tokens (1 or 2), units, any_a (units with a token the child said), all_a (units
#'   whose tokens the child all said)
#' @return matrix, rows "tick" and "off", columns "p1" (seen once, kept), "any2", "all2"
handcheck_rates <- function(u) {
  r <- function(g, k, col) sum(u[[col]][u$lemma_group == g & u$lemma_tokens == k]) /
    sum(u$units[u$lemma_group == g & u$lemma_tokens == k])
  rbind(tick = c(p1 = r("tick", 1, "any_a"), any2 = r("tick", 2, "any_a"), all2 = r("tick", 2, "all_a")),
        off = c(p1 = r("off", 1, "any_a"), any2 = r("off", 2, "any_a"), all2 = r("off", 2, "all_a")))
}
