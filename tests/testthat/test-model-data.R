for (f in c("lexicon.R", "simulate.R", "model_data.R")) source(file.path("..", "..", "R", f))

# A toy lexicon: 12 on-form lemmas (8 of them on WG), 60 off-form.
set.seed(1)
toy_lex <- data.frame(
  lemma = sprintf("w%02d", 1:72), n_input = round(exp(seq(9, 2, length.out = 72))),
  lexical_class = rep(CLASSES, 18), proper = FALSE, on_form = rep(c(TRUE, FALSE), c(12, 60)))
toy_delta <- data.frame(lemma = toy_lex$lemma[1:12], delta = c(seq(-3, 3, length.out = 11), NA),
                        on_wg = rep(c(TRUE, FALSE), c(8, 4)))
lexm <- prep_lexicon(toy_lex, toy_delta)
design <- list(
  months = data.frame(child_id = rep(c("a", "b"), each = 6),
                      age_month = rep(c(14, 18, 19, 22, 24, 30), 2),
                      n_tokens = rep(c(500, 800, 0, 1500, 2000, 900), 2)),
  admins = data.frame(child_id = c("a", "a", "a", "b", "b"),
                      age_month = c(12, 18, 24, 20, 23),
                      form = c("WG", "WS", "WS", "WS", "WS")),
  adult = data.frame(child_id = c("a", "b"), n_adult = c(20000, 30000)))
sim <- simulate_data(design, lexm, sim_params(), seed = 2)
prior <- c(rho0_mean = -1.4, rho0_sd = 0.3, rho1_mean = -0.5, rho1_sd = 0.3)
sd <- make_stan_data(lexm, sim$months, sim$cdi, sim$child_counts, sim$adult_counts, prior,
                     bins_per_class = 3)
st <- sd$stan

test_that("prep_lexicon renormalises and imputes missing difficulties", {
  expect_equal(sum(lexm$p), 1)
  expect_false(anyNA(lexm$delta[lexm$on_form]))
  expect_true(all(is.na(lexm$delta[!lexm$on_form])))
  expect_equal(sum(lexm$on_wg), 8)
})

test_that("bins cover exactly the off-form lemmas, within class", {
  b <- sd$info$lexm
  expect_true(all(is.na(b$bin[b$on_form])))
  expect_false(anyNA(b$bin[!b$on_form]))
  expect_equal(sum(st$n_bin), 60)
  expect_true(all(tapply(b$cls[!b$on_form], b$bin[!b$on_form], function(x) length(unique(x))) == 1))
})

test_that("the time grid uses months from min_age to one month after the last CDI", {
  # Child a: CDIs at 12, 18, 24; months with tokens in [17, 25] are 18, 22, 24.
  expect_equal(sd$info$grids[[1]]$ages, c(12, 18, 22, 24))
  expect_equal(st$M[1, 1:4], round(0.85 * c(0, 800, 1500, 2000)))
  # Child b: CDIs at 20, 23; months 18, 22, 24.
  expect_equal(sd$info$grids[[2]]$ages, c(18, 20, 22, 23, 24))
})

test_that("every off-form lemma is either detected or counted as never detected", {
  for (i in 1:2) expect_equal(sum(st$nz[i, ]) + sum(st$i1 == i), 60)
  det_a <- unique(sim$child_counts$lemma[sim$child_counts$child_id == "a" &
                                           sim$child_counts$age_month %in% c(18, 22, 24)])
  expect_equal(sum(st$D_on[1, ]) + sum(st$i1 == 1), length(det_a))
})

test_that("CDI summaries count each answer once for every candidate onset", {
  # Child a answers three forms: WG (8 lemmas) and two WS (12 lemmas).
  tot <- st$yk1[[1]] + st$yk0[[1]] + st$yu1[[1]] + st$yu0[[1]]
  G <- st$G[1]
  expect_true(all(tot[1:8, 1:(G + 1)] == 3))
  expect_true(all(tot[9:12, 1:(G + 1)] == 2))
  # Onset at the first grid point: known at every administration.
  expect_true(all(st$yu1[[1]][, 1] + st$yu0[[1]][, 1] == 0))
  # No onset by the end: unknown at every administration.
  expect_true(all(st$yk1[[1]][, G + 1] + st$yk0[[1]][, G + 1] == 0))
})

test_that("adult probabilities are shrunk, never zero", {
  A <- rbind(c(50, 5, 0, 0), c(40, 0, 1, 0))
  eb <- eb_adult_probs(A, c(0.8, 0.1, 0.05, 0.05), pseudo = 10)
  expect_true(all(eb$pA > 0))
  expect_gt(eb$k, 0)
  expect_lt(eb$pA[2, 2], eb$pA[1, 2])
})

test_that("vocab_curve is increasing and bounded by the lexicon", {
  cv <- vocab_curve(c(-20, 0, 20), c(-1, 0, 1), c(2, 3), 1.5, c(10, 20))
  expect_true(all(diff(cv$total) > 0))
  expect_lt(cv$total[1], 1e-3)
  expect_equal(cv$total[3], 33, tolerance = 1e-3)
})

test_that("the rate-based fields line up with the tidy inputs", {
  simr <- simulate_rates(
    list(other = data.frame(child_id = rep(c("a", "b"), each = 6),
                            age_month = rep(c(9, 18, 19, 22, 24, 30), 2),
                            n_tokens = rep(c(4000, 5000, 0, 6000, 7000, 3000), 2)),
         admins = design$admins),
    lexm, sim_params_rates(), seed = 3)
  sr <- make_stan_data(lexm, simr$months, simr$cdi, simr$child_counts, simr$adult_counts, prior,
                       bins_per_class = 3, other_months = simr$other_months)$stan
  expect_equal(sr$P, 2 * 60)
  expect_equal(length(sr$po_K), sr$P)
  expect_equal(sr$N0, c(4000, 4000))
  expect_equal(sr$age0, c(9, 9))
  expect_equal(length(sr$psi_on), 12)
  expect_equal(length(sr$psi_off), 60)
  # Child a's window is 18, 22, 24 (CDIs at 12, 18, 24): other speakers' tokens there.
  expect_equal(sum(sr$N[1, ]), 5000 + 6000 + 7000)
  win <- simr$child_counts[simr$child_counts$child_id == "a" &
                             simr$child_counts$age_month %in% c(18, 22, 24), ]
  expect_equal(sum(sr$K_on[1, ]) + sum(sr$po_K[1:60]), sum(win$n))
  young <- simr$child_counts[simr$child_counts$child_id == "a" & simr$child_counts$age_month <= 11, ]
  expect_equal(sum(sr$K0_on[1, ]) + sum(sr$po_K0[1:60]), sum(young$n))
})

test_that("the word-level data split every off-form pair into zero or positive counts", {
  source(file.path("..", "..", "R", "recover.R"))
  source(file.path("..", "..", "R", "fit_lemma.R"))
  simr <- simulate_rates(
    list(other = data.frame(child_id = rep(c("a", "b"), each = 6),
                            age_month = rep(c(9, 18, 19, 22, 24, 30), 2),
                            n_tokens = rep(c(4000, 5000, 0, 6000, 7000, 3000), 2)),
         admins = design$admins),
    lexm, sim_params_rates(), seed = 3)
  sdr <- make_stan_data(lexm, simr$months, simr$cdi, simr$child_counts, simr$adult_counts,
                        prior, bins_per_class = 3, other_months = simr$other_months)
  sl <- make_lemma_data(sdr, n_top = 10, scores = c(3, 6, 9))
  expect_equal(sl$x_off, rep(0, 60))     # no ratings: the predictor is switched off
  rt <- data.frame(lemma = lexm$lemma[c(1:10, 13:50)], aoa = seq(3, 10, length.out = 48))
  slr <- make_lemma_data(sdr, n_top = 10, scores = c(3, 6, 9), ratings = rt)
  expect_equal(slr$x_off, aoa_feature(lexm, rt)[!lexm$on_form])
  K <- matrix(sdr$stan$po_K, 2, 60, byrow = TRUE)
  expect_equal(sl$nZ + sl$nP, 2 * 60)
  # further predictors: columns of the lexicon, off-form rows, in the lemmas' order
  expect_equal(sl$P, 0); expect_equal(dim(sl$X_off), c(60, 0))
  lxp <- lexm; lxp$conc <- seq(-1, 1, length.out = nrow(lxp)); lxp$num <- as.numeric(seq_len(nrow(lxp)) %% 7 == 0)
  sdp <- make_stan_data(lxp, simr$months, simr$cdi, simr$child_counts, simr$adult_counts,
                        prior, bins_per_class = 3, other_months = simr$other_months)
  slp <- make_lemma_data(sdp, n_top = 10, scores = c(3, 6, 9), predictors = c("conc", "num"), g_off_sd = 2)
  off <- !sdp$info$lexm$on_form
  expect_equal(slp$P, 2); expect_equal(slp$g_off_sd, 2)
  expect_equal(unname(slp$X_off), unname(as.matrix(sdp$info$lexm[off, c("conc", "num")])))
  expect_equal(slp$X_off[, "conc"], lxp$conc[match(sdp$info$lexm$lemma[off], lxp$lemma)])
  slp$fix_s <- slp$fix_f <- 0; sl0 <- sl; sl0$fix_s <- sl0$fix_f <- 0
  expect_length(lemma_init(slp, "vocab_lemma_conv")()$g_off, 2)
  expect_null(lemma_init(sl0, "vocab_lemma_conv")()$g_off)
  few <- make_lemma_data(sdp, n_top = 10, scores = c(3, 6, 9), predictors = "conc", n_off = 12)
  expect_equal(few$X_off[, 1], sdp$info$lexm$conc[off][few$off_keep])
  expect_equal(sl$ze - sl$zs + 1, as.integer(rowSums(K == 0)))
  expect_equal(sl$pe - sl$ps + 1, as.integer(rowSums(K > 0)))
  # Child b's positive pairs carry child b's counts for the right lemmas.
  b <- sl$ps[2]:sl$pe[2]
  expect_equal(sl$p_K[b], K[2, sl$p_lem[b]])
  expect_true(all(K[1, sl$z_lem[sl$zs[1]:sl$ze[1]]] == 0))
  expect_equal(dim(sl$pA_off), c(2, 60))
  expect_equal(sl$pA_off[2, ], sdr$stan$po_pA[61:120])
  expect_equal(sum(sl$top), 10)
  # The ten most frequent off-form lemmas are the ten least rare.
  expect_equal(sort(which(sl$top == 1)), sort(order(sl$rar_off)[1:10]))
  # Abilities reproduce the requested on-form scores.
  expect_equal(vapply(sl$th_score, function(t) sum(plogis(t - sl$delta_on)), 0), c(3, 6, 9),
               tolerance = 1e-3)
  expect_equal(off_at(c(-50, 50), c(0, 1, 2), 1.5), c(0, 3), tolerance = 1e-6)

  # The true adult probabilities replace the estimates, lined up by child and lemma.
  pA <- simr$truth$pA
  expect_equal(dimnames(pA), list(c("a", "b"), lexm$lemma))
  expect_equal(unname(rowSums(pA)), c(1, 1))
  tp <- use_true_pA(sl, sdr, pA[2:1, rev(lexm$lemma)])   # rows and columns shuffled
  lx <- sdr$info$lexm
  expect_equal(tp$pA_off[2, ], unname(pA["b", lx$lemma[!lx$on_form]]))
  expect_equal(tp$pA_on[1, ], unname(pA["a", lx$lemma[lx$on_form]]))
  same <- setdiff(names(sl), c("pA_on", "pA_off"))
  expect_identical(tp[same], sl[same])
  expect_equal(sl$off_keep, 1:60)

  # A sample of the off-form lemmas: the same data, for the lemmas kept.
  expect_equal(sample_by_rank(c(0.1, 0.4, 0.2, 0.3), 2), c(1, 4))   # ranks 4 and 2
  expect_equal(sample_by_rank(1:5 / 15), 1:5)
  sm <- make_lemma_data(sdr, n_top = 10, scores = c(3, 6, 9), n_off = 12)
  k <- sm$off_keep
  expect_equal(length(k), 12)
  expect_equal(sm$W, 12)
  expect_equal(sm$pA_off, sl$pA_off[, k])
  expect_equal(sm$K0_off, matrix(sdr$stan$po_K0, 2, 60, byrow = TRUE)[, k])
  expect_equal(sm$rar_off, sl$rar_off[k])
  expect_equal(sm$top, sl$top[k])
  expect_equal(sm$nZ + sm$nP, 2 * 12)
  bm <- sm$ps[2]:sm$pe[2]
  expect_equal(sm$p_K[bm], K[2, k][sm$p_lem[bm]])
  expect_equal(sm[c("K_on", "th_score", "yk1")], sl[c("K_on", "th_score", "yk1")])
  expect_equal(use_true_pA(sm, sdr, pA)$pA_off[1, ], unname(pA["a", lx$lemma[!lx$on_form]][k]))

  # A sample of the on-form lemmas: spread across difficulty, scores scaled to the share kept.
  J <- sdr$stan$J
  expect_equal(sl$on_keep, seq_len(J))
  expect_equal(sl$scores, c(3, 6, 9))
  so <- make_lemma_data(sdr, n_top = 10, scores = c(3, 6, 9), n_on = 6)
  o <- so$on_keep
  expect_equal(c(so$J, length(o)), c(6, 6))
  expect_equal(range(rank(sl$delta_on)[o]), c(floor(J / 12) + 1, floor(5.5 * J / 6) + 1))
  expect_equal(so$scores, c(3, 6, 9) * 6 / J)
  expect_equal(vapply(so$th_score, function(t) sum(plogis(t - so$delta_on)), 0), so$scores,
               tolerance = 1e-3)
  expect_equal(so$delta_on, sl$delta_on[o])
  expect_equal(so$K_on, sl$K_on[, o])
  expect_equal(so$K0_on, sl$K0_on[, o])
  expect_equal(so$yk1[[2]], sl$yk1[[2]][o, ])
  expect_equal(so$yu0[[1]], sl$yu0[[1]][o, ])
  expect_equal(so[c("pA_off", "p_K", "z_lem")], sl[c("pA_off", "p_K", "z_lem")])
  expect_equal(use_true_pA(so, sdr, pA)$pA_on[2, ], unname(pA["b", lx$lemma[lx$on_form]][o]))

  # Initial values match each model's parameters.
  expect_true(all(c("alpha_f", "alpha_r", "s_off") %in% names(lemma_init(sl)())))
  sl$fix_s <- 0L
  ip <- lemma_init(sl, "vocab_lemma_pois")()
  expect_false(any(c("alpha_f", "alpha_r", "s_off") %in% names(ip)))
  expect_equal(dim(ip$s_par), 1L)
  sl$fix_s <- 1L
  expect_null(lemma_init(sl, "vocab_lemma_pois")()$s_par)
  ie <- lemma_init(sl, "vocab_lemma_exact")()
  expect_true("alpha_r" %in% names(ie))
  expect_false("alpha_f" %in% names(ie))
  expect_equal(c(length(ie$lg_off), length(ie$lg_on)), c(sl$nP, sl$nPn))
  sl$fix_f <- 0L
  ic <- lemma_init(sl, "vocab_lemma_conv")()
  expect_false(any(c("alpha_f", "alpha_r", "s_off", "lg_off") %in% names(ic)))
  expect_equal(c(ic$cv_r, dim(ic$cv_f)), c(1, 1))
  sl$fix_f <- 1L
  expect_null(lemma_init(sl, "vocab_lemma_conv")()$cv_f)
  expect_gt(lemma_init(sl, "vocab_lemma_conv")()$g_aoa, 0)
  expect_equal(lemma_init(sl, "vocab_lemma_conv")()$f1, 0.3)
  expect_equal(lemma_init(c(sl, list(f1_prior = c(0, 0.02))), "vocab_lemma_conv")()$f1, 0)
  expect_null(lemma_init(sl, "vocab_lemma_pois")()$g_aoa)
  im <- lemma_init(sl, "vocab_lemma_miss")()
  expect_equal(c(length(im$mu_m), length(im$eta_m), im$cv_r), c(sl$C, sl$I, 1))

  # On-form pairs with tokens, by child, for the exact-count model.
  Kn <- sl$K_on
  expect_equal(sl$nPn, sum(Kn > 0))
  expect_equal(sl$pne - sl$pns + 1, as.integer(rowSums(Kn > 0)))
  bn <- sl$pns[2]:sl$pne[2]
  expect_equal(sl$pn_K[bn], Kn[2, sl$pn_lem[bn]])
  expect_true(all(Kn[1, -sl$pn_lem[sl$pns[1]:sl$pne[1]]] == 0))
  expect_equal(so$nPn, sum(sl$K_on[, o] > 0))
})

test_that("simulate_rates spreads the false tokens only when asked", {
  des <- list(other = data.frame(child_id = rep(sprintf("c%02d", 1:30), each = 2),
                                 age_month = rep(c(9, 24), 30), n_tokens = 2e5),
              admins = data.frame(child_id = sprintf("c%02d", 1:30), age_month = 24, form = "WS"))
  par <- sim_params_rates()
  # the default is the Poisson false stream, whatever null_max_age is
  expect_identical(simulate_rates(des, lexm, par, seed = 5)$child_counts,
                   simulate_rates(des, lexm, par, seed = 5, null_max_age = 0)$child_counts)
  # Infant-month counts of the most frequent lemma, per child: every token is false.
  top <- lexm$lemma[which.max(lexm$p)]
  cv <- function(alpha_f) {
    par$alpha_f <- alpha_f; par$sd_u <- 0; par$adult_sd <- 0
    cc <- simulate_rates(des, lexm, par, seed = 5)$child_counts
    k <- cc$n[cc$lemma == top & cc$age_month == 9]
    expect_equal(length(k), 30)
    sd(k) / mean(k)
  }
  expect_lt(cv(Inf), 0.1)      # thousands of tokens each: Poisson scatter is small
  expect_gt(cv(1), 0.6)        # a gamma multiplier with shape 1 has cv 1
})

test_that("bursts keep the mean count and make repeats", {
  set.seed(1); a <- r_bursts(rep(0.3, 10), 1)
  set.seed(1); expect_identical(a, stats::rpois(10, 0.3))   # no burst: the same draws as before
  set.seed(2); n <- r_bursts(rep(0.3, 2e5), 3)
  expect_equal(mean(n), 0.3, tolerance = 0.03)
  expect_equal(mean(n == 0), exp(-0.1), tolerance = 0.01)   # episodes at rate 0.3 / 3
  expect_equal(mean(n[n > 0]), 0.3 / (1 - exp(-0.1)), tolerance = 0.03)
  expect_equal(r_bursts(c(0, 0), 3), c(0, 0))
})

test_that("simulate_rates can drop the real tokens of the infant months", {
  des <- list(other = data.frame(child_id = rep(sprintf("c%02d", 1:30), each = 2),
                                 age_month = rep(c(9, 24), 30), n_tokens = 2e5),
              admins = data.frame(child_id = sprintf("c%02d", 1:30), age_month = 24, form = "WS"))
  par <- sim_params_rates()
  par$mu_xi <- 3                       # early talkers, so the infant months hold real tokens
  with_real <- simulate_rates(des, lexm, par, seed = 5)$child_counts
  par$infant_real <- FALSE
  without <- simulate_rates(des, lexm, par, seed = 5)$child_counts
  late <- function(d) { d <- d[d$age_month == 24, ]; rownames(d) <- NULL; d }
  expect_identical(late(with_real), late(without))
  m <- merge(with_real[with_real$age_month == 9, ], without[without$age_month == 9, ],
             by = c("child_id", "lemma"), all = TRUE, suffixes = c("_with", "_without"))
  m$n_without[is.na(m$n_without)] <- 0
  expect_false(anyNA(m$n_with))        # nothing appears that was not there before
  expect_true(all(m$n_without <= m$n_with))
  expect_lt(sum(m$n_without), sum(m$n_with))
})

test_that("simulate_rates can make parents miss lemmas at every administration", {
  des <- design
  des$other <- rbind(des$other, data.frame(child_id = c("a", "b"), age_month = 8, n_tokens = 4000))
  par <- sim_params_rates()
  base <- simulate_rates(des, lexm, par, seed = 5)
  par0 <- par; par0$sd_m <- 1            # no miss rate: nothing extra is drawn
  expect_identical(simulate_rates(des, lexm, par0, seed = 5)$cdi, base$cdi)
  expect_true(all(base$truth$children$eta_m == 0))
  par$m_miss <- c(1, 0, 0, 0)            # every noun is missed, nothing else
  s <- simulate_rates(des, lexm, par, seed = 5)
  noun <- lexm$lemma[lexm$cls == 1]
  expect_true(all(s$cdi$produces[s$cdi$lemma %in% noun] == 0))
  expect_identical(s$cdi[c("child_id", "age_month", "lemma")], base$cdi[c("child_id", "age_month", "lemma")])
})

test_that("aoa_feature centres the log rating and fills gaps from class and frequency", {
  rt <- data.frame(lemma = lexm$lemma[c(1:10, 13:40)], aoa = seq(3, 10, length.out = 38))
  x <- aoa_feature(lexm, rt)
  expect_length(x, nrow(lexm))
  expect_equal(stats::median(x[!lexm$on_form]), 0)
  has <- lexm$lemma %in% rt$lemma
  # rated lemmas keep the differences of their log ratings
  expect_equal(diff(x[has]), diff(log(rt$aoa[match(lexm$lemma[has], rt$lemma)])))
  # an unrated lemma gets the prediction of the regression on class and log frequency
  d <- data.frame(x = log(rt$aoa[match(lexm$lemma, rt$lemma)]), cls = factor(lexm$cls), lp = lexm$lp)
  pred <- stats::predict(stats::lm(x ~ cls + cls:lp, d[has, ]), d[!has, ])
  expect_equal(unname(x[!has] - x[has][1]), unname(pred - d$x[has][1]))
})

test_that("simulate_rates adds the rating's effect to off-form difficulty only", {
  des <- design
  des$other <- data.frame(child_id = c("a", "b"), age_month = 20, n_tokens = 4000)
  par <- sim_params_rates()
  base <- simulate_rates(des, lexm, par, seed = 5)$truth$delta
  lx <- lexm; lx$x_aoa <- seq(-1, 1, length.out = nrow(lx))
  expect_identical(simulate_rates(des, lx, par, seed = 5)$truth$delta, base)   # slope 0
  par$g_aoa <- 2
  shifted <- simulate_rates(des, lx, par, seed = 5)$truth$delta
  expect_equal(shifted - base, ifelse(lx$on_form, 0, 2 * lx$x_aoa))
  par$g_aoa <- 0; lx$u <- rev(lx$x_aoa); lx$v <- as.numeric(seq_len(nrow(lx)) %% 5 == 0)
  par$g_off <- c(u = -1.5, v = 3)
  moved <- simulate_rates(des, lx, par, seed = 5)$truth$delta
  expect_equal(moved - base, ifelse(lx$on_form, 0, -1.5 * lx$u + 3 * lx$v))
})

test_that("reported_at discounts the true count by misses and one-off errors", {
  d <- c(-2, 0, 2)
  expect_equal(reported_at(c(-1, 3), d), vapply(c(-1, 3), function(t) sum(plogis(t - d)), 0))
  expect_equal(reported_at(1, d, m = 0.25), 0.75 * sum(plogis(1 - d)))
  expect_equal(reported_at(1, d, m = c(1, 0, 0)), sum(plogis(1 - d[2:3])))
  p <- plogis(1 - d)
  expect_equal(reported_at(1, d, e0 = 0.1, e1 = 0.2), sum(0.8 * p + 0.1 * (1 - p)))
})

test_that("newest_csvs keeps only the newest run's files", {
  d <- tempfile(); dir.create(d)
  f <- c("m-202612082040-1-8b694a.csv", "m-202612082040-2-8b694a.csv",
         "m-202612090050-1-81d108.csv", "m-202612090050-2-81d108.csv")
  file.create(file.path(d, f))
  expect_equal(basename(newest_csvs(d)), f[3:4])
  file.create(file.path(d, "other.csv"))
  expect_equal(length(newest_csvs(d)), 5)
  expect_equal(newest_csvs(tempfile()), character(0))
})

test_that("the graded variant puts every month in the window and has no infant term", {
  des <- list(other = data.frame(child_id = rep(c("a", "b"), each = 6),
                                 age_month = rep(c(9, 14, 19, 22, 24, 30), 2),
                                 n_tokens = rep(c(4000, 5000, 3000, 6000, 7000, 3000), 2)),
              admins = design$admins)
  s <- simulate_rates(des, lexm, sim_params_rates(), seed = 4, null_max_age = -1)
  usual <- make_stan_data(lexm, s$months, s$cdi, s$child_counts, s$adult_counts, prior,
                          bins_per_class = 3, other_months = s$other_months)$stan
  graded <- make_stan_data(lexm, s$months, s$cdi, s$child_counts, s$adult_counts, prior,
                           bins_per_class = 3, other_months = s$other_months,
                           min_age = 0, null_max_age = -1)$stan
  expect_true(all(usual$N0 > 0))
  expect_equal(graded$N0, c(0, 0))
  expect_true(all(graded$K0_on == 0) && all(graded$po_K0 == 0))
  # child a: CDIs at 12, 18, 24; transcript months 9 to 24 within a month of the last CDI
  expect_equal(graded$age[1, seq_len(graded$G[1])], c(9, 12, 14, 18, 19, 22, 24))
  expect_equal(usual$age[1, seq_len(usual$G[1])], c(12, 18, 19, 22, 24))
  # every child-labelled token of those months is in the window's counts
  cc <- s$child_counts[s$child_counts$child_id == "a" & s$child_counts$age_month <= 25, ]
  expect_equal(sum(graded$K_on[1, ]) + sum(matrix(graded$po_K, 2, byrow = TRUE)[1, ]), sum(cc$n))
  expect_equal(graded$N[1, seq_len(graded$G[1])], c(4000, 0, 5000, 0, 3000, 6000, 7000))
})

test_that("per-CDI answer matrices add up to the onset-grid counts", {
  simr <- simulate_rates(
    list(other = data.frame(child_id = rep(c("a", "b"), each = 6),
                            age_month = rep(c(9, 18, 19, 22, 24, 30), 2),
                            n_tokens = rep(c(4000, 5000, 0, 6000, 7000, 3000), 2)),
         admins = design$admins),
    lexm, sim_params_rates(), seed = 3)
  sr <- make_stan_data(lexm, simr$months, simr$cdi, simr$child_counts, simr$adult_counts, prior,
                       bins_per_class = 3, other_months = simr$other_months)$stan
  for (i in seq_len(sr$I)) {
    # the old counts are the new answers summed over CDIs, known or not at each onset
    expect_equal(sr$tk[[i]] %*% sr$kp[[i]], sr$yk1[[i]], ignore_attr = TRUE)
    expect_equal(sr$tu[[i]] %*% sr$kp[[i]], sr$yk0[[i]], ignore_attr = TRUE)
    real <- matrix(as.numeric(colSums(sr$tk[[i]] + sr$tu[[i]]) > 0), sr$Cmax, sr$Gmax + 1)
    g1 <- seq_len(sr$G[i] + 1)                       # the columns the model reads
    expect_equal((sr$tk[[i]] %*% (real - sr$kp[[i]]))[, g1], sr$yu1[[i]][, g1], ignore_attr = TRUE)
    expect_equal((sr$tu[[i]] %*% (real - sr$kp[[i]]))[, g1], sr$yu0[[i]][, g1], ignore_attr = TRUE)
  }
  # months since a first-known grid point: zero at the CDI's own grid point
  g <- sr$age[1, seq_len(sr$G[1])]
  k <- which(sr$kp[[1]][1, ] == 1)
  a <- g[max(k)]
  expect_equal(sr$dm[[1]][1, k], a - g[k])
  expect_true(all(sr$dm[[1]][sr$kp[[1]] == 0] == 0))
})

test_that("simulated misses fade with months since onset", {
  des <- design
  des$other <- rbind(des$other, data.frame(child_id = c("a", "b"), age_month = 8, n_tokens = 4000))
  par <- sim_params_rates(); par$e1 <- 0.5; par$e0 <- 0
  flat <- simulate_rates(des, lexm, par, seed = 5)
  par$rho <- 5                                   # gone within a month of onset
  fading <- simulate_rates(des, lexm, par, seed = 5)
  expect_identical(fading$cdi[c("child_id", "age_month", "lemma")], flat$cdi[c("child_id", "age_month", "lemma")])
  expect_true(all(fading$cdi$produces >= flat$cdi$produces))   # same draws, smaller miss rates
  expect_gt(sum(fading$cdi$produces), sum(flat$cdi$produces))
  par$rho <- 0
  expect_identical(simulate_rates(des, lexm, par, seed = 5)$cdi, flat$cdi)
})

test_that("simulated unlearnable off-form lemmas are never known", {
  des <- design
  des$other <- rbind(des$other, data.frame(child_id = c("a", "b"), age_month = 8, n_tokens = 4000))
  par <- sim_params_rates()
  base <- simulate_rates(des, lexm, par, seed = 7)
  par$l0 <- -50                                  # nothing off-form is learnable
  none <- simulate_rates(des, lexm, par, seed = 7)
  off <- !lexm$on_form
  expect_true(all(is.infinite(none$truth$eps[1, off])))
  expect_true(all(is.finite(none$truth$eps[1, !off])))
  par$l0 <- Inf                                  # the default: no draw, the old output
  expect_identical(simulate_rates(des, lexm, par, seed = 7)$child_counts, base$child_counts)
})

test_that("the learnable fraction scales the expected off-form table", {
  d <- c(-1, 0, 2)
  expect_equal(off_at(c(0, 50), d, 1, pi = 1), off_at(c(0, 50), d, 1))
  expect_equal(off_at(50, d, 1, pi = c(1, 0.5, 0.25)), 1.75)
})

test_that("simulate_rates adds tokens of lemmas known or not, after the infant months only", {
  des <- list(other = data.frame(child_id = rep(sprintf("c%02d", 1:6), each = 2),
                                 age_month = rep(c(9, 24), 6), n_tokens = 2e5),
              admins = data.frame(child_id = sprintf("c%02d", 1:6), age_month = 24, form = "WS"))
  par <- sim_params_rates()
  par$mu_xi <- -30                     # nobody knows anything: no real tokens
  par$f0 <- -30                        # and no false ones
  base <- simulate_rates(des, lexm, par, seed = 5)
  expect_equal(nrow(base$child_counts), 0)
  par$echo <- 0.05
  with <- simulate_rates(des, lexm, par, seed = 5)
  expect_true(all(with$child_counts$age_month == 24))
  # 0.05 tokens per adult token, whatever the lemma: 6 children x 2e5 x 0.05 in all
  expect_equal(sum(with$child_counts$n), 6 * 2e5 * 0.05, tolerance = 0.02)
  first <- function(d) d[d$child_id == "c01", ]        # drawn before any of these tokens
  expect_identical(first(with$cdi), first(base$cdi))   # the CDI is untouched
  expect_identical(with$truth$delta, base$truth$delta)
})

test_that("sim_params_from_fit puts a fit's medians and children into the simulation", {
  sc <- c(tau_off = 3.4, s_off = 1, f0 = -3.6, f1 = 1.4, r0 = -2, r1 = -0.5, b = 0.95,
          alpha_f = 0.37, alpha_r = 1.5, e0 = 0.004, e1 = 0.47, rho = 0.38, sigma_psi = 1.4,
          l0 = 0, l1 = 0,
          stats::setNames(c(5, 6, 7, 8), sprintf("a_off[%d]", 1:4)),
          stats::setNames(c(1.1, 1.2, 1.3, 1.4), sprintf("beta_off[%d]", 1:4)),
          stats::setNames(1:7 / 10, sprintf("h_raw[%d]", 1:7)),
          stats::setNames(c(-0.1, -0.2, -0.3), sprintf("c_raw[%d]", 1:3)))
  ch <- c("xi[1]" = -2, "xi[2]" = -1, "kappa[1]" = 10, "kappa[2]" = 12, "u[1]" = 0.1,
          "u[2]" = 0.2, "v[1]" = -0.1, "v[2]" = -0.2)
  s <- list(scalars = data.frame(variable = names(sc), median = unname(sc)),
            children = data.frame(variable = names(ch), median = unname(ch)), learn = 0)
  par <- sim_params_from_fit(s)
  expect_equal(unname(par$a_off), c(5, 6, 7, 8))
  expect_named(par$a_off, names(sim_params_rates()$a_off))
  expect_equal(par$h_on, c(0, 0.1, 0.2, 0.3))          # on-form class 1 is the reference
  expect_equal(par$h_off, c(0.4, 0.5, 0.6, 0.7))
  expect_equal(par$c_real, c(0, -0.1, -0.2, -0.3))
  expect_equal(c(par$alpha, par$alpha_f, par$sd_false_word, par$rho, par$e1),
               c(1.5, 0.37, 1.4, 0.38, 0.47))
  expect_equal(par$l0, Inf)                            # no learnable fraction in that fit
  expect_equal(par$children, data.frame(xi = c(-2, -1), kappa = c(10, 12), u = c(0.1, 0.2),
                                        v = c(-0.1, -0.2)))
  des <- list(other = data.frame(child_id = rep(c("b", "a"), each = 2),
                                 age_month = rep(c(9, 24), 2), n_tokens = 1e4),
              admins = data.frame(child_id = c("b", "a"), age_month = 24, form = "WS"))
  kids <- simulate_rates(des, lexm, par, seed = 1)$truth$children
  expect_equal(kids$child_id, c("a", "b"))             # rows go with the sorted ids
  expect_equal(kids$xi, c(-2, -1))
  expect_equal(kids$kappa, c(10, 12))
  s$learn <- 1
  s$scalars$median[s$scalars$variable == "l0"] <- -1.2
  expect_equal(sim_params_from_fit(s)$l0, -1.2)
})

test_that("init_from_draw fills shared parameters and keeps their shape", {
  source(file.path("..", "..", "R", "fit_lemma.R"))
  init <- list(xi = c(0, 0), b = 1, cv_f = array(1, dim = 1), l0_par = array(3, dim = 1),
               z_off = c(0, 0, 0))
  draw <- c(lp__ = -5, "xi[1]" = -2, "xi[2]" = -1, b = 0.9, "cv_f[1]" = 1.6, "z_off[1]" = 9,
            "xib[1]" = 7)
  out <- init_from_draw(init, draw)
  expect_equal(out$xi, c(-2, -1))
  expect_equal(out$b, 0.9)
  expect_equal(out$cv_f, array(1.6, dim = 1))
  expect_equal(out$l0_par, array(3, dim = 1))          # not in the other fit: left alone
  expect_equal(out$z_off, c(0, 0, 0))                  # a different length: left alone
})
