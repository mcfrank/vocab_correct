for (f in c("lexicon.R", "simulate.R", "model_data.R", "recover.R", "fit_lemma.R", "counts.R",
            "child_panels.R")) {
  source(file.path("..", "..", "R", f))
}

# A toy lexicon (12 on-form lemmas, 60 off-form) and two simulated children.
toy_lex <- data.frame(
  lemma = sprintf("w%02d", 1:72), n_input = round(exp(seq(9, 2, length.out = 72))),
  lexical_class = rep(CLASSES, 18), proper = FALSE, on_form = rep(c(TRUE, FALSE), c(12, 60)))
toy_delta <- data.frame(lemma = toy_lex$lemma[1:12], delta = seq(-3, 3, length.out = 12),
                        on_wg = rep(c(TRUE, FALSE), c(8, 4)))
lexm <- prep_lexicon(toy_lex, toy_delta)
simr <- simulate_rates(
  list(other = data.frame(child_id = rep(c("a", "b"), each = 6),
                          age_month = rep(c(9, 18, 19, 22, 24, 30), 2),
                          n_tokens = rep(c(4000, 5000, 0, 6000, 7000, 3000), 2)),
       admins = data.frame(child_id = c("a", "a", "a", "b", "b"), age_month = c(12, 18, 24, 20, 23),
                           form = c("WG", "WS", "WS", "WS", "WS"))),
  lexm, sim_params_rates(), seed = 3)
sdr <- make_stan_data(lexm, simr$months, simr$cdi, simr$child_counts, simr$adult_counts,
                      c(rho0_mean = 0, rho0_sd = 1, rho1_mean = 0, rho1_sd = 1),
                      bins_per_class = 3, other_months = simr$other_months)
st <- make_lemma_data(sdr, n_top = 10, scores = c(3, 6, 9))
x <- c("xi[1]" = -1, "xi[2]" = 0, "kappa[1]" = 10, "kappa[2]" = 8, "u[1]" = 0, "u[2]" = 0.2,
       "v[1]" = 0, "v[2]" = -0.1, stats::setNames(c(5, 5.5, 5, 4), sprintf("a_off[%d]", 1:4)),
       stats::setNames(rep(0.5, 4), sprintf("beta_off[%d]", 1:4)),
       stats::setNames(rep(0.1, 7), sprintf("h_raw[%d]", 1:7)),
       stats::setNames(c(-0.2, 0.2, 0), sprintf("c_raw[%d]", 1:3)),
       stats::setNames(rep(0, 60), sprintf("z_off[%d]", 1:60)),
       stats::setNames(rep(0, 12), sprintf("psi_raw_on[%d]", 1:12)),
       stats::setNames(rep(0, 60), sprintf("psi_raw_off[%d]", 1:60)),
       tau_off = 1, s_off = 1.3, sigma_psi = 0.5, f0 = -2, f1 = 0.3, r0 = -2, r1 = 0.1, b = 0.95,
       alpha_f = 2, alpha_r = 0.6, e0 = 0.01, e1 = 0.05)
p <- lemma_pars(x)
d <- child_lemma_table(st, p, 1)

test_that("the table has one row per lemma, at the child's last CDI by default", {
  expect_equal(nrow(d), 72)
  expect_equal(sum(d$on_form), 12)
  expect_equal(attr(d, "age"), 24)
  expect_true(all(d$post >= 0 & d$post <= 1 & d$prior > 0 & d$prior < 1))
  expect_equal(sum(d$asked), 12)                 # a WS form asks every on-form lemma
  expect_true(all(is.na(d$produces[!d$on_form])))
  expect_equal(d$K, c(st$K_on[1, ], matrix(sdr$stan$po_K, 2, 60, byrow = TRUE)[1, ]))
})

test_that("the prior is the logistic curve of ability against difficulty", {
  th <- -1 + 10 * log(24.5 / 18)
  expect_equal(d$prior[1:12], plogis(th - st$delta_on))
  delta_off <- c(5, 5.5, 5, 4)[st$cls_off] + 0.5 * st$rar_off
  expect_equal(d$prior[13:72], plogis((th - delta_off) / 1.3))
})

test_that("an off-form lemma with no token is less likely known than before; tokens raise it", {
  off0 <- !d$on_form & d$K == 0
  expect_gt(sum(off0), 10)
  expect_true(all(d$post[off0] <= d$prior[off0] + 1e-12))
  # the same lemma with many tokens, far above the expected false count
  w <- which(off0)[1] - 12
  st2 <- st
  st2$nP <- st$nP + 1L
  st2$p_lem <- append(st$p_lem, w, after = st$pe[1])
  st2$p_K <- append(st$p_K, 200L, after = st$pe[1])
  st2$pe[1] <- st$pe[1] + 1L
  d2 <- child_lemma_table(st2, p, 1)
  expect_equal(d2$K[w + 12], 200)
  expect_gt(d2$post[w + 12], 0.99)
})

test_that("a checked CDI item is almost surely known, an unchecked one rarely", {
  on <- d[d$on_form, ]
  expect_true(all(on$post[on$produces & on$K == 0] > 0.5))
  expect_true(all(on$post[!on$produces & on$K == 0] < on$prior[!on$produces & on$K == 0]))
})

test_that("averaging over identical draws returns the single-draw table", {
  draws <- rbind(x, x, x)
  m <- child_posterior(st, draws, children = 1:2)
  expect_equal(m[[1]], d)
  expect_equal(m[[2]]$post, child_lemma_table(st, p, 2)$post)
})
