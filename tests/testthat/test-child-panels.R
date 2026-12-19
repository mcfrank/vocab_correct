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

test_that("months_prediction over the window's months gives the table's false tokens", {
  g <- st$G[1]
  m <- months_prediction(st, p, 1, st$age[1, seq_len(g)], st$N[1, seq_len(g)])
  expect_equal(nrow(m), 72)
  expect_equal(m$lam0, d$lam0, tolerance = 1e-8)
  expect_true(all(m$two >= m$two0 - 1e-12))        # real tokens only add
  expect_true(all(m$known > 0 & m$known < 1))
})

test_that("months_prediction scales with the others' tokens and knows less earlier", {
  a <- months_prediction(st, p, 1, 14, 1000)
  b <- months_prediction(st, p, 1, 14, 3000)
  late <- months_prediction(st, p, 1, 28, 1000)
  expect_equal(b$lam0, 3 * a$lam0)
  expect_equal(b$lam1, 3 * a$lam1)
  expect_equal(a$known, stats::plogis((p$xi[1] + p$kappa[1] * log(14.5 / st$a0) - lemma_rows(st, p, 1)$delta) /
                                        lemma_rows(st, p, 1)$s))
  expect_true(all(late$known > a$known))
  # two or more false tokens: the negative binomial tail
  expect_equal(a$two0, 1 - stats::pnbinom(1, size = p$alpha_f, mu = a$lam0))
})

test_that("lemma_rows adds the predictors' effect to off-form difficulty only", {
  st2 <- st; st2$X_off <- cbind(a = seq(-1, 1, length.out = st$W), b = rep(c(0, 1), length.out = st$W))
  p2 <- p; p2$g_off <- c(2, -3)
  expect_equal(lemma_rows(st2, p2, 1)$delta - lemma_rows(st, p, 1)$delta,
               c(rep(0, st$J), 2 * st2$X_off[, "a"] - 3 * st2$X_off[, "b"]), ignore_attr = TRUE)
  expect_equal(lemma_pars(c(x, "g_off[1]" = 2, "g_off[2]" = -3))$g_off, c(2, -3))
})

test_that("fading misses: rho near zero gives the constant-miss answer, rho > 0 moves it", {
  expect_equal(p$rho, 0)
  p1 <- p; p1$rho <- 1e-9
  expect_equal(child_lemma_table(st, p1, 1)$post, d$post, tolerance = 1e-6)
  p2 <- p; p2$rho <- 1
  expect_false(isTRUE(all.equal(child_lemma_table(st, p2, 1)$post, d$post)))
})

test_that("expected_ticks: constant misses without fading, fewer misses with it", {
  e <- expected_ticks(st, p)
  expect_equal(nrow(e), sum(vapply(st$kp, function(k) sum(rowSums(k) > 0), 0)))
  expect_equal(e$ticked, (1 - p$e1) * e$known + p$e0 * (st$J - e$known), tolerance = 1e-8)
  p2 <- p; p2$rho <- 0.5
  e2 <- expected_ticks(st, p2)
  expect_equal(e2$known, e$known)
  expect_true(all(e2$ticked >= e$ticked - 1e-9))
  # other lemmas: the defaults spelled out change nothing; weights and spread enter as stated
  expect_equal(expected_ticks(st, p2, st$delta_on, rep(1, st$J), 1), e2)
  half <- expected_ticks(st, p2, st$delta_on, rep(0.5, st$J))
  expect_equal(half[c("known", "ticked")], 0.5 * e2[c("known", "ticked")])
  hard <- expected_ticks(st, p2, st$delta_on + 2)
  expect_true(all(hard$known < e2$known))
  hit <- function(x) (x$ticked - p2$e0 * (st$J - x$known)) / x$known         # share of known ticked
  expect_true(all(hit(hard) <= hit(e2) + 1e-9))                               # newer words, more misses
  wide <- expected_ticks(st, p, rep(0, 3), s = 2)
  th <- p$xi[wide$i] + p$kappa[wide$i] * log((wide$age + 0.5) / st$a0)
  expect_equal(wide$known, 3 * stats::plogis(th / 2))
})

test_that("detail returns the onset probabilities behind post", {
  dd <- child_lemma_table(st, p, 1, detail = TRUE)
  o <- attr(dd, "onset")
  expect_equal(dim(o), c(72, st$G[1] + 1))
  expect_equal(rowSums(o), rep(1, 72))
  expect_equal(rowSums(o[, seq_len(attr(dd, "k")), drop = FALSE]), dd$post)
  expect_equal(dim(attr(dd, "lam1")), dim(o))
  expect_true(all(attr(dd, "lam1")[, ncol(o)] == 0))     # never known: no real tokens
  expect_null(attr(d, "onset"))
  expect_equal(dd$post, d$post)
})
