# Artificial ceiling test on Wordbank (2026-12-19; suggested by an outside review of
# docs/model.pdf). Does an ability read off a nearly full checklist predict how many
# harder words a child says?
#
# The Words & Sentences items are split by difficulty: the easiest N are the "checklist",
# the rest are held out and play the off-form words. Unlike off-form words, the held-out
# ones have parent report, so the prediction can be checked. One more split takes every
# other item in order of difficulty, so the checklist keeps its share of the hardest
# items: that asks whether the last few hard items carry as much about ability as the
# one-parameter model says (they are then on the ruler, not only predicted by it). Difficulties (and for the
# two-parameter model, discriminations) and the population of abilities are those of the
# accelerating accumulator fitted to the Thal sample (Frank 2026), the same difficulties
# the vocabulary model fixes. Children: Thal (the fitted sample) and, out of sample,
# Smith and Marchman. Complete W&S administrations only.
#
# Predictions of the held-out count from the checklist score s:
#   inversion  the ability at which the expected checklist score is s (what the table
#              in R/fit_lemma.R does); s is moved half a word inside 0 and N
#   cond       E[held-out | s], abilities weighted by the population at the sample's ages
#   cond_age   E[held-out | s, age]
#   pattern    E[held-out | which checklist items were ticked, age]; equal to cond_age
#              under the one-parameter model
#
# Writes results/ceiling_test.csv (binned by checklist score) and figs/ceiling_test.png.
#
#   Rscript scripts/32_ceiling_test.R [acceleration fits dir]

suppressPackageStartupMessages(library(ggplot2))
source("R/fit_lemma.R"); source("R/estimand.R")

args <- commandArgs(trailingOnly = TRUE)
fits <- if (length(args)) args[1] else
  Sys.getenv("ACCEL_FITS", "~/Projects/acceleration/fits/bayes_long")
sumdir <- file.path(fits, "summaries")

# ---- data: complete W&S administrations as an admins x items 0/1 matrix ----------------
psi <- list(rasch = utils::read.csv(file.path(sumdir, "thal_a3_m3_psi.csv")),
            twopl = utils::read.csv(file.path(sumdir, "thal_a3_m32pl_psi.csv")))
stopifnot(identical(psi$rasch$item, psi$twopl$item))
read_ws <- function(name) {
  b <- readRDS(file.path(fits, sprintf("bundle_%s_a3.rds", name)))
  sd <- b$stan_data
  col <- match(b$item_ix$item, psi$rasch$item)[sd$jj]
  Y <- matrix(NA_integer_, sd$A, nrow(psi$rasch))
  Y[cbind(sd$aa, col)] <- sd$y
  list(Y = Y, age = sd$admin_age, child = sd$admin_to_child, log_H = sd$log_H, a0 = sd$a0)
}
dat <- lapply(c(Thal = "thal", Smith = "smith", Marchman = "marchman"), read_ws)
# Items every W&S administration has, and the administrations that have them all.
ws_item <- Reduce(`&`, lapply(dat, function(d) colSums(!is.na(d$Y)) >= 0.4 * nrow(d$Y)))
dat <- lapply(dat, function(d) {
  full <- rowSums(is.na(d$Y[, ws_item])) == 0
  list(Y = d$Y[full, ws_item], age = d$age[full], child = d$child[full],
       log_H = d$log_H, a0 = d$a0)
})
J <- sum(ws_item)
for (n in names(dat)) cat(sprintf("%s: %d complete W&S administrations, %d children, %d items\n",
  n, nrow(dat[[n]]$Y), length(unique(dat[[n]]$child)), J))

# ---- models: item curves and population of abilities (Thal fits) -----------------------
population <- function(file) {
  s <- as.data.frame(readRDS(file.path(sumdir, file)))
  v <- stats::setNames(s$median, s$variable)
  list(mu_xi = v[["mu_xi"]] + dat$Thal$log_H, kappa = v[["kappa_pop"]], sd_xi = v[["sigma_a"]],
       sd_kappa = v[["sigma_b"]], rho = v[["rho_ab"]], a0 = dat$Thal$a0)
}
th <- seq(-16, 18, by = 0.05)
models <- list(
  rasch = list(delta = psi$rasch$delta_j[ws_item], lambda = rep(1, J),
               pop = population("thal_a3_m3.summary.rds")),
  twopl = list(delta = psi$twopl$delta_j[ws_item], lambda = psi$twopl$lambda[ws_item],
               pop = population("thal_a3_m32pl.summary.rds")))
for (m in names(models)) models[[m]]$P <-
  stats::plogis(t(models[[m]]$lambda * t(outer(th, models[[m]]$delta, "-"))))
easy_first <- order(models$rasch$delta)       # one split for both models

# ---- predictions -----------------------------------------------------------------------
predict_held <- function(d, m, short) {
  P <- m$P; held <- setdiff(seq_len(J), short); N <- length(short)
  s <- rowSums(d$Y[, short]); h <- rowSums(d$Y[, held])
  g <- rowSums(P[, held]); f <- rowSums(P[, short])
  pm <- count_pmf(P[, short])
  ages <- sort(unique(d$age))
  pr <- vapply(ages, function(a) ability_prior(th, a, m$pop), th)          # grid x ages
  pr_adm <- pr[, match(d$age, ages)]                                       # grid x admins
  lik_s <- pm[, s + 1]
  ll <- log(P[, short]) %*% t(d$Y[, short]) + log1p(-P[, short]) %*% t(1 - d$Y[, short])
  data.frame(s = s, N = N, held = h, n_held = length(held), age = d$age,
             inversion = stats::approx(th, g, stats::approx(f, th, pmin(pmax(s, 0.5), N - 0.5))$y)$y,
             cond = expected_given(lik_s, rowMeans(pr_adm), g),
             cond_age = expected_given(lik_s, pr_adm, g),
             pattern = expected_given(exp(sweep(ll, 2, apply(ll, 2, max))), pr_adm, g))
}
sizes <- c(100, 200, 340, 480, 580)
splits <- c(stats::setNames(lapply(sizes, function(N) easy_first[seq_len(N)]), paste("easiest", sizes)),
            list("every other" = easy_first[seq(1, J, by = 2)]))
adm <- do.call(rbind, lapply(names(models), function(mn) do.call(rbind, lapply(names(dat),
  function(dn) do.call(rbind, lapply(names(splits), function(sp)
    cbind(model = mn, sample = dn, split = sp, predict_held(dat[[dn]], models[[mn]], splits[[sp]]))))))))
adm$split <- factor(adm$split, names(splits))

# ---- summary by checklist score (share of the checklist ticked) -------------------------
est <- c("inversion", "cond", "cond_age", "pattern")
adm$band <- cut(adm$s / adm$N, c(-Inf, 0.25, 0.5, 0.75, 0.9, 0.95, 0.98, 0.9999, Inf),
                c("0-25%", "25-50%", "50-75%", "75-90%", "90-95%", "95-98%", "98-<100%", "all ticked"))
out <- do.call(rbind, lapply(split(adm, list(adm$model, adm$sample, adm$split, adm$band), drop = TRUE),
  function(x) cbind(x[1, c("model", "sample", "split", "N", "n_held", "band")], n = nrow(x),
                    mean_s = mean(x$s), mean_age = mean(x$age), observed = mean(x$held),
                    se = stats::sd(x$held) / sqrt(nrow(x)), as.list(colMeans(x[est])))))
out <- out[order(out$model, out$sample, out$split, out$band), ]
rownames(out) <- NULL
utils::write.csv(out, "results/ceiling_test.csv", row.names = FALSE)

# Predicted over observed held-out words, administrations with 90%+ of the checklist ticked.
top <- adm[adm$s / adm$N >= 0.9, ]
ratio <- do.call(rbind, lapply(split(top, list(top$model, top$sample, top$split), drop = TRUE),
  function(x) cbind(x[1, c("model", "sample", "split")], n = nrow(x), observed = mean(x$held),
                    as.list(round(colMeans(x[est]) / mean(x$held), 2)))))
rownames(ratio) <- NULL
cat("\nPredicted / observed held-out words, 90%+ of the checklist ticked:\n")
print(ratio[order(ratio$model, ratio$sample, ratio$split), ], row.names = FALSE)

# Are the hardest items poorer measures of ability? Discrimination (two-parameter fit,
# geometric mean 1) by difficulty rank.
rk <- rank(-models$rasch$delta)
cat("\nMedian discrimination: hardest 30 items", round(stats::median(models$twopl$lambda[rk <= 30]), 2),
    "| hardest 31-100", round(stats::median(models$twopl$lambda[rk > 30 & rk <= 100]), 2),
    "| the rest", round(stats::median(models$twopl$lambda[rk > 100]), 2), "\n")

# ---- figure: observed and predicted held-out words by checklist score ------------------
long <- stats::reshape(out[out$model == "rasch" & out$split != "easiest 100", ],
                       direction = "long", varying = est[1:3], v.names = "predicted",
                       timevar = "estimator", times = est[1:3], idvar = c("sample", "split", "band"))
long$estimator <- factor(long$estimator, est[1:3],
  c("single ability (current table)", "expected given score", "expected given score and age"))
long$split <- droplevels(long$split)
levels(long$split) <- sprintf("%s (%d held out)", levels(long$split),
                              long$n_held[match(levels(long$split), long$split)])
long$sample <- factor(long$sample, names(dat),
                      c("Thal (fitted sample)", "Smith (out of sample)", "Marchman (out of sample)"))
p <- ggplot(long, aes(band, group = estimator)) +
  geom_line(aes(y = predicted, colour = estimator)) +
  geom_pointrange(aes(y = observed, ymin = observed - 2 * se, ymax = observed + 2 * se),
                  size = 0.25, colour = "grey20") +
  facet_grid(sample ~ split) +
  scale_colour_manual(values = c("#D55E00", "#0072B2", "#009E73")) +
  labs(x = "share of the checklist ticked", y = "held-out (harder) words ticked", colour = "prediction",
       title = "Artificial ceiling test: harder Words & Sentences words predicted from the easier ones",
       subtitle = "Points: observed mean (2 se, administrations taken as independent). One-parameter model, Thal difficulties.",
       caption = "Wordbank data. Drafted with Claude Fable 5.2; not yet reviewed by a human.") +
  theme_minimal(base_size = 9) +
  theme(legend.position = "bottom", axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid.minor = element_blank())
ggsave("figs/ceiling_test.png", p, width = 11, height = 7, dpi = 150)
