# Are homes' word rates stable, or bursts? Adult (FEM/MAL) lemma counts by month (export
# v7), each home's months split in two.
#
# Model: in half s, home h says lemma w y ~ Poisson(lam * G * B_s) times, where lam is the
# shared expectation (the home-half's adult tokens times the lemma's share among the other
# homes), G a stable home multiplier (mean 1, variance vG) and B_s a burst multiplier of
# that half (mean 1, variance vB), all independent. Then, summing over lemmas in a band,
#   sum y_A y_B / sum lam_A lam_B          = 1 + vG          (across halves)
#   sum y (y - 1) / sum lam^2              = (1 + vG)(1 + vB) (within a half)
# so the across-half moment gives the stable part and the within-half moment the total.
# Two splits: odd vs even months (anything lasting over a month counts as stable) and early
# vs late (only what persists across the recording window counts). 90% intervals by
# resampling homes. Aggregates over homes only.
#
#   Rscript scripts/30_home_time_split.R [export dir] [out csv] [figure]

args <- commandArgs(trailingOnly = TRUE)
dir <- if (length(args) >= 1) args[1] else "data/babyview_v7"
out <- if (length(args) >= 2) args[2] else "results/home_time_split.csv"
fig <- if (length(args) >= 3) args[3] else "figs/home_time_split.png"

o <- read.csv(file.path(dir, "other_month_lemma_counts.csv"))
o <- o[o$n_adult > 0, c("child_id", "age_month", "lemma", "n_adult")]

# Halves per home: odd/even months, and early/late split at the token-weighted median month.
mt <- aggregate(n_adult ~ child_id + age_month, o, sum)
mt$late <- ave(seq_len(nrow(mt)), mt$child_id, FUN = function(i) {
  m <- mt$age_month[i]; w <- mt$n_adult[i][order(m)]
  cut_m <- sort(m)[which(cumsum(w) >= sum(w) / 2)[1]]
  as.integer(m > cut_m)
})
o$late <- mt$late[match(paste(o$child_id, o$age_month), paste(mt$child_id, mt$age_month))]
o$odd <- o$age_month %% 2

lemmas <- sort(unique(o$lemma)); homes <- sort(unique(o$child_id))
counts <- function(sel) {
  x <- unclass(xtabs(n_adult ~ factor(child_id, homes) + factor(lemma, lemmas), o[sel, ]))
  dimnames(x) <- NULL; x
}
tot <- counts(rep(TRUE, nrow(o)))
pm <- colSums(tot) / sum(tot) * 1e6
band <- cut(pm, c(0, 1, 10, 100, Inf), right = FALSE,
            labels = c("<1 per M", "1-10 per M", "10-100 per M", "100+ per M"))

# Leave-one-home-out shares from all of the other homes' months.
P <- sweep(-tot, 2, colSums(tot), "+"); P <- P / rowSums(P)

moments <- function(A, B, hs, equal = FALSE) {
  LA <- rowSums(A)[hs] * P[hs, ]; LB <- rowSums(B)[hs] * P[hs, ]
  A <- A[hs, ]; B <- B[hs, ]
  sapply(levels(band), function(b) {
    j <- band == b
    # Token weighting: sums over the band, so its most frequent lemmas dominate. Equal
    # weighting: each lemma's expected moments rescaled to 1 first, so every lemma counts the
    # same (noisier for rare lemmas, but about a typical lemma of the band).
    w <- if (equal) 1 / (colSums(LA[, j] * LB[, j]) + colSums(LA[, j]^2) + colSums(LB[, j]^2)) else 1
    sw <- function(x) sum(sweep(x, 2, w, "*"))
    across <- sw(A[, j] * B[, j]) / sw(LA[, j] * LB[, j])
    within <- (sw(A[, j] * (A[, j] - 1)) + sw(B[, j] * (B[, j] - 1))) /
      (sw(LA[, j]^2) + sw(LB[, j]^2))
    c(vG = across - 1, vB = within / across - 1, vTot = within - 1)
  })
}

set.seed(1)
splits <- list(odd_even = list(o$odd == 1, o$odd == 0), early_late = list(o$late == 0, o$late == 1))
res <- do.call(rbind, lapply(names(splits), function(s) do.call(rbind, lapply(c(TRUE, FALSE), function(eq) {
  A <- counts(splits[[s]][[1]]); B <- counts(splits[[s]][[2]])
  ok <- which(rowSums(A) > 0 & rowSums(B) > 0)
  est <- moments(A, B, ok, eq)
  boot <- replicate(500, moments(A, B, sample(ok, replace = TRUE), eq), simplify = "array")
  do.call(rbind, lapply(rownames(est), function(q) data.frame(
    split = s, weighting = if (eq) "lemmas" else "tokens", homes = length(ok), quantity = q,
    band = colnames(est), estimate = est[q, ],
    lo = apply(boot[q, , ], 1, quantile, 0.05), hi = apply(boot[q, , ], 1, quantile, 0.95))))
}))))
rownames(res) <- NULL
# The stable share of the spread on the log scale, for a gamma multiplier: var(log G) =
# trigamma(1 / vG).
lv <- function(v) ifelse(v > 0, trigamma(1 / v), 0)
res$sd_log <- sqrt(lv(res$estimate))
print(res, digits = 3)
write.csv(res, out, row.names = FALSE)

suppressMessages(library(ggplot2))
d <- res[res$quantity != "vTot" & res$weighting == "lemmas", ]
d$quantity <- factor(ifelse(d$quantity == "vG", "stable home rate", "bursts within a half"),
                     c("stable home rate", "bursts within a half"))
d$split <- factor(d$split, c("odd_even", "early_late"),
                  c("odd vs even months", "early vs late months"))
d$band <- factor(d$band, levels(band))
g <- ggplot(d, aes(band, estimate, colour = quantity)) +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.4)) +
  scale_colour_manual(values = c("stable home rate" = "#1B9E77", "bursts within a half" = "#D95F02"),
                      name = NULL) +
  facet_wrap(~split) +
  labs(x = "lemma frequency in adult speech (pooled over homes)",
       y = "variance of the rate multiplier (0 = shared distribution)",
       caption = paste("BabyView homes, adult speech by month; lemmas weighted equally; 90% intervals by resampling homes.\n",
                       "Drafted with Claude Opus 5.5; not yet reviewed by a human.")) +
  theme_bw(base_size = 11) + theme(legend.position = "top", panel.grid.minor = element_blank())
ggsave(fig, g, width = 9, height = 4.5, dpi = 150)
