# How different are the homes' word distributions? Adult speech (FEM/MAL) per home, pooled
# over the recording window, against one shared distribution.
#
# Under a shared distribution, home h hears lemma w about lam = N_h * p_w times, where N_h
# is the home's adult lexicon tokens and p_w the lemma's share of all other homes' adult
# tokens (leave one home out). Counts are then about Poisson(lam), so a lemma is missing
# from the home with probability exp(-lam). Two one-parameter departures, fitted within
# each frequency band:
#   gamma   each home has its own rate, lam * Gamma(k, k): negative binomial counts. Small k
#           = homes differ a lot (or the word comes in bursts; pooled counts cannot tell)
#   absent  a fraction a of homes never say the word, the rest say it at lam / (1 - a):
#           zero-inflated Poisson. a is an upper bound on "not in the home", since bursts
#           also make zeros
# and, model-free, the observed share of zero cells against exp(-lam) in bins of lam: under
# the "absent" story the zero share levels off at a for large lam instead of going to 0.
#
# Only aggregates over homes are written (no child ids, no per-home word lists).
#
#   Rscript scripts/29_home_divergence.R [export dir] [out csv] [figure]

args <- commandArgs(trailingOnly = TRUE)
dir <- if (length(args) >= 1) args[1] else "data/babyview_v6"
out <- if (length(args) >= 2) args[2] else "results/home_divergence.csv"
fig <- if (length(args) >= 3) args[3] else "figs/home_divergence.png"

o <- read.csv(file.path(dir, "other_lemma_counts.csv"))
M <- unclass(xtabs(n_adult ~ child_id + lemma, data = o))
M <- M[, colSums(M) > 0]
N <- rowSums(M); tot <- colSums(M)
P <- sweep(-M, 2, tot, "+") / (sum(N) - N)          # leave-one-home-out shares
lam <- N * P

pm <- tot / sum(N) * 1e6                             # pooled rate per million adult tokens
band <- cut(pm, c(0, 1, 10, 100, Inf), right = FALSE,
            labels = c("<1 per M", "1-10 per M", "10-100 per M", "100+ per M"))
B <- matrix(as.character(band), nrow(M), ncol(M), byrow = TRUE)

cells <- data.frame(y = as.vector(M), lam = as.vector(lam), band = as.vector(B))
cells <- cells[cells$lam > 0, ]

fit_band <- function(d) {
  nb <- function(lk) -sum(dnbinom(d$y, size = exp(lk), mu = d$lam, log = TRUE))
  zi <- function(la) {
    a <- plogis(la); mu <- d$lam / (1 - a)
    -sum(ifelse(d$y == 0, log(a + (1 - a) * exp(-mu)), log(1 - a) + dpois(d$y, mu, log = TRUE)))
  }
  g <- optimize(nb, c(-8, 8)); z <- optimize(zi, c(-10, 5))
  data.frame(lemmas = NA, cells = nrow(d), k = exp(g$minimum), a = plogis(z$minimum),
             ll_poisson = sum(dpois(d$y, d$lam, log = TRUE)),
             ll_gamma = -g$objective, ll_absent = -z$objective)
}
fits <- do.call(rbind, lapply(levels(band), function(b) {
  f <- fit_band(cells[cells$band == b, ]); f$lemmas <- sum(band == b); cbind(band = b, f)
}))

lam_bins <- c(0.5, 2, 5, 10, 20, 50, 200, Inf)
cells$lb <- cut(cells$lam, lam_bins, right = FALSE)
z <- aggregate(cbind(zero = y == 0, expected = exp(-lam), n = 1) ~ band + lb,
               data = cells[!is.na(cells$lb), ], FUN = sum)
z$zero <- z$zero / z$n; z$expected <- z$expected / z$n
z$lam_mid <- sqrt(head(lam_bins, -1) * c(head(lam_bins[-1], -1)[-7], 500))[as.integer(z$lb)]

# Implied zero share under each fitted departure, in the same bins.
cells$p0_gamma <- (1 + cells$lam / fits$k[match(cells$band, fits$band)])^-fits$k[match(cells$band, fits$band)]
ab <- fits$a[match(cells$band, fits$band)]
cells$p0_absent <- ab + (1 - ab) * exp(-cells$lam / (1 - ab))
zf <- aggregate(cbind(p0_gamma, p0_absent) ~ band + lb, data = cells[!is.na(cells$lb), ], FUN = mean)
z <- merge(z, zf)

# Per home: distinct lemmas heard, against the shared expectation.
types <- data.frame(N = N, observed = rowSums(M > 0), expected = rowSums(1 - exp(-lam)))
types$ratio <- types$observed / types$expected
rownames(types) <- NULL

cat("homes", nrow(M), " lemmas", ncol(M), " adult tokens", sum(N), "\n\n")
print(fits, digits = 3, row.names = FALSE)
cat("\nzero share, observed vs shared expectation\n")
print(z[order(z$band, z$lb), c("band", "lb", "n", "zero", "expected", "p0_gamma", "p0_absent")],
      digits = 2, row.names = FALSE)
cat("\nper home distinct lemmas, observed / expected:\n")
print(summary(types$ratio)); cat("cor(log N, ratio):", round(cor(log(types$N), types$ratio), 2), "\n")

write.csv(rbind(cbind(table = "fit", fits[c("band", "lemmas", "cells", "k", "a", "ll_poisson",
                                            "ll_gamma", "ll_absent")],
                      lb = NA, n = NA, zero = NA, expected = NA, p0_gamma = NA, p0_absent = NA),
                cbind(table = "zeros", band = z$band, lemmas = NA, cells = NA, k = NA, a = NA,
                      ll_poisson = NA, ll_gamma = NA, ll_absent = NA,
                      z[c("lb", "n", "zero", "expected", "p0_gamma", "p0_absent")])),
          out, row.names = FALSE)

suppressMessages(library(ggplot2))
zl <- rbind(data.frame(z[c("band", "lam_mid")], what = "observed", p = z$zero),
            data.frame(z[c("band", "lam_mid")], what = "shared (Poisson)", p = z$expected),
            data.frame(z[c("band", "lam_mid")], what = "home rates vary (gamma)", p = z$p0_gamma),
            data.frame(z[c("band", "lam_mid")], what = "absent in some homes", p = z$p0_absent))
zl$band <- factor(zl$band, levels(band))
cols <- c("observed" = "black", "shared (Poisson)" = "grey60",
          "home rates vary (gamma)" = "#1B9E77", "absent in some homes" = "#D95F02")
g <- ggplot(zl, aes(lam_mid, p, colour = what)) +
  geom_line(aes(group = what)) +
  geom_point(data = zl[zl$what == "observed", ], size = 2) +
  scale_x_log10() + scale_colour_manual(values = cols, name = NULL) +
  facet_wrap(~band, nrow = 1) +
  labs(x = "expected adult tokens of the lemma in this home, if all homes shared one distribution",
       y = "share of home x lemma cells with no adult token",
       caption = paste0(nrow(M), " BabyView homes, adult speech pooled over the recording window. ",
                        "Drafted with Claude Opus 5.5; not yet reviewed by a human.")) +
  theme_bw(base_size = 11) + theme(legend.position = "top", panel.grid.minor = element_blank())
ggsave(fig, g, width = 11, height = 4, dpi = 150)
