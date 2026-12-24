# Do the fit's own simulations look like the children's counts, and how bursty must the
# simulated speech be to match them? (docs/DECISIONS.md, 2026-12-24)
#
# Off-form (child, lemma) counts in the fit's window, by frequency band among off-form
# lemmas: pairs with any token, tokens, share of pairs said once, and, for pairs said
# exactly twice, the share with both tokens in one month. Real data against
# simulate_rates() at the tb25_s1 medians, and with bursts (par$burst, par$burst_false),
# frequency exponent b and log rate r0 over a small grid. Every lemma is learnable in all
# of them. Needs the git-ignored export and fit; writes aggregates only:
#   results/burst_size.csv (all settings), and prints the best ones.
# Run from the project root: Rscript scripts/41_burst_size.R     (about 20 s on 6 cores)
for (f in c("lexicon.R", "simulate.R", "model_data.R", "babyview_data.R", "recover.R",
            "fit_lemma.R", "predictors.R")) source(file.path("R", f))
Sys.setenv(LEMMA_MERGES = "data-raw/lemma_merges.csv")
SEEDS <- 1:6
BANDS <- c(0, 500, 1000, 2000, 3500, Inf)
LAB <- c("0-500", "500-1000", "1000-2000", "2000-3500", "3500+")

lexm <- merge_lexicon(prep_lexicon(read.csv("data/lexicon.csv"), read.csv("data/on_form_delta.csv")),
                      read_merges())
off <- lexm[!lexm$on_form, ]
band_of <- function(lemma) cut(rank(-off$p, ties.method = "first"), BANDS, LAB)[match(lemma, off$lemma)]
kids <- readLines("data/babyview_v6/kids_single.txt")
design <- lapply(load_design_rates("data/babyview_v6"), function(d) d[d$child_id %in% kids, ])
prior <- c(rho0_mean = 0, rho0_sd = 1, rho1_mean = 0, rho1_sd = 1)   # unused by this model

#' The statistics, from tidy tables (`d`: months, cdi, child_counts, adult_counts).
stats_of <- function(d) {
  st <- make_lemma_data(make_stan_data(lexm, d$months, d$cdi, d$child_counts, d$adult_counts, prior,
                                       other_months = design$other, min_age = 17, null_max_age = 11),
                        fade = 1L)
  b <- cut(rank(st$rar_off, ties.method = "first"), BANDS, LAB)[st$p_lem]
  cc <- d$child_counts[d$child_counts$age_month >= 17 & d$child_counts$lemma %in% off$lemma, ]
  tw <- aggregate(cbind(n, months = 1) ~ child_id + lemma, cc, sum)
  tw <- tw[tw$n == 2, ]
  c(pairs = table(b), tokens = tapply(st$p_K, b, sum), said_once = tapply(st$p_K == 1, b, mean),
    twice_same_month = tapply(tw$months == 1, band_of(tw$lemma), mean))
}

bv <- subset_children(load_babyview("data/babyview_v6", lexm,
                                    read.csv("data/childes_form_stem.csv", na.strings = NULL),
                                    read.csv("data-raw/cdi_item_overrides.csv", na.strings = NULL),
                                    child_n = c("n_s50", "n_s80"), merges = read_merges()), kids)
real <- stats_of(bv)

par0 <- sim_params_from_fit(readRDS("fits/lemma_tb25_s1/real_summary.rds"))
grid <- rbind(data.frame(b = par0$b, r0 = par0$r0, burst = 1, burst_false = 1),      # the fit itself
              expand.grid(b = c(0.65, 0.5), r0 = par0$r0 + c(0.4, 0.7), burst = c(2, 2.5),
                          burst_false = c(1.2, 1.5)))
jobs <- expand.grid(i = seq_len(nrow(grid)), seed = SEEDS)
sims <- do.call(rbind, parallel::mclapply(seq_len(nrow(jobs)), function(j) {
  par <- par0; par[names(grid)] <- grid[jobs$i[j], ]
  stats_of(simulate_rates(design, lexm, par, seed = jobs$seed[j], null_max_age = 11))
}, mc.cores = 6))
m <- t(sapply(seq_len(nrow(grid)), function(i) colMeans(sims[jobs$i == i, , drop = FALSE])))
grid$rms_log_ratio <- apply(m, 1, function(x) sqrt(mean(log(x / real)^2)))
print(cbind(setting = seq_len(nrow(grid)), round(grid, 2))[order(grid$rms_log_ratio), ], row.names = FALSE)
best <- which.min(grid$rms_log_ratio)
print(round(cbind(real = real, fit = m[1, ], best = m[best, ], best_over_real = m[best, ] / real), 2))
long <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) data.frame(
  signif(grid[i, ], 3), statistic = sub("\\..*", "", names(real)), band = sub("^[^.]*\\.", "", names(real)),
  real = signif(real, 3), simulated = signif(m[i, ], 3), row.names = NULL)))
write.csv(long, "results/burst_size.csv", row.names = FALSE)
