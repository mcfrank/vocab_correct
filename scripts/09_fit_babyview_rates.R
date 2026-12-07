# Fit the rate-based model (stan/vocab_rates.stan) to the BabyView export, by optimisation.
#
# EXPLORATORY. Point estimates only. Output: fits/babyview_rates.rds
# Run from the project root: Rscript scripts/09_fit_babyview_rates.R

suppressPackageStartupMessages(library(cmdstanr))
for (f in c("lexicon.R", "simulate.R", "model_data.R", "babyview_data.R", "recover.R")) {
  source(file.path("R", f))
}
lexm <- prep_lexicon(read.csv("data/lexicon.csv"), read.csv("data/on_form_delta.csv"))
bv <- load_babyview("data/babyview", lexm,
                    read.csv("data/childes_form_stem.csv", na.strings = NULL),
                    read.csv("data-raw/cdi_item_overrides.csv", na.strings = NULL))
mt <- read.csv("data/babyview/month_totals.csv")
other <- data.frame(child_id = mt$child_id, age_month = mt$age_month, n_tokens = mt$n_other_lexicon)
prior <- c(rho0_mean = 0, rho0_sd = 1, rho1_mean = 0, rho1_sd = 1)   # unused by this model
sd <- make_stan_data(lexm, bv$months, bv$cdi, bv$child_counts, bv$adult_counts, prior,
                     other_months = other)
est <- fit_rates(cmdstan_model("stan/vocab_rates.stan"), sd$stan)
saveRDS(list(est = est, stan = sd$stan, info = sd$info, admins = bv$admins),
        "fits/babyview_rates.rds")
scal <- c("s_off", "f0", "f1", "r0", "r1", "b", "alpha_f", "alpha_r", "e0", "e1",
          sprintf("a_off[%d]", 1:4), sprintf("beta_off[%d]", 1:4), sprintf("h[%d]", 1:8),
          sprintf("cc[%d]", 1:4))
print(round(est[scal], 3))
print(data.frame(on_form_score = SCORES, off_form = round(off_form_table(est, sd$stan))),
      row.names = FALSE)
