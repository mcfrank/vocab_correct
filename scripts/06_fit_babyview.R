# First fit to the real paired data (BabyView), by optimisation.
#
# EXPLORATORY. Point estimates only; no intervals, no MCMC.
# Needs data/babyview/ (the aggregate export plus cdi_items.csv); see README.
# Output: fits/babyview_fit.rds (estimates, Stan data, lexicon with bins)
# Run from the project root: Rscript scripts/06_fit_babyview.R

suppressPackageStartupMessages(library(cmdstanr))
for (f in c("lexicon.R", "simulate.R", "model_data.R", "babyview_data.R")) source(file.path("R", f))

lexm <- prep_lexicon(read.csv("data/lexicon.csv"), read.csv("data/on_form_delta.csv"))
bv <- load_babyview("data/babyview", lexm,
                    read.csv("data/childes_form_stem.csv", na.strings = NULL),
                    read.csv("data-raw/cdi_item_overrides.csv", na.strings = NULL))

# Pilot 2 puts the false share of child-labelled tokens far above the first guess and
# does not separate leak from invention, so the prior on the leak share is wide.
rho_prior <- c(rho0_mean = 0, rho0_sd = 1, rho1_mean = -0.5, rho1_sd = 0.5)
sd <- make_stan_data(lexm, bv$months, bv$cdi, bv$child_counts, bv$adult_counts, rho_prior)
st <- sd$stan
cat(sprintf("children %d; child-labelled lexicon tokens used %d; detected off-form pairs %d of %d\n",
            st$I, sum(st$M), st$N1, st$I * sum(st$n_bin)))

mod <- cmdstan_model("stan/vocab_changepoint.stan")
init <- function() list(
  xi = rep(-3, st$I), kappa = rep(11, st$I), a_off = rep(3, st$C), beta_off = 0.5,
  s_off = 1, c_prod_raw = rep(0, st$C - 1), b_prod = 1, alpha = 1, log_phi = 0,
  rho0 = 0, rho1 = -0.5, nu0 = -1, nu1 = 0, eta = 1, e0 = 0.02, e1 = 0.05)
fit <- mod$optimize(data = st, init = init, seed = 1, iter = 10000, algorithm = "lbfgs",
                    refresh = 0)
est <- fit$mle()
scal <- c("beta_off", "s_off", "b_prod", "alpha", "phi", "rho0", "rho1", "nu0", "nu1", "eta",
          "e0", "e1", sprintf("a_off[%d]", 1:4), sprintf("c_prod[%d]", 1:4))
print(round(est[scal], 3))
dir.create("fits", showWarnings = FALSE)
saveRDS(list(est = est, stan = st, info = sd$info, admins = bv$admins, lp = fit$lp()),
        "fits/babyview_fit.rds")
