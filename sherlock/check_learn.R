# Exactness of LEMMA_LEARN=0: log density and gradient of the new and the old compiled
# vocab_lemma_conv at the same point, on the same simulated data (bed of tb20/tb23), against the tb23 build; fading off and on.
# Run from ~/vocab-correct-tb24 in a job:  Rscript sherlock/check_learn.R
for (f in c("lexicon.R", "simulate.R", "model_data.R", "babyview_data.R", "recover.R", "fit_lemma.R", "predictors.R"))
  source(file.path("R", f))
library(cmdstanr)
lexm <- prep_lexicon(read.csv("data/lexicon.csv"), read.csv("data/on_form_delta.csv"))
par <- sim_params_rates(); par$alpha_f <- 2
sim <- simulate_rates(load_design_rates("data/babyview"), lexm, par, seed = 1, null_max_age = 11)
sd <- make_stan_data(lexm, sim$months, sim$cdi, sim$child_counts, sim$adult_counts,
                     c(rho0_mean = 0, rho0_sd = 1, rho1_mean = 0, rho1_sd = 1),
                     other_months = sim$other_months, min_age = 17, null_max_age = 11)
st <- make_lemma_data(sd, n_off = 500)
st$fix_s <- 0L; st$fix_f <- 0L; st$thin_from <- 100L
st$g_prior <- c(3.7, 1); st$tau_prior <- c(0, 1.5); st$f1_prior <- c(0.3, 0.5)
set.seed(7); init <- lemma_init(st, "vocab_lemma_conv")()
new <- cmdstan_model(exe_file = "stan/vocab_lemma_conv")
old <- cmdstan_model(exe_file = file.path(Sys.getenv("HOME"), "vocab-correct-tb23/stan/vocab_lemma_conv"))
for (fade in 0:1) {
  st$fade <- fade
  ini <- init; if (fade == 1) { ini$rho_par <- array(0.2, dim = 1); ini$e1 <- 0.15 }
  dn <- new$diagnose(data = st, init = list(ini), seed = 1, error = 1e12)
  do <- old$diagnose(data = st, init = list(ini), seed = 1, error = 1e12)
  cat("fade", fade, " log density new", format(dn$lp(), digits = 12), " old", format(do$lp(), digits = 12), "\n")
  gn <- dn$gradients(); go <- do$gradients()
  cat("  parameters", nrow(gn), nrow(go), " max |gradient difference|",
      max(abs(gn$model - go$model)), " max |gradient|", max(abs(go$model)), "\n")
}
