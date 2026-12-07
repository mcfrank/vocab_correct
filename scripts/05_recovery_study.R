# Recovery study: stress scenarios x seeds, fitted by optimisation.
#
# For each scenario and seed, simulates BabyView-design data, fits the model, and
# records the ratio of fitted to true off-form vocabulary at a range of CDI scores.
# Output: results/recovery_study.csv (one row per scenario, seed and score) and
#         results/recovery_summary.csv (median and range of the ratio over seeds).
#
# Run from the project root: Rscript scripts/05_recovery_study.R [n_seeds] [cores]

suppressPackageStartupMessages(library(cmdstanr))
source("R/lexicon.R"); source("R/simulate.R"); source("R/model_data.R"); source("R/recover.R")

args <- commandArgs(trailingOnly = TRUE)
n_seeds <- if (length(args) >= 1) as.integer(args[1]) else 10L
cores <- if (length(args) >= 2) as.integer(args[2]) else 10L

design <- load_design(Sys.getenv("BABYVIEW_EXPORT",
                                 "~/Projects/tolerance-principle/data/babyview"))
lexm <- prep_lexicon(read.csv("data/lexicon.csv"), read.csv("data/on_form_delta.csv"))
mod <- cmdstan_model("stan/vocab_changepoint.stan")

base <- sim_params()
modify <- function(...) utils::modifyList(base, list(...))
# Each scenario: true parameters, and the error in the leak share handed to the model.
scenarios <- list(
  baseline         = list(par = base, rho_shift = 0),
  leak_prior_high  = list(par = base, rho_shift = 0.5),    # pilot says 29%, truth 20%
  leak_prior_low   = list(par = base, rho_shift = -0.5),   # pilot says 13%
  small_correction = list(par = modify(a_off = base$a_off + 1.5), rho_shift = 0),
  large_correction = list(par = modify(a_off = base$a_off - 1), rho_shift = 0),
  noisy_cdi        = list(par = modify(e0 = 0.03, e1 = 0.15), rho_shift = 0),
  heavy_invention  = list(par = modify(nu0 = qlogis(0.20)), rho_shift = 0),
  heavy_leak       = list(par = modify(rho0 = qlogis(0.35)), rho_shift = 0)
)

jobs <- expand.grid(scenario = names(scenarios), seed = seq_len(n_seeds),
                    stringsAsFactors = FALSE)
res <- parallel::mclapply(seq_len(nrow(jobs)), function(r) {
  sc <- scenarios[[jobs$scenario[r]]]
  out <- tryCatch(
    run_recovery(mod, design, lexm, sc$par, seed = jobs$seed[r], rho_shift = sc$rho_shift),
    error = function(e) NULL)
  if (is.null(out)) return(NULL)
  cbind(scenario = jobs$scenario[r], seed = jobs$seed[r], out$table)
}, mc.cores = cores)
res <- do.call(rbind, res)

dir.create("results", showWarnings = FALSE)
write.csv(res, "results/recovery_study.csv", row.names = FALSE)
summ <- do.call(rbind, lapply(split(res, list(res$scenario, res$on_form_score)), function(d) {
  data.frame(scenario = d$scenario[1], on_form_score = d$on_form_score[1], n = nrow(d),
             off_true = round(median(d$off_true)),
             ratio_median = round(median(d$ratio), 2),
             ratio_min = min(d$ratio), ratio_max = max(d$ratio))
}))
summ <- summ[order(match(summ$scenario, names(scenarios)), summ$on_form_score), ]
write.csv(summ, "results/recovery_summary.csv", row.names = FALSE)
print(summ[summ$on_form_score %in% c(100, 300, 500, 600), ], row.names = FALSE)
