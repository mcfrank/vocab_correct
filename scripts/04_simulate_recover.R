# Parameter recovery at BabyView's design.
#
# Simulates paired CDI + transcript data for the BabyView children (their real
# administration ages and monthly token counts, simulated everything else), fits
# stan/vocab_changepoint.stan by optimisation, and compares the fitted off-form curve
# with the truth, under several versions of the truth.
#
# Needs the aggregate BabyView export (child_totals.csv, cdi_admins.csv,
# child_summary.csv); point BABYVIEW_EXPORT at it.
# Run from the project root: Rscript scripts/04_simulate_recover.R [seed]

suppressPackageStartupMessages(library(cmdstanr))
source("R/lexicon.R"); source("R/simulate.R"); source("R/model_data.R"); source("R/recover.R")

args <- commandArgs(trailingOnly = TRUE)
seed <- if (length(args) >= 1) as.integer(args[1]) else 1L
design <- load_design(Sys.getenv("BABYVIEW_EXPORT",
                                 "~/Projects/tolerance-principle/data/babyview"))
lexm <- prep_lexicon(read.csv("data/lexicon.csv"), read.csv("data/on_form_delta.csv"))
mod <- cmdstan_model("stan/vocab_changepoint.stan")

modify <- function(...) utils::modifyList(sim_params(), list(...))
scenarios <- list(
  matched = modify(asr_exp = 1, tau_off = 0),   # truth is the fitted model
  word_resid = modify(asr_exp = 1),             # + word-level off-form residuals
  baseline = sim_params()                       # + invented tokens favour rarer words
)
out <- list()
for (nm in names(scenarios)) {
  cat("\n==", nm, "==\n")
  out[[nm]] <- run_recovery(mod, design, lexm, scenarios[[nm]], seed = seed)
  print(out[[nm]]$pars, row.names = FALSE)
  print(out[[nm]]$table, row.names = FALSE)
}
dir.create("fits", showWarnings = FALSE)
saveRDS(out, sprintf("fits/recover_seed%d.rds", seed))
