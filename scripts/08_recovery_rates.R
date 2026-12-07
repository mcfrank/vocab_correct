# Recovery study for the rate-based model (stan/vocab_rates.stan), by optimisation.
#
# Simulates BabyView-design data under the rate-based process (false and real tokens per
# adult token set near what the export shows), fits, and compares fitted with true
# off-form vocabulary: over the whole lexicon and over the 1,000 most frequent off-form
# lemmas. Output: results/recovery_rates.csv
# Run from the project root: Rscript scripts/08_recovery_rates.R [n_seeds] [cores]

suppressPackageStartupMessages(library(cmdstanr))
for (f in c("lexicon.R", "simulate.R", "model_data.R", "babyview_data.R", "recover.R")) {
  source(file.path("R", f))
}
args <- commandArgs(trailingOnly = TRUE)
n_seeds <- if (length(args) >= 1) as.integer(args[1]) else 8L
cores <- if (length(args) >= 2) as.integer(args[2]) else 8L

lexm <- prep_lexicon(read.csv("data/lexicon.csv"), read.csv("data/on_form_delta.csv"))
design <- load_design_rates("data/babyview")
mod <- cmdstan_model("stan/vocab_rates.stan")
res <- parallel::mclapply(seq_len(n_seeds), function(seed) {
  out <- tryCatch(run_recovery_rates(mod, design, lexm, sim_params_rates(), seed = seed),
                  error = function(e) NULL)
  if (is.null(out)) NULL else cbind(seed = seed, out$table)
}, mc.cores = cores)
res <- do.call(rbind, res)
dir.create("results", showWarnings = FALSE)
write.csv(res, "results/recovery_rates.csv", row.names = FALSE)
summ <- do.call(rbind, lapply(split(res, res$on_form_score), function(d) data.frame(
  on_form_score = d$on_form_score[1], n = nrow(d), off_true = round(median(d$off_true)),
  ratio = round(median(d$ratio), 2), ratio_min = min(d$ratio), ratio_max = max(d$ratio),
  top_true = round(median(d$top_true)), top_ratio = round(median(d$top_ratio), 2),
  top_min = min(d$top_ratio), top_max = max(d$top_ratio))))
print(summ, row.names = FALSE)
