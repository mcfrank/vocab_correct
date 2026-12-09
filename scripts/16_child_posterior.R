# Per-child probabilities that each lemma is known, averaged over posterior draws.
# Run where the sampler CSVs are (Sherlock, in a job): it reads <tag>_csv/ next to the
# summary. A few CPU-minutes for a test-bed fit, longer for the whole lexicon.
#
#   Rscript scripts/16_child_posterior.R <tag>_summary.rds [n_draws = 100]
#
# The data are rebuilt as scripts/10_fit_lemma.R built them (LEMMA_DATA: the export
# directory; default data/babyview for a simulated fit, data/babyview_v3 for a real one).
# Output: <tag>_children.rds next to the summary: `tables`, one data frame per child
# (see child_lemma_table() in R/child_panels.R; simulated fits also get the true
# `known`), with `run`, `tag`, `n_draws`. Plot with scripts/15_child_panels.R.

for (f in c("lexicon.R", "simulate.R", "model_data.R", "babyview_data.R", "recover.R",
            "fit_lemma.R", "counts.R", "child_panels.R")) {
  source(file.path("R", f))
}
args <- commandArgs(trailingOnly = TRUE)
n_draws <- if (length(args) >= 2) as.integer(args[2]) else 100L
res <- readRDS(args[1])
sim <- !is.null(res$truth)
dat <- lemma_data_of(res, Sys.getenv("LEMMA_DATA", if (sim) "data/babyview" else "data/babyview_v3"))

files <- sort(list.files(sub("_summary\\.rds$", "_csv", args[1]), "\\.csv$", full.names = TRUE))
if (nzchar(res$reused_chains)) files <- files[as.integer(strsplit(res$reused_chains, ",")[[1]])]
vars <- c("xi", "kappa", "u", "v", "a_off", "beta_off", "h_raw", "c_raw", "z_off",
          "psi_raw_on", "psi_raw_off", "tau_off", "s_off", "sigma_psi", "f0", "f1", "r0",
          "r1", "b", "alpha_f", "alpha_r", "e0", "e1")
draws <- posterior::as_draws_matrix(
  cmdstanr::read_cmdstan_csv(files, variables = vars, sampler_diagnostics = "")$post_warmup_draws)
draws <- draws[round(seq(1, nrow(draws), length.out = min(n_draws, nrow(draws)))), ]
cat(length(files), "chains;", nrow(draws), "draws used\n")

tables <- child_posterior(dat$st, draws)
if (sim) {
  for (i in seq_along(tables)) tables[[i]]$known <- dat$known(i, attr(tables[[i]], "age"))
}
for (i in seq_along(tables)) tables[[i]]$lemma <- dat$lemmas
out <- sub("_summary\\.rds$", "_children.rds", args[1])
saveRDS(list(tables = tables, run = basename(dirname(normalizePath(args[1]))), tag = res$tag,
             n_draws = nrow(draws), simulated = sim), out)
for (i in seq_along(tables)) {
  d <- tables[[i]]
  cat(sprintf("child %2d: %g months, %6d tokens, expected known %3.0f on-form + %4.0f off-form%s\n",
              i, attr(d, "age"), sum(d$K), sum(d$post[d$on_form]), sum(d$post[!d$on_form]),
              if (sim) sprintf(" (truth %d + %d)", sum(d$known[d$on_form]), sum(d$known[!d$on_form])) else ""))
}
cat("wrote", out, "\n")
