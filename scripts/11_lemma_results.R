# Summarise fits of the word-level model brought back from Sherlock.
#
# Reads fits/lemma/sim*_summary.rds and fits/lemma/real_summary.rds (whichever exist).
# Writes results/recovery_lemma.csv (one row per simulated data set and score) and
# results/lemma_table.csv (the real-data table with 90% intervals).
# Run from the project root:
#   Rscript scripts/11_lemma_results.R [dir] [table file] [recovery file]
#   e.g. Rscript scripts/11_lemma_results.R fits/lemma_v3c results/lemma_table_v3c.csv

args <- commandArgs(trailingOnly = TRUE)
dir <- if (length(args) >= 1) args[1] else "fits/lemma"
table_file <- if (length(args) >= 2) args[2] else "results/lemma_table.csv"
recovery_file <- if (length(args) >= 3) args[3] else "results/recovery_lemma.csv"
q <- function(m, p) apply(m, 2, stats::quantile, probs = p, names = FALSE)

#' Posterior median and 90% interval of the table, one row per score.
table_rows <- function(res) {
  S <- length(res$scores)
  tab <- unclass(res$table)
  off <- tab[, sprintf("off_tab[%d]", 1:S), drop = FALSE]
  top <- tab[, sprintf("top_tab[%d]", 1:S), drop = FALSE]
  data.frame(on_form_lemmas = res$scores,
             off = round(q(off, 0.5)), off_lo = round(q(off, 0.05)), off_hi = round(q(off, 0.95)),
             top = round(q(top, 0.5)), top_lo = round(q(top, 0.05)), top_hi = round(q(top, 0.95)))
}

diag_line <- function(res) {
  sc <- res$scalars
  sprintf("%s: divergences %d, treedepth hits %d, worst rhat %.3f (%s), least ess %d",
          res$tag, sum(res$diagnostics$num_divergent), sum(res$diagnostics$num_max_treedepth),
          max(sc$rhat, na.rm = TRUE), sc$variable[which.max(sc$rhat)],
          round(min(sc$ess_bulk, na.rm = TRUE)))   # a fixed parameter has no rhat
}

sims <- sort(list.files(dir, "^sim[0-9]+_summary\\.rds$", full.names = TRUE))
if (length(sims)) {
  rec <- do.call(rbind, lapply(sims, function(f) {
    res <- readRDS(f)
    cat(diag_line(res), "\n")
    t <- table_rows(res)
    cbind(sim = res$tag, t, off_true = round(res$truth$off_tab),
          top_true = round(res$truth$top_tab))
  }))
  rec$ratio <- round(rec$off / rec$off_true, 2)
  rec$top_ratio <- round(rec$top / rec$top_true, 2)
  rec$covered <- rec$off_true >= rec$off_lo & rec$off_true <= rec$off_hi
  rec$top_covered <- rec$top_true >= rec$top_lo & rec$top_true <= rec$top_hi
  dir.create("results", showWarnings = FALSE)
  write.csv(rec, recovery_file, row.names = FALSE)
  summ <- do.call(rbind, lapply(split(rec, rec$on_form_lemmas), function(d) data.frame(
    on_form_lemmas = d$on_form_lemmas[1], sims = nrow(d),
    off_true = round(median(d$off_true)), ratio = median(d$ratio),
    ratio_min = min(d$ratio), ratio_max = max(d$ratio), covered = sum(d$covered),
    top_true = round(median(d$top_true)), top_ratio = median(d$top_ratio),
    top_min = min(d$top_ratio), top_max = max(d$top_ratio), top_covered = sum(d$top_covered))))
  cat("\nRecovery: fitted / true off-form lemmas (posterior median; 90% interval coverage)\n")
  print(summ, row.names = FALSE)
  cat("\nScalar parameters, posterior medians across simulations (truth in sim_params_rates):\n")
  meds <- sapply(sims, function(f) { s <- readRDS(f)$scalars; setNames(s$median, s$variable) })
  print(round(apply(meds, 1, median), 2))
}

real <- file.path(dir, "real_summary.rds")
if (file.exists(real)) {
  res <- readRDS(real)
  cat("\n", diag_line(res), "\n", sep = "")
  print(as.data.frame(res$scalars[c("variable", "median", "q5", "q95", "rhat", "ess_bulk")]),
        digits = 3, row.names = FALSE)
  t <- table_rows(res)
  write.csv(t, table_file, row.names = FALSE)
  cat("\nReal data: off-form lemmas at each on-form count (median, 90% interval)\n")
  print(t, row.names = FALSE)
}
