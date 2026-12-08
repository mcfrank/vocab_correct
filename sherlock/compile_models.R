# Compile word-level models on Sherlock (in a job) and report their memory layout: the
# models are written for stanc --O1's struct-of-arrays layout (see the header of
# stan/vocab_lemma.stan), and one unsupported operation silently loses it.
#   Rscript sherlock/compile_models.R vocab_lemma vocab_lemma_pois
library(cmdstanr)
for (m in commandArgs(trailingOnly = TRUE)) {
  f <- file.path("stan", paste0(m, ".stan"))
  out <- system2(file.path(cmdstan_path(), "bin", "stanc"),
                 c("--O1", "--debug-mem-patterns", f), stdout = TRUE, stderr = TRUE)
  cat("\n", m, ": declarations reported SoA ", sum(grepl("SoA", out)), ", AoS ",
      sum(grepl("AoS", out)), "\n", sep = "")
  writeLines(grep("AoS", out, value = TRUE))
  invisible(cmdstan_model(f, stanc_options = list("O1")))
  cat(m, "compiled\n")
}
