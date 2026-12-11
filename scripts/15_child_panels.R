# Four stacked panels for one child (see plot_child_panels() in R/child_panels.R):
# adult shares, CDI answers, child-labelled tokens, and the model's probability that
# each lemma is known, all with lemmas in the same order.
#
#   Rscript scripts/15_child_panels.R <tag>_children.rds <child | all>
#   Rscript scripts/15_child_panels.R <tag>_summary.rds  <child | all>
#
# <child> is the child's position among the children of the fit.
# With a children file (from scripts/16_child_posterior.R, which needs the sampler's
# draws) the probabilities are posterior means. With a fit summary they are plug-in
# values at the posterior medians, computed here; those undercount (see lemma_point())
# and the figure says so. For the plug-in the data are rebuilt from LEMMA_DATA as in
# scripts/16_child_posterior.R.
# Output: figs/children/<run>_<tag>_child<NN>.png (git-ignored: real children's figures
# stay out of this public repository).

suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
for (f in c("lexicon.R", "simulate.R", "model_data.R", "babyview_data.R", "recover.R",
            "fit_lemma.R", "predictors.R", "counts.R", "child_panels.R")) {
  source(file.path("R", f))
}
args <- commandArgs(trailingOnly = TRUE)
x <- readRDS(args[1])
if (!is.null(x$tables)) {
  tables <- x$tables; run <- x$run; tag <- x$tag; sim <- x$simulated
  how <- sprintf("posterior mean of %d draws", x$n_draws)
} else {
  sim <- !is.null(x$truth)
  dat <- lemma_data_of(x, Sys.getenv("LEMMA_DATA", if (sim) "data/babyview" else "data/babyview_v3"))
  p <- lemma_point(x)
  tables <- lapply(seq_len(dat$st$I), function(i) {
    d <- child_lemma_table(dat$st, p, i)
    if (sim) d$known <- dat$known(i, attr(d, "age"))
    d$lemma <- dat$lemmas
    d
  })
  run <- basename(dirname(normalizePath(args[1]))); tag <- x$tag
  how <- "plug-in at posterior medians: undercounts"
}
kids <- if (args[2] == "all") seq_along(tables) else as.integer(args[2])
dir.create("figs/children", recursive = TRUE, showWarnings = FALSE)
for (i in kids) {
  title <- sprintf("%s child %d of %d (%s %s; %s)", if (sim) "Simulated" else "BabyView",
                   i, length(tables), run, tag, how)
  out <- sprintf("figs/children/%s_%s_child%02d.png", run, tag, i)
  ggsave(out, plot_child_panels(tables[[i]], title), width = 11, height = 9.5, dpi = 200,
         bg = "white")
  cat("wrote", out, "\n")
}
