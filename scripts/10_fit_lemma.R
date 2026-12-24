# Fit the word-level model (stan/vocab_lemma.stan) by MCMC. Meant for Sherlock
# (sherlock/fit_lemma.slurm); it is too heavy for a laptop.
#
#   Rscript scripts/10_fit_lemma.R sim <seed>    simulate BabyView-design data, fit, keep the truth
#   Rscript scripts/10_fit_lemma.R real          fit the BabyView export
#
# Settings come from the environment: LEMMA_OUT (output directory, required),
# LEMMA_CHAINS (4, one core each), LEMMA_WARMUP (1000), LEMMA_SAMPLING (1000),
# LEMMA_ADAPT_DELTA (0.9), LEMMA_TREEDEPTH (10), LEMMA_DATA (the export directory,
# default data/babyview). LEMMA_TRUE_PA=1 (simulated data only) gives the model each child's
# true adult word probabilities instead of the estimates, as a diagnostic.
# Test bed (docs/DECISIONS.md): LEMMA_N_OFF and LEMMA_N_ON keep that many off-form and
# on-form lemmas, so a fit is faster (the table's scores are scaled to the on-form lemmas
# kept); LEMMA_SIM_ALPHA (simulated data only) sets the gamma shape of the
# simulated real tokens (0.6 by default; a large value makes them Poisson, and the
# model's count likelihood is then exact); LEMMA_SIM_ALPHA_F does the same for the
# simulated false tokens (Poisson by default); LEMMA_SIM_INFANT_REAL=0 drops the
# simulated real tokens of the infant months (the model treats those months as all false).
# LEMMA_MODEL picks the Stan file: vocab_lemma (default), vocab_lemma_pois (plain Poisson
# counts), vocab_lemma_exact (Poisson false tokens, gamma spread in real usage, one taste
# parameter per pair) or vocab_lemma_conv (gamma spread in both streams, summed exactly);
# with the last three, LEMMA_FIX_S=1 fixes the off-form spread s_off at 1, and with
# vocab_lemma_conv LEMMA_FIX_F=1 leaves the false tokens Poisson, and LEMMA_THIN_FROM (100)
# is the token count from which a pair's sum over splits is thinned (1000000000: never).
# vocab_lemma_miss is vocab_lemma_conv plus persistent CDI misses; LEMMA_M_PRIOR ("-1.5,1.5")
# is the normal prior (mean, sd) on the logit of a typical parent's miss rate, and for
# simulated data LEMMA_SIM_MISS (0; one rate or four, by class) and LEMMA_SIM_MISS_SD (0.7)
# set the simulated rate and the spread of parents.
# LEMMA_AOA (a file of rated ages of acquisition, e.g. data/kuperman_aoa.csv; vocab_lemma_conv
# and vocab_lemma_miss) adds the log rating as a predictor of off-form difficulty, with
# slope prior LEMMA_G_PRIOR ("3.7,1": mean, sd; the on-form slope is 3.7); LEMMA_TAU_PRIOR
# ("0,1.5") is the prior of the word-to-word spread tau_off ("1.55,0.3" is what the same
# predictors leave unexplained on the form). LEMMA_SIM_G (0) is the simulated slope.
# LEMMA_PREDICTORS (data/difficulty_predictors.csv; vocab_lemma_conv only) adds the predictors
# of off-form difficulty in R/predictors.R, each with a coefficient with a normal(0,
# LEMMA_G_OFF_SD = 3) prior; LEMMA_PRED_COLS picks some of them (comma-separated; default all
# eight). LEMMA_SIM_G_OFF (0; one value or one per predictor) are the simulated coefficients.
# LEMMA_MIN_AGE (17) is the first transcript month of the window and LEMMA_NULL_MAX_AGE (11)
# the last infant month, whose tokens are all taken as false. The graded variant is
# LEMMA_MIN_AGE=0 LEMMA_NULL_MAX_AGE=-1: every month is in the window, a child may know
# a lemma at any age, and nothing is declared false in advance. In a simulation the same
# two values shape the simulated data (one false-token multiplier for the whole window).
# LEMMA_F1_PRIOR ("0.3,0.5") is the prior of f1, the change of the log false-token rate per 6
# months of age; "0,0.02" holds the rate flat across age.
# LEMMA_KIDS (real data): a file with one child id per line; only those children are fitted.
# LEMMA_FADE=1 (vocab_lemma_conv): a CDI miss rate e1 exp(-rho d), d months since the lemma
# was first known (grid points), rho estimated; 0 is a constant miss rate. LEMMA_SIM_E1 and
# LEMMA_SIM_RHO set the simulated values (0.05 and 0).
# LEMMA_MAX_SCORE (real data): CDI administrations with more on-form lemmas ticked than this
# are dropped; each child keeps the transcript months it had (the ceiling test).
# LEMMA_CHILD_N (real data; default "n") names the columns of child_lemma_counts.csv summed
# into the child-labelled counts: "n_s50,n_s80" is the tokens a checker accepted.
# LEMMA_SIM_FROM (simulated data): a fit summary; the simulation's parameters and children
# are that fit's posterior medians (sim_params_from_fit()), set before the LEMMA_SIM_*
# values above, and LEMMA_KIDS then picks the children of the design. LEMMA_SIM_BURST
# ("real,false"): mean tokens per episode (par$burst, par$burst_false). LEMMA_SIM_B,
# LEMMA_SIM_R0: the real tokens' frequency exponent and log rate. LEMMA_SIM_ECHO (0):
# tokens of any lemma, known or not, per adult token after the infant months.
# LEMMA_INIT_FROM: a directory of another fit's sampler CSVs; each chain starts from one of
# its post-warmup draws (chains LEMMA_INIT_CHAINS, default all), for every parameter the
# two fits share. LEMMA_INIT_L ("l0,l1"): where the learnable fraction starts.
# LEMMA_REUSE_CHAINS (for example "1,2") does not sample: it summarises those chains' CSVs
# already in <LEMMA_OUT>/<tag>_csv, for a fit stopped with some chains finished. Give the
# same data settings as the original run.
# LEMMA_DRY=1 builds the data, prints token counts and the simulated table, saves the data
# as <LEMMA_OUT>/<tag>_data.rds and stops (no Stan needed).
# Output: <LEMMA_OUT>/<tag>_summary.rds and the sampler CSVs in <LEMMA_OUT>/<tag>_csv/.

suppressPackageStartupMessages(library(cmdstanr))
for (f in c("lexicon.R", "simulate.R", "model_data.R", "babyview_data.R", "recover.R",
            "fit_lemma.R", "predictors.R")) {
  source(file.path("R", f))
}
args <- commandArgs(trailingOnly = TRUE)
what <- args[1]
child_n <- strsplit(Sys.getenv("LEMMA_CHILD_N", "n"), ",")[[1]]
seed <- if (length(args) >= 2) as.integer(args[2]) else 1L
env <- function(name, default) as.numeric(Sys.getenv(name, default))
out <- Sys.getenv("LEMMA_OUT")
bv_dir <- Sys.getenv("LEMMA_DATA", "data/babyview")
stopifnot(what %in% c("sim", "real"), nzchar(out))
tag <- if (what == "sim") sprintf("sim%02d", seed) else "real"
csv_dir <- file.path(out, paste0(tag, "_csv"))
dir.create(csv_dir, recursive = TRUE, showWarnings = FALSE)

lexm <- prep_lexicon(read.csv("data/lexicon.csv"), read.csv("data/on_form_delta.csv"))
merges <- read_merges()        # LEMMA_MERGES: variants folded into their checklist lemma
if (!is.null(merges)) lexm <- merge_lexicon(lexm, merges)
cat("lemma merges:", if (is.null(merges)) "none" else Sys.getenv("LEMMA_MERGES"), " lemmas:", nrow(lexm),
    " on-form:", sum(lexm$on_form), "\n")
env_n <- function(name) if (nzchar(Sys.getenv(name))) as.integer(Sys.getenv(name)) else NULL
n_off <- env_n("LEMMA_N_OFF")
n_on <- env_n("LEMMA_N_ON")
prior <- c(rho0_mean = 0, rho0_sd = 1, rho1_mean = 0, rho1_sd = 1)   # unused by this model
min_age <- env("LEMMA_MIN_AGE", "17")
null_max_age <- env("LEMMA_NULL_MAX_AGE", "11")
cat("window from month", min_age, " infant months up to", null_max_age, "\n")
ratings <- if (nzchar(Sys.getenv("LEMMA_AOA"))) read.csv(Sys.getenv("LEMMA_AOA")) else NULL
preds <- NULL
if (nzchar(Sys.getenv("LEMMA_PREDICTORS"))) {
  lexm <- add_predictors(lexm, read.csv(Sys.getenv("LEMMA_PREDICTORS")), read.csv("data/lexicon.csv"))
  preds <- strsplit(Sys.getenv("LEMMA_PRED_COLS", paste(PREDICTORS, collapse = ",")), ",")[[1]]
  stopifnot(preds %in% PREDICTORS)
}
g_off_sd <- as.numeric(Sys.getenv("LEMMA_G_OFF_SD", "3"))
fade <- as.integer(Sys.getenv("LEMMA_FADE", "0"))   # vocab_lemma_conv: misses fade with months since onset
learn <- as.integer(Sys.getenv("LEMMA_LEARN", "0"))  # vocab_lemma_conv: learnable fraction of off-form lemmas
l0_prior <- as.numeric(strsplit(Sys.getenv("LEMMA_L0_PRIOR", "3,1.5"), ",")[[1]])
l1_sd <- as.numeric(Sys.getenv("LEMMA_L1_SD", "1"))
if (learn == 1) cat("learnable fraction: l0 prior", l0_prior, " l1 half-normal sd", l1_sd, "\n")
cat("difficulty predictors:", if (is.null(preds)) "none" else preds, " prior sd:", g_off_sd, "\n")
truth <- NULL
if (what == "sim") {
  par <- sim_params_rates()
  design <- load_design_rates(bv_dir)
  if (nzchar(Sys.getenv("LEMMA_SIM_FROM"))) {
    par <- sim_params_from_fit(readRDS(Sys.getenv("LEMMA_SIM_FROM")), par)
    cat("simulating at the medians of", Sys.getenv("LEMMA_SIM_FROM"), "\n")
  }
  if (nzchar(Sys.getenv("LEMMA_KIDS"))) {
    kids <- readLines(Sys.getenv("LEMMA_KIDS"))
    design <- lapply(design, function(d) d[d$child_id %in% kids, ])
    cat("children in the design:", length(unique(design$admins$child_id)), "\n")
  }
  if (nzchar(Sys.getenv("LEMMA_SIM_ECHO"))) par$echo <- as.numeric(Sys.getenv("LEMMA_SIM_ECHO"))
  cat("simulated tokens of lemmas known or not, per adult token:", par$echo, "\n")
  if (!is.null(ratings)) {
    lexm$x_aoa <- aoa_feature(lexm, ratings)
    par$g_aoa <- as.numeric(Sys.getenv("LEMMA_SIM_G", "0"))
    cat("simulated slope of the rating:", par$g_aoa, "\n")
  }
  if (!is.null(preds)) {
    g <- as.numeric(strsplit(Sys.getenv("LEMMA_SIM_G_OFF", "0"), ",")[[1]])
    stopifnot(length(g) %in% c(1, length(preds)))
    par$g_off <- stats::setNames(rep_len(g, length(preds)), preds)
    cat("simulated predictor coefficients:", par$g_off, "\n")
  }
  if (nzchar(Sys.getenv("LEMMA_SIM_ALPHA"))) par$alpha <- as.numeric(Sys.getenv("LEMMA_SIM_ALPHA"))
  if (nzchar(Sys.getenv("LEMMA_SIM_B"))) par$b <- as.numeric(Sys.getenv("LEMMA_SIM_B"))
  if (nzchar(Sys.getenv("LEMMA_SIM_R0"))) par$r0 <- as.numeric(Sys.getenv("LEMMA_SIM_R0"))
  if (nzchar(Sys.getenv("LEMMA_SIM_BURST"))) {
    x <- as.numeric(strsplit(Sys.getenv("LEMMA_SIM_BURST"), ",")[[1]])
    stopifnot(length(x) == 2, x >= 1)
    par$burst <- x[1]; par$burst_false <- x[2]
  }
  cat("simulated real tokens: b", par$b, " r0", par$r0, " tokens per episode: real", par$burst,
      " false", par$burst_false, "\n")
  if (nzchar(Sys.getenv("LEMMA_SIM_ALPHA_F"))) par$alpha_f <- as.numeric(Sys.getenv("LEMMA_SIM_ALPHA_F"))
  if (Sys.getenv("LEMMA_SIM_INFANT_REAL") == "0") par$infant_real <- FALSE
  if (nzchar(Sys.getenv("LEMMA_SIM_MISS"))) {
    par$m_miss <- rep_len(as.numeric(strsplit(Sys.getenv("LEMMA_SIM_MISS"), ",")[[1]]), 4)
    par$sd_m <- as.numeric(Sys.getenv("LEMMA_SIM_MISS_SD", "0.7"))
    cat("simulated persistent miss rate by class:", par$m_miss, " parent sd:", par$sd_m, "\n")
  }
  if (nzchar(Sys.getenv("LEMMA_SIM_E1"))) par$e1 <- as.numeric(Sys.getenv("LEMMA_SIM_E1"))
  if (nzchar(Sys.getenv("LEMMA_SIM_RHO"))) par$rho <- as.numeric(Sys.getenv("LEMMA_SIM_RHO"))
  cat("simulated CDI misses:", par$e1, "at onset, falling by", par$rho, "per month (log)\n")
  if (nzchar(Sys.getenv("LEMMA_SIM_L0"))) par$l0 <- as.numeric(Sys.getenv("LEMMA_SIM_L0"))
  if (nzchar(Sys.getenv("LEMMA_SIM_L1"))) par$l1 <- as.numeric(Sys.getenv("LEMMA_SIM_L1"))
  cat("simulated learnable fraction: plogis(", par$l0, "-", par$l1, "x rarity)\n")
  cat("simulated gamma shapes: real tokens", par$alpha, " false tokens", par$alpha_f, "\n")
  sim <- simulate_rates(design, lexm, par, seed = seed,
                        null_max_age = null_max_age)
  sd <- make_stan_data(lexm, sim$months, sim$cdi, sim$child_counts, sim$adult_counts, prior,
                       other_months = sim$other_months, min_age = min_age,
                       null_max_age = null_max_age)
  st <- make_lemma_data(sd, n_off = n_off, n_on = n_on, ratings = ratings, predictors = preds,
                        g_off_sd = g_off_sd, fade = fade, learn = learn, l0_prior = l0_prior,
                        l1_sd = l1_sd)
  if (Sys.getenv("LEMMA_TRUE_PA") == "1") {
    st <- use_true_pA(st, sd, sim$truth$pA)
    cat("using the true adult word probabilities\n")
  }
  d_true <- sim$truth$delta[!sd$info$lexm$on_form][st$off_keep]
  pi_true <- if (is.finite(par$l0)) stats::plogis(par$l0 - par$l1 * st$rar_off) else 1
  truth <- list(par = par, children = sim$truth$children,
                off_tab = off_at(st$th_score, d_true, par$s_off, pi = pi_true),
                top_tab = off_at(st$th_score, d_true, par$s_off, st$top, pi = pi_true),
                rep_tab = reported_at(st$th_score, st$delta_on, par$m_miss[st$cls_on],
                                      par$e0, par$e1))
} else {
  bv <- load_babyview(bv_dir, lexm,
                      read.csv("data/childes_form_stem.csv", na.strings = NULL),
                      read.csv("data-raw/cdi_item_overrides.csv", na.strings = NULL),
                      child_n = child_n, merges = merges)
  if (nzchar(Sys.getenv("LEMMA_KIDS"))) {
    bv <- subset_children(bv, readLines(Sys.getenv("LEMMA_KIDS")))
    cat("children kept:", length(unique(bv$cdi$child_id)), "\n")
  }
  end_age <- NULL
  if (nzchar(Sys.getenv("LEMMA_MAX_SCORE"))) {   # drop CDIs above this many on-form lemmas, keep their months
    cp <- cap_administrations(bv, lexm, as.numeric(Sys.getenv("LEMMA_MAX_SCORE")))
    bv <- cp$bv; end_age <- cp$end_age
    cat("CDI administrations dropped above", Sys.getenv("LEMMA_MAX_SCORE"), "on-form lemmas:", cp$dropped, "\n")
  }
  mt <- read.csv(file.path(bv_dir, "month_totals.csv"))
  other <- data.frame(child_id = mt$child_id, age_month = mt$age_month,
                      n_tokens = mt$n_other_lexicon)
  sd <- make_stan_data(lexm, bv$months, bv$cdi, bv$child_counts, bv$adult_counts, prior,
                       other_months = other, min_age = min_age, null_max_age = null_max_age, end_age = end_age)
  st <- make_lemma_data(sd, n_off = n_off, n_on = n_on, ratings = ratings, predictors = preds,
                        g_off_sd = g_off_sd, fade = fade, learn = learn, l0_prior = l0_prior,
                        l1_sd = l1_sd)
}
cat("grid months per child: median", stats::median(st$G), " max", st$Gmax,
    " children with infant months:", sum(st$N0 > 0), "\n")
if (Sys.getenv("LEMMA_DRY") == "1") {   # build the data, show what was simulated, stop
  cc <- if (what == "sim") sim$child_counts else bv$child_counts
  cat("child-labelled tokens: infant months", sum(cc$n[cc$age_month <= null_max_age]),
      " from month", min_age, sum(cc$n[cc$age_month >= min_age]),
      " child-lemma pairs from then:", nrow(unique(cc[cc$age_month >= min_age, c("child_id", "lemma")])), "\n")
  pr <- stats::aggregate(n ~ child_id + lemma, cc[cc$age_month >= min_age, ], sum)
  on <- pr$lemma %in% sd$info$lexm$lemma[sd$info$lexm$on_form]
  cat("pairs: on-form", sum(on), " off-form", sum(!on), "\ntokens per pair, quantiles:\n")
  print(round(sapply(list(on_form = pr$n[on], off_form = pr$n[!on]), stats::quantile,
                     c(0.25, 0.5, 0.75, 0.9, 0.99, 1))))
  if (!is.null(truth)) print(round(rbind(score = st$scores, off_true = truth$off_tab)))
  saveRDS(st, file.path(out, paste0(tag, "_data.rds")))   # what Stan would be given
  quit(save = "no")
}

model <- Sys.getenv("LEMMA_MODEL", "vocab_lemma")
stopifnot(model %in% c("vocab_lemma", "vocab_lemma_pois", "vocab_lemma_exact", "vocab_lemma_conv",
                       "vocab_lemma_miss"))
prior_of <- function(name, default) as.numeric(strsplit(Sys.getenv(name, default), ",")[[1]])
st$g_prior <- prior_of("LEMMA_G_PRIOR", "3.7,1")
st$tau_prior <- prior_of("LEMMA_TAU_PRIOR", "0,1.5")
st$f1_prior <- prior_of("LEMMA_F1_PRIOR", "0.3,0.5")
cat("f1 prior:", st$f1_prior, "\n")
cat("rating used:", !is.null(ratings), " g prior:", st$g_prior, " tau prior:", st$tau_prior, "\n")
st$m_prior <- as.numeric(strsplit(Sys.getenv("LEMMA_M_PRIOR", "-1.5,1.5"), ",")[[1]])   # vocab_lemma_miss only
st$fix_s <- as.integer(Sys.getenv("LEMMA_FIX_S", "0"))   # not read by vocab_lemma
st$fix_f <- as.integer(Sys.getenv("LEMMA_FIX_F", "0"))   # read by vocab_lemma_conv only
st$thin_from <- as.integer(Sys.getenv("LEMMA_THIN_FROM", "100"))   # the same
cat("model:", model, " fix_s:", st$fix_s, " fix_f:", st$fix_f, "\n")
reuse <- Sys.getenv("LEMMA_REUSE_CHAINS")
if (nzchar(reuse)) {
  files <- newest_csvs(csv_dir)
  files <- files[as.integer(strsplit(reuse, ",")[[1]])]
  cat("summarising existing chains:", basename(files), sep = "\n  ")
  fit <- as_cmdstan_fit(files)
} else {
  mod <- cmdstan_model(file.path("stan", paste0(model, ".stan")), stanc_options = list("O1"))
  chains <- env("LEMMA_CHAINS", 4)
  init <- lemma_init(st, model)
  init_l <- as.numeric(strsplit(Sys.getenv("LEMMA_INIT_L"), ",")[[1]])
  if (nzchar(Sys.getenv("LEMMA_INIT_FROM")) || length(init_l)) {
    init <- lapply(seq_len(chains), function(k) init())
    if (nzchar(Sys.getenv("LEMMA_INIT_FROM"))) {
      files <- newest_csvs(Sys.getenv("LEMMA_INIT_FROM"))
      if (nzchar(Sys.getenv("LEMMA_INIT_CHAINS"))) {
        files <- files[as.integer(strsplit(Sys.getenv("LEMMA_INIT_CHAINS"), ",")[[1]])]
      }
      has <- read_cmdstan_csv(files[1], variables = "", sampler_diagnostics = "")$metadata$stan_variables
      dr <- unclass(posterior::as_draws_matrix(read_cmdstan_csv(
        files, variables = c("lp__", intersect(names(init[[1]]), has)),
        sampler_diagnostics = "")$post_warmup_draws))
      set.seed(seed)
      pick <- sample(nrow(dr), chains)
      cat("chains start from draws of:", basename(files), sep = "\n  ")
      cat("their log densities:", round(dr[pick, "lp__"]), "\n")
      init <- lapply(seq_len(chains), function(k) init_from_draw(init[[k]], dr[pick[k], ]))
    }
    if (length(init_l)) {
      stopifnot(learn == 1, length(init_l) == 2)
      init <- lapply(init, function(x) {
        x$l0_par[] <- init_l[1]; x$l1_par[] <- init_l[2]; x
      })
      cat("learnable fraction starts at l0", init_l[1], " l1", init_l[2], "\n")
    }
  }
  fit <- sample_lemma(mod, st, csv_dir, seed = seed, init = init,
                      chains = chains,
                      warmup = env("LEMMA_WARMUP", 1000), sampling = env("LEMMA_SAMPLING", 1000),
                      adapt_delta = env("LEMMA_ADAPT_DELTA", 0.9),
                      max_treedepth = env("LEMMA_TREEDEPTH", 10),
                      model = model)
}
res <- c(summarise_lemma(fit), list(
  tag = tag, kids_file = Sys.getenv("LEMMA_KIDS"), max_score = Sys.getenv("LEMMA_MAX_SCORE"), merges_file = Sys.getenv("LEMMA_MERGES"), min_age = min_age, null_max_age = null_max_age, aoa = Sys.getenv("LEMMA_AOA"), predictors_file = Sys.getenv("LEMMA_PREDICTORS"), predictors = preds, g_off_sd = g_off_sd, fade = fade, learn = learn, l0_prior = l0_prior, l1_sd = l1_sd, g_prior = st$g_prior, tau_prior = st$tau_prior, f1_prior = st$f1_prior,
  reused_chains = reuse, child_n = child_n, model = model, fix_s = st$fix_s, fix_f = st$fix_f, thin_from = st$thin_from, truth = truth, true_pA = Sys.getenv("LEMMA_TRUE_PA") == "1", scores = st$scores,
  lemmas = sd$info$lexm[c("lemma", "cls", "on_form", "p")], top = st$top,
  off_keep = st$off_keep, on_keep = st$on_keep,
  dims = st[c("I", "J", "W", "nZ", "nP", "nPn")]))
saveRDS(res, file.path(out, paste0(tag, "_summary.rds")))

cat("\n== ", tag, " ==\n", sep = "")
print(unlist(res$dims))
print(res$diagnostics)
print(as.data.frame(res$scalars[c("variable", "median", "q5", "q95", "rhat", "ess_bulk")]),
      digits = 3, row.names = FALSE)
if (!is.null(preds)) {
  g <- as.data.frame(res$scalars[grepl("^g_off", res$scalars$variable), c("median", "q5", "q95")])
  g <- cbind(predictor = preds, g)
  if (!is.null(truth)) g$truth <- unname(truth$par$g_off)
  print(g, digits = 3, row.names = FALSE)
}
tab <- as.data.frame(res$table_summary[c("variable", "median", "q5", "q95", "rhat")])
if (!is.null(truth)) {
  tab$truth <- round(unlist(truth[unique(sub("\\[.*", "", tab$variable))]))
}
print(tab, digits = 4, row.names = FALSE)
cat("seconds per chain:", if (is.null(res$time)) NA else round(res$time$chains$total), " leapfrog steps:", res$leapfrog, "\n")
