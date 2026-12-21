# Which spread of the false tokens do the infant months support on their own?
#
# The fits have two modes that differ in the false tokens' gamma shape alpha_f (about 0.37 in
# the better one, 0.6 to 1.5 in the poorer; docs/DECISIONS.md, 2026-12-18). In the infant
# months (to 11 months) every child-labelled token is false, so those counts speak to
# alpha_f without any of the model's knowledge side. This fits the model's infant term alone:
#   count of lemma w for child i ~ negative binomial, shape alpha_f,
#   mean = (other speakers' tokens) x (adult probability of w) x exp(child + group + lemma),
# group = on/off form by word class, lemma effects normal (the model's psi). The child term
# stands for the model's f0 + f1 x age + u, which one infant count per child cannot separate.
#
#   LEMMA_OUT=fits/lemma_tb25_s1 LEMMA_DRY=1 <the fit's settings> Rscript scripts/10_fit_lemma.R real
#   Rscript scripts/39_infant_false_tokens.R [data rds]
# Output: results/infant_false_tokens.csv.

suppressPackageStartupMessages(library(glmmTMB))
args <- commandArgs(trailingOnly = TRUE)
st <- readRDS(if (length(args)) args[1] else "fits/lemma_tb25_s1/real_data.rds")

kids <- which(st$N0 > 0)
cell <- function(K, pA, cls, form) data.frame(
  k = as.vector(t(K[kids, ])), child = factor(rep(kids, each = ncol(K))),
  lemma = factor(paste(form, rep(seq_len(ncol(K)), length(kids)))),
  group = factor(paste(form, rep(cls, length(kids)))),
  expo = rep(st$N0[kids], each = ncol(K)) * as.vector(t(pA[kids, ])) + 1e-12)
d <- rbind(cell(st$K0_on, st$pA_on, st$cls_on, "on"), cell(st$K0_off, st$pA_off, st$cls_off, "off"))
cat("children with infant months:", length(kids), " cells:", nrow(d), " tokens:", sum(d$k),
    " cells with a token:", sum(d$k > 0), " with 2 or more:", sum(d$k > 1),
    " lemmas with a token:", length(unique(d$lemma[d$k > 0])), "\n")

fit_at <- function(alpha = NULL) {
  f <- k ~ 0 + child + group + (1 | lemma) + offset(log(expo))
  if (is.null(alpha)) return(glmmTMB(f, d, family = nbinom2))
  glmmTMB(f, d, family = nbinom2, start = list(betadisp = log(alpha)),
          map = list(betadisp = factor(NA)))
}
free <- fit_at()
ci <- confint(free, parm = "sigma")            # the shape, by the Wald interval of its log
pois <- glmmTMB(k ~ 0 + child + group + (1 | lemma) + offset(log(expo)), d, family = poisson)
grid <- c(0.2, 0.37, 0.6, 1, 1.5, 3)
res <- rbind(
  data.frame(alpha_f = sigma(free), lo = ci[1, 1], hi = ci[1, 2], loglik = as.numeric(logLik(free)),
             sd_lemma = attr(VarCorr(free)$cond$lemma, "stddev"), what = "estimated"),
  do.call(rbind, lapply(grid, function(a) {
    f <- fit_at(a)
    data.frame(alpha_f = a, lo = NA, hi = NA, loglik = as.numeric(logLik(f)),
               sd_lemma = attr(VarCorr(f)$cond$lemma, "stddev"), what = "fixed")
  })),
  data.frame(alpha_f = Inf, lo = NA, hi = NA, loglik = as.numeric(logLik(pois)),
             sd_lemma = attr(VarCorr(pois)$cond$lemma, "stddev"), what = "Poisson"))
res$loglik_from_best <- res$loglik - res$loglik[1]
res$n_children <- length(kids); res$n_tokens <- sum(d$k)
print(res, digits = 4, row.names = FALSE)
write.csv(res, "results/infant_false_tokens.csv", row.names = FALSE)
