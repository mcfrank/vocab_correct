# Model-free check of the scatter in false tokens, from the infant months (11 months and
# under), where every child-labelled token is taken to be false. Prints aggregates only.
#
#   Rscript scripts/14_infant_false_scatter.R [export directory, default data/babyview]
#
# For each child with infant-month recordings and each lemma, the expected count is the
# child's total infant child-labelled tokens times the family's adult probability of the
# lemma: (a) as is; (b) times a per-lemma effect shared by all children (fitted here from
# few children, so (b) understates the scatter). Cells are grouped by expected count and
# compared with a Poisson and with a gamma-Poisson of shape 2: share of zeros, and share
# of counts at least three times the expectation.
args <- commandArgs(trailingOnly = TRUE)
bv_dir <- if (length(args) >= 1) args[1] else "data/babyview"
for (f in c("lexicon.R", "simulate.R", "model_data.R", "babyview_data.R", "recover.R", "fit_lemma.R")) source(file.path("R", f))
lexm <- prep_lexicon(read.csv("data/lexicon.csv"), read.csv("data/on_form_delta.csv"))
bv <- load_babyview(bv_dir, lexm, read.csv("data/childes_form_stem.csv", na.strings = NULL),
                    read.csv("data-raw/cdi_item_overrides.csv", na.strings = NULL))
mt <- read.csv(file.path(bv_dir, "month_totals.csv"))
other <- data.frame(child_id = mt$child_id, age_month = mt$age_month, n_tokens = mt$n_other_lexicon)
prior <- c(rho0_mean = 0, rho0_sd = 1, rho1_mean = 0, rho1_sd = 1)
sd <- make_stan_data(lexm, bv$months, bv$cdi, bv$child_counts, bv$adult_counts, prior, other_months = other)
st <- sd$stan
I <- st$I; Wo <- st$W_off
K <- cbind(st$K0_on, matrix(st$po_K0, I, Wo, byrow = TRUE))
pA <- cbind(st$pA_on, matrix(st$po_pA, I, Wo, byrow = TRUE))
has <- st$N0 > 0
cat("children:", I, " with infant-month recordings:", sum(has), "\n")
K <- K[has, , drop = FALSE]; pA <- pA[has, , drop = FALSE]
E1 <- rowSums(K) * pA / rowSums(pA)                    # (a) the family's adult distribution only
psi <- colSums(K) / colSums(E1)                        # per-lemma effect shared by children
E2 <- E1 * rep(psi, each = nrow(E1)); E2 <- E2 * rowSums(K) / rowSums(E2)   # (b) with lemma effects
mom <- function(E) sum(E^2) / sum((K - E)^2 - E)       # gamma shape by moments: Var = E + E^2 / alpha
cat("gamma shape by moments: (a) adult distribution only", round(mom(E1), 2),
    "; (b) with per-lemma effects", round(mom(E2), 2), "\n")
tab <- function(E, label) {
  b <- cut(E, c(0.5, 1, 2, 5, 20, Inf), right = FALSE)
  out <- do.call(rbind, lapply(levels(b), function(l) {
    s <- which(b == l)
    data.frame(expected = l, cells = length(s), zero_obs = mean(K[s] == 0), zero_pois = mean(exp(-E[s])),
               zero_nb2 = mean((1 + E[s] / 2)^-2), big_obs = mean(K[s] >= 3 * E[s]),
               big_pois = mean(ppois(ceiling(3 * E[s]) - 1, E[s], lower.tail = FALSE)))
  }))
  cat("\n", label, "\n"); print(out, digits = 2, row.names = FALSE)
}
tab(E1, "(a) expected from the family's adult distribution only")
tab(E2, "(b) with per-lemma effects fitted")
