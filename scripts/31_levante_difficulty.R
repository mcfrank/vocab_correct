# Two checks on the off-form difficulties (2026-12-19; Mike: is the tail's difficulty off?).
#
# 1. Spread: the off-form table recomputed from the fit's mean difficulty line
#    (a_off + beta_off * rarity, posterior medians) with the word-level spread tau_off
#    set to the fitted value and to smaller ones, integrating over the spread
#    (Gauss-Hermite). Everything else held at the fit, so this is a sensitivity, not a refit.
# 2. LEVANTE: the receptive vocabulary task's en-US Rasch item difficulties (registry v3.0)
#    against our rarity, for the items in our lexicon. Same question as the model's
#    regression of difficulty on rarity, on independent data.
#
# Writes results/spread_sensitivity.csv, results/levante_difficulty_fit.csv,
# figs/spread_sensitivity_levante.png. The per-item LEVANTE comparison goes to
# data/levante/ (git-ignored).
#
#   Rscript scripts/31_levante_difficulty.R <levante items rds> [fit summary rds]
#
# <levante items rds>: levante-analysis/data/levante_data_latest__v5_56__items.rds

suppressPackageStartupMessages(library(ggplot2))
source("R/fit_lemma.R")

args <- commandArgs(trailingOnly = TRUE)
items_file <- args[1]
fit_file <- if (length(args) >= 2) args[2] else "fits/lemma_tb25_s1/real_summary.rds"

s <- readRDS(fit_file)
L <- s$lemmas
sc <- stats::setNames(s$scalars$median, s$scalars$variable)
lp <- log(L$p); off <- !L$on_form; lp0 <- stats::median(lp[off])
d <- utils::read.csv("data/on_form_delta.csv")
don <- d$delta[match(L$lemma[L$on_form], d$lemma)]
don[is.na(don)] <- stats::median(don, na.rm = TRUE)          # as prep_lexicon()

# ---- 1. spread sensitivity ------------------------------------------------------------
th <- score_abilities(don, s$scores)
rar <- (lp0 - lp)[off]; cl <- L$cls[off]
mu <- sc[paste0("a_off[", cl, "]")] + sc[paste0("beta_off[", cl, "]")] * rar
gh <- statmod::gauss.quad.prob(40, "normal")
off_at_tau <- function(tau) vapply(th, function(t)
  sum(gh$weights * vapply(gh$nodes, function(z) sum(stats::plogis(t - mu - tau * z)), 0)), 0)
taus <- c(round(sc[["tau_off"]], 2), 2.5, 1.5)
sens <- do.call(rbind, lapply(taus, function(tau)
  data.frame(tau = tau, score = s$scores, theta = th, off_form = off_at_tau(tau))))
sens$fit_table <- rep(s$table_summary$median[seq_along(s$scores)], length(taus))
utils::write.csv(sens, "results/spread_sensitivity.csv", row.names = FALSE)

# On-form difficulties (Wordbank, productive) against the same rarity, for comparison
# with tau_off and beta_off.
on_fit <- do.call(rbind, lapply(1:4, function(k) {
  f <- stats::lm(don ~ r, data.frame(don = don, r = (lp0 - lp)[L$on_form])[L$cls[L$on_form] == k, ])
  data.frame(source = "CDI on-form (Wordbank, productive)", cls = k, n = stats::nobs(f),
             slope = stats::coef(f)[[2]], resid_sd = stats::sigma(f))
}))
off_par <- data.frame(source = "model off-form (fit)", cls = 1:4, n = as.numeric(table(cl)),
                      slope = sc[paste0("beta_off[", 1:4, "]")], resid_sd = sc[["tau_off"]])

# ---- 2. LEVANTE -----------------------------------------------------------------------
it <- readRDS(items_file)
v <- unique(it[it$task_code == "vocab" & grepl("en-US", it$file_name),
               c("item_entry", "difficulty")])
n_items <- nrow(v)
v$lemma <- tolower(trimws(v$item_entry))
ing <- c(delivering = "deliver", picking = "pick", peeking = "peek", dripping = "drip",
         dredging = "dredge")
v$lemma[v$lemma %in% names(ing)] <- ing[v$lemma[v$lemma %in% names(ing)]]
m <- match(v$lemma, L$lemma)
v$in_lexicon <- !is.na(m)
v$rar <- lp0 - lp[m]; v$on_form <- L$on_form[m]; v$cls <- L$cls[m]
v$delta_on <- d$delta[match(v$lemma, d$lemma)]
dir.create("data/levante", showWarnings = FALSE)
utils::write.csv(v, "data/levante/levante_vocab_compare.csv", row.names = FALSE)

vn <- v[v$in_lexicon & v$cls == 1, ]                       # nouns: 85 of the 96 matched
f1 <- stats::lm(difficulty ~ rar, vn)
f2 <- stats::lm(difficulty ~ rar + I(rar^2), vn)
fo <- stats::lm(difficulty ~ delta_on, v[v$in_lexicon & v$on_form, ])
lev <- data.frame(source = "LEVANTE en-US (receptive)", cls = 1, n = nrow(vn),
                  slope = stats::coef(f1)[[2]], resid_sd = stats::sigma(f1))
fits <- rbind(on_fit, off_par, lev)
fits$sd_in_rarity_units <- fits$resid_sd / fits$slope
fits$levante_quadratic <- NA; fits$levante_quadratic[nrow(fits)] <- stats::coef(f2)[[3]]
utils::write.csv(fits, "results/levante_difficulty_fit.csv", row.names = FALSE)

cat(sprintf("LEVANTE en-US items %d; in lexicon %d (on-form %d); nouns %d\n", n_items,
            sum(v$in_lexicon), sum(v$on_form, na.rm = TRUE), nrow(vn)))
cat(sprintf("LEVANTE nouns: slope %.2f (se %.2f), resid sd %.2f, R2 %.2f; quadratic %.3f (se %.3f)\n",
            stats::coef(f1)[[2]], summary(f1)$coef[2, 2], stats::sigma(f1), summary(f1)$r.squared,
            stats::coef(f2)[[3]], summary(f2)$coef[3, 2]))
cat(sprintf("LEVANTE on Wordbank difficulty, on-form items: slope %.2f (se %.2f), n %d\n",
            stats::coef(fo)[[2]], summary(fo)$coef[2, 2], stats::nobs(fo)))
cat(sprintf("Not in lexicon: median LEVANTE difficulty %.2f; in lexicon %.2f\n",
            stats::median(v$difficulty[!v$in_lexicon]), stats::median(v$difficulty[v$in_lexicon])))
print(fits, digits = 3)
print(stats::reshape(sens[, c("tau", "score", "off_form")], idvar = "score", timevar = "tau",
                     direction = "wide"), digits = 4)

# ---- figure ---------------------------------------------------------------------------
sens$lab <- factor(sprintf("spread %.2f%s", sens$tau, ifelse(sens$tau == taus[1], " (fitted)", "")),
                   levels = sprintf("spread %.2f%s", taus, c(" (fitted)", "", "")))
g1 <- ggplot(sens, aes(score, off_form, colour = lab)) +
  geom_line(linewidth = 0.7) + geom_point(size = 2) +
  scale_colour_manual(values = c("#0b3d91", "#4a90d9", "#9cc3ec"), name = NULL) +
  scale_x_continuous(breaks = s$scores[c(1, 3, 4, 5, 6, 8)],
                     sec.axis = sec_axis(~ ., breaks = s$scores[c(1, 4, 6, 8, 9)],
                                         labels = sprintf("%.1f", th[c(1, 4, 6, 8, 9)]),
                                         name = "ability at that score")) +
  labs(x = "on-form lemmas known", y = "off-form lemmas known",
       title = "A. Table vs. word-level spread of off-form difficulty",
       subtitle = "Mean line held at the fit; only the spread around it changes") +
  theme_minimal(base_size = 11) + theme(legend.position = c(0.3, 0.8))
g2 <- ggplot(v[v$in_lexicon, ], aes(rar, difficulty)) +
  geom_smooth(data = vn, method = "lm", formula = y ~ x, colour = "grey40", fill = "grey85") +
  geom_point(aes(shape = on_form), colour = "#0b3d91", size = 2, alpha = 0.8) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1), labels = c("off-form", "on CDI"),
                     name = NULL) +
  labs(x = "rarity (median off-form log frequency minus the lemma's)",
       y = "LEVANTE item difficulty (logits)",
       title = "B. LEVANTE receptive difficulty vs. our rarity",
       subtitle = sprintf("%d of %d en-US items in the lexicon; line: nouns", sum(v$in_lexicon), n_items)) +
  theme_minimal(base_size = 11) + theme(legend.position = c(0.15, 0.9))
g <- patchwork::wrap_plots(g1, g2, nrow = 1) +
  patchwork::plot_annotation(caption = "Drafted with Claude Opus 5.5; not yet reviewed by a human.")
ggsave("figs/spread_sensitivity_levante.png", g, width = 12, height = 5, dpi = 150, bg = "white")
cat("wrote figs/spread_sensitivity_levante.png\n")
