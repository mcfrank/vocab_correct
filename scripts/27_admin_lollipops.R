# One stalk per CDI administration: what the checklist, the transcripts and the model each
# say about a child at that CDI.
#
#   Rscript scripts/27_admin_lollipops.R <export dir> <out png> <summary.rds>=<label> ...
#
# x is the on-form lemmas the parent ticked at the CDI (all of the child's CDIs, also any a
# fit left out). On the stalk, bottom to top as they usually fall:
#   grey    off-form lemmas with 2+ accepted tokens from 12 months to the CDI month (a floor)
#   orange  the same tokens' richness estimate, rare tokens thinned by the hand check
#           (checked_richness(); only where the child has 2,000+ accepted tokens by then)
#   blue    the model: the child's fitted ability at that age read through the fit's table
#           (ability only, the child's own tokens do not enter), as the off-form lemmas a
#           parent would tick if asked (Mike, 2026-12-19: the report total is the primary
#           one): the fit's CDI miss model applied to off-form lemmas, the share of known
#           off-form lemmas missed smoothed over the fitted children's CDIs as in
#           scripts/33_table_scales.R
# One panel per fit, its table as a line, its x moved from lemmas known to the lemmas a parent
# would tick (the fit's CDI miss and false-alarm rates; with fading misses, the share missed
# at each known count from the fitted children's CDIs, expected_ticks()). Outside checks drawn darker in the same
# style: the Speechome child's path to 19 months (word births) and Mayor & Plunkett's
# totals minus raw score, at raw 50 / 300 / 630 put on the lemma scale (48 / 289 / 592,
# from the pooled raw-score-to-lemma fit over this export's Words & Sentences forms).
# The top axis is the raw Words & Sentences score at that many lemmas ticked (score_map(),
# every Words & Sentences administration in the export); the dotted line is where the
# published table stops (560 lemmas ticked).
# Shows real children (no labels, CDI scores and pooled token counts only; Mike, 2026-12-17:
# these may go in the repository).
# Drafted with Claude Opus 5.5 and Claude Fable 5.2; not yet reviewed by a human.
suppressPackageStartupMessages(library(ggplot2))
for (f in c("lexicon.R", "simulate.R", "model_data.R", "babyview_data.R", "recover.R",
            "fit_lemma.R", "predictors.R", "counts.R", "child_panels.R", "richness.R")) {
  source(file.path("R", f))
}
args <- commandArgs(trailingOnly = TRUE)
bv_dir <- args[1]; out <- args[2]
fits <- do.call(rbind, strsplit(args[-(1:2)], "=", fixed = TRUE))
MIN_TOKENS <- 2000; FROM <- 12
HC <- handcheck_rates(read.csv("data/handcheck_units.csv"))

# what the tokens say at each CDI: the same for every fit (all of a fit's children's CDIs)
tokens_at_cdis <- function(bv, lexm) {
  mt <- read.csv(file.path(bv_dir, "month_totals.csv"))
  d <- admin_pair_table(bv, lexm, data.frame(child_id = mt$child_id, age_month = mt$age_month,
                                             n_tokens = mt$n_other_lexicon), half_window = 0, since = FROM)
  do.call(rbind, lapply(split(d, paste(d$child, d$age)), function(x) {
    off <- x$group == "off-form"
    rich <- if (sum(x$K) >= MIN_TOKENS && x$score[1] > 0) checked_richness(x$K, x$group, HC)[["off"]] else NA
    data.frame(child = x$child[1], age = x$age[1], on = x$score[1], heard2 = sum(x$K[off] >= 2),
               richness = rich, tokens = sum(x$K))
  }))
}

rows <- list(); tabs <- list()
for (k in seq_len(nrow(fits))) {
  res <- readRDS(fits[k, 1]); lab <- fits[k, 2]
  dat <- lemma_data_of(res, bv_dir)
  st <- dat$st; p <- lemma_point(res); kids <- dat$sd$info$kids; lexm <- dat$sd$info$lexm
  merges <- if (!is.null(res$merges_file) && nzchar(res$merges_file)) read.csv(res$merges_file) else NULL
  bv <- load_babyview(bv_dir, lexm, read.csv("data/childes_form_stem.csv", na.strings = NULL),
                      read.csv("data-raw/cdi_item_overrides.csv", na.strings = NULL),
                      child_n = res$child_n, merges = merges)
  if (k == 1) map <- score_map(score_pairs(bv))                       # raw score <-> lemmas ticked
  bv <- subset_children(bv, kids)                                     # every CDI, capped or not
  tk <- tokens_at_cdis(bv, lexm)
  tabm <- unclass(res$table)[, sprintf("off_tab[%d]", seq_along(res$scores)), drop = FALSE]
  tab <- data.frame(on = res$scores, th = st$th_score, off = apply(tabm, 2, stats::median),
                    lo = apply(tabm, 2, stats::quantile, 0.05), hi = apply(tabm, 2, stats::quantile, 0.95))
  sc <- as.data.frame(res$scalars); e0 <- sc$median[sc$variable == "e0"]; e1 <- sc$median[sc$variable == "e1"]
  # expected ticks at that many known: the share of known lemmas missed, smoothed over the
  # fit's CDIs (it falls with time since onset when the fit has rho; constant e1 otherwise),
  # held at its last value beyond the fitted children
  et <- expected_ticks(st, p)
  miss <- (et$known - (et$ticked - p$e0 * (st$J - et$known))) / et$known
  sm <- stats::lowess(et$known, miss, f = 0.3)
  m_at <- stats::approx(sm$x, sm$y, tab$on, rule = 2, ties = mean)$y
  tab$on_ticked <- (1 - m_at) * tab$on + p$e0 * (st$J - tab$on)
  cat(lab, ": share of known lemmas missed at", tab$on, "known:", round(m_at, 3),
      "; most known at a fitted CDI", round(max(et$known)), "\n")
  off_of <- function(th) {                     # log count linear in ability between and beyond
    l <- log(tab$off); n <- nrow(tab)
    y <- stats::approx(tab$th, l, th, rule = 2)$y
    hi <- th > tab$th[n]; lo <- th < tab$th[1]
    y[hi] <- l[n] + (th[hi] - tab$th[n]) * (l[n] - l[n - 1]) / (tab$th[n] - tab$th[n - 1])
    y[lo] <- l[1] + (th[lo] - tab$th[1]) * (l[2] - l[1]) / (tab$th[2] - tab$th[1])
    pmin(exp(y), st$W)
  }
  # share of known off-form lemmas a parent would tick, at an ability
  stopifnot(all(st$x_off == 0), !length(p$g_off))
  gh <- statmod::gauss.quad.prob(40, "normal")
  mu <- p$a_off[st$cls_off] + p$beta_off[st$cls_off] * st$rar_off
  eo <- expected_ticks(st, p, as.numeric(outer(mu, p$tau_off * gh$nodes, "+")),
                       rep(gh$weights, each = length(mu)), p$s_off)
  smo <- stats::lowess(et$known, (eo$known - (eo$ticked - p$e0 * (st$W - eo$known))) / eo$known, f = 0.3)
  kept <- function(th) 1 - stats::approx(
    smo$x, smo$y, vapply(th, function(t) sum(stats::plogis(t - st$delta_on)), 0), rule = 2, ties = mean)$y
  i <- match(tk$child, kids)
  th_cdi <- p$xi[i] + p$kappa[i] * log((tk$age + 0.5) / st$a0)
  tk$model <- off_of(th_cdi) * kept(th_cdi)
  tab[c("off", "lo", "hi")] <- tab[c("off", "lo", "hi")] * kept(tab$th)
  tk$fit <- lab
  if (!is.null(res$max_score) && nzchar(res$max_score)) tk$left_out <- tk$on > as.numeric(res$max_score) else tk$left_out <- FALSE
  rows[[k]] <- tk; tabs[[k]] <- transform(tab, fit = lab)
}
d <- do.call(rbind, rows); tab <- do.call(rbind, tabs)
if (nzchar(Sys.getenv("ADMIN_TOTALS"))) {     # per-CDI totals by age, no child labels
  write.csv(d[c("fit", "age", "on", "heard2", "richness", "model")], Sys.getenv("ADMIN_TOTALS"), row.names = FALSE)
  cat("wrote", Sys.getenv("ADMIN_TOTALS"), "\n")
}
lv <- fits[, 2]; d$fit <- factor(d$fit, lv); tab$fit <- factor(tab$fit, lv)

sp <- read.csv("results/speechome_path.csv"); sp <- sp[sp$age <= 19, ]
outside <- rbind(data.frame(on = sp$on_form, off = sp$off_form, src = "Speechome child (word births, to 19 months)"),
                 data.frame(on = c(48, 289, 592), off = c(6, 186, 1216), src = "Mayor & Plunkett (raw 50 / 300 / 630)"))
outside <- merge(outside, data.frame(fit = factor(lv, lv)))

# y is total lemmas: the ticked count, plus off-form lemmas from the transcripts or the model
MARK <- c(ticked = "Checklist: on-form lemmas ticked",
          observed = "+ off-form lemmas with 2+ tokens so far",
          model = "+ off-form lemmas the model says a parent would report")
d$ticked <- d$on; d$observed <- d$on + d$heard2; d$model_total <- d$on + d$model
src <- c(ticked = "ticked", observed = "observed", model = "model_total")
long <- do.call(rbind, lapply(names(MARK), function(v) data.frame(d[c("child", "age", "on", "fit", "left_out")], y = d[[src[[v]]]], mark = MARK[[v]])))
long$mark <- factor(long$mark, MARK)
stalk <- do.call(rbind, lapply(split(long, paste(long$fit, long$child, long$age)), function(x)
  data.frame(fit = x$fit[1], on = x$on[1], lo = min(x$y), hi = max(x$y))))
tab$total <- tab$on_ticked + tab$off; tab$total_lo <- tab$on_ticked + tab$lo; tab$total_hi <- tab$on_ticked + tab$hi
outside$total <- outside$on + outside$off

REF <- c("Speechome child (word births, to 19 months)" = "#1B9E77", "Mayor & Plunkett (raw 50 / 300 / 630)" = "#7570B3")
fig <- ggplot() +
  geom_abline(slope = 1, intercept = 0, colour = "grey55", linewidth = 0.4, linetype = "dashed") +
  geom_ribbon(data = tab, aes(on_ticked, ymin = total_lo, ymax = total_hi), fill = "grey70", alpha = 0.35) +
  geom_line(data = tab, aes(on_ticked, total), colour = "grey35", linewidth = 0.8) +
  geom_segment(data = stalk, aes(on, lo, xend = on, yend = hi), colour = "grey60", alpha = 0.45, linewidth = 0.4) +
  geom_point(data = long, aes(on, y, colour = mark, shape = left_out), size = 1.8, alpha = 0.6) +
  lapply(names(REF), function(r) geom_line(data = outside[outside$src == r, ], aes(on, total), colour = REF[[r]], linewidth = 0.6)) +
  geom_point(data = outside, aes(on, total, fill = src), shape = 21, colour = "white", size = 2.8, stroke = 0.6) +
  facet_wrap(~fit) +
  scale_colour_manual(values = stats::setNames(c("grey40", "#D95F02", "#2171B5"), MARK), name = "At each CDI (one stalk each)") +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1), labels = c(`FALSE` = "in the fit", `TRUE` = "left out of the fit"),
                     name = "CDI", drop = TRUE, guide = if (any(d$left_out)) "legend" else "none") +
  scale_fill_manual(values = REF, name = "Outside checks: on-form + off-form") +
  geom_vline(xintercept = 560, colour = "grey30", linewidth = 0.4, linetype = "dotted") +
  scale_x_continuous(sec.axis = sec_axis(~ map$raw(.), name = "Raw Words & Sentences score",
                                         breaks = seq(0, 700, by = 100))) +
  coord_cartesian(xlim = c(0, 650), ylim = c(0, 3200)) +
  labs(title = "Total lemmas a parent would report at each CDI: checklist, transcripts and model, single-child homes",
       subtitle = paste0("Dashed: y = x (checklist only). Grey line and band: the fit's table (ticked + off-form lemmas a parent would tick if asked; posterior median\n",
                         "and 90% interval). Model points use each child's fitted ability only. Transcript points count lemmas said, reported or not. Dotted: the table stops here."),
       x = "On-form lemmas ticked at the CDI", y = "Total lemmas (on-form ticked + off-form)",
       caption = "Real children, no labels. Drafted with Claude Opus 5.5 and Claude Fable 5.2; not yet reviewed by a human.") +
  theme_minimal(base_size = 12) + theme(panel.grid.minor = element_blank(), legend.position = "bottom", legend.box = "vertical")
dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
fig <- fig + guides(colour = guide_legend(nrow = 3, override.aes = list(alpha = 1, size = 2.5)), fill = guide_legend(nrow = 2))
ggsave(out, fig, width = 7 + 4.5 * length(lv), height = 8, dpi = 130)
cat("wrote", out, "\n")
# pooled read-out: model over richness where both exist, by ticked band
d$band <- cut(d$on, c(-1, 150, 300, 450, 700), labels = c("150 or under", "151-300", "301-450", "over 450"))
print(do.call(rbind, lapply(split(d[!is.na(d$richness), ], list(d$fit[!is.na(d$richness)], d$band[!is.na(d$richness)]), drop = TRUE), function(x)
  data.frame(fit = x$fit[1], ticked = x$band[1], administrations = nrow(x), children = length(unique(x$child)),
             median_model_over_richness = round(stats::median(x$model / x$richness), 2),
             median_model_over_heard2 = round(stats::median(x$model / pmax(x$heard2, 1)), 2)))), row.names = FALSE)
