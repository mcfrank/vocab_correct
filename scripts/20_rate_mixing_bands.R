# A model-free table: off-form lemmas a child says, by checklist score, by rate mixing.
#
# Around each CDI (its month and one either side), and within a band of how often other
# speakers say a lemma, child-labelled tokens per other-speaker token are
#   f      for lemmas the child does not say   (read off checklist lemmas left unticked)
#   f + r  for lemmas the child says           (read off ticked checklist lemmas)
# Off-form lemmas show f + pi * r, so pi = (rate_off - rate_no) / (rate_yes - rate_no) is
# the share of them the child says. Summed over frequency bands this gives off-form
# lemmas per administration; administrations are pooled by score band.
#
# It assumes the ticks are right, that a known off-form lemma is said as often per
# other-speaker token as a known checklist lemma of similar frequency, and that false
# tokens fall on both alike. No ability curve and no distribution of difficulty. Lemmas
# other speakers never say in a child's recordings have no rate and count as unknown, a
# negative share counts as zero, and a frequency band where ticked lemmas do not get more
# tokens than the baseline gives no estimate, so the result leans low. Intervals: 90%,
# resampling children.
#
# Two baselines for f, because the answer turns on it:
#   unticked  the rate of unticked checklist lemmas around the same CDI (above)
#   infant    the rate of all lemmas in the same children's months up to 11, when every
#             child-labelled token is taken as false
# Under the infant baseline the same arithmetic also says what share of the unticked
# checklist lemmas the child says (`unticked_said_infant`), a check on that baseline.
#
#   Rscript scripts/20_rate_mixing_bands.R [export dir] [child count columns] [out csv]
#
# Output: pooled rows only (home group x score band).
# Drafted with Claude Fable 5.2; not yet reviewed by a human.

for (f in c("lexicon.R", "simulate.R", "model_data.R", "babyview_data.R")) source(file.path("R", f))
args <- commandArgs(trailingOnly = TRUE)
bv_dir <- if (length(args) >= 1) args[1] else "data/babyview_v4"
child_n <- if (length(args) >= 2) strsplit(args[2], ",")[[1]] else c("n_s50", "n_s80")
out <- if (length(args) >= 3) args[3] else "results/rate_mixing_bands.csv"
set.seed(1)
lexm <- prep_lexicon(read.csv("data/lexicon.csv"), read.csv("data/on_form_delta.csv"))
merges <- read_merges()        # LEMMA_MERGES=data-raw/lemma_merges.csv folds variants into their lemma
if (!is.null(merges)) lexm <- merge_lexicon(lexm, merges)
bv <- load_babyview(bv_dir, lexm, read.csv("data/childes_form_stem.csv", na.strings = NULL),
                    read.csv("data-raw/cdi_item_overrides.csv", na.strings = NULL), child_n = child_n, merges = merges)
mt <- read.csv(file.path(bv_dir, "month_totals.csv"))
d <- admin_pair_table(bv, lexm, data.frame(child_id = mt$child_id, age_month = mt$age_month,
                                           n_tokens = mt$n_other_lexicon))
BINS <- c(0, 49, 199, 1e9); BIN_LABELS <- c("1-49", "50-199", "200+")   # other speakers' tokens of the lemma
d$bin <- cut(d$A_all, BINS, labels = BIN_LABELS)
d$band <- cut(d$score, c(-1, 50, 150, 300, 450, 700), labels = c("0-50", "51-150", "151-300", "301-450", "451+"))

kids <- sort(unique(d$child))
home <- rep("not known", length(kids))
ff <- file.path(bv_dir, "child_flags.csv")
if (file.exists(ff)) {
  fl <- read.csv(ff)
  multi <- fl$multi_child_home[match(kids, fl$child_id)] %in% c(TRUE, 1, "True", "TRUE", "true")
  home <- ifelse(!(kids %in% fl$child_id), "not known", ifelse(multi, "other children", "one child"))
}

# per child, band, frequency bin and group: tokens, exposure, pairs; per child and band:
# administrations and ticked lemmas
d$n <- 1
cell <- stats::aggregate(cbind(K, A, n) ~ child + band + bin + group, d[!is.na(d$bin), ], sum)
adm <- unique(d[c("child", "age", "band", "score")])
adm <- stats::aggregate(cbind(admins = 1, ticked = score) ~ child + band, adm, sum)
GROUPS <- c("on-form, parent: no", "on-form, parent: yes", "off-form")

# infant months (11 and under): tokens and exposure per child and frequency bin, all lemmas
infant <- do.call(rbind, lapply(kids, function(id) {
  N <- sum(mt$n_other_lexicon[mt$child_id == id & mt$age_month <= 11])
  if (N == 0) return(NULL)
  ac <- bv$adult_counts[bv$adult_counts$child_id == id & bv$adult_counts$lemma %in% lexm$lemma, ]
  cc <- bv$child_counts[bv$child_counts$child_id == id & bv$child_counts$age_month <= 11, ]
  K <- as.numeric(tapply(cc$n, cc$lemma, sum)[ac$lemma]); K[is.na(K)] <- 0
  b <- cut(ac$n, BINS, labels = BIN_LABELS)
  data.frame(child = id, bin = levels(b), K = as.numeric(tapply(K, b, sum)),
             A = as.numeric(tapply(as.numeric(N) * ac$n / sum(ac$n), b, sum)))
}))

# w: how many times each child counts (1 each for the estimate, resampled for intervals)
estimate <- function(w, band) {
  x <- cell[cell$band == band & cell$child %in% names(w), ]
  a <- adm[adm$band == band & adm$child %in% names(w), ]
  wx <- w[as.character(x$child)]
  s <- function(v, g) tapply(c(v * wx)[x$group == g], x$bin[x$group == g], sum)
  r <- sapply(GROUPS, function(g) s(x$K, g) / s(x$A, g))
  inf <- infant[infant$child %in% names(w), ]; wi <- w[as.character(inf$child)]
  f_inf <- (tapply(inf$K * wi, inf$bin, sum) / tapply(inf$A * wi, inf$bin, sum))[BIN_LABELS]
  n <- sapply(GROUPS, function(g) { v <- s(x$n, g); v[is.na(v)] <- 0; v })
  n_adm <- sum(a$admins * w[as.character(a$child)])
  share <- function(rate, f) {              # NA where ticked lemmas are not above the baseline
    p <- (rate - f) / (r[, 2] - f)
    p[!is.finite(p) | r[, 2] <= f] <- NA
    pmin(pmax(p, 0), 1)
  }
  pu <- share(r[, 3], r[, 1]); pinf <- share(r[, 3], f_inf); pno <- share(r[, 1], f_inf)
  c(off = sum(pu * n[, 3], na.rm = TRUE) / n_adm, off_infant = sum(pinf * n[, 3], na.rm = TRUE) / n_adm,
    unticked_said = sum(pno * n[, 1], na.rm = TRUE) / n_adm,
    ticked = sum(a$ticked * w[as.character(a$child)]) / n_adm, no_rate = sum(n[is.na(pu), 3]) / sum(n[, 3]))
}
rows <- list(); detail <- list()
q <- function(v, p) round(stats::quantile(v, p, na.rm = TRUE))
for (g in c("all", "one child", "other children", "not known")) {
  ks <- as.character(if (g == "all") kids else kids[home == g])
  if (!length(ks)) next
  for (b in levels(d$band)) {
    a <- adm[adm$band == b & adm$child %in% ks, ]
    if (!nrow(a)) next
    e <- estimate(stats::setNames(rep(1, length(ks)), ks), b)
    boot <- replicate(1000, {
      w <- table(sample(ks, replace = TRUE))
      if (!any(names(w) %in% a$child)) return(c(off = NA, off_infant = NA))
      estimate(stats::setNames(as.numeric(w), names(w)), b)[c("off", "off_infant")]
    })
    x <- cell[cell$band == b & cell$child %in% ks, ]
    rows[[length(rows) + 1]] <- data.frame(
      home = g, score_band = b, children = nrow(a), administrations = sum(a$admins),
      mean_ticked = round(e[["ticked"]]),
      off_form = round(e[["off"]]), lo = q(boot["off", ], 0.05), hi = q(boot["off", ], 0.95),
      off_form_infant = round(e[["off_infant"]]), lo_infant = q(boot["off_infant", ], 0.05),
      hi_infant = q(boot["off_infant", ], 0.95), unticked_said_infant = round(e[["unticked_said"]]),
      child_tokens = sum(x$K), share_pairs_no_rate = round(e[["no_rate"]], 2))
    # rates per 100 other-speaker tokens, by frequency bin
    rt <- sapply(GROUPS, function(gr) { y <- x[x$group == gr, ]; 100 * tapply(y$K, y$bin, sum) / tapply(y$A, y$bin, sum) })
    inf <- infant[infant$child %in% ks, ]
    detail[[length(detail) + 1]] <- data.frame(
      home = g, score_band = b, bin = BIN_LABELS, unticked = round(rt[, 1], 2), ticked = round(rt[, 2], 2),
      off_form = round(rt[, 3], 2),
      infant = round(100 * (tapply(inf$K, inf$bin, sum) / tapply(inf$A, inf$bin, sum))[BIN_LABELS], 2),
      off_form_pairs = as.numeric(tapply(x$n[x$group == "off-form"], x$bin[x$group == "off-form"], sum)))
  }
}
res <- do.call(rbind, rows); rownames(res) <- NULL
print(res, row.names = FALSE)
cat("off-form pairs with no other-speaker token of the lemma (left out, counted as unknown):",
    round(mean(d$A_all[d$group == "off-form"] == 0), 2), "of all off-form pairs\n")
write.csv(res, out, row.names = FALSE)
det <- do.call(rbind, detail); rownames(det) <- NULL
cat("\nChild-labelled tokens per 100 other-speaker tokens, by frequency of the lemma among other speakers\n")
print(det[det$home %in% c("one child", "all"), ], row.names = FALSE)
write.csv(det, sub("\\.csv$", "_rates.csv", out), row.names = FALSE)
cat("wrote", out, "and", sub("\\.csv$", "_rates.csv", out), "\n")

# Figure (pooled, single-child homes when the flag exists, else all): both model-free
# estimates against the score, with a fitted table and the outside checks if given.
#   LEMMA_TABLE=results/lemma_table_<run>.csv adds the model's table
suppressPackageStartupMessages(library(ggplot2))
g <- if ("one child" %in% res$home) "one child" else "all"
pd <- res[res$home == g, ]
long <- rbind(data.frame(x = pd$mean_ticked, y = pd$off_form, lo = pd$lo, hi = pd$hi, src = "Model-free, baseline: unticked words"),
              data.frame(x = pd$mean_ticked, y = pd$off_form_infant, lo = pd$lo_infant, hi = pd$hi_infant,
                         src = "Model-free, baseline: infant months"))
# Mayor & Plunkett at raw 50 / 300 / 630 put on the lemma scale (48 / 289 / 592; pooled fit, export v6)
checks <- data.frame(x = c(50, 300, 48, 289, 592), y = c(11, 164, 6, 186, 1216),
                     src = rep(c("Speechome child", "Mayor & Plunkett"), c(2, 3)))
fig <- ggplot(long, aes(x, y, colour = src)) +
  geom_linerange(aes(ymin = lo, ymax = hi), alpha = 0.5) + geom_line() + geom_point(size = 2) +
  geom_point(data = checks, aes(shape = src), colour = "black", size = 2.8, stroke = 1) +
  scale_colour_manual(values = c("Model-free, baseline: unticked words" = "#0072B2",
                                 "Model-free, baseline: infant months" = "#D55E00", "Model table" = "black"), name = NULL) +
  scale_shape_manual(values = c("Speechome child" = 4, "Mayor & Plunkett" = 2), name = "Outside checks") +
  labs(title = sprintf("Off-form lemmas by checklist score, %s", if (g == "all") "all children" else "single-child homes"),
       subtitle = "Rate mixing around each CDI, pooled by score band; bars are 90% intervals over children",
       x = "On-form lemmas ticked (band mean)", y = "Off-form lemmas",
       caption = "Drafted with Claude Fable 5.2; not yet reviewed by a human.") +
  theme_minimal(base_size = 12) + theme(panel.grid.minor = element_blank())
if (nzchar(Sys.getenv("LEMMA_TABLE"))) {
  tb <- read.csv(Sys.getenv("LEMMA_TABLE"))
  fig <- fig + geom_line(data = data.frame(x = tb$on_form_lemmas, y = tb$off, src = "Model table"), linewidth = 0.8)
}
png_out <- sub("\\.csv$", ".png", sub("^results/", "figs/", out))
ggsave(png_out, fig, width = 8.5, height = 5.5, dpi = 130)
cat("wrote", png_out, "\n")
