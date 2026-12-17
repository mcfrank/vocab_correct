# A model-free score-to-total table from each child's own token counts: off-form lemmas a
# child says at each CDI, by Chao1 on the tokens recorded so far (from 12 months to the
# month of the CDI), calibrated on the lemmas the parent ticked (see R/richness.R).
#
# The answer depends on how many child-labelled tokens are not the child's, so three
# versions are given. A lemma's expected false tokens are a rate per other-speaker token of
# the lemma, within three bands of how often other speakers say it:
#   none      every accepted token is the child's
#   infant    the rate in the same home group's months up to 11, when no token is real
#   unticked  the rate of the checklist lemmas left unticked at that CDI (all their tokens
#             taken as false)
# `none` leans high and `unticked` low. `none_banded` and `infant_banded` calibrate within
# each of the three frequency bands and add up (rare ticked lemmas stand in for rare
# off-form lemmas; noisy where few rare lemmas are ticked). Also: the plain count of
# off-form lemmas with 2+ tokens so far, and a split-half capture-recapture version of
# `none`. `s07`, `s13`, `s29`, `s50`: 7%, 13%, 29% and 50% of the accepted tokens false, spread
# over lemmas like other speakers' tokens (human checks put the precision of accepted
# tokens from 18 months at 0.71 to 0.87 over all homes and 0.93 in single-child homes;
# see docs/DECISIONS.md). `hc_all`, `hc_low`, `hc_high`: lemmas seen once or twice thinned
# by the hand check of such tokens (data/handcheck_units.csv; pooled, low-scoring and
# high-scoring children's rates; strict and lenient scale them for coder disagreement; see
# checked_richness()). `infant_share` is the
# share of accepted tokens the infant rate takes as false.
#
# It assumes the ticks are right, and that what Chao1 misses among ticked lemmas it misses
# in the same proportion among off-form lemmas. Off-form lemmas are rarer, so that
# proportion is probably too small for them and the estimates lean low on that count.
#
#   Rscript scripts/24_richness_table.R [export dir] [child count columns] [out csv]
#   LEMMA_MERGES, LEMMA_TABLE as in scripts/20_rate_mixing_bands.R
#   LEMMA_CHILDREN=<tag>_children.rds adds a comparison with a fit's per-child totals
#
# Output: pooled rows only (home group x score band); the figure for single-child homes.
# Drafted with Claude Fable 5.2; not yet reviewed by a human.

suppressPackageStartupMessages(library(ggplot2))
for (f in c("lexicon.R", "simulate.R", "model_data.R", "babyview_data.R", "richness.R")) source(file.path("R", f))
args <- commandArgs(trailingOnly = TRUE)
bv_dir <- if (length(args) >= 1) args[1] else "data/babyview_v6"
child_n <- if (length(args) >= 2) strsplit(args[2], ",")[[1]] else c("n_s50", "n_s80")
out <- if (length(args) >= 3) args[3] else "results/richness_bands.csv"
MIN_TOKENS <- 2000; MIN_TICKED <- 20; FROM <- 12
set.seed(1)

lexm <- prep_lexicon(read.csv("data/lexicon.csv"), read.csv("data/on_form_delta.csv"))
merges <- read_merges()
if (!is.null(merges)) lexm <- merge_lexicon(lexm, merges)
bv <- load_babyview(bv_dir, lexm, read.csv("data/childes_form_stem.csv", na.strings = NULL),
                    read.csv("data-raw/cdi_item_overrides.csv", na.strings = NULL), child_n = child_n, merges = merges)
mt <- read.csv(file.path(bv_dir, "month_totals.csv"))
d <- admin_pair_table(bv, lexm, data.frame(child_id = mt$child_id, age_month = mt$age_month,
                                           n_tokens = mt$n_other_lexicon), half_window = 0, since = FROM)
BINS <- c(-1, 49, 199, 1e9); BIN_LABELS <- c("0-49", "50-199", "200+")   # other speakers' tokens of the lemma
d$bin <- cut(d$A_all, BINS, labels = BIN_LABELS)
BANDS <- c("0-50", "51-150", "151-300", "301-450", "451-550", "551+")
d$band <- cut(d$score, c(-1, 50, 150, 300, 450, 550, 700), labels = BANDS)

kids <- sort(unique(d$child))
home <- rep("not known", length(kids))
ff <- file.path(bv_dir, "child_flags.csv")
if (file.exists(ff)) {
  fl <- read.csv(ff)
  multi <- fl$multi_child_home[match(kids, fl$child_id)] %in% c(TRUE, 1, "True", "TRUE", "true")
  home <- ifelse(!(kids %in% fl$child_id), "not known", ifelse(multi, "other children", "one child"))
}

# false tokens per other-speaker token in the infant months, by frequency band, pooled
infant_rate <- function(ks) {
  x <- do.call(rbind, lapply(ks, function(id) {
    N <- sum(mt$n_other_lexicon[mt$child_id == id & mt$age_month <= 11])
    if (N == 0) return(NULL)
    ac <- bv$adult_counts[bv$adult_counts$child_id == id & bv$adult_counts$lemma %in% lexm$lemma, ]
    cc <- bv$child_counts[bv$child_counts$child_id == id & bv$child_counts$age_month <= 11, ]
    K <- as.numeric(tapply(cc$n, cc$lemma, sum)[ac$lemma]); K[is.na(K)] <- 0
    b <- cut(ac$n, BINS, labels = BIN_LABELS)
    data.frame(bin = levels(b), K = as.numeric(tapply(K, b, sum)), A = as.numeric(tapply(as.numeric(N) * ac$n / sum(ac$n), b, sum)))
  }))
  r <- tapply(x$K, x$bin, sum, na.rm = TRUE) / tapply(x$A, x$bin, sum, na.rm = TRUE)
  r[BIN_LABELS]
}

one_admin <- function(x, f_inf) {
  no <- x$group == "on-form, parent: no"
  f_un <- (tapply(x$K[no], x$bin[no], sum) / tapply(x$A[no], x$bin[no], sum))[BIN_LABELS]
  f_un[!is.finite(f_un)] <- 0
  est <- function(f) calibrated_richness(x$K, x$group, f[as.character(x$bin)] * x$A)
  # the same within each band of the lemma's frequency, summed: what Chao1 misses among
  # rare ticked lemmas is applied to rare off-form lemmas (overall factor where a band
  # has no ticked lemma with a token)
  est_b <- function(f) {
    all <- est(f)
    sum(vapply(BIN_LABELS, function(b) {
      k <- x$bin == b
      e <- calibrated_richness(x$K[k], x$group[k], (f[as.character(x$bin)] * x$A)[k])
      if (is.na(e[["factor"]])) e[["off_raw"]] * all[["factor"]] else e[["off"]]
    }, 0))
  }
  # a given share of the accepted tokens false, spread like other speakers' tokens
  share <- function(q) calibrated_richness(x$K, x$group, q * sum(x$K) * x$A / sum(x$A))[["off"]]
  hc <- function(sg) checked_richness(x$K, x$group, HC[[sg]])[["off"]]
  zero <- c("0-49" = 0, "50-199" = 0, "200+" = 0)
  e0 <- est(zero); tick <- x$group == "on-form, parent: yes"; off <- x$group == "off-form"
  rare <- x$bin == "0-49"
  data.frame(child = x$child[1], age = x$age[1], band = x$band[1], score = x$score[1], tokens = sum(x$K),
             heard2 = sum(x$K[off] >= 2), on_heard2 = sum(x$K[!off] >= 2), ticked_heard2 = sum(x$K[tick] >= 2),
             rate_ticked = 100 * sum(x$K[tick]) / sum(x$A[tick]), rate_unticked = 100 * sum(x$K[no]) / sum(x$A[no]),
             rate_off = 100 * sum(x$K[off]) / sum(x$A[off]), factor = e0[["factor"]],
             factor_rare = calibrated_richness(x$K[rare], x$group[rare])[["factor"]], ticked_rare = sum(tick & rare),
             none = e0[["off"]], infant = est(f_inf)[["off"]], unticked = est(f_un)[["off"]],
             none_banded = est_b(zero), infant_banded = est_b(f_inf),
             infant_share = sum(f_inf[as.character(x$bin)] * x$A) / sum(x$K),
             s07 = share(0.07), s13 = share(0.13), s29 = share(0.29), s50 = share(0.50),
             hc_all = hc("all"), hc_low = hc("low"), hc_high = hc("high"),
             hc_strict = hc("strict"), hc_lenient = hc("lenient"),
             split = split_half(x$K[off]) * sum(tick) / split_half(x$K[tick]))
}
# hand check of lemmas with one or two accepted tokens (6 children in single-child homes,
# 3 lowest and 3 highest scoring; aggregates in data/handcheck_units.csv): share of lemmas
# seen once that the child said, and of lemmas seen twice with any and with both tokens said
hcu <- read.csv("data/handcheck_units.csv")
hc_rates <- function(u) {
  r <- function(g, k, col) sum(u[[col]][u$lemma_group == g & u$lemma_tokens == k]) / sum(u$units[u$lemma_group == g & u$lemma_tokens == k])
  rbind(tick = c(p1 = r("tick", 1, "any_a"), any2 = r("tick", 2, "any_a"), all2 = r("tick", 2, "all_a")),
        off = c(p1 = r("off", 1, "any_a"), any2 = r("off", 2, "any_a"), all2 = r("off", 2, "all_a")))
}
HC <- list(all = hc_rates(hcu), low = hc_rates(hcu[hcu$score_group == "low", ]), high = hc_rates(hcu[hcu$score_group == "high", ]))
# coder disagreement: the share said is 64% if both coders must agree and 84% if either
# will do, against 75% from the main sheet; scale every rate by those ratios (cap 1)
HC$strict <- HC$all * 64 / 75; HC$lenient <- pmin(HC$all * 84 / 75, 1)
print(lapply(HC, round, 2))
adm <- split(d, paste(d$child, d$age))
VERS <- c("heard2", "none", "infant", "unticked", "none_banded", "infant_banded", "split", "s07", "s13", "s29", "s50", "hc_all", "hc_low", "hc_high", "hc_strict", "hc_lenient")
rows <- list(); fig_rows <- NULL
for (g in c("one child", "other children", "not known", "all")) {
  ks <- if (g == "all") kids else kids[home == g]
  if (!length(ks)) next
  f_inf <- infant_rate(ks)
  r <- do.call(rbind, lapply(adm[vapply(adm, function(x) x$child[1] %in% ks, TRUE)], one_admin, f_inf = f_inf))
  r <- r[r$tokens >= MIN_TOKENS & r$score >= MIN_TICKED & is.finite(r$none), ]
  for (b in BANDS) {
    x <- r[r$band == b, ]
    if (length(unique(x$child)) < 3) next
    cl <- unique(x$child)
    boot <- replicate(1000, { w <- table(sample(cl, replace = TRUE)); ww <- as.numeric(w[as.character(x$child)]); ww[is.na(ww)] <- 0
      vapply(VERS, function(v) sum(ww * x[[v]]) / sum(ww), 0) })
    row <- data.frame(home = g, score_band = b, children = length(cl), administrations = nrow(x),
                      mean_ticked = round(mean(x$score)), median_tokens = round(stats::median(x$tokens)),
                      factor = round(mean(x$factor), 2), factor_rare = round(mean(x$factor_rare, na.rm = TRUE), 2),
                      ticked_rare = round(mean(x$ticked_rare)), on_heard2 = round(mean(x$on_heard2)),
                      ticked_heard2 = round(mean(x$ticked_heard2)), rate_ticked = round(mean(x$rate_ticked), 2),
                      rate_unticked = round(mean(x$rate_unticked[is.finite(x$rate_unticked)]), 2), rate_off = round(mean(x$rate_off), 2),
                      infant_share = round(mean(x$infant_share), 2))
    for (v in VERS) {
      row[[v]] <- round(mean(x[[v]]))
      row[[paste0(v, "_lo")]] <- round(stats::quantile(boot[v, ], 0.05)); row[[paste0(v, "_hi")]] <- round(stats::quantile(boot[v, ], 0.95))
    }
    rows[[length(rows) + 1]] <- row
  }
  if (g == "one child") cat("infant false tokens per 100 other-speaker tokens, by band of the lemma's frequency:", round(100 * f_inf, 2), "\n")
}
tab <- do.call(rbind, rows); rownames(tab) <- NULL
write.csv(tab, out, row.names = FALSE)
print(tab[c("home", "score_band", "children", "administrations", "mean_ticked", "on_heard2", "ticked_heard2", "rate_ticked", "rate_unticked", "rate_off")], row.names = FALSE)
print(tab[c("home", "score_band", "mean_ticked", "factor", "factor_rare", VERS)], row.names = FALSE)

# figure: single-child homes
s <- tab[tab$home == "one child", ]
LAB <- c(none = "every accepted token real", s07 = "7% of tokens false (earlier check, these homes)",
         hc_all = "rare tokens thinned by the hand check", s29 = "29% of tokens false", heard2 = "Counted: 2+ tokens so far")
long <- do.call(rbind, lapply(names(LAB), function(v) data.frame(x = s$mean_ticked, y = s[[v]], lo = s[[paste0(v, "_lo")]], hi = s[[paste0(v, "_hi")]], src = LAB[[v]])))
long$src <- factor(long$src, c(LAB, "Model table"))
checks <- data.frame(x = c(50, 300, 50, 300, 630), y = c(11, 164, 6, 186, 1216),
                     src = rep(c("Speechome child", "Mayor & Plunkett"), c(2, 3)))
fig <- ggplot(long, aes(x, y, colour = src)) +
  geom_linerange(aes(ymin = lo, ymax = hi), alpha = 0.45) + geom_line() + geom_point(size = 2) +
  geom_point(data = checks, aes(shape = src), colour = "black", size = 2.8, stroke = 1) +
  scale_colour_manual(values = c(stats::setNames(c("#08306B", "#2171B5", "#D95F02", "#9ECAE1", "grey50"), LAB), "Model table" = "black"),
                      name = "Richness estimate, by what is\nassumed about false tokens", drop = FALSE) +
  scale_shape_manual(values = c("Speechome child" = 4, "Mayor & Plunkett" = 2), name = "Outside checks") +
  labs(title = "Off-form lemmas by checklist score, single-child homes",
       subtitle = "From each child's own token counts, calibrated on the ticked lemmas; bars are 90% intervals over children",
       x = "On-form lemmas ticked (band mean)", y = "Off-form lemmas",
       caption = "Drafted with Claude Fable 5.2 and Claude Opus 5.5; not yet reviewed by a human.") +
  theme_minimal(base_size = 12) + theme(panel.grid.minor = element_blank())
if (nzchar(Sys.getenv("LEMMA_TABLE"))) {
  tb <- read.csv(Sys.getenv("LEMMA_TABLE"))
  fig <- fig + geom_line(data = data.frame(x = tb$on_form_lemmas, y = tb$off, src = factor("Model table", levels(long$src))), linewidth = 0.8)
}
png_out <- sub("\\.csv$", ".png", sub("^results/", "figs/", out))
dir.create("figs", showWarnings = FALSE)
ggsave(png_out, fig, width = 9, height = 5.5, dpi = 130)
cat("wrote", out, "and", png_out, "\n")

# comparison with a fit's per-child totals at the last CDI, from the fit's own tables
if (nzchar(Sys.getenv("LEMMA_CHILDREN"))) {
  x <- readRDS(Sys.getenv("LEMMA_CHILDREN"))
  cmp <- do.call(rbind, lapply(x$tables, function(t) {
    grp <- ifelse(!t$on_form, "off-form", ifelse(is.na(t$produces), NA, ifelse(t$produces, "on-form, parent: yes", "on-form, parent: no")))
    k <- !is.na(grp); e <- calibrated_richness(t$K[k], grp[k])   # one factor: the tables carry no exposure
    data.frame(ticked = e[["ticked"]], tokens = sum(t$K), richness = e[["off"]], model = sum(t$post[!t$on_form]))
  }))
  cmp <- cmp[cmp$tokens >= MIN_TOKENS, ]; cmp$ratio <- cmp$richness / cmp$model
  cmp$group <- cut(cmp$ticked, c(-1, 300, 550, 700), labels = c("300 or fewer ticked", "301-550", "551+"))
  cat("\nrichness (every token real) over the fit's off-form total, children with", MIN_TOKENS, "+ tokens:\n")
  print(do.call(rbind, lapply(split(cmp, cmp$group), function(z) data.frame(children = nrow(z), ratio_min = round(min(z$ratio), 2),
    ratio_median = round(stats::median(z$ratio), 2), ratio_max = round(max(z$ratio), 2), mean_richness = round(mean(z$richness)), mean_model = round(mean(z$model))))))
}
