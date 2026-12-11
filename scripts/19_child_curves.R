# Per-child vocabulary curves against age: the checklist alone, the model, and the
# transcripts. A visual check of where the off-form estimate comes from.
#
#   Rscript scripts/19_child_curves.R <real_summary.rds> <export dir> [out png]
#
# One line per child, no labels. Six panels:
#   1 checklist: on-form lemmas the parent ticked, at each administration
#   2 model: on-form lemmas known (from each child's fitted ability curve)
#   3 transcripts: on-form lemmas with 2+ accepted tokens so far (running count)
#   4 model: off-form lemmas known, each child's ability read through the fit's table
#   5 transcripts: off-form lemmas with 2+ accepted tokens so far
#   6 off-form against on-form: the fit's table (posterior median and 90% band), the same
#     curve with every lemma at its median difficulty (dashed), each child's transcripts
#     count against the ticked count at each administration, and the outside checks
# The table averages over what is not known about each lemma's difficulty; the dashed
# curve does not, and undercounts (a sum of probabilities at median difficulties is below
# the median of the sum). The gap between the two is the part of the table that comes
# from lemmas the data say little about.
# Colour is the home type when <export dir>/child_flags.csv exists. The figure shows real
# children: write it under figs/children/ (git-ignored), not into the repository.
# Drafted with Claude Fable 5.2; not yet reviewed by a human.

suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
for (f in c("lexicon.R", "simulate.R", "model_data.R", "babyview_data.R", "recover.R",
            "fit_lemma.R", "counts.R", "child_panels.R")) {
  source(file.path("R", f))
}
args <- commandArgs(trailingOnly = TRUE)
res <- readRDS(args[1]); bv_dir <- args[2]
out <- if (length(args) >= 3) args[3] else "figs/children/child_curves.png"
dat <- lemma_data_of(res, bv_dir)
st <- dat$st; p <- lemma_point(res); kids <- dat$sd$info$kids; lexm <- dat$sd$info$lexm
bv <- load_babyview(bv_dir, lexm,
                    read.csv("data/childes_form_stem.csv", na.strings = NULL),
                    read.csv("data-raw/cdi_item_overrides.csv", na.strings = NULL),
                    child_n = res$child_n)
home <- rep("not known", length(kids))
ff <- file.path(bv_dir, "child_flags.csv")
if (file.exists(ff)) {
  fl <- read.csv(ff)
  multi <- fl$multi_child_home[match(kids, fl$child_id)] %in% c(TRUE, 1, "True", "TRUE", "true")
  home <- ifelse(!(kids %in% fl$child_id), "not known", ifelse(multi, "other children", "one child"))
}
on_lem <- lexm$lemma[lexm$on_form]

# the fit's table: off-form lemmas at the abilities of the table's scores; between and
# beyond them the log count is taken as linear in ability
tabm <- unclass(res$table)[, sprintf("off_tab[%d]", seq_along(res$scores)), drop = FALSE]
tab <- data.frame(on = res$scores, th = st$th_score, off = apply(tabm, 2, stats::median),
                  lo = apply(tabm, 2, stats::quantile, 0.05), hi = apply(tabm, 2, stats::quantile, 0.95))
off_of <- function(th) {
  n <- nrow(tab); l <- log(tab$off)
  y <- stats::approx(tab$th, l, th, rule = 2)$y
  lo <- th < tab$th[1]; hi <- th > tab$th[n]
  y[lo] <- l[1] + (th[lo] - tab$th[1]) * (l[2] - l[1]) / (tab$th[2] - tab$th[1])
  y[hi] <- l[n] + (th[hi] - tab$th[n]) * (l[n] - l[n - 1]) / (tab$th[n] - tab$th[n - 1])
  pmin(exp(y), st$W)
}

cdi <- list(); model <- list(); seen <- list()
for (i in seq_along(kids)) {
  id <- kids[i]
  cd <- bv$cdi[bv$cdi$child_id == id, ]
  ticked <- tapply(cd$produces, cd$age_month, sum)
  cdi[[i]] <- data.frame(child = i, age = as.numeric(names(ticked)), n = as.numeric(ticked))
  cc <- bv$child_counts[bv$child_counts$child_id == id & bv$child_counts$lemma %in% lexm$lemma, ]
  mo <- sort(unique(bv$months$age_month[bv$months$child_id == id]))
  ages <- seq(min(c(mo, cdi[[i]]$age)), max(c(mo, cdi[[i]]$age)))
  d <- lemma_rows(st, p, i)
  th <- p$xi[i] + p$kappa[i] * log((ages + 0.5) / st$a0)
  Fk <- stats::plogis(outer(1 / d$s, th) - d$delta / d$s)
  model[[i]] <- data.frame(child = i, age = ages, on = colSums(Fk[d$on_form, , drop = FALSE]),
                           off = off_of(th))
  run <- sapply(mo, function(a) {
    k <- tapply(cc$n[cc$age_month <= a], cc$lemma[cc$age_month <= a], sum)
    two <- names(k)[k >= 2]
    c(on = sum(two %in% on_lem), off = sum(!(two %in% on_lem)))
  })
  seen[[i]] <- data.frame(child = i, age = mo, on = run["on", ], off = run["off", ])
}
cdi <- do.call(rbind, cdi); model <- do.call(rbind, model); seen <- do.call(rbind, seen)
for (nm in c("cdi", "model", "seen")) {
  x <- get(nm); x$home <- droplevels(factor(home[x$child], c("one child", "other children", "not known"))); assign(nm, x)
}

# panel 6: the model's curve, and each administration's ticked count against the
# transcripts count at the last transcript month at or before it
th_grid <- seq(-8, 8, 0.05); d1 <- lemma_rows(st, p, 1)
curve <- data.frame(on = colSums(stats::plogis(outer(1 / d1$s[d1$on_form], th_grid) - d1$delta[d1$on_form])),
                    off = colSums(stats::plogis(outer(1 / d1$s[!d1$on_form], th_grid) -
                                                  d1$delta[!d1$on_form] / d1$s[!d1$on_form])))
pts <- do.call(rbind, lapply(seq_len(nrow(cdi)), function(r) {
  s <- seen[seen$child == cdi$child[r] & seen$age <= cdi$age[r], ]
  if (!nrow(s)) return(NULL)
  data.frame(child = cdi$child[r], home = cdi$home[r], on = cdi$n[r], off = s$off[which.max(s$age)])
}))
checks <- data.frame(on = c(50, 300, 50, 300, 630), off = c(11, 164, 6, 186, 1216),
                     src = rep(c("Speechome child", "Mayor & Plunkett"), c(2, 3)))

cols <- c("one child" = "#0072B2", "other children" = "#D55E00", "not known" = "grey55")
base <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 11))
lines <- function(d, y, title, ylab, pts = FALSE, logy = FALSE) {
  g <- ggplot(d, aes(age, .data[[y]] + logy, group = child, colour = home)) +
    geom_line(alpha = 0.7, linewidth = 0.5) +
    scale_colour_manual(values = cols, name = "Home") +
    labs(title = title, x = "Age (months)", y = ylab) + base
  if (pts) g <- g + geom_point(size = 0.9, alpha = 0.7, show.legend = FALSE)
  if (logy) g <- g + scale_y_log10()
  g
}
g6 <- ggplot() +
  geom_ribbon(data = tab, aes(on, ymin = lo + 1, ymax = hi + 1), fill = "grey80", alpha = 0.6) +
  geom_line(data = tab, aes(on, off + 1), colour = "black", linewidth = 0.8) +
  geom_line(data = curve[curve$on >= 1, ], aes(on, off + 1), colour = "black", linewidth = 0.5, linetype = "dashed") +
  geom_point(data = pts, aes(on, off + 1, colour = home), size = 1.3, alpha = 0.75, show.legend = FALSE) +
  geom_point(data = checks, aes(on, off + 1, shape = src), size = 2.6, stroke = 1) +
  scale_shape_manual(values = c("Speechome child" = 4, "Mayor & Plunkett" = 2), name = "Outside checks") +
  scale_colour_manual(values = cols) +
  scale_y_log10() +
  labs(title = "6  Off-form against on-form", subtitle = "Table (line), median difficulties (dashed), transcripts (dots)",
       x = "On-form lemmas (ticked, or known in the model)", y = "Off-form lemmas + 1 (log scale)") + base
fig <- (lines(cdi, "n", "1  Checklist: on-form lemmas ticked", "Lemmas", pts = TRUE) +
          lines(model, "on", "2  Model: on-form lemmas known", "Lemmas") +
          lines(seen, "on", "3  Transcripts: on-form lemmas with 2+ tokens so far", "Lemmas")) /
  (lines(model, "off", "4  Model: off-form lemmas known", "Lemmas + 1 (log scale)", logy = TRUE) +
     lines(seen, "off", "5  Transcripts: off-form lemmas with 2+ tokens so far", "Lemmas + 1 (log scale)", logy = TRUE) +
     g6) +
  plot_layout(guides = "collect") +
  plot_annotation(title = sprintf("Per-child curves, fit %s (%d children)", res$tag %||% basename(dirname(args[1])), length(kids)),
                  caption = "Real children; not for the repository. Drafted with Claude Fable 5.2; not yet reviewed by a human.")
dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
ggsave(out, fig, width = 15, height = 8.5, dpi = 130)
cat("wrote", out, "\n")
# pooled read-out for the log: the model's off-form count and the transcripts count where the
# ticked count is 50 or under
pts$band <- cut(pts$on, c(-1, 50, 150, 400, 700), labels = c("50 or under", "51 to 150", "151 to 400", "over 400"))
cat("administrations with a transcript month before them, by ticked count and home: number, children, and the\n",
    "median and quartiles of off-form lemmas with 2+ tokens so far\n")
print(do.call(rbind, lapply(split(pts, list(pts$band, pts$home), drop = TRUE), function(d) {
  data.frame(ticked = d$band[1], home = d$home[1], administrations = nrow(d), children = length(unique(d$child)),
             q25 = stats::quantile(d$off, 0.25), median = stats::median(d$off), q75 = stats::quantile(d$off, 0.75))
})), row.names = FALSE)
at <- function(x) round(sapply(c(50, 300, 630), function(o) stats::approx(curve$on, curve$off, o)$y))
cat("off-form lemmas at 50 / 300 / 630 on-form: table", round(tab$off[match(c(50, 300, 630), tab$on)]),
    " at median difficulties", at(), "\n")
