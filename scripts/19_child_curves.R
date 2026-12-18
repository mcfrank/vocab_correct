# Per-child vocabulary curves against age: the checklist alone, the model, and the
# transcripts. A visual check of where the off-form estimate comes from.
#
#   Rscript scripts/19_child_curves.R <real_summary.rds> <export dir> [out png]
#
# One line per child, no labels, linear axes. Three panels:
#   1 checklist: on-form lemmas the parent ticked, at each administration
#   2 model: all lemmas known, on-form (from each child's fitted ability curve) plus
#     off-form (the child's ability read through the fit's table)
#   3 off-form against on-form: the fit's table (posterior median and 90% band), the same
#     curve with every lemma at its median difficulty (dashed), each child's transcripts
#     count (off-form lemmas with 2+ accepted tokens so far) against the ticked count at
#     each administration, and the outside checks
# The table averages over what is not known about each lemma's difficulty; the dashed
# curve does not, and undercounts (a sum of probabilities at median difficulties is below
# the median of the sum). The gap between the two is the part of the table that comes
# from lemmas the data say little about.
# A second file, <out>_stack.png, splits the modelled vocabulary of the children with most
# tokens into on-form, off-form with transcript tokens, and off-form without.
# Model curves run from a child's first transcript month or CDI to a month after the last
# CDI, the end of the months the fit used.
# Colour is the home type when <export dir>/child_flags.csv exists. The figure shows real
# children: write it under figs/children/ (git-ignored), not into the repository.
# Drafted with Claude Fable 5.2; not yet reviewed by a human.

suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
for (f in c("lexicon.R", "simulate.R", "model_data.R", "babyview_data.R", "recover.R",
            "fit_lemma.R", "predictors.R", "counts.R", "child_panels.R")) {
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
  ages <- seq(min(c(mo, cdi[[i]]$age)), max(cdi[[i]]$age) + 1)   # the fit's window ends a month after the last CDI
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

# panel 3: the model's curve, and each administration's ticked count against the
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
# Mayor & Plunkett at raw 50 / 300 / 630 put on the lemma scale (48 / 289 / 592; pooled fit, export v6)
checks <- data.frame(on = c(50, 300, 48, 289, 592), off = c(11, 164, 6, 186, 1216),
                     src = rep(c("Speechome child", "Mayor & Plunkett"), c(2, 3)))

cols <- c("one child" = "#0072B2", "other children" = "#D55E00", "not known" = "grey55")
base <- theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 12))
note <- "Real children; not for the repository. Drafted with Claude Fable 5.2; not yet reviewed by a human."
tag <- sprintf("fit %s (%d children)", basename(dirname(args[1])), length(kids))
model$total <- model$on + model$off
lines <- function(d, y, title, ylab, pts = FALSE) {
  g <- ggplot(d, aes(age, .data[[y]], group = child, colour = home)) +
    geom_line(alpha = 0.7, linewidth = 0.5) +
    scale_colour_manual(values = cols, name = "Home") +
    labs(title = title, x = "Age (months)", y = ylab) + base
  if (pts) g <- g + geom_point(size = 0.9, alpha = 0.7, show.legend = FALSE)
  g
}
g3 <- ggplot() +
  geom_ribbon(data = tab, aes(on, ymin = lo, ymax = hi), fill = "grey80", alpha = 0.6) +
  geom_line(data = tab, aes(on, off), colour = "black", linewidth = 0.8) +
  geom_line(data = curve[curve$on >= 1 & curve$on <= 640, ], aes(on, off), colour = "black",
            linewidth = 0.5, linetype = "dashed") +
  geom_point(data = pts, aes(on, off, colour = home), size = 1.3, alpha = 0.75, show.legend = FALSE) +
  geom_point(data = checks, aes(on, off, shape = src), size = 2.6, stroke = 1) +
  scale_shape_manual(values = c("Speechome child" = 4, "Mayor & Plunkett" = 2), name = "Outside checks") +
  scale_colour_manual(values = cols) +
  labs(title = "3  Off-form against on-form",
       subtitle = "Table (line, 90% band), median difficulties (dashed),\ntranscripts: off-form lemmas with 2+ tokens so far (dots)",
       x = "On-form lemmas (ticked, or known in the model)", y = "Off-form lemmas") + base
fig <- lines(cdi, "n", "1  Checklist: on-form lemmas ticked", "Lemmas", pts = TRUE) +
  lines(model, "total", "2  Model: all lemmas known (on-form + off-form)", "Lemmas") + g3 +
  plot_layout(guides = "collect") +
  plot_annotation(title = paste("Per-child curves,", tag), caption = note)
dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
ggsave(out, fig, width = 16, height = 5.6, dpi = 130)
cat("wrote", out, "\n")

# Stacked areas for the children with most accepted tokens (and 3+ administrations): the
# model's vocabulary at each age split into on-form lemmas, off-form lemmas with 2+
# accepted tokens so far, and off-form lemmas with no such evidence. The middle region is
# a count from the transcripts, capped at the model's off-form total; some of those
# lemmas rest on false tokens, so it is not a subset of what the child knows.
n_stack <- 6
tok <- sapply(seq_along(kids), function(i) sum(bv$child_counts$n[bv$child_counts$child_id == kids[i]]))
tok[table(factor(cdi$child, seq_along(kids))) < 3] <- -1
dense <- order(-tok)[seq_len(min(n_stack, sum(tok >= 0)))]
REG <- c("Off-form, no tokens (model only)", "Off-form, 2+ tokens so far", "On-form")
stack <- local({ capped <<- 0; do.call(rbind, lapply(seq_along(dense), function(j) {
  m <- model[model$child == dense[j], ]; s <- seen[seen$child == dense[j], ]
  so <- sapply(m$age, function(a) if (any(s$age <= a)) s$off[max(which(s$age <= a))] else 0)
  capped <<- capped + sum(so > m$off)
  so <- pmin(so, m$off)
  data.frame(panel = sprintf("Child %s (%s)", LETTERS[j], home[dense[j]]), age = m$age,
             region = factor(rep(REG, each = nrow(m)), REG), n = c(m$off - so, so, m$on))
})) })
ticks <- do.call(rbind, lapply(seq_along(dense), function(j) {
  transform(cdi[cdi$child == dense[j], c("age", "n")], panel = sprintf("Child %s (%s)", LETTERS[j], home[dense[j]]))
}))
gs <- ggplot(stack, aes(age, n)) +
  geom_area(aes(fill = region), colour = "white", linewidth = 0.3) +
  geom_point(data = ticks, aes(shape = "Checklist: on-form lemmas ticked"), size = 1.8) +
  scale_fill_manual(values = stats::setNames(c("grey78", "#D55E00", "#0072B2"), REG), name = "Model vocabulary") +
  scale_shape_manual(values = 16, name = NULL) +
  facet_wrap(~panel, scales = "free") +
  labs(title = paste("Where each child's modelled vocabulary comes from,", tag),
       subtitle = "The six children with most accepted tokens. Orange is counted from the transcripts and includes lemmas that rest on false tokens.",
       x = "Age (months)", y = "Lemmas", caption = note) + base
out_stack <- sub("\\.png$", "_stack.png", out)
ggsave(out_stack, gs, width = 14, height = 8, dpi = 130)
cat("wrote", out_stack, " child-months where the transcripts count exceeded the model's off-form total:", capped, "\n")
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
