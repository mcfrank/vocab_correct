# One child at a time: what the data say about each lemma and what the model
# (stan/vocab_lemma_conv.stan) concludes. Needs R/counts.R.

#' The model's parameters as a list, from a named vector of values.
#'
#' @param x named numeric vector with Stan's names ("xi[1]", "s_off", "z_off[3]", ...):
#'   one posterior draw, or a set of point values
lemma_pars <- function(x) {
  vec <- function(name) unname(x[startsWith(names(x), paste0(name, "["))])
  c(lapply(c(xi = "xi", kappa = "kappa", u = "u", v = "v", a_off = "a_off",
             beta_off = "beta_off", h_raw = "h_raw", c_raw = "c_raw", z_off = "z_off",
             psi_on = "psi_raw_on", psi_off = "psi_raw_off"), vec),
    as.list(x[c("tau_off", "s_off", "sigma_psi", "f0", "f1", "r0", "r1", "b", "alpha_f",
                "alpha_r", "e0", "e1")]),
    list(g_aoa = if ("g_aoa" %in% names(x)) x[["g_aoa"]] else 0, g_off = vec("g_off"),
         rho = if ("rho" %in% names(x)) x[["rho"]] else 0))
}

#' Point values of the parameters, from the summary of a fit.
#'
#' Posterior medians of the scalars and child effects, posterior means of the word
#' effects. Probabilities computed from these are plug-in values, not posterior means,
#' and they undercount: a lemma's difficulty is uncertain, the probability of knowing a
#' hard lemma is convex in it, and the plug-in drops that uncertainty. In a simulated
#' fit the plug-in off-form totals were 20% below the truth. Use `child_posterior()`.
#'
#' @param res a `<tag>_summary.rds` list (output of scripts/10_fit_lemma.R)
lemma_point <- function(res) {
  lemma_pars(c(stats::setNames(res$scalars$median, res$scalars$variable),
               stats::setNames(res$children$median, res$children$variable),
               res$z_off, res$psi_raw_on, res$psi_raw_off))
}

#' One child's lemmas as the model sees them, on-form first then off-form, in the order
#' of `st`: `on_form`, `cls`, `pA` (adult share), `delta` (difficulty), `s` (child-by-word
#' spread) and `ef` (the lemma's factor on the false-token rate).
lemma_rows <- function(st, p, i) {
  C <- st$C
  data.frame(
    on_form = rep(c(TRUE, FALSE), c(st$J, st$W)),
    cls = c(st$cls_on, st$cls_off), pA = c(st$pA_on[i, ], st$pA_off[i, ]),
    delta = c(st$delta_on,
              p$a_off[st$cls_off] + p$beta_off[st$cls_off] * st$rar_off + p$tau_off * p$z_off +
                (if (is.null(st$x_off)) 0 else p$g_aoa * st$x_off) +
                (if (length(p$g_off)) drop(st$X_off %*% p$g_off) else 0)),
    s = rep(c(1, p$s_off), c(st$J, st$W)),
    ef = c(exp(c(0, p$h_raw[seq_len(C - 1)])[st$cls_on] + p$sigma_psi * p$psi_on),
           exp(p$h_raw[C - 1 + st$cls_off] + p$sigma_psi * p$psi_off)))
}

#' What the model expects of one child in a set of months, lemma by lemma.
#'
#' For months the fit did not use (a hold-out) or did. Knowledge is taken from the child's
#' ability and the lemma's difficulty alone, not from the child's tokens of the lemma.
#'
#' @param st,p,i as for `child_lemma_table()`
#' @param ages the months
#' @param N other speakers' lexicon tokens in each of them
#' @return `lemma_rows()` plus `lam0` (expected false tokens), `lam1` (expected real
#'   tokens), `known` (probability the lemma is known, weighted by the months' real-token
#'   rates), and the probability of two or more tokens from false tokens alone (`two0`)
#'   and from both streams (`two`)
months_prediction <- function(st, p, i, ages, N) {
  d <- lemma_rows(st, p, i)
  agc <- (ages - 24) / 6
  th <- p$xi[i] + p$kappa[i] * log((ages + 0.5) / st$a0)
  d$lam0 <- d$pA * d$ef * sum(N * exp(p$f0 + p$f1 * agc + p$u[i]))
  rate <- N * exp(p$r0 + p$r1 * agc + p$v[i])
  cw <- st$p0 * exp(c(0, p$c_raw)[d$cls]) * (d$pA / st$p0)^p$b
  Fk <- stats::plogis(outer(1 / d$s, th) - d$delta / d$s)
  d$lam1 <- cw * as.numeric(Fk %*% rate)
  d$known <- as.numeric(Fk %*% rate) / sum(rate)
  m <- sapply(0:1, function(n) stats::dnbinom(n, size = p$alpha_f, mu = d$lam0))
  r <- sapply(0:1, function(n) stats::dnbinom(n, size = p$alpha_r, mu = cw * sum(rate)))
  d$two0 <- 1 - m[, 1] - m[, 2]
  d$two <- 1 - (1 - d$known) * (m[, 1] + m[, 2]) -
    d$known * (m[, 1] * (r[, 1] + r[, 2]) + m[, 2] * r[, 1])
  d
}

#' One child's lemmas: the data, and the probability that each is known.
#'
#' For every lemma the model sums over the month the child first produced it. This
#' returns, at one grid month, the probability that the lemma is known by then: from the
#' child's ability and the lemma's difficulty alone (`prior`), and given also the
#' child's tokens of the lemma and, for on-form lemmas, the CDI answers (`post`).
#'
#' @param st output of `make_lemma_data()`
#' @param p output of `lemma_pars()`: one posterior draw (or `lemma_point()`)
#' @param i which child (row of `st`)
#' @param k grid month at which knowledge is evaluated; default: the last CDI
#' @param thin_from as in `two_stream_lpmf()`
#' @param detail also return, as attributes, `onset` (lemmas x candidate onsets: each
#'   onset's probability given the tokens and CDI answers; the last column is "not by the
#'   end of the grid") and `lam1` (expected real tokens under each onset)
#' @return data frame, on-form lemmas first then off-form, in the order of `st`:
#'   `on_form`, `cls`, `pA` (adult share), `K` (child-labelled tokens in the window),
#'   `lam0` (expected false tokens), `asked` and `produces` (CDI at grid month `k`),
#'   `prior`, `post`. Attributes: `age`, `k`.
child_lemma_table <- function(st, p, i, k = NULL, thin_from = 100, detail = FALSE) {
  g <- st$G[i]; g1 <- g + 1
  ages <- st$age[i, seq_len(g)]
  th <- p$xi[i] + p$kappa[i] * log((ages + 0.5) / st$a0)
  N <- st$N[i, seq_len(g)]; agc <- (ages - 24) / 6
  Fsum <- sum(N * exp(p$f0 + p$f1 * agc + p$u[i]))
  R <- c(rev(cumsum(rev(N * exp(p$r0 + p$r1 * agc + p$v[i])))), 0)
  cc <- c(0, p$c_raw)

  # CDI answers at each administration: "yes" answers given at grid month m are counted
  # in column k of yk1 for every k <= m.
  yes <- st$yk1[[i]][, seq_len(g), drop = FALSE] - st$yk1[[i]][, 2:g1, drop = FALSE]
  no <- st$yk0[[i]][, seq_len(g), drop = FALSE] - st$yk0[[i]][, 2:g1, drop = FALSE]
  admins <- which(colSums(yes + no) > 0)
  if (is.null(k)) k <- max(admins)
  rho <- if (is.null(p$rho) || !length(p$rho)) 0 else p$rho
  if (rho == 0 || is.null(st$tk)) {
    ll_cdi <- (st$yk1[[i]] * log1p(-p$e1) + st$yk0[[i]] * log(p$e1) +
                 st$yu1[[i]] * log(p$e0) + st$yu0[[i]] * log1p(-p$e0))[, seq_len(g1), drop = FALSE]
  } else {                                     # misses fade with months since onset
    K1 <- st$kp[[i]][, seq_len(g1), drop = FALSE]
    Mi <- p$e1 * exp(-rho * st$dm[[i]][, seq_len(g1), drop = FALSE])
    ll_cdi <- st$tk[[i]] %*% (K1 * log1p(-Mi) + (1 - K1) * log(p$e0)) +
      st$tu[[i]] %*% (K1 * log(Mi) + (1 - K1) * log1p(-p$e0))
  }

  K_off <- integer(st$W)
  if (st$pe[i] >= st$ps[i]) {
    idx <- st$ps[i]:st$pe[i]
    K_off[st$p_lem[idx]] <- st$p_K[idx]
  }
  d <- lemma_rows(st, p, i)
  n_on <- st$J
  d$K <- c(st$K_on[i, ], K_off)
  d$asked <- c((yes + no)[, k] > 0, rep(FALSE, st$W))
  d$produces <- c(yes[, k] > 0, rep(FALSE, st$W))
  d$lam0 <- Fsum * d$pA * d$ef + 1e-12
  cw <- st$p0 * exp(cc[d$cls]) * (d$pA / st$p0)^p$b

  # rows: lemmas; columns: grid months (Fk) or candidate onsets (q, ll)
  Fk <- stats::plogis(outer(1 / d$s, th) - d$delta / d$s)
  q <- cbind(Fk[, 1], Fk[, -1, drop = FALSE] - Fk[, -g, drop = FALSE], 1 - Fk[, g])
  lam1 <- outer(cw, R)
  ll <- -p$alpha_f * log1p(d$lam0 / p$alpha_f) - p$alpha_r * log1p(lam1 / p$alpha_r)   # K = 0
  for (w in which(d$K > 0)) {
    ll[w, ] <- two_stream_lpmf(d$K[w], d$lam0[w], lam1[w, ], p$alpha_f, p$alpha_r, thin_from)
  }
  ll[seq_len(n_on), ] <- ll[seq_len(n_on), ] + ll_cdi
  pr <- q * exp(ll - apply(ll, 1, max))
  d$prior <- Fk[, k]
  d$post <- rowSums(pr[, seq_len(k), drop = FALSE]) / rowSums(pr)
  d$produces[!d$asked] <- NA
  out <- structure(d[c("on_form", "cls", "pA", "K", "lam0", "asked", "produces", "prior", "post")],
                   age = ages[k], k = k)
  if (detail) {
    attr(out, "onset") <- pr / rowSums(pr)
    attr(out, "lam1") <- lam1
  }
  out
}

#' Posterior means of `child_lemma_table()` over draws.
#'
#' @param draws matrix of posterior draws (rows) with Stan's variable names as column
#'   names; a hundred or so, evenly thinned, is enough
#' @param children which children
#' @return list with one data frame per child, as from `child_lemma_table()`, with
#'   `lam0`, `prior` and `post` averaged over the draws
child_posterior <- function(st, draws, children = seq_len(st$I), thin_from = 100) {
  avg <- c("lam0", "prior", "post")
  out <- vector("list", length(children))
  for (r in seq_len(nrow(draws))) {
    p <- lemma_pars(stats::setNames(as.numeric(draws[r, ]), colnames(draws)))
    for (n in seq_along(children)) {
      d <- child_lemma_table(st, p, children[n], thin_from = thin_from)
      if (r == 1) out[[n]] <- d else out[[n]][avg] <- out[[n]][avg] + d[avg]
    }
  }
  lapply(out, function(d) { d[avg] <- d[avg] / nrow(draws); d })
}

# Rows of the lexicon in the order of `child_lemma_table()`: on-form, then off-form.
lemma_order <- function(sd, st) {
  lx <- sd$info$lexm
  c(which(lx$on_form)[st$on_keep], which(!lx$on_form)[st$off_keep])
}

#' Rebuild the data of a fit from its summary, as scripts/10_fit_lemma.R built them.
#'
#' Needs the functions of R/lexicon.R, simulate.R, model_data.R, babyview_data.R,
#' recover.R and fit_lemma.R, and the working directory at the repository root.
#'
#' @param res a `<tag>_summary.rds` list
#' @param bv_dir the export directory (for a simulated fit, the one its design came from)
#' @return list: `st` (the Stan data), `sd`, `lemmas` (the lemma strings in the order of
#'   `child_lemma_table()`), and for a simulated fit `known(i, age)`: which of them child
#'   `i` truly knows at `age`
lemma_data_of <- function(res, bv_dir) {
  lexm <- prep_lexicon(utils::read.csv("data/lexicon.csv"), utils::read.csv("data/on_form_delta.csv"))
  merges <- if (!is.null(res$merges_file) && nzchar(res$merges_file)) utils::read.csv(res$merges_file) else NULL
  if (!is.null(merges)) lexm <- merge_lexicon(lexm, merges)
  preds <- NULL                                                        # needs R/predictors.R
  if (!is.null(res$predictors_file) && nzchar(res$predictors_file)) {
    lexm <- add_predictors(lexm, utils::read.csv(res$predictors_file), utils::read.csv("data/lexicon.csv"))
    preds <- res$predictors
  }
  prior <- c(rho0_mean = 0, rho0_sd = 1, rho1_mean = 0, rho1_sd = 1)   # unused
  n_off <- if (res$dims$W < sum(!lexm$on_form)) res$dims$W else NULL
  n_on <- if (res$dims$J < sum(lexm$on_form)) res$dims$J else NULL
  known <- NULL
  min_age <- if (is.null(res$min_age)) 17 else res$min_age           # older summaries
  null_max_age <- if (is.null(res$null_max_age)) 11 else res$null_max_age
  if (!is.null(res$truth)) {
    s <- simulate_rates(load_design_rates(bv_dir), lexm, res$truth$par,
                        seed = as.integer(sub("sim", "", res$tag)), null_max_age = null_max_age)
    sd <- make_stan_data(lexm, s$months, s$cdi, s$child_counts, s$adult_counts, prior,
                         other_months = s$other_months, min_age = min_age,
                         null_max_age = null_max_age)
    st <- make_lemma_data(sd, n_off = n_off, n_on = n_on, predictors = preds)
    if (isTRUE(res$true_pA)) st <- use_true_pA(st, sd, s$truth$pA)
    lx <- sd$info$lexm
    ord <- lemma_order(sd, st)
    par <- res$truth$par; tc <- res$truth$children
    known <- function(i, age) {
      tc$xi[i] + tc$kappa[i] * log((age + 0.5) / par$a0) - s$truth$delta[ord] >=
        ifelse(lx$on_form[ord], 1, par$s_off) * s$truth$eps[i, ord]
    }
  } else {
    bv <- load_babyview(bv_dir, lexm,
                        utils::read.csv("data/childes_form_stem.csv", na.strings = NULL),
                        utils::read.csv("data-raw/cdi_item_overrides.csv", na.strings = NULL),
                        child_n = if (is.null(res$child_n)) "n" else res$child_n, merges = merges)
    if (!is.null(res$kids_file) && nzchar(res$kids_file)) {
      bv <- subset_children(bv, readLines(res$kids_file))
    }
    end_age <- NULL
    if (!is.null(res$max_score) && nzchar(res$max_score)) {             # the fit's CDI cap
      cp <- cap_administrations(bv, lexm, as.numeric(res$max_score)); bv <- cp$bv; end_age <- cp$end_age
    }
    mt <- utils::read.csv(file.path(bv_dir, "month_totals.csv"))
    other <- data.frame(child_id = mt$child_id, age_month = mt$age_month,
                        n_tokens = mt$n_other_lexicon)
    sd <- make_stan_data(lexm, bv$months, bv$cdi, bv$child_counts, bv$adult_counts, prior,
                         other_months = other, min_age = min_age, null_max_age = null_max_age, end_age = end_age)
    st <- make_lemma_data(sd, n_off = n_off, n_on = n_on, predictors = preds)
  }
  stopifnot(identical(st$off_keep, res$off_keep), st$I == res$dims$I)   # the fit's own data
  list(st = st, sd = sd, lemmas = sd$info$lexm$lemma[lemma_order(sd, st)], known = known)
}

#' Four stacked panels for one child, lemmas ordered by adult share.
#'
#' Every lemma has the same width, so in the bottom panel the area under the bars is the
#' expected number of lemmas known.
#'
#' @param d output of `child_lemma_table()`; an optional logical column `known` (the
#'   truth, for simulated data) is drawn as a rug above the bottom panel; an optional
#'   column `lemma` gives word labels
#' @param title text for the top of the figure
#' @param n_label with a `lemma` column: how many off-form lemmas to name in panel 3
#'   (the ones with most tokens) and in panel 4 (the ones most probably known)
#' @return a patchwork object
plot_child_panels <- function(d, title = NULL, n_label = 12) {
  age <- attr(d, "age")
  d <- d[order(-d$pA), ]
  d$rank <- seq_len(nrow(d))
  d$form <- factor(ifelse(d$on_form, "on the CDI form", "off the form"),
                   c("on the CDI form", "off the form"))
  cols <- c("on the CDI form" = "#0072B2", "off the form" = "#D55E00")
  tot <- sum(d$K)
  d$share <- d$K / tot
  ylim <- range(c(d$pA, d$share[d$K > 0], 0.5 / tot))
  lw <- 0.2
  base <- ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major.x = ggplot2::element_blank(),
                   plot.title = ggplot2::element_text(size = 10, face = "plain"),
                   plot.subtitle = ggplot2::element_text(size = 8, colour = "grey35"),
                   legend.position = "none", axis.title.x = ggplot2::element_blank())
  xs <- ggplot2::scale_x_continuous(expand = c(0.005, 0), limits = c(0, nrow(d) + 1),
                                    labels = scales::comma)
  ylog <- ggplot2::scale_y_log10(limits = ylim, labels = scales::label_log())
  # yend is an aesthetic so that the log scale transforms it like y
  seg <- function(data, y, yend) {
    ggplot2::geom_segment(ggplot2::aes(x = rank, xend = rank, y = {{ y }}, yend = yend,
                                       colour = form), data = data, linewidth = lw)
  }
  colour <- ggplot2::scale_colour_manual(values = cols, drop = FALSE)

  p1 <- ggplot2::ggplot(d) + seg(d, pA, yend = ylim[1]) + ylog + xs + colour + base +
    ggplot2::labs(y = "share of tokens",
                  title = "1. Speech around the child: each lemma's share of other speakers' tokens",
                  subtitle = "blue: on the CDI form; orange: off the form")

  asked <- d[d$asked, ]
  p2 <- ggplot2::ggplot(d) +
    ggplot2::geom_segment(ggplot2::aes(x = rank, xend = rank, y = 0, yend = 0.12),
                          data = asked[!asked$produces, ], colour = "grey60", linewidth = lw) +
    ggplot2::geom_segment(ggplot2::aes(x = rank, xend = rank, y = 0, yend = 1),
                          data = asked[asked$produces, ], colour = cols[[1]], linewidth = lw) +
    ggplot2::scale_y_continuous(limits = c(0, 1), breaks = c(0, 1)) + xs + base +
    ggplot2::labs(y = "checked",
                  title = sprintf("2. CDI at %g months: %d of %d lemmas asked are checked",
                                  age, sum(asked$produces), nrow(asked)),
                  subtitle = "tall bar: checked; grey tick: asked and not checked; blank: not on the form")

  tok <- d[d$K > 0, ]
  p3 <- ggplot2::ggplot(d) + seg(tok, share, yend = ylim[1]) +
    ggplot2::geom_line(ggplot2::aes(rank, pmax(lam0 / tot, ylim[1])), colour = "black",
                       linewidth = 0.25, alpha = 0.6) +
    ylog + xs + colour + base +
    ggplot2::labs(y = "share of tokens",
                  title = sprintf("3. Child-labelled tokens in the transcripts: %s tokens of %s lemmas",
                                  format(tot, big.mark = ","), format(nrow(tok), big.mark = ",")),
                  subtitle = "black line: the false tokens the model expects for each lemma, on the same scale; lemmas with no token are blank")

  n_form <- function(x, on) sum(x[d$on_form == on])
  sub4 <- sprintf("expected lemmas known: %.0f of %d on the form, %.0f of %s off the form; black line: before seeing each lemma's own data (average of 100 neighbours)",
                  n_form(d$post, TRUE), sum(d$on_form), n_form(d$post, FALSE),
                  format(sum(!d$on_form), big.mark = ","))
  d$prior_smooth <- as.numeric(stats::filter(d$prior, rep(1 / 100, 100), sides = 2))
  p4 <- ggplot2::ggplot(d) + seg(d, post, yend = 0) +
    ggplot2::geom_line(ggplot2::aes(rank, prior_smooth), data = d[!is.na(d$prior_smooth), ],
                       colour = "black", linewidth = 0.4) +
    ggplot2::scale_y_continuous(breaks = c(0, 0.5, 1)) + xs + colour + base +
    ggplot2::theme(axis.title.x = ggplot2::element_text()) +
    ggplot2::labs(y = "P(known)", x = "lemmas, from most to least frequent in the speech around this child",
                  title = sprintf("4. Model: probability that the child knows each lemma at %g months", age),
                  subtitle = sub4)
  if (!is.null(d$lemma) && n_label > 0) {
    lab <- function(data, y, by) {
      off <- data[!data$on_form, ]
      off <- off[order(-off[[by]]), ][seq_len(min(n_label, nrow(off))), ]
      ggrepel::geom_text_repel(ggplot2::aes(rank, .data[[y]], label = lemma), data = off,
                               size = 2.6, colour = "grey10", min.segment.length = 0,
                               segment.size = 0.2, max.overlaps = Inf, seed = 1,
                               bg.color = "white", bg.r = 0.15)
    }
    p3 <- p3 + lab(tok, "share", "K") +
      ggplot2::labs(subtitle = paste0(p3$labels$subtitle, "; named: the off-form lemmas with most tokens"))
    p4 <- p4 + lab(d, "post", "post")
    sub4 <- paste0(sub4, "; named: the off-form lemmas most probably known")
    p4 <- p4 + ggplot2::labs(subtitle = sub4)
  }
  if (!is.null(d$known)) {
    p4 <- p4 +
      ggplot2::geom_segment(ggplot2::aes(x = rank, xend = rank, y = 1.04, yend = 1.12),
                            data = d[d$known, ], colour = "grey20", linewidth = lw) +
      ggplot2::labs(subtitle = sprintf("%s\nrug above: truly known in the simulation (%d on the form, %d off)",
                                       sub4, n_form(d$known, TRUE), n_form(d$known, FALSE)))
  }
  patchwork::wrap_plots(p1, p2, p3, p4, ncol = 1, heights = c(1, 0.6, 1, 1.2)) +
    patchwork::plot_annotation(
      title = title,
      caption = "Figure drafted with Claude Fable 5.2; not yet reviewed by a human.",
      theme = ggplot2::theme(plot.title = ggplot2::element_text(size = 12)))
}

#' Expected on-form lemmas known and ticked at each of the fit's CDIs.
#'
#' Over all on-form lemmas (as if every lemma were asked). A lemma first known at grid point
#' k is missed with probability e1 exp(-rho d), d the months from that grid point to the CDI,
#' the model's own convention (onsets before the first grid month count from it); unknown
#' lemmas are ticked with probability e0. With rho = 0 the ticks are (1 - e1) known +
#' e0 unknown.
#'
#' With `delta` set to other lemmas' difficulties (off-form ones), the same reporting
#' model gives how many of those a parent would tick if they were asked.
#'
#' @param st,p as for `child_lemma_table()` (`st` needs `kp`, `dm`)
#' @param delta difficulties of the lemmas to count (default: the on-form lemmas)
#' @param w weight of each lemma (e.g. quadrature weights over a spread of difficulty)
#' @param s child-by-word spread of those lemmas (1 on the form)
#' @return one row per child and CDI: `i`, `cdi`, `age`, `known`, `ticked`
expected_ticks <- function(st, p, delta = st$delta_on, w = rep(1, length(delta)), s = 1) {
  do.call(rbind, lapply(seq_len(st$I), function(i) {
    kp <- st$kp[[i]]
    do.call(rbind, lapply(which(rowSums(kp) > 0), function(ci) {
      kk <- which(kp[ci, ] == 1); d <- st$dm[[i]][ci, kk]
      g <- st$age[i, kk]                                  # grid ages up to the CDI
      age <- g[length(g)]
      th <- p$xi[i] + p$kappa[i] * log((g + 0.5) / st$a0)
      Fk <- stats::plogis(outer(delta, th, function(dl, t) (t - dl) / s))   # lemmas x k: known by g_k
      on <- Fk - cbind(0, Fk[, -ncol(Fk), drop = FALSE])                    # first known at g_k
      hit <- 1 - p$e1 * exp(-p$rho * (age - g))
      data.frame(i = i, cdi = ci, age = age, known = sum(w * Fk[, ncol(Fk)]),
                 ticked = sum(w * (on %*% hit)) + p$e0 * sum(w * (1 - Fk[, ncol(Fk)])))
    }))
  }))
}
