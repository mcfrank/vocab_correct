# Turn tidy paired data (real or simulated) into the data list for
# stan/vocab_changepoint.stan.
#
# Inputs (all keyed by `child_id`):
#   months        child_id, age_month, n_tokens   child-labelled lexicon tokens per month
#   cdi           child_id, age_month, lemma, produces (0/1)   one row per on-form lemma
#                 that the administered form asks about
#   child_counts  child_id, age_month, lemma, n   child-labelled tokens of each lemma
#   adult_counts  child_id, lemma, n              everyone else's tokens of each lemma

#' Assign off-form lemmas to bins of log frequency within word class.
#'
#' @param lexm output of `prep_lexicon()`
#' @param bins_per_class upper limit on bins per class
#' @return `lexm` with a `bin` column (NA for on-form lemmas)
add_bins <- function(lexm, bins_per_class = 30) {
  lexm$bin <- NA_integer_
  next_bin <- 0L
  for (cl in sort(unique(lexm$cls[!lexm$on_form]))) {
    idx <- which(!lexm$on_form & lexm$cls == cl)
    nb <- max(1, min(bins_per_class, floor(length(idx) / 10)))
    b <- ceiling(rank(lexm$lp[idx], ties.method = "first") * nb / length(idx))
    lexm$bin[idx] <- next_bin + b
    next_bin <- next_bin + nb
  }
  lexm
}

#' Each child's adult word distribution, shrunk toward the pooled distribution.
#'
#' A leaked token is drawn from the speech around that child. Raw relative frequencies
#' are a poor estimate for rare lemmas: one that the adults happened not to say gets
#' probability zero, and its leaked tokens are then mistaken for the child's own words.
#' Model: A_iw ~ Poisson(A_i * pA_iw), pA_iw ~ Gamma(k, k / p_w), with p_w the pooled
#' distribution and k fitted by maximum likelihood. Returns posterior means.
#'
#' @param A children x lemmas matrix of adult token counts
#' @param p_ref reference probabilities, used to smooth the pooled distribution
#' @param pseudo weight of `p_ref` in tokens
#' @return list: `pA` (matrix like `A`), `k`, `p_pool`
eb_adult_probs <- function(A, p_ref, pseudo = 1e4) {
  tot <- rowSums(A)
  p_pool <- (colSums(A) + pseudo * p_ref) / (sum(A) + pseudo)
  mu <- outer(tot, p_pool)
  nll <- function(lk) -sum(stats::dnbinom(A, size = exp(lk), mu = mu, log = TRUE))
  k <- exp(stats::optimize(nll, c(-3, 6))$minimum)
  pA <- (A + k) / (tot + k / rep(p_pool, each = nrow(A)))
  list(pA = pA, k = k, p_pool = p_pool)
}

#' Build the Stan data list.
#'
#' Transcript months are used from `min_age` up to `max_gap` months after the child's
#' last CDI: before `min_age` the transcribed words are unreliable, and beyond the last
#' CDI the child's ability is an extrapolation.
#'
#' @param lexm output of `prep_lexicon()`
#' @param rho_prior named vector: rho0_mean, rho0_sd, rho1_mean, rho1_sd (logit scale;
#'   leak share at 24 months and its change per 6 months)
#' @param other_months child_id, age_month, n_tokens for everyone except the target child.
#'   When given, the list also carries what stan/vocab_rates.stan needs: token counts
#'   (not just detection), other speakers' tokens on the time grid, and the infant null
#'   (months up to `null_max_age`, when every child-labelled token is false).
#' @param end_age optional, named by child id: last transcript month to use, in place of
#'   `max_gap` months after the last CDI in `cdi` (to drop CDIs but keep their months)
#' @return list with `stan` (the data list) and `info` (lexicon with bins, child ids, grids)
make_stan_data <- function(lexm, months, cdi, child_counts, adult_counts, rho_prior,
                           min_age = 17, max_gap = 1, a0 = 18, bins_per_class = 30,
                           other_months = NULL, null_max_age = 11, p0 = 1e-4, psi_shrink = 4,
                           end_age = NULL) {
  lexm <- add_bins(lexm, bins_per_class)
  kids <- sort(unique(cdi$child_id))
  on <- which(lexm$on_form)
  off <- which(!lexm$on_form)
  I <- length(kids); J <- length(on); B <- max(lexm$bin, na.rm = TRUE)
  bin_lp <- as.numeric(tapply(lexm$lp[off], lexm$bin[off], mean))
  bin_cls <- as.integer(tapply(lexm$cls[off], lexm$bin[off], function(x) x[1]))
  bin_n <- as.numeric(table(lexm$bin[off]))

  A_all <- t(vapply(kids, function(id) {
    ac <- adult_counts[adult_counts$child_id == id, ]
    a <- ac$n[match(lexm$lemma, ac$lemma)]
    a[is.na(a)] <- 0
    as.numeric(a)
  }, numeric(nrow(lexm))))
  eb <- eb_adult_probs(A_all, lexm$p)

  grids <- lapply(kids, function(id) {
    ad <- sort(unique(cdi$age_month[cdi$child_id == id]))
    end <- if (is.null(end_age)) max(ad) + max_gap else end_age[[id]]
    mo <- months[months$child_id == id & months$age_month >= min_age &
                   months$age_month <= end & months$n_tokens > 0, ]
    ages <- sort(unique(c(ad, mo$age_month)))
    M <- mo$n_tokens[match(ages, mo$age_month)]
    M[is.na(M)] <- 0
    list(ages = ages, M = M, admin_ages = ad, months_used = mo$age_month)
  })
  Gn <- vapply(grids, function(g) length(g$ages), 0L)
  Gmax <- max(Gn)
  age <- M <- matrix(0, I, Gmax)
  D_on <- matrix(0L, I, J); pA_on <- matrix(0, I, J)
  blank <- function() lapply(seq_len(I), function(i) matrix(0, J, Gmax + 1))
  yk1 <- blank(); yk0 <- blank(); yu1 <- blank(); yu0 <- blank()
  # the same answers kept per CDI, for misses that fade with time since onset: ticked and
  # unticked (lemma x CDI), and per CDI x first-known grid point, whether the lemma is
  # known by then (kp) and the months from that grid point to the CDI (dm)
  Cmax <- max(1L, vapply(grids, function(g) length(g$admin_ages), 0L))
  tk <- tu <- lapply(seq_len(I), function(i) matrix(0, J, Cmax))
  kp <- dm <- lapply(seq_len(I), function(i) matrix(0, Cmax, Gmax + 1))
  nz <- spA_z <- matrix(0, I, B)
  i1 <- b1 <- integer(0); pA1 <- numeric(0)
  rates <- !is.null(other_months)
  N <- matrix(0, I, Gmax); K_on <- K0_on <- matrix(0L, I, J)
  N0 <- age0 <- numeric(I)
  po_K <- po_K0 <- matrix(0L, I, length(off)); po_pA <- matrix(0, I, length(off))
  counts_of <- function(x) {
    k <- as.numeric(tapply(x$n, x$lemma, sum)[lexm$lemma])
    k[is.na(k)] <- 0
    as.integer(k)
  }

  for (i in seq_len(I)) {
    id <- kids[i]; g <- grids[[i]]; G <- Gn[i]
    age[i, ] <- c(g$ages, rep(g$ages[G], Gmax - G))
    M[i, seq_len(G)] <- g$M

    cc <- child_counts[child_counts$child_id == id &
                         child_counts$age_month %in% g$months_used, ]
    det <- lexm$lemma %in% cc$lemma[cc$n > 0]
    pA <- eb$pA[i, ]

    D_on[i, ] <- as.integer(det[on])
    pA_on[i, ] <- pA[on]

    if (rates) {
      om <- other_months[other_months$child_id == id, ]
      n_at <- om$n_tokens[match(g$ages, om$age_month)]
      N[i, seq_len(G)] <- ifelse(g$ages %in% g$months_used & !is.na(n_at), n_at, 0)
      kw <- counts_of(cc)
      K_on[i, ] <- kw[on]; po_K[i, ] <- kw[off]; po_pA[i, ] <- pA[off]
      young <- om[om$age_month <= null_max_age, ]
      if (nrow(young) && sum(young$n_tokens) > 0) {
        N0[i] <- sum(young$n_tokens)
        age0[i] <- sum(young$age_month * young$n_tokens) / N0[i]
        k0 <- counts_of(child_counts[child_counts$child_id == id &
                                       child_counts$age_month <= null_max_age, ])
        K0_on[i, ] <- k0[on]; po_K0[i, ] <- k0[off]
      }
    }

    # CDI answers against each candidate first-known grid point.
    cd <- cdi[cdi$child_id == id, ]
    for (ci in seq_along(g$admin_ages)) {
      a <- g$admin_ages[ci]
      ca <- cd[cd$age_month == a, ]
      y <- ca$produces[match(lexm$lemma[on], ca$lemma)]   # NA = not asked on this form
      asked <- !is.na(y)
      ga <- match(a, g$ages)
      tk[[i]][asked, ci] <- y[asked]; tu[[i]][asked, ci] <- 1 - y[asked]
      kk <- seq_len(ga)
      kp[[i]][ci, kk] <- 1; dm[[i]][ci, kk] <- a - g$ages[kk]
      for (k in seq_len(G + 1)) {
        known <- ga >= k                                  # first known at k <= admin
        if (known) {
          yk1[[i]][asked, k] <- yk1[[i]][asked, k] + y[asked]
          yk0[[i]][asked, k] <- yk0[[i]][asked, k] + 1 - y[asked]
        } else {
          yu1[[i]][asked, k] <- yu1[[i]][asked, k] + y[asked]
          yu0[[i]][asked, k] <- yu0[[i]][asked, k] + 1 - y[asked]
        }
      }
    }

    zero <- off[!det[off]]
    nz[i, ] <- tabulate(lexm$bin[zero], B)
    zbin <- factor(lexm$bin[zero], levels = seq_len(B))
    spA_z[i, ] <- as.numeric(tapply(pA[zero], zbin, sum))
    hit <- off[det[off]]
    i1 <- c(i1, rep(i, length(hit))); b1 <- c(b1, lexm$bin[hit])
    pA1 <- c(pA1, pA[hit])
  }
  spA_z[is.na(spA_z)] <- 0

  stan <- list(
    I = I, Gmax = Gmax, G = Gn, age = age, M = M, a0 = a0, C = length(CLASSES),
    J = J, delta_on = lexm$delta[on], lp_on = lexm$lp[on], cls_on = lexm$cls[on],
    D_on = D_on, pA_on = pA_on, yk1 = yk1, yk0 = yk0, yu1 = yu1, yu0 = yu0,
    Cmax = Cmax, tk = tk, tu = tu, kp = kp, dm = dm,
    B = B, lp_bin = bin_lp, cls_bin = bin_cls, n_bin = bin_n,
    nz = nz, spA_z = spA_z,
    N1 = length(i1), i1 = i1, b1 = b1, pA1 = pA1,
    lp0 = stats::median(lexm$lp[off]),
    rho0_mean = rho_prior[["rho0_mean"]], rho0_sd = rho_prior[["rho0_sd"]],
    rho1_mean = rho_prior[["rho1_mean"]], rho1_sd = rho_prior[["rho1_sd"]]
  )
  if (rates) {
    n_off <- length(off)
    # The recogniser's favourite words: each lemma's infant-month count against what the
    # child's overall infant false rate predicts, shrunk toward no effect.
    k0_all <- matrix(0, I, nrow(lexm)); k0_all[, on] <- K0_on; k0_all[, off] <- po_K0
    psi <- log((colSums(k0_all) + psi_shrink) /
                 (colSums(eb$pA * rowSums(k0_all)) + psi_shrink))
    stan <- c(stan, list(
      N = N, K_on = K_on, P = I * n_off, os = (seq_len(I) - 1L) * n_off + 1L,
      oe = seq_len(I) * n_off, po_bin = rep(lexm$bin[off], I),
      W_off = n_off, po_lem = rep(seq_len(n_off), I),
      psi_on = psi[on], psi_off = psi[off],
      po_pA = as.numeric(t(po_pA)), po_K = as.integer(t(po_K)),
      N0 = N0, age0 = age0, K0_on = K0_on, po_K0 = as.integer(t(po_K0)), p0 = p0))
  }
  list(stan = stan, info = list(lexm = lexm, kids = kids, grids = grids, k_adult = eb$k))
}
