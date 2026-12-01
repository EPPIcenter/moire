# Exact subset DP, template-scale allelic dropout, Polya-urn relatedness,
# proper target tails, Helmert ILR Weyl-cone folded IS, thread-pool safety,
# and end-to-end phase_samples() tests.

# Brute-force reference for classical Dirichlet-multinomial locus marginal
# over all A_l^m ordered strain-to-allele assignments.
bf_classical_locus <- function(counts, af, p, read_disp, eps, eps_stab = 1e-12) {
  a_l <- length(counts)
  coi <- length(p)
  tot <- sum(counts)
  if (tot <= 0 || a_l < 2) return(0.0)
  af <- af / sum(af)
  grid <- expand.grid(rep(list(seq_len(a_l)), coi))
  n_rows <- nrow(grid)
  lterms <- numeric(n_rows)
  lg_tot <- lgamma(tot + 1) - sum(lgamma(counts + 1))
  for (r in seq_len(n_rows)) {
    asgn <- as.integer(grid[r, ])
    log_pr <- sum(log(af[asgn]))
    y <- numeric(a_l)
    for (k in seq_len(coi)) y[asgn[k]] <- y[asgn[k]] + p[k]
    alpha <- read_disp * ((1 - eps) * y + eps / a_l) + eps_stab
    a0 <- sum(alpha)
    dm <- lg_tot + lgamma(a0) - lgamma(tot + a0) +
      sum(lgamma(counts + alpha) - lgamma(alpha))
    lterms[r] <- log_pr + dm
  }
  mx <- max(lterms)
  mx + log(sum(exp(lterms - mx)))
}

# Brute-force reference for template-scale allelic dropout locus marginal over
# all non-empty survivor masks S and all A_l^|S| ordered surviving allele tuples.
bf_dropout_locus <- function(counts, af, p, read_disp, eps, template_scale,
                             efficiency = 1.0, eps_stab = 1e-12, urn_r = NULL) {
  a_l <- length(counts)
  coi <- length(p)
  tot <- sum(counts)
  af <- af / sum(af)
  lam <- template_scale * efficiency * p
  if (tot <= 0) return(-sum(lam))

  w_ztp <- lam / (-expm1(-lam))
  log_surv <- log(-expm1(-lam))
  log_drop <- -lam
  lg_tot <- lgamma(tot + 1) - sum(lgamma(counts + 1))

  lterms <- numeric(0)
  for (mask in seq_len(2^coi - 1L)) {
    surv <- which(as.logical(intToBits(mask)[seq_len(coi)]))
    drop <- setdiff(seq_len(coi), surv)
    log_cap <- sum(log_surv[surv]) + sum(log_drop[drop])
    ws <- sum(w_ztp[surv])
    keff <- (read_disp * ws) / (read_disp + ws + 1.0)
    s_cnt <- length(surv)
    grid <- expand.grid(rep(list(seq_len(a_l)), s_cnt))
    for (row_i in seq_len(nrow(grid))) {
      asgn <- as.integer(grid[row_i, ])
      if (is.null(urn_r)) {
        log_pr <- sum(log(af[asgn]))
      } else {
        tab <- tabulate(asgn, nbins = a_l)
        log_num <- 0.0
        for (a in which(tab > 0L)) {
          for (j in 0:(tab[a] - 1L)) {
            log_num <- log_num + log((1 - urn_r) * af[a] + j * urn_r)
          }
        }
        log_den <- sum(log(1 - urn_r + (0:(s_cnt - 1L)) * urn_r))
        log_pr <- log_num - log_den
      }
      y <- numeric(a_l)
      for (idx in seq_len(s_cnt)) {
        y[asgn[idx]] <- y[asgn[idx]] + w_ztp[surv[idx]] / ws
      }
      alpha <- keff * ((1 - eps) * y + eps / a_l) + eps_stab
      a0 <- sum(alpha)
      dm <- lg_tot + lgamma(a0) - lgamma(tot + a0) +
        sum(lgamma(counts + alpha) - lgamma(alpha))
      lterms <- c(lterms, log_cap + log_pr + dm)
    }
  }
  mx <- max(lterms)
  mx + log(sum(exp(lterms - mx)))
}

# Brute-force reference for classical + Polya-urn relatedness (no dropout).
bf_relatedness_classical_locus <- function(counts, af, p, read_disp, eps, urn_r,
                                           eps_stab = 1e-12) {
  a_l <- length(counts)
  coi <- length(p)
  tot <- sum(counts)
  if (tot <= 0 || a_l < 2) return(0.0)
  af <- af / sum(af)
  grid <- expand.grid(rep(list(seq_len(a_l)), coi))
  lg_tot <- lgamma(tot + 1) - sum(lgamma(counts + 1))
  log_den <- sum(log(1 - urn_r + (0:(coi - 1L)) * urn_r))
  lterms <- numeric(nrow(grid))
  for (r in seq_len(nrow(grid))) {
    asgn <- as.integer(grid[r, ])
    tab <- tabulate(asgn, nbins = a_l)
    log_num <- 0.0
    for (a in which(tab > 0L)) {
      for (j in 0:(tab[a] - 1L)) {
        log_num <- log_num + log((1 - urn_r) * af[a] + j * urn_r)
      }
    }
    y <- numeric(a_l)
    for (k in seq_len(coi)) y[asgn[k]] <- y[asgn[k]] + p[k]
    alpha <- read_disp * ((1 - eps) * y + eps / a_l) + eps_stab
    a0 <- sum(alpha)
    dm <- lg_tot + lgamma(a0) - lgamma(tot + a0) +
      sum(lgamma(counts + alpha) - lgamma(alpha))
    lterms[r] <- (log_num - log_den) + dm
  }
  mx <- max(lterms)
  mx + log(sum(exp(lterms - mx)))
}

# Simulate phased read-count data for one sample from the exact generative model.
sim_phased_sample <- function(p_true, af_list, read_disp = 120, eps = 0.004,
                              depth = 400L, template_scale = Inf, urn_r = 0.0,
                              seed = 1L) {
  set.seed(seed)
  coi <- length(p_true)
  n_loci <- length(af_list)
  lens <- vapply(af_list, length, integer(1))
  max_a <- max(lens)
  counts <- matrix(0L, nrow = n_loci, ncol = max_a)
  af_mat <- matrix(0.0, nrow = n_loci, ncol = max_a)

  for (l in seq_len(n_loci)) {
    af <- af_list[[l]] / sum(af_list[[l]])
    a_l <- lens[[l]]
    af_mat[l, seq_len(a_l)] <- af

    alleles <- integer(coi)
    urn_counts <- integer(a_l)
    for (k in seq_len(coi)) {
      if (k == 1L || urn_r <= 0.0) {
        probs <- af
      } else {
        probs <- ((1 - urn_r) * af + urn_r * urn_counts) / (1 - urn_r + (k - 1L) * urn_r)
      }
      a_draw <- sample.int(a_l, 1L, prob = probs)
      alleles[k] <- a_draw
      urn_counts[a_draw] <- urn_counts[a_draw] + 1L
    }

    if (is.finite(template_scale)) {
      n_mol <- stats::rpois(coi, template_scale * p_true)
      if (sum(n_mol) == 0L) next
      y <- numeric(a_l)
      for (k in seq_len(coi)) {
        if (n_mol[k] > 0L) y[alleles[k]] <- y[alleles[k]] + n_mol[k]
      }
      y <- y / sum(y)
      w_tot <- sum(n_mol)
      keff <- (read_disp * w_tot) / (read_disp + w_tot + 1.0)
    } else {
      y <- numeric(a_l)
      for (k in seq_len(coi)) y[alleles[k]] <- y[alleles[k]] + p_true[k]
      keff <- read_disp
    }

    alpha <- keff * ((1 - eps) * y + eps / a_l) + 1e-12
    q_draw <- stats::rgamma(a_l, shape = alpha, rate = 1.0)
    q_draw <- q_draw / sum(q_draw)
    counts[l, seq_len(a_l)] <- as.integer(stats::rmultinom(1L, depth, q_draw))
  }

  list(counts = counts, locus_lengths = lens, allele_freqs = af_mat)
}

test_that("exact subset DP matches brute force (<= 1e-10) and finite-diff gradients (<= 1e-7) for m = 1..4", {
  counts <- matrix(c(
    180L,  65L,   0L,   0L,   0L,
    250L,   0L,   0L,   0L,   0L,
     90L,  75L,  40L,  15L,   0L,
    110L,   0L,  55L,   5L,  30L
  ), nrow = 4L, ncol = 5L, byrow = TRUE)
  lens <- c(4L, 3L, 5L, 5L)
  af <- matrix(c(
    0.40, 0.30, 0.20, 0.10, 0.00,
    0.55, 0.30, 0.15, 0.00, 0.00,
    0.15, 0.25, 0.30, 0.20, 0.10,
    0.35, 0.10, 0.25, 0.15, 0.15
  ), nrow = 4L, ncol = 5L, byrow = TRUE)
  read_disp <- c(60.0, 85.0, 45.0, 110.0)
  eps <- 0.012
  p_cases <- list(
    c(1.0),
    c(0.28, 0.72),
    c(0.15, 0.35, 0.50),
    c(0.10, 0.20, 0.30, 0.40)
  )

  h_p <- 1e-5
  h_eps <- 1e-6
  for (coi in 1:4) {
    p <- p_cases[[coi]]
    res <- moire:::phased_dp_eval_cpp(
      counts, lens, p, read_disp, eps, allele_freqs = af,
      dropout_enabled = FALSE, relatedness_enabled = FALSE, want_grad = TRUE
    )
    bf_ll <- sum(vapply(seq_len(nrow(counts)), function(l) {
      a_l <- lens[l]
      bf_classical_locus(counts[l, seq_len(a_l)], af[l, seq_len(a_l)], p, read_disp[l], eps)
    }, numeric(1)))
    expect_lt(abs(res$log_lik - bf_ll), 1e-10)

    for (k in seq_len(coi)) {
      pp <- p; pp[k] <- pp[k] + h_p
      pm <- p; pm[k] <- pm[k] - h_p
      fd <- (moire:::phased_dp_eval_cpp(counts, lens, pp, read_disp, eps, allele_freqs = af, want_grad = FALSE)$log_lik -
             moire:::phased_dp_eval_cpp(counts, lens, pm, read_disp, eps, allele_freqs = af, want_grad = FALSE)$log_lik) / (2 * h_p)
      expect_lt(abs(res$grad_p[k] - fd) / max(1.0, abs(fd)), 1e-7)
    }
    for (l in seq_len(nrow(counts))) {
      hk <- 1e-4 * read_disp[l]
      kp <- read_disp; kp[l] <- kp[l] + hk
      km <- read_disp; km[l] <- km[l] - hk
      fd <- (moire:::phased_dp_eval_cpp(counts, lens, p, kp, eps, allele_freqs = af, want_grad = FALSE)$log_lik -
             moire:::phased_dp_eval_cpp(counts, lens, p, km, eps, allele_freqs = af, want_grad = FALSE)$log_lik) / (2 * hk)
      expect_lt(abs(res$grad_read_disp[l] - fd) / max(1.0, abs(fd)), 1e-7)
    }
    fd_eps <- (moire:::phased_dp_eval_cpp(counts, lens, p, read_disp, eps + h_eps, allele_freqs = af, want_grad = FALSE)$log_lik -
               moire:::phased_dp_eval_cpp(counts, lens, p, read_disp, eps - h_eps, allele_freqs = af, want_grad = FALSE)$log_lik) / (2 * h_eps)
    expect_lt(abs(res$grad_eps - fd_eps) / max(1.0, abs(fd_eps)), 1e-7)
  }
})

test_that("template-scale dropout DP and Polya-urn relatedness DP match brute force (<= 1e-10) and finite-diff grads (<= 1e-7)", {
  counts <- matrix(c(
    140L,  45L,   0L,   0L,
      0L,   0L,   0L,   0L,
     70L,  50L,  20L,   0L
  ), nrow = 3L, ncol = 4L, byrow = TRUE)
  lens <- c(4L, 3L, 4L)
  af <- matrix(c(
    0.45, 0.25, 0.20, 0.10,
    0.50, 0.30, 0.20, 0.00,
    0.20, 0.35, 0.30, 0.15
  ), nrow = 3L, ncol = 4L, byrow = TRUE)
  read_disp <- c(50.0, 40.0, 75.0)
  eps <- 0.015
  tscale <- 12.0
  urn_r <- 0.42
  h <- 1e-5
  h_ts <- 1e-4 * tscale

  p_cases <- list(
    c(1.0),
    c(0.22, 0.78),
    c(0.14, 0.31, 0.55),
    c(0.12, 0.21, 0.29, 0.38)
  )

  for (coi in 1:4) {
    p <- p_cases[[coi]]

    # 1) Dropout-only parity + grads
    res_d <- moire:::phased_dp_eval_cpp(
      counts, lens, p, read_disp, eps, allele_freqs = af,
      dropout_enabled = TRUE, template_scale = tscale,
      relatedness_enabled = FALSE, want_grad = TRUE
    )
    bf_d <- sum(vapply(seq_len(nrow(counts)), function(l) {
      a_l <- lens[l]
      bf_dropout_locus(counts[l, seq_len(a_l)], af[l, seq_len(a_l)], p, read_disp[l], eps, tscale)
    }, numeric(1)))
    expect_lt(abs(res_d$log_lik - bf_d), 1e-10)

    fd_ts <- (moire:::phased_dp_eval_cpp(counts, lens, p, read_disp, eps, allele_freqs = af,
                 dropout_enabled = TRUE, template_scale = tscale + h_ts, want_grad = FALSE)$log_lik -
              moire:::phased_dp_eval_cpp(counts, lens, p, read_disp, eps, allele_freqs = af,
                 dropout_enabled = TRUE, template_scale = tscale - h_ts, want_grad = FALSE)$log_lik) / (2 * h_ts)
    expect_lt(abs(res_d$grad_template_scale - fd_ts) / max(1.0, abs(fd_ts)), 1e-7)

    # 2) Classical + urn relatedness parity (and exact r = 0 reduction even with unobs_surv_allowed = FALSE)
    counts_pos <- counts[c(1L, 3L), , drop = FALSE]
    lens_pos <- lens[c(1L, 3L)]
    af_pos <- af[c(1L, 3L), , drop = FALSE]
    disp_pos <- read_disp[c(1L, 3L)]
    res_rc <- moire:::phased_dp_eval_cpp(
      counts_pos, lens_pos, p, disp_pos, eps, allele_freqs = af_pos,
      dropout_enabled = FALSE, relatedness_enabled = TRUE, urn_r = urn_r,
      unobs_surv_allowed = FALSE, want_grad = TRUE
    )
    bf_rc <- sum(vapply(seq_len(nrow(counts_pos)), function(l) {
      a_l <- lens_pos[l]
      bf_relatedness_classical_locus(counts_pos[l, seq_len(a_l)], af_pos[l, seq_len(a_l)], p, disp_pos[l], eps, urn_r)
    }, numeric(1)))
    expect_lt(abs(res_rc$log_lik - bf_rc), 1e-10)

    res_r0 <- moire:::phased_dp_eval_cpp(
      counts_pos, lens_pos, p, disp_pos, eps, allele_freqs = af_pos,
      dropout_enabled = FALSE, relatedness_enabled = TRUE, urn_r = 0.0,
      unobs_surv_allowed = FALSE, want_grad = FALSE
    )
    res_cl <- moire:::phased_dp_eval_cpp(
      counts_pos, lens_pos, p, disp_pos, eps, allele_freqs = af_pos,
      dropout_enabled = FALSE, relatedness_enabled = FALSE, want_grad = FALSE
    )
    expect_lt(abs(res_r0$log_lik - res_cl$log_lik), 1e-11)

    # 3) Dropout + urn relatedness parity + all gradients
    res_dr <- moire:::phased_dp_eval_cpp(
      counts, lens, p, read_disp, eps, allele_freqs = af,
      dropout_enabled = TRUE, template_scale = tscale,
      relatedness_enabled = TRUE, urn_r = urn_r, want_grad = TRUE
    )
    bf_dr <- sum(vapply(seq_len(nrow(counts)), function(l) {
      a_l <- lens[l]
      bf_dropout_locus(counts[l, seq_len(a_l)], af[l, seq_len(a_l)], p, read_disp[l], eps, tscale, urn_r = urn_r)
    }, numeric(1)))
    expect_lt(abs(res_dr$log_lik - bf_dr), 1e-10)

    for (k in seq_len(coi)) {
      pp <- p; pp[k] <- pp[k] + h
      pm <- p; pm[k] <- pm[k] - h
      fd <- (moire:::phased_dp_eval_cpp(counts, lens, pp, read_disp, eps, allele_freqs = af,
               dropout_enabled = TRUE, template_scale = tscale, relatedness_enabled = TRUE, urn_r = urn_r, want_grad = FALSE)$log_lik -
             moire:::phased_dp_eval_cpp(counts, lens, pm, read_disp, eps, allele_freqs = af,
               dropout_enabled = TRUE, template_scale = tscale, relatedness_enabled = TRUE, urn_r = urn_r, want_grad = FALSE)$log_lik) / (2 * h)
      expect_lt(abs(res_dr$grad_p[k] - fd) / max(1.0, abs(fd)), 1e-7)
    }
    fd_r <- (moire:::phased_dp_eval_cpp(counts, lens, p, read_disp, eps, allele_freqs = af,
               dropout_enabled = TRUE, template_scale = tscale, relatedness_enabled = TRUE, urn_r = urn_r + h, want_grad = FALSE)$log_lik -
             moire:::phased_dp_eval_cpp(counts, lens, p, read_disp, eps, allele_freqs = af,
               dropout_enabled = TRUE, template_scale = tscale, relatedness_enabled = TRUE, urn_r = urn_r - h, want_grad = FALSE)$log_lik) / (2 * h)
    expect_lt(abs(res_dr$grad_urn_r - fd_r) / max(1.0, abs(fd_r)), 1e-7)

    fd_b <- (moire:::phased_dp_eval_cpp(counts, lens, p, read_disp, eps, allele_freqs = af,
               dropout_enabled = TRUE, template_scale = tscale + h_ts, relatedness_enabled = TRUE, urn_r = urn_r, want_grad = FALSE)$log_lik -
             moire:::phased_dp_eval_cpp(counts, lens, p, read_disp, eps, allele_freqs = af,
               dropout_enabled = TRUE, template_scale = tscale - h_ts, relatedness_enabled = TRUE, urn_r = urn_r, want_grad = FALSE)$log_lik) / (2 * h_ts)
    expect_lt(abs(res_dr$grad_template_scale - fd_b) / max(1.0, abs(fd_b)), 1e-7)
  }

  # High template-scale limit matches classical subset DP
  p_lim <- c(0.25, 0.75)
  counts_pos <- counts[c(1L, 3L), , drop = FALSE]
  lens_pos <- lens[c(1L, 3L)]
  af_pos <- af[c(1L, 3L), , drop = FALSE]
  disp_pos <- read_disp[c(1L, 3L)]
  ll_hi_b <- moire:::phased_dp_eval_cpp(
    counts_pos, lens_pos, p_lim, disp_pos, eps, allele_freqs = af_pos,
    dropout_enabled = TRUE, template_scale = 1e9, want_grad = FALSE
  )$log_lik
  ll_cl <- moire:::phased_dp_eval_cpp(
    counts_pos, lens_pos, p_lim, disp_pos, eps, allele_freqs = af_pos,
    dropout_enabled = FALSE, want_grad = FALSE
  )$log_lik
  expect_lt(abs(ll_hi_b - ll_cl), 1e-5)
})

test_that("target log-posterior is strictly proper in extreme tails (no clamping plateau) with exact gradients", {
  set.seed(111)
  af_list <- replicate(6L, {
    v <- stats::rgamma(4L, 2.0, 1.0)
    v / sum(v)
  }, simplify = FALSE)
  sim <- sim_phased_sample(c(0.30, 0.70), af_list, read_disp = 80, eps = 0.005, depth = 300L, seed = 112L)

  # 1) Extreme log_read_disp = 15, 25, 60 (no clamping plateau; monotonic drop toward -Inf)
  # Layout for coi=2, free eps, free read_disp: x = (w_1, u_eps, log_read_disp)
  lpost_disp <- vapply(c(15, 25, 60), function(lk) {
    moire:::phased_target_eval_cpp(
      sim$counts, sim$locus_lengths, coi = 2L,
      x = c(-0.6, -2.0, lk),
      allele_freqs = sim$allele_freqs,
      dropout_enabled = FALSE, relatedness_enabled = FALSE
    )$log_post
  }, numeric(1))
  expect_true(all(is.finite(lpost_disp)))
  expect_gt(lpost_disp[1], lpost_disp[2])
  expect_gt(lpost_disp[2], lpost_disp[3])
  expect_lt(lpost_disp[3], lpost_disp[1] - 4.0)

  # 2) Extreme log_template_scale = 25, 40, 80 (no clamping plateau; quadratic Normal drop)
  # Layout for coi=2, fixed read_disp, free eps, free template_scale: x = (w_1, u_eps, log_template_scale)
  lpost_ts <- vapply(c(25, 40, 80), function(lb) {
    moire:::phased_target_eval_cpp(
      sim$counts, sim$locus_lengths, coi = 2L,
      x = c(-0.6, -2.0, lb),
      allele_freqs = sim$allele_freqs,
      read_disp = 80.0,
      dropout_enabled = TRUE, relatedness_enabled = FALSE
    )$log_post
  }, numeric(1))
  expect_true(all(is.finite(lpost_ts)))
  expect_gt(lpost_ts[1], lpost_ts[2])
  expect_gt(lpost_ts[2], lpost_ts[3])
  expect_lt(lpost_ts[3], lpost_ts[1] - 500.0)

  # 3) Beyond numerical support bound (|x| > 300) returns -Inf (never clamped flat)
  oob <- moire:::phased_target_eval_cpp(
    sim$counts, sim$locus_lengths, coi = 2L,
    x = c(-0.6, -2.0, 350.0),
    allele_freqs = sim$allele_freqs,
    dropout_enabled = FALSE
  )
  expect_identical(oob$log_post, -Inf)

  # 4) Full-vector unconstrained gradient check across all 5 coordinates (w, u_eps, log_disp, log_ts, u_r)
  x0 <- c(-0.55, -1.8, 4.3, 3.1, -0.4)
  ev0 <- moire:::phased_target_eval_cpp(
    sim$counts, sim$locus_lengths, coi = 2L, x = x0,
    allele_freqs = sim$allele_freqs,
    dropout_enabled = TRUE, relatedness_enabled = TRUE
  )
  h <- 1e-5
  for (j in seq_along(x0)) {
    xp <- x0; xp[j] <- xp[j] + h
    xm <- x0; xm[j] <- xm[j] - h
    up <- -moire:::phased_target_eval_cpp(
      sim$counts, sim$locus_lengths, coi = 2L, x = xp,
      allele_freqs = sim$allele_freqs,
      dropout_enabled = TRUE, relatedness_enabled = TRUE
    )$log_post
    um <- -moire:::phased_target_eval_cpp(
      sim$counts, sim$locus_lengths, coi = 2L, x = xm,
      allele_freqs = sim$allele_freqs,
      dropout_enabled = TRUE, relatedness_enabled = TRUE
    )$log_post
    fd <- (up - um) / (2 * h)
    expect_lt(abs(ev0$grad_u[j] - fd) / max(1.0, abs(fd)), 1e-6)
  }
})

test_that("Folded-IS log_z agrees with deterministic numerical grid quadrature at m = 2 and m = 3", {
  set.seed(222)
  af_list <- replicate(8L, {
    v <- stats::rgamma(4L, 2.0, 1.0)
    v / sum(v)
  }, simplify = FALSE)

  # Helper: log-sum-exp
  lse <- function(v) {
    v <- v[is.finite(v)]
    mx <- max(v)
    mx + log(sum(exp(v - mx)))
  }

  # 1) m = 2 (1D ILR, fixed nuisances): fine 1D midpoint rule over [-7, 7]
  sim2 <- sim_phased_sample(c(0.25, 0.75), af_list, read_disp = 100, eps = 0.005, depth = 300L, seed = 223L)
  w_grid <- seq(-7.0, 7.0, length.out = 1401L)
  dw <- w_grid[2] - w_grid[1]
  lp2 <- vapply(w_grid, function(w) {
    moire:::phased_target_eval_cpp(
      sim2$counts, sim2$locus_lengths, coi = 2L, x = w,
      allele_freqs = sim2$allele_freqs, read_disp = 100.0,
      eps_fixed = 0.005, proportion_prior = "logistic_normal",
      proportion_prior_param = 1.25
    )$log_post
  }, numeric(1))
  log_z_quad2 <- lse(lp2) + log(dw)

  is2 <- moire:::phased_folded_is_sample_cpp(
    sim2$counts, sim2$locus_lengths, coi = 2L,
    allele_freqs = sim2$allele_freqs, read_disp = 100.0,
    eps_fixed = 0.005, proportion_prior = "logistic_normal",
    proportion_prior_param = 1.25,
    is_samples = 4096L, is_max_samples = 4096L, num_draws = 200L,
    num_threads = 2L, seed = 321L
  )
  expect_lt(is2$psis_k_hat, 0.5)
  expect_lt(abs(is2$log_z - log_z_quad2), max(0.03, 3.5 * is2$log_z_se))

  # 2) m = 3 (2D ILR, fixed nuisances) — both unbalanced and equal-p tie
  # Integrate smoothly over full R^2 [-4.5, 4.5]^2 (avoiding boundary cuts through
  # the equal-p peak at the origin).
  g1 <- seq(-4.5, 4.5, length.out = 91L)
  dg <- g1[2] - g1[1]
  grid2d <- expand.grid(w1 = g1, w2 = g1)

  for (case_idx in 1:2) {
    p_true3 <- if (case_idx == 1L) c(0.15, 0.35, 0.50) else rep(1 / 3, 3L)
    sim3 <- sim_phased_sample(p_true3, af_list, read_disp = 100, eps = 0.005, depth = 300L, seed = 230L + case_idx)

    lvals <- vapply(seq_len(nrow(grid2d)), function(i) {
      moire:::phased_target_eval_cpp(
        sim3$counts, sim3$locus_lengths, coi = 3L, x = c(grid2d$w1[i], grid2d$w2[i]),
        allele_freqs = sim3$allele_freqs, read_disp = 100.0,
        eps_fixed = 0.005, proportion_prior = "logistic_normal",
        proportion_prior_param = 1.25
      )$log_post
    }, numeric(1))
    log_z_quad3 <- lse(lvals) + 2 * log(dg)

    is3 <- moire:::phased_folded_is_sample_cpp(
      sim3$counts, sim3$locus_lengths, coi = 3L,
      allele_freqs = sim3$allele_freqs, read_disp = 100.0,
      eps_fixed = 0.005, proportion_prior = "logistic_normal",
      proportion_prior_param = 1.25,
      is_samples = 4096L, is_max_samples = 4096L, num_draws = 200L,
      num_threads = 2L, seed = 330L + case_idx
    )
    expect_lt(is3$psis_k_hat, 0.5)
    expect_lt(abs(is3$log_z - log_z_quad3), max(0.05, 3.5 * is3$log_z_se))
  }
})

test_that("PSIS k_hat tracks known tail index and agrees with loo::psis when installed", {
  set.seed(404)
  s_n <- 2000L
  lw_light <- stats::rnorm(s_n, 0, 0.4)
  # Exact Generalized Pareto draws with tail shape k = 0.6 on log-weight excess scale
  u_gpd <- stats::runif(s_n)
  y_gpd <- ((1 - u_gpd)^(-0.6) - 1) / 0.6
  lw_pareto <- log1p(y_gpd)

  ps_light <- moire:::phased_psis_cpp(lw_light, s_n)
  ps_pareto <- moire:::phased_psis_cpp(lw_pareto, s_n)
  expect_lt(ps_light$k_hat, 0.30)
  expect_gt(ps_pareto$k_hat, 0.40)
  expect_lt(ps_pareto$k_hat, 0.85)
  expect_true(is.finite(ps_light$log_z_psis) && is.finite(ps_pareto$log_z_psis))

  skip_if_not_installed("loo")
  lw_cases <- list(
    light = lw_light,
    moderate = log(stats::rf(s_n, 10, 6)),
    heavy = log(stats::rcauchy(s_n)^2 + 1)
  )
  for (nm in names(lw_cases)) {
    lw <- lw_cases[[nm]]
    ours <- moire:::phased_psis_cpp(lw, s_n)
    psis_fn <- getExportedValue("loo", "psis")
    ref <- suppressWarnings(psis_fn(matrix(lw, ncol = 1L), r_eff = 1.0))
    ref_k <- as.numeric(ref$diagnostics$pareto_k)
    expect_lt(abs(ours$k_hat - ref_k), 0.08)
  }
})

test_that("ScopedThreadPool handles alternating batch sizes and worker exceptions cleanly without deadlock", {
  batches <- c(1L, 2L, 64L, 1L, 3L, 128L, 2L, 1L, 33L)
  res <- moire:::phased_pool_stress_probe_cpp(batches, num_threads = 4L)
  expected <- vapply(seq_along(batches), function(b) {
    n <- batches[b]
    b * sum(seq_len(n))
  }, numeric(1))
  expect_equal(res$checksums, expected)

  # Worker exception is caught, barrier completes cleanly, and exception propagates to R
  expect_error(
    moire:::phased_pool_stress_probe_cpp(c(2L, 64L, 16L), num_threads = 4L,
                                         throw_at_batch = 1L, throw_at_item = 7L),
    "intentional_worker_exception"
  )

  # Subsequent parallel dispatch still works cleanly (in_worker_thread_ restored)
  res_after <- moire:::phased_pool_stress_probe_cpp(c(1L, 2L, 64L), num_threads = 4L)
  expect_equal(res_after$checksums, c(1, 6, 3 * sum(1:64)))
})

test_that("Folded-IS recovers equal-p ties (m = 3, 4) and unbalanced samples (m = 2..5) with PSIS k_hat < 0.7 and bitwise determinism", {
  set.seed(101)
  af_list <- replicate(25L, {
    v <- stats::rgamma(6L, shape = 2.0, rate = 1.0)
    v / sum(v)
  }, simplify = FALSE)

  for (m in c(3L, 4L)) {
    p_eq <- rep(1.0 / m, m)
    sim <- sim_phased_sample(p_eq, af_list, read_disp = 150, eps = 0.003, depth = 500L, seed = 200L + m)
    res <- moire:::phased_folded_is_sample_cpp(
      sim$counts, sim$locus_lengths, coi = m, allele_freqs = sim$allele_freqs,
      read_disp = 150, is_samples = 2048L, is_max_samples = 4096L,
      num_draws = 400L, num_threads = 2L, seed = 77L
    )
    expect_lt(res$psis_k_hat, 0.70)
    expect_gt(res$ess, 100)
    expect_gt(res$stabilizer_order, 1L)
    p_hat <- colMeans(res$p_draws)
    expect_lt(max(abs(p_hat - p_eq)), 0.06)
  }

  unbal_cases <- list(
    c(0.12, 0.88),
    c(0.08, 0.30, 0.62),
    c(0.07, 0.18, 0.30, 0.45),
    c(0.06, 0.12, 0.20, 0.27, 0.35)
  )
  for (idx in seq_along(unbal_cases)) {
    p_true <- unbal_cases[[idx]]
    m <- length(p_true)
    sim <- sim_phased_sample(p_true, af_list, read_disp = 180, eps = 0.003, depth = 600L, seed = 300L + m)
    res <- moire:::phased_folded_is_sample_cpp(
      sim$counts, sim$locus_lengths, coi = m, allele_freqs = sim$allele_freqs,
      read_disp = 180, is_samples = 2048L, is_max_samples = 4096L,
      num_draws = 400L, num_threads = 2L, seed = 88L + m
    )
    expect_lt(res$psis_k_hat, 0.70)
    p_hat <- colMeans(res$p_draws)
    expect_lt(max(abs(p_hat - p_true)), 0.06)
  }

  # Exact bitwise determinism across num_threads = 1, 2, 4
  sim_det <- sim_phased_sample(c(0.15, 0.35, 0.50), af_list, read_disp = 140, eps = 0.004, depth = 500L, seed = 404L)
  r1 <- moire:::phased_folded_is_sample_cpp(
    sim_det$counts, sim_det$locus_lengths, coi = 3L, allele_freqs = sim_det$allele_freqs,
    is_samples = 1024L, is_max_samples = 2048L, num_draws = 200L, num_threads = 1L, seed = 1234L
  )
  r2 <- moire:::phased_folded_is_sample_cpp(
    sim_det$counts, sim_det$locus_lengths, coi = 3L, allele_freqs = sim_det$allele_freqs,
    is_samples = 1024L, is_max_samples = 2048L, num_draws = 200L, num_threads = 2L, seed = 1234L
  )
  r4 <- moire:::phased_folded_is_sample_cpp(
    sim_det$counts, sim_det$locus_lengths, coi = 3L, allele_freqs = sim_det$allele_freqs,
    is_samples = 1024L, is_max_samples = 2048L, num_draws = 200L, num_threads = 4L, seed = 1234L
  )
  expect_identical(r1$log_z, r2$log_z)
  expect_identical(r1$log_z, r4$log_z)
  expect_identical(r1$psis_k_hat, r4$psis_k_hat)
  expect_identical(r1$p_draws, r4$p_draws)
  expect_identical(r1$eps_draws, r4$eps_draws)
})

test_that("edge cases, COI caps, input validation, and non-oracle read_dispersion = 'estimate' work cleanly", {
  set.seed(707)
  af_list <- replicate(10L, {
    v <- stats::rgamma(5L, 2.0, 1.0)
    v / sum(v)
  }, simplify = FALSE)
  names(af_list) <- sprintf("L%02d", seq_along(af_list))
  sim1 <- sim_phased_sample(c(0.25, 0.75), af_list, read_disp = 100, eps = 0.005, depth = 400L, seed = 708L)

  # Out-of-range COI rejected in every Rcpp entry point
  expect_error(
    moire:::phased_dp_eval_cpp(sim1$counts, sim1$locus_lengths, rep(1 / 13, 13L), 100, 0.005),
    "must be between 1 and 12"
  )
  expect_error(
    moire:::phased_dp_eval_cpp(sim1$counts, sim1$locus_lengths, rep(1 / 9, 9L), 100, 0.005, dropout_enabled = TRUE),
    "must be between 1 and 8"
  )
  expect_error(
    moire:::phased_folded_is_sample_cpp(sim1$counts, sim1$locus_lengths, coi = 13L, dropout_enabled = FALSE),
    "must be between 1 and 12"
  )
  expect_error(
    moire:::phased_folded_is_sample_cpp(sim1$counts, sim1$locus_lengths, coi = 9L, dropout_enabled = TRUE),
    "must be between 1 and 8"
  )

  # m = 1 with free nuisances (eps, read_disp, template_scale)
  r_m1 <- moire:::phased_folded_is_sample_cpp(
    sim1$counts, sim1$locus_lengths, coi = 1L, allele_freqs = sim1$allele_freqs,
    dropout_enabled = TRUE, relatedness_enabled = TRUE,
    is_samples = 256L, is_max_samples = 512L, num_draws = 80L, seed = 709L
  )
  expect_true(is.finite(r_m1$log_z))
  expect_true(all(r_m1$p_draws == 1.0))
  expect_true(all(is.finite(r_m1$read_disp_draws)))
  expect_true(all(is.finite(r_m1$template_scale_draws)))

  # Near-1 relatedness and very low template scale remain finite
  r_ext <- moire:::phased_folded_is_sample_cpp(
    sim1$counts, sim1$locus_lengths, coi = 2L, allele_freqs = sim1$allele_freqs,
    read_disp = 100, dropout_enabled = TRUE, template_scale_fixed = 2.0,
    relatedness_enabled = TRUE, urn_r_fixed = 0.999,
    is_samples = 256L, is_max_samples = 512L, num_draws = 80L, seed = 710L
  )
  expect_true(is.finite(r_ext$log_z))

  # Build a small MOIRE-format read-count dataset with missing loci
  sim_cohort <- moire::simulate_data(
    coi_rate = 2.2, num_samples = 6L,
    locus_freq_alphas = replicate(10L, rep(2, 5L), simplify = FALSE),
    epsilon_pos = 0.005, epsilon_neg = 0.05,
    within_host_evenness = 1.0, read_depth = c(300, 600),
    detection_floor = 0.01
  )
  names(af_list) <- sim_cohort$loci
  # Mark 2 loci missing on sample 1 to test is_missing / include_zero_read_loci
  sim_cohort$is_missing[1:2, 1L] <- TRUE
  sim_cohort$read_counts[[1L]][[1L]][] <- 0
  sim_cohort$read_counts[[2L]][[1L]][] <- 0

  # Input validation in phase_samples()
  expect_error(
    moire::phase_samples(data = sim_cohort, allele_freqs = af_list, max_coi = 9L, dropout = TRUE),
    "must be a single integer between 1 and 8"
  )
  expect_error(
    moire::phase_samples(data = sim_cohort, allele_freqs = af_list, samples = c(1L, 1L)),
    "duplicate"
  )
  expect_error(
    moire::phase_samples(data = sim_cohort, allele_freqs = af_list, samples = c("S1", "S1")),
    "duplicate"
  )
  expect_error(
    moire::phase_samples(data = sim_cohort, allele_freqs = af_list, dropout = TRUE, template_scale_fixed = 0),
    "positive finite"
  )
  expect_error(
    moire::phase_samples(data = sim_cohort, allele_freqs = af_list, eps_max = 1.0),
    "in \\(0, 1\\)"
  )
  expect_error(
    moire::phase_samples(data = sim_cohort, allele_freqs = af_list, urn_r_fixed = 1.0),
    "in \\[0, 1\\)"
  )
  expect_error(
    moire::phase_samples(data = sim_cohort, allele_freqs = af_list, read_dispersion = -5),
    "positive finite"
  )

  # include_zero_read_loci changes dropout log_z when missing loci exist
  ph_no_z <- moire::phase_samples(
    data = sim_cohort, allele_freqs = af_list, samples = 1L, max_coi = 2L,
    dropout = TRUE, include_zero_read_loci = FALSE,
    read_dispersion = 100, template_scale_fixed = 10.0,
    is_samples = 256L, is_max_samples = 256L, num_draws = 50L, seed = 711L
  )
  ph_with_z <- moire::phase_samples(
    data = sim_cohort, allele_freqs = af_list, samples = 1L, max_coi = 2L,
    dropout = TRUE, include_zero_read_loci = TRUE,
    read_dispersion = 100, template_scale_fixed = 10.0,
    is_samples = 256L, is_max_samples = 256L, num_draws = 50L, seed = 711L
  )
  expect_lt(ph_with_z$by_coi$log_z[1L], ph_no_z$by_coi$log_z[1L] - 10.0)

  # Non-oracle two-pass read_dispersion = "estimate" works cleanly
  ph_est <- moire::phase_samples(
    data = sim_cohort, allele_freqs = af_list, max_coi = 3L,
    dropout = TRUE, read_dispersion = "auto",
    is_samples = 256L, is_max_samples = 512L, num_draws = 60L,
    num_threads = 2L, seed = 712L
  )
  expect_identical(ph_est$settings$read_dispersion_mode, "estimate")
  expect_true(is.finite(ph_est$settings$estimated_read_dispersion))
  expect_gt(ph_est$settings$estimated_read_dispersion, 0)
  expect_true("p_at_max_coi" %in% names(ph_est$samples))
  expect_true("post_coi_mean" %in% names(ph_est$samples))
})

test_that("end-to-end run_mcmc() -> phase_samples() works on moire_fit, moire_store, multi-pop, and rejects allele mismatches", {
  set.seed(505)
  sim <- moire::simulate_data(
    coi_rate = 2.0, num_samples = 12L,
    locus_freq_alphas = replicate(12L, rep(2, 5L), simplify = FALSE),
    epsilon_pos = 0.005, epsilon_neg = 0.05,
    within_host_evenness = 1.0, read_depth = c(300, 800),
    detection_floor = 0.01
  )

  # 1) In-memory moire_fit
  fit <- moire::run_mcmc(
    sim, is_missing = sim$is_missing,
    burnin = 30L, samples_per_chain = 30L, thin = 1L,
    pt_chains = 1L, verbose = FALSE, seed = 11L
  )

  # Fit/data allele-count mismatch and allele-name mismatch must error
  sim_bad_len <- sim
  sim_bad_len$read_counts[[1L]] <- lapply(sim_bad_len$read_counts[[1L]], function(v) c(v, 0))
  expect_error(
    moire::phase_samples(fit, sim_bad_len, max_coi = 2L, samples = 1L),
    "Allele count mismatch"
  )
  sim_named <- sim
  for (i in seq_along(sim_named$data[[1L]])) {
    names(sim_named$data[[1L]][[i]]) <- paste0("A", 1:5)
  }
  fit_named <- fit
  for (i in seq_along(fit_named$args$data$data[[1L]])) {
    names(fit_named$args$data$data[[1L]][[i]]) <- paste0("B", 1:5)
  }
  expect_error(
    moire::phase_samples(fit_named, sim_named, max_coi = 2L, samples = 1L),
    "Allele name mismatch"
  )

  ph_mean <- moire::phase_samples(
    fit, sim, max_coi = 4L, samples = 1:4,
    af_mode = "mean", is_samples = 512L, is_max_samples = 1024L,
    num_draws = 100L, num_threads = 2L, seed = 99L
  )
  expect_s3_class(ph_mean, "moire_phased")
  expect_equal(nrow(ph_mean$samples), 4L)
  expect_equal(nrow(ph_mean$by_coi), 16L)
  expect_true(all(is.finite(ph_mean$samples$log_z_map)))
  expect_true(all(ph_mean$samples$coi_map >= 1L & ph_mean$samples$coi_map <= 4L))
  expect_true(all(ph_mean$samples$p_at_max_coi >= 0 & ph_mean$samples$p_at_max_coi <= 1))
  for (sid in ph_mean$samples$sample_id) {
    det <- ph_mean$details[[sid]]
    expect_equal(sum(det$coi_prob), 1.0, tolerance = 1e-12)
    expect_equal(sum(det$proportions_mean), 1.0, tolerance = 1e-10)
    expect_equal(ncol(det$proportions_draws), det$coi_map)
  }

  # Bitwise determinism across thread counts at cohort level
  ph_t1 <- moire::phase_samples(
    fit, sim, max_coi = 4L, samples = 1:4,
    af_mode = "mean", is_samples = 512L, is_max_samples = 1024L,
    num_draws = 100L, num_threads = 1L, seed = 99L
  )
  expect_identical(ph_mean$by_coi$log_z, ph_t1$by_coi$log_z)
  expect_identical(ph_mean$details[[1L]]$proportions_draws, ph_t1$details[[1L]]$proportions_draws)

  # 2) Posterior AF draw averaging (log-mean-exp over S draws + variance propagation)
  ph_draws <- moire::phase_samples(
    fit, sim, max_coi = 3L, samples = 1:2,
    af_mode = "draws", n_af_draws = 4L,
    dropout = TRUE, relatedness = TRUE,
    is_samples = 512L, is_max_samples = 1024L,
    num_draws = 100L, num_threads = 2L, seed = 42L
  )
  expect_s3_class(ph_draws, "moire_phased")
  expect_equal(ph_draws$settings$n_af_draws, 4L)
  expect_true(all(is.finite(ph_draws$samples$template_scale_mean)))
  expect_true(all(is.finite(ph_draws$samples$urn_r_mean)))
  expect_true(all(is.finite(ph_draws$samples$log_z_se) & ph_draws$samples$log_z_se >= 0))

  # 3) On-disk moire_store
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")
  out_dir <- tempfile("moire_phased_store_")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  store <- moire::run_mcmc(
    sim, is_missing = sim$is_missing,
    burnin = 20L, samples_per_chain = 20L, thin = 1L,
    pt_chains = 1L, output_dir = out_dir, window = 10L,
    verbose = FALSE, seed = 11L
  )
  store_reopened <- moire::open_moire_store(out_dir)
  ph_store <- moire::phase_samples(
    store_reopened, max_coi = 3L, samples = 1:3,
    af_mode = "mean", is_samples = 512L, is_max_samples = 1024L,
    num_draws = 100L, num_threads = 2L, seed = 77L
  )
  expect_s3_class(ph_store, "moire_phased")
  expect_equal(nrow(ph_store$samples), 3L)
  expect_true(all(is.finite(ph_store$samples$log_z_map)))

  # 4) Multi-population fit (vectorized membership-weighted posterior AFs + draws)
  set.seed(606)
  freqs2 <- moire::simulate_f_model_freqs(num_loci = 8L, num_alleles = 5L, drift = 0.20, num_populations = 2L)
  s_a <- moire::simulate_data(
    coi_rate = 1.8, num_samples = 6L, allele_freqs = freqs2[[1L]],
    epsilon_pos = 0.005, epsilon_neg = 0.05,
    within_host_evenness = 1.0, read_depth = c(300, 600),
    detection_floor = 0.01, sample_ids = paste0("A", 1:6)
  )
  s_b <- moire::simulate_data(
    coi_rate = 2.5, num_samples = 6L, allele_freqs = freqs2[[2L]],
    epsilon_pos = 0.005, epsilon_neg = 0.05,
    within_host_evenness = 1.0, read_depth = c(300, 600),
    detection_floor = 0.01, sample_ids = paste0("B", 1:6)
  )
  sim2 <- moire::combine_simulated_data(s_a, s_b)
  fit2 <- moire::run_mcmc(
    sim2, is_missing = sim2$is_missing,
    num_populations = 2L, population_coi = TRUE,
    burnin = 25L, samples_per_chain = 25L, thin = 1L,
    pt_chains = 1L, verbose = FALSE, seed = 21L
  )
  ph2_mean <- moire::phase_samples(
    fit2, sim2, max_coi = 3L, samples = c("A1", "B1"),
    af_mode = "mean", is_samples = 256L, is_max_samples = 512L,
    num_draws = 80L, num_threads = 2L, seed = 31L
  )
  ph2_draws <- moire::phase_samples(
    fit2, sim2, max_coi = 3L, samples = c("A1", "B1"),
    af_mode = "draws", n_af_draws = 3L, is_samples = 256L, is_max_samples = 512L,
    num_draws = 80L, num_threads = 2L, seed = 31L
  )
  expect_equal(ph2_mean$samples$sample_id, c("A1", "B1"))
  expect_equal(ph2_draws$samples$sample_id, c("A1", "B1"))
  expect_true(all(is.finite(ph2_mean$samples$log_z_map)))
  expect_true(all(is.finite(ph2_draws$samples$log_z_map)))

  # 5) Fork safety: scoped thread pool leaves no live workers across mclapply()
  if (.Platform$OS.type == "unix") {
    fork_res <- parallel::mclapply(1:2, function(k) {
      moire::phase_samples(
        fit, sim, max_coi = 2L, samples = k,
        is_samples = 128L, is_max_samples = 256L,
        num_draws = 50L, num_threads = 2L, seed = 50L + k
      )$samples$log_z_map
    }, mc.cores = 2L)
    expect_true(all(vapply(fork_res, is.finite, logical(1))))
  }
})

test_that("internal .Call boundary checks reject out-of-range locus_lengths, eps, p, and AF dims", {
  cm_bad <- matrix(c(10L, 5L, 0L, 8L, 2L, 0L), nrow = 2L, byrow = TRUE)
  af_ok <- matrix(c(0.5, 0.3, 0.2, 0.4, 0.4, 0.2), nrow = 2L, byrow = TRUE)
  expect_error(
    moire:::phased_folded_is_cohort_cpp(
      counts_list = list(cm_bad), active_list = list(c(TRUE, TRUE)),
      locus_lengths = c(3L, 4L), af_draws_list = list(list(af_ok)), max_coi = 2L
    ),
    "locus_lengths"
  )
  expect_error(
    moire:::phased_target_eval_cpp(
      counts = cm_bad, locus_lengths = c(3L, 4L), coi = 2L, x = c(0, 0, 4.6),
      allele_freqs = af_ok
    ),
    "locus_lengths"
  )
  expect_error(
    moire:::phased_target_eval_cpp(
      counts = cm_bad, locus_lengths = c(3L, 3L), coi = 2L, x = c(0, 0, 4.6),
      allele_freqs = matrix(0.5, nrow = 2L, ncol = 2L)
    ),
    "allele_freqs"
  )
  expect_error(
    moire:::phased_dp_eval_cpp(
      counts = cm_bad, locus_lengths = c(3L, 3L), p = c(0.6, 0.4),
      read_disp = 100, eps = 1.5
    ),
    "eps"
  )
  expect_error(
    moire:::phased_dp_eval_cpp(
      counts = cm_bad, locus_lengths = c(3L, 3L), p = c(0.6, 0.6),
      read_disp = 100, eps = 0.01
    ),
    "sum to 1"
  )
})
