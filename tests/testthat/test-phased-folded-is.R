# Exact subset DP, biomass allelic dropout, Balding-Nichols relatedness,
# Helmert ILR Weyl-cone folded IS, and end-to-end phase_samples() tests.

# Brute-force reference for classical Dirichlet-multinomial locus marginal
# over all L^m ordered strain-to-allele assignments.
bf_classical_locus <- function(counts, af, p, kappa, eps, eps_stab = 1e-12) {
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
    alpha <- kappa * ((1 - eps) * y + eps / a_l) + eps_stab
    a0 <- sum(alpha)
    dm <- lg_tot + lgamma(a0) - lgamma(tot + a0) +
      sum(lgamma(counts + alpha) - lgamma(alpha))
    lterms[r] <- log_pr + dm
  }
  mx <- max(lterms)
  mx + log(sum(exp(lterms - mx)))
}

# Brute-force reference for biomass allelic dropout locus marginal over all
# non-empty survivor masks S and all L^|S| ordered surviving allele tuples.
bf_dropout_locus <- function(counts, af, p, kappa, eps, biomass, eta = 1.0,
                             eps_stab = 1e-12, r_ibd = NULL) {
  a_l <- length(counts)
  coi <- length(p)
  tot <- sum(counts)
  af <- af / sum(af)
  lam <- biomass * eta * p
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
    keff <- (kappa * ws) / (kappa + ws + 1.0)
    s_cnt <- length(surv)
    grid <- expand.grid(rep(list(seq_len(a_l)), s_cnt))
    for (row_i in seq_len(nrow(grid))) {
      asgn <- as.integer(grid[row_i, ])
      if (is.null(r_ibd)) {
        log_pr <- sum(log(af[asgn]))
      } else {
        # Exact Balding-Nichols / Polya-urn prior with arbitrary allele_freqs
        tab <- tabulate(asgn, nbins = a_l)
        log_num <- 0.0
        for (a in which(tab > 0L)) {
          for (j in 0:(tab[a] - 1L)) {
            log_num <- log_num + log((1 - r_ibd) * af[a] + j * r_ibd)
          }
        }
        log_den <- sum(log(1 - r_ibd + (0:(s_cnt - 1L)) * r_ibd))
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
bf_relatedness_classical_locus <- function(counts, af, p, kappa, eps, r_ibd,
                                           eps_stab = 1e-12) {
  a_l <- length(counts)
  coi <- length(p)
  tot <- sum(counts)
  if (tot <= 0 || a_l < 2) return(0.0)
  af <- af / sum(af)
  grid <- expand.grid(rep(list(seq_len(a_l)), coi))
  lg_tot <- lgamma(tot + 1) - sum(lgamma(counts + 1))
  log_den <- sum(log(1 - r_ibd + (0:(coi - 1L)) * r_ibd))
  lterms <- numeric(nrow(grid))
  for (r in seq_len(nrow(grid))) {
    asgn <- as.integer(grid[r, ])
    tab <- tabulate(asgn, nbins = a_l)
    log_num <- 0.0
    for (a in which(tab > 0L)) {
      for (j in 0:(tab[a] - 1L)) {
        log_num <- log_num + log((1 - r_ibd) * af[a] + j * r_ibd)
      }
    }
    y <- numeric(a_l)
    for (k in seq_len(coi)) y[asgn[k]] <- y[asgn[k]] + p[k]
    alpha <- kappa * ((1 - eps) * y + eps / a_l) + eps_stab
    a0 <- sum(alpha)
    dm <- lg_tot + lgamma(a0) - lgamma(tot + a0) +
      sum(lgamma(counts + alpha) - lgamma(alpha))
    lterms[r] <- (log_num - log_den) + dm
  }
  mx <- max(lterms)
  mx + log(sum(exp(lterms - mx)))
}

# Simulate phased read-count data for one sample from the exact generative model.
sim_phased_sample <- function(p_true, af_list, kappa = 120, eps = 0.004,
                              depth = 400L, biomass = Inf, r_ibd = 0.0,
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

    # Draw strain alleles via Polya urn (r_ibd == 0 reduces to i.i.d. af).
    alleles <- integer(coi)
    urn_counts <- integer(a_l)
    for (k in seq_len(coi)) {
      if (k == 1L || r_ibd <= 0.0) {
        probs <- af
      } else {
        probs <- ((1 - r_ibd) * af + r_ibd * urn_counts) / (1 - r_ibd + (k - 1L) * r_ibd)
      }
      a_draw <- sample.int(a_l, 1L, prob = probs)
      alleles[k] <- a_draw
      urn_counts[a_draw] <- urn_counts[a_draw] + 1L
    }

    if (is.finite(biomass)) {
      n_mol <- stats::rpois(coi, biomass * p_true)
      if (sum(n_mol) == 0L) next
      y <- numeric(a_l)
      for (k in seq_len(coi)) {
        if (n_mol[k] > 0L) y[alleles[k]] <- y[alleles[k]] + n_mol[k]
      }
      y <- y / sum(y)
      w_tot <- sum(n_mol)
      keff <- (kappa * w_tot) / (kappa + w_tot + 1.0)
    } else {
      y <- numeric(a_l)
      for (k in seq_len(coi)) y[alleles[k]] <- y[alleles[k]] + p_true[k]
      keff <- kappa
    }

    alpha <- keff * ((1 - eps) * y + eps / a_l) + 1e-12
    q_draw <- stats::rgamma(a_l, shape = alpha, rate = 1.0)
    q_draw <- q_draw / sum(q_draw)
    counts[l, seq_len(a_l)] <- as.integer(stats::rmultinom(1L, depth, q_draw))
  }

  list(counts = counts, locus_lengths = lens, allele_freqs = af_mat)
}

test_that("exact subset DP matches brute force (<= 1e-10) and finite-diff gradients (<= 1e-7) for m = 1..4", {
  # Include heterogeneous allele counts, zero-read catalogue alleles, and a homozygous locus.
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
  kappa <- c(60.0, 85.0, 45.0, 110.0)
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
    # Classical mode parity vs brute force
    res <- moire:::phased_dp_eval_cpp(
      counts, lens, p, kappa, eps, allele_freqs = af,
      dropout_enabled = FALSE, relatedness_enabled = FALSE, want_grad = TRUE
    )
    bf_ll <- sum(vapply(seq_len(nrow(counts)), function(l) {
      a_l <- lens[l]
      bf_classical_locus(counts[l, seq_len(a_l)], af[l, seq_len(a_l)], p, kappa[l], eps)
    }, numeric(1)))
    expect_lt(abs(res$log_lik - bf_ll), 1e-10)

    # Central finite-diff gradients for p, kappa, eps
    for (k in seq_len(coi)) {
      pp <- p; pp[k] <- pp[k] + h_p
      pm <- p; pm[k] <- pm[k] - h_p
      fd <- (moire:::phased_dp_eval_cpp(counts, lens, pp, kappa, eps, allele_freqs = af, want_grad = FALSE)$log_lik -
             moire:::phased_dp_eval_cpp(counts, lens, pm, kappa, eps, allele_freqs = af, want_grad = FALSE)$log_lik) / (2 * h_p)
      expect_lt(abs(res$grad_p[k] - fd) / max(1.0, abs(fd)), 1e-7)
    }
    for (l in seq_len(nrow(counts))) {
      hk <- 1e-4 * kappa[l]
      kp <- kappa; kp[l] <- kp[l] + hk
      km <- kappa; km[l] <- km[l] - hk
      fd <- (moire:::phased_dp_eval_cpp(counts, lens, p, kp, eps, allele_freqs = af, want_grad = FALSE)$log_lik -
             moire:::phased_dp_eval_cpp(counts, lens, p, km, eps, allele_freqs = af, want_grad = FALSE)$log_lik) / (2 * hk)
      expect_lt(abs(res$grad_kappa[l] - fd) / max(1.0, abs(fd)), 1e-7)
    }
    fd_eps <- (moire:::phased_dp_eval_cpp(counts, lens, p, kappa, eps + h_eps, allele_freqs = af, want_grad = FALSE)$log_lik -
               moire:::phased_dp_eval_cpp(counts, lens, p, kappa, eps - h_eps, allele_freqs = af, want_grad = FALSE)$log_lik) / (2 * h_eps)
    expect_lt(abs(res$grad_eps - fd_eps) / max(1.0, abs(fd_eps)), 1e-7)
  }
})

test_that("biomass dropout DP and Balding-Nichols relatedness DP match brute force (<= 1e-10) and finite-diff grads (<= 1e-7)", {
  # Include a zero-read locus (row 2) to exercise exact all-dropout likelihood and gradient.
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
  kappa <- c(50.0, 40.0, 75.0)
  eps <- 0.015
  biomass <- 12.0
  r_ibd <- 0.42
  h <- 1e-5
  h_bio <- 1e-4 * biomass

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
      counts, lens, p, kappa, eps, allele_freqs = af,
      dropout_enabled = TRUE, biomass = biomass,
      relatedness_enabled = FALSE, want_grad = TRUE
    )
    bf_d <- sum(vapply(seq_len(nrow(counts)), function(l) {
      a_l <- lens[l]
      bf_dropout_locus(counts[l, seq_len(a_l)], af[l, seq_len(a_l)], p, kappa[l], eps, biomass)
    }, numeric(1)))
    expect_lt(abs(res_d$log_lik - bf_d), 1e-10)

    fd_bio <- (moire:::phased_dp_eval_cpp(counts, lens, p, kappa, eps, allele_freqs = af,
                 dropout_enabled = TRUE, biomass = biomass + h_bio, want_grad = FALSE)$log_lik -
               moire:::phased_dp_eval_cpp(counts, lens, p, kappa, eps, allele_freqs = af,
                 dropout_enabled = TRUE, biomass = biomass - h_bio, want_grad = FALSE)$log_lik) / (2 * h_bio)
    expect_lt(abs(res_d$grad_biomass - fd_bio) / max(1.0, abs(fd_bio)), 1e-7)

    # 2) Classical + Relatedness parity + grads (positive-read loci)
    counts_pos <- counts[c(1L, 3L), , drop = FALSE]
    lens_pos <- lens[c(1L, 3L)]
    af_pos <- af[c(1L, 3L), , drop = FALSE]
    kap_pos <- kappa[c(1L, 3L)]
    res_rc <- moire:::phased_dp_eval_cpp(
      counts_pos, lens_pos, p, kap_pos, eps, allele_freqs = af_pos,
      dropout_enabled = FALSE, relatedness_enabled = TRUE, r_ibd = r_ibd, want_grad = TRUE
    )
    bf_rc <- sum(vapply(seq_len(nrow(counts_pos)), function(l) {
      a_l <- lens_pos[l]
      bf_relatedness_classical_locus(counts_pos[l, seq_len(a_l)], af_pos[l, seq_len(a_l)], p, kap_pos[l], eps, r_ibd)
    }, numeric(1)))
    expect_lt(abs(res_rc$log_lik - bf_rc), 1e-10)

    # Exact r = 0 reduction to classical subset DP
    res_r0 <- moire:::phased_dp_eval_cpp(
      counts_pos, lens_pos, p, kap_pos, eps, allele_freqs = af_pos,
      dropout_enabled = FALSE, relatedness_enabled = TRUE, r_ibd = 0.0, want_grad = FALSE
    )
    res_cl <- moire:::phased_dp_eval_cpp(
      counts_pos, lens_pos, p, kap_pos, eps, allele_freqs = af_pos,
      dropout_enabled = FALSE, relatedness_enabled = FALSE, want_grad = FALSE
    )
    expect_lt(abs(res_r0$log_lik - res_cl$log_lik), 1e-11)

    # 3) Dropout + Relatedness parity + all gradients (p, kappa, eps, biomass, r_ibd)
    res_dr <- moire:::phased_dp_eval_cpp(
      counts, lens, p, kappa, eps, allele_freqs = af,
      dropout_enabled = TRUE, biomass = biomass,
      relatedness_enabled = TRUE, r_ibd = r_ibd, want_grad = TRUE
    )
    bf_dr <- sum(vapply(seq_len(nrow(counts)), function(l) {
      a_l <- lens[l]
      bf_dropout_locus(counts[l, seq_len(a_l)], af[l, seq_len(a_l)], p, kappa[l], eps, biomass, r_ibd = r_ibd)
    }, numeric(1)))
    expect_lt(abs(res_dr$log_lik - bf_dr), 1e-10)

    for (k in seq_len(coi)) {
      pp <- p; pp[k] <- pp[k] + h
      pm <- p; pm[k] <- pm[k] - h
      fd <- (moire:::phased_dp_eval_cpp(counts, lens, pp, kappa, eps, allele_freqs = af,
               dropout_enabled = TRUE, biomass = biomass, relatedness_enabled = TRUE, r_ibd = r_ibd, want_grad = FALSE)$log_lik -
             moire:::phased_dp_eval_cpp(counts, lens, pm, kappa, eps, allele_freqs = af,
               dropout_enabled = TRUE, biomass = biomass, relatedness_enabled = TRUE, r_ibd = r_ibd, want_grad = FALSE)$log_lik) / (2 * h)
      expect_lt(abs(res_dr$grad_p[k] - fd) / max(1.0, abs(fd)), 1e-7)
    }
    fd_r <- (moire:::phased_dp_eval_cpp(counts, lens, p, kappa, eps, allele_freqs = af,
               dropout_enabled = TRUE, biomass = biomass, relatedness_enabled = TRUE, r_ibd = r_ibd + h, want_grad = FALSE)$log_lik -
             moire:::phased_dp_eval_cpp(counts, lens, p, kappa, eps, allele_freqs = af,
               dropout_enabled = TRUE, biomass = biomass, relatedness_enabled = TRUE, r_ibd = r_ibd - h, want_grad = FALSE)$log_lik) / (2 * h)
    expect_lt(abs(res_dr$grad_r - fd_r) / max(1.0, abs(fd_r)), 1e-7)

    fd_b <- (moire:::phased_dp_eval_cpp(counts, lens, p, kappa, eps, allele_freqs = af,
               dropout_enabled = TRUE, biomass = biomass + h_bio, relatedness_enabled = TRUE, r_ibd = r_ibd, want_grad = FALSE)$log_lik -
             moire:::phased_dp_eval_cpp(counts, lens, p, kappa, eps, allele_freqs = af,
               dropout_enabled = TRUE, biomass = biomass - h_bio, relatedness_enabled = TRUE, r_ibd = r_ibd, want_grad = FALSE)$log_lik) / (2 * h_bio)
    expect_lt(abs(res_dr$grad_biomass - fd_b) / max(1.0, abs(fd_b)), 1e-7)
  }

  # B -> inf limit matches classical subset DP
  p_lim <- c(0.25, 0.75)
  counts_pos <- counts[c(1L, 3L), , drop = FALSE]
  lens_pos <- lens[c(1L, 3L)]
  af_pos <- af[c(1L, 3L), , drop = FALSE]
  kap_pos <- kappa[c(1L, 3L)]
  ll_hi_b <- moire:::phased_dp_eval_cpp(
    counts_pos, lens_pos, p_lim, kap_pos, eps, allele_freqs = af_pos,
    dropout_enabled = TRUE, biomass = 1e9, want_grad = FALSE
  )$log_lik
  ll_cl <- moire:::phased_dp_eval_cpp(
    counts_pos, lens_pos, p_lim, kap_pos, eps, allele_freqs = af_pos,
    dropout_enabled = FALSE, want_grad = FALSE
  )$log_lik
  expect_lt(abs(ll_hi_b - ll_cl), 1e-5)
})

test_that("Folded-IS recovers equal-p ties (m = 3, 4) and unbalanced samples (m = 2..5) with PSIS k_hat < 0.7 and bitwise determinism", {
  set.seed(101)
  af_list <- replicate(25L, {
    v <- stats::rgamma(6L, shape = 2.0, rate = 1.0)
    v / sum(v)
  }, simplify = FALSE)

  # Equal-p ties at m = 3 and m = 4
  for (m in c(3L, 4L)) {
    p_eq <- rep(1.0 / m, m)
    sim <- sim_phased_sample(p_eq, af_list, kappa = 150, eps = 0.003, depth = 500L, seed = 200L + m)
    res <- moire:::phased_folded_is_sample_cpp(
      sim$counts, sim$locus_lengths, coi = m, allele_freqs = sim$allele_freqs,
      kappa = 150, is_samples = 2048L, is_max_samples = 4096L,
      num_draws = 400L, num_threads = 2L, seed = 77L
    )
    expect_lt(res$psis_k_hat, 0.70)
    expect_gt(res$ess, 100)
    expect_gt(res$stabilizer_order, 1L)
    p_hat <- colMeans(res$p_draws)
    expect_lt(max(abs(p_hat - p_eq)), 0.06)
  }

  # Unbalanced samples across m = 2..5
  unbal_cases <- list(
    c(0.12, 0.88),
    c(0.08, 0.30, 0.62),
    c(0.07, 0.18, 0.30, 0.45),
    c(0.06, 0.12, 0.20, 0.27, 0.35)
  )
  for (idx in seq_along(unbal_cases)) {
    p_true <- unbal_cases[[idx]]
    m <- length(p_true)
    sim <- sim_phased_sample(p_true, af_list, kappa = 180, eps = 0.003, depth = 600L, seed = 300L + m)
    res <- moire:::phased_folded_is_sample_cpp(
      sim$counts, sim$locus_lengths, coi = m, allele_freqs = sim$allele_freqs,
      kappa = 180, is_samples = 2048L, is_max_samples = 4096L,
      num_draws = 400L, num_threads = 2L, seed = 88L + m
    )
    expect_lt(res$psis_k_hat, 0.70)
    p_hat <- colMeans(res$p_draws)
    expect_lt(max(abs(p_hat - p_true)), 0.06)
  }

  # Exact bitwise determinism across num_threads = 1, 2, 4
  sim_det <- sim_phased_sample(c(0.15, 0.35, 0.50), af_list, kappa = 140, eps = 0.004, depth = 500L, seed = 404L)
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

test_that("end-to-end run_mcmc() -> phase_samples() works on both moire_fit and moire_store", {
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
  # Posterior COI weights sum to 1 per sample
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

  # 2) Posterior AF draw averaging (log-mean-exp over S draws)
  ph_draws <- moire::phase_samples(
    fit, sim, max_coi = 3L, samples = 1:2,
    af_mode = "draws", n_af_draws = 4L,
    dropout = TRUE, relatedness = TRUE,
    is_samples = 512L, is_max_samples = 1024L,
    num_draws = 100L, num_threads = 2L, seed = 42L
  )
  expect_s3_class(ph_draws, "moire_phased")
  expect_equal(ph_draws$settings$n_af_draws, 4L)
  expect_true(all(is.finite(ph_draws$samples$biomass_mean)))
  expect_true(all(is.finite(ph_draws$samples$r_ibd_mean)))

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

  # 4) Multi-population fit (membership-weighted posterior AFs + draws)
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
