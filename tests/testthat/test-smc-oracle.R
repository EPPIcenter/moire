# Adaptive-tempering SMC validation oracle (Stage 7A) and SMC burn-in
# initializer (Stage 7B) tests (src/smc.h, src/smc.cpp).

# Exact analytical log Z and posterior expectations for K = 1 independent
# strains with BinaryObservationModel and max_coi <= 2.
# Because m_i in {1, 2}, each transmission term P(g_{il} | m_i, p_l) is a
# monomial in p_l, so p_l integrates analytically via Dirichlet-Multinomial,
# (eps_pos_i, eps_neg_i) integrate per sample via 1D quadrature, and lambda
# integrates via 1D quadrature over (min_mean_coi, max_coi).
exact_k1_marginal <- function(data, args) {
  n_samples <- length(data$sample_ids)
  n_loci <- length(data$loci)
  max_coi <- as.integer(args$max_coi)
  stopifnot(max_coi == 2L)
  n_alleles <- vapply(data$data, function(x) length(x[[1]]), integer(1))
  is_missing <- args$is_missing

  # 1. Exact lambda-marginal prior P(m_1, ..., m_N) over all 2^N COI vectors.
  lo_lam <- 1e-5
  hi_lam <- max_coi
  lam_mass <- stats::pgamma(hi_lam, shape = args$mean_coi_shape,
                            scale = args$mean_coi_scale) -
    stats::pgamma(lo_lam, shape = args$mean_coi_shape,
                  scale = args$mean_coi_scale)
  lam_log_prior <- function(sum_m) {
    integrand <- function(lam) {
      # P(m_i | lam) = (lam^{m_i} / m_i!) / (lam + lam^2 / 2)
      # Prod_i (lam^{m_i} / m_i!) = lam^{sum_m} / 2^{n_m2}
      n_m2 <- sum_m - n_samples
      log_p <- sum_m * log(lam) - n_m2 * log(2) -
        n_samples * log(lam + 0.5 * lam^2) +
        stats::dgamma(lam, shape = args$mean_coi_shape,
                      scale = args$mean_coi_scale, log = TRUE) -
        log(lam_mass)
      exp(log_p)
    }
    res <- stats::integrate(integrand, lo_lam, hi_lam, rel.tol = 1e-11,
                            abs.tol = 1e-14, subdivisions = 200L)
    log(res$value)
  }
  lam_prior_by_sum <- vapply(seq(n_samples, 2L * n_samples), lam_log_prior,
                             numeric(1))
  lam_mean_by_sum <- vapply(seq(n_samples, 2L * n_samples), function(sum_m) {
    n_m2 <- sum_m - n_samples
    num <- stats::integrate(function(lam) {
      log_p <- log(lam) + sum_m * log(lam) - n_m2 * log(2) -
        n_samples * log(lam + 0.5 * lam^2) +
        stats::dgamma(lam, shape = args$mean_coi_shape,
                      scale = args$mean_coi_scale, log = TRUE) -
        log(lam_mass)
      exp(log_p)
    }, lo_lam, hi_lam, rel.tol = 1e-11, abs.tol = 1e-14, subdivisions = 200L)$value
    num / exp(lam_prior_by_sum[sum_m - n_samples + 1L])
  }, numeric(1))

  # 2. Per-sample (m, g) options and exact eps_pos / eps_neg marginal obs terms.
  sample_states <- lapply(seq_len(n_samples), function(i) {
    per_m <- list()
    for (m in seq_len(max_coi)) {
      loc_opts <- lapply(seq_len(n_loci), function(l) {
        if (is_missing[l, i]) {
          return(list(integer(0)))
        }
        A <- n_alleles[l]
        out <- list()
        for (mask in seq_len(bitwShiftL(1L, A) - 1L)) {
          alleles <- which(bitwAnd(mask, bitwShiftL(1L, seq_len(A) - 1L)) != 0L)
          if (length(alleles) <= m) {
            out[[length(out) + 1L]] <- alleles
          }
        }
        out
      })
      grid <- expand.grid(lapply(loc_opts, seq_along), KEEP.OUT.ATTRS = FALSE)
      for (row_idx in seq_len(nrow(grid))) {
        lat <- lapply(seq_len(n_loci), function(l) loc_opts[[l]][[grid[row_idx, l]]])
        # Compute per-locus confusion counts to integrate eps_pos and eps_neg.
        tp_v <- integer(n_loci)
        fn_v <- integer(n_loci)
        fp_v <- integer(n_loci)
        tn_v <- integer(n_loci)
        for (l in seq_len(n_loci)) {
          if (is_missing[l, i]) next
          obs <- data$data[[l]][[i]]
          obs_pos <- sum(obs == 1L)
          tp <- sum(obs[lat[[l]]] == 1L)
          fn <- length(lat[[l]]) - tp
          fp <- obs_pos - tp
          tn <- n_alleles[l] - obs_pos - fn
          tp_v[l] <- tp
          fn_v[l] <- fn
          fp_v[l] <- fp
          tn_v[l] <- tn
        }
        obs_pos_int <- stats::integrate(function(ep) {
          lp <- stats::dbeta(ep, args$eps_pos_alpha, args$eps_pos_beta, log = TRUE)
          for (l in seq_len(n_loci)) {
            if (is_missing[l, i]) next
            q <- ep * args$max_eps_pos / n_alleles[l]
            if (fp_v[l] > 0L) lp <- lp + fp_v[l] * log(q)
            if (tn_v[l] > 0L) lp <- lp + tn_v[l] * log1p(-q)
          }
          exp(lp)
        }, 0, 1, rel.tol = 1e-11, abs.tol = 1e-14)$value
        obs_neg_int <- stats::integrate(function(en) {
          lp <- stats::dbeta(en, args$eps_neg_alpha, args$eps_neg_beta, log = TRUE)
          for (l in seq_len(n_loci)) {
            if (is_missing[l, i]) next
            q <- en * args$max_eps_neg / n_alleles[l]
            if (fn_v[l] > 0L) lp <- lp + fn_v[l] * log(q)
            if (tp_v[l] > 0L) lp <- lp + tp_v[l] * log1p(-q)
          }
          exp(lp)
        }, 0, 1, rel.tol = 1e-11, abs.tol = 1e-14)$value
        per_m[[length(per_m) + 1L]] <- list(
          m = m,
          latent = lat,
          log_obs = log(obs_pos_int) + log(obs_neg_int)
        )
      }
    }
    per_m
  })

  # 3. Sum over all joint (m, g) combinations, integrating p_l analytically.
  # Precompute per-locus allele counts and factor-of-2 exponents per sample state.
  log_gamma_A <- lgamma(n_alleles)
  counts_by_sample <- lapply(seq_len(n_samples), function(i) {
    sts <- sample_states[[i]]
    lapply(sts, function(st) {
      c_list <- lapply(seq_len(n_loci), function(l) {
        cnt <- integer(n_alleles[l])
        if (!is_missing[l, i]) {
          lat <- st$latent[[l]]
          if (length(lat) == 1L) {
            cnt[lat] <- st$m
          } else {
            cnt[lat] <- 1L
          }
        }
        cnt
      })
      n2 <- sum(vapply(seq_len(n_loci), function(l) {
        !is_missing[l, i] && length(st$latent[[l]]) == 2L
      }, logical(1)))
      list(m = st$m, log_obs = st$log_obs, counts = c_list, n2 = n2)
    })
  })

  n_st <- lengths(counts_by_sample)
  total_states <- prod(n_st)
  log_weights <- numeric(total_states)
  coi_mat <- matrix(0L, nrow = total_states, ncol = n_samples)
  idx_grid <- as.matrix(expand.grid(lapply(n_st, seq_len), KEEP.OUT.ATTRS = FALSE))
  for (row_i in seq_len(total_states)) {
    picks <- idx_grid[row_i, ]
    sum_m <- 0L
    log_obs_sum <- 0
    n2_sum <- 0L
    for (i in seq_len(n_samples)) {
      st <- counts_by_sample[[i]][[picks[i]]]
      coi_mat[row_i, i] <- st$m
      sum_m <- sum_m + st$m
      log_obs_sum <- log_obs_sum + st$log_obs
      n2_sum <- n2_sum + st$n2
    }
    log_p_int <- n2_sum * log(2)
    for (l in seq_len(n_loci)) {
      tot_cnt <- integer(n_alleles[l])
      for (i in seq_len(n_samples)) {
        tot_cnt <- tot_cnt + counts_by_sample[[i]][[picks[i]]]$counts[[l]]
      }
      log_p_int <- log_p_int + log_gamma_A[l] +
        sum(lgamma(1 + tot_cnt)) - lgamma(n_alleles[l] + sum(tot_cnt))
    }
    log_weights[row_i] <- lam_prior_by_sum[sum_m - n_samples + 1L] +
      log_obs_sum + log_p_int
  }

  peak <- max(log_weights)
  w <- exp(log_weights - peak)
  log_z <- peak + log(sum(w))
  probs <- w / sum(w)
  mean_coi <- as.numeric(colSums(coi_mat * probs))
  sum_m_vec <- rowSums(coi_mat)
  mean_lam <- sum(probs * lam_mean_by_sum[sum_m_vec - n_samples + 1L])
  list(log_z = log_z, mean_coi = mean_coi, mean_lam = mean_lam,
       num_states = total_states)
}

# Exact analytical log Z and posterior expectations for K = 2 unlabelled
# populations with fixed ancestral table (sample_ancestral = FALSE), fixed
# drift prior (hierarchical_drift = FALSE), independent strains, max_coi = 2.
exact_k2_marginal <- function(data, args) {
  n_samples <- length(data$sample_ids)
  n_loci <- length(data$loci)
  max_coi <- as.integer(args$max_coi)
  stopifnot(max_coi == 2L, args$num_populations == 2L)
  n_alleles <- vapply(data$data, function(x) length(x[[1]]), integer(1))
  is_missing <- args$is_missing

  # Pooled empirical ancestral table (matching Chain::empirical_allele_frequencies).
  p_anc <- lapply(seq_len(n_loci), function(l) {
    cnt <- rep(1, n_alleles[l])
    for (i in seq_len(n_samples)) {
      if (!is_missing[l, i]) cnt <- cnt + data$data[[l]][[i]]
    }
    cnt / sum(cnt)
  })

  # 1. Exact lambda-marginal prior P(m_1, ..., m_N).
  lo_lam <- 1e-5
  hi_lam <- max_coi
  lam_mass <- stats::pgamma(hi_lam, shape = args$mean_coi_shape,
                            scale = args$mean_coi_scale) -
    stats::pgamma(lo_lam, shape = args$mean_coi_shape,
                  scale = args$mean_coi_scale)
  lam_prior_by_sum <- vapply(seq(n_samples, 2L * n_samples), function(sum_m) {
    n_m2 <- sum_m - n_samples
    res <- stats::integrate(function(lam) {
      exp(sum_m * log(lam) - n_m2 * log(2) -
            n_samples * log(lam + 0.5 * lam^2) +
            stats::dgamma(lam, shape = args$mean_coi_shape,
                          scale = args$mean_coi_scale, log = TRUE) -
            log(lam_mass))
    }, lo_lam, hi_lam, rel.tol = 1e-11, abs.tol = 1e-14, subdivisions = 200L)
    log(res$value)
  }, numeric(1))

  # 2. Exact Beta-Binomial prior on labels z given pi ~ Dir(alpha, alpha).
  a_pop <- args$population_concentration
  label_log_prior <- function(n1, n2) {
    lgamma(sum(a_pop)) - sum(lgamma(a_pop)) +
      lgamma(a_pop[1] + n1) + lgamma(a_pop[2] + n2) -
      lgamma(sum(a_pop) + n1 + n2)
  }

  # 3. 1D quadrature grid for truncated Beta drift F_k on [1e-6, max_population_drift].
  lo_f <- 1e-6
  hi_f <- args$max_population_drift
  f_mass <- stats::pbeta(hi_f, args$drift_alpha, args$drift_beta) -
    stats::pbeta(lo_f, args$drift_alpha, args$drift_beta)
  # Midpoint quadrature in quantile space of the truncated Beta (exact to <1e-6).
  n_q <- 48L
  u_q <- (seq_len(n_q) - 0.5) / n_q
  p_lo <- stats::pbeta(lo_f, args$drift_alpha, args$drift_beta)
  f_grid <- stats::qbeta(p_lo + u_q * f_mass, args$drift_alpha, args$drift_beta)
  theta_grid <- (1 - f_grid) / f_grid
  log_w_f <- -log(n_q)

  # Precompute vectorized Dirichlet-Multinomial log integral over F_k for all
  # observed count combinations of a population at the 2 biallelic loci.
  # Vectorized over all (m, g) rows at once.
  pop_log_dm_vec <- function(c1_a, c1_b, c2_a, c2_b) {
    keys <- paste(c1_a, c1_b, c2_a, c2_b, sep = ",")
    u_keys <- unique(keys)
    idx <- match(keys, u_keys)
    parts <- do.call(rbind, lapply(strsplit(u_keys, ",", fixed = TRUE), as.integer))
    ua1 <- parts[, 1]; ub1 <- parts[, 2]
    ua2 <- parts[, 3]; ub2 <- parts[, 4]
    s1 <- ua1 + ub1; s2 <- ua2 + ub2
    n_u <- length(u_keys)
    mat <- matrix(0, nrow = n_u, ncol = n_q)
    for (qi in seq_len(n_q)) {
      th <- theta_grid[qi]
      al1 <- args$ancestral_offset + th * p_anc[[1]]
      al2 <- args$ancestral_offset + th * p_anc[[2]]
      t1 <- ifelse(s1 > 0L,
                   lgamma(sum(al1)) - lgamma(sum(al1) + s1) +
                     lgamma(al1[1] + ua1) - lgamma(al1[1]) +
                     lgamma(al1[2] + ub1) - lgamma(al1[2]), 0)
      t2 <- ifelse(s2 > 0L,
                   lgamma(sum(al2)) - lgamma(sum(al2) + s2) +
                     lgamma(al2[1] + ua2) - lgamma(al2[1]) +
                     lgamma(al2[2] + ub2) - lgamma(al2[2]), 0)
      mat[, qi] <- t1 + t2
    }
    pk <- apply(mat, 1, max)
    u_val <- pk + log(rowSums(exp(mat - pk))) + log_w_f
    u_val[idx]
  }

  # 4. Per-sample (m, g) states and exact eps_pos / eps_neg integrals.
  sample_states <- lapply(seq_len(n_samples), function(i) {
    out <- list()
    for (m in seq_len(max_coi)) {
      loc_opts <- lapply(seq_len(n_loci), function(l) {
        if (is_missing[l, i]) return(list(integer(0)))
        A <- n_alleles[l]
        res <- list()
        for (mask in seq_len(bitwShiftL(1L, A) - 1L)) {
          alleles <- which(bitwAnd(mask, bitwShiftL(1L, seq_len(A) - 1L)) != 0L)
          if (length(alleles) <= m) res[[length(res) + 1L]] <- alleles
        }
        res
      })
      grid <- expand.grid(lapply(loc_opts, seq_along), KEEP.OUT.ATTRS = FALSE)
      for (r in seq_len(nrow(grid))) {
        lat <- lapply(seq_len(n_loci), function(l) loc_opts[[l]][[grid[r, l]]])
        tp_v <- fn_v <- fp_v <- tn_v <- integer(n_loci)
        c_vec <- integer(4L)
        n2 <- 0L
        for (l in seq_len(n_loci)) {
          if (!is_missing[l, i]) {
            obs <- data$data[[l]][[i]]
            obs_pos <- sum(obs == 1L)
            tp <- sum(obs[lat[[l]]] == 1L)
            fn <- length(lat[[l]]) - tp
            fp <- obs_pos - tp
            tn <- n_alleles[l] - obs_pos - fn
            tp_v[l] <- tp; fn_v[l] <- fn; fp_v[l] <- fp; tn_v[l] <- tn
            off <- (l - 1L) * 2L
            if (length(lat[[l]]) == 1L) {
              c_vec[off + lat[[l]]] <- m
            } else {
              c_vec[off + lat[[l]]] <- 1L
              n2 <- n2 + 1L
            }
          }
        }
        obs_pos_int <- stats::integrate(function(ep) {
          lp <- stats::dbeta(ep, args$eps_pos_alpha, args$eps_pos_beta, log = TRUE)
          for (l in seq_len(n_loci)) {
            if (is_missing[l, i]) next
            q <- ep * args$max_eps_pos / n_alleles[l]
            if (fp_v[l] > 0L) lp <- lp + fp_v[l] * log(q)
            if (tn_v[l] > 0L) lp <- lp + tn_v[l] * log1p(-q)
          }
          exp(lp)
        }, 0, 1, rel.tol = 1e-11, abs.tol = 1e-14)$value
        obs_neg_int <- stats::integrate(function(en) {
          lp <- stats::dbeta(en, args$eps_neg_alpha, args$eps_neg_beta, log = TRUE)
          for (l in seq_len(n_loci)) {
            if (is_missing[l, i]) next
            q <- en * args$max_eps_neg / n_alleles[l]
            if (fn_v[l] > 0L) lp <- lp + fn_v[l] * log(q)
            if (tp_v[l] > 0L) lp <- lp + tp_v[l] * log1p(-q)
          }
          exp(lp)
        }, 0, 1, rel.tol = 1e-11, abs.tol = 1e-14)$value
        out[[length(out) + 1L]] <- list(
          m = m, c = c_vec, n2 = n2,
          log_obs = log(obs_pos_int) + log(obs_neg_int)
        )
      }
    }
    out
  })

  # 5. Vectorized sum over all z in {1, 2}^N and all (m, g).
  z_grid <- as.matrix(expand.grid(rep(list(1:2), n_samples), KEEP.OUT.ATTRS = FALSE))
  mg_grid <- as.matrix(expand.grid(lapply(sample_states, seq_along),
                                   KEEP.OUT.ATTRS = FALSE))
  n_z <- nrow(z_grid)
  n_mg <- nrow(mg_grid)
  coi_m <- matrix(0L, nrow = n_mg, ncol = n_samples)
  log_obs_v <- numeric(n_mg)
  n2_v <- integer(n_mg)
  c_by_sample <- vector("list", n_samples)
  for (i in seq_len(n_samples)) {
    sts <- sample_states[[i]]
    picks <- mg_grid[, i]
    coi_m[, i] <- vapply(sts, `[[`, integer(1), "m")[picks]
    log_obs_v <- log_obs_v + vapply(sts, `[[`, numeric(1), "log_obs")[picks]
    n2_v <- n2_v + vapply(sts, `[[`, integer(1), "n2")[picks]
    c_mat <- do.call(rbind, lapply(sts, `[[`, "c"))
    c_by_sample[[i]] <- c_mat[picks, , drop = FALSE]
  }
  base_lw <- lam_prior_by_sum[rowSums(coi_m) - n_samples + 1L] +
    log_obs_v + n2_v * log(2)

  log_w_z <- numeric(n_z)
  coi_z <- matrix(0, nrow = n_z, ncol = n_samples)
  for (zi in seq_len(n_z)) {
    zv <- z_grid[zi, ]
    lp_z <- label_log_prior(sum(zv == 1L), sum(zv == 2L))
    c1 <- matrix(0L, nrow = n_mg, ncol = 4L)
    c2 <- matrix(0L, nrow = n_mg, ncol = 4L)
    for (i in seq_len(n_samples)) {
      if (zv[i] == 1L) c1 <- c1 + c_by_sample[[i]] else c2 <- c2 + c_by_sample[[i]]
    }
    lw <- lp_z + base_lw +
      pop_log_dm_vec(c1[, 1], c1[, 2], c1[, 3], c1[, 4]) +
      pop_log_dm_vec(c2[, 1], c2[, 2], c2[, 3], c2[, 4])
    pk <- max(lw)
    w <- exp(lw - pk)
    log_w_z[zi] <- pk + log(sum(w))
    p_mg <- w / sum(w)
    coi_z[zi, ] <- colSums(coi_m * p_mg)
  }

  pk_all <- max(log_w_z)
  w_z <- exp(log_w_z - pk_all)
  log_z <- pk_all + log(sum(w_z))
  p_z <- w_z / sum(w_z)
  mean_coi <- as.numeric(colSums(coi_z * p_z))
  co_assign <- matrix(0, n_samples, n_samples)
  for (zi in seq_len(n_z)) {
    zv <- z_grid[zi, ]
    co_assign <- co_assign + p_z[zi] * outer(zv, zv, `==`)
  }
  list(log_z = log_z, mean_coi = mean_coi, co_assignment = co_assign)
}

test_that("observation-only tempering keeps Chain state error at zero across moves", {
  set.seed(11)
  sim <- moire::simulate_data(
    coi_rate = 2, num_samples = 12,
    locus_freq_alphas = replicate(3, rep(1, 5), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.1,
    clone_sharing_fraction = 0.5, clone_concentration = 2,
    clone_families = TRUE, group_drift = 0.6, family_joining_rate = 0.6
  )
  configs <- list(
    plain = probe_args(sim, max_coi = 6L, burnin = 10L),
    pops = probe_args(sim, num_populations = 2L, population_concentration = 1,
                      max_coi = 6L, burnin = 10L),
    families = probe_args(sim, clone_sharing = TRUE, clone_families = TRUE,
                          group_parents = 2L, max_coi = 6L, burnin = 10L)
  )
  for (nm in names(configs)) {
    res <- moire:::sweep_state_probe(configs[[nm]], sweeps = 15L, obs_temp = 0.37)
    bad <- res[res$fresh > 1e-3 | res$saved > 0 | res$total > 1e-3, ]
    expect_equal(nrow(bad), 0L, info = paste("config:", nm))
  }
})

test_that("smc_oracle_probe returns log_z = 0 when all observations are missing", {
  sim <- slot_probe_data()
  sim$is_missing[,] <- TRUE
  args <- probe_args(sim, allow_relatedness = FALSE, max_coi = 2L, seed = 42L)
  res <- moire:::smc_oracle_probe(args, num_particles = 64L, rejuv_sweeps = 2L)
  expect_equal(res$log_z, 0, tolerance = 1e-12)
  expect_identical(res$n_stages, 1L)
  expect_equal(res$betas, 1, tolerance = 1e-12)
})

test_that("Stage 7A SMC matches exact analytical log_z on slot_probe_data (full model)", {
  data <- slot_probe_data()
  args <- probe_args(
    data,
    allow_relatedness = FALSE,
    max_coi = 2L,
    mean_coi_shape = 2,
    mean_coi_scale = 0.5,
    eps_pos_alpha = 1,
    eps_pos_beta = 19,
    eps_neg_alpha = 2,
    eps_neg_beta = 18,
    burnin = 0L,
    seed = 101L
  )
  exact <- exact_k1_marginal(data, args)
  smc <- moire:::smc_oracle_probe(
    args,
    num_particles = 512L,
    rejuv_sweeps = 5L,
    ess_fraction = 0.5,
    replicates = 2L
  )

  expect_lt(abs(smc$log_z - exact$log_z), 0.1)
  expect_equal(tail(smc$betas, 1), 1, tolerance = 1e-12)
  expect_true(all(diff(smc$betas) > 0))
  expect_true(all(smc$unique_ancestors_trace > 0L))
  # Posterior expectations match within 2.5 SE (with small floor for finite P).
  coi_tol <- pmax(2.5 * smc$mean_coi_se, 0.06)
  expect_true(all(abs(smc$mean_coi - exact$mean_coi) < coi_tol))
  expect_lt(abs(smc$mean_lam_coi[1] - exact$mean_lam), 0.08)
})

test_that("Stage 7A SMC matches exact analytical log_z on small K = 2 unlabelled fixture", {
  set.seed(7)
  sim <- moire::simulate_data(
    coi_rate = 1, num_samples = 3,
    locus_freq_alphas = list(c(3, 1), c(1, 3)),
    epsilon_pos = 0.02, epsilon_neg = 0.1
  )
  args <- probe_args(
    sim,
    num_populations = 2L,
    population_concentration = 1,
    drift_alpha = 2,
    drift_beta = 5,
    hierarchical_drift = FALSE,
    sample_ancestral = FALSE,
    ancestral_offset = 0,
    allow_relatedness = FALSE,
    max_coi = 2L,
    mean_coi_shape = 2,
    mean_coi_scale = 0.5,
    eps_pos_alpha = 1,
    eps_pos_beta = 19,
    eps_neg_alpha = 2,
    eps_neg_beta = 18,
    split_merge_interval = 1L,
    label_gibbs_interval = 1L,
    burnin = 0L,
    seed = 202L
  )
  exact <- exact_k2_marginal(sim, args)
  smc <- moire:::smc_oracle_probe(
    args,
    num_particles = 512L,
    rejuv_sweeps = 6L,
    ess_fraction = 0.5,
    replicates = 2L
  )

  expect_lt(abs(smc$log_z - exact$log_z), 0.1)
  coi_tol <- pmax(2.5 * smc$mean_coi_se, 0.07)
  expect_true(all(abs(smc$mean_coi - exact$mean_coi) < coi_tol))
  expect_lt(max(abs(smc$population_summary$co_assignment - exact$co_assignment)), 0.1)
})

test_that("Stage 7A SMC matches exact state enumeration with clone_sharing and clone_families", {
  set.seed(1)
  data <- moire::simulate_data(
    coi_rate = 1.5, num_samples = 2,
    locus_freq_alphas = list(rep(1, 2), rep(1, 2)),
    epsilon_pos = 0.05, epsilon_neg = 0.1
  )
  held_moves <- c(
    "eps_neg", "eps_pos", "kappa", "p", "drift", "drift_hyper", "p_anc",
    "z", "clone_groups", "pi", "split_merge", "mean_coi", "samples",
    "clone_fill", "clone_concentration", "founder_mismatch", "group_drift",
    "family_joining", "partial_member_rate", "parent_likeness",
    "group_status", "clone_sides", "side_rates", "kin_tables"
  )

  for (gp in c(0L, 2L)) {
    args <- probe_args(
      data,
      allow_relatedness = FALSE,
      clone_sharing = TRUE,
      clone_families = TRUE,
      group_parents = gp,
      descent_share = FALSE,
      parent_sides = FALSE,
      max_coi = 2L,
      max_shared_clones = 2L,
      burnin = 0L,
      seed = 303L + gp
    )
    exact <- moire:::exact_coi_slot_log_z(
      args,
      z = c(0L, 0L),
      rho = 0.5,
      gamma = 1.5,
      eta = 0.1,
      xi = 0.5,
      group_drift = 0.5,
      coi_rate = 1.2
    )
    smc <- moire:::smc_oracle_probe(
      args,
      num_particles = 512L,
      rejuv_sweeps = 5L,
      ess_fraction = 0.5,
      replicates = 2L,
      skip = held_moves,
      fixed_scenario = exact$scenario
    )
    expect_lt(abs(smc$log_z - exact$log_z), 0.1)
    expect_lt(max(abs(smc$mean_coi - exact$mean_coi)), 0.08)
    expect_lt(abs(smc$clone_summary$mean_clones - exact$mean_clones), 0.15)
    expect_lt(abs(smc$clone_summary$mean_shared_clones - exact$mean_shared_clones), 0.15)
    expect_lt(abs(smc$clone_summary$mean_families_2plus - exact$mean_families_2plus), 0.15)
  }
})

test_that("Stage 7A SMC detects planted kernel, initialization, and skipped-move errors", {
  data <- slot_probe_data()
  args <- probe_args(
    data,
    allow_relatedness = FALSE,
    max_coi = 2L,
    mean_coi_shape = 2,
    mean_coi_scale = 0.5,
    eps_pos_alpha = 1,
    eps_pos_beta = 19,
    eps_neg_alpha = 2,
    eps_neg_beta = 18,
    burnin = 0L,
    seed = 404L
  )
  exact <- exact_k1_marginal(data, args)

  # 1. Perturbed target/kernel ratio (rejuvenating at 0.5 * beta).
  broken_ratio <- moire:::smc_oracle_probe(
    args,
    num_particles = 512L,
    rejuv_sweeps = 5L,
    ess_fraction = 0.5,
    replicates = 2L,
    rejuv_temp_scale = 0.5
  )
  expect_gt(abs(broken_ratio$log_z - exact$log_z), 0.3)

  # 2. Heuristic data-driven initializer instead of exact prior draws.
  broken_init <- moire:::smc_oracle_probe(
    args,
    num_particles = 512L,
    rejuv_sweeps = 5L,
    ess_fraction = 0.5,
    replicates = 1L,
    init_mode = "heuristic"
  )
  expect_gt(abs(broken_init$log_z - exact$log_z), 0.5)

  # 3. Skipping latent_genotypes leaves particles frozen at prior draws,
  #    causing severe evidence bias or weight collapse.
  broken_skip <- moire:::smc_oracle_probe(
    args,
    num_particles = 256L,
    rejuv_sweeps = 4L,
    ess_fraction = 0.5,
    replicates = 1L,
    skip = c("latent_genotypes", "m", "samples")
  )
  expect_gt(abs(broken_skip$log_z - exact$log_z), 0.3)
})

test_that("Stage 7A SMC scales cleanly to a 20-sample fixture intractable for enumeration", {
  set.seed(1)
  sim <- moire::simulate_data(
    coi_rate = 2.5, num_samples = 20,
    locus_freq_alphas = replicate(8, rep(1, 5), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.1,
    clone_sharing_fraction = 0.6, clone_concentration = 2,
    clone_families = TRUE, group_drift = 0.6, family_joining_rate = 2 / 3
  )
  args <- probe_args(
    sim,
    allow_relatedness = TRUE,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 2L,
    max_coi = 8L,
    burnin = 0L,
    seed = 505L
  )
  smc <- moire:::smc_oracle_probe(
    args,
    num_particles = 16L,
    rejuv_sweeps = 1L,
    ess_fraction = 0.5,
    replicates = 1L
  )
  expect_true(is.finite(smc$log_z))
  expect_true(is.finite(smc$log_z_se) && smc$log_z_se > 0)
  expect_equal(tail(smc$betas, 1), 1, tolerance = 1e-12)
  expect_gt(smc$n_stages, 1L)
  expect_true(all(is.finite(smc$mean_coi)))
  expect_true(all(is.finite(smc$mean_relatedness)))
})

test_that("Stage 7B warmup = 'smc' integrates with run_mcmc, options, and checkpoints", {
  set.seed(23)
  sim <- moire::simulate_data(
    coi_rate = 2, num_samples = 12,
    locus_freq_alphas = replicate(4, rep(1, 5), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.1
  )

  # Default warmup = "mcmc" is bit-identical to omitting warmup.
  fit_default <- moire::run_mcmc(
    sim, burnin = 20, samples_per_chain = 20, verbose = FALSE, seed = 77L
  )
  fit_mcmc <- moire::run_mcmc(
    sim, burnin = 20, samples_per_chain = 20, verbose = FALSE, seed = 77L,
    warmup = "mcmc"
  )
  expect_identical(fit_default$chains[[1]]$coi, fit_mcmc$chains[[1]]$coi)
  expect_identical(fit_default$chains[[1]]$llik_sample,
                   fit_mcmc$chains[[1]]$llik_sample)
  expect_null(fit_mcmc$chains[[1]]$smc_warmup)

  # Setting smc_* options while warmup = "mcmc" emits the standard warning.
  expect_warning(
    moire:::resolve_mcmc_args(sim, warmup = "mcmc", smc_particles = 16L),
    "smc_particles"
  )
  expect_error(
    moire:::resolve_mcmc_args(sim, warmup = "invalid"),
    "warmup"
  )

  # warmup = "smc" produces valid fit and exact checkpoint reload parity.
  fit_smc <- moire::run_mcmc(
    sim, burnin = 15, samples_per_chain = 20, verbose = FALSE, seed = 77L,
    warmup = "smc", smc_particles = 16L, smc_rejuv_sweeps = 2L
  )
  expect_identical(fit_smc$model$warmup, "smc")
  expect_true(is.list(fit_smc$chains[[1]]$smc_warmup))
  expect_true(is.finite(fit_smc$chains[[1]]$smc_warmup$log_z))
  expect_gt(fit_smc$chains[[1]]$smc_warmup$n_stages, 0L)
  expect_true(all(is.finite(fit_smc$chains[[1]]$llik_sample)))

  # Checkpoint trace parity with warmup = "smc" (in-place vs save/load).
  res <- moire:::resolve_mcmc_args(
    sim, num_populations = 2L, population_concentration = 1,
    burnin = 10, samples_per_chain = 10, pt_chains = 2,
    warmup = "smc", smc_particles = 12L, smc_rejuv_sweeps = 1L,
    verbose = FALSE, seed = 88L
  )
  cargs <- moire:::chain_args(res, 1L)
  trace <- moire:::checkpoint_trace_probe(cargs, sweeps = 20L, checkpoint_every = 5L)
  expect_identical(trace$in_place, trace$resumed)
})
