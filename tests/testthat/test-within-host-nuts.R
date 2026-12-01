# Dense-mass NUTS for per-sample read-count observation parameters:
#   (logit false-positive rate, logit false-negative rate, log within-host evenness),
#   paired with exact conjugate Gibbs for the within-host evenness hierarchy.

wh_count_sim <- function(seed = 1L, n = 20L, loci = 12L, alleles = 6L,
                         kappa = 1.0, eps_pos = 0.03, eps_neg = 0.08) {
  set.seed(seed)
  moire::simulate_data(
    coi_rate = 2.5, num_samples = n,
    locus_freq_alphas = replicate(loci, rep(1, alleles), simplify = FALSE),
    epsilon_pos = eps_pos, epsilon_neg = eps_neg,
    within_host_evenness = kappa, read_depth = c(300, 2000),
    detection_floor = 0.01
  )
}

wh_binary_sim <- function(seed = 2L, n = 12L, loci = 8L, alleles = 6L) {
  set.seed(seed)
  moire::simulate_data(
    coi_rate = 2.5, num_samples = n,
    locus_freq_alphas = replicate(loci, rep(1, alleles), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.1
  )
}

test_that("within_host_sampler validates and warns without count observation", {
  csim <- wh_count_sim(n = 10L, loci = 4L)
  expect_error(
    moire::run_mcmc(csim, is_missing = csim$is_missing,
                    within_host_sampler = "hmc",
                    burnin = 2, samples_per_chain = 2, verbose = FALSE),
    '`within_host_sampler` must be "rw" or "nuts"'
  )
  expect_error(
    moire::run_mcmc(csim, is_missing = csim$is_missing,
                    within_host_sampler = NA_character_,
                    burnin = 2, samples_per_chain = 2, verbose = FALSE),
    '`within_host_sampler` must be "rw" or "nuts"'
  )

  bsim <- wh_binary_sim(n = 10L, loci = 4L)
  expect_no_warning(
    fit_bin_def <- moire::run_mcmc(bsim, is_missing = bsim$is_missing,
                                   burnin = 5, samples_per_chain = 5,
                                   pt_chains = 1, seed = 1L, verbose = FALSE)
  )
  expect_null(fit_bin_def$chains[[1]]$within_host_nuts_diagnostics)

  expect_warning(
    fit <- moire::run_mcmc(bsim, is_missing = bsim$is_missing,
                           within_host_sampler = "rw",
                           burnin = 5, samples_per_chain = 5,
                           pt_chains = 1, seed = 1L, verbose = FALSE),
    "within_host_sampler"
  )
  expect_null(fit$chains[[1]]$within_host_nuts_diagnostics)

  # Co-transmission without read counts does not activate within-host NUTS.
  expect_warning(
    fit_ct <- moire::run_mcmc(bsim, is_missing = bsim$is_missing,
                              co_transmission = TRUE,
                              within_host_sampler = "rw",
                              burnin = 5, samples_per_chain = 5,
                              pt_chains = 1, seed = 1L, verbose = FALSE),
    "within_host_sampler"
  )
  expect_null(fit_ct$chains[[1]]$within_host_nuts_diagnostics)
})

test_that("default nuts path is bit-identical with explicit within_host_sampler = 'nuts' and 'rw' opt-in stays available", {
  csim <- wh_count_sim(n = 12L, loci = 8L)
  f1 <- moire::run_mcmc(csim, is_missing = csim$is_missing,
                        burnin = 15, samples_per_chain = 15,
                        pt_chains = 1, seed = 7L, verbose = FALSE)
  f2 <- moire::run_mcmc(csim, is_missing = csim$is_missing,
                        within_host_sampler = "nuts",
                        burnin = 15, samples_per_chain = 15,
                        pt_chains = 1, seed = 7L, verbose = FALSE)
  expect_identical(f1$chains[[1]]$llik_sample, f2$chains[[1]]$llik_sample)
  expect_identical(f1$chains[[1]]$within_host_evenness,
                   f2$chains[[1]]$within_host_evenness)
  expect_false(is.null(f1$chains[[1]]$within_host_nuts_diagnostics))

  f_rw <- moire::run_mcmc(csim, is_missing = csim$is_missing,
                          within_host_sampler = "rw",
                          burnin = 15, samples_per_chain = 15,
                          pt_chains = 1, seed = 7L, verbose = FALSE)
  expect_null(f_rw$chains[[1]]$within_host_nuts_diagnostics)
})

test_that("block_nuts::step recovers an anisotropic 3D Gaussian with zero reallocations", {
  mu <- c(-1.5, 0.75, 2.2)
  sds <- c(0.4, 1.8, 0.9)
  corr <- matrix(c(
    1.0,  0.85, -0.55,
    0.85, 1.0,  -0.40,
    -0.55, -0.40, 1.0
  ), nrow = 3L, byrow = TRUE)
  cov_true <- diag(sds) %*% corr %*% diag(sds)
  prec <- solve(cov_true)

  res <- moire:::block_nuts_gaussian_probe(
    mu = mu, prec = prec, burnin = 600L, draws = 3000L, seed = 42L
  )

  expect_identical(res$realloc_events, 0L)
  expect_true(res$metric_frozen)
  expect_true(res$is_dense)
  expect_identical(res$divergences, 0L)
  expect_identical(res$infeasible_starts, 0L)
  expect_true(res$infeasible_caught)
  expect_equal(res$attempts, 3000L)
  expect_gt(res$accepts / res$attempts, 0.95)

  est_mean <- colMeans(res$samples)
  est_cov <- stats::cov(res$samples)
  # Monte Carlo tolerance (~4 SE for 3000 nearly independent NUTS draws).
  se_mean <- sds / sqrt(3000)
  expect_true(all(abs(est_mean - mu) < 5 * se_mean))
  expect_lt(max(abs(est_cov - cov_true)) / max(abs(cov_true)), 0.12)
})

test_that("finite-difference gradient parity <= 1e-7 for CountObservationModel", {
  # Elevated false-positive rate exercises both fp == 0 and fp > 0 branches of
  # the Dirichlet-Multinomial clear_probability normalizer.
  sim <- wh_count_sim(seed = 3L, n = 15L, loci = 15L, alleles = 6L,
                      kappa = 0.8, eps_pos = 0.08, eps_neg = 0.12)
  args <- probe_args(
    sim, within_host_sampler = "nuts",
    eps_pos_alpha = 2, eps_pos_beta = 18,
    eps_neg_alpha = 2, eps_neg_beta = 18,
    burnin = 10, seed = 11L
  )
  for (s in 1:6) {
    # Optimal central-FD step h ~ (M * eps_double)^(1/3) ~ 1e-4 when
    # lgamma(depth + 1) reaches ~1e4.
    g <- moire:::within_host_nuts_gradient_probe(
      args, sample_1based = s, eps_fd = 1e-4, warmup_sweeps = 5L
    )
    expect_lt(g$count_sample$max_rel_err, 1e-7)
  }
})

test_that("potential-vs-posterior assembly probe matches fresh MOIRE joint", {
  csim <- wh_count_sim(seed = 5L, n = 12L, loci = 10L, alleles = 6L,
                       kappa = 1.2, eps_pos = 0.05, eps_neg = 0.1)
  cargs <- probe_args(csim, within_host_sampler = "nuts", burnin = 10, seed = 19L)
  for (s in 1:4) {
    p <- moire:::within_host_nuts_potential_probe(
      cargs, sample_1based = s, warmup_sweeps = 4L
    )
    # Chain::obs_log_likelihood stores sum_err in float (lgamma(depth + 1) near
    # 13,000 has float ULP ~ 1e-3); agree within float rounding of fresh().
    expect_lt(p$count_sample$abs_err, 5e-3)
  }
})

test_that("sweep_state_probe leaves zero stale state under within_host_sampler = 'nuts'", {
  csim <- wh_count_sim(seed = 7L, n = 12L, loci = 8L, alleles = 5L, kappa = 0.7)
  cargs <- probe_args(csim, within_host_sampler = "nuts", burnin = 15, seed = 31L)
  cr <- moire:::sweep_state_probe(cargs, sweeps = 25L)
  expect_true("within_host_count_nuts" %in% cr$move)
  bad_c <- cr[cr$fresh > 1e-3 | cr$saved > 0 | cr$total > 1e-3, ]
  expect_equal(nrow(bad_c), 0L)

  # Combined with co_transmission = TRUE (which uses its own moves while count
  # observation uses 3D NUTS).
  margs <- probe_args(csim, co_transmission = TRUE, within_host_sampler = "nuts",
                      burnin = 15, seed = 33L)
  mr <- moire:::sweep_state_probe(margs, sweeps = 25L)
  expect_true("within_host_count_nuts" %in% mr$move)
  expect_true("omega" %in% mr$move)
  expect_true("psi" %in% mr$move)
  bad_m <- mr[mr$fresh > 1e-3 | mr$saved > 0 | mr$total > 1e-3, ]
  expect_equal(nrow(bad_m), 0L)
})

test_that("checkpoint reload is bit-identical and adaptation freezes at burn-in", {
  csim <- wh_count_sim(seed = 10L, n = 10L, loci = 6L, alleles = 5L, kappa = 0.8)
  cargs <- probe_args(csim, within_host_sampler = "nuts",
                      burnin = 12, samples_per_chain = 12,
                      pt_chains = 2, seed = 41L)
  tr <- moire:::checkpoint_trace_probe(cargs, sweeps = 24L, checkpoint_every = 6L)
  expect_identical(tr$resumed, tr$in_place)

  # Adaptation freezes strictly at iteration >= burnin (step 12..24), including
  # the update_samples logit proposal SDs synced from the NUTS mass matrix.
  st_burn <- tr$in_place[[12]]$chains[[1]]
  st_final <- tr$in_place[[24]]$chains[[1]]
  ch_burn <- st_burn$`within_host_nuts.count_sample`[[1]]
  ch_final <- st_final$`within_host_nuts.count_sample`[[1]]
  expect_true(ch_burn$frozen)
  expect_true(ch_final$frozen)
  expect_identical(ch_burn$step_size, ch_final$step_size)
  expect_identical(ch_burn$metric.blocks, ch_final$metric.blocks)
  expect_identical(st_burn$eps_pos_var, st_final$eps_pos_var)
  expect_identical(st_burn$eps_neg_var, st_final$eps_neg_var)
})

test_that("run_mcmc returns clean diagnostics for within_host_sampler = 'nuts'", {
  csim <- wh_count_sim(seed = 12L, n = 12L, loci = 8L, alleles = 5L, kappa = 0.6)
  fit <- moire::run_mcmc(csim, is_missing = csim$is_missing,
                         within_host_sampler = "nuts",
                         burnin = 40, samples_per_chain = 30,
                         pt_chains = 1, seed = 51L, verbose = FALSE)
  diag <- fit$chains[[1]]$within_host_nuts_diagnostics
  expect_false(is.null(diag))
  expect_identical(names(diag), "count_sample")
  expect_equal(diag$count_sample$attempts, 12 * 30)
  expect_gt(diag$count_sample$mean_accept_stat, 0.5)
  expect_identical(diag$count_sample$infeasible_starts, 0)
  expect_true("burnin_divergences" %in% names(diag$count_sample))
  expect_false("warmup_divergences" %in% names(diag$count_sample))
})
