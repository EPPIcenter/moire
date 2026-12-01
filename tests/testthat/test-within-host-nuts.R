# Dense-mass NUTS for within-host continuous blocks:
#   Block 1: read-count (eps_pos, eps_neg, kappa) + (kappa_mu, log(kappa_sigma))
#            plus eff_coi_log_marginal analytic gradient / 4D test
#   Block 2: co-transmission (omega_1..K, psi) with (J, B) collapsed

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

wh_cotx_sim <- function(seed = 2L, n = 24L, loci = 12L, alleles = 6L,
                        omega = 0.4) {
  set.seed(seed)
  moire::simulate_data(
    coi_rate = 3.0, num_samples = n,
    locus_freq_alphas = replicate(loci, rep(1, alleles), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.1,
    co_transmission_fraction = omega, co_transmission_duplication = 1 / 3
  )
}

test_that("within_host_sampler option validates and warns when inactive", {
  sim <- wh_cotx_sim(n = 10L, loci = 4L)
  expect_error(
    moire::run_mcmc(sim, is_missing = sim$is_missing,
                    within_host_sampler = "hmc",
                    burnin = 2, samples_per_chain = 2, verbose = FALSE),
    '`within_host_sampler` must be "rw" or "nuts"'
  )
  expect_error(
    moire::run_mcmc(sim, is_missing = sim$is_missing,
                    within_host_sampler = NA_character_,
                    burnin = 2, samples_per_chain = 2, verbose = FALSE),
    '`within_host_sampler` must be "rw" or "nuts"'
  )
  expect_warning(
    fit <- moire::run_mcmc(sim, is_missing = sim$is_missing,
                           co_transmission = FALSE,
                           within_host_sampler = "nuts",
                           burnin = 5, samples_per_chain = 5,
                           pt_chains = 1, seed = 1L, verbose = FALSE),
    "within_host_sampler"
  )
  expect_null(fit$chains[[1]]$within_host_nuts_diagnostics)
})

test_that("default rw path is bit-identical with explicit within_host_sampler = 'rw'", {
  csim <- wh_count_sim(n = 12L, loci = 8L)
  f1 <- moire::run_mcmc(csim, is_missing = csim$is_missing,
                        burnin = 15, samples_per_chain = 15,
                        pt_chains = 1, seed = 7L, verbose = FALSE)
  f2 <- moire::run_mcmc(csim, is_missing = csim$is_missing,
                        within_host_sampler = "rw",
                        burnin = 15, samples_per_chain = 15,
                        pt_chains = 1, seed = 7L, verbose = FALSE)
  expect_identical(f1$chains[[1]]$llik_sample, f2$chains[[1]]$llik_sample)
  expect_identical(f1$chains[[1]]$within_host_evenness,
                   f2$chains[[1]]$within_host_evenness)
  expect_null(f1$chains[[1]]$within_host_nuts_diagnostics)

  tsim <- wh_cotx_sim(n = 12L, loci = 8L)
  g1 <- moire::run_mcmc(tsim, is_missing = tsim$is_missing,
                        co_transmission = TRUE,
                        burnin = 15, samples_per_chain = 15,
                        pt_chains = 1, seed = 9L, verbose = FALSE)
  g2 <- moire::run_mcmc(tsim, is_missing = tsim$is_missing,
                        co_transmission = TRUE,
                        within_host_sampler = "rw",
                        burnin = 15, samples_per_chain = 15,
                        pt_chains = 1, seed = 9L, verbose = FALSE)
  expect_identical(g1$chains[[1]]$llik_sample, g2$chains[[1]]$llik_sample)
  expect_identical(g1$chains[[1]]$co_transmission_duplication,
                   g2$chains[[1]]$co_transmission_duplication)
  expect_null(g1$chains[[1]]$within_host_nuts_diagnostics)
})

test_that("finite-difference gradient parity <= 1e-7 for CountObservationModel and eff_coi", {
  # Use elevated eps_pos so polyallelic loci exercise both fp == 0 and fp > 0
  # branches of the Dirichlet-Multinomial clear_probability normalizer.
  sim <- wh_count_sim(seed = 3L, n = 15L, loci = 15L, alleles = 6L,
                      kappa = 0.8, eps_pos = 0.08, eps_neg = 0.12)
  args <- probe_args(
    sim, within_host_sampler = "nuts",
    eps_pos_alpha = 2, eps_pos_beta = 18,
    eps_neg_alpha = 2, eps_neg_beta = 18,
    burnin = 10, seed = 11L
  )
  for (s in 1:6) {
    # Optimal central-FD step h ~ (M * eps_double)^(1/3) ~ 3e-5 when
    # lgamma(depth + 1) reaches ~1e4.
    g <- moire:::within_host_nuts_gradient_probe(
      args, sample_1based = s, eps_fd = 3e-5, warmup_sweeps = 5L
    )
    expect_lt(g$count_sample$max_rel_err, 1e-7)
    expect_lt(g$count_hyper$max_rel_err, 1e-7)
    expect_lt(g$eff_coi$max_rel_err, 1e-7)
    expect_lt(g$count_sample_4d$max_rel_err, 1e-7)
  }
})

test_that("finite-difference gradient parity <= 1e-7 for co_transmission collapsed target", {
  sim <- wh_cotx_sim(seed = 4L, n = 20L, loci = 12L, alleles = 6L, omega = 0.45)

  for (k in c(1L, 3L)) {
    for (fixed in c(FALSE, TRUE)) {
      extra <- if (k > 1L) list(population_concentration = 1) else list()
      args <- do.call(probe_args, c(list(
        sim, co_transmission = TRUE, num_populations = k,
        fixed_psi = fixed, within_host_sampler = "nuts",
        omega_alpha = 2, omega_beta = 3,
        psi_alpha = 2, psi_beta = 4,
        burnin = 10, seed = 13L + k
      ), extra))
      g <- moire:::within_host_nuts_gradient_probe(
        args, sample_1based = 1L, eps_fd = 1e-6, warmup_sweeps = 5L
      )
      expect_lt(g$co_transmission$max_rel_err, 1e-7)
    }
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

  tsim <- wh_cotx_sim(seed = 6L, n = 18L, loci = 10L, alleles = 6L, omega = 0.4)
  for (k in c(1L, 2L)) {
    for (fixed in c(FALSE, TRUE)) {
      extra <- if (k > 1L) list(population_concentration = 1) else list()
      targs <- do.call(probe_args, c(list(
        tsim, co_transmission = TRUE, num_populations = k,
        fixed_psi = fixed, within_host_sampler = "nuts",
        burnin = 10, seed = 21L + k
      ), extra))
      p <- moire:::within_host_nuts_potential_probe(
        targs, sample_1based = 1L, warmup_sweeps = 4L
      )
      expect_lt(p$co_transmission$abs_err, 1e-4)
      expect_lt(p$co_transmission$max_cache_err, 1e-10)
    }
  }
})

test_that("sweep_state_probe leaves zero stale state under within_host_sampler = 'nuts'", {
  csim <- wh_count_sim(seed = 7L, n = 16L, loci = 8L, alleles = 5L, kappa = 1.0)
  cargs <- probe_args(csim, within_host_sampler = "nuts", burnin = 15, seed = 31L)
  res_c <- moire:::sweep_state_probe(cargs, sweeps = 25L)
  expect_true("within_host_count_nuts" %in% res_c$move)
  bad_c <- res_c[res_c$fresh > 1e-3 | res_c$saved > 0 | res_c$total > 1e-3, ]
  expect_equal(nrow(bad_c), 0L)

  # 4D experimental count + eff_coi NUTS block
  cargs4 <- cargs
  cargs4$within_host_nuts_include_ecoi <- TRUE
  res_c4 <- moire:::sweep_state_probe(cargs4, sweeps = 25L)
  expect_true("within_host_count_ecoi_nuts" %in% res_c4$move)
  bad_c4 <- res_c4[res_c4$fresh > 1e-3 | res_c4$saved > 0 | res_c4$total > 1e-3, ]
  expect_equal(nrow(bad_c4), 0L)

  # Co-transmission K=1 and K=2, free and fixed psi
  tsim <- wh_cotx_sim(seed = 8L, n = 18L, loci = 8L, alleles = 5L, omega = 0.4)
  for (k in c(1L, 2L)) {
    extra <- if (k > 1L) list(population_concentration = 1) else list()
    targs <- do.call(probe_args, c(list(
      tsim, co_transmission = TRUE, num_populations = k,
      within_host_sampler = "nuts", burnin = 15, seed = 41L + k
    ), extra))
    res_t <- moire:::sweep_state_probe(targs, sweeps = 25L)
    expect_true("co_transmission_nuts" %in% res_t$move)
    bad_t <- res_t[res_t$fresh > 1e-3 | res_t$saved > 0 | res_t$total > 1e-3, ]
    expect_equal(nrow(bad_t), 0L)
  }

  # Combined count_observation + co_transmission with NUTS
  set.seed(9L)
  both_sim <- moire::simulate_data(
    coi_rate = 2.5, num_samples = 16L,
    locus_freq_alphas = replicate(8L, rep(1, 5), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.08,
    co_transmission_fraction = 0.4, co_transmission_duplication = 1 / 3,
    within_host_evenness = 1.0, read_depth = c(300, 1500),
    detection_floor = 0.01
  )
  bargs <- probe_args(
    both_sim, co_transmission = TRUE, within_host_sampler = "nuts",
    burnin = 15, seed = 51L
  )
  res_b <- moire:::sweep_state_probe(bargs, sweeps = 25L)
  expect_true(all(c("within_host_count_nuts", "co_transmission_nuts") %in%
                    res_b$move))
  bad_b <- res_b[res_b$fresh > 1e-3 | res_b$saved > 0 | res_b$total > 1e-3, ]
  expect_equal(nrow(bad_b), 0L)
})

test_that("checkpoint trace and burn-in adaptation freeze hold for within_host_sampler = 'nuts'", {
  csim <- wh_count_sim(seed = 10L, n = 10L, loci = 6L, alleles = 5L)
  cargs <- probe_args(
    csim, within_host_sampler = "nuts", burnin = 12,
    samples_per_chain = 12, seed = 61L
  )
  tr_c <- moire:::checkpoint_trace_probe(cargs, sweeps = 24L, checkpoint_every = 6L)
  expect_identical(tr_c$resumed, tr_c$in_place)
  # Check adaptation freeze after burnin (step 13..24).
  st_after_burn <- tr_c$in_place[[12]]$chains[[1]]
  st_final <- tr_c$in_place[[24]]$chains[[1]]
  expect_true(st_after_burn$within_host_nuts.count_hyper$frozen)
  expect_identical(st_after_burn$within_host_nuts.count_hyper$step_size,
                   st_final$within_host_nuts.count_hyper$step_size)
  expect_identical(st_after_burn$within_host_nuts.count_hyper$metric.blocks,
                   st_final$within_host_nuts.count_hyper$metric.blocks)
  expect_identical(st_after_burn$within_host_nuts.count_sample[[1]]$step_size,
                   st_final$within_host_nuts.count_sample[[1]]$step_size)

  tsim <- wh_cotx_sim(seed = 11L, n = 12L, loci = 6L, alleles = 5L)
  targs <- probe_args(
    tsim, co_transmission = TRUE, num_populations = 2,
    population_concentration = 1, within_host_sampler = "nuts",
    burnin = 12, samples_per_chain = 12, seed = 71L
  )
  tr_t <- moire:::checkpoint_trace_probe(targs, sweeps = 24L, checkpoint_every = 6L)
  expect_identical(tr_t$resumed, tr_t$in_place)
  tst_burn <- tr_t$in_place[[12]]$chains[[1]]$within_host_nuts.cotx
  tst_end <- tr_t$in_place[[24]]$chains[[1]]$within_host_nuts.cotx
  expect_true(tst_burn$frozen)
  expect_identical(tst_burn$step_size, tst_end$step_size)
  expect_identical(tst_burn$metric.blocks, tst_end$metric.blocks)
})

test_that("run_mcmc with within_host_sampler = 'nuts' returns valid draws and diagnostics", {
  csim <- wh_count_sim(seed = 12L, n = 16L, loci = 10L, alleles = 6L)
  cfit <- moire::run_mcmc(
    csim, is_missing = csim$is_missing, within_host_sampler = "nuts",
    burnin = 80, samples_per_chain = 80, pt_chains = 1, seed = 81L,
    verbose = FALSE
  )
  cdiag <- cfit$chains[[1]]$within_host_nuts_diagnostics
  expect_false(is.null(cdiag$count_sample))
  expect_false(is.null(cdiag$count_hyper))
  expect_gt(cdiag$count_sample$attempts, 0)
  expect_gt(cdiag$count_hyper$attempts, 0)
  expect_lt(cdiag$count_sample$divergence_rate, 0.05)
  expect_lt(cdiag$count_hyper$divergence_rate, 0.05)
  expect_true(all(is.finite(cfit$chains[[1]]$llik_sample)))

  tsim <- wh_cotx_sim(seed = 13L, n = 20L, loci = 10L, alleles = 6L)
  tfit <- moire::run_mcmc(
    tsim, is_missing = tsim$is_missing, co_transmission = TRUE,
    within_host_sampler = "nuts", burnin = 80, samples_per_chain = 80,
    pt_chains = 1, seed = 91L, verbose = FALSE
  )
  tdiag <- tfit$chains[[1]]$within_host_nuts_diagnostics$co_transmission
  expect_false(is.null(tdiag))
  expect_equal(tdiag$attempts, 80L)
  expect_lt(tdiag$divergence_rate, 0.05)
  expect_true(all(is.finite(tfit$chains[[1]]$llik_sample)))
})
