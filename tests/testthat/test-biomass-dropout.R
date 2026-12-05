# Tests for ADR-0030: pre-PCR template biomass dropout, informative zero-read
# loci, parasite-density anchoring with per-batch calibration, and density-aware
# false-positive hierarchy.

bm_count_sim <- function(seed = 101L, n = 14L, loci = 10L, alleles = 6L,
                         kappa = 0.9, eps_pos = 0.04, eps_neg = 0.08,
                         add_zero_reads = TRUE) {
  set.seed(seed)
  sim <- moire::simulate_data(
    coi_rate = 2.5, num_samples = n,
    locus_freq_alphas = replicate(loci, rep(1, alleles), simplify = FALSE),
    epsilon_pos = eps_pos, epsilon_neg = eps_neg,
    within_host_evenness = kappa, read_depth = c(200, 1500),
    detection_floor = 0.01
  )
  sim$parasite_density <- exp(seq(log(2), log(5000), length.out = n))
  sim$batch <- rep(c("run_A", "run_B"), length.out = n)
  if (add_zero_reads) {
    # Mark a few low-density sample-locus entries as zero-read dropouts while
    # leaving at least 2 observed loci per sample.
    for (s in seq_len(min(4L, n))) {
      for (l in seq_len(min(2L, loci))) {
        sim$data[[l]][[s]] <- integer(alleles)
        sim$read_counts[[l]][[s]] <- numeric(alleles)
        sim$depth[l, s] <- 0
        sim$is_missing[l, s] <- TRUE
      }
    }
  }
  sim
}

bm_binary_sim <- function(seed = 202L, n = 14L, loci = 10L, alleles = 6L,
                          eps_pos = 0.03, eps_neg = 0.08,
                          add_zero_reads = TRUE) {
  set.seed(seed)
  sim <- moire::simulate_data(
    coi_rate = 2.5, num_samples = n,
    locus_freq_alphas = replicate(loci, rep(1, alleles), simplify = FALSE),
    epsilon_pos = eps_pos, epsilon_neg = eps_neg
  )
  sim$parasite_density <- exp(seq(log(2), log(5000), length.out = n))
  sim$batch <- rep(c("run_A", "run_B"), length.out = n)
  if (add_zero_reads) {
    for (s in seq_len(min(4L, n))) {
      for (l in seq_len(min(2L, loci))) {
        sim$data[[l]][[s]] <- integer(alleles)
        sim$is_missing[l, s] <- TRUE
      }
    }
  }
  sim
}

# Reference R evaluation of count_mech_dropout using stats::integrate.
ref_count_mech_dropout <- function(tau, kappa, s, lam) {
  if (s <= 1L) return(0)
  a <- kappa
  b <- kappa * (s - 1)
  tail_floor <- if (tau > 0) stats::pbeta(tau, a, b) else 0
  if (tau >= 1) return(1)
  g <- function(p) {
    if (lam < 1e-4) {
      # Exact Taylor limit (1 - p) - 0.5 * lam * p * (1 - p) + ...
      (1 - p) * (1 - 0.5 * lam * p)
    } else if (lam >= 45) {
      exp(-lam * p)
    } else {
      (exp(-lam * p) - exp(-lam)) / (-expm1(-lam))
    }
  }
  upper_lim <- if (lam >= 45) min(1, 45 / lam) else 1
  if (tau >= upper_lim) return(tail_floor)
  integrand <- function(p) g(p) * stats::dbeta(p, a, b)
  val <- stats::integrate(integrand, lower = tau, upper = upper_lim,
                          rel.tol = 1e-12, abs.tol = 1e-13,
                          subdivisions = 400L)$value
  min(1, max(0, tail_floor + val))
}

test_that("biomass_dropout_probe quadrature and partials match R reference across regimes", {
  eval_grid <- function(df) {
    rows <- mapply(
      function(k, l, s, t) moire:::biomass_dropout_probe(k, l, s, t),
      df$kappa, df$lam, df$s, df$tau,
      SIMPLIFY = FALSE
    )
    list(
      count_p = vapply(rows, `[[`, numeric(1), "count_val"),
      count_dk = vapply(rows, `[[`, numeric(1), "count_dk"),
      count_dl = vapply(rows, `[[`, numeric(1), "count_dlambda"),
      binary_p = vapply(rows, `[[`, numeric(1), "binary_val"),
      binary_dl = vapply(rows, `[[`, numeric(1), "binary_dlambda")
    )
  }

  grid <- expand.grid(
    kappa = c(0.25, 0.7, 1.0, 3.0, 12.0),
    s = c(1L, 2L, 3L, 6L),
    lam = c(0.0, 1e-5, 1e-3, 0.2, 2.0, 12.0, 50.0),
    tau = c(0.0, 0.01, 0.15)
  )
  res <- eval_grid(grid)

  # Exact limits: s == 1 gives 0; lam == 0 (for s >= 2, tau == 0) gives 1 - 1/s.
  expect_true(all(res$count_p[grid$s == 1L] == 0))
  expect_true(all(res$binary_p[grid$s == 1L] == 0))
  zero_tau0 <- grid$s >= 2L & grid$lam == 0 & grid$tau == 0
  expect_equal(res$count_p[zero_tau0], 1 - 1 / grid$s[zero_tau0], tolerance = 1e-7)
  zero_s2 <- grid$s >= 2L & grid$lam == 0
  expect_equal(res$binary_p[zero_s2], 1 - 1 / grid$s[zero_s2], tolerance = 1e-12)

  # Value parity against stats::integrate.
  ref_p <- mapply(ref_count_mech_dropout, grid$tau, grid$kappa, grid$s, grid$lam)
  max_err <- max(abs(res$count_p - ref_p))
  expect_lt(max_err, 1e-7)

  # Analytical partials d/dkappa and d/dlam against central finite differences.
  fd_grid <- expand.grid(
    kappa = c(0.3, 1.0, 3.5, 10.0),
    s = c(2L, 4L, 7L),
    lam = c(0.05, 1.5, 8.0, 25.0),
    tau = c(0.0, 0.02, 0.1)
  )
  h_k <- 1e-5 * fd_grid$kappa
  h_l <- 1e-5 * fd_grid$lam
  base <- eval_grid(fd_grid)
  g_kp <- fd_grid; g_kp$kappa <- fd_grid$kappa + h_k
  g_km <- fd_grid; g_km$kappa <- fd_grid$kappa - h_k
  g_lp <- fd_grid; g_lp$lam <- fd_grid$lam + h_l
  g_lm <- fd_grid; g_lm$lam <- fd_grid$lam - h_l
  kp <- eval_grid(g_kp)
  km <- eval_grid(g_km)
  lp <- eval_grid(g_lp)
  lm <- eval_grid(g_lm)

  fd_dk <- (kp$count_p - km$count_p) / (2 * h_k)
  fd_dl <- (lp$count_p - lm$count_p) / (2 * h_l)
  fd_bin_dl <- (lp$binary_p - lm$binary_p) / (2 * h_l)

  expect_lt(max(abs(base$count_dk - fd_dk)), 1e-6)
  expect_lt(max(abs(base$count_dl - fd_dl)), 1e-6)
  expect_lt(max(abs(base$binary_dl - fd_bin_dl)), 1e-7)

  # Factor 1 mixture log_locus_failed value, derivative, and high-lambda floor.
  for (fr in c(0.0, 0.02, 0.1)) {
    for (lam in c(0.05, 1.2, 10.0, 100.0)) {
      h <- 1e-5 * lam
      p0 <- moire:::biomass_dropout_probe(1.0, lam, 2L, 0.0, fail_rate = fr)
      pp <- moire:::biomass_dropout_probe(1.0, lam + h, 2L, 0.0, fail_rate = fr)
      pm <- moire:::biomass_dropout_probe(1.0, lam - h, 2L, 0.0, fail_rate = fr)
      ref_val <- if (fr == 0) -lam else log(fr + (1 - fr) * exp(-lam))
      expect_equal(p0$log_failed, ref_val, tolerance = 1e-12)
      expect_equal(p0$log_failed_dlambda, (pp$log_failed - pm$log_failed) / (2 * h),
                   tolerance = 1e-7)
    }
  }
  p_hi <- moire:::biomass_dropout_probe(1.0, 1000.0, 2L, 0.0, fail_rate = 0.02)
  expect_equal(p_hi$log_failed, log(0.02), tolerance = 1e-12)
  expect_equal(p_hi$log_failed_dlambda, 0.0, tolerance = 1e-12)
})

test_that("load_long_form_data extracts density_col and batch_col and validates conflicts", {
  df <- data.frame(
    sample_id = c("S1", "S1", "S2", "S2", "S3", "S3"),
    locus = c("L1", "L2", "L1", "L2", "L1", "L2"),
    allele = c("A1", "B1", "A1", "B2", "A2", "B1"),
    reads = c(100, 120, 80, 90, 50, 60),
    qpcr = c(10.5, 10.5, 250.0, 250.0, NA_real_, NA_real_),
    plate = c("P1", "P1", "P2", "P2", "P1", "P1"),
    stringsAsFactors = FALSE
  )
  dat <- moire::load_long_form_data(
    df, reads_col = "reads", density_col = "qpcr", batch_col = "plate"
  )
  expect_equal(unname(dat$parasite_density), c(10.5, 250.0, NA_real_))
  expect_identical(names(dat$parasite_density), dat$sample_ids)
  expect_identical(unname(dat$batch), c("P1", "P2", "P1"))
  expect_identical(names(dat$batch), dat$sample_ids)

  df_bad_dens <- df
  df_bad_dens$qpcr[2] <- 20.0
  expect_error(
    moire::load_long_form_data(df_bad_dens, density_col = "qpcr"),
    "conflicting"
  )

  df_bad_batch <- df
  df_bad_batch$plate[2] <- "P2"
  expect_error(
    moire::load_long_form_data(df_bad_batch, batch_col = "plate"),
    "conflicting"
  )
})

test_that("biomass_dropout, include_zero_read_loci, and eps_pos_density option rules work", {
  csim <- bm_count_sim(n = 10L, loci = 6L)
  bsim <- bm_binary_sim(n = 10L, loci = 6L)

  # Auto-enables biomass_dropout when parasite_density is present, off otherwise.
  csim_no_d <- csim
  csim_no_d$parasite_density <- NULL
  csim_no_d$batch <- NULL
  a_off <- moire:::resolve_mcmc_args(csim_no_d, is_missing = csim_no_d$is_missing)
  expect_false(a_off$args$biomass_dropout)
  expect_false(a_off$args$has_parasite_density)

  a_auto <- moire:::resolve_mcmc_args(csim, is_missing = csim$is_missing)
  expect_true(a_auto$args$biomass_dropout)
  expect_true(a_auto$args$has_parasite_density)
  expect_identical(a_auto$args$num_batches, 2L)
  expect_identical(a_auto$args$within_host_sampler, "nuts")

  # Binary + biomass_dropout activates within_host_sampler = "nuts" silently.
  expect_no_warning(
    a_bin <- moire:::resolve_mcmc_args(bsim, is_missing = bsim$is_missing,
                                       biomass_dropout = TRUE,
                                       within_host_sampler = "nuts")
  )
  expect_true(a_bin$args$biomass_dropout)
  expect_identical(a_bin$args$within_host_sampler, "nuts")

  # Incompatible combinations error cleanly.
  expect_error(
    moire:::resolve_mcmc_args(csim_no_d, is_missing = csim_no_d$is_missing,
                              biomass_dropout = TRUE),
    "parasite_density"
  )
  expect_error(
    moire:::resolve_mcmc_args(csim_no_d, is_missing = csim_no_d$is_missing,
                              include_zero_read_loci = TRUE),
    "include_zero_read_loci"
  )
  expect_error(
    moire:::resolve_mcmc_args(bsim, is_missing = bsim$is_missing,
                              biomass_dropout = TRUE, marginalize_latents = TRUE),
    "marginalize_latents"
  )
  expect_error(
    moire:::resolve_mcmc_args(csim_no_d, is_missing = csim_no_d$is_missing,
                              biomass_dropout = FALSE, include_zero_read_loci = TRUE),
    "include_zero_read_loci"
  )
  expect_error(
    moire:::resolve_mcmc_args(csim, is_missing = csim$is_missing,
                              locus_failure_rate = -0.1),
    "locus_failure_rate"
  )
  expect_error(
    moire:::resolve_mcmc_args(csim, is_missing = csim$is_missing,
                              locus_failure_rate = 1.0),
    "locus_failure_rate"
  )
  expect_error(
    moire:::resolve_mcmc_args(csim_no_d, is_missing = csim_no_d$is_missing,
                              eps_pos_density = TRUE),
    "eps_pos_density"
  )
  expect_warning(
    moire:::resolve_mcmc_args(csim_no_d, is_missing = csim_no_d$is_missing,
                              biomass_dropout = FALSE, biomass_prior_sd = 3.0),
    "biomass_prior_sd"
  )
})

test_that("locus_failure_rate prevents a single non-biomass missing locus from collapsing high-density biomass", {
  csim <- bm_count_sim(seed = 250L, n = 10L, loci = 10L, alleles = 5L,
                       add_zero_reads = FALSE)
  # Inject one technical (non-biomass) missing locus in the highest-density
  # sample (sample 10, density = 5000 p/uL).
  csim$data[[1L]][[10L]] <- integer(5L)
  csim$read_counts[[1L]][[10L]] <- numeric(5L)
  csim$depth[1L, 10L] <- 0
  csim$is_missing[1L, 10L] <- TRUE

  fit_mix <- moire::run_mcmc(
    csim, is_missing = csim$is_missing,
    biomass_dropout = TRUE, include_zero_read_loci = TRUE,
    locus_failure_rate = 0.02,
    burnin = 30, samples_per_chain = 30, pt_chains = 1,
    seed = 251L, verbose = FALSE
  )
  fit_pure <- moire::run_mcmc(
    csim, is_missing = csim$is_missing,
    biomass_dropout = TRUE, include_zero_read_loci = TRUE,
    locus_failure_rate = 0.0,
    burnin = 30, samples_per_chain = 30, pt_chains = 1,
    seed = 251L, verbose = FALSE
  )
  bm_mix <- moire::summarize_template_biomass(fit_mix)$post_template_biomass_med[10L]
  bm_pure <- moire::summarize_template_biomass(fit_pure)$post_template_biomass_med[10L]
  # Under the mixture floor, sample 10 stays anchored at high biomass; under
  # pure Poisson (fail_rate = 0), the single missing locus slams it toward O(1).
  expect_gt(bm_mix, 50)
  expect_gt(bm_mix, 5 * bm_pure)
})

test_that("within_host_nuts FD gradient and potential parity hold for count+biomass (4D) and binary+biomass (3D)", {
  csim <- bm_count_sim(seed = 301L, n = 12L, loci = 10L, alleles = 6L,
                       kappa = 0.75, eps_pos = 0.06, eps_neg = 0.1)
  eff <- seq(0.6, 1.5, length.out = 10L)
  cargs <- probe_args(
    csim,
    biomass_dropout = TRUE,
    include_zero_read_loci = TRUE,
    eps_pos_density = TRUE,
    locus_efficiency = eff,
    within_host_sampler = "nuts",
    burnin = 10, seed = 31L
  )
  for (s in c(1L, 3L, 6L, 10L)) {
    g <- moire:::within_host_nuts_gradient_probe(
      cargs, sample_1based = s, eps_fd = 1e-4, warmup_sweeps = 5L
    )
    expect_identical(g$count_sample$dim, 4L)
    expect_identical(length(g$count_sample$analytic), 4L)
    expect_lt(g$count_sample$max_rel_err, 5e-6)
    p <- moire:::within_host_nuts_potential_probe(
      cargs, sample_1based = s, warmup_sweeps = 5L
    )
    expect_lt(p$count_sample$abs_err, 5e-3)
  }

  bsim <- bm_binary_sim(seed = 302L, n = 12L, loci = 10L, alleles = 6L,
                        eps_pos = 0.05, eps_neg = 0.1)
  bargs <- probe_args(
    bsim,
    biomass_dropout = TRUE,
    include_zero_read_loci = TRUE,
    eps_pos_density = TRUE,
    locus_efficiency = eff,
    within_host_sampler = "nuts",
    burnin = 10, seed = 32L
  )
  for (s in c(1L, 3L, 6L, 10L)) {
    g <- moire:::within_host_nuts_gradient_probe(
      bargs, sample_1based = s, eps_fd = 1e-5, warmup_sweeps = 5L
    )
    expect_identical(g$count_sample$dim, 3L)
    expect_identical(length(g$count_sample$analytic), 3L)
    expect_lt(g$count_sample$max_rel_err, 1e-6)
    p <- moire:::within_host_nuts_potential_probe(
      bargs, sample_1based = s, warmup_sweeps = 5L
    )
    expect_lt(p$count_sample$abs_err, 1e-3)
  }

  # Many (>12) distinct locus efficiencies trigger 8% log-bucketing and shared
  # high-lambda BetaQuadNodes; verify exact FD gradient and potential parity.
  csim20 <- bm_count_sim(seed = 303L, n = 8L, loci = 20L, alleles = 5L,
                         kappa = 1.0, eps_pos = 0.04, eps_neg = 0.08)
  eff20 <- exp(seq(-0.45, 0.45, length.out = 20L))
  cargs20 <- probe_args(
    csim20, biomass_dropout = TRUE, include_zero_read_loci = TRUE,
    eps_pos_density = TRUE, locus_efficiency = eff20,
    within_host_sampler = "nuts", burnin = 10, seed = 33L
  )
  for (s in c(1L, 5L, 8L)) {
    g <- moire:::within_host_nuts_gradient_probe(
      cargs20, sample_1based = s, eps_fd = 1e-4, warmup_sweeps = 4L
    )
    expect_lt(g$count_sample$max_rel_err, 5e-6)
    p <- moire:::within_host_nuts_potential_probe(
      cargs20, sample_1based = s, warmup_sweeps = 4L
    )
    expect_lt(p$count_sample$abs_err, 5e-3)
  }
})

test_that("sweep_state_probe leaves zero stale state across count/binary biomass regimes (NUTS and RW)", {
  csim <- bm_count_sim(seed = 401L, n = 12L, loci = 8L, alleles = 5L)
  bsim <- bm_binary_sim(seed = 402L, n = 12L, loci = 8L, alleles = 5L)
  eff <- seq(0.7, 1.4, length.out = 8L)

  configs <- list(
    count_nuts = probe_args(
      csim, biomass_dropout = TRUE, include_zero_read_loci = TRUE,
      eps_pos_density = TRUE, locus_efficiency = eff,
      within_host_sampler = "nuts", burnin = 12, seed = 41L
    ),
    count_rw = probe_args(
      csim, biomass_dropout = TRUE, include_zero_read_loci = TRUE,
      eps_pos_density = TRUE, locus_efficiency = eff,
      within_host_sampler = "rw", burnin = 12, seed = 42L
    ),
    binary_nuts = probe_args(
      bsim, biomass_dropout = TRUE, include_zero_read_loci = TRUE,
      eps_pos_density = TRUE, locus_efficiency = eff,
      within_host_sampler = "nuts", burnin = 12, seed = 43L
    ),
    binary_rw = probe_args(
      bsim, biomass_dropout = TRUE, include_zero_read_loci = TRUE,
      eps_pos_density = TRUE, locus_efficiency = eff,
      within_host_sampler = "rw", burnin = 12, seed = 44L
    )
  )

  for (nm in names(configs)) {
    res <- moire:::sweep_state_probe(configs[[nm]], sweeps = 20L)
    bad <- res[res$fresh > 1e-3 | res$saved > 0 | res$total > 1e-3, ]
    expect(
      nrow(bad) == 0L,
      sprintf("%s stale state after %s: fresh %s %.3g, saved %s %.3g, total %.3g",
              nm, bad$move[1], bad$fresh_field[1], bad$fresh[1],
              bad$saved_field[1], bad$saved[1], bad$total[1])
    )
  }
})

test_that("within_chain_threads is bit-identical for biomass_dropout (count and binary, NUTS and RW)", {
  csim <- bm_count_sim(seed = 501L, n = 16L, loci = 8L, alleles = 5L)
  bsim <- bm_binary_sim(seed = 502L, n = 16L, loci = 8L, alleles = 5L)

  for (sampler in c("nuts", "rw")) {
    fc2 <- moire::run_mcmc(
      csim, is_missing = csim$is_missing,
      biomass_dropout = TRUE, include_zero_read_loci = TRUE,
      eps_pos_density = TRUE, within_host_sampler = sampler,
      burnin = 12, samples_per_chain = 12, pt_chains = 1,
      within_chain_threads = 2L, seed = 51L, verbose = FALSE
    )
    fc4 <- moire::run_mcmc(
      csim, is_missing = csim$is_missing,
      biomass_dropout = TRUE, include_zero_read_loci = TRUE,
      eps_pos_density = TRUE, within_host_sampler = sampler,
      burnin = 12, samples_per_chain = 12, pt_chains = 1,
      within_chain_threads = 4L, seed = 51L, verbose = FALSE
    )
    expect_identical(fc2$chains[[1]]$llik_sample, fc4$chains[[1]]$llik_sample)
    expect_identical(fc2$chains[[1]]$template_biomass, fc4$chains[[1]]$template_biomass)
    expect_identical(fc2$chains[[1]]$biomass_calibration, fc4$chains[[1]]$biomass_calibration)
    expect_identical(fc2$chains[[1]]$eps_pos_density_slope, fc4$chains[[1]]$eps_pos_density_slope)

    fb2 <- moire::run_mcmc(
      bsim, is_missing = bsim$is_missing,
      biomass_dropout = TRUE, include_zero_read_loci = TRUE,
      eps_pos_density = TRUE, within_host_sampler = sampler,
      burnin = 12, samples_per_chain = 12, pt_chains = 1,
      within_chain_threads = 2L, seed = 52L, verbose = FALSE
    )
    fb4 <- moire::run_mcmc(
      bsim, is_missing = bsim$is_missing,
      biomass_dropout = TRUE, include_zero_read_loci = TRUE,
      eps_pos_density = TRUE, within_host_sampler = sampler,
      burnin = 12, samples_per_chain = 12, pt_chains = 1,
      within_chain_threads = 4L, seed = 52L, verbose = FALSE
    )
    expect_identical(fb2$chains[[1]]$llik_sample, fb4$chains[[1]]$llik_sample)
    expect_identical(fb2$chains[[1]]$template_biomass, fb4$chains[[1]]$template_biomass)
  }
})

test_that("checkpoint reload is bit-identical with biomass_dropout, zero-read loci, and eps_pos_density", {
  csim <- bm_count_sim(seed = 601L, n = 10L, loci = 6L, alleles = 5L)
  cargs <- probe_args(
    csim, biomass_dropout = TRUE, include_zero_read_loci = TRUE,
    eps_pos_density = TRUE, within_host_sampler = "nuts",
    burnin = 12, samples_per_chain = 12, pt_chains = 2, seed = 61L
  )
  tr_c <- moire:::checkpoint_trace_probe(cargs, sweeps = 24L, checkpoint_every = 6L)
  expect_identical(tr_c$resumed, tr_c$in_place)

  bsim <- bm_binary_sim(seed = 602L, n = 10L, loci = 6L, alleles = 5L)
  bargs <- probe_args(
    bsim, biomass_dropout = TRUE, include_zero_read_loci = TRUE,
    eps_pos_density = TRUE, within_host_sampler = "rw",
    burnin = 12, samples_per_chain = 12, pt_chains = 2, seed = 62L
  )
  tr_b <- moire:::checkpoint_trace_probe(bargs, sweeps = 24L, checkpoint_every = 6L)
  expect_identical(tr_b$resumed, tr_b$in_place)
})

test_that("Parquet run store, export_parquet, resume_mcmc, and summaries round-trip biomass fields", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  csim <- bm_count_sim(seed = 701L, n = 10L, loci = 6L, alleles = 5L)
  out_live <- tempfile("moire_bm_live_")
  out_exp <- tempfile("moire_bm_exp_")
  on.exit(unlink(c(out_live, out_exp), recursive = TRUE), add = TRUE)

  fit <- moire::run_mcmc(
    csim, is_missing = csim$is_missing,
    biomass_dropout = TRUE, include_zero_read_loci = TRUE,
    eps_pos_density = TRUE,
    burnin = 20, samples_per_chain = 20, pt_chains = 1,
    window = 10L, seed = 71L, verbose = FALSE
  )
  store_live <- moire::run_mcmc(
    csim, is_missing = csim$is_missing,
    biomass_dropout = TRUE, include_zero_read_loci = TRUE,
    eps_pos_density = TRUE,
    burnin = 20, samples_per_chain = 20, pt_chains = 1,
    output_dir = out_live, window = 10L,
    seed = 71L, verbose = FALSE
  )
  store_exp <- moire::export_parquet(fit, out_exp, window = 10L)

  # Batches table and new columns present in both live and exported stores.
  batches_live <- moire::read_store_table(store_live, "batches", phase = "sampling")
  batches_exp <- moire::read_store_table(store_exp, "batches", phase = "sampling")
  expect_equal(nrow(batches_live), 20L * 2L)
  expect_equal(batches_live$biomass_calibration, batches_exp$biomass_calibration,
               tolerance = 1e-6)
  expect_equal(batches_live$eps_pos_hier_mu, batches_exp$eps_pos_hier_mu,
               tolerance = 1e-6)

  # Summaries match across in-memory fit, live store, and exported store.
  bm_fit <- moire::summarize_template_biomass(fit)
  bm_live <- moire::summarize_template_biomass(store_live)
  bm_exp <- moire::summarize_template_biomass(store_exp)
  expect_equal(nrow(bm_fit), 10L)
  expect_true(all(c("post_template_biomass_med", "post_template_biomass_geomean") %in% names(bm_fit)))
  expect_equal(bm_fit$post_template_biomass_med, bm_live$post_template_biomass_med, tolerance = 1e-6)
  expect_equal(bm_fit$post_template_biomass_med, bm_exp$post_template_biomass_med, tolerance = 1e-6)

  sf_fit <- moire::summarize_fit(fit)
  sf_live <- moire::summarize_fit(store_live)
  expect_true("post_template_biomass_med" %in% names(sf_fit$samples))
  expect_true("biomass_calibration[1]" %in% sf_fit$parameters$parameter)
  expect_true("eps_pos_density_slope" %in% sf_fit$parameters$parameter)
  expect_equal(sf_fit$samples$post_template_biomass_med,
               sf_live$samples$post_template_biomass_med, tolerance = 1e-6)

  # draw_blocks serves all ADR-0030 fields.
  blks <- moire:::draw_blocks(
    store_live,
    fields = c("template_biomass", "biomass_calibration",
               "eps_pos_density_slope", "eps_pos_hier_mu", "eps_pos_hier_sigma")
  )
  expect_gt(length(blks), 0L)
  b1 <- blks[[1]][[1]]()
  expect_equal(length(b1$template_biomass), 10L)
  expect_equal(length(b1$biomass_calibration), 2L)
  expect_equal(length(b1$eps_pos_hier_mu), 2L)
  expect_equal(length(b1$eps_pos_density_slope), 10L)

  # resume_mcmc extends the store cleanly and matches an uninterrupted 30-sample run.
  store_resumed <- moire::resume_mcmc(store_live, samples_per_chain = 30, verbose = FALSE)
  fit_30 <- moire::run_mcmc(
    csim, is_missing = csim$is_missing,
    biomass_dropout = TRUE, include_zero_read_loci = TRUE,
    eps_pos_density = TRUE,
    burnin = 20, samples_per_chain = 30, pt_chains = 1,
    window = 10L, seed = 71L, verbose = FALSE
  )
  bm_res <- moire::summarize_template_biomass(store_resumed)
  bm_30 <- moire::summarize_template_biomass(fit_30)
  expect_equal(bm_res$post_template_biomass_med, bm_30$post_template_biomass_med,
               tolerance = 1e-6)
})

test_that("phase_samples accepts parasite_density with fitted biomass_calibration and standalone", {
  csim <- bm_count_sim(seed = 801L, n = 8L, loci = 6L, alleles = 5L,
                       add_zero_reads = FALSE)
  fit <- moire::run_mcmc(
    csim, is_missing = csim$is_missing,
    biomass_dropout = TRUE,
    burnin = 20, samples_per_chain = 20, pt_chains = 1,
    seed = 81L, verbose = FALSE
  )
  ph_anchored <- moire::phase_samples(
    fit, samples = 1:3, dropout = TRUE,
    is_samples = 256L, is_max_samples = 512L, num_draws = 100L, seed = 82L
  )
  expect_equal(nrow(ph_anchored$samples), 3L)
  expect_true(all(is.finite(ph_anchored$samples$log_evidence)))

  # Standalone override with explicit named density + fallback calibration prior.
  dens_override <- stats::setNames(c(5, 500), csim$sample_ids[1:2])
  ph_explicit <- moire::phase_samples(
    fit, samples = 1:2, dropout = TRUE,
    parasite_density = dens_override,
    biomass_calibration_mean = -1.0,
    biomass_calibration_sd = 0.5,
    is_samples = 256L, is_max_samples = 512L, num_draws = 100L, seed = 83L
  )
  expect_equal(nrow(ph_explicit$samples), 2L)
  expect_true(all(is.finite(ph_explicit$samples$log_evidence)))
})
