# Tests for epoch-safe C++17 ThreadPool, deterministic DetRng, and unified
# single-kernel within-chain parallelism (ADR-0027).

test_that("ThreadPool survives 20,000 mixed-size epochs, exceptions, and clean shutdown", {
  res <- moire:::thread_pool_stress_probe(8L, 20000L)
  expect_true(res$sums_ok)
  expect_equal(res$total_dispatches, 20000 * 5)
  expect_true(res$caught_worker_exception)
  expect_identical(res$exception_message, "worker_exception_probe")
  expect_true(res$post_exception_ok)
  expect_true(res$shutdown_clean)
})

test_that("DetRng distributions, edge guards, and stream determinism pass", {
  res <- moire:::det_rng_probe(50000L, 42L)
  expect_true(res$float_strictly_lt_one)
  expect_true(res$reject_neginf)
  expect_true(res$reject_nan)
  expect_true(res$accept_posinf)
  expect_true(res$caught_degenerate_log)
  expect_true(res$deterministic_same_key)
  expect_true(res$distinct_units)

  expect_equal(mean(res$unif_d), 0.5, tolerance = 0.01)
  expect_equal(var(res$unif_d), 1 / 12, tolerance = 0.005)
  expect_equal(mean(res$unif_f), 0.5, tolerance = 0.01)
  expect_equal(mean(res$norm), 0.0, tolerance = 0.02)
  expect_equal(sd(res$norm), 1.0, tolerance = 0.02)
  expect_equal(mean(res$gamma_lt1), 0.5 * 2.0, tolerance = 0.05)
  expect_equal(var(res$gamma_lt1), 0.5 * 4.0, tolerance = 0.15)
  expect_equal(mean(res$gamma_gt1), 3.5 * 2.0, tolerance = 0.1)
  expect_equal(var(res$gamma_gt1), 3.5 * 4.0, tolerance = 0.4)
  expect_equal(mean(res$beta), 2 / 7, tolerance = 0.01)
  expect_equal(var(res$beta), (2 * 5) / (49 * 8), tolerance = 0.005)
  expect_equal(colMeans(res$dirichlet), c(1, 2, 3) / 6, tolerance = 0.01)
  expect_true(all(abs(rowSums(res$dirichlet) - 1) < 1e-5))
})

test_that("within_chain_threads option validation, conflict check, and capping work", {
  set.seed(101)
  sim <- simulate_data(
    coi_rate = 2, num_samples = 12,
    epsilon_pos = 0.02, epsilon_neg = 0.05,
    allele_freqs = list(c(0.5, 0.5), c(0.4, 0.3, 0.3), c(0.6, 0.4))
  )

  expect_error(
    run_mcmc(sim, within_chain_threads = 0L, burnin = 5, samples_per_chain = 5, verbose = FALSE),
    "within_chain_threads"
  )
  expect_error(
    run_mcmc(sim, within_chain_threads = 1.5, burnin = 5, samples_per_chain = 5, verbose = FALSE),
    "within_chain_threads"
  )
  expect_error(
    run_mcmc(sim, within_chain_threads = 2L, pt_num_threads = 2L, pt_chains = 2,
             burnin = 5, samples_per_chain = 5, verbose = FALSE),
    "within_chain_threads > 1"
  )

  hw <- moire:::hardware_concurrency_rcpp()
  expect_warning(
    resolved <- moire:::resolve_mcmc_args(
      sim, within_chain_threads = hw + 10L, burnin = 5, samples_per_chain = 5,
      verbose = FALSE, seed = 1L
    ),
    "exceeds hardware concurrency"
  )
  expect_identical(resolved$args$within_chain_threads, as.integer(hw))
})

test_that("parallel::mclapply forks cleanly after threaded run_mcmc", {
  skip_on_os("windows")
  set.seed(102)
  sim <- simulate_data(
    coi_rate = 2, num_samples = 16,
    epsilon_pos = 0.02, epsilon_neg = 0.05,
    allele_freqs = replicate(8, {
      x <- c(0.4, 0.3, 0.2, 0.1)
      x / sum(x)
    }, simplify = FALSE)
  )
  fit1 <- run_mcmc(
    sim, burnin = 10, samples_per_chain = 10,
    within_chain_threads = 4L, verbose = FALSE, seed = 7L
  )
  expect_equal(length(fit1$chains[[1]]$coi[[1]]), 10L)

  # Fork immediately after threaded run_mcmc: zero live worker threads remain.
  forked <- parallel::mclapply(1:2, function(k) {
    fit_k <- run_mcmc(
      sim, burnin = 8, samples_per_chain = 8,
      within_chain_threads = 2L, verbose = FALSE, seed = 10L + k
    )
    length(fit_k$chains[[1]]$coi[[1]])
  }, mc.cores = 2L)
  expect_identical(forked, list(8L, 8L))

  # Multi-chain mclapply inside run_mcmc with within_chain_threads > 1.
  fit_mc <- run_mcmc(
    sim, num_chains = 2L, num_cores = 2L, within_chain_threads = 2L,
    burnin = 8, samples_per_chain = 8, verbose = FALSE, seed = 19L
  )
  expect_equal(length(fit_mc$chains), 2L)
})

# Helper to compare chains bit-identically (dropping wall-clock timing & thread arg).
strip_non_deterministic_fields <- function(fit) {
  fit$runtime <- NULL
  fit$args$within_chain_threads <- NULL
  fit$sampler_args$within_chain_threads <- NULL
  fit
}

expect_thread_count_bit_identity <- function(sim, ..., threads = c(1L, 2L, 4L, 8L)) {
  old_opt <- getOption("moire.parallel_kernels")
  on.exit(options(moire.parallel_kernels = old_opt), add = TRUE)

  fits <- lapply(threads, function(nt) {
    options(moire.parallel_kernels = (nt == 1L))
    fit <- run_mcmc(
      sim, ..., within_chain_threads = nt, verbose = FALSE, seed = 23L
    )
    strip_non_deterministic_fields(fit)
  })
  ref <- fits[[1]]
  for (idx in seq_along(threads)[-1]) {
    expect_identical(
      fits[[idx]], ref,
      info = sprintf("threads = %d vs threads = %d (DetRng)", threads[idx], threads[1])
    )
  }
  invisible(ref)
}

test_that("within_chain_threads = 1 (DetRng), 2, 4, 8 are bit-identical across all model regimes", {
  # 1. Plain K = 1
  set.seed(201)
  freqs_10 <- replicate(10, c(0.35, 0.3, 0.2, 0.15), simplify = FALSE)
  sim_plain <- simulate_data(
    coi_rate = 2.5, num_samples = 18,
    epsilon_pos = 0.02, epsilon_neg = 0.05,
    allele_freqs = freqs_10
  )
  expect_thread_count_bit_identity(
    sim_plain, burnin = 12, samples_per_chain = 10
  )

  # 2. Marginalized latents
  expect_thread_count_bit_identity(
    sim_plain, marginalize_latents = TRUE,
    burnin = 12, samples_per_chain = 10
  )

  # 3. freq_sampler = "nuts" (K = 1)
  expect_thread_count_bit_identity(
    sim_plain, freq_sampler = "nuts",
    burnin = 12, samples_per_chain = 10
  )

  # 4. Unlabelled K = 3 F-model (label_gibbs_interval = 1 and "auto", plus freq_sampler = "nuts")
  set.seed(202)
  sim_pop <- simulate_data(
    coi_rate = 2.0, num_samples = 18,
    epsilon_pos = 0.02, epsilon_neg = 0.05,
    allele_freqs = freqs_10
  )
  expect_thread_count_bit_identity(
    sim_pop, num_populations = 3L, label_gibbs_interval = 1L,
    burnin = 12, samples_per_chain = 10
  )
  expect_thread_count_bit_identity(
    sim_pop, num_populations = 3L, label_gibbs_interval = "auto",
    burnin = 16, samples_per_chain = 10
  )
  expect_thread_count_bit_identity(
    sim_pop, num_populations = 3L, freq_sampler = "nuts",
    burnin = 12, samples_per_chain = 8
  )

  # 5. Read-count model (within_host_sampler = "rw" and "nuts")
  set.seed(203)
  sim_counts <- simulate_data(
    coi_rate = 2.5, num_samples = 16,
    epsilon_pos = 0.02, epsilon_neg = 0.05,
    allele_freqs = freqs_10,
    read_depth = 200, within_host_evenness = 1.5
  )
  expect_thread_count_bit_identity(
    sim_counts, count_observation = TRUE, within_host_sampler = "rw",
    burnin = 10, samples_per_chain = 8
  )
  expect_thread_count_bit_identity(
    sim_counts, count_observation = TRUE, within_host_sampler = "nuts",
    burnin = 10, samples_per_chain = 8
  )

  # 6. Site-field ("rw" and "nuts")
  site_labels <- rep(c("A", "B", "C"), length.out = length(sim_pop$sample_ids))
  site_coords <- matrix(c(0, 0, 10, 0, 5, 8), ncol = 2, byrow = TRUE,
                        dimnames = list(c("A", "B", "C"), c("x", "y")))
  expect_thread_count_bit_identity(
    sim_pop, population_labels = site_labels,
    site_field = TRUE, site_coordinates = site_coords,
    site_field_sampler = "rw",
    burnin = 10, samples_per_chain = 8
  )
  expect_thread_count_bit_identity(
    sim_pop, population_labels = site_labels,
    site_field = TRUE, site_coordinates = site_coords,
    site_field_sampler = "nuts",
    burnin = 10, samples_per_chain = 8
  )

  # 7. Clone families (group_parents = 2) with small L = 4 < 8 threads
  set.seed(204)
  freqs_4 <- replicate(4, c(0.4, 0.3, 0.2, 0.1), simplify = FALSE)
  sim_fam <- simulate_data(
    coi_rate = 2.0, num_samples = 14,
    epsilon_pos = 0.02, epsilon_neg = 0.05,
    allele_freqs = freqs_4
  )
  expect_thread_count_bit_identity(
    sim_fam, clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
    burnin = 14, samples_per_chain = 8
  )
})

test_that("sweep_state_probe and label_kernel_probe pass with live ThreadPool", {
  set.seed(301)
  freqs <- replicate(8, c(0.4, 0.3, 0.2, 0.1), simplify = FALSE)
  sim <- simulate_data(
    coi_rate = 2.0, num_samples = 16,
    epsilon_pos = 0.02, epsilon_neg = 0.05,
    allele_freqs = freqs
  )
  site_labels <- rep(c("A", "B", "C"), length.out = length(sim$sample_ids))
  site_coords <- matrix(c(0, 0, 10, 0, 5, 8), ncol = 2, byrow = TRUE,
                        dimnames = list(c("A", "B", "C"), c("x", "y")))

  check_sweep <- function(...) {
    args <- probe_args(sim, within_chain_threads = 4L, burnin = 15, ...)
    df <- moire:::sweep_state_probe(args, sweeps = 12L)
    expect_lt(max(df$fresh), 1e-4)
    expect_lt(max(df$saved), 1e-4)
    expect_lt(max(df$total), 1e-4)
  }

  check_sweep()
  check_sweep(marginalize_latents = TRUE)
  check_sweep(num_populations = 3L, label_gibbs_interval = 1L)
  check_sweep(num_populations = 3L, freq_sampler = "nuts")
  check_sweep(
    population_labels = site_labels, site_field = TRUE,
    site_coordinates = site_coords, site_field_sampler = "nuts"
  )
  check_sweep(clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L)

  # Read-count within-host NUTS state probe
  set.seed(302)
  sim_c <- simulate_data(
    coi_rate = 2.0, num_samples = 14,
    epsilon_pos = 0.02, epsilon_neg = 0.05,
    allele_freqs = freqs, read_depth = 200, within_host_evenness = 1.5
  )
  args_c <- probe_args(
    sim_c, count_observation = TRUE, within_host_sampler = "nuts",
    within_chain_threads = 4L, burnin = 15
  )
  df_c <- moire:::sweep_state_probe(args_c, sweeps = 10L)
  expect_lt(max(df_c$fresh), 1e-4)
  expect_lt(max(df_c$saved), 1e-4)
  expect_lt(max(df_c$total), 1e-4)

  # Label kernel probe with live ThreadPool
  args_lbl <- probe_args(
    sim, num_populations = 3L, within_chain_threads = 4L, burnin = 15
  )
  lp <- moire:::label_kernel_probe(args_lbl, sweeps = 8L, split_merge_attempts = 4L)
  expect_lt(lp$start_drift, 1e-4)
  expect_lt(lp$mh_ratio, 1e-4)
  expect_lt(lp$gibbs_membership, 1e-4)
  expect_lt(lp$after_gibbs, 1e-4)
  expect_lt(lp$after_mh, 1e-4)
  expect_lt(lp$after_split_merge, 1e-4)
})

test_that("checkpoint reload and Parquet resume_mcmc are bit-identical at within_chain_threads = 4", {
  set.seed(401)
  freqs <- replicate(8, c(0.4, 0.3, 0.2, 0.1), simplify = FALSE)
  sim <- simulate_data(
    coi_rate = 2.0, num_samples = 16,
    epsilon_pos = 0.02, epsilon_neg = 0.05,
    allele_freqs = freqs
  )

  # 1. C++ checkpoint_trace_probe with reload
  args <- probe_args(
    sim, num_populations = 3L, within_chain_threads = 4L,
    burnin = 10, samples_per_chain = 10
  )
  tr <- moire:::checkpoint_trace_probe(args, sweeps = 16L, checkpoint_every = 4L, resume_at = 8L)
  expect_identical(tr$resumed, tr$in_place)

  # 2. Parquet run store + resume_mcmc() bit-identity at within_chain_threads = 4
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")
  dir_full <- tempfile("moire_tp_full_")
  dir_res <- tempfile("moire_tp_res_")
  on.exit(unlink(c(dir_full, dir_res), recursive = TRUE), add = TRUE)

  run_mcmc(
    sim, burnin = 8, samples_per_chain = 16, window = 8,
    within_chain_threads = 4L, output_dir = dir_full,
    verbose = FALSE, seed = 41L
  )
  run_mcmc(
    sim, burnin = 8, samples_per_chain = 8, window = 8,
    within_chain_threads = 4L, output_dir = dir_res,
    verbose = FALSE, seed = 41L
  )
  resume_mcmc(dir_res, samples_per_chain = 16, verbose = FALSE)

  st_full <- open_moire_store(dir_full)
  st_res <- open_moire_store(dir_res)
  expect_identical(
    as.data.frame(summarize_coi(st_res)),
    as.data.frame(summarize_coi(st_full))
  )
  expect_identical(
    as.data.frame(summarize_allele_freqs(st_res)),
    as.data.frame(summarize_allele_freqs(st_full))
  )
})
