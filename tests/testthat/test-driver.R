driver_sim_data <- function(seed = 4L, num_samples = 20L, num_loci = 5L,
                            num_alleles = 4L, clone_families = TRUE) {
  set.seed(seed)
  simulate_data(
    coi_rate = 1.5,
    num_samples = num_samples,
    locus_freq_alphas = replicate(num_loci, rep(1, num_alleles), simplify = FALSE),
    epsilon_pos = 0.01,
    epsilon_neg = 0.05,
    missingness = 0,
    clone_sharing_fraction = 0.6,
    clone_concentration = 2,
    clone_families = clone_families,
    group_drift = 0.4
  )
}

drop_runtime <- function(res) {
  res$total_runtime <- NULL
  res
}

test_that("stepping a driver with window = 7 matches run_mcmc_rcpp() and follows the Window grid", {
  sim <- driver_sim_data()
  resolved <- resolve_mcmc_args(
    sim,
    verbose = FALSE,
    burnin = 20,
    samples_per_chain = 16,
    thin = 3,
    pt_chains = 3,
    clone_sharing = TRUE,
    clone_families = TRUE,
    clone_formation_fraction = 0.25,
    seed = 29L
  )
  cargs <- chain_args(resolved, 1L)

  cargs_win <- cargs
  cargs_win$window <- 7L
  ref <- run_mcmc_rcpp(cargs_win)

  created <- mcmc_driver_new(cargs, window = 7L, sink = "accumulate")
  expect_true(is.list(created))
  expect_true("driver" %in% names(created))
  expect_false(isTRUE(created$initialization_failed))

  steps <- list()
  repeat {
    st <- mcmc_driver_step(created$driver)
    steps[[length(steps) + 1L]] <- st
    if (isTRUE(st$done)) {
      break
    }
  }

  expect_length(steps, 6L)
  expect_identical(vapply(steps, `[[`, integer(1), "window"), 0:5)
  expect_identical(
    vapply(steps, `[[`, character(1), "phase"),
    c("burn_in", "burn_in", "burn_in", "sampling", "sampling", "sampling")
  )
  expect_identical(
    vapply(steps, `[[`, integer(1), "first_iteration"),
    c(1L, 8L, 15L, 21L, 28L, 35L)
  )
  expect_identical(
    vapply(steps, `[[`, integer(1), "last_iteration"),
    c(7L, 14L, 20L, 27L, 34L, 36L)
  )
  expect_identical(
    vapply(steps, `[[`, integer(1), "sweeps"),
    c(7L, 7L, 6L, 7L, 7L, 2L)
  )
  expect_identical(
    vapply(steps, `[[`, character(1), "status"),
    c("running", "running", "running", "running", "running", "completed")
  )
  expect_identical(
    vapply(steps, `[[`, logical(1), "done"),
    c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE)
  )
  expect_identical(
    vapply(steps, `[[`, logical(1), "burn_in_ended"),
    c(FALSE, FALSE, TRUE, FALSE, FALSE, FALSE)
  )
  expect_true(all(vapply(steps, function(s) is.numeric(s$seconds) && s$seconds >= 0, logical(1))))

  res1 <- mcmc_driver_result(created$driver)
  res2 <- mcmc_driver_result(created$driver)
  expect_identical(names(res1), names(ref))
  expect_identical(drop_runtime(res1), drop_runtime(ref))
  expect_identical(drop_runtime(res1), drop_runtime(res2))

  expect_error(mcmc_driver_step(created$driver), "completed")
})

test_that("window = NA produces one Window per phase and burnin = 0 starts in sampling", {
  sim <- driver_sim_data(seed = 5L, num_samples = 8L, num_loci = 3L, clone_families = FALSE)
  resolved <- resolve_mcmc_args(
    sim,
    verbose = FALSE,
    burnin = 10,
    samples_per_chain = 12,
    thin = 2,
    pt_chains = 1,
    seed = 31L
  )
  cargs <- chain_args(resolved, 1L)
  ref <- run_mcmc_rcpp(cargs)

  for (w in list(NA, NA_integer_, NA_real_, NULL)) {
    created <- mcmc_driver_new(cargs, window = w)
    s0 <- mcmc_driver_step(created$driver)
    expect_identical(s0$window, 0L)
    expect_identical(s0$phase, "burn_in")
    expect_identical(s0$first_iteration, 1L)
    expect_identical(s0$last_iteration, 10L)
    expect_identical(s0$sweeps, 10L)
    expect_identical(s0$status, "running")
    expect_false(s0$done)
    expect_true(s0$burn_in_ended)

    s1 <- mcmc_driver_step(created$driver)
    expect_identical(s1$window, 1L)
    expect_identical(s1$phase, "sampling")
    expect_identical(s1$first_iteration, 11L)
    expect_identical(s1$last_iteration, 22L)
    expect_identical(s1$sweeps, 12L)
    expect_identical(s1$status, "completed")
    expect_true(s1$done)
    expect_false(s1$burn_in_ended)

    expect_identical(drop_runtime(mcmc_driver_result(created$driver)), drop_runtime(ref))
  }

  # Exact multiple burn-in boundary closes burn-in without an empty trailing Window.
  cargs_exact <- cargs
  cargs_exact$burnin <- 14L
  cargs_exact$samples <- 10L
  created_exact <- mcmc_driver_new(cargs_exact, window = 7L)
  st_exact <- list()
  repeat {
    st <- mcmc_driver_step(created_exact$driver)
    st_exact[[length(st_exact) + 1L]] <- st
    if (st$done) break
  }
  expect_identical(vapply(st_exact, `[[`, integer(1), "window"), 0:3)
  expect_identical(
    vapply(st_exact, `[[`, character(1), "phase"),
    c("burn_in", "burn_in", "sampling", "sampling")
  )
  expect_identical(
    vapply(st_exact, `[[`, integer(1), "first_iteration"),
    c(1L, 8L, 15L, 22L)
  )
  expect_identical(
    vapply(st_exact, `[[`, integer(1), "last_iteration"),
    c(7L, 14L, 21L, 24L)
  )
  expect_identical(
    vapply(st_exact, `[[`, logical(1), "burn_in_ended"),
    c(FALSE, TRUE, FALSE, FALSE)
  )

  # burnin = 0 enters sampling immediately and flags burn_in_ended on Window 0.
  cargs_zero_burn <- cargs
  cargs_zero_burn$burnin <- 0L
  cargs_zero_burn$samples <- 10L
  cargs_zero_burn_win <- cargs_zero_burn
  cargs_zero_burn_win$window <- 6L
  ref_zero <- run_mcmc_rcpp(cargs_zero_burn_win)
  created_zero <- mcmc_driver_new(cargs_zero_burn, window = 6L)
  z0 <- mcmc_driver_step(created_zero$driver)
  expect_identical(z0$window, 0L)
  expect_identical(z0$phase, "sampling")
  expect_identical(z0$first_iteration, 1L)
  expect_identical(z0$last_iteration, 6L)
  expect_identical(z0$sweeps, 6L)
  expect_true(z0$burn_in_ended)
  expect_false(z0$done)

  z1 <- mcmc_driver_step(created_zero$driver)
  expect_identical(z1$window, 1L)
  expect_identical(z1$phase, "sampling")
  expect_identical(z1$first_iteration, 7L)
  expect_identical(z1$last_iteration, 10L)
  expect_identical(z1$sweeps, 4L)
  expect_false(z1$burn_in_ended)
  expect_true(z1$done)
  expect_identical(z1$status, "completed")
  expect_identical(drop_runtime(mcmc_driver_result(created_zero$driver)), drop_runtime(ref_zero))

  # Argument validation
  expect_error(mcmc_driver_new(cargs, window = 0L), "window")
  expect_error(mcmc_driver_new(cargs, window = -3L), "window")
  expect_error(mcmc_driver_new(cargs, window = 2.5), "window")
  expect_error(mcmc_driver_new(cargs, window = c(5L, 10L)), "window")
  expect_error(mcmc_driver_new(cargs, window = "5"), "window")
  expect_error(mcmc_driver_new(cargs, window = 5L, sink = "bogus"), "sink")
})

test_that("cleared external pointer errors with the documented message on every entry point", {
  sim <- driver_sim_data(seed = 6L, num_samples = 6L, num_loci = 3L, clone_families = FALSE)
  cargs <- chain_args(
    resolve_mcmc_args(sim, verbose = FALSE, burnin = 4, samples_per_chain = 4, seed = 41L),
    1L
  )

  created <- mcmc_driver_new(cargs, window = 4L)
  tf <- tempfile(fileext = ".rds")
  on.exit(unlink(tf), add = TRUE)
  saveRDS(created$driver, tf)
  reloaded <- readRDS(tf)

  expected_msg <- "the sampler for this run is gone; open the store and call resume_mcmc\\(\\)"
  expect_error(mcmc_driver_step(reloaded), expected_msg)
  expect_error(mcmc_driver_result(reloaded), expected_msg)
  expect_error(mcmc_driver_step(NULL), expected_msg)
  expect_error(mcmc_driver_result(NULL), expected_msg)
})

test_that("building a second driver from different data invalidates stepping the first", {
  sim_a <- driver_sim_data(seed = 7L, num_samples = 6L, num_loci = 3L, num_alleles = 4L, clone_families = FALSE)
  sim_b <- driver_sim_data(seed = 8L, num_samples = 8L, num_loci = 4L, num_alleles = 5L, clone_families = FALSE)

  cargs_a <- chain_args(
    resolve_mcmc_args(sim_a, verbose = FALSE, burnin = 10, samples_per_chain = 10, seed = 51L),
    1L
  )
  cargs_b <- chain_args(
    resolve_mcmc_args(sim_b, verbose = FALSE, burnin = 6, samples_per_chain = 6, seed = 52L),
    1L
  )

  drv_a <- mcmc_driver_new(cargs_a, window = 5L)$driver
  st_a0 <- mcmc_driver_step(drv_a)
  expect_identical(st_a0$window, 0L)
  expect_false(st_a0$done)

  drv_b <- mcmc_driver_new(cargs_b, window = 6L)$driver

  expect_error(mcmc_driver_step(drv_a), "GenotypingData")
  expect_error(mcmc_driver_result(drv_a), "GenotypingData")

  # The second driver still steps and finishes cleanly.
  repeat {
    st_b <- mcmc_driver_step(drv_b)
    if (st_b$done) break
  }
  expect_identical(st_b$status, "completed")
  res_b <- mcmc_driver_result(drv_b)
  expect_length(res_b$coi, length(sim_b$sample_ids))
})

test_that("max_runtime = 0 ends immediately with status max_runtime matching run_mcmc_rcpp()", {
  sim <- driver_sim_data(seed = 9L, num_samples = 6L, num_loci = 3L, clone_families = FALSE)
  cargs <- chain_args(
    resolve_mcmc_args(
      sim,
      verbose = FALSE,
      burnin = 10,
      samples_per_chain = 10,
      max_runtime = 0,
      seed = 61L
    ),
    1L
  )

  ref <- run_mcmc_rcpp(cargs)
  expect_true(ref$max_runtime_reached)

  drv <- mcmc_driver_new(cargs, window = 5L)$driver
  st <- mcmc_driver_step(drv)
  expect_identical(st$window, 0L)
  expect_identical(st$phase, "burn_in")
  expect_identical(st$first_iteration, 0L)
  expect_identical(st$last_iteration, 0L)
  expect_identical(st$sweeps, 0L)
  expect_identical(st$status, "max_runtime")
  expect_true(st$done)
  expect_false(st$burn_in_ended)

  res <- mcmc_driver_result(drv)
  expect_true(res$max_runtime_reached)
  expect_identical(drop_runtime(res), drop_runtime(ref))
})

test_that("initialization failure returns the same diagnostics list as run_mcmc_rcpp()", {
  sim <- driver_sim_data(seed = 10L, num_samples = 6L, num_loci = 3L, clone_families = FALSE)
  # Ensure at least one sample has >= 2 observed alleles at locus 1 while max_coi = 1
  # and max_eps_pos = 0, forcing a non-finite genotyping log-likelihood on every try.
  sim$data[[1]][[1]] <- c(1L, 1L, rep(0L, length(sim$data[[1]][[1]]) - 2L))
  sim$is_missing[1, 1] <- FALSE

  cargs <- chain_args(
    resolve_mcmc_args(
      sim,
      verbose = FALSE,
      burnin = 5,
      samples_per_chain = 5,
      max_coi = 1,
      max_eps_pos = 1e-6,
      max_initialization_tries = 3,
      seed = 71L
    ),
    1L
  )
  cargs$max_eps_pos <- 0

  ref <- run_mcmc_rcpp(cargs)
  expect_true(isTRUE(ref$initialization_failed))
  expect_true(is.list(ref$diagnostics))

  created <- mcmc_driver_new(cargs, window = 5L)
  expect_true(isTRUE(created$initialization_failed))
  expect_false("driver" %in% names(created))
  expect_identical(created, ref)
})

test_that("run_mcmc_rcpp preserves verbose banner, progress bar, and simple_verbose output", {
  sim <- driver_sim_data(seed = 11L, num_samples = 6L, num_loci = 3L, clone_families = FALSE)
  cargs_quiet <- chain_args(
    resolve_mcmc_args(sim, verbose = FALSE, burnin = 100, samples_per_chain = 100, seed = 81L),
    1L
  )
  ref <- run_mcmc_rcpp(cargs_quiet)

  cargs_simple <- cargs_quiet
  cargs_simple$verbose <- TRUE
  cargs_simple$simple_verbose <- TRUE
  out_simple <- capture.output(res_simple <- run_mcmc_rcpp(cargs_simple))
  expect_true(any(grepl("Chain 1 : 100 / 200 completed", out_simple, fixed = TRUE)))
  expect_true(any(grepl("Chain  1 : 100 / 200 completed", out_simple, fixed = TRUE)))
  expect_identical(drop_runtime(res_simple), drop_runtime(ref))

  cargs_bar <- cargs_quiet
  cargs_bar$verbose <- TRUE
  cargs_bar$simple_verbose <- FALSE
  cargs_bar$use_message <- TRUE
  out_bar <- capture.output(
    res_bar <- suppressMessages(run_mcmc_rcpp(cargs_bar))
  )
  expect_true(any(grepl("-- Starting MCMC --", out_bar, fixed = TRUE)))
  expect_identical(drop_runtime(res_bar), drop_runtime(ref))
})
