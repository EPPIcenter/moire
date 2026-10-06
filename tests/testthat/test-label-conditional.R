# The label moves against the joint density, rescored from scratch
# (src/chain_probe.cpp). Every term that depends on a sample's population
# has to enter the Metropolized ratio, the Gibbs conditional and the
# split-merge ratio, and has to be rewritten when the label changes.

# Weak data, so that labels move: two loci, or ten with every observation
# missing.
probe_sim <- function(loci, all_missing) {
  set.seed(1)
  sim <- moire::simulate_data(
    coi_rate = 3, num_samples = 30,
    locus_freq_alphas = replicate(loci, rep(1, 6), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.1,
    co_transmission_fraction = 0.4, co_transmission_duplication = 1 / 3
  )
  if (all_missing) {
    sim$is_missing[] <- TRUE
  }
  sim
}

# run_mcmc's resolved argument list, captured where it would cross into C++.
probe_args <- function(sim, ...) {
  captured <- NULL
  testthat::local_mocked_bindings(
    run_mcmc_rcpp = function(args) {
      captured <<- args
      stop("captured")
    },
    .package = "moire"
  )
  try(suppressMessages(moire::run_mcmc(
    sim, verbose = FALSE, burnin = 1, samples_per_chain = 1,
    pt_chains = 1, seed = 5L, num_populations = 3,
    population_concentration = 1, ...
  )), silent = TRUE)
  captured$chain_number <- 1
  captured$simple_verbose <- FALSE
  captured$samples <- captured$samples_per_chain
  captured
}

for (opts in list(
  list(co_transmission = FALSE, population_coi = FALSE),
  list(co_transmission = FALSE, population_coi = TRUE),
  list(co_transmission = TRUE, population_coi = FALSE),
  list(co_transmission = TRUE, population_coi = TRUE)
)) {
  label <- sprintf(
    "co_transmission = %s, population_coi = %s",
    opts$co_transmission, opts$population_coi
  )
  test_that(paste("label moves score the joint density:", label), {
    moved <- 0
    for (data in list(probe_sim(2, FALSE), probe_sim(10, TRUE))) {
      args <- do.call(probe_args, c(list(data), opts))
      res <- moire:::label_kernel_probe(args, sweeps = 30, split_merge_attempts = 200)
      expect_lt(res$start_drift, 1e-3)
      expect_lt(res$mh_ratio, 1e-3)
      expect_lt(res$gibbs_membership, 1e-4)
      expect_lt(res$after_gibbs, 1e-3)
      expect_lt(res$after_mh, 1e-3)
      expect_lt(res$after_split_merge, 1e-3)
      moved <- moved + res$mh_accepts + res$split_accepts + res$merge_accepts
    }
    # Otherwise the checks after each move would hold trivially.
    expect_gt(moved, 0)
  })
}
