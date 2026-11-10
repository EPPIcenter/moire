# Moved from tests/testthat/test-count-observation.R (formerly under make test-slow): run
# with data-raw/slow_checks/run.R from the package root.

cnt_sim <- function(seed = 1L, n = 60L, loci = 40L, alleles = 8L,
                    kappa = 1, floor = 0.01, read_depth = c(500, 3000),
                    ...) {
  set.seed(seed)
  moire::simulate_data(
    coi_rate = 2.5, num_samples = n,
    locus_freq_alphas = replicate(loci, rep(1, alleles), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.05,
    within_host_evenness = kappa, read_depth = read_depth,
    detection_floor = floor, ...
  )
}

cnt_fit <- function(sim, burnin = 400, samples = 400, ...) {
  moire::run_mcmc(
    sim, is_missing = sim$is_missing, burnin = burnin,
    samples_per_chain = samples, thin = 1, verbose = FALSE, seed = 5L,
    pt_chains = 1, ...
  )
}

test_that("within-host evenness is recovered", {
  sim <- cnt_sim(kappa = 1, n = 80L, loci = 50L)
  fit <- cnt_fit(sim, burnin = 600, samples = 600)
  ch <- fit$chains[[1]]
  kappa <- exp(ch$evenness_log_mean)
  expect_gt(quantile(kappa, 0.975), 1)
  expect_lt(quantile(kappa, 0.025), 1)
  # Per-sample draws move, rather than sitting where they started.
  expect_gt(stats::sd(ch$within_host_evenness[[1]]), 0)
})

test_that("an even host and an uneven one are told apart", {
  low <- cnt_fit(cnt_sim(kappa = 0.3, seed = 7L))
  high <- cnt_fit(cnt_sim(kappa = 3, seed = 7L))
  k_low <- exp(mean(low$chains[[1]]$evenness_log_mean))
  k_high <- exp(mean(high$chains[[1]]$evenness_log_mean))
  expect_lt(k_low, k_high)
  # The gap is the point: the reads distinguish these hosts, which
  # presence/absence data cannot.
  expect_gt(k_high / k_low, 3)
})

test_that("the counts identify the false-positive rate better", {
  # A reported allele carrying a third of a locus's reads is a lineage,
  # and one carrying 1% might be noise. The presence/absence model cannot
  # see the difference. With a flat prior the counts pull closer to the
  # simulated 0.01; the package defaults already pin both models there.
  sim <- cnt_sim(kappa = 1, n = 80L, loci = 50L, seed = 11L)
  count <- cnt_fit(sim, eps_pos_alpha = 1, eps_pos_beta = 1,
                   eps_neg_alpha = 1, eps_neg_beta = 1)
  binary <- cnt_fit(sim, count_observation = FALSE,
                    eps_pos_alpha = 1, eps_pos_beta = 1,
                    eps_neg_alpha = 1, eps_neg_beta = 1)
  err <- function(f) {
    abs(mean(sapply(f$chains[[1]]$eps_pos, mean)) - 0.01)
  }
  expect_lt(err(count), err(binary))
})
