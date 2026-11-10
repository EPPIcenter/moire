# Moved from tests/testthat/test-co-transmission.R (formerly under make test-slow): run
# with data-raw/slow_checks/run.R from the package root.

ct_sim <- function(seed = 1L, n = 40L, loci = 20L, alleles = 8L,
                   omega = 0.4, ...) {
  set.seed(seed)
  moire::simulate_data(
    coi_rate = 3, num_samples = n,
    locus_freq_alphas = replicate(loci, rep(1, alleles), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.1,
    co_transmission_fraction = omega,
    co_transmission_duplication = 1 / 3, ...
  )
}

ct_fit <- function(sim, burnin = 100, samples = 100, ...) {
  moire::run_mcmc(
    sim, is_missing = sim$is_missing, co_transmission = TRUE,
    burnin = burnin, samples_per_chain = samples, thin = 1,
    verbose = FALSE, seed = 12L, pt_chains = 1, ...
  )
}

test_that("a known co-transmission fraction is recovered", {
  # The headline claim. Kept small enough to run here; the precision this
  # reaches at survey scale is in the design doc.
  sim <- ct_sim(seed = 7L, n = 120L, loci = 60L, omega = 0.6)
  # The error rates are prior-determined. A flat Beta(1, 1) on [0, 2]
  # explains extra observed alleles as noise rather than lineages and
  # omega comes back near 0.38; the package defaults centre on 0.005
  # false positives and 0.1 false negatives per locus, matching this
  # simulation's dropout and close to its false-positive rate.
  res <- ct_fit(sim, burnin = 400, samples = 400)
  summary <- moire::summarize_co_transmission(res)
  expect_equal(nrow(summary), 1)
  expect_true(summary$post_co_transmission_fraction_lower < 0.6)
  expect_true(summary$post_co_transmission_fraction_upper > 0.6)
  # psi is identified alongside it rather than swallowed by the trade-off.
  expect_lt(abs(summary$post_duplication_mean - 1 / 3), 0.12)
  # And the strain count, which both models share, comes back.
  ch <- res$chains[[1]]
  strains <- sapply(ch$coi, mean) + sapply(ch$co_transmitting, mean)
  expect_lt(abs(mean(strains) -
                  mean(sim$sample_cois + sim$sample_co_transmitting)), 0.4)
})
