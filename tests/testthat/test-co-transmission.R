# The co-transmission model (ADR-0009): within-host relatedness modelled
# through the mechanism that produces it, J inoculations of which B carried
# co-transmitted siblings, rather than as a per-sample rate.

ct_sim <- function(seed = 1L, n = 40L, loci = 20L, alleles = 8L,
                   omega = 0.4, ...) {
  set.seed(seed)
  moire::simulate_data(
    mean_coi = 3, num_samples = n,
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

test_that("the simulator draws co-transmission and derives relatedness", {
  sim <- ct_sim(omega = 0.5, n = 60L)
  expect_length(sim$sample_co_transmitting, 60)
  # B <= J, and B is actually drawn rather than left at zero.
  expect_true(all(sim$sample_co_transmitting <= sim$sample_cois))
  expect_gt(sum(sim$sample_co_transmitting), 0)
  # Relatedness is a consequence here, not a parameter: it is the r a COI
  # of J + B would need to give the same effective COI.
  strains <- sim$sample_cois + sim$sample_co_transmitting
  effective <- sim$sample_cois + sim$sample_co_transmitting / 3
  want <- ifelse(strains > 1, 1 - (effective - 1) / (strains - 1), 0)
  expect_equal(sim$sample_relatedness, want)
  # A sample with no co-transmission is unrelated whatever its COI.
  expect_true(all(sim$sample_relatedness[sim$sample_co_transmitting == 0] == 0))
})

test_that("simulating without co-transmission is unchanged", {
  # The option is additive: leaving it off must not consume the stream.
  set.seed(3)
  a <- moire::simulate_data(
    mean_coi = 3, num_samples = 10,
    locus_freq_alphas = replicate(4, rep(1, 4), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.1,
    internal_relatedness_alpha = 1, internal_relatedness_beta = 5)
  set.seed(3)
  b <- moire::simulate_data(
    mean_coi = 3, num_samples = 10,
    locus_freq_alphas = replicate(4, rep(1, 4), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.1,
    internal_relatedness_alpha = 1, internal_relatedness_beta = 5,
    co_transmission_fraction = NULL)
  expect_identical(a$data, b$data)
  expect_null(a$sample_co_transmitting)
})

test_that("the fit returns the co-transmission outputs, and only then", {
  sim <- ct_sim()
  res <- ct_fit(sim)
  ch <- res$chains[[1]]
  expect_true(all(c("co_transmitting", "co_transmission_fraction",
                    "co_transmission_duplication") %in% names(ch)))
  expect_length(ch$co_transmitting, length(sim$sample_ids))
  expect_length(ch$co_transmission_fraction, 1)
  expect_length(ch$co_transmission_duplication, 100)

  plain <- moire::run_mcmc(
    sim, is_missing = sim$is_missing, burnin = 20, samples_per_chain = 20,
    verbose = FALSE, seed = 12L, pt_chains = 1)
  expect_false(any(c("co_transmitting", "co_transmission_fraction",
                     "co_transmission_duplication") %in%
                     names(plain$chains[[1]])))
})

test_that("the sampler respects the grid's constraints", {
  sim <- ct_sim(n = 30L, loci = 12L)
  ch <- ct_fit(sim, burnin = 60, samples = 60)$chains[[1]]
  for (s in seq_along(ch$coi)) {
    j <- ch$coi[[s]]
    b <- ch$co_transmitting[[s]]
    expect_true(all(j >= 1), info = paste("sample", s))
    expect_true(all(b >= 0 & b <= j), info = paste("sample", s))
    # J + B lineages must fit under max_coi.
    expect_true(all(j + b <= 40), info = paste("sample", s))
  }
  omega <- unlist(ch$co_transmission_fraction)
  expect_true(all(omega > 0 & omega < 1))
  expect_true(all(ch$co_transmission_duplication > 0 &
                    ch$co_transmission_duplication < 1))
  expect_true(all(is.finite(ch$llik_sample)))
})

test_that("relatedness is reported as the derived quantity", {
  # It is not a parameter under this model, but it is still returned so
  # that the two models' outputs line up: 1 - (e - 1) / (J + B - 1).
  sim <- ct_sim(n = 25L, loci = 12L)
  ch <- ct_fit(sim, burnin = 60, samples = 60)$chains[[1]]
  psi <- ch$co_transmission_duplication
  for (s in seq_along(ch$coi)) {
    j <- ch$coi[[s]]
    b <- ch$co_transmitting[[s]]
    strains <- j + b
    e <- j + b * psi
    want <- ifelse(strains > 1, 1 - (e - 1) / (strains - 1), 0)
    expect_equal(ch$relatedness[[s]], want, tolerance = 1e-5,
                 info = paste("sample", s))
  }
})

test_that("psi can be held at its prior mean", {
  sim <- ct_sim(n = 25L, loci = 12L)
  ch <- ct_fit(sim, burnin = 40, samples = 40, fixed_psi = TRUE,
               psi_alpha = 2, psi_beta = 4)$chains[[1]]
  psi <- ch$co_transmission_duplication
  expect_true(all(psi == psi[1]))
  expect_equal(psi[1], 1 / 3, tolerance = 1e-6)
})

test_that("a known co-transmission fraction is recovered", {
  # The headline claim. Kept small enough to run here; the precision this
  # reaches at survey scale is in the design doc.
  skip_on_cran()
  sim <- ct_sim(seed = 7L, n = 120L, loci = 60L, omega = 0.6)
  # The error rates are bounded to a range an assay could plausibly have.
  # Under the package defaults (Beta(1, 1) on [0, 2], one expected false
  # call per locus a priori) the fit explains extra observed alleles as
  # noise rather than lineages and omega comes back near 0.38: the
  # error-rate/lineage confound in the binary observation model, which
  # a sampler that mixes exposes and one that does not can hide.
  res <- ct_fit(sim, burnin = 400, samples = 400,
                max_eps_pos = 0.1, max_eps_neg = 0.5)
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

test_that("summarize_co_transmission refuses results without it", {
  sim <- ct_sim(n = 20L, loci = 8L)
  plain <- moire::run_mcmc(
    sim, is_missing = sim$is_missing, burnin = 20, samples_per_chain = 20,
    verbose = FALSE, seed = 1L, pt_chains = 1)
  expect_error(moire::summarize_co_transmission(plain),
               "not fit with `co_transmission = TRUE`")
})

test_that("the option is validated", {
  sim <- ct_sim(n = 10L, loci = 4L)
  base <- list(sim, is_missing = sim$is_missing, burnin = 5,
               samples_per_chain = 5, verbose = FALSE, pt_chains = 1)
  expect_error(
    do.call(moire::run_mcmc, c(base, list(co_transmission = NA))),
    "must be TRUE or FALSE")
  expect_error(
    do.call(moire::run_mcmc,
            c(base, list(co_transmission = TRUE, allow_relatedness = FALSE))),
    "allow_relatedness")
  expect_error(
    do.call(moire::run_mcmc,
            c(base, list(co_transmission = TRUE, omega_alpha = 0))),
    "omega_alpha")
  expect_error(
    do.call(moire::run_mcmc,
            c(base, list(co_transmission = TRUE, psi_beta = -1))),
    "psi_beta")
})

test_that("co-transmission works with population structure", {
  skip_on_cran()
  sim <- ct_sim(seed = 5L, n = 60L, loci = 20L, omega = 0.4)
  res <- moire::run_mcmc(
    sim, is_missing = sim$is_missing, co_transmission = TRUE,
    num_populations = 2, burnin = 100, samples_per_chain = 100,
    verbose = FALSE, seed = 4L, pt_chains = 1)
  ch <- res$chains[[1]]
  # One fraction per population, which is the form the mechanism is
  # expected to vary in.
  expect_length(ch$co_transmission_fraction, 2)
  summary <- moire::summarize_co_transmission(res)
  expect_equal(nrow(summary), 2)
  expect_true(all(is.finite(ch$llik_sample)))
})
