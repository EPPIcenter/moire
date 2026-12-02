# The read-count observation model (slice 10): dropout as a consequence of
# how uneven a host is, rather than a free per-sample rate.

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

test_that("the simulator draws reads that agree with the calls", {
  sim <- cnt_sim(kappa = 0.5)
  expect_length(sim$read_counts, length(sim$loci))
  expect_equal(dim(sim$depth), c(length(sim$loci), length(sim$sample_ids)))
  # counts > 0 is exactly the presence/absence data
  for (l in seq_along(sim$data)) {
    for (i in seq_along(sim$data[[l]])) {
      expect_equal(
        as.integer(sim$read_counts[[l]][[i]] > 0),
        as.integer(sim$data[[l]][[i]])
      )
    }
  }
  # An uneven host loses minor alleles to the floor, so the calls hold
  # fewer alleles than the host carries. That gap is what the count model
  # is for, and without it this whole slice has nothing to find.
  hidden <- mean(unlist(lapply(seq_along(sim$data), function(l) {
    sapply(seq_along(sim$data[[l]]), function(i) {
      sum(sim$true_genotypes[[l]][[i]] > 0 & sim$data[[l]][[i]] == 0)
    })
  })))
  expect_gt(hidden, 0.05)
  # An even host loses almost nothing.
  even <- cnt_sim(kappa = 20)
  hidden_even <- mean(unlist(lapply(seq_along(even$data), function(l) {
    sapply(seq_along(even$data[[l]]), function(i) {
      sum(even$true_genotypes[[l]][[i]] > 0 & even$data[[l]][[i]] == 0)
    })
  })))
  expect_lt(hidden_even, hidden)
})

test_that("presence/absence simulation is unchanged without evenness", {
  set.seed(3)
  a <- moire::simulate_data(
    coi_rate = 2, num_samples = 10,
    locus_freq_alphas = replicate(5, rep(1, 4), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.05
  )
  expect_null(a$read_counts)
  expect_null(a$detection_floor)
  expect_null(a$pipeline)
})

test_that("the count model is chosen by the data and can be overridden", {
  sim <- cnt_sim(n = 20L, loci = 10L)
  with_counts <- cnt_fit(sim, burnin = 20, samples = 20)
  expect_false(is.null(with_counts$chains[[1]]$within_host_evenness))
  expect_length(
    with_counts$chains[[1]]$within_host_evenness, length(sim$sample_ids)
  )
  expect_length(with_counts$chains[[1]]$evenness_log_mean, 20)

  off <- cnt_fit(sim, burnin = 20, samples = 20, count_observation = FALSE)
  expect_null(off$chains[[1]]$within_host_evenness)

  # Counts present but ignored must give exactly the presence/absence fit.
  plain <- sim
  plain$read_counts <- NULL
  plain$detection_floor <- NULL
  bare <- cnt_fit(plain, burnin = 20, samples = 20)
  expect_null(bare$chains[[1]]$within_host_evenness)
  expect_identical(
    off$chains[[1]]$llik_sample, bare$chains[[1]]$llik_sample
  )

  expect_error(
    cnt_fit(plain, burnin = 5, samples = 5, count_observation = TRUE),
    "needs read counts"
  )
  expect_error(
    cnt_fit(sim, burnin = 5, samples = 5, detection_reads = -1),
    "non-negative"
  )
})

hidden_alleles <- function(sim) {
  mean(unlist(lapply(seq_along(sim$data), function(l) {
    sapply(seq_along(sim$data[[l]]), function(i) {
      sum(sim$true_genotypes[[l]][[i]] > 0 & sim$data[[l]][[i]] == 0)
    })
  })))
}

test_that("the assay read floor hides minors at low depth, not at high depth", {
  # The 1% filter is false-positive control. The assay is an expected-read
  # threshold: a 4% allele at depth 200 is 8 reads, at depth 10000 is 400,
  # and the fraction cut barely tells them apart.
  shallow_none <- cnt_sim(kappa = 0.5, seed = 5L, n = 40L, loci = 20L,
                          read_depth = c(150, 400), detection_reads = 0)
  shallow_t <- cnt_sim(kappa = 0.5, seed = 5L, n = 40L, loci = 20L,
                       read_depth = c(150, 400), detection_reads = 40)
  deep_none <- cnt_sim(kappa = 0.5, seed = 5L, n = 40L, loci = 20L,
                       read_depth = c(8000, 12000), detection_reads = 0)
  deep_t <- cnt_sim(kappa = 0.5, seed = 5L, n = 40L, loci = 20L,
                    read_depth = c(8000, 12000), detection_reads = 40)
  extra_shallow <- hidden_alleles(shallow_t) - hidden_alleles(shallow_none)
  extra_deep <- hidden_alleles(deep_t) - hidden_alleles(deep_none)
  expect_gt(extra_shallow, 0.05)
  expect_lt(extra_deep, extra_shallow / 2)
})

test_that("Dirichlet recovered mass matches the two-strain simplex", {
  rec1 <- moire:::dirichlet_recovered(0.5, 1, c(0.01, 0.2))
  expect_equal(rec1$mass, 1)
  expect_equal(rec1$richness, 1)
  rec2 <- moire:::dirichlet_recovered(1, 2, 0.5)
  expect_equal(rec2$mass, 0.75)
  expect_equal(rec2$richness, 1)
  rec0 <- moire:::dirichlet_recovered(1.2, 5, 1e-6)
  expect_equal(rec0$mass, 1, tolerance = 1e-5)
  expect_equal(rec0$richness, 5, tolerance = 1e-3)
})

test_that("the assay read floor hides more mass at low depth", {
  # T = 20 binds at D = 200 and is the 1% pipeline at D = 5000.
  shallow <- moire:::dirichlet_recovered(0.4, 2, max(0.01, 19.5 / 200))
  deep <- moire:::dirichlet_recovered(0.4, 2, max(0.01, 19.5 / 5000))
  expect_lt(shallow$mass, deep$mass)
  expect_lt(shallow$richness, deep$richness)
})

test_that("summarize_recovered_mass needs the count model", {
  sim <- cnt_sim(n = 12L, loci = 8L)
  binary <- cnt_fit(sim, burnin = 8, samples = 8, count_observation = FALSE)
  expect_error(
    moire::summarize_recovered_mass(binary),
    "count observation model"
  )
  fit <- cnt_fit(sim, burnin = 8, samples = 8)
  rec <- moire::summarize_recovered_mass(fit)
  expect_equal(nrow(rec), length(sim$sample_ids))
  expect_true(all(rec$post_recovered_mass_mean > 0 &
                    rec$post_recovered_mass_mean <= 1))
  expect_true(all(rec$post_detected_richness_mean >= 1))
  split <- moire::summarize_recovered_mass(fit, merge_chains = FALSE)
  expect_equal(split$chain, rep(1L, nrow(split)))
})

test_that("count model escapes high-COI/low-kappa trapping on monomorphic multi-allele panels", {
  set.seed(2026)
  n_loci <- 25L
  n_alleles <- 18L
  freqs <- replicate(n_loci, {
    w <- c(0.35, 0.30, 0.15, rep(0.20 / (n_alleles - 3L), n_alleles - 3L))
    w / sum(w)
  }, simplify = FALSE)
  n_samp <- 10L
  coi_true <- c(rep(1L, 7L), 2L, 2L, 3L)
  sim <- moire::simulate_data(
    num_samples = n_samp,
    sample_cois = coi_true,
    epsilon_pos = 0.002,
    epsilon_neg = 0.05,
    allele_freqs = freqs,
    within_host_evenness = 2.0,
    read_depth = c(20, 1500),
    detection_floor = 0.01,
    detection_reads = 10
  )
  fit <- moire::run_mcmc(
    sim, sim$is_missing,
    burnin = 120, samples_per_chain = 120, thin = 2,
    num_chains = 2, num_cores = 1,
    within_chain_threads = 2L,
    verbose = FALSE, seed = 77L
  )
  # Every monomorphic sample (including shallow depth 20-80x) should agree
  # near COI = 1 across chains rather than trapping at high COI / tiny kappa.
  for (i in which(coi_true == 1L)) {
    chain_means <- vapply(fit$chains, function(ch) mean(ch$coi[[i]]), numeric(1))
    expect_lt(max(chain_means), 2.5)
    expect_lt(diff(range(chain_means)), 1.0)
  }
})
