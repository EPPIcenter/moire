# The read-count observation model (slice 10): dropout as a consequence of
# how uneven a host is, rather than a free per-sample rate.

cnt_sim <- function(seed = 1L, n = 60L, loci = 40L, alleles = 8L,
                    kappa = 1, floor = 0.01, read_depth = c(500, 3000),
                    ...) {
  set.seed(seed)
  moire::simulate_data(
    mean_coi = 2.5, num_samples = n,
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
    mean_coi = 2, num_samples = 10,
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

test_that("within-host evenness is recovered", {
  skip_on_cran()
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
  skip_on_cran()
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
  skip_on_cran()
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
