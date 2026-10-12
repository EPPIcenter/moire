# Clone sharing (ADR-0014) through run_mcmc() and summarize_shared_clones().

clone_chain <- function(carried) {
  list(coi = lapply(carried, function(steps) rep(2L, length(steps))),
       carried_clones = carried)
}

test_that("co-carriage is the share of steps at which two samples carry one clone", {
  # Ids are per step: at step 2, sample 1 carries clone 1 and samples 2 and
  # 3 clone 2.
  first <- clone_chain(list(
    list(1L, 1L, integer(0), 2L),
    list(1L, 2L, 1L, c(1L, 2L)),
    list(integer(0), 2L, 1L, 3L)
  ))
  second <- clone_chain(list(list(1L, 1L), list(1L, 1L), list(1L, 1L)))
  fit <- fake_fit(list(first, second), clone_sharing = TRUE)

  pairs <- moire::summarize_shared_clones(fit)$pairs
  expect_identical(pairs$sample_1, c("S1", "S1", "S2"))
  expect_identical(pairs$sample_2, c("S2", "S3", "S3"))
  expect_equal(pairs$post_co_carriage, c(4 / 6, 2 / 6, 4 / 6))

  by_chain <- moire::summarize_shared_clones(fit, merge_chains = FALSE)$pairs
  expect_equal(by_chain$post_co_carriage, c(0.5, 0, 0.5, 1, 1, 1))
  expect_identical(by_chain$chain, rep(1:2, each = 3))
})

test_that("summarize_shared_clones() refuses a fit without clone sharing", {
  fit <- fake_fit(list(clone_chain(list(list(1L), list(1L)))))
  expect_error(moire::summarize_shared_clones(fit), "`clone_sharing = TRUE`")
})

clone_sim <- function(num_samples = 30, seed = 4) {
  set.seed(seed)
  moire::simulate_data(
    coi_rate = 1.5, num_samples = num_samples,
    locus_freq_alphas = replicate(8, rep(1, 5), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.05,
    clone_sharing_fraction = 0.6, clone_concentration = 2
  )
}

test_that("a clone-sharing fit records its clones, and its seed reproduces it", {
  data <- clone_sim()
  run <- function() {
    moire::run_mcmc(data, clone_sharing = TRUE, max_shared_clones = 2,
                    burnin = 20, samples_per_chain = 10, verbose = FALSE,
                    seed = 3L)
  }
  fit <- run()
  expect_true(fit$model$clone_sharing)
  expect_identical(fit$sampler_args$max_shared_clones, 2L)
  chain <- fit$chains[[1]]
  expect_length(chain$clone_fill_rate, 10)
  expect_length(chain$clone_concentration, 10)
  expect_length(chain$founder_mismatch_rate, 10)
  expect_length(chain$clone_founders, 10)
  expect_length(chain$carried_clones, 30)
  for (t in 1:10) {
    founders <- chain$clone_founders[[t]]
    expect_identical(nrow(founders), 8L)
    ids <- unlist(lapply(chain$carried_clones, `[[`, t))
    # Ids index the step's founders, and every clone has a carrier.
    expect_setequal(unique(ids), seq_len(ncol(founders)))
    for (i in 1:30) {
      expect_lte(length(chain$carried_clones[[i]][[t]]),
                 min(chain$coi[[i]][t], 2L))
    }
  }

  again <- run()
  again$runtime <- fit$runtime
  again$chains[[1]]$total_runtime <- fit$chains[[1]]$total_runtime
  expect_identical(again$chains, fit$chains)
})

test_that("clone sharing runs with read counts, and the count summaries still work", {
  set.seed(4)
  data <- moire::simulate_data(
    coi_rate = 1.5, num_samples = 30,
    locus_freq_alphas = replicate(8, rep(1, 5), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.05, within_host_evenness = 2,
    clone_sharing_fraction = 0.6, clone_concentration = 2
  )
  expect_false(is.null(data$read_counts))
  fit <- moire::run_mcmc(data, clone_sharing = TRUE, max_shared_clones = 2,
                         burnin = 20, samples_per_chain = 10, verbose = FALSE,
                         seed = 3L)
  expect_true(fit$model$clone_sharing)
  expect_identical(fit$model$observation, "counts")
  chain <- fit$chains[[1]]
  # Evenness stays a property of each sample, drawn next to its clones.
  expect_length(chain$within_host_evenness, 30)
  expect_length(chain$carried_clones, 30)
  expect_length(chain$clone_founders, 10)

  rec <- moire::summarize_recovered_mass(fit)
  expect_identical(rec$sample_id, data$sample_ids)
  expect_true(all(rec$post_recovered_mass_lower >= 0 &
                    rec$post_recovered_mass_upper <= 1))
  expect_true(all(rec$post_detected_richness_lower >= 1))
  expect_identical(nrow(moire::summarize_shared_clones(fit)$pairs),
                   as.integer(choose(30, 2)))
  expect_no_error(moire::summarize_fit(fit))
})

# Adjusted Rand index of two partitions given as label vectors.
adjusted_rand <- function(a, b) {
  tab <- table(a, b)
  pairs <- function(x) sum(choose(x, 2))
  expected <- pairs(rowSums(tab)) * pairs(colSums(tab)) / choose(length(a), 2)
  maximum <- (pairs(rowSums(tab)) + pairs(colSums(tab))) / 2
  (pairs(tab) - expected) / (maximum - expected)
}

# Samples joined when their co-carriage is above one half, as a label per
# sample.
co_carriage_partition <- function(pairs, ids) {
  label <- seq_along(ids)
  root <- function(x) {
    while (label[x] != x) x <- label[x]
    x
  }
  linked <- pairs[pairs$post_co_carriage > 0.5, ]
  for (k in seq_len(nrow(linked))) {
    a <- root(match(linked$sample_1[k], ids))
    b <- root(match(linked$sample_2[k], ids))
    label[max(a, b)] <- min(a, b)
  }
  vapply(seq_along(ids), root, integer(1))
}

# Zambezi-like: low COI, 60% of samples carrying a shared clone, about ten
# clones among 120 samples. `founder_tilt = -1` puts the founders on rare
# alleles, where counting a clone once per carrier overstates them most.
recovery_sim <- function(seed, founder_tilt, ...) {
  set.seed(seed)
  moire::simulate_data(
    coi_rate = 1.5, num_samples = 120,
    locus_freq_alphas = replicate(30, rep(1, 8), simplify = FALSE),
    epsilon_pos = 0.005, epsilon_neg = 0.1,
    clone_sharing_fraction = 0.6, clone_concentration = 8,
    founder_tilt = founder_tilt, ...
  )
}

recovery_fit <- function(data, ...) {
  moire::run_mcmc(data, burnin = 300, samples_per_chain = 300,
                  verbose = FALSE, seed = 11L, ...)
}

frequency_error <- function(fit, truth) {
  est <- moire::calculate_med_allele_freqs(fit)
  mean(unlist(Map(function(e, t) abs(e / sum(e) - t), est, truth)))
}

test_that("shared clones are recovered, with COI and effective COI as without them", {
  skip_unless_slow()
  sim <- recovery_sim(21, founder_tilt = 1)
  on <- recovery_fit(sim, clone_sharing = TRUE)
  off <- recovery_fit(sim)

  pairs <- moire::summarize_shared_clones(on)$pairs
  truth <- ifelse(is.na(sim$sample_clone), seq_along(sim$sample_clone) + 1000L,
                  sim$sample_clone)
  estimate <- co_carriage_partition(pairs, sim$sample_ids)
  expect_gte(adjusted_rand(truth, estimate), 0.95)
  same <- truth[match(pairs$sample_1, sim$sample_ids)] ==
    truth[match(pairs$sample_2, sim$sample_ids)]
  expect_gt(stats::quantile(pairs$post_co_carriage[same], 0.05), 0.9)

  coi_error <- function(fit) {
    mean(abs(moire::summarize_coi(fit)$post_coi_mean - sim$sample_cois))
  }
  true_e <- 1 + (sim$sample_cois - 1) * (1 - sim$sample_relatedness)
  ecoi_error <- function(fit) {
    mean(abs(moire::summarize_effective_coi(fit)$post_effective_coi_mean - true_e))
  }
  expect_lt(coi_error(on), coi_error(off) + 0.05)
  expect_lt(ecoi_error(on), ecoi_error(off) + 0.05)
})

test_that("the founder mismatch rate is recovered from recombinant carriers", {
  skip_unless_slow()
  # Carriers lose their founder at 15% of loci, three times the prior
  # mean, so the data have to move eta.
  sim <- recovery_sim(23, founder_tilt = 1, founder_mismatch_rate = 0.15)
  fit <- recovery_fit(sim, clone_sharing = TRUE)
  eta <- fit$chains[[1]]$founder_mismatch_rate
  interval <- stats::quantile(eta, c(0.025, 0.975))

  # The losses this simulation happened to draw: the eta that best
  # explains the carriers' true genotypes (strain counts), with a
  # founder either taking one of the lineages or absent. Here it is 0.135.
  carriers <- which(!is.na(sim$sample_clone))
  terms <- do.call(rbind, lapply(seq_along(sim$loci), function(l) {
    p <- sim$allele_freqs[[l]]
    t(vapply(carriers, function(i) {
      g <- as.vector(sim$true_genotypes[[l]][[i]])
      f <- sim$clone_founders[l, sim$sample_clone[i]]
      rest <- g
      rest[f] <- rest[f] - 1
      present <- if (g[f] > 0) stats::dmultinom(rest, sum(rest), p) else 0
      c(present, stats::dmultinom(g, sum(g), p))
    }, numeric(2)))
  }))
  realized <- stats::optimize(function(e) {
    sum(log((1 - e) * terms[, 1] + e * terms[, 2]))
  }, c(1e-4, 0.9), maximum = TRUE)$maximum
  expect_gt(realized, interval[[1]])
  expect_lt(realized, interval[[2]])
  expect_lt(abs(stats::median(eta) - 0.15), 0.05)

  pairs <- moire::summarize_shared_clones(fit)$pairs
  truth <- ifelse(is.na(sim$sample_clone), seq_along(sim$sample_clone) + 1000L,
                  sim$sample_clone)
  estimate <- co_carriage_partition(pairs, sim$sample_ids)
  expect_gte(adjusted_rand(truth, estimate), 0.95)
})

test_that("shared clones are recovered from read counts", {
  skip_unless_slow()
  sim <- recovery_sim(23, founder_tilt = 1, within_host_evenness = 2)
  fit <- recovery_fit(sim, clone_sharing = TRUE)
  expect_identical(fit$model$observation, "counts")

  pairs <- moire::summarize_shared_clones(fit)$pairs
  truth <- ifelse(is.na(sim$sample_clone), seq_along(sim$sample_clone) + 1000L,
                  sim$sample_clone)
  estimate <- co_carriage_partition(pairs, sim$sample_ids)
  expect_gte(adjusted_rand(truth, estimate), 0.95)
  same <- truth[match(pairs$sample_1, sim$sample_ids)] ==
    truth[match(pairs$sample_2, sim$sample_ids)]
  expect_gt(stats::quantile(pairs$post_co_carriage[same], 0.05), 0.9)
  expect_lt(stats::quantile(pairs$post_co_carriage[!same], 0.95), 0.1)
})

test_that("allele frequencies count each shared clone once", {
  skip_unless_slow()
  sim <- recovery_sim(22, founder_tilt = -1)
  # One sample per true clone: what removing the clone sharing by hand
  # would give.
  keep <- is.na(sim$sample_clone) | !duplicated(sim$sample_clone)
  deduped <- sim
  deduped$data <- lapply(sim$data, function(locus) locus[keep])
  deduped$sample_ids <- sim$sample_ids[keep]
  deduped$is_missing <- sim$is_missing[, keep, drop = FALSE]

  on <- frequency_error(recovery_fit(sim, clone_sharing = TRUE), sim$allele_freqs)
  off <- frequency_error(recovery_fit(sim), sim$allele_freqs)
  one_per_clone <- frequency_error(recovery_fit(deduped), sim$allele_freqs)
  expect_lt(on, off)
  expect_lte(on, one_per_clone)
})

test_that("without data the clone moves sample their prior", {
  # One slot per sample, so no sample can hold a clone twice and the
  # restricted prior is the plain one: rho ~ Beta(2, 3) (mean 0.4, a slot
  # filled with that chance), gamma ~ Gamma(4, rate 2) (mean 2, sd 1),
  # eta ~ Beta(2, 6) (mean 0.25, sd sqrt(12 / 576) = 0.144).
  data <- clone_sim(num_samples = 8)
  missing <- matrix(TRUE, nrow = length(data$loci), ncol = 8)
  fit <- moire::run_mcmc(
    data, is_missing = missing, clone_sharing = TRUE, max_shared_clones = 1,
    clone_fill_alpha = 2, clone_fill_beta = 3,
    clone_concentration_shape = 4, clone_concentration_rate = 2,
    founder_mismatch_alpha = 2, founder_mismatch_beta = 6,
    burnin = 100, samples_per_chain = 20000, verbose = FALSE, seed = 2L
  )
  chain <- fit$chains[[1]]
  expect_equal(mean(chain$clone_fill_rate), 0.4, tolerance = 0.05)
  expect_equal(sd(chain$clone_fill_rate), 0.2, tolerance = 0.05)
  expect_equal(mean(chain$clone_concentration), 2, tolerance = 0.05)
  expect_equal(sd(chain$clone_concentration), 1, tolerance = 0.05)
  # A Metropolis step, so its draws are correlated: 0.05 relative still
  # leaves several standard errors at 20000 steps.
  expect_equal(mean(chain$founder_mismatch_rate), 0.25, tolerance = 0.05)
  expect_equal(sd(chain$founder_mismatch_rate), sqrt(12 / 576), tolerance = 0.05)
  carrying <- mean(unlist(lapply(chain$carried_clones, lengths)))
  expect_equal(carrying, 0.4, tolerance = 0.05)
  # Given N filled slots and gamma, the Chinese restaurant process seats
  # them at sum_i gamma / (gamma + i), i = 0..N - 1, clones on average.
  expected_clones <- vapply(seq_along(chain$clone_founders), function(t) {
    filled <- sum(vapply(chain$carried_clones, function(s) length(s[[t]]), 0L))
    gamma <- chain$clone_concentration[t]
    if (filled == 0) 0 else sum(gamma / (gamma + 0:(filled - 1)))
  }, numeric(1))
  clones <- vapply(chain$clone_founders, ncol, integer(1))
  expect_equal(mean(clones), mean(expected_clones), tolerance = 0.05)
})
