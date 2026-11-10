# Moved from tests/testthat/test-clone-sharing.R (formerly under make test-slow): run
# with data-raw/slow_checks/run.R from the package root.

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

recovery_fit <- function(data, burnin = 300, ...) {
  moire::run_mcmc(data, burnin = burnin, samples_per_chain = 300,
                  verbose = FALSE, seed = 11L, ...)
}

frequency_error <- function(fit, truth) {
  est <- moire::calculate_med_allele_freqs(fit)
  mean(unlist(Map(function(e, t) abs(e / sum(e) - t), est, truth)))
}

test_that("shared clones are recovered, with COI and effective COI as without them", {
  # Three carriers also carry a second clone, which links the two clones'
  # carriers into one partition below.
  sim <- recovery_sim(21, founder_tilt = 1, second_clone_fraction = 0.2)
  on <- recovery_fit(sim, clone_sharing = TRUE)
  off <- recovery_fit(sim)

  pairs <- moire::summarize_shared_clones(on)$pairs
  clones_of <- function(i) {
    held <- c(sim$sample_clone[i], sim$sample_second_clone[i])
    held[!is.na(held)]
  }
  same <- mapply(function(a, b) any(clones_of(a) %in% clones_of(b)),
                 match(pairs$sample_1, sim$sample_ids),
                 match(pairs$sample_2, sim$sample_ids))
  truth <- co_carriage_partition(
    transform(pairs, post_co_carriage = as.numeric(same)), sim$sample_ids
  )
  estimate <- co_carriage_partition(pairs, sim$sample_ids)
  expect_gte(adjusted_rand(truth, estimate), 0.95)
  expect_gt(stats::quantile(pairs$post_co_carriage[same], 0.05), 0.9)

  # Posterior clones: the true clones, carriers and founders. Clones of two
  # carriers are sometimes never formed in a 300-sweep burn-in: over 40 fit
  # seeds (2026-10-13) 8 or 9 of the 10 are found (mean 0.85), so 8 of 10.
  clones <- moire::summarize_shared_clones(on)
  carriers <- split(clones$carriers$sample_id, clones$carriers$clone)
  true_carriers <- lapply(seq_len(ncol(sim$clone_founders)), function(k) {
    sim$sample_ids[sim$sample_clone %in% k | sim$sample_second_clone %in% k]
  })
  found <- vapply(true_carriers, function(truth) {
    hit <- which(vapply(carriers, setequal, logical(1), truth))
    if (length(hit)) hit[[1]] else NA_integer_
  }, integer(1))
  expect_gte(mean(!is.na(found)), 0.8)
  # Founders over every found clone and locus: the two carriers of a small
  # clone can share their other strain's allele at a locus by chance, which
  # leaves the founder there unidentified.
  founder_hits <- unlist(lapply(which(!is.na(found)), function(k) {
    founders <- clones$founders[clones$founders$clone == found[[k]], ]
    founders$founder == sim$clone_founders[, k]
  }))
  expect_gte(mean(founder_hits), 0.95)
  # A carrier of two clones is found with both.
  two <- which(!is.na(sim$sample_second_clone))
  found_with_both <- vapply(two, function(i) {
    k <- found[c(sim$sample_clone[i], sim$sample_second_clone[i])]
    all(!is.na(k)) && all(vapply(carriers[k], function(c) {
      sim$sample_ids[i] %in% c
    }, logical(1)))
  }, logical(1))
  expect_true(length(two) > 0 && all(found_with_both))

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

test_that("related groups are recovered, with their drift, and the clones as well as without them", {
  # 15 shared clones at a group drift of 0.36, where two clones of a group
  # share a founder about as often as ADR-0015's star families at phi =
  # 0.6 (F = phi^2): groups of 6, 3 and 3 clones and three clones alone.
  # Groups of two clones at this drift are near what 30 loci can tell from
  # chance, so recovery over data sets with them is measured by
  # data-raw/shared_clone_checks/family_recovery.R, not here. Related
  # groups' fresh fits take about three times the burn-in (ADR-0016,
  # ticket 04).
  sim <- recovery_sim(24, founder_tilt = 1, clone_families = TRUE,
                      family_joining_rate = 0.7, group_drift = 0.36)
  on <- recovery_fit(sim, burnin = 900, clone_sharing = TRUE, clone_families = TRUE)
  off <- recovery_fit(sim, clone_sharing = TRUE)

  n <- length(sim$sample_ids)
  alone <- seq_len(n) + 1000L
  true_clone <- ifelse(is.na(sim$sample_clone), alone, sim$sample_clone)
  true_family <- ifelse(is.na(sim$sample_clone), alone,
                        sim$clone_family[sim$sample_clone])
  summary_on <- moire::summarize_shared_clones(on)
  pairs_on <- summary_on$pairs
  pairs_off <- moire::summarize_shared_clones(off)$pairs
  co_family <- co_carriage_partition(
    transform(pairs_on, post_co_carriage = post_co_family), sim$sample_ids
  )
  expect_gte(adjusted_rand(true_family, co_family), 0.9)

  # The posterior families, read through their clones' carriers, are the
  # true families, as many as hold two or more clones, at most steps too.
  carried <- merge(summary_on$carriers, summary_on$clones[c("clone", "family")])
  posterior_family <- alone
  posterior_family[match(carried$sample_id, sim$sample_ids)] <- carried$family
  expect_gte(adjusted_rand(true_family, posterior_family), 0.9)
  true_families <- sum(tabulate(sim$clone_family) >= 2L)
  expect_identical(sum(summary_on$families$clones >= 2L), true_families)
  # Groups of two or more shared clones per step: steps$families also
  # counts groups that the fit's clones carried once join, which these data
  # do not have.
  chain <- on$chains[[1]]
  shared_groups <- vapply(seq_along(chain$clone_family), function(t) {
    carriers <- tabulate(unlist(lapply(chain$carried_clones, `[[`, t)),
                         length(chain$clone_family[[t]]))
    sum(tabulate(chain$clone_family[[t]][carriers >= 2L]) >= 2L)
  }, integer(1))
  expect_gte(mean(shared_groups == true_families), 0.85)

  drift <- on$chains[[1]]$group_drift
  interval <- stats::quantile(drift, c(0.05, 0.95))
  expect_gt(0.36, interval[[1]])
  expect_lt(0.36, interval[[2]])

  clone_ari <- function(pairs) {
    adjusted_rand(true_clone, co_carriage_partition(pairs, sim$sample_ids))
  }
  expect_gte(clone_ari(pairs_on), clone_ari(pairs_off) - 0.01)
})

test_that("allele frequencies count each shared clone once", {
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

test_that("the population split-merge keeps the posterior with shared clones", {
  # On weak data (three loci, twelve samples) the labels and tables move
  # under the other moves alone, so fits with the split-merge on and off
  # target the same posterior. Over eight seeds the paired differences sit
  # within a standard error of zero. A merge whose table proposal disagrees
  # with what the reverse split scores (merged counts doubled) moves the
  # share of steps at which samples 1 and 2 share a population by 8
  # standard errors, and the spread of the population sizes by 5. Clones
  # carried once are in families too, so linked groups are larger than
  # clone groups.
  set.seed(4)
  data <- moire::simulate_data(
    coi_rate = 1.5, num_samples = 12,
    locus_freq_alphas = replicate(3, rep(1, 5), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.05,
    clone_sharing_fraction = 0.6, clone_concentration = 2
  )
  summarise <- function(split_merge_interval, seed) {
    fit <- moire::run_mcmc(
      data, clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 1,
      num_populations = 2, population_concentration = 1,
      split_merge_interval = split_merge_interval,
      burnin = 200, samples_per_chain = 20000, verbose = FALSE, seed = seed
    )
    chain <- fit$chains[[1]]
    labels <- moire:::label_matrix(chain)
    in_first <- rowSums(labels == 1)
    c(together = mean(labels[, 1] == labels[, 2]),
      spread = mean((in_first - 6)^2),
      split_accept = chain$acceptance_rates[[1]]$split_accept)
  }
  seeds <- 1:8
  on <- sapply(seeds, function(s) summarise(1L, s))
  off <- sapply(seeds, function(s) summarise(0L, s))
  expect_true(all(on["split_accept", ] > 0))
  for (stat in c("together", "spread")) {
    diff <- on[stat, ] - off[stat, ]
    expect_lt(abs(mean(diff)) / (sd(diff) / sqrt(length(seeds))), 4)
  }
})

test_that("a population splits off clone groups from a one-population start", {
  # Two populations, each with shared clones in families, and every sample
  # started in one. A split has to move whole clone groups and is the only
  # way to occupy the second population. Its tables once counted a clone's
  # strain in every carrier; at this seed one chain then never split.
  set.seed(33)
  freqs <- moire::simulate_f_model_freqs(
    num_loci = 20, num_alleles = 6, drift = 0.1, num_populations = 2
  )
  population <- function(f, prefix) {
    moire::simulate_data(
      coi_rate = 1.5, num_samples = 60, allele_freqs = f,
      epsilon_pos = 0.005, epsilon_neg = 0.1, clone_sharing_fraction = 0.6,
      clone_concentration = 4, clone_families = TRUE,
      sample_ids = paste0(prefix, 1:60)
    )
  }
  sim <- moire::combine_simulated_data(population(freqs[[1]], "A"),
                                       population(freqs[[2]], "B"))
  fit <- moire::run_mcmc(
    sim, clone_sharing = TRUE, clone_families = TRUE, num_populations = 2,
    initial_population_labels = rep(1L, 120),
    num_chains = 2, num_cores = 2, burnin = 2000, samples_per_chain = 300,
    verbose = FALSE, seed = 3L
  )
  for (chain in fit$chains) {
    labels <- moire:::label_matrix(chain)
    modal <- apply(labels, 2, function(x) as.integer(names(which.max(table(x)))))
    expect_length(unique(modal), 2)
    purity <- mean(sapply(unique(modal), function(k) {
      counts <- table(sim$group[modal == k])
      max(counts) / sum(counts)
    }))
    expect_gt(purity, 0.95)
  }
})
