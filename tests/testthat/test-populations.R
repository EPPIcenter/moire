# Two populations whose allele frequencies favour disjoint allele pairs at
# every locus. `hi` is the frequency of each favoured allele.
two_population_data <- function(hi = 0.45, n_loci = 8, n_per_pop = 20,
                                mean_coi = 1.5, seed = 11) {
  set.seed(seed)
  lo <- (1 - 2 * hi) / 2
  make_freqs <- function(v) {
    af <- lapply(seq_len(n_loci), function(l) {
      names(v) <- paste0("L", l, "_", 1:4)
      v
    })
    names(af) <- paste0("L", seq_len(n_loci))
    af
  }
  sim_pop <- function(af, prefix) {
    moire::simulate_data(
      coi_rate = mean_coi, num_samples = n_per_pop,
      epsilon_pos = 0.01, epsilon_neg = 0.05,
      allele_freqs = af, missingness = 0,
      sample_ids = paste0(prefix, seq_len(n_per_pop))
    )
  }
  a <- sim_pop(make_freqs(c(hi, hi, lo, lo)), "A")
  b <- sim_pop(make_freqs(c(lo, lo, hi, hi)), "B")
  combined <- moire::combine_simulated_data(a, b)
  list(
    data = combined,
    truth = combined$group,
    allele_freqs = list(a$allele_freqs, b$allele_freqs)
  )
}

run_pops <- function(data, ...) {
  args <- list(
    data = data, is_missing = data$is_missing, verbose = FALSE,
    burnin = 200, samples_per_chain = 100, max_coi = 6, seed = 99L
  )
  dots <- list(...)
  args[names(dots)] <- dots
  do.call(moire::run_mcmc, args)
}

modal_labels <- function(chain) {
  labels <- do.call(rbind, chain$population_labels)
  apply(labels, 1, function(x) as.integer(names(which.max(table(x)))))
}

test_that("a single population reports degenerate population fields", {
  sim <- two_population_data(n_loci = 3, n_per_pop = 3)
  res <- run_pops(sim$data, burnin = 5, samples_per_chain = 5)
  chain <- res$chains[[1]]

  expect_length(chain$allele_freqs, 1)
  expect_length(chain$allele_freqs[[1]], 3)
  expect_true(all(unlist(chain$population_labels) == 1L))
  expect_true(all(unlist(chain$population_weights) == 1))
  expect_true(all(unlist(chain$population_membership) == 1))
  expect_length(chain$population_weights, 5)
})

test_that("two well-separated populations are recovered", {
  sim <- two_population_data()
  res <- run_pops(sim$data, num_populations = 2)
  chain <- res$chains[[1]]

  modal <- modal_labels(chain)
  agreement <- mean(modal == sim$truth)
  expect_equal(max(agreement, 1 - agreement), 1)

  weights <- colMeans(do.call(rbind, chain$population_weights))
  expect_equal(weights, c(0.5, 0.5), tolerance = 0.1)

  membership <- t(sapply(chain$population_membership, function(steps) {
    Reduce(`+`, steps) / length(steps)
  }))
  expect_equal(dim(membership), c(40, 2))
  expect_equal(rowSums(membership), rep(1, 40), tolerance = 1e-5)

  # Each recovered table should sit near the truth for the population it
  # captured, up to relabelling.
  k_a <- modal[1]
  k_b <- 3 - k_a
  mean_freqs <- function(k, l) {
    Reduce(`+`, chain$allele_freqs[[k]][[l]]) / length(chain$allele_freqs[[k]][[l]])
  }
  err <- function(k, truth) {
    mean(sapply(seq_along(truth), function(l) mean(abs(mean_freqs(k, l) - truth[[l]]))))
  }
  expect_lt(err(k_a, sim$allele_freqs[[1]]), 0.1)
  expect_lt(err(k_b, sim$allele_freqs[[2]]), 0.1)
})

test_that("a supplied starting partition is used", {
  sim <- two_population_data()
  # No burn-in and a single recorded sweep: on well-separated data the Gibbs
  # step keeps the labels where the partition put them, so the recorded
  # labels match the supplied ones rather than a relabelling of them. From
  # the sweep's freshly initialised error rates and latent genotypes one
  # sample flips in about 5% of seeds; a random start would agree on about
  # half.
  from_truth <- run_pops(sim$data, num_populations = 2, burnin = 0,
                         samples_per_chain = 1, initial_population_labels = sim$truth)
  labels <- unlist(from_truth$chains[[1]]$population_labels)
  expect_gte(mean(labels == sim$truth), 0.95)
})

test_that("weak structure needs enough samples per population to be resolved", {
  # F_ST near 0.05. Each extra allele-frequency table costs an Occam factor
  # at every locus; the likelihood gain has to pay for it, and it scales with
  # samples per population rather than with loci.
  sim <- two_population_data(hi = 0.35, n_loci = 20, n_per_pop = 60)
  res <- run_pops(sim$data, num_populations = 2, burnin = 300, samples_per_chain = 100)
  modal <- modal_labels(res$chains[[1]])
  agreement <- mean(modal == sim$truth)
  expect_gt(max(agreement, 1 - agreement), 0.9)
})

test_that("the F-model reports drift per population", {
  sim <- two_population_data(n_loci = 4, n_per_pop = 5)
  res <- run_pops(sim$data, num_populations = 2, burnin = 10, samples_per_chain = 7)
  chain <- res$chains[[1]]

  expect_length(chain$population_drift, 2)
  expect_length(chain$population_drift[[1]], 7)
  drift <- unlist(chain$population_drift)
  expect_true(all(drift > 0 & drift < 1))

  expect_length(chain$acceptance_rates[[1]]$drift_accept, 2)
  expect_length(chain$sampling_variances[[1]]$drift_var, 2)

  single <- run_pops(sim$data, burnin = 5, samples_per_chain = 5)
  expect_length(single$chains[[1]]$population_drift, 0)
})

test_that("an empty population is redrawn from the drift prior", {
  sim <- two_population_data(n_loci = 10, n_per_pop = 10)
  # Start everyone in population 1 and make population 2 nearly impossible
  # to enter through its mixing weight, so it stays empty once the weights
  # have been updated from their starting value. The split-merge move
  # proposes weights jointly with a whole group and would (correctly) split
  # the two true populations apart, so it is off here.
  res <- run_pops(sim$data, num_populations = 2, burnin = 50, samples_per_chain = 200,
                  population_concentration = c(1, 1e-10), hierarchical_drift = FALSE,
                  initial_population_labels = rep(1L, 20), split_merge_interval = 0)
  chain <- res$chains[[1]]
  expect_true(all(unlist(chain$population_labels) == 1L))

  # With no members its drift is an independent Beta(1, 9) draw every sweep,
  # so the mean over 200 sweeps sits near the prior mean of 0.1 and the draws
  # are not stuck at either end of (0, 1).
  drift <- chain$population_drift[[2]]
  expect_equal(mean(drift), 0.1, tolerance = 0.3)
  expect_gt(sd(drift), 0.03)

  # Its tables are draws from Dirichlet(theta p_anc), whose mean is the
  # ancestral table whatever the drift. Individual draws can sit at the
  # boundary when the drift draw is large; the mean should not.
  tables <- do.call(rbind, chain$allele_freqs[[2]][[1]])
  anc <- do.call(rbind, chain$ancestral_freqs[[1]])
  expect_true(all(abs(colMeans(tables) - colMeans(anc)) < 0.1))
  expect_gt(mean(tables > 1e-3), 0.5)
})

test_that("an empty population's tables stay finite at drift near its bound", {
  sim <- two_population_data(n_loci = 6, n_per_pop = 10)
  # A drift prior piled against max_population_drift (0.99) puts theta near 0.01, so
  # the spare population's tables are drawn from Dirichlet concentrations
  # near 0.003, where all the Gamma draws at a locus can sum to a subnormal.
  res <- run_pops(sim$data, num_populations = 3, burnin = 30, samples_per_chain = 30,
                  drift_alpha = 20, drift_beta = 1, hierarchical_drift = FALSE)
  chain <- res$chains[[1]]
  expect_gt(max(unlist(chain$population_drift)), 0.98)
  expect_true(all(is.finite(unlist(chain$allele_freqs))))
  expect_true(all(is.finite(c(chain$prior_burnin, chain$prior_sample))))
})

test_that("the ancestral table is sampled and returned", {
  sim <- two_population_data(n_loci = 4, n_per_pop = 5)
  res <- run_pops(sim$data, num_populations = 2, burnin = 10, samples_per_chain = 7)
  chain <- res$chains[[1]]
  expect_length(chain$ancestral_freqs, 4)
  expect_length(chain$ancestral_freqs[[1]], 7)
  expect_length(chain$ancestral_freqs[[1]][[1]], 4)
  expect_equal(sum(chain$ancestral_freqs[[1]][[1]]), 1, tolerance = 1e-5)
  expect_length(chain$acceptance_rates[[1]]$ancestral_freq_accept, 4)

  fixed <- run_pops(sim$data, num_populations = 2, burnin = 10, samples_per_chain = 7,
                    sample_ancestral = FALSE)
  expect_length(fixed$chains[[1]]$ancestral_freqs, 0)

  single <- run_pops(sim$data, burnin = 5, samples_per_chain = 5)
  expect_length(single$chains[[1]]$ancestral_freqs, 0)
})

test_that("the hierarchical drift prior is sampled and returned", {
  sim <- two_population_data(n_loci = 4, n_per_pop = 5)
  res <- run_pops(sim$data, num_populations = 2, burnin = 10, samples_per_chain = 7,
                  hierarchical_drift = TRUE)
  chain <- res$chains[[1]]
  expect_length(chain$population_drift_mean, 7)
  expect_length(chain$population_drift_concentration, 7)
  expect_true(all(chain$population_drift_mean > 0 & chain$population_drift_mean < 1))
  expect_true(all(chain$population_drift_concentration > 0))
  expect_length(chain$acceptance_rates[[1]]$drift_hyper_accept, 2)

  fixed <- run_pops(sim$data, num_populations = 2, burnin = 10, samples_per_chain = 7,
                    hierarchical_drift = FALSE)
  expect_length(fixed$chains[[1]]$population_drift_mean, 0)
  expect_length(fixed$chains[[1]]$population_drift_concentration, 0)
})

test_that("the drift prior's concentration targets its hyperprior without data", {
  # With every observation missing the drifts carry no information, so the
  # concentration's marginal is its Gamma(2, scale 10) hyperprior: mean 20,
  # sd 14.1. (The mean's marginal is not checked this way: with no data the
  # drifts and tables fall into a funnel at small drift that a finite chain
  # under-explores; its move is checked against its exact conditional in
  # the design notes.)
  sim <- two_population_data(n_loci = 2, n_per_pop = 4)
  missing <- matrix(TRUE, nrow = 2, ncol = 8)
  res <- run_pops(sim$data, is_missing = missing, num_populations = 2, burnin = 200,
                  samples_per_chain = 20000, hierarchical_drift = TRUE, split_merge_interval = 0)
  kappa <- res$chains[[1]]$population_drift_concentration
  expect_equal(mean(kappa), 20, tolerance = 0.1)
  expect_equal(sd(kappa), sqrt(2) * 10, tolerance = 0.1)
})

test_that("max_population_drift caps every population's drift", {
  # Strongly separated populations want a drift near 0.5; the cap holds it,
  # whether the prior is fixed or learned and whether the population is
  # occupied or drawn from the prior.
  sim <- two_population_data(hi = 0.49, n_loci = 6, n_per_pop = 10)
  for (hierarchical in c(FALSE, TRUE)) {
    res <- run_pops(sim$data, num_populations = 3, burnin = 50, samples_per_chain = 50,
                    hierarchical_drift = hierarchical, max_population_drift = 0.05)
    drift <- unlist(res$chains[[1]]$population_drift)
    expect_lte(max(drift), 0.05)
    expect_gt(max(drift), 0.03)
  }
  expect_error(run_pops(sim$data, num_populations = 2, max_population_drift = 1),
               "`max_population_drift` must be a single number in")
})

test_that("the learned drift prior under max_population_drift targets its hyperprior without data", {
  # With the support truncated to [1e-6, 0.25] the mean's marginal stays
  # Uniform only if its update carries the truncated normaliser; left out,
  # the mean falls to about 0.16 (data-raw/shared_clone_checks/drift_cap_prior.R).
  sim <- two_population_data(n_loci = 2, n_per_pop = 4)
  missing <- matrix(TRUE, nrow = 2, ncol = 8)
  res <- run_pops(sim$data, is_missing = missing, num_populations = 2, burnin = 500,
                  samples_per_chain = 40000, hierarchical_drift = TRUE,
                  split_merge_interval = 0, max_population_drift = 0.25)
  chain <- res$chains[[1]]
  expect_equal(mean(chain$population_drift_mean), 0.5, tolerance = 0.2)
  expect_equal(mean(chain$population_drift_concentration), 20, tolerance = 0.1)
  # The drift's marginal mean under this prior, by direct simulation: 0.184.
  expect_equal(mean(unlist(chain$population_drift)), 0.184, tolerance = 0.15)
})

test_that("the hierarchical prior learns a shared drift", {
  # Four populations drifted equally (F = 0.3) from one ancestor, 8 loci.
  # The learned prior mean should land near 0.3 and each population's
  # drift near it.
  set.seed(11)
  anc <- c(0.4, 0.3, 0.2, 0.1)
  n_loci <- 8
  pops <- lapply(1:4, function(k) {
    af <- lapply(seq_len(n_loci), function(l) {
      g <- rgamma(4, (1 - 0.3) / 0.3 * anc)
      v <- g / sum(g)
      names(v) <- paste0("L", l, "_", 1:4)
      v
    })
    names(af) <- paste0("L", seq_len(n_loci))
    moire::simulate_data(coi_rate = 1.5, num_samples = 25, epsilon_pos = 0.01,
                         epsilon_neg = 0.05, allele_freqs = af, missingness = 0,
                         sample_ids = paste0(LETTERS[k], 1:25))
  })
  data <- do.call(moire::combine_simulated_data, pops)
  truth <- data$group

  res <- run_pops(data, num_populations = 6, burnin = 400, samples_per_chain = 300,
                  hierarchical_drift = TRUE)
  chain <- res$chains[[1]]
  modal <- modal_labels(chain)
  expect_length(unique(modal), 4)
  ks <- sapply(split(modal, truth), function(m) as.integer(names(which.max(table(m)))))
  expect_length(unique(ks), 4)
  drift <- sapply(chain$population_drift, mean)[ks]
  expect_true(all(abs(drift - 0.3) < 0.15))
  expect_equal(mean(chain$population_drift_mean), 0.3, tolerance = 0.5)
})

test_that("drift is shared out between unequal populations", {
  # 40 vs 10 samples. With the ancestral table fixed at the pooled
  # frequencies the large population sits on it (F near 0) and the small
  # one carries all the drift; sampled, the ancestor moves to the midpoint
  # and both populations drift about equally, on the F_ST scale (0.21).
  set.seed(11)
  make_freqs <- function(v) {
    af <- lapply(1:20, function(l) { names(v) <- paste0("L", l, "_", 1:4); v })
    names(af) <- paste0("L", 1:20)
    af
  }
  sim_pop <- function(af, prefix, n) {
    moire::simulate_data(coi_rate = 1.5, num_samples = n, epsilon_pos = 0.01,
                         epsilon_neg = 0.05, allele_freqs = af, missingness = 0,
                         sample_ids = paste0(prefix, seq_len(n)))
  }
  a <- sim_pop(make_freqs(c(0.45, 0.45, 0.05, 0.05)), "A", 40)
  b <- sim_pop(make_freqs(c(0.05, 0.05, 0.45, 0.45)), "B", 10)
  data <- moire::combine_simulated_data(a, b)
  truth <- data$group

  res <- run_pops(data, num_populations = 2, burnin = 300, samples_per_chain = 200)
  chain <- res$chains[[1]]
  modal <- modal_labels(chain)
  k_a <- as.integer(names(which.max(table(modal[truth == 1]))))
  k_b <- 3 - k_a
  expect_true(all(modal[truth == 1] == k_a))
  expect_true(all(modal[truth == 2] == k_b))
  drift <- sapply(chain$population_drift, mean)
  expect_equal(drift[k_a], 0.21, tolerance = 0.6)
  expect_equal(drift[k_b], 0.21, tolerance = 0.6)
  expect_lt(abs(drift[k_a] - drift[k_b]), 0.1)
  anc <- sapply(chain$ancestral_freqs, function(l) Reduce(`+`, l) / length(l))
  pooled <- sapply(seq_along(data$data), function(l) {
    m <- do.call(rbind, data$data[[l]])
    colSums(m) / sum(m)
  })
  # The ancestor is estimated at the midpoint, not at the pooled table,
  # which at 40 vs 10 sits at about (0.37, 0.37, 0.13, 0.13).
  expect_lt(mean(abs(anc - 0.25)), 0.06)
  expect_lt(mean(abs(anc - 0.25)), mean(abs(pooled - 0.25)) / 2)
})

test_that("surplus populations empty on well-separated data", {
  # Overfitted mixture: with the sparse default concentration, a surplus
  # population is not worth its Occam cost and stays empty. Checked at 8
  # and 30 loci because the two failure modes differ: few loci make a
  # spurious split cheap, many loci make it hard to undo. At 30 loci this
  # seed strands one sample alone in its own population part-way through
  # burn-in; the merge move must absorb it, which it could not while the
  # table proposal carried an additive one (design doc, "Trapped
  # singletons").
  for (n_loci in c(8, 30)) {
    sim <- two_population_data(n_loci = n_loci)
    res <- run_pops(sim$data, num_populations = 3, burnin = 300, samples_per_chain = 100)
    chain <- res$chains[[1]]
    modal <- modal_labels(chain)
    expect_length(unique(modal), 2)
    for (k in unique(modal)) {
      expect_length(unique(sim$truth[modal == k]), 1)
    }
    labels <- do.call(rbind, chain$population_labels)
    occupied <- apply(labels, 2, function(z) length(unique(z)))
    expect_gt(mean(occupied == 2), 0.9)
  }
})

test_that("weak structure with surplus populations resolves to two", {
  sim <- two_population_data(hi = 0.35, n_loci = 30, n_per_pop = 50)
  res <- run_pops(sim$data, num_populations = 4, burnin = 400, samples_per_chain = 200)
  modal <- modal_labels(res$chains[[1]])
  expect_length(unique(modal), 2)
  agreement <- mean(sapply(unique(modal), function(k) {
    counts <- table(sim$truth[modal == k])
    max(counts) / sum(counts)
  }))
  expect_gt(agreement, 0.95)
})

test_that("split-merge moves are attempted, counted and switchable", {
  sim <- two_population_data(n_loci = 8, n_per_pop = 10)
  res <- run_pops(sim$data, num_populations = 3, burnin = 50, samples_per_chain = 50)
  acc <- res$chains[[1]]$acceptance_rates[[1]]
  expect_equal(acc$split_attempt + acc$split_blocked + acc$merge_attempt, 100)
  expect_lte(acc$split_accept, acc$split_attempt)
  expect_lte(acc$merge_accept, acc$merge_attempt)

  off <- run_pops(sim$data, num_populations = 3, burnin = 50, samples_per_chain = 50,
                  split_merge_interval = 0)
  acc_off <- off$chains[[1]]$acceptance_rates[[1]]
  expect_equal(acc_off$split_attempt + acc_off$split_blocked + acc_off$merge_attempt, 0)

  every5 <- run_pops(sim$data, num_populations = 3, burnin = 50, samples_per_chain = 50,
                     split_merge_interval = 5)
  acc5 <- every5$chains[[1]]$acceptance_rates[[1]]
  expect_equal(acc5$split_attempt + acc5$split_blocked + acc5$merge_attempt, 20)

  single <- run_pops(sim$data, burnin = 5, samples_per_chain = 5)
  expect_equal(single$chains[[1]]$acceptance_rates[[1]]$split_attempt, 0)
})

test_that("the Metropolized label move targets the same distribution as Gibbs", {
  # No data: the labels follow the Dirichlet-multinomial prior alone, so the
  # number of occupied populations per step has the same distribution
  # whether every sweep is a Gibbs pass or nine in ten are Metropolized
  # single-sample moves with k' drawn from the mixing weights.
  sim <- two_population_data(n_loci = 4, n_per_pop = 8)
  sim$data$is_missing[] <- TRUE
  occupancy <- function(gibbs_interval) {
    res <- run_pops(sim$data, num_populations = 4, burnin = 500, samples_per_chain = 12000,
                    split_merge_interval = 0, population_concentration = 0.5,
                    label_gibbs_interval = gibbs_interval, seed = 4L)
    chain <- res$chains[[1]]
    labels <- moire:::label_matrix(chain)
    list(occupied = tabulate(apply(labels, 1, function(z) length(unique(z))), 4) / nrow(labels),
         acc = chain$acceptance_rates[[1]],
         membership = chain$population_membership)
  }
  gibbs <- occupancy(1L)
  mixed <- occupancy(10L)
  expect_lt(max(abs(gibbs$occupied - mixed$occupied)), 0.03)
  expect_equal(gibbs$acc$label_attempt, 0)
  expect_gt(mixed$acc$label_attempt, 0)
  expect_lte(mixed$acc$label_accept, mixed$acc$label_attempt)
  # With no data every proposal is accepted: the ratio is the likelihood
  # ratio, which is one.
  expect_equal(mixed$acc$label_accept, mixed$acc$label_attempt)
  # Membership is the sampled label on Metropolized sweeps: one-hot.
  one_hot <- sapply(mixed$membership[[1]], function(m) all(m %in% c(0, 1)))
  expect_gt(mean(one_hot), 0.8)
  expect_lt(max(abs(sapply(mixed$membership[[1]], sum) - 1)), 1e-5)
})

test_that("the label sweep is chosen from the two kernels' velocities", {
  # Well-separated populations: no label moves under either kernel, so the
  # cheaper Metropolized schedule wins once its cost has been measured.
  sim <- two_population_data(n_loci = 12, n_per_pop = 15)
  res <- run_pops(sim$data, num_populations = 8, burnin = 200, samples_per_chain = 20)
  schedule <- res$chains[[1]]$label_schedule[[1]]
  expect_equal(unname(schedule["gibbs_interval"]), 10)
  expect_true(all(is.finite(schedule[c("velocity_gibbs", "velocity_mixed")])))
  expect_gt(schedule["velocity_mixed"], schedule["velocity_gibbs"])
  expect_lt(schedule["switches_gibbs"], 0.5)
  expect_lt(schedule["cost_mh"], schedule["cost_gibbs"])
  # The choice is frozen after burn-in: sampling sweeps use both kernels.
  acc <- res$chains[[1]]$acceptance_rates[[1]]
  expect_gt(acc$label_attempt, 0)

  # A fixed interval reports itself and no velocities.
  fixed <- run_pops(sim$data, num_populations = 3, burnin = 20, samples_per_chain = 10,
                    label_gibbs_interval = 1)
  schedule <- fixed$chains[[1]]$label_schedule[[1]]
  expect_equal(unname(schedule["gibbs_interval"]), 1)
  expect_true(is.na(schedule["velocity_gibbs"]))
  expect_equal(fixed$chains[[1]]$acceptance_rates[[1]]$label_attempt, 0)

  # One population: nothing to choose.
  single <- run_pops(sim$data, burnin = 5, samples_per_chain = 5)
  expect_equal(unname(single$chains[[1]]$label_schedule[[1]]["gibbs_interval"]), 1)
})

test_that("the allele-frequency update targets its prior", {
  # No data at all: every observation is missing, so the tables are draws
  # from the flat Dirichlet prior and each frequency is marginally
  # Beta(1, A - 1). A wrong Jacobian in the logit random walk (as in
  # versions through 3.7.0) drives frequencies to the boundary instead.
  # Check both the default NUTS sampler and the opt-in SALT fallback.
  sim <- two_population_data(n_loci = 6, n_per_pop = 4)
  sim$data$is_missing[] <- TRUE
  for (fs in c("nuts", "salt")) {
    res <- run_pops(sim$data, burnin = 200, samples_per_chain = 400,
                    freq_sampler = fs)
    freqs <- unlist(res$chains[[1]]$allele_freqs[[1]])
    expect_equal(mean(freqs), 0.25, tolerance = 0.1, info = fs)
    expect_equal(mean(freqs < 0.01), 1 - 0.99^3, tolerance = 0.5, info = fs)
    expect_lt(mean(freqs < 1e-6), 0.005, label = paste(fs, "freqs < 1e-6"))
  }
})

test_that("a thinned fit relabels against a recorded allocation", {
  # The posterior is recorded every sweep and the draws every thin-th, so
  # the pivot has to be chosen among the recorded sweeps.
  sim <- two_population_data(n_loci = 3, n_per_pop = 4)
  res <- run_pops(sim$data, num_populations = 2, burnin = 10,
                  samples_per_chain = 9, thin = 3)
  chain <- res$chains[[1]]
  expect_equal(nrow(moire:::label_matrix(chain)), 3)
  recorded <- chain$posterior_sample[c(1, 4, 7)]
  expect_equal(moire:::map_allocation(res),
               moire:::label_matrix(chain)[which.max(recorded), ])
  expect_s3_class(moire::summarize_population_weights(res), "data.frame")
  expect_output(print(res), "3 retained draws per chain")
})

test_that("population summaries carry a population column", {
  sim <- two_population_data(n_loci = 3, n_per_pop = 4)
  res <- run_pops(sim$data, num_populations = 2, burnin = 10, samples_per_chain = 10)

  af <- moire::summarize_allele_freqs(res)
  expect_true("population" %in% names(af))
  expect_equal(sort(unique(af$population)), 1:2)
  expect_equal(nrow(af), 2 * 3 * 4)

  he <- moire::summarize_he(res)
  expect_equal(nrow(he), 2 * 3)
  expect_equal(sort(unique(he$population)), 1:2)

  med <- moire::calculate_med_allele_freqs(res)
  expect_length(med, 2)
  expect_named(med[[1]], sim$data$loci)

  single <- run_pops(sim$data, burnin = 10, samples_per_chain = 10)
  expect_false("population" %in% names(moire::summarize_allele_freqs(single)))
  expect_named(moire::calculate_med_allele_freqs(single), sim$data$loci)
})

test_that("the assignment solver matches brute force", {
  set.seed(3)
  for (n in 2:5) {
    perms <- as.matrix(expand.grid(rep(list(seq_len(n)), n)))
    perms <- perms[apply(perms, 1, function(p) length(unique(p)) == n), , drop = FALSE]
    for (rep in 1:5) {
      cost <- matrix(rnorm(n * n), n, n)
      best <- min(apply(perms, 1, function(p) sum(cost[cbind(seq_len(n), p)])))
      got <- moire:::hungarian(cost)
      expect_setequal(got, seq_len(n))
      expect_equal(sum(cost[cbind(seq_len(n), got)]), best)
    }
  }
})

# Apply a label permutation to every population-indexed store of a chain,
# the way label switching would.
permute_chain <- function(chain, perm) {
  inverse <- order(perm)
  chain$population_labels <- lapply(chain$population_labels, function(z) perm[z])
  chain$population_membership <- lapply(chain$population_membership, function(per_sample) {
    lapply(per_sample, function(m) m[inverse])
  })
  chain$population_weights <- lapply(chain$population_weights, function(w) w[inverse])
  chain$population_drift <- chain$population_drift[inverse]
  chain$allele_freqs <- chain$allele_freqs[inverse]
  if (is.list(chain$lam_coi)) {
    chain$lam_coi <- chain$lam_coi[inverse]
    chain$mean_coi <- chain$mean_coi[inverse]
  }
  chain
}

test_that("relabelling undoes a permutation of the labels", {
  # Two occupied populations and one empty at every step, so the aligning
  # permutation is unique. (With two empty populations their order is a tie
  # and their prior draws are exchangeable, so it would not be.)
  # population_coi so that the per-population COI means are relabelled too.
  sim <- two_population_data(n_loci = 8, n_per_pop = 6)
  res <- run_pops(sim$data, num_populations = 3, burnin = 50, samples_per_chain = 10,
                  num_chains = 2, population_coi = TRUE)
  for (chain in res$chains) {
    expect_true(all(apply(moire:::label_matrix(chain), 1, function(z) length(unique(z))) == 2))
  }
  perm <- c(3L, 1L, 2L)
  switched <- res
  switched$chains[[2]] <- permute_chain(res$chains[[2]], perm)
  # Within chain 2, swap labels on alternate steps too.
  steps <- seq(2, 10, by = 2)
  ch <- switched$chains[[2]]
  for (t in steps) {
    for (i in seq_along(ch$population_labels)) {
      ch$population_labels[[i]][t] <- c(2L, 1L, 3L)[ch$population_labels[[i]][t]]
      ch$population_membership[[i]][[t]] <- ch$population_membership[[i]][[t]][c(2, 1, 3)]
    }
    ch$population_weights[[t]] <- ch$population_weights[[t]][c(2, 1, 3)]
    d <- sapply(ch$population_drift, `[`, t)
    for (k in 1:3) ch$population_drift[[k]][t] <- d[c(2, 1, 3)][k]
    for (field in c("lam_coi", "mean_coi")) {
      v <- sapply(ch[[field]], `[`, t)
      for (k in 1:3) ch[[field]][[k]][t] <- v[c(2, 1, 3)][k]
    }
    for (l in 1:8) {
      tabs <- lapply(1:3, function(k) ch$allele_freqs[[k]][[l]][[t]])
      for (k in 1:3) ch$allele_freqs[[k]][[l]][[t]] <- tabs[[c(2, 1, 3)[k]]]
    }
  }
  switched$chains[[2]] <- ch

  pivot <- moire:::label_matrix(res$chains[[1]])[1, ]
  aligned <- moire::relabel_populations(switched, pivot = pivot)
  expect_equal(aligned$pivot, pivot)
  # Every store of chain 2 is restored; the original run aligned to the same
  # pivot is the reference.
  ref <- moire::relabel_populations(res, pivot = pivot)
  for (field in c("population_labels", "population_membership", "population_weights",
                  "population_drift", "allele_freqs", "lam_coi", "mean_coi")) {
    expect_equal(aligned$chains[[2]][[field]], ref$chains[[2]][[field]], info = field)
  }
  expect_equal(aligned$chains[[1]], ref$chains[[1]])

  expect_error(moire::relabel_populations(res, pivot = c(1, 2)), "pivot")
})

test_that("population summaries agree across chains after relabelling", {
  sim <- two_population_data(n_loci = 8, n_per_pop = 10)
  res <- run_pops(sim$data, num_populations = 3, burnin = 100, samples_per_chain = 50,
                  num_chains = 2, seed = 5L)

  a <- moire::summarize_population_membership(res, merge_chains = FALSE)
  expect_equal(nrow(a), 2 * 20 * 3)
  expect_warning(
    old <- moire::summarize_population_assignments(res, merge_chains = FALSE),
    "deprecated"
  )
  expect_equal(old, a)
  sums <- tapply(a$post_prob, list(a$sample_id, a$chain), sum)
  expect_true(all(abs(sums - 1) < 1e-4))
  modal <- subset(a, modal)
  expect_equal(nrow(modal), 2 * 20)
  # Both chains assign each sample to the same (aligned) population and the
  # two true populations land in different ones.
  by_chain <- split(modal$population, modal$chain)
  expect_equal(by_chain[[1]], by_chain[[2]])
  expect_equal(length(unique(tapply(by_chain[[1]], sim$truth, function(p) p[1]))), 2)

  w <- moire::summarize_population_weights(res)
  expect_equal(nrow(w), 3)
  expect_equal(sum(w$post_weight_mean), 1, tolerance = 1e-4)
  expect_equal(sum(w$post_occupied > 0.5), 2)

  d <- moire::summarize_population_drift(res)
  expect_equal(nrow(d), 3)
  expect_true(all(is.na(d$post_drift_med[d$n_steps_occupied == 0])))
  expect_true(all(d$post_drift_prior_mean_med > 0 & d$post_drift_prior_mean_med < 1))

  coi <- moire::summarize_population_coi(res)
  expect_equal(nrow(coi), 3)
  expect_true(all(coi$post_population_coi_med[coi$n_steps_occupied > 0] >= 1))

  anc <- moire::summarize_ancestral_freqs(res)
  expect_equal(nrow(anc), 8 * 4)
  expect_false("population" %in% names(anc))

  single <- run_pops(sim$data, burnin = 5, samples_per_chain = 5)
  expect_error(moire::summarize_population_membership(single), "num_populations")
  expect_identical(moire::relabel_populations(single), single)
})

test_that("population arguments are validated", {
  sim <- two_population_data(n_loci = 3, n_per_pop = 3)
  expect_error(run_pops(sim$data, num_populations = 0), "num_populations")
  expect_error(run_pops(sim$data, num_populations = 2, population_concentration = c(1, 2, 3)),
    "population_concentration")
  expect_error(run_pops(sim$data, num_populations = 2, population_concentration = -1),
    "population_concentration")
  expect_error(run_pops(sim$data, num_populations = 2, initial_population_labels = c(1, 2)),
    "initial_population_labels")
  expect_error(run_pops(sim$data, num_populations = 2, initial_population_labels = rep(3, 6)),
    "initial_population_labels")
  expect_error(run_pops(sim$data, num_populations = 2, drift_alpha = 0), "drift_alpha")
  expect_error(run_pops(sim$data, num_populations = 2, drift_beta = c(1, 2)), "drift_beta")
  expect_error(run_pops(sim$data, num_populations = 2, split_merge_interval = -1),
    "split_merge_interval")
  expect_error(run_pops(sim$data, num_populations = 2, ancestral_offset = -1),
    "ancestral_offset")
  expect_error(run_pops(sim$data, num_populations = 2, sample_ancestral = NA),
    "sample_ancestral")
  expect_error(run_pops(sim$data, num_populations = 2, hierarchical_drift = "yes"),
    "hierarchical_drift")
  expect_error(run_pops(sim$data, num_populations = 2, population_coi = NA),
    "population_coi")
  expect_error(run_pops(sim$data, num_populations = 2, label_gibbs_interval = 0),
    "label_gibbs_interval")
  expect_error(run_pops(sim$data, num_populations = 2, label_gibbs_interval = "fast"),
    "label_gibbs_interval")
})

test_that("population mean_coi initialization stays strictly inside (min_mean_coi, max_coi)", {
  # With heavy-tailed Gamma(0.5, scale = 20) and max_coi = 4, an untruncated
  # initial draw exceeds max_coi on most populations, causing sample_constrained
  # to take log(upper - curr) = NaN and freeze lam_coi permanently.
  set.seed(11)
  n_pop <- 12L
  sim <- moire::simulate_data(
    num_samples = n_pop * 2L,
    sample_cois = rep(1L, n_pop * 2L),
    epsilon_pos = 0.005,
    epsilon_neg = 0.05,
    allele_freqs = replicate(6L, rep(0.25, 4L), simplify = FALSE)
  )
  labels <- rep(seq_len(n_pop), each = 2L)
  names(labels) <- sim$sample_ids
  res <- moire::run_mcmc(
    sim, sim$is_missing,
    population_labels = labels,
    population_coi = TRUE,
    max_coi = 4L,
    mean_coi_shape = 0.5,
    mean_coi_scale = 20,
    burnin = 20, samples_per_chain = 40,
    num_chains = 2, num_cores = 1,
    verbose = FALSE, seed = 101L
  )
  for (ch in res$chains) {
    for (k in seq_len(n_pop)) {
      lam <- ch$lam_coi[[k]]
      expect_true(all(is.finite(lam)))
      expect_true(all(lam > 0 & lam < 4))
      expect_gt(length(unique(lam)), 1L)
    }
  }
})
