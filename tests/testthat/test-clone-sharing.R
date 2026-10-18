# Clone sharing (ADR-0014) through run_mcmc() and summarize_shared_clones().

clone_chain <- function(carried) {
  founders <- lapply(seq_along(carried[[1]]), function(t) {
    matrix(1L, 2, max(c(0L, unlist(lapply(carried, `[[`, t)))))
  })
  list(coi = lapply(carried, function(steps) rep(2L, length(steps))),
       carried_clones = carried, clone_founders = founders)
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

test_that("co-family is the share of steps at which two samples carry clones of one family", {
  carried <- list(
    list(1L, 1L, 1L),
    list(2L, 1L, 2L),
    list(3L, 2L, 2L),
    list(integer(0), integer(0), c(1L, 3L))
  )
  # At step 1 clones 1 and 2 are one family; at step 2 both clones are; at
  # step 3 clone 1 is alone and clones 2 and 3 are one family, so sample 4,
  # carrying clones 1 and 3, shares a family with every other sample.
  families <- list(c(1L, 1L, 2L), c(1L, 1L), c(2L, 1L, 1L))
  chain <- clone_chain(carried)
  chain$clone_family <- families
  fit <- fake_fit(list(chain), clone_sharing = TRUE, clone_families = TRUE)
  pairs <- moire::summarize_shared_clones(fit)$pairs
  expect_identical(pairs$sample_2, c("S2", "S3", "S4", "S3", "S4", "S4"))
  expect_equal(pairs$post_co_carriage, c(1, 0, 1, 1, 0, 0) / 3)
  expect_equal(pairs$post_co_family, c(2, 1, 1, 2, 1, 1) / 3)

  # Family numbers are arbitrary.
  chain$clone_family[[3]] <- c(1L, 2L, 2L)
  renumbered <- fake_fit(list(chain), clone_sharing = TRUE, clone_families = TRUE)
  expect_identical(moire::summarize_shared_clones(renumbered)$pairs, pairs)

  without <- fake_fit(list(clone_chain(carried)), clone_sharing = TRUE)
  expect_false("post_co_family" %in% names(moire::summarize_shared_clones(without)$pairs))
})

test_that("summarize_shared_clones() refuses a fit without clone sharing", {
  fit <- fake_fit(list(clone_chain(list(list(1L), list(1L)))))
  expect_error(moire::summarize_shared_clones(fit), "`clone_sharing = TRUE`")
})

# A chain from steps given as lists of clones, each `list(carriers, founders)`
# (sample indices and one founder allele per locus) and, for clone families,
# a `family`. Each step's clones get ids in the order `ids[[t]]` gives, and
# family `f` at step `t` is numbered `family_ids[[t]][f]`, so a test can
# permute them.
chain_of_clones <- function(steps, n, ids = lapply(steps, seq_along),
                            family_ids = NULL) {
  carried <- lapply(seq_len(n), function(i) {
    lapply(seq_along(steps), function(t) {
      held <- vapply(steps[[t]], function(clone) i %in% clone$carriers, logical(1))
      sort(ids[[t]][held])
    })
  })
  founders <- lapply(seq_along(steps), function(t) {
    out <- matrix(0L, 2, length(steps[[t]]))
    for (c in seq_along(steps[[t]])) {
      out[, ids[[t]][c]] <- as.integer(steps[[t]][[c]]$founders)
    }
    out
  })
  chain <- list(coi = lapply(seq_len(n), function(i) rep(3L, length(steps))),
                carried_clones = carried, clone_founders = founders)
  if (!is.null(steps[[1]][[1]]$family)) {
    chain$clone_family <- lapply(seq_along(steps), function(t) {
      family <- vapply(steps[[t]], `[[`, integer(1), "family")
      if (!is.null(family_ids)) family <- as.integer(family_ids[[t]][family])
      out <- integer(length(family))
      out[ids[[t]]] <- family
      out
    })
  }
  chain
}

clone <- function(carriers, founders, family = NULL) {
  list(carriers = carriers, founders = founders, family = family)
}

# Clone A in samples 1-3, clone B in samples 3 and 4 (sample 3 carries
# both), and a clone only sample 5 carries, which is not shared. At steps 4
# and 5 clone B has left sample 4.
clone_steps <- c(
  rep(list(list(clone(1:3, c(1, 2)), clone(3:4, c(3, 1)), clone(5, c(2, 2)))), 3),
  rep(list(list(clone(1:3, c(1, 2)), clone(3, c(3, 1)), clone(5, c(2, 2)))), 2)
)
permuted_ids <- list(c(1, 2, 3), c(3, 1, 2), c(2, 3, 1), c(1, 3, 2), c(3, 2, 1))

test_that("shared clones and their carriers are counted per step", {
  fit <- fake_fit(list(chain_of_clones(clone_steps, 5)), clone_sharing = TRUE)
  steps <- moire::summarize_shared_clones(fit)$steps
  expect_identical(steps$chain, rep(1L, 5))
  expect_identical(steps$step, 1:5)
  expect_identical(steps$shared_clones, c(2L, 2L, 2L, 1L, 1L))
  expect_identical(steps$carriers, c(4L, 4L, 4L, 3L, 3L))
})

# Shared clones A (samples 1-3), B (samples 3 and 4) and C (samples 5 and
# 6), and D, which only sample 7 carries. A and B are one family at steps
# 1-3 and apart at steps 4 and 5; C and D are always one family, which holds
# one shared clone.
family_steps <- c(
  rep(list(list(clone(1:3, c(1, 2), 1L), clone(3:4, c(3, 1), 1L),
                clone(5:6, c(2, 2), 2L), clone(7, c(1, 1), 2L))), 3),
  rep(list(list(clone(1:3, c(1, 2), 1L), clone(3:4, c(3, 1), 2L),
                clone(5:6, c(2, 2), 3L), clone(7, c(1, 1), 3L))), 2)
)
family_ids <- list(c(1, 2), c(2, 1), c(1, 2), c(3, 1, 2), c(2, 3, 1))
permuted_clone_ids <- list(1:4, c(4, 3, 2, 1), c(2, 4, 1, 3), c(3, 1, 4, 2), c(1, 3, 2, 4))

family_fit <- function(...) {
  fake_fit(list(chain_of_clones(family_steps, 7, ...)),
           clone_sharing = TRUE, clone_families = TRUE)
}

test_that("families of two or more clones are counted per step", {
  # C and D's family counts: under the urn a clone carried once joins one.
  steps <- moire::summarize_shared_clones(family_fit())$steps
  expect_identical(steps$shared_clones, rep(3L, 5))
  expect_identical(steps$families, c(2L, 2L, 2L, 1L, 1L))

  permuted <- family_fit(ids = permuted_clone_ids, family_ids = family_ids)
  expect_identical(moire::summarize_shared_clones(permuted)$steps, steps)

  without <- fake_fit(list(chain_of_clones(clone_steps, 5)), clone_sharing = TRUE)
  expect_false("families" %in% names(moire::summarize_shared_clones(without)$steps))
})

test_that("posterior families group the posterior clones that share a family", {
  out <- moire::summarize_shared_clones(family_fit())
  # Posterior clones A (S1-S3), B (S3, S4) and C (S5, S6). A and B share a
  # family at 3 of 5 steps; D has one carrier, so is no posterior clone.
  expect_identical(out$clones$clone, 1:3)
  expect_identical(out$clones$family, c(1L, 1L, 2L))
  expect_identical(out$families$family, 1:2)
  expect_identical(out$families$clones, c(2L, 1L))
  expect_identical(out$families$carriers, c(4L, 2L))
  expect_equal(out$families$post_co_family, c(0.6, NA))

  permuted <- family_fit(ids = permuted_clone_ids, family_ids = family_ids)
  expect_identical(moire::summarize_shared_clones(permuted), out)

  # Below the threshold, A and B are families of their own.
  apart <- moire::summarize_shared_clones(family_fit(), threshold = 0.7)
  expect_identical(apart$clones$family, 1:3)
  expect_identical(apart$families$clones, rep(1L, 3))

  by_chain <- moire::summarize_shared_clones(family_fit(), merge_chains = FALSE)
  expect_identical(by_chain$families$chain, c(1L, 1L))

  without <- fake_fit(list(chain_of_clones(clone_steps, 5)), clone_sharing = TRUE)
  plain <- moire::summarize_shared_clones(without)
  expect_null(plain$families)
  expect_false("family" %in% names(plain$clones))
})

test_that("posterior groups hold co-family samples, with the share of their strains in the group", {
  out <- moire::summarize_shared_clones(family_fit())
  # S1-S4 are co-family at 3 of 5 steps; S5-S7 at every step, S7 through D,
  # which it alone carries. Every sample has COI 3. Group 1 at steps 1-3
  # holds one slot of S1, S2 and S4 and two of S3 (5 / 12); at steps 4 and
  # 5 it is A's family, one slot of each of S1-S3 (1 / 3).
  expect_identical(out$groups$group, 1:2)
  expect_identical(out$groups$carriers, c(4L, 3L))
  expect_equal(out$groups$post_present, c(1, 1))
  expect_equal(out$groups$group_share, c((3 * 5 / 12 + 2 / 3) / 5, 1 / 3))
  expect_identical(out$group_carriers$group, rep(1:2, c(4, 3)))
  expect_identical(out$group_carriers$sample_id, paste0("S", 1:7))
  expect_equal(out$group_carriers$post_carriage, c(1, 1, 1, 0.6, 1, 1, 1))

  permuted <- family_fit(ids = permuted_clone_ids, family_ids = family_ids)
  expect_identical(moire::summarize_shared_clones(permuted)$groups, out$groups)

  # A monoclonal group holds all of its carriers' strains.
  chain <- chain_of_clones(family_steps, 7)
  chain$coi[5:7] <- lapply(5:7, function(i) rep(1L, 5))
  mono <- fake_fit(list(chain), clone_sharing = TRUE, clone_families = TRUE)
  expect_equal(moire::summarize_shared_clones(mono)$groups$group_share[2], 1)

  by_chain <- moire::summarize_shared_clones(family_fit(), merge_chains = FALSE)
  expect_identical(by_chain$groups$chain, c(1L, 1L))
  expect_null(moire::summarize_shared_clones(
    fake_fit(list(chain_of_clones(clone_steps, 5)), clone_sharing = TRUE)
  )$groups)
})

test_that("with several populations, posterior families take their carriers' population", {
  # Samples 1-4 (family 1's carriers) lean to population 1, samples 5-7 to
  # population 2.
  chain <- chain_of_clones(family_steps, 7)
  lean <- function(i) if (i <= 4) c(0.9, 0.1) else c(0.2, 0.8)
  chain$population_labels <- lapply(1:7, function(i) rep(if (i <= 4) 1L else 2L, 5))
  chain$population_membership <- lapply(1:7, function(i) rep(list(lean(i)), 5))
  chain$posterior_sample <- rep(0, 5)
  fit <- fake_fit(list(chain), clone_sharing = TRUE, clone_families = TRUE,
                  num_populations = 2L)
  out <- moire::summarize_shared_clones(fit)
  expect_identical(out$families$population, c(1L, 2L))
  expect_equal(out$families$post_population, c(0.9, 0.8))

  by_chain <- moire::summarize_shared_clones(fit, merge_chains = FALSE)
  expect_identical(by_chain$families$population, c(1L, 2L))

  # One population: no population column.
  expect_false("population" %in% names(moire::summarize_shared_clones(family_fit())$families))
})

# Fourteen samples over four steps at K = 3. Clones A (S1, S7) and B (S2,
# S8) are one family at steps 1 and 2, as are C (S5, S9) and D (S6, S10).
# S3 and S4 are in population 2 at steps 1 to 3; S5, S6, S9 and S10 are in
# population 3 at steps 2 and 3. Everyone else is in population 1, the
# main population at every step.
related_fit <- function(labels = related_labels) {
  apart <- list(clone(c(1, 7), c(1, 1), 1L), clone(c(2, 8), c(1, 1), 2L),
                clone(c(5, 9), c(1, 1), 3L), clone(c(6, 10), c(1, 1), 4L))
  together <- list(clone(c(1, 7), c(1, 1), 1L), clone(c(2, 8), c(1, 1), 1L),
                   clone(c(5, 9), c(1, 1), 2L), clone(c(6, 10), c(1, 1), 2L))
  chain <- chain_of_clones(list(together, together, apart, apart), 14)
  chain$population_labels <- lapply(seq_len(14), function(i) labels[, i])
  chain$population_membership <- lapply(seq_len(14), function(i) {
    lapply(labels[, i], function(k) replace(numeric(3), k, 1))
  })
  chain$posterior_sample <- rep(0, 4)
  fake_fit(list(chain), clone_sharing = TRUE, clone_families = TRUE,
           num_populations = 3L)
}
related_labels <- matrix(1L, 4, 14)
related_labels[1:3, 3:4] <- 2L
related_labels[2:3, c(5, 6, 9, 10)] <- 3L

pair_row <- function(pairs, a, b) {
  pairs[pairs$sample_1 == paste0("S", a) & pairs$sample_2 == paste0("S", b), ]
}

test_that("a pair is related when it shares a family or a population other than the main one", {
  pairs <- moire::summarize_shared_clones(related_fit())$pairs

  through_family <- pair_row(pairs, 1, 2)
  expect_equal(through_family$post_co_family, 0.5)
  expect_equal(through_family$post_co_population, 0)
  expect_equal(through_family$post_related, 0.5)

  through_population <- pair_row(pairs, 3, 4)
  expect_equal(through_population$post_co_family, 0)
  expect_equal(through_population$post_co_population, 0.75)
  expect_equal(through_population$post_related, 0.75)

  # Family at steps 1 and 2, population at steps 2 and 3.
  through_both <- pair_row(pairs, 5, 6)
  expect_equal(through_both$post_co_family, 0.5)
  expect_equal(through_both$post_co_population, 0.5)
  expect_equal(through_both$post_related, 0.75)

  expect_equal(pair_row(pairs, 1, 3)$post_related, 0)
  expect_equal(pair_row(pairs, 11, 12)$post_related, 0)

  # Population labels are arbitrary: at step 2 the main population is 3.
  relabelled <- related_labels
  relabelled[2, ] <- c(3L, 2L, 1L)[related_labels[2, ]]
  expect_identical(moire::summarize_shared_clones(related_fit(relabelled))$pairs, pairs)

  # Two populations tied for the most samples are both main.
  tied <- matrix(rep(rep(1:2, each = 7), 4), 4, 14, byrow = TRUE)
  expect_true(all(moire::summarize_shared_clones(related_fit(tied))$pairs$post_co_population == 0))
})

test_that("with one population a pair is related through clones alone", {
  pairs <- moire::summarize_shared_clones(family_fit())$pairs
  expect_false("post_co_population" %in% names(pairs))
  expect_identical(pairs$post_related, pairs$post_co_family)

  without <- fake_fit(list(chain_of_clones(clone_steps, 5)), clone_sharing = TRUE)
  pairs <- moire::summarize_shared_clones(without)$pairs
  expect_identical(pairs$post_related, pairs$post_co_carriage)
})

test_that("posterior clones keep a sample that carries two clones in both", {
  fit <- fake_fit(list(chain_of_clones(clone_steps, 5)), clone_sharing = TRUE)
  out <- moire::summarize_shared_clones(fit)
  expect_identical(out$clones$clone, 1:2)
  expect_identical(out$clones$carriers, c(3L, 2L))
  expect_equal(out$clones$post_present, c(1, 0.6))
  expect_identical(out$carriers$clone, c(1L, 1L, 1L, 2L, 2L))
  expect_identical(out$carriers$sample_id, c("S1", "S2", "S3", "S3", "S4"))
  expect_equal(out$carriers$post_carriage, c(1, 1, 1, 0.6, 0.6))
})

test_that("a posterior clone's founders are the modal founders of the clones matched to it", {
  steps <- clone_steps
  steps[[5]][[1]]$founders <- c(1, 3)
  fit <- fake_fit(list(chain_of_clones(steps, 5)), clone_sharing = TRUE)
  founders <- moire::summarize_shared_clones(fit)$founders
  expect_identical(founders$clone, c(1L, 1L, 2L, 2L))
  expect_identical(founders$locus, c("L1", "L2", "L1", "L2"))
  expect_identical(founders$founder, c(1L, 2L, 3L, 1L))
  # Clone 2 is matched at steps 1-3 only.
  expect_equal(founders$post_founder, c(1, 0.8, 1, 1))
})

test_that("an uncertain carrier does not split one clone into two", {
  # Sample 1 shares with 4 at only 4 of 10 steps, so the co-carriage links
  # {1, 2, 3} and {2, 3, 4}; the steps hold them as one clone.
  steps <- c(rep(list(list(clone(1:4, c(1, 1)))), 4),
             rep(list(list(clone(2:4, c(1, 1)))), 2),
             rep(list(list(clone(1:3, c(1, 1)))), 4))
  fit <- fake_fit(list(chain_of_clones(steps, 4)), clone_sharing = TRUE)
  out <- moire::summarize_shared_clones(fit)
  expect_identical(out$clones$carriers, 4L)
  expect_equal(out$carriers$post_carriage, c(0.8, 1, 1, 0.6))
})

test_that("each chain gets its own posterior clones when chains are not merged", {
  first <- chain_of_clones(clone_steps, 5)
  second <- chain_of_clones(rep(list(list(clone(c(2, 5), c(2, 2)))), 5), 5)
  fit <- fake_fit(list(first, second), clone_sharing = TRUE)
  out <- moire::summarize_shared_clones(fit, merge_chains = FALSE)
  expect_identical(out$clones$chain, c(1L, 1L, 2L))
  expect_identical(out$clones$clone, c(1L, 2L, 1L))
  second_chain <- out$carriers[out$carriers$chain == 2, ]
  expect_identical(second_chain$sample_id, c("S2", "S5"))
  expect_identical(out$founders$founder[out$founders$chain == 2], c(2L, 2L))
  expect_identical(out$steps$chain, rep(1:2, each = 5))
  expect_identical(out$steps$shared_clones, c(2L, 2L, 2L, 1L, 1L, rep(1L, 5)))
})

test_that("a fit in which no clone is shared has no posterior clones", {
  steps <- rep(list(list(clone(1, c(1, 1)), clone(2, c(2, 2)))), 3)
  fit <- fake_fit(list(chain_of_clones(steps, 3)), clone_sharing = TRUE)
  out <- moire::summarize_shared_clones(fit)
  expect_identical(nrow(out$clones), 0L)
  expect_identical(nrow(out$carriers), 0L)
  expect_identical(nrow(out$founders), 0L)
  expect_identical(out$steps$shared_clones, c(0L, 0L, 0L))
  expect_identical(out$steps$carriers, c(0L, 0L, 0L))
})

test_that("the shared-clone summaries do not depend on clone ids", {
  plain <- fake_fit(list(chain_of_clones(clone_steps, 5)), clone_sharing = TRUE)
  permuted <- fake_fit(list(chain_of_clones(clone_steps, 5, permuted_ids)),
                       clone_sharing = TRUE)
  expect_identical(moire::summarize_shared_clones(permuted),
                   moire::summarize_shared_clones(plain))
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

test_that("an urn-family fit records the family drift F and its founder law", {
  data <- clone_sim()
  run <- function() {
    moire::run_mcmc(data, clone_sharing = TRUE, clone_families = TRUE,
                    family_founder_law = "urn", max_shared_clones = 2,
                    burnin = 20, samples_per_chain = 10, verbose = FALSE,
                    seed = 3L)
  }
  fit <- run()
  expect_identical(fit$model$family_founder_law, "urn")
  chain <- fit$chains[[1]]
  expect_null(chain$family_copying_rate)
  expect_length(chain$family_drift, 10)
  expect_true(all(chain$family_drift > 0 & chain$family_drift < 0.9))
  expect_length(chain$clone_family, 10)
  expect_true("family_drift_accept" %in% names(chain$acceptance_rates[[1]]))
  expect_true("family_drift_var" %in% names(chain$sampling_variances[[1]]))
  expect_no_error(moire::summarize_fit(fit))

  again <- run()
  again$runtime <- fit$runtime
  again$chains[[1]]$total_runtime <- fit$chains[[1]]$total_runtime
  expect_identical(again$chains, fit$chains)
})

test_that("a clone-family fit records each clone's family, phi and xi", {
  data <- clone_sim()
  run <- function() {
    moire::run_mcmc(data, clone_sharing = TRUE, clone_families = TRUE,
                    max_shared_clones = 2, burnin = 20, samples_per_chain = 10,
                    verbose = FALSE, seed = 3L)
  }
  fit <- run()
  expect_true(fit$model$clone_families)
  expect_identical(fit$model$family_founder_law, "star")
  chain <- fit$chains[[1]]
  expect_null(chain$family_drift)
  expect_length(chain$clone_family, 10)
  expect_length(chain$family_copying_rate, 10)
  expect_length(chain$family_joining_rate, 10)
  expect_true(all(chain$family_copying_rate > 0 & chain$family_copying_rate < 0.95))
  expect_true(all(chain$family_joining_rate > 0 & chain$family_joining_rate < 1))
  for (t in 1:10) {
    family <- chain$clone_family[[t]]
    # One family per clone, families numbered 1, 2, ... with no gaps.
    expect_length(family, ncol(chain$clone_founders[[t]]))
    expect_setequal(unique(family), seq_len(max(c(0L, family))))
  }
  expect_no_error(moire::summarize_fit(fit))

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

test_that("clone families are recovered, with phi, and the clones as well as without them", {
  skip_unless_slow()
  # 15 shared clones at phi = 0.6, where ADR-0015's prototype first
  # recovered families: families of 6, 3 and 3 clones and three clones
  # alone. Families of two clones at this phi are near what 30 loci can
  # tell from chance, so recovery over data sets with them is measured by
  # data-raw/shared_clone_checks/family_recovery.R, not here.
  sim <- recovery_sim(24, founder_tilt = 1, clone_families = TRUE,
                      family_joining_rate = 0.7, family_copying_rate = 0.6)
  on <- recovery_fit(sim, clone_sharing = TRUE, clone_families = TRUE)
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
  expect_gte(mean(summary_on$steps$families == true_families), 0.85)

  phi <- on$chains[[1]]$family_copying_rate
  interval <- stats::quantile(phi, c(0.05, 0.95))
  expect_gt(0.6, interval[[1]])
  expect_lt(0.6, interval[[2]])

  clone_ari <- function(pairs) {
    adjusted_rand(true_clone, co_carriage_partition(pairs, sim$sample_ids))
  }
  expect_gte(clone_ari(pairs_on), clone_ari(pairs_off) - 0.01)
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

test_that("without data the family moves sample their prior", {
  # phi / 0.95 ~ Beta(4, 2) (mean 2/3, sd sqrt(8 / 252) = 0.178), xi ~
  # Beta(2, 3) (mean 0.4, sd 0.2). Summed over the founders, a family's
  # founders weigh the same at every phi, so phi keeps its prior.
  # Twenty samples, so that a step has more than two shared clones on
  # average for the families to partition.
  data <- clone_sim(num_samples = 20)
  missing <- matrix(TRUE, nrow = length(data$loci), ncol = 20)
  fit <- moire::run_mcmc(
    data, is_missing = missing, clone_sharing = TRUE, max_shared_clones = 1,
    clone_fill_alpha = 4, clone_fill_beta = 1, clone_concentration_shape = 8,
    clone_concentration_rate = 2, clone_families = TRUE,
    family_join_alpha = 2, family_join_beta = 3,
    burnin = 100, samples_per_chain = 20000, verbose = FALSE, seed = 2L
  )
  chain <- fit$chains[[1]]
  expect_lt(max(chain$family_copying_rate), 0.95)
  expect_equal(mean(chain$family_copying_rate), 0.95 * 2 / 3, tolerance = 0.05)
  expect_equal(sd(chain$family_copying_rate), 0.95 * sqrt(8 / 252), tolerance = 0.05)
  expect_equal(mean(chain$family_joining_rate), 0.4, tolerance = 0.05)
  expect_equal(sd(chain$family_joining_rate), 0.2, tolerance = 0.05)
  # Given C shared clones (two or more carriers) and xi, the Chinese
  # restaurant process at delta = (C - 1)(1 - xi) / xi seats them in
  # sum_i delta / (delta + i), i = 0..C - 1, families on average, and a
  # shared clone has a family-mate with probability xi; a clone carried
  # once is alone in its own.
  steps <- seq_along(chain$clone_family)
  carriers <- lapply(steps, function(t) {
    table(unlist(lapply(chain$carried_clones, `[[`, t)))
  })
  shared <- vapply(carriers, function(n) sum(n >= 2), integer(1))
  once <- vapply(carriers, function(n) sum(n == 1), integer(1))
  expected_families <- once + mapply(function(n, xi) {
    if (n <= 1) return(n)
    delta <- (n - 1) * (1 - xi) / xi
    sum(delta / (delta + 0:(n - 1)))
  }, shared, chain$family_joining_rate)
  families <- vapply(chain$clone_family, function(f) length(unique(f)), integer(1))
  expect_gt(mean(shared), 2)
  expect_equal(mean(families), mean(expected_families), tolerance = 0.05)
  # Shared clones with a family-mate, against xi times the shared clones.
  with_mate <- vapply(steps, function(t) {
    n <- carriers[[t]]
    ids <- as.integer(names(n)[n >= 2])
    family <- chain$clone_family[[t]][ids]
    sum(family %in% family[duplicated(family)])
  }, integer(1))
  several <- shared >= 2
  expect_equal(mean(with_mate[several]),
               mean((shared * chain$family_joining_rate)[several]),
               tolerance = 0.05)
})

test_that("without data the urn's family drift samples its prior", {
  # F / 0.9 ~ Beta(3, 2) (mean 0.54, sd 0.9 * 0.2 = 0.18). Without data the
  # founders are prior draws given F, so F keeps its prior too, through
  # the group tables drawn each sweep and summed out by F's move.
  data <- clone_sim(num_samples = 20)
  missing <- matrix(TRUE, nrow = length(data$loci), ncol = 20)
  fit <- moire::run_mcmc(
    data, is_missing = missing, clone_sharing = TRUE, max_shared_clones = 1,
    clone_fill_alpha = 4, clone_fill_beta = 1, clone_concentration_shape = 8,
    clone_concentration_rate = 2, clone_families = TRUE,
    family_founder_law = "urn", family_drift_alpha = 3, family_drift_beta = 2,
    burnin = 100, samples_per_chain = 20000, verbose = FALSE, seed = 2L
  )
  chain <- fit$chains[[1]]
  expect_null(chain$family_copying_rate)
  expect_lt(max(chain$family_drift), 0.9)
  expect_equal(mean(chain$family_drift), 0.54, tolerance = 0.05)
  expect_equal(sd(chain$family_drift), 0.18, tolerance = 0.05)
})

test_that("the population split-merge keeps the posterior with shared clones", {
  # On weak data (three loci, twelve samples) the labels and tables move
  # under the other moves alone, so fits with the split-merge on and off
  # target the same posterior. Over eight seeds the paired differences sit
  # within a standard error of zero. A merge whose table proposal disagrees
  # with what the reverse split scores (merged counts doubled) moves the
  # share of steps at which samples 1 and 2 share a population by 8
  # standard errors, and the spread of the population sizes by 5. Under the
  # urn clones carried once are in families too, so clone groups are larger.
  skip_unless_slow()
  set.seed(4)
  data <- moire::simulate_data(
    coi_rate = 1.5, num_samples = 12,
    locus_freq_alphas = replicate(3, rep(1, 5), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.05,
    clone_sharing_fraction = 0.6, clone_concentration = 2
  )
  summarise <- function(split_merge_interval, seed, law) {
    fit <- moire::run_mcmc(
      data, clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 1,
      family_founder_law = law,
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
  for (law in c("star", "urn")) {
    on <- sapply(seeds, function(s) summarise(1L, s, law))
    off <- sapply(seeds, function(s) summarise(0L, s, law))
    expect_true(all(on["split_accept", ] > 0))
    for (stat in c("together", "spread")) {
      diff <- on[stat, ] - off[stat, ]
      expect_lt(abs(mean(diff)) / (sd(diff) / sqrt(length(seeds))), 4)
    }
  }
})

test_that("a population splits off clone groups from a one-population start", {
  # Two populations, each with shared clones in families, and every sample
  # started in one. A split has to move whole clone groups and is the only
  # way to occupy the second population. Its tables once counted a clone's
  # strain in every carrier; at this seed one chain then never split.
  skip_unless_slow()
  set.seed(33)
  freqs <- moire::simulate_f_model_freqs(
    num_loci = 20, num_alleles = 6, drift = 0.1, num_populations = 2
  )
  population <- function(f, prefix) {
    moire::simulate_data(
      coi_rate = 1.5, num_samples = 60, allele_freqs = f,
      epsilon_pos = 0.005, epsilon_neg = 0.1, clone_sharing_fraction = 0.6,
      clone_concentration = 4, clone_families = TRUE, family_copying_rate = 0.6,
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
