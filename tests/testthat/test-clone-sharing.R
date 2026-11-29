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
  chain$group_drift <- rep(0.8, 3)
  fit <- fake_fit(list(chain), clone_sharing = TRUE, clone_families = TRUE, group_parents = 0L)
  pairs <- moire::summarize_shared_clones(fit)$pairs
  expect_identical(pairs$sample_2, c("S2", "S3", "S4", "S3", "S4", "S4"))
  expect_equal(pairs$post_co_carriage, c(1, 0, 1, 1, 0, 0) / 3)
  expect_equal(pairs$post_co_family, c(2, 1, 1, 2, 1, 1) / 3)

  # Family numbers are arbitrary.
  chain$clone_family[[3]] <- c(1L, 2L, 2L)
  renumbered <- fake_fit(list(chain), clone_sharing = TRUE, clone_families = TRUE, group_parents = 0L)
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

# A chain fit with two parents records each clone's group's parent
# likeness: here every group's parents unrelated (h = 0).
unrelated_parents <- function(chain) {
  chain$clone_parent_likeness <- lapply(chain$clone_family, function(f) numeric(length(f)))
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
  chain <- chain_of_clones(family_steps, 7, ...)
  chain$group_drift <- rep(0.8, length(family_steps))
  fake_fit(list(chain), clone_sharing = TRUE, clone_families = TRUE, group_parents = 0L)
}

test_that("families of two or more clones are counted per step", {
  # C and D's family counts: a clone carried once can join a family.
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
  chain$group_drift <- rep(0.8, length(family_steps))
  mono <- fake_fit(list(chain), clone_sharing = TRUE, clone_families = TRUE, group_parents = 0L)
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
  chain$group_drift <- rep(0.8, 5)
  lean <- function(i) if (i <= 4) c(0.9, 0.1) else c(0.2, 0.8)
  chain$population_labels <- lapply(1:7, function(i) rep(if (i <= 4) 1L else 2L, 5))
  chain$population_membership <- lapply(1:7, function(i) rep(list(lean(i)), 5))
  chain$population_weights <- rep(list(c(0.5, 0.5)), 5)
  chain$population_drift <- lapply(1:2, function(k) rep(0.1, 5))
  chain$allele_freqs <- lapply(1:2, function(k) rep(list(rep(list(c(1 / 3, 1 / 3, 1 / 3)), 5)), 2))
  chain$posterior_sample <- rep(0, 5)
  fit <- fake_fit(list(chain), clone_sharing = TRUE, clone_families = TRUE,
                  group_parents = 0L, num_populations = 2L)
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
  chain$group_drift <- rep(0.8, 4)
  chain$population_labels <- lapply(seq_len(14), function(i) labels[, i])
  chain$population_membership <- lapply(seq_len(14), function(i) {
    lapply(labels[, i], function(k) replace(numeric(3), k, 1))
  })
  chain$population_weights <- rep(list(rep(1 / 3, 3)), 4)
  chain$population_drift <- lapply(1:3, function(k) rep(0.1, 4))
  chain$allele_freqs <- lapply(1:3, function(k) rep(list(rep(list(c(1 / 3, 1 / 3, 1 / 3)), 4)), 2))
  chain$posterior_sample <- rep(0, 4)
  fake_fit(list(chain), clone_sharing = TRUE, clone_families = TRUE,
           group_parents = 0L, num_populations = 3L)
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

# Shared descent with descent shares (ADR-0017, step 6): three clones of
# one group of two parents over two steps. Clone 1 (S1, S2) and clone 2
# (S3) are members at both; clone 3 (S4) is a member at step 1 and a
# partial member at a share of a half at step 2. S5 carries nothing.
descent_fit <- function() {
  group <- list(clone(c(1, 2), c(1, 1), 1L), clone(3, c(1, 1), 1L), clone(4, c(1, 1), 1L))
  chain <- chain_of_clones(list(group, group), 5)
  chain$clone_descent_share <- list(c(0.98, 0.98, 0.98), c(0.98, 0.98, 0.5))
  fake_fit(list(unrelated_parents(chain)), clone_sharing = TRUE, clone_families = TRUE,
           group_parents = 2L, parent_sides = FALSE)
}

test_that("pairs report their shared descent, and are related at min_shared_descent or more", {
  fit <- descent_fit()
  pairs <- moire::summarize_shared_clones(fit)$pairs
  member <- 0.98^2 / 2
  # One clone: 1. Two members: the product of their shares over the parents.
  expect_equal(pair_row(pairs, 1, 2)$post_shared_descent, 1)
  expect_equal(pair_row(pairs, 1, 3)$post_shared_descent, member)
  # A member and a clone that is a member at one step and at a half at the
  # other.
  expect_equal(pair_row(pairs, 3, 4)$post_shared_descent, (member + 0.98 * 0.5 / 2) / 2)
  expect_equal(pair_row(pairs, 1, 5)$post_shared_descent, 0)
  # Related: both steps for two members, the member step alone for the
  # half relative (0.245 is under 0.3), though one group holds it at both.
  expect_equal(pair_row(pairs, 1, 3)$post_related, 1)
  expect_equal(pair_row(pairs, 3, 4)$post_related, 0.5)
  expect_equal(pair_row(pairs, 3, 4)$post_co_family, 1)
  expect_true(all(pairs$post_related <= pairs$post_co_family))
  expect_true(all(pairs$post_related >= pairs$post_co_carriage))
  # A lower bar takes the half relative in.
  low <- moire::summarize_shared_clones(fit, min_shared_descent = 0.2)$pairs
  expect_equal(pair_row(low, 3, 4)$post_related, 1)
  expect_error(moire::summarize_shared_clones(fit, min_shared_descent = 0),
               "`min_shared_descent` must be a single number in \\(0, 1\\]")
  # The kin rate bins the same indicator.
  rate <- moire::summarize_kin_rates(fit)
  expect_equal(rate$post_kin_rate_mean, mean(pairs$post_related))
  expect_equal(moire::summarize_kin_rates(fit, min_shared_descent = 0.2)$post_kin_rate_mean,
               mean(low$post_related))
})

test_that("a group's recorded parent likeness sets its members' shared descent", {
  # Clones 1 (S1, S2), 2 (S3) and 3 (S4) of a group whose parents are one
  # genome (h = 1): two members are identical by descent whichever parent
  # each takes. Clones 4 (S5) and 5 (S6) of a group of unrelated parents
  # (h = 0): two members share one parent's allele half the time.
  step <- list(clone(c(1, 2), c(1, 1), 1L), clone(3, c(1, 1), 1L), clone(4, c(1, 1), 1L),
               clone(5, c(2, 3), 2L), clone(6, c(4, 5), 2L))
  chain <- chain_of_clones(list(step, step), 6)
  chain$clone_parent_likeness <- list(c(1, 1, 1, 0, 0), c(1, 1, 1, 0.5, 0.5))
  fit <- fake_fit(list(chain), clone_sharing = TRUE, clone_families = TRUE,
                  group_parents = 2L, descent_share = FALSE, parent_sides = FALSE)
  pairs <- moire::summarize_shared_clones(fit)$pairs
  expect_equal(pair_row(pairs, 1, 3)$post_shared_descent, 0.98^2, tolerance = 1e-6)
  expect_equal(pair_row(pairs, 3, 4)$post_shared_descent, 0.98^2, tolerance = 1e-6)
  # (1 + h) / 2 at each step: a half, then three quarters.
  expect_equal(pair_row(pairs, 5, 6)$post_shared_descent, 0.98^2 * (0.5 + 0.75) / 2,
               tolerance = 1e-6)
  expect_equal(pair_row(pairs, 1, 2)$post_shared_descent, 1)
  expect_equal(pair_row(pairs, 1, 5)$post_shared_descent, 0)

  # Three parents: one parent's allele a third of the time, no likeness.
  law <- list(families = TRUE, parents = 3L, descent_share = FALSE,
              outcross = FALSE, parent_sides = FALSE, member_share = 0.98)
  expect_equal(moire:::step_shared_descent(chain, 1, 6, law)[5, 6], 0.98^2 / 3)
})

test_that("two samples of one outcross share a half, and a quarter with the group's members", {
  # Clone 1 (S1, S2) and clone 2 (S3) are members of one group; clones 3
  # (S4) and 4 (S5) are an outcross of it at step 1, and partial members
  # alone at a half at step 2.
  group <- list(clone(c(1, 2), c(1, 2), 1L), clone(3, c(2, 1), 1L), clone(4, c(1, 3), 1L),
                clone(5, c(4, 3), 1L))
  chain <- unrelated_parents(chain_of_clones(list(group, group), 6))
  chain$clone_descent_share <- list(c(0.98, 0.98, 0.49, 0.49), c(0.98, 0.98, 0.5, 0.5))
  chain$clone_outcross <- list(c(0L, 0L, 1L, 1L), c(0L, 0L, 0L, 0L))
  law <- list(families = TRUE, parents = 2L, descent_share = TRUE,
              outcross = TRUE, parent_sides = FALSE, member_share = 0.98)
  crossed <- moire:::step_shared_descent(chain, 1, 6, law)
  alone <- moire:::step_shared_descent(chain, 2, 6, law)
  # The outcross's two clones: its side or its outsider.
  expect_equal(crossed[4, 5], 0.98^2 / 2)
  expect_equal(alone[4, 5], 0.5^2 / 2)
  # An outcross's clone and a member: a half of a member's share with one.
  expect_equal(crossed[3, 4], 0.98 * 0.49 / 2)
  expect_equal(crossed[1, 5], 0.98 * 0.49 / 2)
  expect_equal(crossed[1, 3], 0.98^2 / 2)
  expect_equal(crossed[1, 2], 1)
  expect_equal(crossed[1, 6], 0)
  expect_equal(crossed, t(crossed))

  # Two outcrosses of one group: their clones are a quarter of a member's
  # pair apart, as two partial members are.
  two <- list(clone(1, c(1, 2), 1L), clone(2, c(1, 3), 1L), clone(3, c(4, 3), 1L),
              clone(4, c(2, 5), 1L), clone(5, c(6, 5), 1L))
  chain <- unrelated_parents(chain_of_clones(list(two, two), 5))
  chain$clone_descent_share <- rep(list(c(0.98, 0.49, 0.49, 0.49, 0.49)), 2)
  chain$clone_outcross <- list(c(0L, 1L, 1L, 2L, 2L), c(0L, 2L, 2L, 1L, 1L))
  apart <- moire:::step_shared_descent(chain, 1, 5, law)
  expect_equal(apart[2, 3], 0.98^2 / 2)
  expect_equal(apart[4, 5], 0.98^2 / 2)
  expect_equal(apart[2, 4], 0.49^2 / 2)

  # In the pairs: related within the outcross, distant relatives of the
  # members.
  fit <- fake_fit(list(chain), clone_sharing = TRUE, clone_families = TRUE,
                  group_parents = 2L, outcross = TRUE, parent_sides = FALSE)
  pairs <- moire::summarize_shared_clones(fit)$pairs
  expect_equal(pair_row(pairs, 2, 3)$post_related, 1)
  expect_equal(pair_row(pairs, 1, 2)$post_related, 0)
  expect_equal(pair_row(pairs, 1, 2)$post_co_family, 1)
})

test_that("shared descent reads each clone's side", {
  # One group of six clones, each in its own sample: members 1 (side 1)
  # and 2 (*), member 3 (side 2), and partial members at share a half, 4
  # and 5 at side 1 and 6 at side 2 (model.tex, eq:side-share).
  law <- list(families = TRUE, parents = 2L, descent_share = TRUE,
              outcross = FALSE, parent_sides = TRUE, member_share = 0.98)
  group <- lapply(1:6, function(i) clone(i, c(1, 1), 1L))
  chain <- chain_of_clones(list(group), 6)
  h <- 0.2
  chain$clone_parent_likeness <- list(rep(h, 6))
  chain$clone_descent_share <- list(c(0.98, 0.98, 0.98, 0.5, 0.5, 0.5))
  chain$clone_side <- list(c(1L, 0L, 2L, 1L, 1L, 2L))
  out <- moire:::step_shared_descent(chain, 1, 6, law)
  # A sampled parent and an offspring of both: as two siblings.
  expect_equal(out[1, 2], 0.98^2 * (1 + h) / 2)
  # Both parents sampled: their likeness.
  expect_equal(out[1, 3], 0.98^2 * h)
  # A parent and its offspring by an outsider; and its mate's.
  expect_equal(out[1, 4], 0.98 * 0.5)
  expect_equal(out[1, 6], 0.98 * 0.5 * h)
  # Half siblings through one parent and through opposite parents.
  expect_equal(out[4, 5], 0.25)
  expect_equal(out[4, 6], 0.25 * h)
  # A member at * against a half sibling.
  expect_equal(out[2, 6], 0.98 * 0.5 * (1 + h) / 2)
  expect_equal(out, t(out))
  # Without sides every clone is at *.
  chain$clone_side <- NULL
  star <- moire:::step_shared_descent(
    chain, 1, 6, utils::modifyList(law, list(parent_sides = FALSE))
  )
  expect_equal(star[4, 6], 0.25 * (1 + h) / 2)
  # A sample's largest pair counts: sample 1 also carries clone 6 here,
  # at the side of sample 3's member.
  chain$clone_side <- list(c(1L, 0L, 2L, 1L, 1L, 2L))
  chain$carried_clones[[1]][[1]] <- c(1L, 6L)
  both <- moire:::step_shared_descent(chain, 1, 6, law)
  expect_equal(both[1, 3], max(0.98^2 * h, 0.98 * 0.5))
})

test_that("without descent shares a group's pairs are related as before", {
  # The parent law without shares: every clone a member.
  group <- list(clone(c(1, 2), c(1, 1), 1L), clone(3, c(1, 1), 1L))
  parents <- fake_fit(list(unrelated_parents(chain_of_clones(list(group, group), 4))),
                      clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
                      descent_share = FALSE, parent_sides = FALSE)
  pairs <- moire::summarize_shared_clones(parents)$pairs
  expect_identical(pairs$post_related, pairs$post_co_family)
  expect_equal(pair_row(pairs, 1, 3)$post_shared_descent, 0.98^2 / 2)
  # Group tables: the group drift, which a chain records.
  chain <- chain_of_clones(list(group, group), 4)
  chain$group_drift <- c(0.5, 0.2)
  urn <- fake_fit(list(chain), clone_sharing = TRUE, clone_families = TRUE, group_parents = 0L)
  pairs <- moire::summarize_shared_clones(urn)$pairs
  expect_equal(pair_row(pairs, 1, 3)$post_shared_descent, 0.35)
  expect_equal(pair_row(pairs, 1, 3)$post_related, 0.5)
  expect_equal(pair_row(pairs, 1, 2)$post_related, 1)
})

test_that("shared descent reads resolved parent_mismatch_rate from sampler_args and branches on fit_model() flags", {
  group <- list(clone(c(1, 2), c(1, 1), 1L), clone(3, c(1, 1), 1L))
  chain <- unrelated_parents(chain_of_clones(list(group, group), 4))
  fit <- fake_fit(list(chain), clone_sharing = TRUE, clone_families = TRUE,
                  group_parents = 2L, descent_share = FALSE, parent_sides = FALSE,
                  parent_mismatch_rate = 0.1)
  # Passed args differs from resolved sampler_args; shared descent uses sampler_args.
  fit$args$parent_mismatch_rate <- 0.4
  pairs <- moire::summarize_shared_clones(fit)$pairs
  expect_equal(pair_row(pairs, 1, 3)$post_shared_descent, 0.9^2 / 2)

  # step_shared_descent() follows law flags, not presence of stray chain fields.
  chain$clone_side <- list(c(1L, 2L), c(1L, 2L))
  chain$clone_descent_share <- list(c(0.5, 0.5), c(0.5, 0.5))
  chain$clone_outcross <- list(c(1L, 1L), c(1L, 1L))
  law <- moire:::kin_law(fit)
  expect_false(law$descent_share)
  expect_false(law$outcross)
  expect_false(law$parent_sides)
  expect_equal(moire:::step_shared_descent(chain, 1, 4, law)[1, 3], 0.9^2 / 2)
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

test_that("a clone-family fit records each clone's family, the group drift and xi", {
  data <- clone_sim()
  run <- function() {
    moire::run_mcmc(data, clone_sharing = TRUE, clone_families = TRUE,
                    max_shared_clones = 2, burnin = 20, samples_per_chain = 10,
                    verbose = FALSE, seed = 3L)
  }
  fit <- run()
  expect_true(fit$model$clone_families)
  expect_null(fit$model$family_founder_law)
  chain <- fit$chains[[1]]
  expect_null(chain$family_copying_rate)
  expect_length(chain$clone_family, 10)
  expect_length(chain$group_drift, 10)
  expect_length(chain$family_joining_rate, 10)
  expect_true(all(chain$group_drift > 0 & chain$group_drift < 0.9))
  expect_true("group_drift_accept" %in% names(chain$acceptance_rates[[1]]))
  expect_true("group_drift_var" %in% names(chain$sampling_variances[[1]]))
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
  # xi ~ Beta(2, 3) (mean 0.4, sd 0.2). Twenty samples, so that a step has
  # more than two clones on average for the families to partition.
  data <- clone_sim(num_samples = 20)
  missing <- matrix(TRUE, nrow = length(data$loci), ncol = 20)
  fit <- moire::run_mcmc(
    data, is_missing = missing, clone_sharing = TRUE, max_shared_clones = 1,
    clone_fill_alpha = 4, clone_fill_beta = 1, clone_concentration_shape = 8,
    clone_concentration_rate = 2, clone_families = TRUE, group_parents = 0L,
    family_join_alpha = 2, family_join_beta = 3,
    burnin = 100, samples_per_chain = 20000, verbose = FALSE, seed = 2L
  )
  chain <- fit$chains[[1]]
  expect_equal(mean(chain$family_joining_rate), 0.4, tolerance = 0.05)
  expect_equal(sd(chain$family_joining_rate), 0.2, tolerance = 0.05)
  # Given C clones with a carrier, carried once included, and xi, the
  # Chinese restaurant process at delta = (C - 1)(1 - xi) / xi seats them
  # in sum_i delta / (delta + i), i = 0..C - 1, families on average, and a
  # clone has a family-mate with probability xi.
  steps <- seq_along(chain$clone_family)
  carriers <- lapply(steps, function(t) {
    table(unlist(lapply(chain$carried_clones, `[[`, t)))
  })
  clones <- vapply(carriers, length, integer(1))
  expected_families <- mapply(function(n, xi) {
    if (n <= 1) return(n)
    delta <- (n - 1) * (1 - xi) / xi
    sum(delta / (delta + 0:(n - 1)))
  }, clones, chain$family_joining_rate)
  families <- vapply(chain$clone_family, function(f) length(unique(f)), integer(1))
  expect_gt(mean(clones), 2)
  expect_equal(mean(families), mean(expected_families), tolerance = 0.05)
  # Clones with a family-mate, against xi times the clones.
  with_mate <- vapply(steps, function(t) {
    family <- chain$clone_family[[t]]
    sum(family %in% family[duplicated(family)])
  }, integer(1))
  several <- clones >= 2
  expect_equal(mean(with_mate[several]),
               mean((clones * chain$family_joining_rate)[several]),
               tolerance = 0.05)
})

test_that("without data the group drift samples its prior", {
  # (F - 0.4) / (0.9 - 0.4) ~ Beta(3, 2) (mean 0.4 + 0.5 * 0.6 = 0.7, sd
  # 0.5 * 0.2 = 0.1), on the default floor. Without data the
  # founders are prior draws given F, so F keeps its prior too, through
  # the group tables drawn each sweep and summed out by F's move.
  data <- clone_sim(num_samples = 20)
  missing <- matrix(TRUE, nrow = length(data$loci), ncol = 20)
  fit <- moire::run_mcmc(
    data, is_missing = missing, clone_sharing = TRUE, max_shared_clones = 1,
    clone_fill_alpha = 4, clone_fill_beta = 1, clone_concentration_shape = 8,
    clone_concentration_rate = 2, clone_families = TRUE, group_parents = 0L,
    group_drift_alpha = 3, group_drift_beta = 2,
    burnin = 100, samples_per_chain = 20000, verbose = FALSE, seed = 2L
  )
  chain <- fit$chains[[1]]
  expect_gt(min(chain$group_drift), 0.4)
  expect_lt(max(chain$group_drift), 0.9)
  expect_equal(mean(chain$group_drift), 0.7, tolerance = 0.05)
  expect_equal(sd(chain$group_drift), 0.1, tolerance = 0.05)
})
