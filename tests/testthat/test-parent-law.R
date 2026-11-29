# ADR-0017's parent founder law (group_parents): a related group of M
# parent genomes summed out.

# log P(founders) by brute force: every tuple of parent alleles.
brute_parent_mass <- function(table, x, M, eta) {
  p <- table / sum(table)
  tuples <- as.matrix(expand.grid(rep(list(seq_along(p)), M)))
  log(sum(apply(tuples, 1, function(a) {
    prod(p[a]) * prod(vapply(x, function(xi) (1 - eta) * mean(a == xi) + eta * p[xi], 0))
  })))
}

test_that("the parent law's mass is the sum over the parents' alleles", {
  table <- c(0.4, 0.25, 0.2, 0.1, 0.05)
  for (M in 2:3) {
    for (x in list(1L, c(1L, 2L), c(3L, 3L, 3L), c(1L, 2L, 1L, 4L), c(5L, 4L, 3L, 2L, 1L, 1L))) {
      res <- moire:::founder_law_probe(table, x, M, 0.03)
      expect_equal(res$log_mass, brute_parent_mass(table, x, M, 0.03), tolerance = 1e-6)
    }
  }
})

test_that("the parent law's predictive is the ratio of masses and sums to one", {
  table <- c(0.4, 0.25, 0.2, 0.1, 0.05)
  for (M in 2:3) {
    for (x in list(integer(0), 2L, c(1L, 2L, 2L), c(1L, 3L, 4L))) {
      res <- moire:::founder_law_probe(table, x, M, 0.05)
      expect_equal(sum(res$predictive), 1, tolerance = 1e-6)
      ratio <- vapply(seq_along(table), function(a) {
        exp(brute_parent_mass(table, c(x, a), M, 0.05) -
              if (length(x)) brute_parent_mass(table, x, M, 0.05) else 0)
      }, 0)
      expect_equal(res$predictive, ratio, tolerance = 1e-5)
    }
  }
})

# The same with a descent share for each founder (ADR-0017, step 6): its
# chance of being a parent's allele, 1 - eta for every founder above.
# `fresh[i]` is the mass of founder i's allele where its other alleles are
# drawn from: the table's unless given.
brute_share_mass <- function(table, x, M, shares, fresh = (table / sum(table))[x]) {
  p <- table / sum(table)
  tuples <- as.matrix(expand.grid(rep(list(seq_along(p)), M)))
  log(sum(apply(tuples, 1, function(a) {
    prod(p[a]) * prod(vapply(seq_along(x), function(i) {
      shares[i] * mean(a == x[i]) + (1 - shares[i]) * fresh[i]
    }, 0))
  })))
}

test_that("with a descent share a founder the mass is the sum over the parents' alleles", {
  table <- c(0.4, 0.25, 0.2, 0.1, 0.05)
  cases <- list(
    list(x = c(1L, 2L), shares = c(0.5, 0.97)),
    list(x = c(3L, 3L, 3L), shares = c(0.2, 0.97, 0.6)),
    list(x = c(1L, 2L, 1L, 4L), shares = c(0.97, 0.97, 0.05, 0.5)),
    list(x = c(5L, 4L, 3L, 2L, 1L, 1L), shares = c(0.97, 0.3, 0.97, 0.75, 0.97, 0))
  )
  for (M in 2:3) {
    for (case in cases) {
      res <- moire:::founder_law_probe(table, case$x, M, 0.03, shares = case$shares)
      expect_equal(res$log_mass, brute_share_mass(table, case$x, M, case$shares),
                   tolerance = 1e-6)
    }
    # Every share at 1 - eta is the law without shares.
    x <- c(1L, 2L, 1L, 4L)
    expect_equal(moire:::founder_law_probe(table, x, M, 0.03, shares = rep(0.97, 4))$log_mass,
                 moire:::founder_law_probe(table, x, M, 0.03)$log_mass, tolerance = 1e-12)
    # One founder alone is the table's draw at any share.
    expect_equal(moire:::founder_law_probe(table, 3L, M, 0.03, shares = 0.4)$log_mass,
                 log(table[3]), tolerance = 1e-6)
    # A founder of share 0 is a draw from the table, apart from the rest.
    expect_equal(moire:::founder_law_probe(table, c(x, 5L), M, 0.03,
                                           shares = c(rep(0.97, 4), 0))$log_mass,
                 moire:::founder_law_probe(table, x, M, 0.03)$log_mass + log(table[5]),
                 tolerance = 1e-6)
  }
})

test_that("the predictive at a descent share is the ratio of masses with that founder", {
  table <- c(0.4, 0.25, 0.2, 0.1, 0.05)
  for (M in 2:3) {
    x <- c(1L, 3L, 4L)
    shares <- c(0.97, 0.4, 0.97)
    for (share in c(0, 0.3, 0.97, 1)) {
      res <- moire:::founder_law_probe(table, x, M, 0.03, shares = shares, share = share)
      ratio <- vapply(seq_along(table), function(a) {
        exp(brute_share_mass(table, c(x, a), M, c(shares, share)) -
              brute_share_mass(table, x, M, shares))
      }, 0)
      expect_equal(res$share_predictive, ratio, tolerance = 1e-5)
    }
  }
})

test_that("other alleles drawn from another table enter by their own mass", {
  table <- c(0.4, 0.25, 0.2, 0.1, 0.05)
  other <- c(0.1, 0.1, 0.3, 0.3, 0.2)
  for (M in 2:3) {
    for (x in list(4L, c(1L, 4L), c(1L, 2L, 1L, 4L, 5L))) {
      shares <- c(0.5, 0.97, 0.97, 0.3, 0.97)[seq_along(x)]
      # A member's other alleles are the table's, a partial member's `other`'s.
      fresh <- ifelse(shares == 0.97, table[x], other[x])
      res <- moire:::founder_law_probe(table, x, M, 0.03, shares = shares, fresh = fresh)
      # The sum over the parents, for one founder too: its share of the
      # table and the rest of the other table (the law's second version).
      expect_equal(res$log_mass, brute_share_mass(table, x, M, shares, fresh),
                   tolerance = 1e-6)
      expect_equal(res$log_mass_alone, res$log_mass, tolerance = 1e-10)
      # One more founder at share 0.4, its other alleles from `other`.
      more <- moire:::founder_law_probe(table, x, M, 0.03, shares = shares, fresh = fresh,
                                        share = 0.4, share_fresh = other)
      ratio <- vapply(seq_along(table), function(a) {
        exp(brute_share_mass(table, c(x, a), M, c(shares, 0.4), c(fresh, other[a])) -
              brute_share_mass(table, x, M, shares, fresh))
      }, 0)
      expect_equal(more$share_predictive, ratio, tolerance = 1e-5)
    }
  }
})

test_that("two founders under the parents are the urn's pair at its theta", {
  table <- c(0.5, 0.3, 0.2)
  for (M in 2:3) {
    parents <- moire:::founder_law_probe(table, c(1L, 1L), M, 0.02)
    urn_drift <- 1 / (1 + parents$theta)
    for (x in list(c(1L, 1L), c(1L, 2L), c(3L, 3L))) {
      expect_equal(moire:::founder_law_probe(table, x, M, 0.02)$log_mass,
                   moire:::founder_law_probe(table, x, 0, 0, drift = urn_drift)$log_mass,
                   tolerance = 1e-5)
    }
  }
})

test_that("a group showing more alleles than parents pays for each", {
  table <- rep(0.1, 10)
  spread <- c(1:6, 1:6)
  pair <- rep(1:2, 6)
  two <- moire:::founder_law_probe(table, spread, 2, 0.02)$log_mass
  urn <- moire:::founder_law_probe(table, spread, 0, 0, drift = 0.4)$log_mass
  unrelated <- sum(log(table[spread]))
  expect_lt(two, unrelated - 10)
  expect_gt(urn, two + 10)
  expect_gt(moire:::founder_law_probe(table, pair, 2, 0.02)$log_mass,
            sum(log(table[pair])) + 10)
})

parent_data <- function(clone_sharing_fraction = 0) {
  set.seed(4)
  moire::simulate_data(
    coi_rate = 1.5, num_samples = 20,
    locus_freq_alphas = replicate(8, rep(1, 5), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.05,
    clone_sharing_fraction = clone_sharing_fraction, clone_concentration = 2
  )
}
resolve <- function(data, ...) moire:::resolve_mcmc_args(data, seed = 1L, ...)

test_that("group_parents is checked and needs one population or known sites", {
  data <- parent_data()
  r <- resolve(data, clone_sharing = TRUE, clone_families = TRUE)
  expect_identical(r$args$group_parents, 2L)
  expect_identical(r$model$group_parents, 2L)
  expect_identical(r$args$parent_mismatch_rate, 0.02)
  r0 <- resolve(data, clone_sharing = TRUE, clone_families = TRUE, group_parents = 0)
  expect_identical(r0$args$group_parents, 0L)
  expect_error(resolve(data, clone_sharing = TRUE, clone_families = TRUE, group_parents = 1),
               "`group_parents` must be 0 \\(the urn\\), 2 or 3")
  expect_error(resolve(data, clone_sharing = TRUE, clone_families = TRUE,
                       group_parents = 2, num_populations = 3),
               "`group_parents` needs `num_populations = 1` or `population_labels`")
  expect_error(resolve(data, clone_sharing = TRUE, clone_families = TRUE, group_parents = 3),
               "`group_parents = 3` needs `population_labels`")
  expect_error(resolve(data, clone_sharing = TRUE, clone_families = TRUE,
                       group_parents = 2, parent_mismatch_rate = 0),
               "`parent_mismatch_rate` must be a single number in \\(0, 1\\)")
  expect_warning(resolve(data, clone_sharing = TRUE, group_parents = 0),
                 "`group_parents` has no effect without `clone_families = TRUE`")
})

test_that("descent_share is checked and needs the parent law", {
  data <- parent_data()
  # On by default with the parent law, off with the urn and where asked.
  r <- resolve(data, clone_sharing = TRUE, clone_families = TRUE)
  expect_true(r$args$descent_share)
  expect_true(r$model$descent_share)
  r0 <- resolve(data, clone_sharing = TRUE, clone_families = TRUE, group_parents = 0)
  expect_false(r0$args$descent_share)
  r <- resolve(data, clone_sharing = TRUE, clone_families = TRUE, group_parents = 2,
               descent_share = FALSE)
  expect_false(r$args$descent_share)
  expect_false(r$model$descent_share)
  expect_identical(c(r$args$descent_share_alpha, r$args$descent_share_beta), c(1, 9))
  expect_identical(r$args$descent_share_levels, 9L)
  expect_error(resolve(data, clone_sharing = TRUE, clone_families = TRUE,
                       group_parents = 2, descent_share = TRUE, descent_share_levels = 0),
               "`descent_share_levels` must be a single integer from 1 to 99")
  expect_error(resolve(data, clone_sharing = TRUE, clone_families = TRUE,
                       group_parents = 0, descent_share = TRUE),
               "`descent_share` needs `group_parents` 2 or 3")
  expect_error(resolve(data, clone_sharing = TRUE, clone_families = TRUE,
                       group_parents = 2, descent_share = TRUE, descent_share_beta = 0),
               "descent_share_beta")
})

test_that("a fit with descent shares records each clone's share", {
  data <- parent_data(clone_sharing_fraction = 0.6)
  fit <- moire::run_mcmc(
    data, clone_sharing = TRUE, clone_families = TRUE, group_parents = 2,
    descent_share = TRUE, descent_share_beta = 1,
    burnin = 50, samples_per_chain = 50, verbose = FALSE, seed = 3L
  )
  chain <- fit$chains[[1]]
  expect_length(chain$clone_descent_share, length(chain$clone_family))
  expect_identical(lengths(chain$clone_descent_share), lengths(chain$clone_family))
  shares <- unlist(chain$clone_descent_share)
  # A member's share (one less the parent mismatch rate) or a level's.
  member <- abs(shares - 0.98) < 1e-6
  expect_true(all(member | abs(shares * 10 - round(shares * 10)) < 1e-9))
  expect_true(any(!member))
  expect_true(all(chain$partial_member_rate > 0 & chain$partial_member_rate < 1))
  # Each clone's partial flag agrees with its share.
  partial <- unlist(chain$clone_partial)
  expect_identical(lengths(chain$clone_partial), lengths(chain$clone_family))
  expect_identical(partial == 1L, !member)
  expect_true(all(is.finite(chain$llik_sample)))
  # Off, a fit has neither field.
  off <- moire::run_mcmc(
    data, clone_sharing = TRUE, clone_families = TRUE, group_parents = 2,
    descent_share = FALSE,
    burnin = 20, samples_per_chain = 20, verbose = FALSE, seed = 3L
  )
  expect_null(off$chains[[1]]$clone_descent_share)
  expect_null(off$chains[[1]]$clone_partial)
})

test_that("a member is told by its partial flag, not its recorded share", {
  # At a parent mismatch rate the float rounds (0.05), a member's recorded
  # share is not 1 - 0.05 in double precision (model review, H1).
  data <- parent_data(clone_sharing_fraction = 0.6)
  fit <- moire::run_mcmc(
    data, clone_sharing = TRUE, clone_families = TRUE, group_parents = 2,
    descent_share = TRUE, parent_mismatch_rate = 0.05,
    burnin = 50, samples_per_chain = 20, verbose = FALSE, seed = 3L
  )
  chain <- fit$chains[[1]]
  shares <- unlist(chain$clone_descent_share)
  partial <- unlist(chain$clone_partial)
  expect_true(any(partial == 0L))
  expect_true(all(shares[partial == 0L] < 0.95))
  expect_true(all(abs(shares[partial == 0L] - 0.95) < 1e-6))
})

test_that("three parents read no parent likeness", {
  table <- c(0.4, 0.25, 0.2, 0.1, 0.05)
  x <- c(1L, 2L, 1L, 4L)
  expect_identical(moire:::founder_law_probe(table, x, 3L, 0.03, likeness = 0.6),
                   moire:::founder_law_probe(table, x, 3L, 0.03))
  expect_false(identical(moire:::founder_law_probe(table, x, 2L, 0.03, likeness = 0.6)$log_mass,
                         moire:::founder_law_probe(table, x, 2L, 0.03)$log_mass))
})

test_that("parent likeness is checked and recorded with two parents only", {
  data <- parent_data(clone_sharing_fraction = 0.6)
  r <- resolve(data, clone_sharing = TRUE, clone_families = TRUE, group_parents = 2,
               parent_likeness_alpha = 2)
  expect_identical(c(r$args$parent_likeness_alpha, r$args$parent_likeness_beta), c(2, 1))
  expect_error(resolve(data, clone_sharing = TRUE, clone_families = TRUE, group_parents = 2,
                       parent_likeness_beta = 0), "parent_likeness_beta")
  expect_warning(resolve(data, clone_sharing = TRUE, parent_likeness_alpha = 2),
                 "`parent_likeness_alpha` has no effect without `clone_families = TRUE`")
  fit <- moire::run_mcmc(
    data, clone_sharing = TRUE, clone_families = TRUE, group_parents = 2,
    burnin = 50, samples_per_chain = 50, verbose = FALSE, seed = 3L
  )
  chain <- fit$chains[[1]]
  expect_identical(lengths(chain$clone_parent_likeness), lengths(chain$clone_family))
  h <- unlist(chain$clone_parent_likeness)
  expect_true(all(h > 0 & h < 1))
  # One h per group at each step.
  for (t in seq_along(chain$clone_family)) {
    by_group <- tapply(chain$clone_parent_likeness[[t]], chain$clone_family[[t]],
                       function(v) length(unique(v)))
    expect_true(all(by_group == 1))
  }
  urn <- moire::run_mcmc(
    data, clone_sharing = TRUE, clone_families = TRUE, group_parents = 0L,
    burnin = 20, samples_per_chain = 20, verbose = FALSE, seed = 3L
  )
  expect_null(urn$chains[[1]]$clone_parent_likeness)
})

test_that("a fit with two parents runs and reports no group drift", {
  data <- parent_data(clone_sharing_fraction = 0.6)
  fit <- moire::run_mcmc(
    data, clone_sharing = TRUE, clone_families = TRUE, group_parents = 2,
    burnin = 50, samples_per_chain = 50, verbose = FALSE, seed = 3L
  )
  expect_identical(fit$model$group_parents, 2L)
  params <- moire::summarize_fit(fit)$parameters
  expect_false("group_drift" %in% params$parameter)
  expect_true(all(is.finite(fit$chains[[1]]$llik)))
  pairs <- moire::summarize_shared_clones(fit)$pairs
  expect_true(all(pairs$post_related >= 0 & pairs$post_related <= 1))
})
