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
  expect_identical(r$args$group_parents, 0L)
  expect_identical(r$args$parent_mismatch_rate, 0.02)
  r <- resolve(data, clone_sharing = TRUE, clone_families = TRUE, group_parents = 2)
  expect_identical(r$args$group_parents, 2L)
  expect_identical(r$model$group_parents, 2L)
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
  expect_warning(resolve(data, clone_sharing = TRUE, group_parents = 2),
                 "`group_parents` has no effect without `clone_families = TRUE`")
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
