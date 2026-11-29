# outcross (ADR-0017, step 8): two or more partial members of one related
# group that share one outsider parent and one side of the group's parents.
# The law's sum is in test-outcross-law.R and the cached state in
# test-move-state.R and test-site-field.R.

outcross_data <- function(num_samples = 30) {
  set.seed(1)
  moire::simulate_data(
    coi_rate = 2, num_samples = num_samples,
    locus_freq_alphas = replicate(6, rep(1, 5), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.1,
    clone_sharing_fraction = 0.8, clone_concentration = 2,
    clone_families = TRUE, group_drift = 0.6, family_joining_rate = 2 / 3
  )
}

test_that("outcross's options are checked", {
  data <- outcross_data()
  resolve <- function(...) {
    moire:::resolve_mcmc_args(data, seed = 1L, clone_sharing = TRUE, ...)
  }
  on <- resolve(clone_families = TRUE, group_parents = 2L, outcross = TRUE)
  expect_true(on$model$outcross)
  expect_true(on$args$outcross)
  expect_identical(on$args$outcross_concentration, 9)
  expect_false(resolve(clone_families = TRUE, group_parents = 2L)$model$outcross)
  expect_error(resolve(clone_families = TRUE, group_parents = 2L,
                       descent_share = FALSE, outcross = TRUE),
               "`outcross` needs `descent_share`")
  # The urn has no descent shares.
  expect_error(resolve(clone_families = TRUE, group_parents = 0L, outcross = TRUE),
               "`outcross` needs `descent_share`")
  expect_error(resolve(clone_families = TRUE, group_parents = 2L, outcross = NA),
               "outcross")
  for (bad in list(0, -1, NA, c(1, 2))) {
    expect_error(resolve(clone_families = TRUE, group_parents = 2L, outcross = TRUE,
                         outcross_concentration = bad),
                 "`outcross_concentration` must be a single positive number")
  }
  expect_warning(resolve(outcross = TRUE), "`outcross` has no effect without")
})

# Partial members made likely and a small concentration, so that outcrosses
# form in a short fit.
outcross_fit <- function(data, ...) {
  moire::run_mcmc(
    data, verbose = FALSE, burnin = 150, samples_per_chain = 100, pt_chains = 1,
    seed = 3L, clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
    max_coi = 8, descent_share_beta = 1, outcross = TRUE, ...
  )
}

test_that("a fit records each clone's outcross beside its descent share", {
  fit <- outcross_fit(outcross_data(), outcross_concentration = 0.3)
  chain <- fit$chains[[1]]
  expect_true(fit$model$outcross)
  expect_length(chain$clone_outcross, length(chain$clone_family))
  member <- 1 - 0.02
  in_outcross <- 0
  for (t in seq_along(chain$clone_outcross)) {
    ids <- chain$clone_outcross[[t]]
    shares <- chain$clone_descent_share[[t]]
    family <- chain$clone_family[[t]]
    expect_identical(length(ids), length(family))
    expect_identical(length(ids), length(shares))
    crossed <- ids > 0
    in_outcross <- in_outcross + sum(crossed)
    # A clone of an outcross is a partial member, recorded at half a
    # member's share.
    expect_equal(shares[crossed], rep(member / 2, sum(crossed)))
    expect_true(all(shares[crossed] < member))
    # Outcrosses are numbered 1, 2, ... at each step, each of two or more
    # clones of one related group.
    expect_identical(sort(unique(ids[crossed])), seq_len(length(unique(ids[crossed]))))
    for (s in unique(ids[crossed])) {
      expect_gte(sum(ids == s), 2L)
      expect_length(unique(family[ids == s]), 1L)
    }
  }
  expect_gt(in_outcross, 0)
})

test_that("a fit without outcross records none", {
  fit <- moire::run_mcmc(
    outcross_data(), verbose = FALSE, burnin = 20, samples_per_chain = 5,
    pt_chains = 1, seed = 3L, clone_sharing = TRUE, clone_families = TRUE,
    group_parents = 2L, max_coi = 8
  )
  expect_false(fit$model$outcross)
  expect_null(fit$chains[[1]]$clone_outcross)
})

# With no data the chain draws from the prior, under which two partial
# members of one group share an outsider with chance 1 / (1 + theta), the
# Chinese restaurant process's, whatever else the group holds. At theta = 1
# that is a half; dropping the factor theta / (theta + n) from the family
# step's options for a partial member alone moved it to 0.39 on these
# draws, about five standard errors.
test_that("two partial members of a group share an outsider as the prior has it", {
  set.seed(1)
  data <- moire::simulate_data(
    coi_rate = 2, num_samples = 20,
    locus_freq_alphas = replicate(3, rep(1, 4), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.1,
    clone_sharing_fraction = 0.8, clone_concentration = 2
  )
  missing <- matrix(TRUE, nrow = length(data$loci), ncol = length(data$sample_ids))
  fit <- moire::run_mcmc(
    data, is_missing = missing, verbose = FALSE, burnin = 200,
    samples_per_chain = 4000, pt_chains = 1, seed = 2L, clone_sharing = TRUE,
    clone_families = TRUE, group_parents = 2L, max_coi = 6,
    descent_share_alpha = 1, descent_share_beta = 1, outcross = TRUE,
    outcross_concentration = 1, clone_formation_fraction = 0
  )
  chain <- fit$chains[[1]]
  member <- 1 - 0.02
  same <- logical(0)
  for (t in seq_along(chain$clone_outcross)) {
    family <- chain$clone_family[[t]]
    ids <- chain$clone_outcross[[t]]
    partial <- abs(chain$clone_descent_share[[t]] - member) > 1e-9
    for (g in unique(family[partial])) {
      two <- which(family == g & partial)
      if (length(two) == 2) same <- c(same, ids[two[1]] > 0 && ids[two[1]] == ids[two[2]])
    }
  }
  # About 1,900 pairs in runs of two steps: a standard error near 0.016.
  expect_gt(length(same), 1000)
  expect_lt(abs(mean(same) - 0.5), 0.06)
})
