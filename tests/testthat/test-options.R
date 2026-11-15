# resolve_mcmc_args() (R/options.R): run_mcmc()'s options resolved into the
# sampler's argument list, with no sampler run.

options_data <- function(within_host_evenness = NULL) {
  set.seed(3)
  moire::simulate_data(
    coi_rate = 2, num_samples = 12,
    locus_freq_alphas = replicate(3, rep(1, 4), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.1,
    within_host_evenness = within_host_evenness
  )
}

resolve <- function(data, ...) moire:::resolve_mcmc_args(data, seed = 1L, ...)

test_that("defaults come from run_mcmc()'s formals", {
  r <- resolve(options_data())
  expect_equal(r$args$burnin, 1e4)
  expect_equal(r$args$eps_neg_alpha, 10)
  expect_identical(r$changed, "seed")
  expect_identical(r$call_args$seed, 1L)
  expect_identical(r$model$within_host, "related_strains")
  expect_identical(r$model$observation, "binary")
})

test_that("an unknown option is an error", {
  expect_error(resolve(options_data(), burn_in = 10), "unknown option `burn_in`")
})

test_that("each part of the model resolves its own options", {
  data <- options_data()
  r <- resolve(data, num_populations = 3, population_concentration = 2,
               label_gibbs_interval = "auto", population_coi = TRUE)
  expect_identical(r$args$population_concentration, c(2, 2, 2))
  expect_true(r$args$label_gibbs_auto)
  expect_true(r$model$population_coi)
  expect_false(resolve(data, population_coi = FALSE)$args$population_coi)

  r <- resolve(data, pt_chains = 3, pt_grad = 2)
  expect_equal(r$args$pt_chains, c(1, 0.25, 0))
})

test_that("count_observation follows the data's read counts", {
  counts <- options_data(within_host_evenness = 2)
  r <- resolve(counts)
  expect_true(r$args$count_observation)
  expect_identical(r$model$observation, "counts")
  expect_identical(r$args$read_counts, counts$read_counts)
  expect_null(resolve(counts, count_observation = FALSE)$args$read_counts)
  expect_error(
    resolve(options_data(), count_observation = TRUE),
    "needs read counts"
  )
})

test_that("the rules between options are checked before any part resolves", {
  expect_error(
    resolve(options_data(), spatial = TRUE, num_populations = 2),
    "`num_populations` must be 1"
  )
})

test_that("chain_args() adds each independent chain's own fields", {
  r <- resolve(options_data(), num_chains = 3, samples_per_chain = 10)
  args <- moire:::chain_args(r, 2)
  expect_identical(args$chain_number, 2)
  expect_identical(args$seed, r$chain_seeds[[2]])
  expect_true(args$simple_verbose)
  expect_equal(args$samples, 10)
})

test_that("a fit records the sampler arguments it ran with, less the data", {
  data <- options_data(within_host_evenness = 2)
  fit <- moire::run_mcmc(
    data, burnin = 2, samples_per_chain = 2, verbose = FALSE, seed = 1L,
    pt_chains = 2
  )
  r <- resolve(data, burnin = 2, samples_per_chain = 2, verbose = FALSE,
               pt_chains = 2)
  expect_identical(fit$sampler_args, moire:::recorded_sampler_args(r$args))
  expect_false(any(c("data", "read_counts", "sample_ids", "loci") %in%
    names(fit$sampler_args)))
  expect_identical(fit$sampler_args$floor_reads, as.numeric(data$detection_floor$min_reads))
  expect_identical(fit$args$pt_chains, 2)
  expect_identical(fit$sampler_args$pt_chains, c(1, 0))
})

test_that("the spatial surface records its resolved knots and length range", {
  data <- options_data()
  coordinates <- cbind(seq(0, 110, by = 10), 0)
  r <- resolve(data, spatial = TRUE, coordinates = coordinates)
  expect_identical(r$args$knots, coordinates)
  expect_identical(r$args$spatial_length_range, c(10, 110))
  expect_null(r$call_args$knots)
})

test_that("one chain rounds samples_per_chain like several do", {
  r <- resolve(options_data(), samples_per_chain = 10.6)
  expect_equal(moire:::chain_args(r, 1)$samples, 11)
})

test_that("knots placed by k-means follow the run's seed, not the caller's", {
  data <- options_data()
  set.seed(4)
  coordinates <- cbind(runif(12, 0, 100), runif(12, 0, 100))
  place <- function(seed) {
    moire:::resolve_mcmc_args(data, seed = seed, spatial = TRUE,
                              coordinates = coordinates, max_spatial_knots = 4)$args$knots
  }
  set.seed(1)
  first <- place(7L)
  after <- runif(1)
  set.seed(2)
  expect_identical(place(7L), first)
  set.seed(1)
  invisible(place(8L))
  expect_identical(runif(1), after)
})

test_that("clone sharing is one part of the model, with its own options", {
  data <- options_data()
  r <- resolve(data, clone_sharing = TRUE, max_shared_clones = 2)
  expect_true(r$model$clone_sharing)
  expect_identical(r$args$max_shared_clones, 2L)
  expect_true(resolve(data, clone_sharing = TRUE, num_populations = 3)$model$clone_sharing)
  expect_false(resolve(data)$model$clone_sharing)
  expect_error(resolve(data, clone_sharing = NA), "`clone_sharing` must be TRUE or FALSE")
  expect_error(
    resolve(data, clone_sharing = TRUE, max_shared_clones = 0),
    "`max_shared_clones` must be a single positive integer"
  )
  expect_error(
    resolve(data, clone_sharing = TRUE, clone_concentration_rate = -1),
    "`clone_concentration_rate` must be a single positive number"
  )
})

test_that("clone sharing refuses the parts of the model it has not been built for", {
  data <- options_data()
  expect_error(
    resolve(data, clone_sharing = TRUE, co_transmission = TRUE),
    "`clone_sharing = TRUE` cannot be combined with `co_transmission = TRUE`"
  )
  expect_error(
    resolve(data, clone_sharing = TRUE, spatial = TRUE,
            coordinates = cbind(seq(0, 110, by = 10), 0)),
    "`clone_sharing = TRUE` cannot be combined with `spatial = TRUE`"
  )
})

test_that("a clone-sharing option set with clone sharing off warns", {
  data <- options_data()
  expect_warning(
    resolve(data, clone_fill_alpha = 2, founder_mismatch_beta = 9),
    "`clone_fill_alpha`, `founder_mismatch_beta` have no effect without `clone_sharing = TRUE`"
  )
  expect_no_warning(resolve(data, clone_sharing = TRUE, clone_fill_alpha = 2))
})

test_that("the founder mismatch rate's default prior depends on the model, and a given one wins", {
  data <- options_data()
  # Clone sharing alone: mean 0.05, so a clone can hold close relatives.
  alone <- resolve(data, clone_sharing = TRUE)$args
  expect_identical(alone$founder_mismatch_alpha, 1)
  expect_identical(alone$founder_mismatch_beta, 19)
  # With clone families: mean 0.02, relatives belong to families.
  families <- resolve(data, clone_sharing = TRUE, clone_families = TRUE)$args
  expect_identical(families$founder_mismatch_alpha, 1)
  expect_identical(families$founder_mismatch_beta, 49)
  # With the parent law: held near 0, so parents bound a group's alleles.
  parents <- resolve(data, clone_sharing = TRUE, clone_families = TRUE,
                     group_parents = 2)$args
  expect_identical(parents$founder_mismatch_beta, 1e5)
  expect_identical(
    resolve(data, clone_sharing = TRUE, clone_families = TRUE, group_parents = 2,
            founder_mismatch_beta = 49)$args$founder_mismatch_beta,
    49
  )
  given <- resolve(data, clone_sharing = TRUE, founder_mismatch_beta = 49)
  expect_identical(given$args$founder_mismatch_beta, 49)
  expect_true("founder_mismatch_beta" %in% given$changed)
  expect_identical(
    resolve(data, clone_sharing = TRUE, clone_families = TRUE,
            founder_mismatch_alpha = 2, founder_mismatch_beta = 19)$args[
      c("founder_mismatch_alpha", "founder_mismatch_beta")],
    list(founder_mismatch_alpha = 2, founder_mismatch_beta = 19)
  )
  expect_error(resolve(data, clone_sharing = TRUE, founder_mismatch_beta = -1),
               "`founder_mismatch_beta` must be a single positive number")
})

test_that("clone families are their own part of the model, with their own options", {
  data <- options_data()
  r <- resolve(data, clone_sharing = TRUE, clone_families = TRUE)
  expect_true(r$model$clone_families)
  expect_identical(r$args$group_drift_alpha, 2)
  expect_identical(r$args$group_drift_beta, 2)
  expect_identical(r$args$family_join_alpha, 1)
  expect_identical(r$args$family_join_beta, 1)
  expect_identical(r$args$group_drift_max, 0.9)
  expect_identical(r$args$group_drift_min, 0.4)
  expect_identical(
    resolve(data, clone_sharing = TRUE, clone_families = TRUE, group_drift_min = 0L)$args$group_drift_min,
    0
  )
  for (bad in list(-0.1, 0.9, NA, c(0.1, 0.2), "0.4")) {
    expect_error(
      resolve(data, clone_sharing = TRUE, clone_families = TRUE, group_drift_min = bad),
      "`group_drift_min` must be a single number in \\[0, `group_drift_max`\\)"
    )
  }
  expect_error(
    resolve(data, clone_sharing = TRUE, clone_families = TRUE, group_drift_max = 1.2),
    "`group_drift_max` must be a single number in \\(0, 1\\]"
  )
  expect_false(resolve(data, clone_sharing = TRUE)$model$clone_families)
  expect_error(resolve(data, clone_families = NA), "`clone_families` must be TRUE or FALSE")
  expect_error(
    resolve(data, clone_sharing = TRUE, clone_families = TRUE, group_drift_beta = 0),
    "`group_drift_beta` must be a single positive number"
  )
  expect_warning(
    resolve(data, clone_sharing = TRUE, family_join_beta = 2),
    "`family_join_beta` has no effect without `clone_families = TRUE`"
  )
  expect_warning(
    resolve(data, clone_sharing = TRUE, group_drift_max = 0.5),
    "`group_drift_max` has no effect without `clone_families = TRUE`"
  )
  # The star founder law is gone, with its options.
  expect_error(resolve(data, clone_sharing = TRUE, clone_families = TRUE,
                       family_founder_law = "star"),
               "unknown option `family_founder_law`")
})

test_that("clone families need clone sharing, and work with several populations", {
  data <- options_data()
  expect_error(
    resolve(data, clone_families = TRUE),
    "`clone_families = TRUE` needs `clone_sharing = TRUE`"
  )
  r <- resolve(data, clone_sharing = TRUE, clone_families = TRUE, num_populations = 2)
  expect_true(r$model$clone_families)
  expect_identical(r$args$num_populations, 2L)
})

test_that("clone formation takes a fraction of burn-in, and only with clone sharing", {
  data <- options_data()
  expect_identical(resolve(data, clone_sharing = TRUE)$args$clone_formation_fraction, 0.25)
  # Known sites hold nothing unless asked.
  sites <- rep(1:2, 6)
  expect_identical(
    resolve(data, clone_sharing = TRUE, population_labels = sites)$args$clone_formation_fraction,
    0
  )
  expect_identical(
    resolve(data, clone_sharing = TRUE, population_labels = sites,
            clone_formation_fraction = 0.25)$args$clone_formation_fraction,
    0.25
  )
  expect_identical(
    resolve(data, clone_sharing = TRUE, clone_formation_fraction = 0)$args$clone_formation_fraction,
    0
  )
  for (bad in list(1, -0.1, 1.5, NA, c(0.1, 0.2), "a")) {
    expect_error(
      resolve(data, clone_sharing = TRUE, clone_formation_fraction = bad),
      "`clone_formation_fraction` must be a single number in \\[0, 1\\)"
    )
  }
  expect_warning(
    resolve(data, clone_formation_fraction = 0.5),
    "`clone_formation_fraction` has no effect without `clone_sharing = TRUE`"
  )
})

test_that("the kin moves are on with clone sharing, field or not; their shift needs the field", {
  data <- options_data()
  expect_true(resolve(data, clone_sharing = TRUE)$args$kin_table_moves)
  expect_false(resolve(data, clone_sharing = TRUE, kin_table_moves = FALSE)$args$kin_table_moves)
  expect_error(resolve(data, clone_sharing = TRUE, kin_table_moves = NA),
               "`kin_table_moves` must be TRUE or FALSE")
  expect_warning(resolve(data, kin_table_moves = FALSE),
                 "`kin_table_moves` has no effect without `clone_sharing = TRUE`")
  expect_warning(resolve(data, clone_sharing = TRUE, kin_table_shift = 2),
                 "`kin_table_shift` has no effect without `site_field = TRUE`")
})

test_that("the kin moves draw through lists of 20 by default; kin_neighbours sets the length", {
  data <- options_data()
  expect_identical(resolve(data, clone_sharing = TRUE)$args$kin_neighbours, 20L)
  expect_identical(resolve(data, clone_sharing = TRUE, kin_neighbours = 0)$args$kin_neighbours, 0L)
  for (bad in list(-1, 2.5, NA, c(1, 2), "a")) {
    expect_error(resolve(data, clone_sharing = TRUE, kin_neighbours = bad),
                 "`kin_neighbours` must be a single integer, 0 or more")
  }
  expect_warning(resolve(data, kin_neighbours = 5),
                 "`kin_neighbours` has no effect without `clone_sharing = TRUE`")
})
