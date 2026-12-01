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
    resolve(options_data(), co_transmission = TRUE, allow_relatedness = FALSE),
    "`allow_relatedness` cannot be FALSE"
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

test_that("one chain rounds samples_per_chain like several do", {
  r <- resolve(options_data(), samples_per_chain = 10.6)
  expect_equal(moire:::chain_args(r, 1)$samples, 11)
})

test_that("Paper 1 multi-site related-group defaults resolve cleanly from 3 arguments", {
  data <- options_data()
  sites <- rep(c("a", "b"), each = 6)
  coords <- cbind(c(0, 10), c(0, 0))
  rownames(coords) <- c("a", "b")
  r <- resolve(data, population_labels = sites, site_coordinates = coords,
               clone_families = TRUE)
  expect_true(r$model$clone_sharing)
  expect_true(r$model$clone_families)
  expect_identical(r$model$group_parents, 2L)
  expect_true(r$model$free_origin)
  expect_true(r$model$descent_share)
  expect_true(r$args$parent_sides)
  expect_true(r$model$site_field)
  expect_identical(r$args$founder_mismatch_beta, 1e5)
  expect_identical(r$args$max_shared_clones, 4L)
  expect_identical(r$args$r_beta, 3)
  expect_identical(r$args$clone_formation_fraction, 0)
  # Without site_coordinates: F-model with free_origin and two-parent groups.
  rf <- resolve(data, population_labels = sites, clone_families = TRUE)
  expect_false(rf$model$site_field)
  expect_true(rf$model$free_origin)
  expect_identical(rf$model$group_parents, 2L)
  # Single site in population_labels: free_origin stays FALSE.
  r1 <- resolve(data, population_labels = rep("a", 12), clone_families = TRUE)
  expect_false(r1$model$free_origin)
  # Unused clone-family options warn without failing cross-option checks.
  expect_warning(
    ru <- resolve(data, clone_families = FALSE, group_parents = 0L, descent_share = TRUE),
    "`group_parents`, `descent_share` have no effect without `clone_families = TRUE`"
  )
  expect_false(ru$model$clone_families)
})

test_that("clone sharing is one part of the model, with its own options", {
  data <- options_data()
  r <- resolve(data, clone_sharing = TRUE, max_shared_clones = 2)
  expect_true(r$model$clone_sharing)
  expect_identical(r$args$max_shared_clones, 2L)
  expect_identical(resolve(data, clone_sharing = TRUE)$args$max_shared_clones, 4L)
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
  # With legacy urn clone families (group_parents = 0): mean 0.02.
  families <- resolve(data, clone_sharing = TRUE, clone_families = TRUE,
                      group_parents = 0)$args
  expect_identical(families$founder_mismatch_alpha, 1)
  expect_identical(families$founder_mismatch_beta, 49)
  # With the default parent law (group_parents = 2): held near 0.
  parents <- resolve(data, clone_families = TRUE)$args
  expect_identical(parents$founder_mismatch_beta, 1e5)
  expect_identical(
    resolve(data, clone_families = TRUE, group_parents = 2,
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

test_that("clone families auto-enable clone sharing and guard unlabelled K > 1", {
  data <- options_data()
  expect_true(resolve(data, clone_families = TRUE)$model$clone_sharing)
  expect_error(
    resolve(data, clone_families = TRUE, clone_sharing = FALSE),
    "`clone_families = TRUE` needs `clone_sharing = TRUE`"
  )
  expect_error(
    resolve(data, clone_families = TRUE, num_populations = 2),
    "`group_parents` needs `num_populations = 1` or `population_labels`"
  )
  r <- resolve(data, clone_sharing = TRUE, clone_families = TRUE,
               group_parents = 0L, num_populations = 2)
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

test_that("the kin moves draw uniformly by default; kin_neighbours sets the list length", {
  data <- options_data()
  expect_identical(resolve(data, clone_sharing = TRUE)$args$kin_neighbours, 0L)
  expect_identical(resolve(data, clone_sharing = TRUE, kin_neighbours = 20)$args$kin_neighbours, 20L)
  for (bad in list(-1, 2.5, NA, c(1, 2), "a")) {
    expect_error(resolve(data, clone_sharing = TRUE, kin_neighbours = bad),
                 "`kin_neighbours` must be a single integer, 0 or more")
  }
  expect_warning(resolve(data, kin_neighbours = 5),
                 "`kin_neighbours` has no effect without `clone_sharing = TRUE`")
})

test_that("Paper 1 3-arg resolution matches the explicit 14-arg specification", {
  data <- options_data()
  sites <- rep(c("a", "b"), each = 6)
  coords <- cbind(c(0, 10), c(0, 0))
  rownames(coords) <- c("a", "b")
  short <- moire:::resolve_mcmc_args(
    data, is_missing = data$is_missing, population_labels = sites,
    site_coordinates = coords, clone_families = TRUE, seed = 1L
  )
  explicit <- moire:::resolve_mcmc_args(
    data, is_missing = data$is_missing, r_alpha = 1, r_beta = 3,
    clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
    founder_mismatch_beta = 1e5, free_origin = TRUE,
    population_labels = sites, site_field = TRUE, site_coordinates = coords,
    kin_table_moves = TRUE, kin_table_shift = 0, clone_formation_fraction = 0,
    descent_share = TRUE, seed = 1L
  )
  expect_identical(short$args, explicit$args)
  expect_identical(short$model, explicit$model)
})

test_that("shape-determining scalar options fail cleanly before downstream stages read them", {
  data <- options_data()
  sites <- rep(c("a", "b"), each = 6)
  coords <- cbind(c(0, 10), c(0, 0))
  rownames(coords) <- c("a", "b")
  for (bad in list(1, 2.5, "two", NA, c(2, 3), TRUE)) {
    expect_no_warning(expect_error(
      resolve(data, population_labels = sites, clone_families = TRUE,
              group_parents = bad),
      "`group_parents` must be 0 \\(the urn\\), 2 or 3"
    ))
  }
  for (bad in list(-1, "bad", NA, Inf, c(0, 1), NULL)) {
    expect_no_warning(expect_error(
      resolve(data, population_labels = sites, site_field = TRUE,
              site_coordinates = coords, clone_families = TRUE,
              kin_table_shift = bad),
      "`kin_table_shift` must be a single number, 0 or more"
    ))
  }
})

test_that("incompatible active options error before emitting unused-option warnings", {
  data <- options_data()
  sites <- rep(c("a", "b"), each = 6)
  coords <- cbind(c(0, 10), c(0, 0))
  rownames(coords) <- c("a", "b")
  # Each call also sets an unused option (`omega_alpha` or `drift_beta`) that
  # would warn if unused-option checks ran before incompatibility rules.
  expect_no_warning(expect_error(
    resolve(data, clone_families = TRUE, num_populations = 2,
            group_parents = 2L, omega_alpha = 2),
    "`group_parents` needs `num_populations = 1` or `population_labels`"
  ))
  expect_no_warning(expect_error(
    resolve(data, clone_families = TRUE, group_parents = 3L, omega_alpha = 2),
    "`group_parents = 3` needs `population_labels`"
  ))
  expect_no_warning(expect_error(
    resolve(data, clone_families = TRUE, group_parents = 0L,
            descent_share = TRUE, omega_alpha = 2),
    "`descent_share` needs `group_parents` 2 or 3"
  ))
  expect_no_warning(expect_error(
    resolve(data, clone_families = TRUE, group_parents = 2L,
            descent_share = FALSE, outcross = TRUE, omega_alpha = 2),
    "`outcross` needs `descent_share`"
  ))
  expect_no_warning(expect_error(
    resolve(data, clone_families = TRUE, group_parents = 2L,
            free_origin = TRUE, drift_beta = 3),
    "`free_origin` needs `population_labels` and `group_parents` 2 or 3"
  ))
  expect_no_warning(expect_error(
    resolve(data, population_labels = sites, clone_families = TRUE,
            group_parents = 3L, parent_sides = TRUE, omega_alpha = 2),
    "`parent_sides` needs `group_parents = 2`"
  ))
  expect_no_warning(expect_error(
    resolve(data, population_labels = sites, site_field = TRUE,
            site_coordinates = coords, clone_families = TRUE,
            descent_share = TRUE, kin_table_shift = 2, omega_alpha = 2),
    "`descent_share` needs `kin_table_shift = 0`"
  ))
  expect_no_warning(expect_error(
    resolve(data, site_field = TRUE, site_coordinates = coords, drift_beta = 3),
    "`site_field` needs `population_labels` with two or more sites"
  ))
})

test_that("unused options for inactive layers still warn without erroring", {
  data <- options_data()
  sites <- rep(c("a", "b"), each = 6)
  coords <- cbind(c(0, 10), c(0, 0))
  rownames(coords) <- c("a", "b")
  expect_warning(
    r1 <- resolve(data, clone_families = FALSE, group_parents = 0L,
                  descent_share = TRUE, outcross = TRUE,
                  free_origin = TRUE, parent_sides = TRUE),
    "have no effect without `clone_families = TRUE`"
  )
  expect_false(r1$model$clone_families)
  expect_false(r1$model$descent_share)
  expect_false(r1$model$outcross)
  expect_false(r1$model$free_origin)
  expect_false(r1$args$descent_share)
  expect_false(r1$args$outcross)
  expect_false(r1$args$free_origin)
  expect_false(r1$args$parent_sides)

  # Passing free_origin = TRUE with clone_families = FALSE must not bypass
  # cross-site checks on initial_clones or leak free_origin into sampler_args.
  expect_warning(
    expect_error(
      resolve(data, population_labels = sites, clone_sharing = TRUE,
              clone_families = FALSE, free_origin = TRUE,
              initial_clones = rep(1L, 12)),
      "`initial_clones` puts samples at different sites in one clone; that needs `free_origin = TRUE`"
    ),
    "`free_origin` has no effect without `clone_families = TRUE`"
  )

  expect_warning(
    r2 <- resolve(data, clone_families = TRUE, site_field = FALSE,
                  kin_table_shift = 2),
    "`kin_table_shift` has no effect without `site_field = TRUE`"
  )
  expect_false(r2$model$site_field)
  expect_true(r2$model$descent_share)

  expect_warning(
    r3 <- resolve(data, population_labels = sites, site_field = TRUE,
                  site_coordinates = coords, clone_families = FALSE,
                  descent_share = TRUE, kin_table_shift = 2),
    "`descent_share` has no effect without `clone_families = TRUE`"
  )
  expect_true(r3$model$site_field)
  expect_false(r3$model$clone_families)
})

test_that("thin and window are validated in option_layers$run$resolve", {
  data <- options_data()

  # Default: thin = 1L, window = NULL (no Window canonicalization).
  r_def <- resolve(data)
  expect_identical(r_def$args$thin, 1L)
  expect_null(r_def$args$window)

  # Valid positive integer thin and positive multiple window.
  r_ok <- resolve(data, thin = 2, window = 6)
  expect_identical(r_ok$args$thin, 2L)
  expect_identical(r_ok$args$window, 6L)

  # Invalid thin values error naming thin.
  for (bad_thin in list(0, -1, 1.5, NA, Inf, "2", "abc", c(1, 2), NULL)) {
    expect_no_warning(expect_error(
      resolve(data, thin = bad_thin),
      "`thin` must be a single positive integer"
    ))
  }

  # Invalid window values error naming window.
  for (bad_win in list(0, -4, 2.5, NA, Inf, "6", c(4, 8))) {
    expect_no_warning(expect_error(
      resolve(data, window = bad_win),
      "`window` must be a single positive integer"
    ))
  }

  # window not a multiple of thin errors naming both window and thin.
  expect_error(
    resolve(data, window = 5, thin = 2),
    "`window`.*`thin`"
  )
  expect_error(
    moire::run_mcmc(data, window = 5, thin = 2, burnin = 4, samples_per_chain = 4,
                    verbose = FALSE, seed = 1L),
    "`window`.*`thin`"
  )
})

test_that("freq_sampler defaults to nuts, falls back implicitly, and validates rules", {
  data <- options_data()
  r_def <- resolve(data)
  expect_identical(r_def$args$freq_sampler, "nuts")
  expect_true(r_def$args$freq_use_nuts)

  r_salt <- resolve(data, freq_sampler = "salt")
  expect_identical(r_salt$args$freq_sampler, "salt")
  expect_false(r_salt$args$freq_use_nuts)

  for (bad in list("hmc", "", NA_character_, 1L, c("salt", "nuts"), NULL)) {
    expect_error(
      resolve(data, freq_sampler = bad),
      '`freq_sampler` must be "salt" or "nuts"'
    )
  }

  sites <- rep(c("a", "b"), each = 6)
  coords <- cbind(c(0, 10), c(0, 0))
  rownames(coords) <- c("a", "b")

  # site_field = TRUE with omitted freq_sampler works with zero error/warning
  # and disables F-model NUTS cleanly while activating site-field NUTS.
  expect_no_warning(
    r_sf <- resolve(data, population_labels = sites, site_coordinates = coords)
  )
  expect_identical(r_sf$args$freq_sampler, "salt")
  expect_false(r_sf$args$freq_use_nuts)
  expect_identical(r_sf$args$site_field_sampler, "nuts")
  expect_true(r_sf$args$site_field_use_nuts)

  # Explicit freq_sampler = "nuts" with site_field = TRUE still errors.
  expect_error(
    resolve(data, population_labels = sites, site_coordinates = coords,
            freq_sampler = "nuts"),
    '`freq_sampler = "nuts"` cannot be combined with `site_field = TRUE`'
  )
  # Explicit freq_sampler = "salt" with site_field = TRUE warns (away from default).
  expect_warning(
    r_sf_salt <- resolve(data, population_labels = sites, site_coordinates = coords,
                         freq_sampler = "salt"),
    "`freq_sampler` has no effect"
  )
  expect_false(r_sf_salt$args$freq_use_nuts)

  # Fixed site_freqs: omitting freq_sampler has no warning and disables NUTS;
  # explicit freq_sampler = "salt" (away from default) warns.
  sf <- replicate(2, replicate(3, rep(0.25, 4), simplify = FALSE), simplify = FALSE)
  expect_no_warning(
    r_fixed_def <- resolve(data, population_labels = sites, site_freqs = sf)
  )
  expect_false(r_fixed_def$args$freq_use_nuts)
  expect_warning(
    r_fixed_salt <- resolve(data, population_labels = sites, site_freqs = sf,
                            freq_sampler = "salt"),
    "`freq_sampler` has no effect"
  )
  expect_false(r_fixed_salt$args$freq_use_nuts)

  # marginalize_latents = TRUE with omitted samplers falls back silently to
  # "salt" / "rw" with zero error/warning.
  expect_no_warning(
    r_marg <- resolve(data, marginalize_latents = TRUE)
  )
  expect_identical(r_marg$args$freq_sampler, "salt")
  expect_false(r_marg$args$freq_use_nuts)

  expect_no_warning(
    r_marg_sf <- resolve(data, population_labels = sites, site_coordinates = coords,
                         marginalize_latents = TRUE)
  )
  expect_identical(r_marg_sf$args$freq_sampler, "salt")
  expect_false(r_marg_sf$args$freq_use_nuts)
  expect_identical(r_marg_sf$args$site_field_sampler, "rw")
  expect_false(r_marg_sf$args$site_field_use_nuts)

  # Explicit "nuts" alongside marginalize_latents = TRUE still errors.
  expect_error(
    resolve(data, marginalize_latents = TRUE, freq_sampler = "nuts"),
    '`marginalize_latents = TRUE` cannot be combined with `freq_sampler = "nuts"`'
  )
  expect_error(
    resolve(data, population_labels = sites, site_coordinates = coords,
            marginalize_latents = TRUE, site_field_sampler = "nuts"),
    '`marginalize_latents = TRUE` cannot be combined with `site_field_sampler = "nuts"`'
  )
})
