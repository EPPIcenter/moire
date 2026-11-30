# A fit records the model it ran with (fit$model), resolved. Fits saved
# before that have it read from the fields each option adds; the two have to
# agree, or old and new fits would summarise differently.

model_sim <- function(within_host_evenness = NULL) {
  set.seed(2)
  moire::simulate_data(
    coi_rate = 2, num_samples = 12,
    locus_freq_alphas = replicate(4, rep(1, 5), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.1,
    co_transmission_fraction = 0.4,
    within_host_evenness = within_host_evenness
  )
}

model_fit <- function(data, ...) {
  moire::run_mcmc(
    data, burnin = 5, samples_per_chain = 5, pt_chains = 1,
    seed = 8L, verbose = FALSE, ...
  )
}

test_that("a fit's model resolves every option", {
  fit <- model_fit(model_sim(), num_populations = 2, co_transmission = TRUE,
                   population_coi = TRUE, label_gibbs_interval = 4)
  model <- fit$model
  expect_equal(model$within_host, "co_transmission")
  expect_equal(model$observation, "binary")
  expect_identical(model$num_populations, 2L)
  expect_true(model$population_coi)
  expect_identical(model$label_gibbs_interval, 4L)

  # Asked for, but with one population there is nothing per population.
  expect_warning(
    single <- model_fit(model_sim(), population_coi = TRUE, allow_relatedness = FALSE),
    "`population_coi` has no effect"
  )
  expect_false(single$model$population_coi)
  expect_equal(single$model$within_host, "independent_strains")

  # count_observation = NULL resolves from the data.
  counts <- model_fit(model_sim(within_host_evenness = 2))
  expect_null(counts$args$count_observation)
  expect_equal(counts$model$observation, "counts")
})

test_that("a fit is read only through the fields this version writes", {
  fit <- model_fit(model_sim())
  saved <- unclass(fit)
  expect_error(moire:::fit_model(saved), "not a fit from this version")
  saved <- fit
  saved$model <- NULL
  expect_error(moire::summarize_effective_coi(saved), "not a fit from this version")
})

test_that("relabelling permutes the per-population COI rate with the labels", {
  chain <- list(
    population_labels = list(c(2L, 1L), c(2L, 1L)),
    population_membership = list(
      list(c(0.2, 0.8), c(0.8, 0.2)),
      list(c(0.2, 0.8), c(0.8, 0.2))
    ),
    population_weights = list(c(0.2, 0.8), c(0.8, 0.2)),
    population_drift = list(c(0.1, 0.3), c(0.4, 0.5)),
    lam_coi = list(c(1, 1), c(5, 5)),
    mean_coi = list(c(1.6, 1.6), c(5.03, 5.03)),
    allele_freqs = lapply(1:2, function(k) list(lapply(1:2, function(t) c(k, t))))
  )
  model <- list(within_host = "related_strains", population_coi = TRUE)
  aligned <- moire:::relabel_chain(chain, pivot = c(1L, 1L), num_populations = 2,
                                   model = model)
  expect_equal(aligned$lam_coi[[1]][1], 5)
  expect_equal(aligned$mean_coi[[2]][1], 1.6)
  expect_equal(aligned$allele_freqs[[1]][[1]][[1]], c(2, 1))
  expect_equal(aligned$population_weights[[1]], c(0.8, 0.2))
})

test_that("an option set for a part of the model that is off warns", {
  data <- model_sim()
  expect_warning(
    probe_args(data, drift_beta = 3, omega_alpha = 2),
    "`drift_beta` has no effect without `num_populations` > 1"
  )
  expect_warning(
    probe_args(data, co_transmission = TRUE, r_alpha = 2, psi_alpha = 3),
    "`r_alpha` has no effect without the related-strains model"
  )
  expect_warning(
    probe_args(data, detection_reads = 5, site_field_length_range = c(1, 50)),
    "`site_field_length_range` has no effect without `site_field = TRUE`"
  )
  # Set, but to the default, or in the part of the model that is on.
  expect_no_warning(probe_args(data, hierarchical_drift = TRUE, split_merge_interval = 1L))
  expect_no_warning(probe_args(data, num_populations = 2, drift_beta = 3))
  expect_no_warning(probe_args(data, co_transmission = TRUE, psi_alpha = 3))
})

test_that("combinations the sampler cannot run are errors", {
  data <- model_sim()
  expect_error(
    model_fit(data, co_transmission = TRUE, allow_relatedness = FALSE),
    "`allow_relatedness` cannot be FALSE"
  )
  expect_error(
    model_fit(data, clone_families = TRUE, clone_sharing = FALSE),
    "`clone_families = TRUE` needs `clone_sharing = TRUE`"
  )
})

test_that("fit_model()$parent_sides matches sampler_args$parent_sides", {
  data <- model_sim()
  with_sides <- model_fit(data, clone_families = TRUE, group_parents = 2L)
  expect_true(moire:::fit_model(with_sides)$parent_sides)
  expect_identical(moire:::fit_model(with_sides)$parent_sides,
                   with_sides$sampler_args$parent_sides)

  without_sides <- model_fit(data, clone_families = TRUE, group_parents = 2L,
                             parent_sides = FALSE)
  expect_false(moire:::fit_model(without_sides)$parent_sides)
  expect_identical(moire:::fit_model(without_sides)$parent_sides,
                   without_sides$sampler_args$parent_sides)

  plain <- model_fit(data)
  expect_false(moire:::fit_model(plain)$parent_sides)
  expect_identical(moire:::fit_model(plain)$parent_sides,
                   plain$sampler_args$parent_sides)
})

test_that("coi_prior_mean() matches run_mcmc()'s mean_coi for scalar and per-population lam_coi", {
  data <- model_sim()
  scalar_fit <- model_fit(data, max_coi = 12)
  expect_identical(
    moire:::coi_prior_mean(scalar_fit$chains[[1]]$lam_coi, scalar_fit$sampler_args$max_coi),
    scalar_fit$chains[[1]]$mean_coi
  )

  pop_fit <- model_fit(data, num_populations = 2, population_coi = TRUE, max_coi = 12)
  expect_identical(
    moire:::coi_prior_mean(pop_fit$chains[[1]]$lam_coi, pop_fit$sampler_args$max_coi),
    pop_fit$chains[[1]]$mean_coi
  )
})
