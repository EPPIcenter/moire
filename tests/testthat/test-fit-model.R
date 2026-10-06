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
  single <- model_fit(model_sim(), population_coi = TRUE, allow_relatedness = FALSE)
  expect_false(single$model$population_coi)
  expect_equal(single$model$within_host, "independent_strains")

  # count_observation = NULL resolves from the data.
  counts <- model_fit(model_sim(within_host_evenness = 2))
  expect_null(counts$args$count_observation)
  expect_equal(counts$model$observation, "counts")
})

test_that("a fit saved without its model has the same one inferred", {
  fits <- list(
    model_fit(model_sim(), num_populations = 2, co_transmission = TRUE,
              population_coi = TRUE, sample_ancestral = TRUE),
    model_fit(model_sim(), allow_relatedness = FALSE),
    model_fit(model_sim(within_host_evenness = 2), thin = 2)
  )
  for (fit in fits) {
    saved <- fit
    saved$model <- NULL
    expect_identical(moire:::fit_model(saved), fit$model)
  }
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
