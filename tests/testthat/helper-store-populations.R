# Shared simulation fixtures and summary parity helpers for population,
# site-field, count-observation, co-transmission, and relabelling store tests.

pop_store_test_data <- function(n_per_pop = 4L, n_loci = 4L, n_alleles = 4L,
                                n_pops = 2L, seed = 201L) {
  set.seed(seed)
  ancestral <- simulate_f_model_freqs(n_loci, n_alleles, drift = 0.25)
  parts <- lapply(seq_len(n_pops), function(k) {
    freqs <- simulate_f_model_freqs(drift = 0.35, ancestral = ancestral)
    simulate_data(
      coi_rate = 1.5,
      num_samples = n_per_pop,
      epsilon_pos = 0.01,
      epsilon_neg = 0.05,
      allele_freqs = freqs,
      missingness = 0,
      sample_ids = paste0(LETTERS[k], seq_len(n_per_pop))
    )
  })
  combined <- do.call(combine_simulated_data, parts)
  combined$is_missing[1L, 1L] <- TRUE
  combined
}

expect_store_population_parity <- function(fit, store, tol = 1e-12) {
  model <- moire:::fit_model(fit)
  expect_store_base_parity(fit, store, tol = tol)

  if (model$num_populations > 1L) {
    for (mc in c(TRUE, FALSE)) {
      expect_equal(
        summarize_population_membership(store, merge_chains = mc),
        summarize_population_membership(fit, merge_chains = mc),
        tolerance = tol,
        info = paste("summarize_population_membership merge_chains =", mc)
      )
      expect_equal(
        summarize_population_weights(store, merge_chains = mc),
        summarize_population_weights(fit, merge_chains = mc),
        tolerance = tol,
        info = paste("summarize_population_weights merge_chains =", mc)
      )
      expect_equal(
        summarize_population_coi(store, merge_chains = mc),
        summarize_population_coi(fit, merge_chains = mc),
        tolerance = tol,
        info = paste("summarize_population_coi merge_chains =", mc)
      )
      if (!isTRUE(model$site_field)) {
        expect_equal(
          summarize_population_drift(store, merge_chains = mc),
          summarize_population_drift(fit, merge_chains = mc),
          tolerance = tol,
          info = paste("summarize_population_drift merge_chains =", mc)
        )
      }
      if (isTRUE(model$sampled_ancestor)) {
        expect_equal(
          summarize_ancestral_freqs(store, merge_chains = mc),
          summarize_ancestral_freqs(fit, merge_chains = mc),
          tolerance = tol,
          info = paste("summarize_ancestral_freqs merge_chains =", mc)
        )
      }
    }
  }

  if (identical(model$observation, "counts")) {
    for (mc in c(TRUE, FALSE)) {
      expect_equal(
        summarize_recovered_mass(store, merge_chains = mc),
        summarize_recovered_mass(fit, merge_chains = mc),
        tolerance = tol,
        info = paste("summarize_recovered_mass merge_chains =", mc)
      )
    }
  }

  if (identical(model$within_host, "co_transmission")) {
    for (mc in c(TRUE, FALSE)) {
      expect_equal(
        summarize_co_transmission(store, merge_chains = mc),
        summarize_co_transmission(fit, merge_chains = mc),
        tolerance = tol,
        info = paste("summarize_co_transmission merge_chains =", mc)
      )
    }
  }
}
