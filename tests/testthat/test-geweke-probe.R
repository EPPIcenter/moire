# geweke_probe (src/chain_probe.cpp) runs the successive-conditional chains
# of data-raw/shared_clone_checks/geweke.R and fresh_vs_continued.R. Its
# statistical check is those scripts'; here, that it runs and returns
# summaries, data and continued chains of the right shape.

test_that("the Geweke probe records summaries, data and continued chains", {
  set.seed(3)
  data <- moire::simulate_data(
    coi_rate = 1.5, num_samples = 12,
    locus_freq_alphas = replicate(4, rep(1, 4), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.1,
    clone_sharing_fraction = 0.6, clone_concentration = 2
  )
  data$is_missing[1, 2] <- TRUE
  args <- probe_args(data,
    clone_sharing = TRUE, clone_families = TRUE, group_parents = 0L,
    max_coi = 6, burnin = 8
  )
  res <- moire:::geweke_probe(args, burn = 4L, sweeps = 6L, thin = 2L,
                              keep_data = TRUE, continue_sweeps = 4L,
                              continue_thin = 2L)
  s <- res$summaries
  expect_identical(dim(s), c(3L, 41L))
  expect_true(all(c("clone_fill_rate", "shared_clones", "families_2plus",
                    "near_duplicates", "group_drift") %in% colnames(s)))
  expect_true(all(is.finite(s)))
  expect_true(all(s[, "clone_fill_rate"] > 0 & s[, "clone_fill_rate"] < 1))
  expect_true(all(s[, "shared_clones"] <= s[, "clones"]))
  expect_true(all(s[, "clones_in_families_2plus"] <= s[, "clones"]))

  expect_length(res$data, 3L)
  barcodes <- res$data[[1]]
  expect_length(barcodes, 4L)
  expect_length(barcodes[[1]], 12L)
  expect_true(all(unlist(barcodes) %in% c(0L, 1L)))
  # A missing locus keeps its barcode.
  expect_identical(barcodes[[1]][[2]], as.integer(data$data[[1]][[2]]))

  expect_length(res$continued, 3L)
  expect_identical(dim(res$continued[[1]]), c(2L, 41L))
  expect_true(all(is.finite(res$continued[[1]])))

  # Without clone families the family summaries stay at 0.
  alone <- moire:::geweke_probe(
    probe_args(data, clone_sharing = TRUE, max_coi = 6, burnin = 8),
    burn = 2L, sweeps = 2L, thin = 1L
  )$summaries
  expect_true(all(alone[, c("group_drift", "families_2plus",
                            "near_duplicates")] == 0))
  # Without outcrosses the outcross summaries stay at 0.
  expect_true(all(s[, c("outcrosses", "outcross_clones")] == 0))
  expect_length(moire:::geweke_probe(
    probe_args(data, clone_sharing = TRUE, max_coi = 6, burnin = 8),
    burn = 0L, sweeps = 2L, thin = 1L
  )$data, 0L)
})

test_that("geweke_probe reloads into a fresh run every reload_every steps", {
  set.seed(3)
  data <- moire::simulate_data(
    coi_rate = 1.5, num_samples = 12,
    locus_freq_alphas = replicate(4, rep(1, 4), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.1,
    clone_sharing_fraction = 0.6, clone_concentration = 2
  )
  data$is_missing[1, 2] <- TRUE
  args <- probe_args(data,
    clone_sharing = TRUE, clone_families = TRUE, group_parents = 0L,
    allow_relatedness = TRUE, max_coi = 6, burnin = 8, seed = 17L
  )

  # reload_every = 0 matches the default (no reload).
  res_default <- moire:::geweke_probe(args, burn = 2L, sweeps = 4L, thin = 2L)
  res_zero <- moire:::geweke_probe(args, burn = 2L, sweeps = 4L, thin = 2L,
                                   reload_every = 0L)
  expect_identical(res_zero, res_default)

  # Periodic reload returns summaries of the documented shape, all finite.
  res <- moire:::geweke_probe(args, burn = 4L, sweeps = 6L, thin = 2L,
                              keep_data = TRUE, continue_sweeps = 4L,
                              continue_thin = 2L, reload_every = 2L)
  s <- res$summaries
  expect_identical(dim(s), c(3L, 41L))
  expect_true(all(c("clone_fill_rate", "shared_clones", "families_2plus",
                    "near_duplicates", "group_drift") %in% colnames(s)))
  expect_true(all(is.finite(s)))
  expect_true(all(s[, "clone_fill_rate"] > 0 & s[, "clone_fill_rate"] < 1))
  expect_true(all(s[, "shared_clones"] <= s[, "clones"]))
  expect_true(all(s[, "clones_in_families_2plus"] <= s[, "clones"]))
  expect_length(res$continued, 3L)
  expect_identical(dim(res$continued[[1]]), c(2L, 41L))
  expect_true(all(is.finite(res$continued[[1]])))

  expect_error(
    moire:::geweke_probe(args, burn = 0L, sweeps = 2L, thin = 1L, reload_every = -1L),
    "non-negative"
  )
})

test_that("geweke_probe reload keeps the redrawn observations for that step", {
  set.seed(11)
  data <- moire::simulate_data(
    coi_rate = 2.0, num_samples = 12,
    locus_freq_alphas = replicate(4, rep(1, 5), simplify = FALSE),
    epsilon_pos = 0.05, epsilon_neg = 0.2,
    clone_sharing_fraction = 0.6, clone_concentration = 2
  )
  data$is_missing[1, 2] <- TRUE
  initial_barcodes <- lapply(data$data, function(loc) lapply(loc, as.integer))
  args <- probe_args(data,
    clone_sharing = TRUE, clone_families = TRUE, group_parents = 0L,
    max_coi = 6, burnin = 4, seed = 23L
  )

  # On step 1 (burn = 0), both arms run the same sweep and redraw_observations()
  # before the reload arm saves and reloads into a fresh MCMC. Comparing the
  # post-reload observations against the no-reload arm verifies the fresh run
  # retains the redrawn data rather than reverting to args$data.
  noreload <- moire:::geweke_probe(args, burn = 0L, sweeps = 3L, thin = 1L,
                                   keep_data = TRUE, reload_every = 0L)
  reloaded <- moire:::geweke_probe(args, burn = 0L, sweeps = 3L, thin = 1L,
                                   keep_data = TRUE, reload_every = 1L)

  expect_false(identical(noreload$data[[1]], initial_barcodes))
  expect_identical(reloaded$data[[1]], noreload$data[[1]])
  expect_identical(reloaded$summaries[1, ], noreload$summaries[1, ])

  expect_length(reloaded$data, 3L)
  for (step in seq_along(reloaded$data)) {
    barcodes <- reloaded$data[[step]]
    expect_length(barcodes, 4L)
    expect_length(barcodes[[1]], 12L)
    expect_true(all(unlist(barcodes) %in% c(0L, 1L)))
    expect_identical(barcodes[[1]][[2]], initial_barcodes[[1]][[2]])
    expect_false(identical(barcodes, initial_barcodes))
  }
})
