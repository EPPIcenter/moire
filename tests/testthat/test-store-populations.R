test_that("unlabelled K=3 F-model with hierarchical drift matches fit and persists relabelling", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- pop_store_test_data(n_per_pop = 4L, n_loci = 4L, n_alleles = 4L,
                             n_pops = 2L, seed = 201L)
  fit <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    num_populations = 3L,
    hierarchical_drift = TRUE,
    sample_ancestral = TRUE,
    burnin = 20,
    samples_per_chain = 30,
    thin = 2,
    num_chains = 2,
    pt_chains = 1,
    verbose = FALSE,
    seed = 701L
  )

  out_dir <- tempfile("moire-pop-k3-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

  store <- export_parquet(fit, out_dir, window = 16L)
  expect_false(dir.exists(file.path(out_dir, "relabel")))

  # Schema includes populations, population_membership, ancestral_frequencies
  sc <- moire:::store_schema(moire:::fit_model(store), store$analysis$sampler_args)
  expect_true(all(c("populations", "population_membership", "ancestral_frequencies") %in% names(sc)))
  expect_true(all(c("population_drift_mean", "population_drift_concentration") %in% names(sc$run_scalars$columns)))
  expect_true("population" %in% names(sc$samples$columns))
  expect_true(all(c("population", "weight", "drift") %in% names(sc$populations$columns)))
  expect_false(any(c("lam_coi", "mean_coi", "co_transmission_fraction") %in% names(sc$populations$columns)))

  # relabel_populations(store) matches fit's MAP pivot and persists relabel/
  fit_rel <- relabel_populations(fit)
  store_rel <- relabel_populations(store)
  expect_identical(store_rel$pivot, fit_rel$pivot)
  expect_true(file.exists(file.path(out_dir, "relabel", "relabel.json")))
  expect_true(file.exists(file.path(out_dir, "relabel", "permutations.parquet")))
  expect_equal(
    list.files(file.path(out_dir, "relabel"), pattern = "in-flight", all.files = TRUE),
    character(0)
  )

  # Second open_moire_store reads persisted alignment without calling hungarian()
  hungarian_calls <- 0L
  real_hungarian <- moire:::hungarian
  testthat::local_mocked_bindings(
    hungarian = function(cost) {
      hungarian_calls <<- hungarian_calls + 1L
      real_hungarian(cost)
    },
    .package = "moire"
  )

  store2 <- open_moire_store(out_dir)
  expect_identical(store2$pivot, fit_rel$pivot)
  expect_identical(relabel_populations(store2)$pivot, fit_rel$pivot)
  expect_store_population_parity(fit_rel, store2)
  expect_identical(hungarian_calls, 0L)

  expect_parquet_interop(out_dir)
})

test_that("population_coi stores per-population lam_coi/mean_coi and aligns non-identity label permutations", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- pop_store_test_data(n_per_pop = 4L, n_loci = 4L, n_alleles = 4L,
                             n_pops = 2L, seed = 202L)
  fit <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    num_populations = 3L,
    population_coi = TRUE,
    hierarchical_drift = TRUE,
    sample_ancestral = TRUE,
    burnin = 20,
    samples_per_chain = 24,
    thin = 2,
    num_chains = 2,
    pt_chains = 1,
    verbose = FALSE,
    seed = 702L
  )

  # Force a non-identity permutation on chain 2 so relabelling genuinely
  # permutes labels, membership, weights, drift, lam_coi, mean_coi, allele_freqs.
  perm <- c(3L, 1L, 2L)
  inv <- order(perm)
  ch2 <- fit$chains[[2]]
  ch2$population_labels <- lapply(ch2$population_labels, function(z) perm[z])
  ch2$population_membership <- lapply(ch2$population_membership, function(ps) {
    lapply(ps, function(m) m[inv])
  })
  ch2$population_weights <- lapply(ch2$population_weights, function(w) w[inv])
  ch2$population_drift <- ch2$population_drift[inv]
  ch2$allele_freqs <- ch2$allele_freqs[inv]
  ch2$lam_coi <- ch2$lam_coi[inv]
  ch2$mean_coi <- ch2$mean_coi[inv]
  switched <- fit
  switched$chains[[2]] <- ch2

  out_dir <- tempfile("moire-pop-coi-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

  store <- export_parquet(switched, out_dir, window = 12L)
  sc <- moire:::store_schema(moire:::fit_model(store), store$analysis$sampler_args)
  expect_false(any(c("lam_coi", "mean_coi") %in% names(sc$run_scalars$columns)))
  expect_true(all(c("lam_coi", "mean_coi") %in% names(sc$populations$columns)))
  expect_equal(sc$populations$columns$lam_coi, "FLOAT")
  expect_equal(sc$populations$columns$mean_coi, "DOUBLE")

  fit_rel <- relabel_populations(switched)
  store_rel <- relabel_populations(store)
  expect_identical(store_rel$pivot, fit_rel$pivot)

  # Verify persisted permutations contain non-identity mappings
  perms_df <- nanoparquet::read_parquet(file.path(out_dir, "relabel", "permutations.parquet"))
  expect_true(any(perms_df$old_pop != perms_df$new_pop))

  store2 <- open_moire_store(out_dir)
  expect_store_population_parity(fit_rel, store2)
  expect_parquet_interop(out_dir)
})

test_that("known sites with site_field omit populations table, derive weights/labels/membership, and skip relabelling", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  # Uneven site sizes (5, 4, 3) exercise float32 parity for derived weights (5/12, 4/12, 3/12)
  set.seed(203L)
  anc <- simulate_f_model_freqs(4L, 4L, drift = 0.2)
  sizes <- c(5L, 4L, 3L)
  parts <- lapply(seq_along(sizes), function(k) {
    freqs <- simulate_f_model_freqs(drift = 0.25, ancestral = anc)
    simulate_data(
      coi_rate = 1.5, num_samples = sizes[[k]],
      epsilon_pos = 0.01, epsilon_neg = 0.05, allele_freqs = freqs,
      missingness = 0, sample_ids = paste0(LETTERS[[k]], seq_len(sizes[[k]]))
    )
  })
  sim <- do.call(combine_simulated_data, parts)
  site_labels <- rep(c("north", "east", "south"), times = sizes)
  coords <- rbind(east = c(10, 0), north = c(0, 0), south = c(5, 10))

  fit <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    population_labels = site_labels,
    site_field = TRUE,
    site_coordinates = coords,
    burnin = 20,
    samples_per_chain = 24,
    thin = 2,
    num_chains = 2,
    pt_chains = 1,
    verbose = FALSE,
    seed = 703L
  )

  out_dir <- tempfile("moire-site-field-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

  store <- export_parquet(fit, out_dir, window = 12L)
  sc <- moire:::store_schema(moire:::fit_model(store), store$analysis$sampler_args)

  # populations and population_membership tables omitted when fixed_labels && site_field && !population_coi && !co_transmission
  expect_false("populations" %in% names(sc))
  expect_false("population_membership" %in% names(sc))
  expect_false("population" %in% names(sc$samples$columns))
  expect_true("structure/sites" %in% names(sc))
  expect_true("ancestral_frequencies" %in% names(sc))
  expect_true(all(c("site_field_variance", "site_field_length", "site_field_nugget") %in%
                    names(sc$run_scalars$columns)))
  expect_equal(sc$run_scalars$columns$site_field_variance, "DOUBLE")
  expect_equal(sc$run_scalars$columns$site_field_length, "DOUBLE")
  expect_equal(sc$run_scalars$columns$site_field_nugget, "DOUBLE")

  for (rd in store$run_dirs) {
    expect_false(dir.exists(file.path(rd, "populations")))
    expect_false(dir.exists(file.path(rd, "population_membership")))
    expect_true(file.exists(file.path(rd, "structure", "sites.parquet")))
  }

  sites_tbl <- read_store_table(store, "structure/sites")
  c1_sites <- sites_tbl[sites_tbl$chain == 1L, ]
  expect_equal(c1_sites$site, c("east", "north", "south"))
  expect_equal(c1_sites$x, c(10, 0, 5))
  expect_equal(c1_sites$y, c(0, 0, 10))

  # ensure_relabeled() skips fixed_labels and relabel_populations() writes nothing
  hungarian_calls <- 0L
  real_hungarian <- moire:::hungarian
  testthat::local_mocked_bindings(
    hungarian = function(cost) {
      hungarian_calls <<- hungarian_calls + 1L
      real_hungarian(cost)
    },
    .package = "moire"
  )

  store_rel <- relabel_populations(store)
  expect_false(dir.exists(file.path(out_dir, "relabel")))
  expect_store_population_parity(fit, store)
  expect_identical(hungarian_calls, 0L)

  expect_parquet_interop(out_dir)

  # Known sites with F-model (site_field = FALSE) keeps populations.drift and NA site coords
  fit_f <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    population_labels = site_labels,
    burnin = 16,
    samples_per_chain = 16,
    thin = 2,
    num_chains = 2,
    pt_chains = 1,
    verbose = FALSE,
    seed = 704L
  )
  out_dir_f <- tempfile("moire-sites-fmodel-")
  on.exit(unlink(out_dir_f, recursive = TRUE), add = TRUE)

  store_f <- export_parquet(fit_f, out_dir_f, window = 16L)
  sc_f <- moire:::store_schema(moire:::fit_model(store_f), store_f$analysis$sampler_args)
  expect_true("populations" %in% names(sc_f))
  expect_true("drift" %in% names(sc_f$populations$columns))
  expect_false("weight" %in% names(sc_f$populations$columns))
  expect_false("population_membership" %in% names(sc_f))
  sites_f <- read_store_table(store_f, "structure/sites")
  expect_true(all(is.na(sites_f$x)))
  expect_true(all(is.na(sites_f$y)))

  relabel_populations(store_f)
  expect_false(dir.exists(file.path(out_dir_f, "relabel")))
  expect_store_population_parity(fit_f, store_f)
  expect_parquet_interop(out_dir_f)

  # Known sites with site_field AND population_coi keeps populations with lam_coi/mean_coi only
  fit_sf_pcoi <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    population_labels = site_labels,
    site_field = TRUE,
    site_coordinates = coords,
    population_coi = TRUE,
    burnin = 12,
    samples_per_chain = 12,
    thin = 2,
    num_chains = 1,
    pt_chains = 1,
    verbose = FALSE,
    seed = 711L
  )
  out_dir_sf_pcoi <- tempfile("moire-sf-pcoi-")
  on.exit(unlink(out_dir_sf_pcoi, recursive = TRUE), add = TRUE)
  store_sf_pcoi <- export_parquet(fit_sf_pcoi, out_dir_sf_pcoi, window = 12L)
  sc_sf_pcoi <- moire:::store_schema(moire:::fit_model(store_sf_pcoi), store_sf_pcoi$analysis$sampler_args)
  expect_true("populations" %in% names(sc_sf_pcoi))
  expect_true(all(c("lam_coi", "mean_coi") %in% names(sc_sf_pcoi$populations$columns)))
  expect_false(any(c("weight", "drift", "co_transmission_fraction") %in% names(sc_sf_pcoi$populations$columns)))
  expect_store_population_parity(fit_sf_pcoi, store_sf_pcoi)
})

test_that("count observation model exports reads/depth as DOUBLE and matches summarize_recovered_mass", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  set.seed(204L)
  sim <- simulate_data(
    coi_rate = 2,
    num_samples = 8L,
    locus_freq_alphas = replicate(4L, rep(1, 4L), simplify = FALSE),
    epsilon_pos = 0.01,
    epsilon_neg = 0.05,
    within_host_evenness = 1.5,
    read_depth = c(200, 1500),
    detection_floor = 0.01
  )
  sim$is_missing[1L, 2L] <- TRUE

  fit <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    burnin = 20,
    samples_per_chain = 24,
    thin = 2,
    num_chains = 2,
    pt_chains = 1,
    verbose = FALSE,
    seed = 705L
  )

  out_dir <- tempfile("moire-counts-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

  store <- export_parquet(fit, out_dir, window = 12L)
  sc <- moire:::store_schema(moire:::fit_model(store), store$analysis$sampler_args)
  expect_equal(sc[["structure/observations"]]$columns$reads, "DOUBLE")
  expect_equal(sc[["structure/depth"]]$columns$depth, "DOUBLE")
  expect_equal(sc$samples$columns$within_host_evenness, "FLOAT")
  expect_equal(sc$run_scalars$columns$evenness_log_mean, "FLOAT")
  expect_equal(sc$run_scalars$columns$evenness_log_sd, "FLOAT")

  # Evenness hyperparameters round-trip through fit_view
  v <- moire:::fit_view(store, c("evenness_log_mean", "evenness_log_sd", "within_host_evenness"))
  for (i in seq_along(fit$chains)) {
    expect_equal(v$chains[[i]]$evenness_log_mean, fit$chains[[i]]$evenness_log_mean, tolerance = 1e-12)
    expect_equal(v$chains[[i]]$evenness_log_sd, fit$chains[[i]]$evenness_log_sd, tolerance = 1e-12)
    expect_equal(v$chains[[i]]$within_host_evenness, fit$chains[[i]]$within_host_evenness, tolerance = 1e-12)
  }

  # Rebuilt data hash matches analysis.rds
  rebuilt <- moire:::store_data(store)
  expect_identical(
    moire:::compute_store_input_sha256(rebuilt, moire:::fit_model(store), store$analysis$sampler_args),
    store$analysis$input_sha256
  )

  expect_store_population_parity(fit, store)
  expect_parquet_interop(out_dir)

  # count_observation = FALSE on read-count data omits reads/depth and stays hash-consistent
  fit_off <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    count_observation = FALSE,
    burnin = 12,
    samples_per_chain = 12,
    thin = 2,
    num_chains = 1,
    pt_chains = 1,
    verbose = FALSE,
    seed = 706L
  )
  out_dir_off <- tempfile("moire-counts-off-")
  on.exit(unlink(out_dir_off, recursive = TRUE), add = TRUE)

  store_off <- export_parquet(fit_off, out_dir_off, window = 12L)
  sc_off <- moire:::store_schema(moire:::fit_model(store_off), store_off$analysis$sampler_args)
  expect_false("reads" %in% names(sc_off[["structure/observations"]]$columns))
  expect_false("structure/depth" %in% names(sc_off))
  expect_false("within_host_evenness" %in% names(sc_off$samples$columns))
  expect_false(any(c("evenness_log_mean", "evenness_log_sd") %in% names(sc_off$run_scalars$columns)))
  expect_false(file.exists(file.path(store_off$run_dirs[[1]], "structure", "depth.parquet")))

  rebuilt_off <- moire:::store_data(store_off)
  expect_null(rebuilt_off$read_counts)
  expect_null(rebuilt_off$depth)
  expect_identical(
    moire:::compute_store_input_sha256(rebuilt_off, moire:::fit_model(store_off), store_off$analysis$sampler_args),
    store_off$analysis$input_sha256
  )
})

test_that("co-transmission matches fit at K=1 and K=2 with relabelling", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  set.seed(205L)
  sim1 <- simulate_data(
    coi_rate = 2.5,
    num_samples = 10L,
    locus_freq_alphas = replicate(5L, rep(1, 5L), simplify = FALSE),
    epsilon_pos = 0.01,
    epsilon_neg = 0.05,
    co_transmission_fraction = 0.4,
    co_transmission_duplication = 1 / 3
  )
  fit1 <- run_mcmc(
    sim1,
    is_missing = sim1$is_missing,
    co_transmission = TRUE,
    burnin = 20,
    samples_per_chain = 24,
    thin = 2,
    num_chains = 2,
    pt_chains = 1,
    verbose = FALSE,
    seed = 707L
  )

  dir1 <- tempfile("moire-cotx-k1-")
  on.exit(unlink(dir1, recursive = TRUE), add = TRUE)
  store1 <- export_parquet(fit1, dir1, window = 12L)

  sc1 <- moire:::store_schema(moire:::fit_model(store1), store1$analysis$sampler_args)
  expect_true("populations" %in% names(sc1))
  expect_true("co_transmission_fraction" %in% names(sc1$populations$columns))
  expect_false(any(c("weight", "drift", "lam_coi", "mean_coi") %in% names(sc1$populations$columns)))
  expect_true("co_transmitting" %in% names(sc1$samples$columns))
  expect_true("co_transmission_duplication" %in% names(sc1$run_scalars$columns))

  # K = 1 store writes no relabel/
  relabel_populations(store1)
  expect_false(dir.exists(file.path(dir1, "relabel")))
  expect_store_population_parity(fit1, store1)
  expect_parquet_interop(dir1)

  # K = 2 unlabelled with co_transmission (and non-identity permutation on chain 2)
  sim2 <- pop_store_test_data(n_per_pop = 4L, n_loci = 4L, n_alleles = 5L,
                              n_pops = 2L, seed = 206L)
  fit2 <- run_mcmc(
    sim2,
    is_missing = sim2$is_missing,
    num_populations = 2L,
    co_transmission = TRUE,
    hierarchical_drift = FALSE,
    sample_ancestral = FALSE,
    burnin = 20,
    samples_per_chain = 24,
    thin = 2,
    num_chains = 2,
    pt_chains = 1,
    verbose = FALSE,
    seed = 708L
  )
  perm2 <- c(2L, 1L)
  ch2 <- fit2$chains[[2]]
  ch2$population_labels <- lapply(ch2$population_labels, function(z) perm2[z])
  ch2$population_membership <- lapply(ch2$population_membership, function(ps) {
    lapply(ps, function(m) m[perm2])
  })
  ch2$population_weights <- lapply(ch2$population_weights, function(w) w[perm2])
  ch2$population_drift <- ch2$population_drift[perm2]
  ch2$allele_freqs <- ch2$allele_freqs[perm2]
  ch2$co_transmission_fraction <- ch2$co_transmission_fraction[perm2]
  fit2$chains[[2]] <- ch2

  dir2 <- tempfile("moire-cotx-k2-")
  on.exit(unlink(dir2, recursive = TRUE), add = TRUE)
  store2 <- export_parquet(fit2, dir2, window = 12L)

  sc2 <- moire:::store_schema(moire:::fit_model(store2), store2$analysis$sampler_args)
  expect_false("ancestral_frequencies" %in% names(sc2))
  expect_false(any(c("population_drift_mean", "population_drift_concentration") %in%
                     names(sc2$run_scalars$columns)))
  expect_true(all(c("weight", "drift", "co_transmission_fraction") %in%
                    names(sc2$populations$columns)))

  fit2_rel <- relabel_populations(fit2)
  store2_rel <- relabel_populations(store2)
  expect_identical(store2_rel$pivot, fit2_rel$pivot)
  expect_store_population_parity(fit2_rel, open_moire_store(dir2))
  expect_parquet_interop(dir2)
})

test_that("stale relabel/ past through_window warns, realigns, and matches full fit", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- pop_store_test_data(n_per_pop = 4L, n_loci = 4L, n_alleles = 4L,
                             n_pops = 2L, seed = 207L)
  fit <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    num_populations = 2L,
    burnin = 16,
    samples_per_chain = 32,
    thin = 2,
    num_chains = 2,
    pt_chains = 1,
    verbose = FALSE,
    seed = 709L
  )

  out_dir <- tempfile("moire-relabel-stale-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  export_parquet(fit, out_dir, window = 16L)

  # Hold back Window 1's commit markers so only Window 0 is closed initially
  m1_paths <- file.path(out_dir, c("chain-01", "chain-02"), "_closed", "window-000001")
  m1_saved <- lapply(m1_paths, readLines)
  unlink(m1_paths)

  store_w0 <- open_moire_store(out_dir)
  store_w0 <- relabel_populations(store_w0)
  rel_meta <- jsonlite::fromJSON(
    file.path(out_dir, "relabel", "relabel.json"),
    simplifyVector = FALSE
  )
  expect_equal(rel_meta$through_window[["chain-01"]], 0L)
  expect_equal(rel_meta$through_window[["chain-02"]], 0L)

  # Commit Window 1 by hand past through_window
  for (i in seq_along(m1_paths)) {
    writeLines(m1_saved[[i]], m1_paths[[i]])
  }

  # Opening the store does not warn, but a summary warns and realigns over all Windows
  expect_no_warning(store_reopened <- open_moire_store(out_dir))
  expect_warning(
    w_store <- summarize_population_weights(store_reopened),
    "through|Windows|realign"
  )
  expect_equal(w_store, summarize_population_weights(fit), tolerance = 1e-12)

  # relabel.json is now updated through Window 1; subsequent reads do not warn or recompute
  rel_meta2 <- jsonlite::fromJSON(
    file.path(out_dir, "relabel", "relabel.json"),
    simplifyVector = FALSE
  )
  expect_equal(rel_meta2$through_window[["chain-01"]], 1L)
  expect_equal(rel_meta2$through_window[["chain-02"]], 1L)

  expect_no_warning(
    expect_equal(
      summarize_population_membership(open_moire_store(out_dir)),
      summarize_population_membership(fit),
      tolerance = 1e-12
    )
  )

  # Also verify an older handle (store_w0) detects stale through_window when a new window closes
  unlink(m1_paths)
  unlink(file.path(out_dir, "relabel"), recursive = TRUE)
  old_handle <- relabel_populations(open_moire_store(out_dir))
  for (i in seq_along(m1_paths)) {
    writeLines(m1_saved[[i]], m1_paths[[i]])
  }
  expect_warning(
    m_old <- summarize_population_membership(old_handle),
    "through|Windows|realign"
  )
  expect_equal(m_old, summarize_population_membership(fit), tolerance = 1e-12)
})

test_that("single-Run handles, custom pivots, and read-only directories keep relabelling in memory", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- pop_store_test_data(n_per_pop = 4L, n_loci = 4L, n_alleles = 4L,
                             n_pops = 2L, seed = 208L)
  fit <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    num_populations = 3L,
    burnin = 16,
    samples_per_chain = 24,
    thin = 2,
    num_chains = 2,
    pt_chains = 1,
    verbose = FALSE,
    seed = 710L
  )

  out_dir <- tempfile("moire-relabel-edge-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  store <- export_parquet(fit, out_dir, window = 12L)

  # 1. Single-Run handle never writes a 1-chain relabel/ into parent Analysis directory
  run1 <- open_moire_store(file.path(out_dir, "chain-01"))
  expect_equal(run1$kind, "run")
  run1_rel <- relabel_populations(run1)
  expect_false(dir.exists(file.path(out_dir, "relabel")))
  expect_false(dir.exists(file.path(out_dir, "chain-01", "relabel")))

  fit_c1 <- fit
  fit_c1$chains <- fit$chains[1]
  expect_identical(run1_rel$pivot, relabel_populations(fit_c1)$pivot)
  expect_equal(
    summarize_population_membership(run1),
    summarize_population_membership(fit_c1),
    tolerance = 1e-12
  )
  expect_false(dir.exists(file.path(out_dir, "relabel")))

  # 2. Custom pivot does not create or overwrite <analysis>/relabel/ on disk
  n_samp <- length(sim$sample_ids)
  custom_pivot <- rep(c(3L, 1L), each = n_samp / 2L)

  # Before persisted relabel/ exists
  store_custom0 <- relabel_populations(store, pivot = custom_pivot)
  expect_false(dir.exists(file.path(out_dir, "relabel")))
  expect_identical(store_custom0$pivot, custom_pivot)
  expect_equal(
    summarize_population_weights(store_custom0),
    summarize_population_weights(relabel_populations(fit, pivot = custom_pivot)),
    tolerance = 1e-12
  )

  # Invalid pivot errors as on a fit
  expect_error(relabel_populations(store, pivot = c(1L, 2L)), "pivot")

  # Persist default MAP relabel/, then supply a custom pivot: disk relabel/ stays unchanged
  store_map <- relabel_populations(store)
  json_before <- readLines(file.path(out_dir, "relabel", "relabel.json"))
  perms_before <- nanoparquet::read_parquet(file.path(out_dir, "relabel", "permutations.parquet"))

  store_custom <- relabel_populations(store_map, pivot = custom_pivot)
  expect_identical(store_custom$pivot, custom_pivot)
  expect_identical(readLines(file.path(out_dir, "relabel", "relabel.json")), json_before)
  expect_equal(
    nanoparquet::read_parquet(file.path(out_dir, "relabel", "permutations.parquet")),
    perms_before
  )
  expect_equal(
    summarize_population_membership(store_custom),
    summarize_population_membership(relabel_populations(fit, pivot = custom_pivot)),
    tolerance = 1e-12
  )
  # Fresh open still reads the untouched MAP pivot from disk
  expect_identical(open_moire_store(out_dir)$pivot, store_map$pivot)

  # 3. Read-only Analysis directory (missing relabel/ and stale relabel/) warns and falls back
  if (.Platform$OS.type == "unix") {
    ro_dir <- tempfile("moire-relabel-ro-")
    on.exit({
      if (dir.exists(file.path(ro_dir, "relabel"))) {
        Sys.chmod(file.path(ro_dir, "relabel"), "0755")
      }
      if (dir.exists(ro_dir)) {
        Sys.chmod(ro_dir, "0755")
        unlink(ro_dir, recursive = TRUE)
      }
    }, add = TRUE)
    export_parquet(fit, ro_dir, window = 12L)

    # 3a. Missing relabel/ on read-only dir
    Sys.chmod(ro_dir, "0555")
    if (file.access(ro_dir, 2L) != 0L) {
      ro_store <- open_moire_store(ro_dir)
      expect_warning(
        w_ro <- summarize_population_weights(ro_store),
        "in-memory|persist|relabel"
      )
      expect_false(dir.exists(file.path(ro_dir, "relabel")))
      expect_equal(w_ro, summarize_population_weights(fit), tolerance = 1e-12)

      # 3b. Stale relabel/ on read-only dir
      Sys.chmod(ro_dir, "0755")
      m1_ro <- file.path(ro_dir, c("chain-01", "chain-02"), "_closed", "window-000001")
      m1_ro_saved <- lapply(m1_ro, readLines)
      unlink(m1_ro)
      relabel_populations(open_moire_store(ro_dir))
      for (i in seq_along(m1_ro)) {
        writeLines(m1_ro_saved[[i]], m1_ro[[i]])
      }
      Sys.chmod(file.path(ro_dir, "relabel"), "0555")
      Sys.chmod(ro_dir, "0555")

      ro_stale <- open_moire_store(ro_dir)
      warns <- character()
      w_ro_stale <- withCallingHandlers(
        summarize_population_weights(ro_stale),
        warning = function(w) {
          warns <<- c(warns, conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      )
      expect_true(any(grepl("Windows|realign", warns)))
      expect_true(any(grepl("in-memory|persist", warns)))
      expect_equal(w_ro_stale, summarize_population_weights(fit), tolerance = 1e-12)
    }
  }

  # 4. Plain K = 1 store has no populations table and writes no relabel/
  sim_k1 <- store_test_data(num_samples = 6L, num_loci = 3L, num_alleles = 4L)
  fit_k1 <- run_mcmc(sim_k1, is_missing = sim_k1$is_missing,
                     burnin = 10, samples_per_chain = 10,
                     verbose = FALSE, seed = 712L)
  k1_dir <- tempfile("moire-relabel-k1-")
  on.exit(unlink(k1_dir, recursive = TRUE), add = TRUE)
  store_k1 <- export_parquet(fit_k1, k1_dir, window = 10L)
  sc_k1 <- moire:::store_schema(moire:::fit_model(store_k1), store_k1$analysis$sampler_args)
  expect_false("populations" %in% names(sc_k1))
  expect_false("population_membership" %in% names(sc_k1))
  expect_identical(relabel_populations(store_k1), store_k1)
  expect_false(dir.exists(file.path(k1_dir, "relabel")))
})
