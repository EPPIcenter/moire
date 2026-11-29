test_that("K=1 clone_sharing exports, round-trips summaries/kin_rates/check_fit, and interoperates on founders", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_clone_data(num_samples = 10L, num_loci = 4L, num_alleles = 4L,
                          clone_families = FALSE, seed = 301L)
  fit <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    clone_sharing = TRUE,
    burnin = 30,
    samples_per_chain = 40,
    thin = 2,
    num_chains = 2,
    pt_chains = 1,
    verbose = FALSE,
    seed = 301L
  )

  # Schema check: clone_sharing tables + run_scalars columns, no family/latent tables
  sc <- moire:::store_schema(fit$model, fit$sampler_args)
  expect_true(all(c("sample_clones", "clones", "clone_founders") %in% names(sc)))
  expect_false("families" %in% names(sc))
  expect_false("latent_genotypes" %in% names(sc))
  expect_equal(sc$sample_clones$phases, c("burn_in", "sampling"))
  expect_equal(sc$clones$phases, c("burn_in", "sampling"))
  expect_equal(sc$clone_founders$phases, "sampling")
  expect_equal(sc$clone_founders$columns$founders, list("LIST", element = "INT32"))
  expect_false("family_id" %in% names(sc$clones$columns))
  expect_true(all(c(
    "clone_fill_rate", "clone_concentration", "founder_mismatch_rate"
  ) %in% names(sc$run_scalars$columns)))
  expect_false("family_joining_rate" %in% names(sc$run_scalars$columns))

  out_dir <- tempfile("moire-clones-k1-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  store <- export_parquet(fit, out_dir, window = 16L)

  expect_shared_clones_parity(fit, store)

  n_samp <- length(sim$sample_ids)
  sites <- rep(c("North", "South"), length.out = n_samp)
  xy <- cbind(seq_len(n_samp) * 0.5, (seq_len(n_samp) %% 3L) * 1.0)
  expect_kin_rates_parity(fit, store, sites = sites, coordinates = xy)

  for (mc in c(TRUE, FALSE)) {
    expect_equal(
      summarize_fit(store, merge_chains = mc),
      summarize_fit(fit, merge_chains = mc),
      tolerance = 1e-12
    )
  }

  capture.output(flags_fit <- check_fit(fit, rhat_max = 1.0001, uncertain_pairs = 10))
  capture.output(flags_store <- check_fit(store, rhat_max = 1.0001, uncertain_pairs = 10))
  expect_true("co_carriage" %in% flags_fit$parameter)
  expect_equal(flags_store, flags_fit, tolerance = 1e-12)

  expect_parquet_interop(out_dir)
  expect_founders_list_int32_interop(out_dir)
})

test_that("empty clone Windows omit clone_founders/clones/sample_clones files and record 0 in marker", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_clone_data(num_samples = 8L, num_loci = 4L, num_alleles = 4L,
                          clone_families = FALSE, seed = 302L)
  fit <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    clone_sharing = TRUE,
    burnin = 20,
    samples_per_chain = 20,
    thin = 2,
    num_chains = 1,
    pt_chains = 1,
    verbose = FALSE,
    seed = 302L
  )

  # 10 recorded steps split across two 5-step Windows (window = 10, thin = 2).
  # Clear all live clones in Window 1 (steps 6..10) to guarantee an empty Window
  # alongside a populated Window 0.
  n_loci <- length(sim$loci)
  n_samples <- length(sim$sample_ids)
  empty_steps <- 6:10
  for (t in empty_steps) {
    fit$chains[[1]]$clone_founders[[t]] <- matrix(integer(0), nrow = n_loci, ncol = 0L)
    for (i in seq_len(n_samples)) {
      fit$chains[[1]]$carried_clones[[i]][[t]] <- integer(0)
    }
  }

  out_dir <- tempfile("moire-clones-empty-win-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  store <- export_parquet(fit, out_dir, window = 10L)

  run_dir <- file.path(out_dir, "chain-01")
  # Window 1 has no clone files and marker records 0 for each clone table
  for (tbl in c("sample_clones", "clones", "clone_founders")) {
    expect_false(file.exists(file.path(run_dir, tbl, "window-000001.parquet")))
  }
  m1 <- jsonlite::fromJSON(file.path(run_dir, "_closed", "window-000001"),
                           simplifyVector = FALSE)
  expect_equal(m1$tables$sample_clones, 0L)
  expect_equal(m1$tables$clones, 0L)
  expect_equal(m1$tables$clone_founders, 0L)

  # View reconstructs empty steps with integer(0) and loci x 0 integer matrices
  v <- moire:::fit_view(store, c("carried_clones", "clone_founders"))
  expect_identical(v$chains[[1]]$carried_clones, fit$chains[[1]]$carried_clones)
  expect_identical(v$chains[[1]]$clone_founders, fit$chains[[1]]$clone_founders)
  expect_shared_clones_parity(fit, store)
  expect_parquet_interop(out_dir)

  # Natural run with near-zero clone fill rate: some or all steps have 0 live clones
  fit_zero <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    clone_sharing = TRUE,
    clone_fill_alpha = 1e-6,
    clone_fill_beta = 1e6,
    burnin = 10,
    samples_per_chain = 10,
    thin = 1,
    num_chains = 1,
    pt_chains = 1,
    verbose = FALSE,
    seed = 303L
  )
  # Ensure at least one step has 0 live clones
  n_live <- vapply(fit_zero$chains[[1]]$clone_founders, ncol, integer(1))
  expect_true(any(n_live == 0L))

  out_zero <- tempfile("moire-clones-all-empty-")
  on.exit(unlink(out_zero, recursive = TRUE), add = TRUE)
  store_zero <- export_parquet(fit_zero, out_zero, window = 5L)

  # Any Window with all 0 live clones has no clone_founders file and records 0
  for (w in 0:1) {
    step_range <- (w * 5L + 1L):((w + 1L) * 5L)
    if (all(n_live[step_range] == 0L)) {
      pq <- file.path(out_zero, "chain-01", "clone_founders",
                      sprintf("window-%06d.parquet", w))
      expect_false(file.exists(pq))
      mw <- jsonlite::fromJSON(
        file.path(out_zero, "chain-01", "_closed", sprintf("window-%06d", w)),
        simplifyVector = FALSE
      )
      expect_equal(mw$tables$clone_founders, 0L)
    }
  }
  if (all(n_live == 0L)) {
    expect_false(dir.exists(file.path(out_zero, "chain-01", "clone_founders")))
  }

  v_zero <- moire:::fit_view(store_zero, c("carried_clones", "clone_founders"))
  expect_identical(v_zero$chains[[1]]$carried_clones, fit_zero$chains[[1]]$carried_clones)
  expect_identical(v_zero$chains[[1]]$clone_founders, fit_zero$chains[[1]]$clone_founders)
  expect_shared_clones_parity(fit_zero, store_zero)
})

test_that("K=1 clone_families under group tables (group_parents = 0) round-trips all summaries", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_clone_data(num_samples = 12L, num_loci = 5L, num_alleles = 5L,
                          clone_families = TRUE, seed = 304L)
  fit <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 0L,
    burnin = 40,
    samples_per_chain = 40,
    thin = 2,
    num_chains = 2,
    pt_chains = 1,
    verbose = FALSE,
    seed = 304L
  )

  sc <- moire:::store_schema(fit$model, fit$sampler_args)
  expect_true("families" %in% names(sc))
  expect_equal(sc$families$phases, c("burn_in", "sampling"))
  expect_equal(names(sc$families$columns), c("iteration", "phase", "window", "family_id"))
  expect_equal(sc$clones$columns$family_id, "INT32")
  expect_false(any(c("origin", "outsider_origin", "descent_share", "is_partial",
                     "side", "outcross_id") %in% names(sc$clones$columns)))
  expect_equal(sc$run_scalars$columns$family_joining_rate, "FLOAT")
  expect_equal(sc$run_scalars$columns$group_drift, "FLOAT")
  expect_false(any(c("partial_member_rate", "member_side_rate",
                     "partial_side_rate", "outsider_local_rate") %in%
                   names(sc$run_scalars$columns)))

  out_dir <- tempfile("moire-clones-urn-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  store <- export_parquet(fit, out_dir, window = 16L)

  expect_shared_clones_parity(fit, store)

  n_samp <- length(sim$sample_ids)
  sites <- rep(c("A", "B", "C"), length.out = n_samp)
  xy <- cbind(seq_len(n_samp) * 0.8, (seq_len(n_samp) %% 4L) * 0.7)
  expect_kin_rates_parity(fit, store, sites = sites, coordinates = xy)

  for (mc in c(TRUE, FALSE)) {
    expect_equal(
      summarize_fit(store, merge_chains = mc),
      summarize_fit(fit, merge_chains = mc),
      tolerance = 1e-12
    )
  }

  capture.output(flags_fit <- check_fit(fit, rhat_max = 1.0001, uncertain_pairs = 10))
  capture.output(flags_store <- check_fit(store, rhat_max = 1.0001, uncertain_pairs = 10))
  expect_true("co_carriage" %in% flags_fit$parameter)
  expect_equal(flags_store, flags_fit, tolerance = 1e-12)

  v <- moire:::fit_view(store, c("clone_family", "family_joining_rate", "group_drift"))
  for (c_idx in seq_along(fit$chains)) {
    expect_identical(v$chains[[c_idx]]$clone_family, fit$chains[[c_idx]]$clone_family)
    expect_equal(v$chains[[c_idx]]$family_joining_rate,
                 fit$chains[[c_idx]]$family_joining_rate, tolerance = 1e-12)
    expect_equal(v$chains[[c_idx]]$group_drift,
                 fit$chains[[c_idx]]$group_drift, tolerance = 1e-12)
  }

  expect_parquet_interop(out_dir)
  expect_founders_list_int32_interop(out_dir)
})

test_that("parent law (group_parents = 2) with descent_share, outcross, and sides round-trips at K=1", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_clone_data(num_samples = 14L, num_loci = 5L, num_alleles = 5L,
                          clone_families = TRUE, seed = 305L)
  fit <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 2L,
    descent_share = TRUE,
    descent_share_beta = 1,
    outcross = TRUE,
    outcross_concentration = 1,
    parent_sides = TRUE,
    burnin = 50,
    samples_per_chain = 40,
    thin = 2,
    num_chains = 2,
    pt_chains = 1,
    verbose = FALSE,
    seed = 305L
  )

  sc <- moire:::store_schema(fit$model, fit$sampler_args)
  expect_equal(sc$clones$columns$family_id, "INT32")
  expect_equal(sc$clones$columns$descent_share, "DOUBLE")
  expect_equal(sc$clones$columns$is_partial, "BOOLEAN")
  expect_equal(sc$clones$columns$side, list("INT", bit_width = 8L, is_signed = TRUE))
  expect_equal(sc$clones$columns$outcross_id, "INT32")
  expect_false(any(c("origin", "outsider_origin") %in% names(sc$clones$columns)))
  expect_equal(sc$families$columns$parent_likeness, "DOUBLE")
  expect_false("origin" %in% names(sc$families$columns))
  expect_equal(sc$run_scalars$columns$partial_member_rate, "DOUBLE")
  expect_equal(sc$run_scalars$columns$member_side_rate, "DOUBLE")
  expect_equal(sc$run_scalars$columns$partial_side_rate, "DOUBLE")
  expect_false("group_drift" %in% names(sc$run_scalars$columns))
  expect_false("outsider_local_rate" %in% names(sc$run_scalars$columns))

  out_dir <- tempfile("moire-clones-parent-k1-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  store <- export_parquet(fit, out_dir, window = 16L)

  expect_shared_clones_parity(fit, store)

  n_samp <- length(sim$sample_ids)
  sites <- rep(c("S1", "S2"), length.out = n_samp)
  xy <- cbind(seq_len(n_samp) * 0.6, (seq_len(n_samp) %% 3L) * 0.9)
  expect_kin_rates_parity(fit, store, sites = sites, coordinates = xy)

  for (mc in c(TRUE, FALSE)) {
    expect_equal(
      summarize_fit(store, merge_chains = mc),
      summarize_fit(fit, merge_chains = mc),
      tolerance = 1e-12
    )
  }

  capture.output(flags_fit <- check_fit(fit, rhat_max = 1.0001, uncertain_pairs = 10))
  capture.output(flags_store <- check_fit(store, rhat_max = 1.0001, uncertain_pairs = 10))
  expect_true("co_carriage" %in% flags_fit$parameter)
  expect_equal(flags_store, flags_fit, tolerance = 1e-12)

  all_fields <- c(
    "carried_clones", "clone_founders", "clone_fill_rate",
    "clone_concentration", "founder_mismatch_rate", "clone_family",
    "family_joining_rate", "clone_parent_likeness", "clone_side",
    "member_side_rate", "partial_side_rate", "clone_descent_share",
    "clone_partial", "partial_member_rate", "clone_outcross"
  )
  v <- moire:::fit_view(store, all_fields)
  for (c_idx in seq_along(fit$chains)) {
    for (f in c("carried_clones", "clone_founders", "clone_family",
                "clone_side", "clone_partial", "clone_outcross")) {
      expect_identical(v$chains[[c_idx]][[f]], fit$chains[[c_idx]][[f]], info = f)
    }
    for (f in c("clone_parent_likeness", "clone_descent_share",
                "partial_member_rate", "member_side_rate", "partial_side_rate",
                "clone_fill_rate", "clone_concentration",
                "founder_mismatch_rate", "family_joining_rate")) {
      expect_equal(v$chains[[c_idx]][[f]], fit$chains[[c_idx]][[f]],
                   tolerance = 1e-12, info = f)
    }
  }

  expect_parquet_interop(out_dir)
  expect_founders_list_int32_interop(out_dir)
})

test_that("parent law with descent_share, outcross, free_origin, and sides at known sites round-trips", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_clone_data(num_samples = 14L, num_loci = 5L, num_alleles = 5L,
                          clone_families = TRUE, seed = 306L)
  n_samp <- length(sim$sample_ids)
  site_labels <- setNames(rep(c("East", "West"), length.out = n_samp), sim$sample_ids)

  fit <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    population_labels = site_labels,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 2L,
    descent_share = TRUE,
    descent_share_beta = 1,
    outcross = TRUE,
    outcross_concentration = 1,
    free_origin = TRUE,
    parent_sides = TRUE,
    burnin = 50,
    samples_per_chain = 40,
    thin = 2,
    num_chains = 2,
    pt_chains = 1,
    verbose = FALSE,
    seed = 306L
  )

  sc <- moire:::store_schema(fit$model, fit$sampler_args)
  expect_equal(sc$clones$columns$origin, "INT32")
  expect_equal(sc$clones$columns$outsider_origin, "INT32")
  expect_equal(sc$clones$columns$side, list("INT", bit_width = 8L, is_signed = TRUE))
  expect_equal(sc$families$columns$origin, "INT32")
  expect_equal(sc$families$columns$parent_likeness, "DOUBLE")
  expect_equal(sc$run_scalars$columns$outsider_local_rate, "DOUBLE")

  out_dir <- tempfile("moire-clones-known-sites-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  store <- export_parquet(fit, out_dir, window = 16L)

  # summarize_kin_rates() reads only clone fields when fixed_labels = TRUE
  xy <- cbind(seq_len(n_samp) * 0.5, (seq_len(n_samp) %% 3L) * 1.2)
  expect_kin_rates_parity(fit, store, sites = unname(site_labels), coordinates = xy)

  # Every clone/family/origin/side/descent/outcross/rate field matches the fit
  all_clone_fields <- c(
    "carried_clones", "clone_founders", "clone_fill_rate",
    "clone_concentration", "founder_mismatch_rate", "clone_family",
    "family_joining_rate", "clone_parent_likeness", "clone_side",
    "member_side_rate", "partial_side_rate", "clone_origin",
    "clone_outsider_origin", "outsider_local_rate", "clone_descent_share",
    "clone_partial", "partial_member_rate", "clone_outcross"
  )
  v <- moire:::fit_view(store, all_clone_fields)
  for (c_idx in seq_along(fit$chains)) {
    for (f in c("carried_clones", "clone_founders", "clone_family",
                "clone_side", "clone_origin", "clone_outsider_origin",
                "clone_partial", "clone_outcross")) {
      expect_identical(v$chains[[c_idx]][[f]], fit$chains[[c_idx]][[f]], info = f)
    }
    for (f in c("clone_parent_likeness", "clone_descent_share",
                "partial_member_rate", "member_side_rate", "partial_side_rate",
                "outsider_local_rate", "clone_fill_rate", "clone_concentration",
                "founder_mismatch_rate", "family_joining_rate")) {
      expect_equal(v$chains[[c_idx]][[f]], fit$chains[[c_idx]][[f]],
                   tolerance = 1e-12, info = f)
    }
  }

  # Verify clones.origin and families.origin are both persisted on disk
  cl_df <- read_store_table(store, "clones")
  fam_df <- read_store_table(store, "families")
  expect_true(all(c("origin", "outsider_origin", "side", "descent_share",
                    "is_partial", "outcross_id") %in% names(cl_df)))
  expect_true(all(c("origin", "parent_likeness") %in% names(fam_df)))

  # Full K>1 summaries once Ticket 09 population tables/views are present
  if (length(moire:::schema_populations(fit$model, fit$sampler_args)) > 0L) {
    expect_shared_clones_parity(fit, store)
    for (mc in c(TRUE, FALSE)) {
      expect_equal(
        summarize_fit(store, merge_chains = mc),
        summarize_fit(fit, merge_chains = mc),
        tolerance = 1e-12
      )
    }
    capture.output(flags_fit <- check_fit(fit, rhat_max = 1.0001, uncertain_pairs = 10))
    capture.output(flags_store <- check_fit(store, rhat_max = 1.0001, uncertain_pairs = 10))
    expect_equal(flags_store, flags_fit, tolerance = 1e-12)
  }

  expect_parquet_interop(out_dir)
  expect_founders_list_int32_interop(out_dir)
})

test_that("nullable clones.family_id during clone formation renumbers identically to fit_object", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_clone_data(num_samples = 10L, num_loci = 4L, num_alleles = 4L,
                          clone_families = TRUE, seed = 305L)
  fit <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 2L,
    burnin = 20,
    samples_per_chain = 6,
    thin = 1,
    num_chains = 1,
    pt_chains = 1,
    verbose = FALSE,
    seed = 307L
  )

  # Simulate clone formation at step 1 (clones in no group: NA likeness,
  # family ids numbered after real families — here 0 real families, so 1..C)
  n_c1 <- ncol(fit$chains[[1]]$clone_founders[[1]])
  if (n_c1 == 0L) {
    fit$chains[[1]]$clone_founders[[1]] <- matrix(1L, nrow = length(sim$loci), ncol = 2L)
    fit$chains[[1]]$carried_clones[[1]][[1]] <- 1L
    fit$chains[[1]]$carried_clones[[2]][[1]] <- 2L
    fit$chains[[1]]$clone_side[[1]] <- c(0L, 0L)
    fit$chains[[1]]$clone_descent_share[[1]] <- c(0.98, 0.98)
    fit$chains[[1]]$clone_partial[[1]] <- c(0L, 0L)
    n_c1 <- 2L
  }
  fit$chains[[1]]$clone_family[[1]] <- seq_len(n_c1)
  fit$chains[[1]]$clone_parent_likeness[[1]] <- rep(NA_real_, n_c1)

  out_dir <- tempfile("moire-clones-nullable-fam-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  store <- export_parquet(fit, out_dir, window = 6L)

  cl_df <- read_store_table(store, "clones")
  step1_iter <- min(cl_df$iteration)
  expect_true(all(is.na(cl_df$family_id[cl_df$iteration == step1_iter])))

  v <- moire:::fit_view(store, c("clone_family", "clone_parent_likeness"))
  expect_identical(v$chains[[1]]$clone_family[[1]], seq_len(n_c1))
  expect_identical(v$chains[[1]]$clone_parent_likeness[[1]], rep(NA_real_, n_c1))
  expect_equal(v$chains[[1]]$clone_parent_likeness,
               fit$chains[[1]]$clone_parent_likeness, tolerance = 1e-12)
})

test_that("record_latent_genotypes = TRUE writes bitstrings and round-trips identical()ly", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  set.seed(308L)
  allele_counts <- c(3L, 5L, 4L)
  sim <- simulate_data(
    coi_rate = 2,
    num_samples = 6L,
    epsilon_pos = 0.01,
    epsilon_neg = 0.1,
    locus_freq_alphas = lapply(allele_counts, function(k) rep(1, k))
  )
  sim$is_missing[1L, 1L] <- TRUE

  fit <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    record_latent_genotypes = TRUE,
    burnin = 10,
    samples_per_chain = 20,
    thin = 2,
    num_chains = 2,
    pt_chains = 1,
    verbose = FALSE,
    seed = 308L
  )

  sc <- moire:::store_schema(fit$model, fit$sampler_args)
  expect_true("latent_genotypes" %in% names(sc))
  expect_equal(sc$latent_genotypes$phases, "sampling")
  expect_equal(
    sc$latent_genotypes$columns,
    list(
      iteration = "INT64",
      phase = "STRING",
      window = "INT64",
      sample_idx = "INT32",
      locus_idx = "INT32",
      alleles = "STRING"
    )
  )

  out_dir <- tempfile("moire-latent-geno-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  store <- export_parquet(fit, out_dir, window = 10L)

  lg_df <- read_store_table(store, "latent_genotypes")
  expect_equal(nrow(lg_df), 2L * 10L * 6L * 3L)
  expect_true(all(grepl("^[01]+$", lg_df$alleles)))
  expect_identical(nchar(lg_df$alleles), allele_counts[lg_df$locus_idx])
  # Missing cell (sample 1, locus 1) encodes as all zeros
  miss_rows <- lg_df$sample_idx == 1L & lg_df$locus_idx == 1L
  expect_true(all(lg_df$alleles[miss_rows] == "000"))

  # Spot-check 1-based bitstring position matches 0-based allele index
  c1_s2_l2_t1 <- fit$chains[[1]]$latent_genotypes[[2]][[2]][[1]]
  first_iter <- min(lg_df$iteration)
  row_check <- lg_df[lg_df$chain == 1L & lg_df$iteration == first_iter &
                       lg_df$sample_idx == 2L & lg_df$locus_idx == 2L, ]
  expected_bits <- rep("0", allele_counts[[2]])
  expected_bits[c1_s2_l2_t1 + 1L] <- "1"
  expect_identical(row_check$alleles, paste0(expected_bits, collapse = ""))

  v <- moire:::fit_view(store, "latent_genotypes")
  for (c_idx in seq_along(fit$chains)) {
    expect_identical(v$chains[[c_idx]]$latent_genotypes,
                     fit$chains[[c_idx]]$latent_genotypes)
  }

  expect_parquet_interop(out_dir)

  # When record_latent_genotypes = FALSE, no latent_genotypes table is written
  # and fit_view returns the same empty step lists as the fit.
  fit_off <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    record_latent_genotypes = FALSE,
    burnin = 5,
    samples_per_chain = 6,
    thin = 2,
    num_chains = 1,
    pt_chains = 1,
    verbose = FALSE,
    seed = 309L
  )
  expect_false("latent_genotypes" %in%
                 names(moire:::store_schema(fit_off$model, fit_off$sampler_args)))
  out_off <- tempfile("moire-latent-geno-off-")
  on.exit(unlink(out_off, recursive = TRUE), add = TRUE)
  store_off <- export_parquet(fit_off, out_off, window = 6L)
  expect_false(dir.exists(file.path(out_off, "chain-01", "latent_genotypes")))
  v_off <- moire:::fit_view(store_off, "latent_genotypes")
  expect_identical(v_off$chains[[1]]$latent_genotypes,
                   fit_off$chains[[1]]$latent_genotypes)
})

test_that("clone_sharing at unlabelled K = 2 exports, interoperates, and round-trips clone fields", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_clone_data(num_samples = 12L, num_loci = 4L, num_alleles = 4L,
                          clone_families = FALSE, seed = 310L)
  fit <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    num_populations = 2L,
    clone_sharing = TRUE,
    burnin = 30,
    samples_per_chain = 40,
    thin = 2,
    num_chains = 2,
    pt_chains = 1,
    verbose = FALSE,
    seed = 310L
  )

  sc <- moire:::store_schema(fit$model, fit$sampler_args)
  expect_true(all(c("sample_clones", "clones", "clone_founders") %in% names(sc)))

  out_dir <- tempfile("moire-clones-k2-unlabelled-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  store <- export_parquet(fit, out_dir, window = 16L)

  v <- moire:::fit_view(store, c(
    "carried_clones", "clone_founders",
    "clone_fill_rate", "clone_concentration", "founder_mismatch_rate"
  ))
  for (c_idx in seq_along(fit$chains)) {
    expect_identical(v$chains[[c_idx]]$carried_clones, fit$chains[[c_idx]]$carried_clones)
    expect_identical(v$chains[[c_idx]]$clone_founders, fit$chains[[c_idx]]$clone_founders)
    expect_equal(v$chains[[c_idx]]$clone_fill_rate,
                 fit$chains[[c_idx]]$clone_fill_rate, tolerance = 1e-12)
    expect_equal(v$chains[[c_idx]]$clone_concentration,
                 fit$chains[[c_idx]]$clone_concentration, tolerance = 1e-12)
    expect_equal(v$chains[[c_idx]]$founder_mismatch_rate,
                 fit$chains[[c_idx]]$founder_mismatch_rate, tolerance = 1e-12)
  }

  # Full unlabelled K = 2 summaries once Ticket 09 population tables/relabel are present
  if ("population" %in% names(sc$samples$columns)) {
    expect_shared_clones_parity(fit, store)
    n_samp <- length(sim$sample_ids)
    sites <- rep(c("X", "Y"), length.out = n_samp)
    xy <- cbind(seq_len(n_samp) * 0.4, (seq_len(n_samp) %% 3L) * 0.8)
    expect_kin_rates_parity(fit, store, sites = sites, coordinates = xy)
    for (mc in c(TRUE, FALSE)) {
      expect_equal(
        summarize_fit(store, merge_chains = mc),
        summarize_fit(fit, merge_chains = mc),
        tolerance = 1e-12
      )
    }
    capture.output(flags_fit <- check_fit(fit, rhat_max = 1.0001, uncertain_pairs = 10))
    capture.output(flags_store <- check_fit(store, rhat_max = 1.0001, uncertain_pairs = 10))
    expect_equal(flags_store, flags_fit, tolerance = 1e-12)
  }

  expect_parquet_interop(out_dir)
  expect_founders_list_int32_interop(out_dir)
})
