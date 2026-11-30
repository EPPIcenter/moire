# Tests for DuckDB SQL population summaries on Parquet run stores:
# summarize_population_weights(), summarize_population_drift(),
# summarize_population_membership(), summarize_population_assignments(),
# and summarize_co_transmission().

pop_sql_copy_dir <- function(src) {
  dst <- tempfile("moire-pop-sql-copy-")
  dir.create(dst, recursive = TRUE, showWarnings = FALSE)
  entries <- list.files(src, all.files = TRUE, no.. = TRUE, full.names = TRUE)
  file.copy(entries, dst, recursive = TRUE)
  dst
}

pop_sql_capture_conditions <- function(expr) {
  msgs <- character(0)
  warns <- character(0)
  val <- withCallingHandlers(
    force(expr),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    },
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(value = val, messages = msgs, warnings = warns)
}

pop_sql_skip_unless_ready <- function() {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")
  skip_if_not_installed("DBI")
  skip_if_not_installed("duckdb")
}

pop_sql_ensure_non_identity <- function(store, k_pop) {
  store <- relabel_populations(store)
  perms <- moire:::resolve_store_relabel_perms(store, moire:::fit_model(store))
  if (!any(perms$old_pop != perms$new_pop)) {
    cyc <- c(seq.int(2L, k_pop), 1L)
    store <- relabel_populations(store, pivot = cyc[store$pivot])
    perms <- moire:::resolve_store_relabel_perms(store, moire:::fit_model(store))
  }
  expect_true(any(perms$old_pop != perms$new_pop))
  store
}

pop_sql_fixtures_ready <- requireNamespace("nanoparquet", quietly = TRUE) &&
  requireNamespace("jsonlite", quietly = TRUE) &&
  requireNamespace("DBI", quietly = TRUE) &&
  requireNamespace("duckdb", quietly = TRUE)

pop_sql_k2_unlab_dir <- NULL
pop_sql_k3_dir <- NULL
pop_sql_k3_fit <- NULL
pop_sql_k2_fixed_dir <- NULL
pop_sql_k2_sf_dir <- NULL
pop_sql_k1_cotrans_dir <- NULL
pop_sql_k2_cotrans_unlab_dir <- NULL
pop_sql_k2_cotrans_fixed_dir <- NULL

if (pop_sql_fixtures_ready) {
  # Shared 2-population simulation data (8 samples, 4 loci)
  k2_sim <- pop_store_test_data(n_per_pop = 4L, n_loci = 4L, n_alleles = 4L,
                                n_pops = 2L, seed = 901L)

  # 1. Unlabelled K = 2 live output_dir store (2 chains, 2 sampling Windows/chain)
  pop_sql_k2_unlab_dir <- tempfile("moire-popsql-k2-unlab-")
  run_mcmc(
    k2_sim,
    is_missing = k2_sim$is_missing,
    num_populations = 2L,
    burnin = 10,
    samples_per_chain = 20,
    thin = 2,
    window = 10,
    num_chains = 2,
    pt_chains = 1,
    output_dir = pop_sql_k2_unlab_dir,
    verbose = FALSE,
    seed = 901L
  )

  # 2. Unlabelled K = 3 with learned_drift_prior = TRUE, 2 chains, 6 sampling
  # Windows per chain (12 Parquet files total for multi-thread testing) and
  # forced non-identity permutation on chain 2; exported from fit for
  # expect_store_population_parity().
  k3_sim <- pop_store_test_data(n_per_pop = 4L, n_loci = 4L, n_alleles = 4L,
                                n_pops = 3L, seed = 902L)
  k3_fit <- run_mcmc(
    k3_sim,
    is_missing = k3_sim$is_missing,
    num_populations = 3L,
    hierarchical_drift = TRUE,
    sample_ancestral = TRUE,
    burnin = 15,
    samples_per_chain = 60,
    thin = 1,
    num_chains = 2,
    pt_chains = 1,
    verbose = FALSE,
    seed = 902L
  )
  perm3 <- c(3L, 1L, 2L)
  inv3 <- order(perm3)
  ch2 <- k3_fit$chains[[2L]]
  ch2$population_labels <- lapply(ch2$population_labels, function(z) perm3[z])
  ch2$population_membership <- lapply(ch2$population_membership, function(ps) {
    lapply(ps, function(m) m[inv3])
  })
  ch2$population_weights <- lapply(ch2$population_weights, function(w) w[inv3])
  ch2$population_drift <- ch2$population_drift[inv3]
  ch2$allele_freqs <- ch2$allele_freqs[inv3]
  k3_fit$chains[[2L]] <- ch2
  pop_sql_k3_fit <- relabel_populations(k3_fit)
  pop_sql_k3_dir <- tempfile("moire-popsql-k3-")
  export_parquet(k3_fit, pop_sql_k3_dir, window = 10L)

  # 3. Fixed labels K = 2 (F-model, site_field = FALSE) with uneven site counts
  # (5 and 4 -> 5/9, 4/9) exercising float32-rounded derived weights.
  set.seed(903L)
  anc_f <- simulate_f_model_freqs(4L, 4L, drift = 0.25)
  sizes_f <- c(5L, 4L)
  parts_f <- lapply(seq_along(sizes_f), function(k) {
    freqs <- simulate_f_model_freqs(drift = 0.3, ancestral = anc_f)
    simulate_data(
      coi_rate = 1.5, num_samples = sizes_f[[k]],
      epsilon_pos = 0.01, epsilon_neg = 0.05, allele_freqs = freqs,
      missingness = 0, sample_ids = paste0(LETTERS[[k]], seq_len(sizes_f[[k]]))
    )
  })
  fixed_sim <- do.call(combine_simulated_data, parts_f)
  fixed_labels <- rep(c("site_A", "site_B"), times = sizes_f)

  pop_sql_k2_fixed_dir <- tempfile("moire-popsql-k2-fixed-")
  run_mcmc(
    fixed_sim,
    population_labels = fixed_labels,
    burnin = 10,
    samples_per_chain = 20,
    thin = 2,
    window = 10,
    num_chains = 2,
    pt_chains = 1,
    output_dir = pop_sql_k2_fixed_dir,
    verbose = FALSE,
    seed = 903L
  )

  # 4. Fixed labels K = 2 with site_field = TRUE (populations/ absent on disk)
  coords_sf <- rbind(site_A = c(0, 0), site_B = c(10, 0))
  pop_sql_k2_sf_dir <- tempfile("moire-popsql-k2-sf-")
  run_mcmc(
    fixed_sim,
    population_labels = fixed_labels,
    site_field = TRUE,
    site_coordinates = coords_sf,
    burnin = 10,
    samples_per_chain = 20,
    thin = 2,
    window = 10,
    num_chains = 2,
    pt_chains = 1,
    output_dir = pop_sql_k2_sf_dir,
    verbose = FALSE,
    seed = 904L
  )

  # 5. Co-transmission K = 1
  k1_sim <- store_test_data(num_samples = 8L, num_loci = 4L, num_alleles = 4L,
                            missing_cell = c(1L, 1L), seed = 905L)
  pop_sql_k1_cotrans_dir <- tempfile("moire-popsql-k1-cotrans-")
  run_mcmc(
    k1_sim,
    is_missing = k1_sim$is_missing,
    co_transmission = TRUE,
    burnin = 10,
    samples_per_chain = 20,
    thin = 2,
    window = 10,
    num_chains = 2,
    pt_chains = 1,
    output_dir = pop_sql_k1_cotrans_dir,
    verbose = FALSE,
    seed = 905L
  )

  # 6. Co-transmission K = 2 unlabelled
  pop_sql_k2_cotrans_unlab_dir <- tempfile("moire-popsql-k2-cotrans-unlab-")
  run_mcmc(
    k2_sim,
    is_missing = k2_sim$is_missing,
    num_populations = 2L,
    co_transmission = TRUE,
    burnin = 10,
    samples_per_chain = 20,
    thin = 2,
    window = 10,
    num_chains = 2,
    pt_chains = 1,
    output_dir = pop_sql_k2_cotrans_unlab_dir,
    verbose = FALSE,
    seed = 906L
  )

  # 7. Co-transmission K = 2 fixed labels (samples.population absent on disk)
  pop_sql_k2_cotrans_fixed_dir <- tempfile("moire-popsql-k2-cotrans-fixed-")
  run_mcmc(
    fixed_sim,
    population_labels = fixed_labels,
    co_transmission = TRUE,
    burnin = 10,
    samples_per_chain = 20,
    thin = 2,
    window = 10,
    num_chains = 2,
    pt_chains = 1,
    output_dir = pop_sql_k2_cotrans_fixed_dir,
    verbose = FALSE,
    seed = 907L
  )
}

test_that("unlabelled K = 2 and K = 3 (learned_drift_prior) match fit_view() and fit with non-identity permutations", {
  pop_sql_skip_unless_ready()

  # K = 2 unlabelled with guaranteed non-identity permutations
  s2 <- pop_sql_ensure_non_identity(open_moire_store(pop_sql_k2_unlab_dir), 2L)
  w2 <- expect_sql_parity(s2, summarize_population_weights)
  d2 <- expect_sql_parity(s2, summarize_population_drift)
  m2 <- expect_sql_parity(s2, summarize_population_membership)
  expect_identical(class(w2$post_occupied), "numeric")
  expect_identical(class(d2$n_steps_occupied), "integer")
  expect_identical(class(m2$modal), "logical")

  # Non-default quantiles
  expect_sql_parity(s2, summarize_population_weights,
                    lower_quantile = 0.1, upper_quantile = 0.9,
                    merge_chains = TRUE)
  expect_sql_parity(s2, summarize_population_drift,
                    lower_quantile = 0.1, upper_quantile = 0.9,
                    merge_chains = TRUE)

  # K = 3 unlabelled with learned_drift_prior = TRUE & non-identity permutations
  s3 <- relabel_populations(open_moire_store(pop_sql_k3_dir))
  perms3 <- moire:::resolve_store_relabel_perms(s3, moire:::fit_model(s3))
  expect_true(any(perms3$old_pop != perms3$new_pop))

  expect_sql_parity(s3, summarize_population_weights)
  d3 <- expect_sql_parity(s3, summarize_population_drift)
  expect_true(all(c(
    "post_drift_prior_mean_lower", "post_drift_prior_mean_mean",
    "post_drift_prior_concentration_lower", "post_drift_prior_concentration_mean"
  ) %in% names(d3)))
  expect_identical(class(d3$n_steps_occupied), "integer")
  expect_sql_parity(s3, summarize_population_membership)

  # Full expect_store_population_parity() against in-memory fit with DuckDB ON
  local({
    local_store_sql(TRUE)
    s3_reopen <- open_moire_store(pop_sql_k3_dir)
    expect_store_population_parity(pop_sql_k3_fit, s3_reopen)
  })

  # summarize_population_assignments() warns its deprecation on both paths
  for (mc in c(TRUE, FALSE)) {
    sql_a <- local({
      local_store_sql(TRUE)
      pop_sql_capture_conditions(
        summarize_population_assignments(s2, merge_chains = mc)
      )
    })
    r_a <- local({
      local_store_sql(FALSE)
      pop_sql_capture_conditions(
        summarize_population_assignments(s2, merge_chains = mc)
      )
    })
    expect_length(sql_a$warnings, 1L)
    expect_match(sql_a$warnings[[1L]], "deprecated")
    expect_identical(sql_a$warnings, r_a$warnings)
    expect_equal(sql_a$value, r_a$value, tolerance = 1e-12)
    expect_identical(lapply(sql_a$value, class), lapply(r_a$value, class))
  }

  # Positive check: DuckDB path actually runs with_store_sql() for all 4 summaries
  real_with_sql <- moire:::with_store_sql
  sql_calls <- 0L
  local({
    local_store_sql(TRUE)
    testthat::local_mocked_bindings(
      with_store_sql = function(store, fn) {
        sql_calls <<- sql_calls + 1L
        real_with_sql(store, fn)
      },
      .package = "moire"
    )
    summarize_population_weights(s3)
    summarize_population_drift(s3)
    summarize_population_membership(s3)
    suppressWarnings(summarize_population_assignments(s3))
    expect_identical(sql_calls, 4L)
  })
})

test_that("multi-thread DuckDB (4 vs 1 threads) is bit-identical and matches fit_view()", {
  pop_sql_skip_unless_ready()

  s3 <- open_moire_store(pop_sql_k3_dir)
  ct2 <- pop_sql_ensure_non_identity(
    open_moire_store(pop_sql_k2_cotrans_unlab_dir), 2L
  )

  old_threads <- getOption("moire.duckdb_threads")
  on.exit(options(moire.duckdb_threads = old_threads), add = TRUE)

  # Parity against fit_view() with 4 threads on multi-window K = 3 store
  options(moire.duckdb_threads = 4L)
  expect_sql_parity(s3, summarize_population_weights)
  expect_sql_parity(s3, summarize_population_drift)
  expect_sql_parity(s3, summarize_population_membership)
  expect_sql_parity(ct2, summarize_co_transmission)

  # 1-thread vs 4-thread stability across all four summaries: exact identity
  # for keys/quantiles/occupancy/modal and <= 1e-14 on two-pass means.
  expect_thread_match <- function(a, b) {
    expect_identical(names(a), names(b))
    expect_identical(lapply(a, class), lapply(b, class))
    mean_cols <- grep("(_mean|^post_prob)$", names(a), value = TRUE)
    exact_cols <- setdiff(names(a), mean_cols)
    expect_identical(a[exact_cols], b[exact_cols])
    expect_equal(a[mean_cols], b[mean_cols], tolerance = 1e-14)
  }

  local_store_sql(TRUE)
  for (mc in c(TRUE, FALSE)) {
    options(moire.duckdb_threads = 1L)
    w_t1 <- summarize_population_weights(s3, merge_chains = mc)
    d_t1 <- summarize_population_drift(s3, merge_chains = mc)
    m_t1 <- summarize_population_membership(s3, merge_chains = mc)
    c_t1 <- summarize_co_transmission(ct2, merge_chains = mc)

    options(moire.duckdb_threads = 4L)
    w_t4 <- summarize_population_weights(s3, merge_chains = mc)
    d_t4 <- summarize_population_drift(s3, merge_chains = mc)
    m_t4 <- summarize_population_membership(s3, merge_chains = mc)
    c_t4 <- summarize_co_transmission(ct2, merge_chains = mc)

    expect_thread_match(w_t1, w_t4)
    expect_thread_match(d_t1, d_t4)
    expect_thread_match(m_t1, m_t4)
    expect_thread_match(c_t1, c_t4)
  }
})

test_that("fixed labels (F-model and site_field) synthesize weights/membership and match site_field drift error", {
  pop_sql_skip_unless_ready()

  # Fixed labels F-model: populations.weight omitted on disk
  s_fixed <- open_moire_store(pop_sql_k2_fixed_dir)
  sc_fixed <- moire:::store_schema(
    moire:::fit_model(s_fixed), s_fixed$analysis$sampler_args
  )
  expect_false("weight" %in% names(sc_fixed$populations$columns))
  expect_false("population_membership" %in% names(sc_fixed))

  w_fixed <- expect_sql_parity(s_fixed, summarize_population_weights)
  expect_equal(
    w_fixed$post_weight_mean[w_fixed$chain == 1L],
    moire:::round_to_float32(c(5, 4) / 9),
    tolerance = 0
  )
  expect_identical(w_fixed$post_occupied[w_fixed$chain == 1L], c(1, 1))
  expect_sql_parity(s_fixed, summarize_population_drift)
  expect_sql_parity(s_fixed, summarize_population_membership)

  # Fixed labels with site_field = TRUE: populations/ absent on disk
  s_sf <- open_moire_store(pop_sql_k2_sf_dir)
  for (rd in s_sf$run_dirs) {
    expect_false(dir.exists(file.path(rd, "populations")))
  }
  expect_sql_parity(s_sf, summarize_population_weights)
  expect_sql_parity(s_sf, summarize_population_membership)

  # site_field drift error matches fit_view() verbatim
  expected_err <- "fit does not hold field(s) for its model: population_drift"
  sql_err <- tryCatch(
    local({
      local_store_sql(TRUE)
      summarize_population_drift(s_sf)
    }),
    error = conditionMessage
  )
  r_err <- tryCatch(
    local({
      local_store_sql(FALSE)
      summarize_population_drift(s_sf)
    }),
    error = conditionMessage
  )
  expect_identical(sql_err, expected_err)
  expect_identical(sql_err, r_err)
})

test_that("summarize_co_transmission() SQL matches fit_view() for K = 1, K = 2 unlabelled, and K = 2 fixed labels", {
  pop_sql_skip_unless_ready()

  # K = 1 co-transmission
  ct1 <- open_moire_store(pop_sql_k1_cotrans_dir)
  res1 <- expect_sql_parity(ct1, summarize_co_transmission)
  expect_identical(class(res1$n_steps_occupied), "integer")
  expect_sql_parity(ct1, summarize_co_transmission,
                    lower_quantile = 0.1, upper_quantile = 0.9,
                    merge_chains = TRUE)

  # K = 2 unlabelled co-transmission with non-identity permutations
  ct2 <- pop_sql_ensure_non_identity(
    open_moire_store(pop_sql_k2_cotrans_unlab_dir), 2L
  )
  res2 <- expect_sql_parity(ct2, summarize_co_transmission)
  expect_identical(class(res2$n_steps_occupied), "integer")

  # K = 2 fixed-labels co-transmission (samples.population absent on disk)
  ct2_fixed <- open_moire_store(pop_sql_k2_cotrans_fixed_dir)
  sc_ctf <- moire:::store_schema(
    moire:::fit_model(ct2_fixed), ct2_fixed$analysis$sampler_args
  )
  expect_false("population" %in% names(sc_ctf$samples$columns))
  res2_f <- expect_sql_parity(ct2_fixed, summarize_co_transmission)
  expect_identical(class(res2_f$n_steps_occupied), "integer")

  # Positive check: with_store_sql() invoked for co-transmission
  real_with_sql <- moire:::with_store_sql
  sql_calls <- 0L
  local({
    local_store_sql(TRUE)
    testthat::local_mocked_bindings(
      with_store_sql = function(store, fn) {
        sql_calls <<- sql_calls + 1L
        real_with_sql(store, fn)
      },
      .package = "moire"
    )
    summarize_co_transmission(ct1)
    summarize_co_transmission(ct2)
    summarize_co_transmission(ct2_fixed)
    expect_identical(sql_calls, 3L)
  })

  # Non-co-transmission store errors identically
  s2 <- open_moire_store(pop_sql_k2_unlab_dir)
  local_store_sql(TRUE)
  expect_error(
    summarize_co_transmission(s2),
    "these results were not fit with `co_transmission = TRUE`"
  )
})

test_that("unoccupied populations (partial and total), tied modal membership, and NaN values match fit_view()", {
  pop_sql_skip_unless_ready()

  samp_sch <- nanoparquet::parquet_schema(
    iteration = "INT64", phase = "STRING", window = "INT64",
    sample_idx = "INT32", coi = "INT32", relatedness = "FLOAT",
    effective_coi = "DOUBLE", eps_pos = "FLOAT", eps_neg = "FLOAT",
    population = "INT32"
  )

  # 1. Partially unoccupied population (pop 2 unoccupied on first half of draws)
  part_dir <- pop_sql_copy_dir(pop_sql_k2_unlab_dir)
  on.exit(unlink(part_dir, recursive = TRUE), add = TRUE)
  unlink(file.path(part_dir, "relabel"), recursive = TRUE)
  for (ch in c("chain-01", "chain-02")) {
    sfiles <- moire:::table_files(file.path(part_dir, ch), "samples",
                                  phase = "sampling")
    df1 <- as.data.frame(nanoparquet::read_parquet(sfiles[[1L]]),
                         stringsAsFactors = FALSE)
    df1$population <- 1L
    nanoparquet::write_parquet(df1, sfiles[[1L]], schema = samp_sch,
                               compression = "zstd")
    # Ensure window 2 has both pop 1 and pop 2 occupied
    df2 <- as.data.frame(nanoparquet::read_parquet(sfiles[[2L]]),
                         stringsAsFactors = FALSE)
    df2$population <- ifelse(df2$sample_idx <= 4L, 1L, 2L)
    nanoparquet::write_parquet(df2, sfiles[[2L]], schema = samp_sch,
                               compression = "zstd")
  }
  part_store <- open_moire_store(part_dir)
  w_part <- expect_sql_parity(part_store, summarize_population_weights)
  d_part <- expect_sql_parity(part_store, summarize_population_drift)
  expect_sql_parity(part_store, summarize_population_membership)
  expect_true(any(w_part$post_occupied > 0 & w_part$post_occupied < 1))
  expect_true(any(d_part$n_steps_occupied > 0L & d_part$n_steps_occupied < 10L))

  # 2. Completely unoccupied population (pop 2 never occupied)
  unocc_dir <- pop_sql_copy_dir(pop_sql_k2_unlab_dir)
  on.exit(unlink(unocc_dir, recursive = TRUE), add = TRUE)
  unlink(file.path(unocc_dir, "relabel"), recursive = TRUE)
  for (ch in c("chain-01", "chain-02")) {
    sfiles <- moire:::table_files(file.path(unocc_dir, ch), "samples",
                                  phase = "sampling")
    for (f in sfiles) {
      df <- as.data.frame(nanoparquet::read_parquet(f), stringsAsFactors = FALSE)
      df$population <- 1L
      nanoparquet::write_parquet(df, f, schema = samp_sch, compression = "zstd")
    }
  }
  unocc_store <- open_moire_store(unocc_dir)
  w_unocc <- expect_sql_parity(unocc_store, summarize_population_weights)
  d_unocc <- expect_sql_parity(unocc_store, summarize_population_drift)
  pop2_w <- w_unocc[w_unocc$population == 2L, , drop = FALSE]
  pop2_d <- d_unocc[d_unocc$population == 2L, , drop = FALSE]
  expect_true(all(pop2_w$post_occupied == 0))
  expect_true(all(pop2_d$n_steps_occupied == 0L))
  expect_true(all(is.na(pop2_d$post_drift_mean)))
  expect_false(any(is.nan(pop2_d$post_drift_mean)))

  # 3. Partially unoccupied co-transmission K = 2 store
  ct_part_dir <- pop_sql_copy_dir(pop_sql_k2_cotrans_unlab_dir)
  on.exit(unlink(ct_part_dir, recursive = TRUE), add = TRUE)
  unlink(file.path(ct_part_dir, "relabel"), recursive = TRUE)
  ct_samp_sch <- nanoparquet::parquet_schema(
    iteration = "INT64", phase = "STRING", window = "INT64",
    sample_idx = "INT32", coi = "INT32", relatedness = "FLOAT",
    effective_coi = "DOUBLE", eps_pos = "FLOAT", eps_neg = "FLOAT",
    population = "INT32", co_transmitting = "INT32"
  )
  for (ch in c("chain-01", "chain-02")) {
    sfiles <- moire:::table_files(file.path(ct_part_dir, ch), "samples",
                                  phase = "sampling")
    df1 <- as.data.frame(nanoparquet::read_parquet(sfiles[[1L]]),
                         stringsAsFactors = FALSE)
    df1$population <- 1L
    nanoparquet::write_parquet(df1, sfiles[[1L]], schema = ct_samp_sch,
                               compression = "zstd")
    df2 <- as.data.frame(nanoparquet::read_parquet(sfiles[[2L]]),
                         stringsAsFactors = FALSE)
    df2$population <- ifelse(df2$sample_idx <= 4L, 1L, 2L)
    nanoparquet::write_parquet(df2, sfiles[[2L]], schema = ct_samp_sch,
                               compression = "zstd")
  }
  ct_part_store <- open_moire_store(ct_part_dir)
  ct_part_res <- expect_sql_parity(ct_part_store, summarize_co_transmission)
  expect_true(any(ct_part_res$n_steps_occupied > 0L & ct_part_res$n_steps_occupied < 10L))

  # 4. Tied modal membership probabilities: both populations marked modal = TRUE
  tie_dir <- pop_sql_copy_dir(pop_sql_k2_unlab_dir)
  on.exit(unlink(tie_dir, recursive = TRUE), add = TRUE)
  memb_sch <- nanoparquet::parquet_schema(
    iteration = "INT64", phase = "STRING", window = "INT64",
    sample_idx = "INT32", population = "INT32", prob = "FLOAT"
  )
  for (ch in c("chain-01", "chain-02")) {
    mfiles <- moire:::table_files(file.path(tie_dir, ch),
                                  "population_membership", phase = "sampling")
    for (f in mfiles) {
      df <- as.data.frame(nanoparquet::read_parquet(f), stringsAsFactors = FALSE)
      df$prob[df$sample_idx == 1L] <- 0.5
      nanoparquet::write_parquet(df, f, schema = memb_sch, compression = "zstd")
    }
  }
  tie_store <- open_moire_store(tie_dir)
  m_tie <- expect_sql_parity(tie_store, summarize_population_membership)
  s1_id <- moire:::fit_sample_ids(tie_store)[[1L]]
  s1_rows <- m_tie[m_tie$sample_id == s1_id, , drop = FALSE]
  expect_true(all(s1_rows$modal))

  # 5. NaN in populations.weight and populations.drift dropped identically
  nan_dir <- pop_sql_copy_dir(pop_sql_k2_unlab_dir)
  on.exit(unlink(nan_dir, recursive = TRUE), add = TRUE)
  pop_sch <- nanoparquet::parquet_schema(
    iteration = "INT64", phase = "STRING", window = "INT64",
    population = "INT32", weight = "FLOAT", drift = "FLOAT"
  )
  pfiles <- moire:::table_files(file.path(nan_dir, "chain-01"),
                                "populations", phase = "sampling")
  pdf <- as.data.frame(nanoparquet::read_parquet(pfiles[[1L]]),
                       stringsAsFactors = FALSE)
  pdf$weight[[1L]] <- NaN
  pdf$drift[[1L]] <- NaN
  nanoparquet::write_parquet(pdf, pfiles[[1L]], schema = pop_sch,
                             compression = "zstd")
  nan_store <- open_moire_store(nan_dir)
  expect_sql_parity(nan_store, summarize_population_weights, merge_chains = TRUE)
  expect_sql_parity(nan_store, summarize_population_drift, merge_chains = TRUE)
})

test_that("mid-run chain skip, unequal draws, burn-in-only error, and standalone Run error match fit_view()", {
  pop_sql_skip_unless_ready()

  # Mid-run unlabelled K = 2 with chain-01 skipped and non-identity perms on chain-02
  mid_dir <- pop_sql_copy_dir(pop_sql_k2_unlab_dir)
  on.exit(unlink(mid_dir, recursive = TRUE), add = TRUE)
  drop_sampling_windows(mid_dir, chain = 1L, keep = 0L)
  run2 <- relabel_populations(open_moire_store(file.path(mid_dir, "chain-02")))
  flipped <- 3L - run2$pivot
  mid_store <- relabel_populations(open_moire_store(mid_dir), pivot = flipped)
  perms_mid <- moire:::resolve_store_relabel_perms(
    mid_store, moire:::fit_model(mid_store)
  )
  expect_true(any(perms_mid$old_pop != perms_mid$new_pop))
  expect_identical(unique(perms_mid$chain), 2L)

  for (fn in list(summarize_population_weights, summarize_population_drift,
                  summarize_population_membership)) {
    for (mc in c(TRUE, FALSE)) {
      sql_res <- local({
        local_store_sql(TRUE)
        pop_sql_capture_conditions(fn(mid_store, merge_chains = mc))
      })
      r_res <- local({
        local_store_sql(FALSE)
        pop_sql_capture_conditions(fn(mid_store, merge_chains = mc))
      })
      expect_length(sql_res$messages, 1L)
      expect_identical(sql_res$messages, r_res$messages)
      expect_length(sql_res$warnings, 0L)
      expect_equal(sql_res$value, r_res$value, tolerance = 1e-12)
      expect_identical(lapply(sql_res$value, class), lapply(r_res$value, class))
      if (!mc) {
        expect_identical(unique(sql_res$value$chain), 2L)
      }
    }
  }

  # Mid-run fixed-labels store (verifies C4 synthesized path preserves chain = 2L)
  mid_fixed_dir <- pop_sql_copy_dir(pop_sql_k2_sf_dir)
  on.exit(unlink(mid_fixed_dir, recursive = TRUE), add = TRUE)
  drop_sampling_windows(mid_fixed_dir, chain = 1L, keep = 0L)
  mid_fixed <- open_moire_store(mid_fixed_dir)
  for (fn in list(summarize_population_weights, summarize_population_membership)) {
    sql_f <- local({
      local_store_sql(TRUE)
      pop_sql_capture_conditions(fn(mid_fixed, merge_chains = FALSE))
    })
    r_f <- local({
      local_store_sql(FALSE)
      pop_sql_capture_conditions(fn(mid_fixed, merge_chains = FALSE))
    })
    expect_length(sql_f$messages, 1L)
    expect_identical(sql_f$messages, r_f$messages)
    expect_equal(sql_f$value, r_f$value, tolerance = 1e-12)
    expect_identical(unique(sql_f$value$chain), 2L)
  }

  # Unequal draw counts: membership averages chain means with equal weight,
  # weights/drift pool draws; warning fires once on both paths.
  uneq_dir <- pop_sql_copy_dir(pop_sql_k2_unlab_dir)
  on.exit(unlink(uneq_dir, recursive = TRUE), add = TRUE)
  drop_sampling_windows(uneq_dir, chain = 1L, keep = 1L)
  uneq_store <- open_moire_store(uneq_dir)
  for (fn in list(summarize_population_weights, summarize_population_drift,
                  summarize_population_membership)) {
    sql_u <- local({
      local_store_sql(TRUE)
      pop_sql_capture_conditions(fn(uneq_store, merge_chains = TRUE))
    })
    r_u <- local({
      local_store_sql(FALSE)
      pop_sql_capture_conditions(fn(uneq_store, merge_chains = TRUE))
    })
    expect_length(sql_u$warnings, 1L)
    expect_identical(sql_u$warnings, r_u$warnings)
    expect_equal(sql_u$value, r_u$value, tolerance = 1e-12)
  }

  # All chains still in burn-in: errors cleanly on SQL path
  drop_sampling_windows(mid_dir, chain = 2L, keep = 0L)
  empty_store <- open_moire_store(mid_dir)
  local({
    local_store_sql(TRUE)
    for (fn in list(summarize_population_weights, summarize_population_drift,
                    summarize_population_membership)) {
      expect_error(fn(empty_store), "No chain has sampling draws yet")
    }
  })

  # Standalone Run without analysis.rds fails before SQL dispatch
  solo_dir <- tempfile("moire-popsql-solo-")
  dir.create(solo_dir, recursive = TRUE)
  on.exit(unlink(solo_dir, recursive = TRUE), add = TRUE)
  src_run <- file.path(pop_sql_k2_unlab_dir, "chain-01")
  file.copy(list.files(src_run, all.files = TRUE, no.. = TRUE, full.names = TRUE),
            solo_dir, recursive = TRUE)
  solo_store <- open_moire_store(solo_dir)
  local({
    local_store_sql(TRUE)
    for (fn in list(summarize_population_weights, summarize_population_drift,
                    summarize_population_membership, summarize_co_transmission)) {
      expect_error(fn(solo_store), "analysis\\.rds")
    }
  })
})
