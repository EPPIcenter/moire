# Tests for the optional DuckDB SQL engine and per-sample + population-COI
# summaries on Parquet run stores.

sql_copy_store_dir <- function(src) {
  dst <- tempfile("moire-sql-copy-")
  dir.create(dst, recursive = TRUE, showWarnings = FALSE)
  entries <- list.files(src, all.files = TRUE, no.. = TRUE, full.names = TRUE)
  file.copy(entries, dst, recursive = TRUE)
  dst
}

sql_capture_conditions <- function(expr) {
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

sql_skip_unless_ready <- function() {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")
  skip_if_not_installed("DBI")
  skip_if_not_installed("duckdb")
}

# Build minimal immutable store fixtures once per file and share across tests.
sql_fixtures_ready <- requireNamespace("nanoparquet", quietly = TRUE) &&
  requireNamespace("jsonlite", quietly = TRUE) &&
  requireNamespace("DBI", quietly = TRUE) &&
  requireNamespace("duckdb", quietly = TRUE)

sql_k1_rel_dir <- NULL
sql_k1_indep_dir <- NULL
sql_k1_cotrans_dir <- NULL
sql_k2_unlabelled_dir <- NULL
sql_k2_fixed_dir <- NULL

if (sql_fixtures_ready) {
  # 1. K = 1 related strains, 2 chains, with missing cell + locus ties
  k1_sim <- store_test_data(num_samples = 8L, num_loci = 4L, num_alleles = 4L,
                            missing_cell = c(1L, 1L), seed = 701L)
  sql_k1_rel_dir <- tempfile("moire-sql-k1-rel-")
  run_mcmc(
    k1_sim,
    is_missing = k1_sim$is_missing,
    allow_relatedness = TRUE,
    burnin = 10,
    samples_per_chain = 20,
    thin = 2,
    window = 10,
    num_chains = 2,
    pt_chains = 1,
    output_dir = sql_k1_rel_dir,
    verbose = FALSE,
    seed = 701L
  )

  # 2. K = 1 independent strains (allow_relatedness = FALSE) with at least one
  # monoclonal sample (1 allele at every locus) and one polyclonal sample.
  set.seed(702L)
  indep_sim <- simulate_data(
    coi_rate = 1.2,
    num_samples = 6L,
    epsilon_pos = 0.001,
    epsilon_neg = 0.05,
    locus_freq_alphas = rep(list(rep(1, 5)), 4)
  )
  for (l in seq_along(indep_sim$data)) {
    # Sample 1: monoclonal (1 allele called at every locus -> coi == 1 draws)
    v1 <- integer(length(indep_sim$data[[l]][[1L]]))
    names(v1) <- names(indep_sim$data[[l]][[1L]])
    v1[[1L]] <- 1L
    indep_sim$data[[l]][[1L]] <- v1
    # Sample 2: strongly polyclonal (3 alleles called at every locus -> coi > 1)
    v2 <- integer(length(indep_sim$data[[l]][[2L]]))
    names(v2) <- names(indep_sim$data[[l]][[2L]])
    v2[1:3] <- 1L
    indep_sim$data[[l]][[2L]] <- v2
  }
  sql_k1_indep_dir <- tempfile("moire-sql-k1-indep-")
  run_mcmc(
    indep_sim,
    allow_relatedness = FALSE,
    burnin = 10,
    samples_per_chain = 20,
    thin = 2,
    window = 10,
    num_chains = 1,
    pt_chains = 1,
    output_dir = sql_k1_indep_dir,
    verbose = FALSE,
    seed = 702L
  )

  # 3. K = 1 co-transmission
  sql_k1_cotrans_dir <- tempfile("moire-sql-k1-cotrans-")
  run_mcmc(
    k1_sim,
    is_missing = k1_sim$is_missing,
    co_transmission = TRUE,
    burnin = 10,
    samples_per_chain = 20,
    thin = 2,
    window = 10,
    num_chains = 1,
    pt_chains = 1,
    output_dir = sql_k1_cotrans_dir,
    verbose = FALSE,
    seed = 703L
  )

  # 4. K = 2 unlabelled + population_coi = TRUE, 2 chains
  k2_sim <- pop_store_test_data(n_per_pop = 4L, n_loci = 4L, n_alleles = 4L,
                                n_pops = 2L, seed = 704L)
  sql_k2_unlabelled_dir <- tempfile("moire-sql-k2-unlab-")
  run_mcmc(
    k2_sim,
    is_missing = k2_sim$is_missing,
    num_populations = 2L,
    population_coi = TRUE,
    burnin = 10,
    samples_per_chain = 20,
    thin = 2,
    window = 10,
    num_chains = 2,
    pt_chains = 1,
    output_dir = sql_k2_unlabelled_dir,
    verbose = FALSE,
    seed = 704L
  )

  # 5. K = 2 fixed labels, 2 chains
  sql_k2_fixed_dir <- tempfile("moire-sql-k2-fixed-")
  run_mcmc(
    k2_sim,
    is_missing = k2_sim$is_missing,
    population_labels = rep(c("site_A", "site_B"), each = 4L),
    burnin = 10,
    samples_per_chain = 20,
    thin = 2,
    window = 10,
    num_chains = 2,
    pt_chains = 1,
    output_dir = sql_k2_fixed_dir,
    verbose = FALSE,
    seed = 705L
  )
}

test_that("per-sample SQL summaries match fit_view() on K = 1 related 2-chain store and naive COI edge cases", {
  sql_skip_unless_ready()

  store <- open_moire_store(sql_k1_rel_dir)

  expect_sql_parity(store, summarize_coi)
  expect_sql_parity(store, summarize_coi, naive_offset = 1)
  expect_sql_parity(store, summarize_coi, naive_offset = 3)
  coi_oob <- expect_sql_parity(store, summarize_coi, naive_offset = 10)
  expect_true(all(is.na(coi_oob$offset_naive_coi)))
  expect_identical(class(coi_oob$naive_coi), "integer")
  expect_identical(class(coi_oob$offset_naive_coi), "numeric")

  expect_sql_parity(store, summarize_effective_coi)
  expect_sql_parity(store, summarize_relatedness)
  expect_sql_parity(store, summarize_epsilon_pos)
  expect_sql_parity(store, summarize_epsilon_neg)

  # Non-default quantiles
  expect_sql_parity(store, summarize_effective_coi,
                    lower_quantile = 0.1, upper_quantile = 0.9)
})

test_that("per-sample SQL summaries match fit_view() on allow_relatedness = FALSE and co_transmission", {
  sql_skip_unless_ready()

  # allow_relatedness = FALSE (independent_strains)
  indep_dir <- sql_copy_store_dir(sql_k1_indep_dir)
  on.exit(unlink(indep_dir, recursive = TRUE), add = TRUE)
  # Ensure sample 1 has coi == 1 in every sampling draw so NA_real_ empty-group
  # handling is exercised explicitly (M2), while sample 2 has coi > 1 (0.0).
  samp_files <- moire:::table_files(file.path(indep_dir, "chain-01"),
                                    "samples", phase = "sampling")
  for (f in samp_files) {
    df <- as.data.frame(nanoparquet::read_parquet(f), stringsAsFactors = FALSE)
    sch <- nanoparquet::parquet_schema(
      iteration = "INT64", phase = "STRING", window = "INT64",
      sample_idx = "INT32", coi = "INT32", effective_coi = "DOUBLE",
      eps_pos = "FLOAT", eps_neg = "FLOAT"
    )
    df$coi[df$sample_idx == 1L] <- 1L
    df$effective_coi[df$sample_idx == 1L] <- 1.0
    df$coi[df$sample_idx == 2L] <- 3L
    df$effective_coi[df$sample_idx == 2L] <- 3.0
    nanoparquet::write_parquet(df, f, schema = sch, compression = "zstd")
  }
  indep_store <- open_moire_store(indep_dir)

  rel_indep <- expect_sql_parity(indep_store, summarize_relatedness)
  expect_true(is.na(rel_indep$post_relatedness_mean[[1L]]))
  expect_false(is.nan(rel_indep$post_relatedness_mean[[1L]]))
  expect_identical(rel_indep$post_relatedness_mean[[2L]], 0.0)

  expect_sql_parity(indep_store, summarize_coi)
  expect_sql_parity(indep_store, summarize_effective_coi)
  expect_sql_parity(indep_store, summarize_epsilon_pos)
  expect_sql_parity(indep_store, summarize_epsilon_neg)

  # co_transmission = TRUE
  cotrans_store <- open_moire_store(sql_k1_cotrans_dir)
  expect_sql_parity(cotrans_store, summarize_coi)
  expect_sql_parity(cotrans_store, summarize_effective_coi)
  expect_sql_parity(cotrans_store, summarize_relatedness)
  expect_sql_parity(cotrans_store, summarize_epsilon_pos)
  expect_sql_parity(cotrans_store, summarize_epsilon_neg)
})

test_that("summarize_population_coi() SQL matches fit_view() for unlabelled (non-identity perms), fixed labels, population_coi, and unoccupied pops", {
  sql_skip_unless_ready()

  # Unlabelled K = 2 with population_coi = TRUE; guarantee non-identity perms
  unlab_store <- open_moire_store(sql_k2_unlabelled_dir)
  unlab_store <- relabel_populations(unlab_store)
  perms <- moire:::resolve_store_relabel_perms(
    unlab_store, moire:::fit_model(unlab_store)
  )
  if (!any(perms$old_pop != perms$new_pop)) {
    flipped <- 3L - unlab_store$pivot
    unlab_store <- relabel_populations(unlab_store, pivot = flipped)
    perms <- moire:::resolve_store_relabel_perms(
      unlab_store, moire:::fit_model(unlab_store)
    )
  }
  expect_true(any(perms$old_pop != perms$new_pop))

  pop_coi_unlab <- expect_sql_parity(unlab_store, summarize_population_coi)
  expect_identical(class(pop_coi_unlab$n_steps_occupied), "integer")
  expect_sql_parity(unlab_store, summarize_coi)
  expect_sql_parity(unlab_store, summarize_effective_coi)

  # Re-opened handle loading persisted relabel/permutations.parquet from disk
  reopened_unlab <- open_moire_store(sql_k2_unlabelled_dir)
  expect_null(reopened_unlab$relabel$permutations)
  expect_true(isTRUE(reopened_unlab$relabel$persisted))
  expect_sql_parity(reopened_unlab, summarize_population_coi)

  # 1 vs 4 threads bit-identity on summarize_population_coi() (M2)
  old_threads <- getOption("moire.duckdb_threads")
  on.exit(options(moire.duckdb_threads = old_threads), add = TRUE)
  local_store_sql(TRUE)
  options(moire.duckdb_threads = 1L)
  r_t1 <- summarize_population_coi(unlab_store, merge_chains = FALSE)
  options(moire.duckdb_threads = 4L)
  r_t4 <- summarize_population_coi(unlab_store, merge_chains = FALSE)
  expect_identical(r_t1, r_t4)

  # Fixed labels K = 2
  fixed_store <- open_moire_store(sql_k2_fixed_dir)
  pop_coi_fixed <- expect_sql_parity(fixed_store, summarize_population_coi)
  expect_identical(class(pop_coi_fixed$n_steps_occupied), "integer")
  expect_sql_parity(fixed_store, summarize_effective_coi)

  # Empty / unoccupied population: rewrite all labels to population 1 on a copy
  unocc_dir <- sql_copy_store_dir(sql_k2_unlabelled_dir)
  on.exit(unlink(unocc_dir, recursive = TRUE), add = TRUE)
  unlink(file.path(unocc_dir, "relabel"), recursive = TRUE)
  for (ch in c("chain-01", "chain-02")) {
    sfiles <- moire:::table_files(file.path(unocc_dir, ch), "samples",
                                  phase = "sampling")
    for (f in sfiles) {
      df <- as.data.frame(nanoparquet::read_parquet(f), stringsAsFactors = FALSE)
      sch <- nanoparquet::parquet_schema(
        iteration = "INT64", phase = "STRING", window = "INT64",
        sample_idx = "INT32", coi = "INT32", relatedness = "FLOAT",
        effective_coi = "DOUBLE", eps_pos = "FLOAT", eps_neg = "FLOAT",
        population = "INT32"
      )
      df$population <- 1L
      nanoparquet::write_parquet(df, f, schema = sch, compression = "zstd")
    }
  }
  unocc_store <- open_moire_store(unocc_dir)
  res_unocc <- expect_sql_parity(unocc_store, summarize_population_coi)
  pop2 <- res_unocc[res_unocc$population == 2L, , drop = FALSE]
  expect_true(all(pop2$n_steps_occupied == 0L))
  expect_true(all(is.na(pop2$post_population_coi_mean)))
  expect_false(any(is.nan(pop2$post_population_coi_mean)))
})

test_that("mid-run, unequal-chain, and burn-in-only stores match fit_view() with Run numbers and single notices", {
  sql_skip_unless_ready()

  # Mid-run K = 1: skip chain-01, keep chain = 2L, skip message fires once
  mid_k1_dir <- sql_copy_store_dir(sql_k1_rel_dir)
  on.exit(unlink(mid_k1_dir, recursive = TRUE), add = TRUE)
  drop_sampling_windows(mid_k1_dir, chain = 1L, keep = 0L)
  mid_k1 <- open_moire_store(mid_k1_dir)

  for (fn in list(summarize_coi, summarize_effective_coi, summarize_relatedness,
                  summarize_epsilon_pos, summarize_epsilon_neg)) {
    for (mc in c(TRUE, FALSE)) {
      sql_res <- local({
        local_store_sql(TRUE)
        sql_capture_conditions(fn(mid_k1, merge_chains = mc))
      })
      r_res <- local({
        local_store_sql(FALSE)
        sql_capture_conditions(fn(mid_k1, merge_chains = mc))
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

  # Mid-run K = 2 with non-identity relabelling: chain = 2L preserved
  mid_k2_dir <- sql_copy_store_dir(sql_k2_unlabelled_dir)
  on.exit(unlink(mid_k2_dir, recursive = TRUE), add = TRUE)
  drop_sampling_windows(mid_k2_dir, chain = 1L, keep = 0L)
  run2 <- relabel_populations(open_moire_store(file.path(mid_k2_dir, "chain-02")))
  flipped <- 3L - run2$pivot
  mid_k2 <- relabel_populations(open_moire_store(mid_k2_dir), pivot = flipped)
  for (mc in c(TRUE, FALSE)) {
    sql_p <- local({
      local_store_sql(TRUE)
      sql_capture_conditions(summarize_population_coi(mid_k2, merge_chains = mc))
    })
    r_p <- local({
      local_store_sql(FALSE)
      sql_capture_conditions(summarize_population_coi(mid_k2, merge_chains = mc))
    })
    expect_length(sql_p$messages, 1L)
    expect_identical(sql_p$messages, r_p$messages)
    expect_equal(sql_p$value, r_p$value, tolerance = 1e-12)
    if (!mc) {
      expect_identical(unique(sql_p$value$chain), 2L)
    }
  }

  # Unequal draw counts: warning fires once and values agree
  uneq_dir <- sql_copy_store_dir(sql_k1_rel_dir)
  on.exit(unlink(uneq_dir, recursive = TRUE), add = TRUE)
  drop_sampling_windows(uneq_dir, chain = 1L, keep = 1L)
  uneq <- open_moire_store(uneq_dir)
  sql_u <- local({
    local_store_sql(TRUE)
    sql_capture_conditions(summarize_effective_coi(uneq, merge_chains = TRUE))
  })
  r_u <- local({
    local_store_sql(FALSE)
    sql_capture_conditions(summarize_effective_coi(uneq, merge_chains = TRUE))
  })
  expect_length(sql_u$warnings, 1L)
  expect_identical(sql_u$warnings, r_u$warnings)
  expect_equal(sql_u$value, r_u$value, tolerance = 1e-12)

  # All chains still in burn-in: errors cleanly on SQL path
  drop_sampling_windows(mid_k1_dir, chain = 2L, keep = 0L)
  empty_store <- open_moire_store(mid_k1_dir)
  local_store_sql(TRUE)
  expect_error(
    summarize_coi(empty_store),
    "No chain has sampling draws yet"
  )
})

test_that("NaN values in a Window Parquet file are dropped identically on both paths", {
  sql_skip_unless_ready()

  nan_dir <- sql_copy_store_dir(sql_k1_rel_dir)
  on.exit(unlink(nan_dir, recursive = TRUE), add = TRUE)

  sch <- nanoparquet::parquet_schema(
    iteration = "INT64", phase = "STRING", window = "INT64",
    sample_idx = "INT32", coi = "INT32", relatedness = "FLOAT",
    effective_coi = "DOUBLE", eps_pos = "FLOAT", eps_neg = "FLOAT"
  )
  # Inject one NaN into sample 1 in chain-01's first sampling window, and set
  # ALL eps_pos draws of sample 2 across both chains to NaN (empty finite group).
  c1_files <- moire:::table_files(file.path(nan_dir, "chain-01"),
                                  "samples", phase = "sampling")
  c2_files <- moire:::table_files(file.path(nan_dir, "chain-02"),
                                  "samples", phase = "sampling")

  first <- TRUE
  for (f in c(c1_files, c2_files)) {
    df <- as.data.frame(nanoparquet::read_parquet(f), stringsAsFactors = FALSE)
    if (first) {
      idx1 <- which(df$sample_idx == 1L)[[1L]]
      df$eps_pos[[idx1]] <- NaN
      first <- FALSE
    }
    df$eps_pos[df$sample_idx == 2L] <- NaN
    nanoparquet::write_parquet(df, f, schema = sch, compression = "zstd")
  }

  nan_store <- open_moire_store(nan_dir)
  res <- expect_sql_parity(nan_store, summarize_epsilon_pos)
  s2 <- res[res$sample_id == moire:::fit_sample_ids(nan_store)[[2L]], , drop = FALSE]
  expect_true(all(is.na(s2$post_eps_pos_mean)))
  expect_false(any(is.nan(s2$post_eps_pos_mean)))
})

test_that("stale-file guard, fallback switches, and validation errors behave identically", {
  sql_skip_unless_ready()

  # Stale-file guard: delete a sampling Window file listed in _closed/
  stale_dir <- sql_copy_store_dir(sql_k1_rel_dir)
  on.exit(unlink(stale_dir, recursive = TRUE), add = TRUE)
  c1_files <- moire:::table_files(file.path(stale_dir, "chain-01"),
                                  "samples", phase = "sampling")
  # Hidden in-flight Parquet file must be ignored (never globbed)
  inflight <- file.path(dirname(c1_files[[1L]]), ".window-000099.in-flight.parquet")
  file.copy(c1_files[[1L]], inflight)
  expect_sql_parity(open_moire_store(stale_dir), summarize_effective_coi)
  unlink(inflight)

  unlink(c1_files[[1L]])
  stale_store <- open_moire_store(stale_dir)

  stale_pat <- "Closed window .* lists .* row\\(s\\) for table 'samples', but file is missing"
  local({
    local_store_sql(TRUE)
    expect_error(summarize_coi(stale_store), stale_pat)
    expect_error(summarize_effective_coi(stale_store), stale_pat)
  })
  local({
    local_store_sql(FALSE)
    expect_error(summarize_coi(stale_store), stale_pat)
  })

  # Positive check: DuckDB path actually invokes with_store_sql() for all 6 summaries
  store <- open_moire_store(sql_k1_rel_dir)
  unlab_store <- open_moire_store(sql_k2_unlabelled_dir)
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
    summarize_coi(store)
    summarize_effective_coi(store)
    summarize_relatedness(store)
    summarize_epsilon_pos(store)
    summarize_epsilon_neg(store)
    summarize_population_coi(unlab_store)
    expect_identical(sql_calls, 6L)
  })

  # Fallback: options(moire.duckdb = FALSE) and mocked requireNamespace failure
  # both take the R path silently without calling with_store_sql().
  testthat::local_mocked_bindings(
    with_store_sql = function(...) stop("SQL path should not run"),
    .package = "moire"
  )
  local({
    local_store_sql(FALSE)
    cond <- sql_capture_conditions(summarize_effective_coi(store))
    expect_length(cond$messages, 0L)
    expect_length(cond$warnings, 0L)
    expect_s3_class(cond$value, "data.frame")
  })
  local({
    local_store_sql(TRUE)
    real_req <- base::requireNamespace
    testthat::local_mocked_bindings(
      requireNamespace = function(package, ...) {
        if (package %in% c("duckdb", "DBI")) return(FALSE)
        real_req(package, ...)
      },
      .package = "base"
    )
    cond <- sql_capture_conditions(summarize_effective_coi(store))
    expect_length(cond$messages, 0L)
    expect_length(cond$warnings, 0L)
    expect_s3_class(cond$value, "data.frame")
  })
})

test_that("K = 1 error, standalone Run analysis.rds error, and SQL input validation hold", {
  sql_skip_unless_ready()

  local_store_sql(TRUE)
  store <- open_moire_store(sql_k1_rel_dir)

  # K = 1 population summary error text matches R path
  expect_error(
    summarize_population_coi(store),
    "this summary needs a run with `num_populations > 1`"
  )

  # Standalone Run without analysis.rds raises analysis.rds error before SQL (M2)
  solo_dir <- tempfile("moire-sql-solo-")
  dir.create(solo_dir, recursive = TRUE)
  on.exit(unlink(solo_dir, recursive = TRUE), add = TRUE)
  src_run <- file.path(sql_k1_rel_dir, "chain-01")
  file.copy(list.files(src_run, all.files = TRUE, no.. = TRUE, full.names = TRUE),
            solo_dir, recursive = TRUE)
  solo_store <- open_moire_store(solo_dir)
  for (fn in list(summarize_coi, summarize_effective_coi, summarize_relatedness,
                  summarize_epsilon_pos, summarize_epsilon_neg,
                  summarize_population_coi)) {
    expect_error(fn(solo_store), "analysis\\.rds")
  }

  # Validation of quantiles and moire.duckdb_threads before SQL interpolation (M2)
  expect_error(summarize_effective_coi(store, lower_quantile = -0.1),
               "lower_quantile")
  expect_error(summarize_effective_coi(store, upper_quantile = 1.5),
               "upper_quantile")
  expect_error(summarize_effective_coi(store, lower_quantile = NA_real_),
               "lower_quantile")

  old_threads <- getOption("moire.duckdb_threads")
  on.exit(options(moire.duckdb_threads = old_threads), add = TRUE)
  options(moire.duckdb_threads = 0L)
  expect_error(summarize_effective_coi(store), "moire\\.duckdb_threads")
  options(moire.duckdb_threads = "4; DROP TABLE x")
  expect_error(summarize_effective_coi(store), "moire\\.duckdb_threads")
})
