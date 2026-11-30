# Tests for DuckDB SQL allele-frequency, heterozygosity, and ancestral-frequency
# summaries on Parquet run stores.

freq_sql_copy_store_dir <- function(src) {
  dst <- tempfile("moire-sql-freqs-copy-")
  dir.create(dst, recursive = TRUE, showWarnings = FALSE)
  entries <- list.files(src, all.files = TRUE, no.. = TRUE, full.names = TRUE)
  file.copy(entries, dst, recursive = TRUE)
  dst
}

freq_sql_capture_conditions <- function(expr) {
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

freq_sql_skip_unless_ready <- function() {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")
  skip_if_not_installed("DBI")
  skip_if_not_installed("duckdb")
}

freq_sql_fixtures_ready <- requireNamespace("nanoparquet", quietly = TRUE) &&
  requireNamespace("jsonlite", quietly = TRUE) &&
  requireNamespace("DBI", quietly = TRUE) &&
  requireNamespace("duckdb", quietly = TRUE)

freq_k1_dir <- NULL
freq_k1_fit <- NULL
freq_k2_unlab_dir <- NULL
freq_k2_unlab_fit <- NULL
freq_k2_no_anc_dir <- NULL
freq_k2_fixed_dir <- NULL

if (freq_sql_fixtures_ready) {
  # 1. K = 1, 2 chains, uneven allele counts across loci (non-uniform A_l)
  set.seed(801L)
  k1_sim <- simulate_data(
    coi_rate = 2,
    num_samples = 8L,
    epsilon_pos = 0.01,
    epsilon_neg = 0.1,
    locus_freq_alphas = list(rep(1, 3), rep(1, 5), rep(1, 2), rep(1, 4))
  )
  k1_sim$is_missing[1L, 1L] <- TRUE
  freq_k1_fit <- run_mcmc(
    k1_sim,
    is_missing = k1_sim$is_missing,
    burnin = 10,
    samples_per_chain = 20,
    thin = 2,
    num_chains = 2,
    pt_chains = 1,
    verbose = FALSE,
    seed = 801L
  )
  freq_k1_dir <- tempfile("moire-sql-freqs-k1-")
  run_mcmc(
    k1_sim,
    is_missing = k1_sim$is_missing,
    burnin = 10,
    samples_per_chain = 20,
    thin = 2,
    window = 10,
    num_chains = 2,
    pt_chains = 1,
    output_dir = freq_k1_dir,
    verbose = FALSE,
    seed = 801L
  )

  # 2. K = 2 unlabelled + sample_ancestral = TRUE, 2 chains
  k2_sim <- pop_store_test_data(
    n_per_pop = 4L, n_loci = 4L, n_alleles = 4L, n_pops = 2L, seed = 802L
  )
  freq_k2_unlab_fit <- run_mcmc(
    k2_sim,
    is_missing = k2_sim$is_missing,
    num_populations = 2L,
    sample_ancestral = TRUE,
    burnin = 10,
    samples_per_chain = 20,
    thin = 2,
    num_chains = 2,
    pt_chains = 1,
    verbose = FALSE,
    seed = 802L
  )
  freq_k2_unlab_dir <- tempfile("moire-sql-freqs-k2-unlab-")
  run_mcmc(
    k2_sim,
    is_missing = k2_sim$is_missing,
    num_populations = 2L,
    sample_ancestral = TRUE,
    burnin = 10,
    samples_per_chain = 20,
    thin = 2,
    window = 10,
    num_chains = 2,
    pt_chains = 1,
    output_dir = freq_k2_unlab_dir,
    verbose = FALSE,
    seed = 802L
  )

  # 3. K = 2 unlabelled without sample_ancestral (for error parity)
  freq_k2_no_anc_dir <- tempfile("moire-sql-freqs-k2-noanc-")
  run_mcmc(
    k2_sim,
    is_missing = k2_sim$is_missing,
    num_populations = 2L,
    sample_ancestral = FALSE,
    burnin = 10,
    samples_per_chain = 10,
    thin = 2,
    window = 10,
    num_chains = 1,
    pt_chains = 1,
    output_dir = freq_k2_no_anc_dir,
    verbose = FALSE,
    seed = 803L
  )

  # 4. K = 2 fixed labels + sample_ancestral = TRUE, 2 chains
  freq_k2_fixed_dir <- tempfile("moire-sql-freqs-k2-fixed-")
  run_mcmc(
    k2_sim,
    is_missing = k2_sim$is_missing,
    population_labels = rep(c("site_A", "site_B"), each = 4L),
    sample_ancestral = TRUE,
    burnin = 10,
    samples_per_chain = 20,
    thin = 2,
    window = 10,
    num_chains = 2,
    pt_chains = 1,
    output_dir = freq_k2_fixed_dir,
    verbose = FALSE,
    seed = 804L
  )
}

test_that("K = 1 frequency and heterozygosity SQL summaries match fit_view() and base parity", {
  freq_sql_skip_unless_ready()

  store <- open_moire_store(freq_k1_dir)

  af_merged <- expect_sql_parity(store, summarize_allele_freqs,
                                 merge_chains = TRUE)
  expect_identical(
    names(af_merged),
    c("post_allele_freqs_lower", "post_allele_freqs_med",
      "post_allele_freqs_upper", "post_allele_freqs_mean",
      "locus", "allele")
  )
  expect_false("population" %in% names(af_merged))

  af_split <- expect_sql_parity(store, summarize_allele_freqs,
                                merge_chains = FALSE)
  expect_identical(
    names(af_split),
    c("post_allele_freqs_lower", "post_allele_freqs_med",
      "post_allele_freqs_upper", "post_allele_freqs_mean",
      "locus", "allele", "chain")
  )

  he_merged <- expect_sql_parity(store, summarize_he, merge_chains = TRUE)
  expect_identical(
    names(he_merged),
    c("locus", "post_stat_lower", "post_stat_med",
      "post_stat_upper", "post_stat_mean")
  )
  expect_false("population" %in% names(he_merged))

  he_split <- expect_sql_parity(store, summarize_he, merge_chains = FALSE)
  expect_identical(
    names(he_split),
    c("locus", "post_stat_lower", "post_stat_med",
      "post_stat_upper", "post_stat_mean", "chain")
  )

  # Non-default quantiles
  expect_sql_parity(store, summarize_allele_freqs,
                    lower_quantile = 0.1, upper_quantile = 0.9)
  expect_sql_parity(store, summarize_he,
                    lower_quantile = 0.1, upper_quantile = 0.9)

  # Full base parity against exported store from in-memory fit with DuckDB on
  exp_k1_dir <- tempfile("moire-sql-freqs-k1-exp-")
  on.exit(unlink(exp_k1_dir, recursive = TRUE), add = TRUE)
  exp_k1_store <- export_parquet(freq_k1_fit, exp_k1_dir, window = 10L)
  local({
    local_store_sql(TRUE)
    expect_store_base_parity(freq_k1_fit, exp_k1_store)
  })
})

test_that("K = 2 unlabelled (non-identity perms) and fixed-label SQL summaries match fit_view() and exact row/column order", {
  freq_sql_skip_unless_ready()

  # Unlabelled K = 2 with guaranteed non-identity permutations
  unlab_store <- open_moire_store(freq_k2_unlab_dir)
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

  af_unlab_merged <- expect_sql_parity(unlab_store, summarize_allele_freqs,
                                       merge_chains = TRUE)
  expect_identical(
    names(af_unlab_merged),
    c("post_allele_freqs_lower", "post_allele_freqs_med",
      "post_allele_freqs_upper", "post_allele_freqs_mean",
      "locus", "allele", "population")
  )

  af_unlab_split <- expect_sql_parity(unlab_store, summarize_allele_freqs,
                                      merge_chains = FALSE)
  expect_identical(
    names(af_unlab_split),
    c("post_allele_freqs_lower", "post_allele_freqs_med",
      "post_allele_freqs_upper", "post_allele_freqs_mean",
      "locus", "allele", "chain", "population")
  )
  # Explicit row order check: population outer, chain middle, locus/allele inner
  n_alleles_total <- nrow(af_unlab_merged) %/% 2L
  expect_identical(
    af_unlab_split$population,
    rep(c(1L, 2L), each = 2L * n_alleles_total)
  )
  expect_identical(
    af_unlab_split$chain,
    rep(rep(c(1L, 2L), each = n_alleles_total), times = 2L)
  )

  he_unlab_merged <- expect_sql_parity(unlab_store, summarize_he,
                                       merge_chains = TRUE)
  expect_identical(
    names(he_unlab_merged),
    c("locus", "post_stat_lower", "post_stat_med",
      "post_stat_upper", "post_stat_mean", "population")
  )

  he_unlab_split <- expect_sql_parity(unlab_store, summarize_he,
                                      merge_chains = FALSE)
  expect_identical(
    names(he_unlab_split),
    c("locus", "post_stat_lower", "post_stat_med",
      "post_stat_upper", "post_stat_mean", "chain", "population")
  )
  n_loci <- nrow(he_unlab_merged) %/% 2L
  expect_identical(
    he_unlab_split$population,
    rep(c(1L, 2L), each = 2L * n_loci)
  )
  expect_identical(
    he_unlab_split$chain,
    rep(rep(c(1L, 2L), each = n_loci), times = 2L)
  )

  anc_merged <- expect_sql_parity(unlab_store, summarize_ancestral_freqs,
                                  merge_chains = TRUE)
  expect_identical(
    names(anc_merged),
    c("post_allele_freqs_lower", "post_allele_freqs_med",
      "post_allele_freqs_upper", "post_allele_freqs_mean",
      "locus", "allele")
  )
  expect_false("population" %in% names(anc_merged))

  anc_split <- expect_sql_parity(unlab_store, summarize_ancestral_freqs,
                                 merge_chains = FALSE)
  expect_identical(
    names(anc_split),
    c("post_allele_freqs_lower", "post_allele_freqs_med",
      "post_allele_freqs_upper", "post_allele_freqs_mean",
      "locus", "allele", "chain")
  )

  # Re-opened handle loading persisted relabel/permutations.parquet from disk
  reopened <- open_moire_store(freq_k2_unlab_dir)
  expect_null(reopened$relabel$permutations)
  expect_true(isTRUE(reopened$relabel$persisted))
  expect_sql_parity(reopened, summarize_allele_freqs)
  expect_sql_parity(reopened, summarize_he)
  expect_sql_parity(reopened, summarize_ancestral_freqs)

  # Full population parity against exported store from in-memory fit with DuckDB on
  exp_k2_dir <- tempfile("moire-sql-freqs-k2-exp-")
  on.exit(unlink(exp_k2_dir, recursive = TRUE), add = TRUE)
  exp_k2_store <- export_parquet(freq_k2_unlab_fit, exp_k2_dir, window = 10L)
  local({
    local_store_sql(TRUE)
    expect_store_population_parity(freq_k2_unlab_fit, exp_k2_store)
  })

  # Fixed labels K = 2 + sample_ancestral = TRUE
  fixed_store <- open_moire_store(freq_k2_fixed_dir)
  expect_sql_parity(fixed_store, summarize_allele_freqs)
  expect_sql_parity(fixed_store, summarize_he)
  expect_sql_parity(fixed_store, summarize_ancestral_freqs)
})

test_that("NaN and NULL frequencies become 0 and emit the R path's exact warning text", {
  freq_sql_skip_unless_ready()

  # 1. Single NaN in allele_frequencies and ancestral_frequencies on K = 2 store
  nan_dir <- freq_sql_copy_store_dir(freq_k2_unlab_dir)
  on.exit(unlink(nan_dir, recursive = TRUE), add = TRUE)

  af_files <- moire:::table_files(
    file.path(nan_dir, "chain-01"), "allele_frequencies", phase = "sampling"
  )
  af_sch <- nanoparquet::parquet_schema(
    iteration = "INT64", phase = "STRING", window = "INT64",
    population = "INT32", locus_idx = "INT32", allele_idx = "INT32",
    frequency = "FLOAT"
  )
  af_df <- as.data.frame(nanoparquet::read_parquet(af_files[[1L]]),
                         stringsAsFactors = FALSE)
  af_df$frequency[[1L]] <- NaN
  nanoparquet::write_parquet(af_df, af_files[[1L]], schema = af_sch,
                             compression = "zstd")

  anc_files <- moire:::table_files(
    file.path(nan_dir, "chain-01"), "ancestral_frequencies", phase = "sampling"
  )
  anc_sch <- nanoparquet::parquet_schema(
    iteration = "INT64", phase = "STRING", window = "INT64",
    locus_idx = "INT32", allele_idx = "INT32", frequency = "FLOAT"
  )
  anc_df <- as.data.frame(nanoparquet::read_parquet(anc_files[[1L]]),
                          stringsAsFactors = FALSE)
  anc_df$frequency[[1L]] <- NaN
  nanoparquet::write_parquet(anc_df, anc_files[[1L]], schema = anc_sch,
                             compression = "zstd")

  nan_store <- open_moire_store(nan_dir)

  af_warn_expected <- paste0(
    "NA values detected in allele frequency matrix. This may indicate a ",
    "problem with the MCMC chain or there are loci with no diversity. ",
    "NA values will be replaced with 0."
  )
  he_warn_expected <- paste0(
    "NA values detected in allele frequency vector.This may indicate a ",
    "problem with the MCMC chain or there are loci with no diversity. ",
    "NA values will be replaced with 0."
  )

  for (mc in c(TRUE, FALSE)) {
    sql_af <- local({
      local_store_sql(TRUE)
      freq_sql_capture_conditions(summarize_allele_freqs(nan_store, merge_chains = mc))
    })
    r_af <- local({
      local_store_sql(FALSE)
      freq_sql_capture_conditions(summarize_allele_freqs(nan_store, merge_chains = mc))
    })
    expect_identical(sql_af$warnings, af_warn_expected)
    expect_identical(r_af$warnings, af_warn_expected)
    expect_equal(sql_af$value, r_af$value, tolerance = 1e-12)
    expect_false(any(is.nan(sql_af$value$post_allele_freqs_mean)))

    sql_he <- local({
      local_store_sql(TRUE)
      freq_sql_capture_conditions(summarize_he(nan_store, merge_chains = mc))
    })
    r_he <- local({
      local_store_sql(FALSE)
      freq_sql_capture_conditions(summarize_he(nan_store, merge_chains = mc))
    })
    expect_identical(sql_he$warnings, he_warn_expected)
    expect_identical(r_he$warnings, he_warn_expected)
    expect_equal(sql_he$value, r_he$value, tolerance = 1e-12)
    expect_false(any(is.nan(sql_he$value$post_stat_mean)))

    sql_anc <- local({
      local_store_sql(TRUE)
      freq_sql_capture_conditions(summarize_ancestral_freqs(nan_store, merge_chains = mc))
    })
    r_anc <- local({
      local_store_sql(FALSE)
      freq_sql_capture_conditions(summarize_ancestral_freqs(nan_store, merge_chains = mc))
    })
    expect_identical(sql_anc$warnings, af_warn_expected)
    expect_identical(r_anc$warnings, af_warn_expected)
    expect_equal(sql_anc$value, r_anc$value, tolerance = 1e-12)
    expect_false(any(is.nan(sql_anc$value$post_allele_freqs_mean)))
  }

  # 2. Parquet NULL (NA_real_) + multiple NaNs: SQL path replaces both with 0
  # and emits the warning exactly once.
  null_dir <- freq_sql_copy_store_dir(freq_k1_dir)
  on.exit(unlink(null_dir, recursive = TRUE), add = TRUE)
  k1_af_files <- moire:::table_files(
    file.path(null_dir, "chain-01"), "allele_frequencies", phase = "sampling"
  )
  k1_df <- as.data.frame(nanoparquet::read_parquet(k1_af_files[[1L]]),
                         stringsAsFactors = FALSE)
  k1_df$frequency[c(1L, 2L)] <- c(NA_real_, NaN)
  nanoparquet::write_parquet(k1_df, k1_af_files[[1L]], schema = af_sch,
                             compression = "zstd")
  null_store <- open_moire_store(null_dir)

  sql_null_af <- local({
    local_store_sql(TRUE)
    freq_sql_capture_conditions(summarize_allele_freqs(null_store))
  })
  r_null_af <- local({
    local_store_sql(FALSE)
    freq_sql_capture_conditions(summarize_allele_freqs(null_store))
  })
  expect_identical(sql_null_af$warnings, af_warn_expected)
  expect_equal(sql_null_af$value, r_null_af$value, tolerance = 1e-12)

  sql_null_he <- local({
    local_store_sql(TRUE)
    freq_sql_capture_conditions(summarize_he(null_store))
  })
  r_null_he <- local({
    local_store_sql(FALSE)
    freq_sql_capture_conditions(summarize_he(null_store))
  })
  expect_identical(sql_null_he$warnings, he_warn_expected)
  expect_equal(sql_null_he$value, r_null_he$value, tolerance = 1e-12)
})

test_that("mid-run, unequal-chain, and burn-in-only stores agree across paths and keep Run numbers", {
  freq_sql_skip_unless_ready()

  # Mid-run K = 2 unlabelled + sample_ancestral = TRUE (skip chain-01, keep chain = 2L)
  mid_dir <- freq_sql_copy_store_dir(freq_k2_unlab_dir)
  on.exit(unlink(mid_dir, recursive = TRUE), add = TRUE)
  drop_sampling_windows(mid_dir, chain = 1L, keep = 0L)
  run2 <- relabel_populations(open_moire_store(file.path(mid_dir, "chain-02")))
  flipped <- 3L - run2$pivot
  mid_store <- relabel_populations(open_moire_store(mid_dir), pivot = flipped)

  for (fn in list(summarize_allele_freqs, summarize_he, summarize_ancestral_freqs)) {
    for (mc in c(TRUE, FALSE)) {
      sql_res <- local({
        local_store_sql(TRUE)
        freq_sql_capture_conditions(fn(mid_store, merge_chains = mc))
      })
      r_res <- local({
        local_store_sql(FALSE)
        freq_sql_capture_conditions(fn(mid_store, merge_chains = mc))
      })
      expect_length(sql_res$messages, 1L)
      expect_identical(sql_res$messages, r_res$messages)
      expect_length(sql_res$warnings, 0L)
      expect_equal(sql_res$value, r_res$value, tolerance = 1e-12)
      expect_identical(names(sql_res$value), names(r_res$value))
      expect_identical(lapply(sql_res$value, class), lapply(r_res$value, class))
      if (!mc) {
        expect_identical(unique(sql_res$value$chain), 2L)
      }
    }
  }

  # Unequal draw counts: warning fires once and values agree
  uneq_dir <- freq_sql_copy_store_dir(freq_k1_dir)
  on.exit(unlink(uneq_dir, recursive = TRUE), add = TRUE)
  drop_sampling_windows(uneq_dir, chain = 1L, keep = 1L)
  uneq_store <- open_moire_store(uneq_dir)
  for (fn in list(summarize_allele_freqs, summarize_he)) {
    sql_u <- local({
      local_store_sql(TRUE)
      freq_sql_capture_conditions(fn(uneq_store, merge_chains = TRUE))
    })
    r_u <- local({
      local_store_sql(FALSE)
      freq_sql_capture_conditions(fn(uneq_store, merge_chains = TRUE))
    })
    expect_length(sql_u$warnings, 1L)
    expect_identical(sql_u$warnings, r_u$warnings)
    expect_equal(sql_u$value, r_u$value, tolerance = 1e-12)
  }

  # Burn-in-only store: errors cleanly
  drop_sampling_windows(mid_dir, chain = 2L, keep = 0L)
  empty_store <- open_moire_store(mid_dir)
  local_store_sql(TRUE)
  for (fn in list(summarize_allele_freqs, summarize_he, summarize_ancestral_freqs)) {
    expect_error(fn(empty_store), "No chain has sampling draws yet")
  }
})

test_that("SQL dispatch, stale-file guard, standalone Run errors, and input validation hold", {
  freq_sql_skip_unless_ready()

  k1_store <- open_moire_store(freq_k1_dir)
  unlab_store <- open_moire_store(freq_k2_unlab_dir)
  no_anc_store <- open_moire_store(freq_k2_no_anc_dir)

  # Positive check: all three summaries invoke with_store_sql() when DuckDB is on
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
    summarize_allele_freqs(k1_store)
    summarize_he(unlab_store)
    summarize_ancestral_freqs(unlab_store)
    expect_identical(sql_calls, 3L)
  })

  # Fallback: options(moire.duckdb = FALSE) never invokes with_store_sql()
  local({
    local_store_sql(FALSE)
    testthat::local_mocked_bindings(
      with_store_sql = function(...) stop("SQL path should not run"),
      .package = "moire"
    )
    expect_s3_class(summarize_allele_freqs(k1_store), "data.frame")
    expect_s3_class(summarize_he(unlab_store), "data.frame")
    expect_s3_class(summarize_ancestral_freqs(unlab_store), "data.frame")
  })

  # Stale-file guard on allele_frequencies and ancestral_frequencies
  stale_dir <- freq_sql_copy_store_dir(freq_k2_unlab_dir)
  on.exit(unlink(stale_dir, recursive = TRUE), add = TRUE)
  af_f <- moire:::table_files(
    file.path(stale_dir, "chain-01"), "allele_frequencies", phase = "sampling"
  )
  anc_f <- moire:::table_files(
    file.path(stale_dir, "chain-01"), "ancestral_frequencies", phase = "sampling"
  )
  unlink(af_f[[1L]])
  unlink(anc_f[[1L]])
  stale_store <- open_moire_store(stale_dir)
  local({
    local_store_sql(TRUE)
    expect_error(
      summarize_allele_freqs(stale_store),
      "Closed window .* lists .* row\\(s\\) for table 'allele_frequencies', but file is missing"
    )
    expect_error(
      summarize_he(stale_store),
      "Closed window .* lists .* row\\(s\\) for table 'allele_frequencies', but file is missing"
    )
    expect_error(
      summarize_ancestral_freqs(stale_store),
      "Closed window .* lists .* row\\(s\\) for table 'ancestral_frequencies', but file is missing"
    )
  })

  # Pre-dispatch model checks and standalone Run analysis.rds error
  local({
    local_store_sql(TRUE)
    expect_error(
      summarize_ancestral_freqs(k1_store),
      "this summary needs a run with `num_populations > 1`"
    )
    expect_error(
      summarize_ancestral_freqs(no_anc_store),
      "no ancestral table was sampled"
    )
    expect_error(
      summarize_allele_freqs(k1_store, lower_quantile = -0.1),
      "lower_quantile"
    )
    expect_error(
      summarize_he(k1_store, upper_quantile = 2),
      "upper_quantile"
    )
    expect_error(
      summarize_ancestral_freqs(unlab_store, merge_chains = NA),
      "merge_chains"
    )

    solo_dir <- tempfile("moire-sql-freqs-solo-")
    dir.create(solo_dir, recursive = TRUE)
    on.exit(unlink(solo_dir, recursive = TRUE), add = TRUE)
    src_run <- file.path(freq_k1_dir, "chain-01")
    file.copy(
      list.files(src_run, all.files = TRUE, no.. = TRUE, full.names = TRUE),
      solo_dir, recursive = TRUE
    )
    solo_store <- open_moire_store(solo_dir)
    for (fn in list(summarize_allele_freqs, summarize_he, summarize_ancestral_freqs)) {
      expect_error(fn(solo_store), "analysis\\.rds")
    }
  })
})
