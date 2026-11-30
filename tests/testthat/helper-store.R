# Reusable fixtures and parity/interop assertions for Run store tests
# (shared by store-export, store-format, store-populations, store-clones).

store_test_data <- function(num_samples = 8L, num_loci = 4L, num_alleles = 4L,
                            missing_cell = c(1L, 1L), seed = 101L) {
  set.seed(seed)
  sim <- simulate_data(
    coi_rate = 2,
    num_samples = num_samples,
    epsilon_pos = 0.01,
    epsilon_neg = 0.1,
    locus_freq_alphas = rep(list(rep(1, num_alleles)), num_loci)
  )
  if (!is.null(missing_cell)) {
    sim$is_missing[missing_cell[1], missing_cell[2]] <- TRUE
  }
  sim
}

normalize_parquet_frame <- function(df) {
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  rownames(df) <- NULL
  for (nm in names(df)) {
    col <- df[[nm]]
    if (is.list(col)) {
      df[[nm]] <- lapply(unclass(col), function(el) {
        if (is.null(el)) NULL else as.integer(el)
      })
    } else if (is.integer(col) || is.numeric(col)) {
      vals <- as.numeric(col)
      vals[is.nan(vals)] <- NA_real_
      df[[nm]] <- vals
    } else if (is.character(col)) {
      df[[nm]] <- as.character(col)
    } else if (is.logical(col)) {
      df[[nm]] <- as.logical(col)
    }
  }
  df
}

expect_parquet_interop <- function(store_dir, tol = 1e-12) {
  skip_if_not_installed("nanoparquet")
  pq_files <- sort(list.files(
    store_dir,
    pattern = "\\.parquet$",
    recursive = TRUE,
    full.names = TRUE
  ))
  expect_true(length(pq_files) > 0L)

  has_arrow <- requireNamespace("arrow", quietly = TRUE)
  has_duckdb <- requireNamespace("DBI", quietly = TRUE) &&
    requireNamespace("duckdb", quietly = TRUE)

  con <- NULL
  if (has_duckdb) {
    con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE))
    on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)
  }

  for (f in pq_files) {
    meta <- nanoparquet::read_parquet_metadata(f)
    expect_true(
      all(meta$column_chunks$codec == "ZSTD"),
      info = paste("non-ZSTD codec in", f)
    )
    expect_false(
      any(grepl("DELTA_BINARY_PACKED", meta$column_chunks$encodings)),
      info = paste("DELTA_BINARY_PACKED encoding in", f)
    )

    np <- normalize_parquet_frame(nanoparquet::read_parquet(f))

    if (has_arrow) {
      ar <- normalize_parquet_frame(arrow::read_parquet(f))
      expect_equal(ar, np, tolerance = tol, info = paste("arrow vs nanoparquet:", f))
    }
    if (has_duckdb) {
      q <- sprintf("SELECT * FROM read_parquet('%s')", gsub("'", "''", f, fixed = TRUE))
      dk <- normalize_parquet_frame(DBI::dbGetQuery(con, q))
      expect_equal(dk, np, tolerance = tol, info = paste("duckdb vs nanoparquet:", f))
    }
  }
}

expect_store_base_parity <- function(fit, store, tol = 1e-12) {
  for (mc in c(TRUE, FALSE)) {
    expect_equal(
      summarize_coi(store, merge_chains = mc),
      summarize_coi(fit, merge_chains = mc),
      tolerance = tol,
      info = paste("summarize_coi merge_chains =", mc)
    )
    expect_equal(
      summarize_effective_coi(store, merge_chains = mc),
      summarize_effective_coi(fit, merge_chains = mc),
      tolerance = tol,
      info = paste("summarize_effective_coi merge_chains =", mc)
    )
    expect_equal(
      summarize_relatedness(store, merge_chains = mc),
      summarize_relatedness(fit, merge_chains = mc),
      tolerance = tol,
      info = paste("summarize_relatedness merge_chains =", mc)
    )
    expect_equal(
      summarize_epsilon_pos(store, merge_chains = mc),
      summarize_epsilon_pos(fit, merge_chains = mc),
      tolerance = tol,
      info = paste("summarize_epsilon_pos merge_chains =", mc)
    )
    expect_equal(
      summarize_epsilon_neg(store, merge_chains = mc),
      summarize_epsilon_neg(fit, merge_chains = mc),
      tolerance = tol,
      info = paste("summarize_epsilon_neg merge_chains =", mc)
    )
    expect_equal(
      summarize_allele_freqs(store, merge_chains = mc),
      summarize_allele_freqs(fit, merge_chains = mc),
      tolerance = tol,
      info = paste("summarize_allele_freqs merge_chains =", mc)
    )
    expect_equal(
      summarize_he(store, merge_chains = mc),
      summarize_he(fit, merge_chains = mc),
      tolerance = tol,
      info = paste("summarize_he merge_chains =", mc)
    )
    expect_equal(
      calculate_med_allele_freqs(store, merge_chains = mc),
      calculate_med_allele_freqs(fit, merge_chains = mc),
      tolerance = tol,
      info = paste("calculate_med_allele_freqs merge_chains =", mc)
    )
    expect_equal(
      summarize_fit(store, merge_chains = mc),
      summarize_fit(fit, merge_chains = mc),
      tolerance = tol,
      info = paste("summarize_fit merge_chains =", mc)
    )
  }

  capture.output(flags_fit <- check_fit(fit))
  capture.output(flags_store <- check_fit(store))
  expect_equal(flags_store, flags_fit, tolerance = tol)

  if (length(fit$sampler_args$pt_chains) > 1L) {
    p_fit <- plot_chain_swaps(fit)
    p_store <- plot_chain_swaps(store)
    expect_equal(length(p_store), length(p_fit))
    for (i in seq_along(p_fit)) {
      expect_equal(p_store[[i]]$data, p_fit[[i]]$data, tolerance = tol)
    }
  }
}
