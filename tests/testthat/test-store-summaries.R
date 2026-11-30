# Helper to duplicate a store directory into a fresh temp location so tests
# can mutate markers, permissions, or caches without affecting shared fixtures.
copy_store_dir <- function(src_dir, prefix = "moire-sum-copy-") {
  dst_dir <- tempfile(prefix)
  dir.create(dst_dir, recursive = TRUE, showWarnings = FALSE)
  entries <- list.files(src_dir, all.files = TRUE, no.. = TRUE, full.names = TRUE)
  file.copy(entries, dst_dir, recursive = TRUE)
  dst_dir
}

# Build two compact shared fixtures once for the whole file:
# 1. Completed 2-chain clone-sharing store with parallel tempering (pt_chains = 3).
# 2. Completed 2-chain unlabelled 2-population store without clone sharing or PT.
make_summary_fixtures <- function() {
  sim_cl <- store_clone_data(
    num_samples = 8L, num_loci = 4L, num_alleles = 4L,
    clone_families = FALSE, seed = 401L
  )
  clone_pt_dir <- tempfile("moire-sum-clone-pt-")
  run_mcmc(
    sim_cl,
    is_missing = sim_cl$is_missing,
    clone_sharing = TRUE,
    burnin = 20L,
    samples_per_chain = 20L,
    num_chains = 2L,
    pt_chains = 3L,
    thin = 2L,
    window = 10L,
    output_dir = clone_pt_dir,
    verbose = FALSE,
    seed = 4011L
  )

  sim_pop <- pop_store_test_data(
    n_per_pop = 4L, n_loci = 4L, n_alleles = 4L,
    n_pops = 2L, seed = 402L
  )
  pop_dir <- tempfile("moire-sum-pop-")
  run_mcmc(
    sim_pop,
    is_missing = sim_pop$is_missing,
    num_populations = 2L,
    burnin = 20L,
    samples_per_chain = 20L,
    num_chains = 2L,
    pt_chains = 1L,
    thin = 2L,
    window = 10L,
    output_dir = pop_dir,
    verbose = FALSE,
    seed = 4021L
  )

  list(clone_pt_dir = clone_pt_dir, pop_dir = pop_dir, sim_cl = sim_cl)
}

has_store_pkgs <- requireNamespace("nanoparquet", quietly = TRUE) &&
  requireNamespace("jsonlite", quietly = TRUE)
summary_fixtures <- if (has_store_pkgs) make_summary_fixtures() else NULL

withr_cleanup_fixtures <- function() {
  if (!is.null(summary_fixtures)) {
    unlink(summary_fixtures$clone_pt_dir, recursive = TRUE)
    unlink(summary_fixtures$pop_dir, recursive = TRUE)
  }
}

test_that("write_summaries() and read_summaries() round-trip identically and match direct calls", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  dir <- copy_store_dir(summary_fixtures$clone_pt_dir, "moire-sum-rt-")
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  store <- open_moire_store(dir)

  vis <- withVisible(write_summaries(store))
  expect_false(vis$visible)
  w <- vis$value

  expect_s3_class(w, "moire_summaries")
  expect_true(isTRUE(attr(w, "persisted")))
  expect_false(isTRUE(attr(w, "stale")))
  expect_true(file.exists(file.path(dir, "summaries", "summaries.json")))

  vis_read <- withVisible(read_summaries(store))
  expect_true(vis_read$visible)
  r <- vis_read$value

  expect_identical(r, w)
  expect_identical(read_summaries(dir), w)

  # Manifest metadata
  expect_identical(r$meta$format_version, 1L)
  expect_identical(r$meta$computed_with, "r")
  expect_identical(r$meta$engine_version, as.character(utils::packageVersion("moire")))
  expect_true(is.character(r$meta$written_at) && nzchar(r$meta$written_at))
  expect_identical(r$meta$through_window, list("chain-01" = 3L, "chain-02" = 3L))
  expect_identical(r$meta$sampling_through_window, list("chain-01" = 3L, "chain-02" = 3L))
  expect_identical(
    r$meta$parameters,
    list(
      lower_quantile = 0.025,
      upper_quantile = 0.975,
      merge_chains = TRUE,
      threshold = 0.5,
      min_shared_descent = 0.3
    )
  )
  expect_null(r$meta$pivot)

  # Parity with direct calls
  direct_fit <- summarize_fit(store)
  expect_equal(r$fit$samples, direct_fit$samples)
  expect_equal(r$fit$parameters, direct_fit$parameters)

  direct_sc <- summarize_shared_clones(store)
  expect_identical(names(r$shared_clones), names(direct_sc))
  for (nm in names(direct_sc)) {
    exp_df <- as.data.frame(direct_sc[[nm]], stringsAsFactors = FALSE)
    rownames(exp_df) <- NULL
    expect_equal(r$shared_clones[[nm]], exp_df, info = paste("shared_clones$", nm))
  }

  expect_equal(r$runs, summarize_runs(store))
  expect_equal(
    r$acceptance,
    summarize_acceptance(store, phase = "all", by_chain = TRUE, per_window = FALSE)
  )
  expect_equal(
    r$swaps,
    summarize_swaps(store, phase = "all", by_chain = TRUE, per_window = FALSE)
  )

  # Print method includes provenance and table names/row counts
  printed <- paste(capture.output(ret <- print(r)), collapse = "\n")
  expect_identical(ret, r)
  expect_match(printed, r$meta$written_at, fixed = TRUE)
  expect_match(printed, "chain-01=3")
  expect_match(printed, "fresh")
  expect_match(printed, "fit\\$samples:")
  expect_match(printed, "shared_clones\\$pairs:")
  expect_match(printed, "runs:")
  expect_match(printed, "acceptance:")
  expect_match(printed, "swaps:")

  # Non-default parameters and merge_chains = FALSE
  w2 <- write_summaries(
    dir,
    lower_quantile = 0.1,
    upper_quantile = 0.9,
    merge_chains = FALSE,
    threshold = 0.4,
    min_shared_descent = 0.5
  )
  r2 <- read_summaries(dir)
  expect_identical(r2, w2)
  expect_equal(
    r2$fit$samples,
    summarize_fit(store, lower_quantile = 0.1, upper_quantile = 0.9, merge_chains = FALSE)$samples
  )
  expect_equal(
    r2$fit$parameters,
    summarize_fit(store, lower_quantile = 0.1, upper_quantile = 0.9, merge_chains = FALSE)$parameters
  )
  direct_sc2 <- summarize_shared_clones(
    store, merge_chains = FALSE, threshold = 0.4, min_shared_descent = 0.5
  )
  for (nm in names(direct_sc2)) {
    exp_df <- as.data.frame(direct_sc2[[nm]], stringsAsFactors = FALSE)
    rownames(exp_df) <- NULL
    expect_equal(r2$shared_clones[[nm]], exp_df, info = paste("merge_chains=FALSE shared_clones$", nm))
  }
})

test_that("written summary Parquet files pass ZSTD/encoding/interop checks and reject bad column types", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  dir <- copy_store_dir(summary_fixtures$clone_pt_dir, "moire-sum-pq-")
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)

  write_summaries(dir)
  expect_parquet_interop(file.path(dir, "summaries"))

  bad_path <- tempfile(fileext = ".parquet")
  on.exit(unlink(bad_path), add = TRUE)
  expect_error(
    moire:::write_summary_parquet_atomic(
      bad_path,
      data.frame(a = factor(c("x", "y"))),
      "bad_factor"
    ),
    "unsupported column"
  )
  list_df <- data.frame(a = 1:2)
  list_df$b <- list(1L, 2L)
  expect_error(
    moire:::write_summary_parquet_atomic(bad_path, list_df, "bad_list"),
    "unsupported column"
  )
})

test_that("zero-row summary tables omit Parquet files and round-trip names and column types", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  dir <- copy_store_dir(summary_fixtures$clone_pt_dir, "moire-sum-zero-")
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)

  # threshold = 1 guarantees no pair exceeds threshold, so clones/carriers/founders have 0 rows.
  w <- write_summaries(dir, threshold = 1)
  expect_identical(nrow(w$shared_clones$clones), 0L)
  expect_identical(nrow(w$shared_clones$carriers), 0L)
  expect_identical(nrow(w$shared_clones$founders), 0L)
  expect_null(w$meta$tables$shared_clones_clones$file)
  expect_identical(w$meta$tables$shared_clones_clones$rows, 0L)
  expect_length(
    list.files(file.path(dir, "summaries"), pattern = "^shared_clones_clones\\."),
    0L
  )

  r <- read_summaries(dir)
  expect_identical(r, w)
  expect_identical(names(r$shared_clones$clones), names(w$shared_clones$clones))
  expect_identical(
    vapply(r$shared_clones$clones, typeof, character(1)),
    vapply(w$shared_clones$clones, typeof, character(1))
  )
  expect_identical(
    vapply(r$shared_clones$founders, typeof, character(1)),
    vapply(w$shared_clones$founders, typeof, character(1))
  )
})

test_that("non-clone-sharing, single-PT, K=2 store omits shared_clones/swaps and records pivot", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  dir <- copy_store_dir(summary_fixtures$pop_dir, "moire-sum-pop-")
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  unlink(file.path(dir, "relabel"), recursive = TRUE)

  store <- open_moire_store(dir)
  expect_null(store$pivot)

  w <- write_summaries(store)
  expect_null(w$shared_clones)
  expect_null(w$swaps)
  expect_false("swaps" %in% names(w$meta$tables))
  expect_false(any(startsWith(names(w$meta$tables), "shared_clones_")))
  expect_true(is.integer(w$meta$pivot) && length(w$meta$pivot) == 8L)

  r <- read_summaries(dir)
  expect_identical(r, w)
  expect_equal(r$fit$samples, summarize_fit(open_moire_store(dir))$samples)
  expect_equal(r$fit$parameters, summarize_fit(open_moire_store(dir))$parameters)
})

test_that("staleness detection warns, errors, and refreshes after resume_mcmc() and marker changes", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  dir <- copy_store_dir(summary_fixtures$clone_pt_dir, "moire-sum-stale-")
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)

  w_init <- write_summaries(
    dir,
    lower_quantile = 0.1,
    upper_quantile = 0.9,
    merge_chains = FALSE,
    threshold = 0.4,
    min_shared_descent = 0.4
  )

  # Extend run by 10 sweeps (1 new sampling Window per chain)
  resume_mcmc(dir, samples_per_chain = 30L, verbose = FALSE)

  expect_warning(
    r_stale <- read_summaries(dir),
    "stale"
  )
  expect_true(isTRUE(attr(r_stale, "stale")))
  expect_true(isTRUE(attr(r_stale, "persisted")))
  expect_identical(r_stale$fit, w_init$fit)
  expect_identical(r_stale$runs, w_init$runs)
  expect_match(paste(capture.output(print(r_stale)), collapse = "\n"), "stale")

  expect_error(read_summaries(dir, stale = "error"), "stale")

  r_refreshed <- read_summaries(dir, stale = "refresh")
  expect_false(isTRUE(attr(r_refreshed, "stale")))
  expect_true(isTRUE(attr(r_refreshed, "persisted")))
  expect_identical(r_refreshed$meta$parameters, w_init$meta$parameters)
  expect_identical(r_refreshed$meta$through_window, list("chain-01" = 4L, "chain-02" = 4L))

  w_fresh <- write_summaries(
    dir,
    lower_quantile = 0.1,
    upper_quantile = 0.9,
    merge_chains = FALSE,
    threshold = 0.4,
    min_shared_descent = 0.4
  )
  expect_equal(r_refreshed$fit, w_fresh$fit)
  expect_equal(r_refreshed$shared_clones, w_fresh$shared_clones)
  expect_equal(r_refreshed$runs, w_fresh$runs)
  expect_equal(r_refreshed$acceptance, w_fresh$acceptance)
  expect_equal(r_refreshed$swaps, w_fresh$swaps)
})

test_that("snapshot pin freezes all tables and through_window at entry, including 0-Window Runs", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  # Part 1: Window 3 arrives on chain-01 mid-write
  dir <- copy_store_dir(summary_fixtures$clone_pt_dir, "moire-sum-pin-")
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)

  m3_path <- file.path(dir, "chain-01", "_closed", "window-000003")
  m3_saved <- readLines(m3_path)
  unlink(m3_path)
  unlink(file.path(dir, "relabel"), recursive = TRUE)

  store_before <- open_moire_store(dir)
  expected_runs <- summarize_runs(store_before)
  expected_acc <- summarize_acceptance(store_before, phase = "all", by_chain = TRUE, per_window = FALSE)
  expected_swaps <- summarize_swaps(store_before, phase = "all", by_chain = TRUE, per_window = FALSE)
  expected_sc <- suppressWarnings(summarize_shared_clones(store_before))

  orig_summarize_fit <- moire::summarize_fit
  injected <- FALSE
  testthat::local_mocked_bindings(
    summarize_fit = function(...) {
      res <- orig_summarize_fit(...)
      if (!injected) {
        writeLines(m3_saved, m3_path)
        injected <<- TRUE
      }
      res
    },
    .package = "moire"
  )

  w_pinned <- suppressWarnings(write_summaries(store_before))
  expect_true(injected)
  expect_identical(length(moire:::store_window_pin_env), 0L)

  expect_identical(w_pinned$meta$through_window, list("chain-01" = 2L, "chain-02" = 3L))
  expect_identical(w_pinned$meta$sampling_through_window, list("chain-01" = 2L, "chain-02" = 3L))
  expect_equal(w_pinned$runs, expected_runs)
  expect_equal(w_pinned$acceptance, expected_acc)
  expect_equal(w_pinned$swaps, expected_swaps)
  for (nm in names(expected_sc)) {
    exp_df <- as.data.frame(expected_sc[[nm]], stringsAsFactors = FALSE)
    rownames(exp_df) <- NULL
    expect_equal(w_pinned$shared_clones[[nm]], exp_df, info = paste("pinned shared_clones$", nm))
  }

  # Once unpinned, Window 3 is visible and cache is immediately stale
  expect_warning(r_after <- read_summaries(dir), "stale")
  expect_true(isTRUE(attr(r_after, "stale")))

  # Part 2: 0-Window Run pinned to -1L excludes Window 0 arriving mid-write
  dir0 <- copy_store_dir(summary_fixtures$clone_pt_dir, "moire-sum-pin0-")
  on.exit(unlink(dir0, recursive = TRUE), add = TRUE)
  c2_closed <- file.path(dir0, "chain-02", "_closed")
  m0_path <- file.path(c2_closed, "window-000000")
  m0_saved <- readLines(m0_path)
  unlink(list.files(c2_closed, full.names = TRUE))

  injected0 <- FALSE
  testthat::local_mocked_bindings(
    summarize_fit = function(...) {
      res <- orig_summarize_fit(...)
      if (!injected0) {
        writeLines(m0_saved, m0_path)
        injected0 <<- TRUE
      }
      res
    },
    .package = "moire"
  )

  w0 <- suppressMessages(write_summaries(dir0))
  expect_true(injected0)
  expect_identical(length(moire:::store_window_pin_env), 0L)
  expect_null(w0$meta$through_window[["chain-02"]])
  expect_null(w0$meta$sampling_through_window[["chain-02"]])
  expect_identical(w0$runs$windows[w0$runs$run == "chain-02"], 0L)
})

test_that("rewriting uses monotonic tokens, leaves one generation, never mixes tables, and preserves .Random.seed", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  dir <- copy_store_dir(summary_fixtures$clone_pt_dir, "moire-sum-gen-")
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  sum_dir <- file.path(dir, "summaries")

  set.seed(12345L)
  seed_before <- .Random.seed
  w1 <- write_summaries(dir)
  old_meta <- moire:::read_summaries_manifest(sum_dir)

  w2 <- write_summaries(dir)
  expect_identical(.Random.seed, seed_before)

  # Tokens differ even within the same second
  expect_false(identical(
    w1$meta$tables$fit_samples$file,
    w2$meta$tables$fit_samples$file
  ))

  # Exactly one generation of Parquet files remains on disk
  on_disk <- sort(list.files(sum_dir, pattern = "\\.parquet$"))
  expected_files <- sort(unlist(
    Filter(Negate(is.null), lapply(w2$meta$tables, `[[`, "file")),
    use.names = FALSE
  ))
  expect_identical(on_disk, expected_files)

  # A reader holding the old manifest fails cleanly rather than mixing generations
  expect_error(
    moire:::read_summaries_tables(sum_dir, old_meta),
    "missing file"
  )
})

test_that("single-Run handles, read-only Analysis dirs, errors, and 0-draw stores behave as specified", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  dir <- copy_store_dir(summary_fixtures$clone_pt_dir, "moire-sum-edge-")
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)

  # Single-Run handle
  run_dir <- file.path(dir, "chain-01")
  run_store <- open_moire_store(run_dir)
  w_run <- write_summaries(run_store)
  expect_s3_class(w_run, "moire_summaries")
  expect_false(isTRUE(attr(w_run, "persisted")))
  expect_false(isTRUE(attr(w_run, "stale")))
  expect_false(dir.exists(file.path(run_dir, "summaries")))
  expect_error(read_summaries(run_store), "Analysis store|single-Run")

  # No cache yet
  expect_error(read_summaries(dir), "write_summaries")

  # moire_fit rejected
  fake_fit <- structure(list(), class = "moire_fit")
  expect_error(write_summaries(fake_fit), "export_parquet")
  expect_error(read_summaries(fake_fit), "export_parquet")

  # format_version mismatch rejected
  write_summaries(dir)
  man_path <- file.path(dir, "summaries", "summaries.json")
  j <- jsonlite::fromJSON(man_path, simplifyVector = FALSE)
  j$format_version <- 99L
  moire:::write_json_atomic(man_path, j, pretty = TRUE)
  expect_error(read_summaries(dir), "format_version")

  # 0-sampling-draw store errors before creating summaries/ and clears snapshot pin
  zero_dir <- copy_store_dir(summary_fixtures$clone_pt_dir, "moire-sum-nodraw-")
  on.exit(unlink(zero_dir, recursive = TRUE), add = TRUE)
  drop_sampling_windows(zero_dir, 1L, keep = 0L)
  drop_sampling_windows(zero_dir, 2L, keep = 0L)
  expect_error(write_summaries(zero_dir), "No chain has sampling draws yet")
  expect_false(dir.exists(file.path(zero_dir, "summaries")))
  expect_identical(length(moire:::store_window_pin_env), 0L)

  # Read-only Analysis directory warns with exact spec text and returns in memory
  if (.Platform$OS.type == "unix") {
    ro_dir <- copy_store_dir(summary_fixtures$clone_pt_dir, "moire-sum-ro-")
    on.exit({
      if (dir.exists(ro_dir)) {
        Sys.chmod(ro_dir, "0755")
        unlink(ro_dir, recursive = TRUE)
      }
    }, add = TRUE)
    Sys.chmod(ro_dir, "0555")
    if (file.access(ro_dir, 2L) != 0L) {
      expected_sum_dir <- file.path(normalizePath(ro_dir, winslash = "/"), "summaries")
      warn_msg <- NULL
      w_ro <- withCallingHandlers(
        write_summaries(ro_dir),
        warning = function(w) {
          warn_msg <<- conditionMessage(w)
          invokeRestart("muffleWarning")
        }
      )
      expect_false(is.null(warn_msg))
      expect_true(startsWith(
        warn_msg,
        paste0("Could not persist summaries to ", expected_sum_dir, " (")
      ))
      expect_true(endsWith(warn_msg, "); returning them in memory."))
      expect_s3_class(w_ro, "moire_summaries")
      expect_false(isTRUE(attr(w_ro, "persisted")))
      expect_false(dir.exists(file.path(ro_dir, "summaries")))
      expect_equal(w_ro$runs, summarize_runs(open_moire_store(ro_dir)))
    }
  }
})

test_that("mid-run Analysis with one chain still in burn-in persists cache cleanly", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  mid_dir <- copy_store_dir(summary_fixtures$clone_pt_dir, "moire-sum-mid-")
  on.exit(unlink(mid_dir, recursive = TRUE), add = TRUE)
  drop_sampling_windows(mid_dir, 2L, keep = 0L)

  expect_message(
    w_mid <- write_summaries(mid_dir),
    "Skipping chain-02"
  )
  expect_true(isTRUE(attr(w_mid, "persisted")))
  expect_identical(w_mid$meta$through_window, list("chain-01" = 3L, "chain-02" = 1L))
  expect_identical(w_mid$meta$sampling_through_window, list("chain-01" = 3L, "chain-02" = NULL))
  raw_json <- jsonlite::fromJSON(
    file.path(mid_dir, "summaries", "summaries.json"),
    simplifyVector = FALSE
  )
  expect_true("chain-02" %in% names(raw_json$sampling_through_window))
  expect_null(raw_json$sampling_through_window[["chain-02"]])
  expect_identical(nrow(w_mid$runs), 2L)
  expect_true(any(w_mid$acceptance$chain == 2L & w_mid$acceptance$phase == "burn_in"))

  r_mid <- read_summaries(mid_dir)
  expect_identical(r_mid, w_mid)
})

withr_cleanup_fixtures()
