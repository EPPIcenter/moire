test_that("fsync_path syncs regular files, read-only files, and directories", {
  dir <- tempfile("moire-fsync-")
  dir.create(dir, recursive = TRUE)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)

  f <- file.path(dir, "plain.txt")
  writeLines("hello", f)

  expect_invisible(moire:::fsync_path(f))
  expect_invisible(moire:::fsync_path(dir))

  if (.Platform$OS.type == "unix") {
    ro <- file.path(dir, "readonly.txt")
    writeLines("read only", ro)
    Sys.chmod(ro, "0444")
    on.exit(if (file.exists(ro)) Sys.chmod(ro, "0644"), add = TRUE)
    expect_invisible(moire:::fsync_path(ro))
  }

  expect_error(moire:::fsync_path(file.path(dir, "does-not-exist")))
})

test_that("write_atomic writes through an in-flight sibling and fsyncs file and parent", {
  dir <- tempfile("moire-atomic-")
  dir.create(dir, recursive = TRUE)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)

  target <- file.path(dir, "data.txt")
  synced <- character()

  real_fsync <- moire:::fsync_path
  testthat::local_mocked_bindings(
    fsync_path = function(path) {
      synced <<- c(synced, normalizePath(path, winslash = "/", mustWork = FALSE))
      real_fsync(path)
    },
    .package = "moire"
  )

  moire:::write_atomic(target, function(tmp) {
    expect_false(file.exists(target))
    expect_true(grepl("^\\..*in-flight", basename(tmp)))
    writeLines("atomic", tmp)
  })

  expect_true(file.exists(target))
  expect_equal(readLines(target), "atomic")
  expect_equal(list.files(dir, all.files = TRUE, no.. = TRUE), "data.txt")
  norm_dir <- normalizePath(dir, winslash = "/")
  expect_true(any(grepl("\\.in-flight", basename(synced))))
  expect_true(norm_dir %in% synced)
})

test_that("commit_window omits zero-row tables and writes zstd level 3 without DELTA_BINARY_PACKED", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  run_dir <- tempfile("moire-commit-")
  dir.create(run_dir, recursive = TRUE)
  on.exit(unlink(run_dir, recursive = TRUE), add = TRUE)

  tbl_schema <- list(
    run_scalars = list(
      kind = "trace",
      phases = c("burn_in", "sampling"),
      columns = list(
        iteration = "INT64",
        phase = "STRING",
        window = "INT64",
        likelihood = "FLOAT",
        flag = "BOOLEAN",
        code = list("INT", bit_width = 8L, is_signed = TRUE)
      )
    ),
    empty_list_tbl = list(
      kind = "trace",
      phases = "sampling",
      columns = list(
        iteration = "INT64",
        phase = "STRING",
        window = "INT64",
        founders = list("LIST", element = "INT32")
      )
    )
  )

  non_empty <- data.frame(
    iteration = c(1, 2),
    phase = c("sampling", "sampling"),
    window = c(0, 0),
    likelihood = c(-10.5, -9.25),
    flag = c(TRUE, FALSE),
    code = c(0L, 1L),
    stringsAsFactors = FALSE
  )
  empty_df <- data.frame(
    iteration = numeric(0),
    phase = character(0),
    window = numeric(0),
    stringsAsFactors = FALSE
  )
  empty_df$founders <- list()

  moire:::commit_window(
    run_dir = run_dir,
    window = 0L,
    tables = list(run_scalars = non_empty, empty_list_tbl = empty_df),
    meta = list(first_iteration = 1L, last_iteration = 2L,
                phase = "sampling", recorded_rows = 2L),
    schema = tbl_schema
  )

  pq_path <- file.path(run_dir, "run_scalars", "window-000000.parquet")
  expect_true(file.exists(pq_path))
  expect_false(dir.exists(file.path(run_dir, "empty_list_tbl")))

  marker_path <- file.path(run_dir, "_closed", "window-000000")
  expect_true(file.exists(marker_path))
  marker <- jsonlite::fromJSON(marker_path, simplifyVector = FALSE)
  expect_equal(marker$window, 0L)
  expect_equal(marker$tables$run_scalars, 2L)
  expect_equal(marker$tables$empty_list_tbl, 0L)

  meta <- nanoparquet::read_parquet_metadata(pq_path)
  expect_true(all(meta$column_chunks$codec == "ZSTD"))
  expect_false(any(grepl("DELTA_BINARY_PACKED", meta$column_chunks$encodings)))
})

test_that("write_checkpoint writes checkpoint-burn-in.rds before renaming checkpoint.rds", {
  run_dir <- tempfile("moire-ckpt-")
  dir.create(run_dir, recursive = TRUE)
  on.exit(unlink(run_dir, recursive = TRUE), add = TRUE)

  state1 <- list(window = 0L, burn_in_ended = FALSE)
  moire:::write_checkpoint(run_dir, state1, burn_in_ended = FALSE)
  expect_true(file.exists(file.path(run_dir, "checkpoint.rds")))
  expect_false(file.exists(file.path(run_dir, "checkpoint-burn-in.rds")))

  events <- character()
  ckpt_existed_at_burn_in_sync <- NA
  real_fsync <- moire:::fsync_path
  testthat::local_mocked_bindings(
    fsync_path = function(path) {
      bn <- basename(path)
      events <<- c(events, bn)
      if (grepl("checkpoint-burn-in", bn)) {
        ckpt_existed_at_burn_in_sync <<- identical(
          readRDS(file.path(run_dir, "checkpoint.rds")),
          state1
        )
      }
      real_fsync(path)
    },
    .package = "moire"
  )

  state2 <- list(window = 1L, burn_in_ended = TRUE)
  moire:::write_checkpoint(run_dir, state2, burn_in_ended = TRUE)

  expect_true(file.exists(file.path(run_dir, "checkpoint-burn-in.rds")))
  expect_true(isTRUE(ckpt_existed_at_burn_in_sync))
  expect_equal(readRDS(file.path(run_dir, "checkpoint.rds")), state2)
  expect_equal(readRDS(file.path(run_dir, "checkpoint-burn-in.rds")), state2)

  # checkpoint-burn-in.rds must be synced before the final rename sync of checkpoint.rds
  burn_idx <- which(grepl("checkpoint-burn-in", events))
  expect_true(length(burn_idx) >= 1L)
  expect_equal(events[[length(events)]], basename(run_dir))
  expect_true(burn_idx[[1]] < length(events))
  expect_equal(
    list.files(run_dir, pattern = "in-flight", all.files = TRUE),
    character(0)
  )
})

test_that("store_schema declares active tables, column types, and canonical samplers", {
  sim <- simulate_data(
    coi_rate = 2, num_samples = 4,
    epsilon_pos = 0.01, epsilon_neg = 0.1,
    locus_freq_alphas = list(rep(1, 3), rep(1, 3))
  )

  # Default K = 1, pt_chains = 1, binary, related_strains
  r1 <- moire:::resolve_mcmc_args(sim, burnin = 10, samples_per_chain = 10, seed = 1L)
  s1 <- moire:::store_schema(r1$model, moire:::recorded_sampler_args(r1$args))
  expect_true(all(c(
    "structure/samples", "structure/loci", "structure/observations",
    "structure/samplers", "run_scalars", "samples", "allele_frequencies",
    "acceptance", "events"
  ) %in% names(s1)))
  expect_false("structure/depth" %in% names(s1))
  expect_false("chains" %in% names(s1))
  expect_false("swaps" %in% names(s1))
  expect_true("relatedness" %in% names(s1$samples$columns))
  expect_false("reads" %in% names(s1[["structure/observations"]]$columns))
  expect_equal(
    s1[["structure/observations"]]$columns$present,
    list("INT", bit_width = 8L, is_signed = TRUE)
  )
  expect_equal(s1[["structure/observations"]]$columns$missing, "BOOLEAN")
  expect_equal(s1$acceptance$columns$tempered_chain, "INT64")
  expect_equal(s1$allele_frequencies$phases, "sampling")
  expect_equal(s1$run_scalars$phases, c("burn_in", "sampling"))

  # pt_chains = 3 enables chains and swaps
  r_pt <- moire:::resolve_mcmc_args(sim, burnin = 10, samples_per_chain = 10,
                                    pt_chains = 3, seed = 1L)
  s_pt <- moire:::store_schema(r_pt$model, moire:::recorded_sampler_args(r_pt$args))
  expect_true(all(c("chains", "swaps") %in% names(s_pt)))

  # allow_relatedness = FALSE omits samples.relatedness
  r_ind <- moire:::resolve_mcmc_args(sim, burnin = 10, samples_per_chain = 10,
                                     allow_relatedness = FALSE, seed = 1L)
  s_ind <- moire:::store_schema(r_ind$model, moire:::recorded_sampler_args(r_ind$args))
  expect_false("relatedness" %in% names(s_ind$samples$columns))

  # Canonical samplers table
  samplers <- moire:::active_samplers_table(r1$model, moire:::recorded_sampler_args(r1$args))
  expect_equal(names(samplers), c("sampler", "type", "target"))
  expect_true(all(c("allele_freq", "coi", "eps_neg", "eps_pos", "eff_coi",
                    "full_sample", "mean_coi", "drift", "ancestral_freq",
                    "drift_mean", "drift_conc", "split", "split_blocked",
                    "label", "merge") %in% samplers$sampler))
})

test_that("structure observations and depth preserve reads as DOUBLE only when observation == counts", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  df <- data.frame(
    sample_id = c("S1", "S1", "S1", "S2", "S2", "S3"),
    locus = c("L1", "L1", "L2", "L1", "L2", "L1"),
    allele = c("A", "B", "X", "A", "Y", "B"),
    reads = c(100.5, 49.5, 200.25, 80, 120.75, 150),
    stringsAsFactors = FALSE
  )
  dat <- load_long_form_data(df, warn_uninformative = FALSE)

  # count_observation = FALSE on read-count data omits reads and depth
  fit_bin <- run_mcmc(
    dat,
    count_observation = FALSE,
    burnin = 10,
    samples_per_chain = 10,
    verbose = FALSE,
    seed = 60L
  )
  dir_bin <- tempfile("moire-bin-on-counts-")
  on.exit(unlink(dir_bin, recursive = TRUE), add = TRUE)
  store_bin <- export_parquet(fit_bin, dir_bin, window = 10L)
  obs_bin <- read_store_table(store_bin, "structure/observations")
  expect_false("reads" %in% names(obs_bin))
  expect_false(file.exists(file.path(dir_bin, "chain-01", "structure", "depth.parquet")))
  rebuilt_bin <- moire:::store_data(store_bin)
  expect_identical(rebuilt_bin$data, fit_bin$args$data$data)
  expect_identical(
    moire:::compute_store_input_sha256(
      rebuilt_bin, moire:::fit_model(store_bin), store_bin$analysis$sampler_args
    ),
    store_bin$analysis$input_sha256
  )

  # count_observation = TRUE writes reads and depth as DOUBLE and round-trips identically
  r_cnt <- moire:::resolve_mcmc_args(dat, count_observation = TRUE,
                                     burnin = 10, samples_per_chain = 10, seed = 61L)
  sa_cnt <- moire:::recorded_sampler_args(r_cnt$args)
  sc_cnt <- moire:::store_schema(r_cnt$model, sa_cnt)
  expect_equal(sc_cnt[["structure/observations"]]$columns$reads, "DOUBLE")
  expect_equal(sc_cnt[["structure/depth"]]$columns$depth, "DOUBLE")

  run_cnt <- tempfile("moire-cnt-struct-")
  dir.create(run_cnt, recursive = TRUE)
  on.exit(unlink(run_cnt, recursive = TRUE), add = TRUE)
  fake_fit_cnt <- list(args = list(data = dat))
  moire:::write_run_structure(run_cnt, fake_fit_cnt, list(), r_cnt$model, sa_cnt, sc_cnt)
  moire:::write_run_manifest(
    run_cnt, "cnt-1", "2026-11-29T00:00:00Z",
    moire:::compute_store_input_sha256(dat, r_cnt$model, sa_cnt),
    1L, 61L, r_cnt$model, sa_cnt, 10L, resumable = FALSE
  )
  s_cnt <- open_moire_store(run_cnt)
  rebuilt_cnt <- moire:::store_data(s_cnt)
  expect_equal(rebuilt_cnt$read_counts, dat$read_counts)
  expect_equal(rebuilt_cnt$depth, dat$depth)
  expect_identical(
    moire:::compute_store_input_sha256(rebuilt_cnt, r_cnt$model, sa_cnt),
    moire:::compute_store_input_sha256(dat, r_cnt$model, sa_cnt)
  )
  expect_parquet_interop(run_cnt)
})

test_that("exported Parquet files interoperate across nanoparquet, duckdb, and arrow", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_test_data(num_samples = 6L, num_loci = 3L, num_alleles = 4L)
  fit <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    burnin = 15,
    samples_per_chain = 20,
    thin = 2,
    num_chains = 2,
    pt_chains = 3,
    verbose = FALSE,
    seed = 51L
  )

  out_dir <- tempfile("moire-interop-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  export_parquet(fit, out_dir, window = 10L)

  expect_parquet_interop(out_dir)
})

test_that("reader hides unclosed Windows and errors on a missing file named by a marker", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_test_data(num_samples = 4L, num_loci = 2L, num_alleles = 3L)
  fit <- run_mcmc(sim, burnin = 10, samples_per_chain = 20, verbose = FALSE, seed = 52L)

  out_dir <- tempfile("moire-protocol-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  export_parquet(fit, out_dir, window = 10L)

  run_dir <- file.path(out_dir, "chain-01")
  # Copy window-000001.parquet as an unclosed window-000002.parquet (no marker)
  extra_pq <- file.path(run_dir, "run_scalars", "window-000002.parquet")
  file.copy(file.path(run_dir, "run_scalars", "window-000001.parquet"), extra_pq)

  store <- open_moire_store(out_dir)
  rs <- read_store_table(store, "run_scalars")
  expect_equal(nrow(rs), 20L)
  expect_false(2 %in% rs$window)

  # Remove window-000001.parquet while its marker still lists > 0 rows
  missing_pq <- file.path(run_dir, "run_scalars", "window-000001.parquet")
  unlink(missing_pq)
  expect_error(
    read_store_table(store, "run_scalars"),
    regexp = "window-000001\\.parquet"
  )
})

test_that("export_parquet passes every created file and directory to fsync_path", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_test_data(num_samples = 4L, num_loci = 2L, num_alleles = 3L)
  fit <- run_mcmc(sim, burnin = 10, samples_per_chain = 20, num_chains = 2,
                  pt_chains = 2, verbose = FALSE, seed = 53L)

  out_dir <- tempfile("moire-fsync-audit-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

  synced <- character()
  real_fsync <- moire:::fsync_path
  testthat::local_mocked_bindings(
    fsync_path = function(path) {
      synced <<- c(synced, normalizePath(path, winslash = "/", mustWork = FALSE))
      real_fsync(path)
    },
    .package = "moire"
  )

  export_parquet(fit, out_dir, window = 10L)

  norm_out <- normalizePath(out_dir, winslash = "/")
  all_files <- normalizePath(
    list.files(out_dir, recursive = TRUE, full.names = TRUE, all.files = TRUE),
    winslash = "/"
  )
  all_dirs <- unique(c(norm_out, normalizePath(
    list.dirs(out_dir, recursive = TRUE, full.names = TRUE),
    winslash = "/"
  )))

  # Every created directory was passed to fsync_path()
  expect_true(all(all_dirs %in% synced))

  # Every created file had its in-flight sibling passed to fsync_path()
  expected_in_flight <- vapply(all_files, function(f) {
    normalizePath(moire:::in_flight_sibling(f), winslash = "/", mustWork = FALSE)
  }, character(1), USE.NAMES = FALSE)
  expect_true(all(expected_in_flight %in% synced))
})

test_that("export_parquet errors naming both packages when nanoparquet is absent; in-memory run_mcmc works", {
  sim <- store_test_data(num_samples = 4L, num_loci = 2L, num_alleles = 3L)
  out_dir <- tempfile("moire-missing-pkg-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

  real_req <- base::requireNamespace
  testthat::with_mocked_bindings(
    {
      fit <- run_mcmc(sim, burnin = 5, samples_per_chain = 5, verbose = FALSE, seed = 54L)
      expect_s3_class(fit, "moire_fit")
      err <- expect_error(export_parquet(fit, out_dir))
      expect_match(conditionMessage(err), "nanoparquet")
      expect_match(conditionMessage(err), "jsonlite")
      expect_false(dir.exists(out_dir))
    },
    requireNamespace = function(package, ...) {
      if (identical(package, "nanoparquet")) return(FALSE)
      real_req(package, ...)
    },
    .package = "base"
  )
})

test_that("validate_store_window and export_parquet reject window > .Machine$integer.max without coercion warning", {
  expect_no_warning(
    expect_error(
      moire:::validate_store_window(1e12, thin = 1L),
      "positive integer"
    )
  )

  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_test_data(num_samples = 4L, num_loci = 2L, num_alleles = 3L, seed = 55L)
  fit <- run_mcmc(sim, burnin = 4, samples_per_chain = 4, verbose = FALSE, seed = 56L)
  out_dir <- tempfile("moire-window-overflow-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

  expect_no_warning(
    expect_error(
      export_parquet(fit, out_dir, window = 1e12),
      "positive integer"
    )
  )
  expect_false(dir.exists(out_dir))
})
