# Crash recovery and refusal tests for `resume_mcmc()`.

# Snapshot every file (including hidden dot-files) under `dir` as a named
# vector of MD5 digests keyed by relative path, so tests can prove a refusal
# left the store byte-identical.
snapshot_store_bytes <- function(dir) {
  rel <- sort(list.files(dir, all.files = TRUE, recursive = TRUE))
  full <- file.path(dir, rel)
  keep <- !dir.exists(full)
  rel <- rel[keep]
  full <- full[keep]
  if (!length(full)) {
    return(stats::setNames(character(0), character(0)))
  }
  stats::setNames(unname(tools::md5sum(full)), rel)
}

# Copy a store directory recursively (including hidden files) into a fresh
# temporary directory that is cleaned up when the calling frame exits.
clone_store_dir <- function(src, env = parent.frame()) {
  dst <- tempfile("moire-resume-copy-")
  dir.create(dst, recursive = TRUE)
  do.call(on.exit, list(bquote(unlink(.(dst), recursive = TRUE)), add = TRUE),
          envir = env)
  rel <- list.files(src, all.files = TRUE, recursive = TRUE)
  for (r in rel) {
    src_f <- file.path(src, r)
    if (dir.exists(src_f)) {
      next
    }
    dst_f <- file.path(dst, r)
    dir.create(dirname(dst_f), recursive = TRUE, showWarnings = FALSE)
    ok <- file.copy(src_f, dst_f, overwrite = TRUE)
    if (!isTRUE(ok)) {
      stop("Failed to copy store file: ", r, call. = FALSE)
    }
  }
  dst
}

test_that("resume_mcmc refuses invalid stores, options, builds, hashes, and tampered checkpoints without modifying any file", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_test_data(num_samples = 6L, num_loci = 3L, num_alleles = 4L, seed = 1201L)
  base_dir <- tempfile("moire-refuse-base-")
  exp_dir <- tempfile("moire-refuse-exp-")
  on.exit(unlink(c(base_dir, exp_dir), recursive = TRUE), add = TRUE)

  # Build one valid live store and one exported store
  run_mcmc(
    sim,
    is_missing = sim$is_missing,
    burnin = 12,
    samples_per_chain = 16,
    thin = 2,
    pt_chains = 2,
    window = 8,
    output_dir = base_dir,
    verbose = FALSE,
    seed = 1202L
  )

  fit <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    burnin = 12,
    samples_per_chain = 16,
    thin = 2,
    pt_chains = 2,
    window = 8,
    verbose = FALSE,
    seed = 1202L
  )
  export_parquet(fit, exp_dir, window = 8)

  # 1. Exported store (resumable = FALSE)
  snap_exp <- snapshot_store_bytes(exp_dir)
  expect_error(resume_mcmc(exp_dir), "resumable|exported")
  expect_identical(snapshot_store_bytes(exp_dir), snap_exp)

  # 2. Missing directory / non-store directory / standalone Run without parent analysis.rds
  expect_error(resume_mcmc(tempfile("moire-missing-")), "does not exist")
  empty_dir <- tempfile("moire-not-store-")
  dir.create(empty_dir)
  on.exit(unlink(empty_dir, recursive = TRUE), add = TRUE)
  expect_error(resume_mcmc(empty_dir), "analysis\\.rds|manifest\\.json|Not a MOIRE")

  standalone_dir <- tempfile("moire-standalone-")
  dir.create(standalone_dir)
  on.exit(unlink(standalone_dir, recursive = TRUE), add = TRUE)
  file.copy(file.path(base_dir, "chain-01", "manifest.json"),
            file.path(standalone_dir, "manifest.json"))
  snap_standalone <- snapshot_store_bytes(standalone_dir)
  expect_error(resume_mcmc(standalone_dir), "analysis\\.rds")
  expect_identical(snapshot_store_bytes(standalone_dir), snap_standalone)

  # 3. Run with no checkpoint.rds (both removed and initialization-failure store)
  no_ckpt <- clone_store_dir(base_dir)
  unlink(file.path(no_ckpt, "chain-01", "checkpoint.rds"))
  snap <- snapshot_store_bytes(no_ckpt)
  expect_error(resume_mcmc(no_ckpt), "checkpoint")
  expect_identical(snapshot_store_bytes(no_ckpt), snap)

  sim_fail <- sim
  sim_fail$data[[1L]][[1L]] <- c(1L, 1L, rep(0L, length(sim_fail$data[[1L]][[1L]]) - 2L))
  sim_fail$is_missing[1L, 1L] <- FALSE
  initfail_dir <- tempfile("moire-refuse-initfail-")
  on.exit(unlink(initfail_dir, recursive = TRUE), add = TRUE)
  tryCatch(
    suppressMessages(run_mcmc(
      sim_fail, is_missing = sim_fail$is_missing,
      burnin = 8, samples_per_chain = 8, max_coi = 1, max_eps_pos = 0,
      max_initialization_tries = 2, window = 4, output_dir = initfail_dir,
      verbose = FALSE, seed = 1204L
    )),
    error = function(e) NULL
  )
  snap_if <- snapshot_store_bytes(initfail_dir)
  expect_error(resume_mcmc(initfail_dir), "checkpoint")
  expect_identical(snapshot_store_bytes(initfail_dir), snap_if)

  # 4. samples_per_chain below current target
  snap_base <- snapshot_store_bytes(base_dir)
  expect_error(resume_mcmc(base_dir, samples_per_chain = 10), "samples_per_chain|shorten|smaller")
  expect_identical(snapshot_store_bytes(base_dir), snap_base)

  # 5. Disallowed options (anything outside samples_per_chain, verbose, use_message, num_cores, max_runtime)
  for (bad_call in list(
    function() resume_mcmc(base_dir, window = 8),
    function() resume_mcmc(base_dir, thin = 2),
    function() resume_mcmc(base_dir, burnin = 12),
    function() resume_mcmc(base_dir, seed = 1202L),
    function() resume_mcmc(base_dir, pt_chains = 2),
    function() resume_mcmc(base_dir, clone_sharing = TRUE)
  )) {
    expect_error(bad_call(), "resume_mcmc\\(\\)")
    expect_identical(snapshot_store_bytes(base_dir), snap_base)
  }

  # 6. Checkpoint header mismatches: format_version, package_version, compiler_id, stdlib_id
  for (field in c("format_version", "package_version", "compiler_id", "stdlib_id")) {
    d <- clone_store_dir(base_dir)
    ckpt_p <- file.path(d, "chain-01", "checkpoint.rds")
    ckpt <- readRDS(ckpt_p)
    ckpt[[field]] <- if (identical(field, "format_version")) 99L else "other-build-value"
    saveRDS(ckpt, ckpt_p, compress = FALSE)
    snap <- snapshot_store_bytes(d)
    expect_error(resume_mcmc(d, samples_per_chain = 24), field, info = field)
    expect_identical(snapshot_store_bytes(d), snap, info = paste("byte-identical after", field))
  }

  # 7. Corrupted observations.parquet -> input_sha256 mismatch
  bad_obs <- clone_store_dir(base_dir)
  obs_p <- file.path(bad_obs, "chain-01", "structure", "observations.parquet")
  obs_df <- as.data.frame(nanoparquet::read_parquet(obs_p), stringsAsFactors = FALSE)
  obs_df$present[[1L]] <- 1L - as.integer(obs_df$present[[1L]])
  schema <- moire:::store_schema(
    readRDS(file.path(bad_obs, "analysis.rds"))$model,
    readRDS(file.path(bad_obs, "analysis.rds"))$sampler_args
  )
  moire:::write_parquet_atomic(obs_p, obs_df, schema[["structure/observations"]])
  snap <- snapshot_store_bytes(bad_obs)
  expect_error(resume_mcmc(bad_obs, samples_per_chain = 24), "input_sha256")
  expect_identical(snapshot_store_bytes(bad_obs), snap)

  # 8. Manifest window differs from checkpoint window
  bad_win <- clone_store_dir(base_dir)
  man_p <- file.path(bad_win, "chain-01", "manifest.json")
  man <- jsonlite::fromJSON(man_p, simplifyVector = FALSE)
  man$window <- 16L
  moire:::write_json_atomic(man_p, man, pretty = TRUE)
  snap <- snapshot_store_bytes(bad_win)
  expect_error(resume_mcmc(bad_win, samples_per_chain = 24), "window")
  expect_identical(snapshot_store_bytes(bad_win), snap)

  # 9. Tampered check_llik and check_prior
  for (chk in c("check_llik", "check_prior")) {
    d <- clone_store_dir(base_dir)
    ckpt_p <- file.path(d, "chain-01", "checkpoint.rds")
    ckpt <- readRDS(ckpt_p)
    ckpt[[chk]][[1L]] <- ckpt[[chk]][[1L]] + 1e-6
    saveRDS(ckpt, ckpt_p, compress = FALSE)
    snap <- snapshot_store_bytes(d)
    expect_error(resume_mcmc(d, samples_per_chain = 24), chk, info = chk)
    expect_identical(snapshot_store_bytes(d), snap, info = paste("byte-identical after", chk))
  }

  # 10. Multi-chain refusal: chain 2 tampered while chain 1 is valid leaves BOTH chains and analysis.rds untouched
  mc_dir <- tempfile("moire-refuse-mc-")
  on.exit(unlink(mc_dir, recursive = TRUE), add = TRUE)
  run_mcmc(
    sim, is_missing = sim$is_missing,
    burnin = 8, samples_per_chain = 8, thin = 2, window = 8,
    num_chains = 2, num_cores = 1,
    output_dir = mc_dir, verbose = FALSE, seed = 1203L
  )
  ckpt2_p <- file.path(mc_dir, "chain-02", "checkpoint.rds")
  ckpt2 <- readRDS(ckpt2_p)
  ckpt2$compiler_id <- "wrong-compiler"
  saveRDS(ckpt2, ckpt2_p, compress = FALSE)
  snap_mc <- snapshot_store_bytes(mc_dir)
  expect_error(resume_mcmc(mc_dir, samples_per_chain = 16), "compiler_id")
  expect_identical(snapshot_store_bytes(mc_dir), snap_mc)
})

test_that("resume_mcmc removes uncommitted markers, fsyncs _closed, then removes tables and hidden .in-flight files in strict order", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_test_data(num_samples = 6L, num_loci = 3L, num_alleles = 4L, seed = 1210L)
  dir <- tempfile("moire-recover-order-")
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)

  st_orig <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    burnin = 12,
    samples_per_chain = 16,
    thin = 2,
    window = 8,
    output_dir = dir,
    verbose = FALSE,
    seed = 1211L
  )
  orig_coi <- summarize_coi(st_orig)
  run_dir <- file.path(dir, "chain-01")
  ckpt <- readRDS(file.path(run_dir, "checkpoint.rds"))
  w_last <- as.integer(ckpt$last_closed_window)
  expect_identical(w_last, 3L)

  # Plant uncommitted Window w_last + 1 (both marker and table files)
  w_marker <- w_last + 1L
  w_tables_only <- w_last + 2L

  marker_extra <- file.path(run_dir, "_closed", sprintf("window-%06d", w_marker))
  file.copy(
    file.path(run_dir, "_closed", sprintf("window-%06d", w_last)),
    marker_extra
  )
  tbl_extra_1 <- file.path(run_dir, "run_scalars", sprintf("window-%06d.parquet", w_marker))
  tbl_extra_2 <- file.path(run_dir, "samples", sprintf("window-%06d.parquet", w_marker))
  file.copy(file.path(run_dir, "run_scalars", sprintf("window-%06d.parquet", w_last)), tbl_extra_1)
  file.copy(file.path(run_dir, "samples", sprintf("window-%06d.parquet", w_last)), tbl_extra_2)

  # Plant Window w_last + 2 with table files only (no marker)
  tbl_nomarker_1 <- file.path(run_dir, "run_scalars", sprintf("window-%06d.parquet", w_tables_only))
  tbl_nomarker_2 <- file.path(run_dir, "events", sprintf("window-%06d.parquet", w_tables_only))
  file.copy(file.path(run_dir, "run_scalars", sprintf("window-%06d.parquet", w_last)), tbl_nomarker_1)
  file.copy(file.path(run_dir, "events", sprintf("window-%06d.parquet", w_last)), tbl_nomarker_2)

  # Plant hidden .in-flight* files across run root, _closed/, and table dirs
  inflight_files <- c(
    file.path(run_dir, ".checkpoint.in-flight.rds"),
    file.path(run_dir, "_closed", sprintf(".window-%06d.in-flight", w_tables_only)),
    file.path(run_dir, "run_scalars", sprintf(".window-%06d.in-flight.parquet", w_tables_only)),
    file.path(run_dir, "samples", sprintf(".window-%06d.in-flight.parquet", w_tables_only))
  )
  for (f in inflight_files) {
    writeLines("partial", f)
  }

  # Trace unlink + fsync ordering during public resume_mcmc() call
  ops <- list()
  real_unlink <- moire:::store_unlink
  real_fsync <- moire:::fsync_path
  testthat::local_mocked_bindings(
    store_unlink = function(path) {
      ops[[length(ops) + 1L]] <<- list(op = "unlink", path = normalizePath(path, winslash = "/", mustWork = FALSE))
      real_unlink(path)
    },
    fsync_path = function(path) {
      ops[[length(ops) + 1L]] <<- list(op = "fsync", path = normalizePath(path, winslash = "/", mustWork = FALSE))
      real_fsync(path)
    },
    .package = "moire"
  )

  st_rec <- resume_mcmc(dir)

  # All planted artifacts are removed
  expect_false(file.exists(marker_extra))
  expect_false(file.exists(tbl_extra_1))
  expect_false(file.exists(tbl_extra_2))
  expect_false(file.exists(tbl_nomarker_1))
  expect_false(file.exists(tbl_nomarker_2))
  for (f in inflight_files) {
    expect_false(file.exists(f), info = paste("in-flight still present:", f))
  }

  # No .in-flight files remain anywhere under run_dir
  leftover_inflight <- list.files(run_dir, pattern = "\\.in-flight",
                                  all.files = TRUE, recursive = TRUE)
  expect_identical(leftover_inflight, character(0))

  # Committed Windows 0..w_last remain intact and match original summary
  ms <- moire:::closed_windows(run_dir)
  expect_identical(vapply(ms, `[[`, integer(1), "window"), 0:w_last)
  expect_identical(summarize_coi(st_rec), orig_coi)

  # Strict ordering assertion:
  #   unlink(_closed/window-...) < fsync(_closed) < unlink(<table>/window-....parquet) < unlink(.in-flight*)
  op_types <- vapply(ops, `[[`, character(1), "op")
  op_paths <- vapply(ops, `[[`, character(1), "path")
  closed_norm <- normalizePath(file.path(run_dir, "_closed"), winslash = "/", mustWork = TRUE)

  idx_marker <- which(op_types == "unlink" & grepl("/_closed/window-[0-9]+$", op_paths))
  idx_closed_fsync <- which(op_types == "fsync" & op_paths == closed_norm)
  idx_tables <- which(op_types == "unlink" & grepl("/window-[0-9]+\\.parquet$", op_paths))
  idx_inflight <- which(op_types == "unlink" & grepl("\\.in-flight", basename(op_paths)))

  expect_true(length(idx_marker) == 1L)
  expect_true(length(idx_closed_fsync) >= 1L)
  expect_identical(length(idx_tables), 4L)
  expect_identical(length(idx_inflight), length(inflight_files))

  first_closed_fsync <- min(idx_closed_fsync[idx_closed_fsync > max(idx_marker)])
  expect_true(is.finite(first_closed_fsync))
  expect_true(max(idx_marker) < first_closed_fsync)
  expect_true(first_closed_fsync < min(idx_tables))
  expect_true(max(idx_tables) < min(idx_inflight))
})

test_that("run_status_summary reports in_progress after run_resumed when no later run_ended is closed", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_test_data(num_samples = 6L, num_loci = 3L, num_alleles = 4L, seed = 1220L)
  dir <- tempfile("moire-status-resumed-")
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)

  # Initial run finishes with run_ended status = "completed" in Window 2
  run_mcmc(
    sim,
    is_missing = sim$is_missing,
    burnin = 8,
    samples_per_chain = 8,
    thin = 2,
    window = 8,
    output_dir = dir,
    verbose = FALSE,
    seed = 1221L
  )
  run_dir <- file.path(dir, "chain-01")
  expect_identical(moire:::run_status_summary(run_dir)$status, "completed")

  # Extend by two more Windows: Window 2 carries run_resumed, Window 3 carries run_ended
  resume_mcmc(dir, samples_per_chain = 24)
  st_after <- moire:::run_status_summary(run_dir)
  expect_identical(st_after$status, "completed")
  expect_identical(st_after$last_window, 3L)

  # Drop the final Window's commit marker to simulate a SIGKILL after Window 2 closed
  # (so events contain: Window 1 run_ended("completed"), Window 2 run_resumed)
  unlink(file.path(run_dir, "_closed", moire:::store_window_stem(st_after$last_window)))
  expect_identical(moire:::run_status_summary(run_dir)$status, "in_progress")

  printed <- paste(capture.output(print(open_moire_store(dir))), collapse = "\n")
  expect_match(printed, "in_progress")
  expect_false(grepl("completed", printed))

  # Extending by one more Window (both run_resumed and run_ended in the same Window)
  # restores "completed"
  resume_mcmc(dir, samples_per_chain = 32)
  expect_identical(moire:::run_status_summary(run_dir)$status, "completed")
})

