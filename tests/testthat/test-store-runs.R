# Tests for summarize_runs() and print.moire_store().

test_that("summarize_runs returns all spec columns and matches raw tables on a completed 2-chain store", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_test_data(num_samples = 6L, num_loci = 3L, num_alleles = 4L, seed = 4101L)
  out_dir <- tempfile("moire-runs-base-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

  # burnin = 12, samples_per_chain = 16, thin = 2, window = 8:
  #   Window 0: burn_in  iter 1..8   (4 rows)
  #   Window 1: burn_in  iter 9..12  (2 rows)
  #   Window 2: sampling iter 13..20 (4 rows)
  #   Window 3: sampling iter 21..28 (4 rows)
  store <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    burnin = 12,
    samples_per_chain = 16,
    thin = 2,
    window = 8,
    num_chains = 2,
    num_cores = 1,
    pt_chains = 2,
    output_dir = out_dir,
    verbose = FALSE,
    seed = 4102L
  )

  res <- summarize_runs(store)
  expect_s3_class(res, "data.frame")

  expected_cols <- c(
    "chain", "run", "status", "phase",
    "windows", "burn_in_windows", "sampling_windows",
    "last_window", "last_iteration",
    "burn_in", "samples", "sampling_draws",
    "resumes", "seconds", "sweeps_per_second",
    "non_finite", "started_at", "updated_at"
  )
  expect_identical(names(res), expected_cols)
  expect_identical(nrow(res), 2L)

  # Column types
  expect_type(res$chain, "integer")
  expect_type(res$run, "character")
  expect_type(res$status, "character")
  expect_type(res$phase, "character")
  expect_type(res$windows, "integer")
  expect_type(res$burn_in_windows, "integer")
  expect_type(res$sampling_windows, "integer")
  expect_type(res$last_window, "integer")
  expect_type(res$last_iteration, "integer")
  expect_type(res$burn_in, "integer")
  expect_type(res$samples, "integer")
  expect_type(res$sampling_draws, "integer")
  expect_type(res$resumes, "integer")
  expect_type(res$seconds, "double")
  expect_type(res$sweeps_per_second, "double")
  expect_type(res$non_finite, "integer")
  expect_type(res$started_at, "character")
  expect_type(res$updated_at, "character")

  expect_identical(res$chain, c(1L, 2L))
  expect_identical(res$run, c("chain-01", "chain-02"))
  expect_identical(res$status, c("completed", "completed"))
  expect_identical(res$phase, c("sampling", "sampling"))
  expect_identical(res$windows, c(4L, 4L))
  expect_identical(res$burn_in_windows, c(2L, 2L))
  expect_identical(res$sampling_windows, c(2L, 2L))
  expect_identical(res$last_window, c(3L, 3L))
  expect_identical(res$last_iteration, c(28L, 28L))
  expect_identical(res$burn_in, c(12L, 12L))
  expect_identical(res$samples, c(16L, 16L))
  expect_identical(res$resumes, c(0L, 0L))
  expect_identical(res$non_finite, c(0L, 0L))

  # Independent ground truth from read_store_table()
  rs_samp <- read_store_table(store, "run_scalars", phase = "sampling")
  ev_all <- read_store_table(store, "events")
  for (i in 1:2) {
    expect_identical(res$sampling_draws[[i]], sum(rs_samp$chain == i))

    ev_c <- ev_all[ev_all$chain == i, , drop = FALSE]
    wc_rows <- ev_c[ev_c$type == "window_closed", , drop = FALSE]
    wc_sec <- sum(vapply(wc_rows$payload, function(p) {
      as.numeric(jsonlite::fromJSON(p, simplifyVector = FALSE)$seconds)
    }, numeric(1)))
    expect_equal(res$seconds[[i]], wc_sec, tolerance = 1e-12)
    if (wc_sec > 0) {
      expect_equal(res$sweeps_per_second[[i]], 28 / wc_sec, tolerance = 1e-12)
    } else {
      expect_true(is.na(res$sweeps_per_second[[i]]))
    }

    man <- jsonlite::fromJSON(
      file.path(store$run_dirs[[i]], "manifest.json"),
      simplifyVector = FALSE
    )
    expect_identical(res$started_at[[i]], as.character(man$started_at))
    expect_identical(res$updated_at[[i]], as.character(ev_c$wall_time[[nrow(ev_c)]]))
  }

  # Path input returns identical table
  expect_identical(summarize_runs(out_dir), res)

  # Exported store has seconds == 0 -> sweeps_per_second is NA_real_
  fit <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    burnin = 8,
    samples_per_chain = 16,
    thin = 2,
    verbose = FALSE,
    seed = 4103L
  )
  exp_dir <- tempfile("moire-runs-exp-")
  on.exit(unlink(exp_dir, recursive = TRUE), add = TRUE)
  exp_store <- export_parquet(fit, exp_dir, window = 8L)
  res_exp <- summarize_runs(exp_store)
  expect_identical(res_exp$status, "completed")
  expect_identical(res_exp$seconds, 0)
  expect_true(is.na(res_exp$sweeps_per_second))

  # Passing a moire_fit errors with spec wording
  expect_error(
    summarize_runs(fit),
    "summarize_runs\\(\\) reads a run store; write one with export_parquet\\(fit, dir\\)"
  )
  expect_error(summarize_runs(123), "moire_store")
})

test_that("summarize_runs reports all status cases, zero-sweep Windows (H2), empty Runs, and missing manifest.json", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_test_data(num_samples = 6L, num_loci = 3L, num_alleles = 4L, seed = 4110L)

  # 1. in_progress: no run_ended (drop final marker), and run_resumed after run_ended
  d_prog <- tempfile("moire-runs-prog-")
  on.exit(unlink(d_prog, recursive = TRUE), add = TRUE)
  run_mcmc(
    sim, is_missing = sim$is_missing,
    burnin = 8, samples_per_chain = 8, thin = 2, window = 8,
    output_dir = d_prog, verbose = FALSE, seed = 4111L
  )
  run_dir <- file.path(d_prog, "chain-01")
  # Drop sampling marker (Window 1) -> only Window 0 (burn_in, no run_ended) remains
  unlink(file.path(run_dir, "_closed", "window-000001"))
  r_no_end <- summarize_runs(d_prog)
  expect_identical(r_no_end$status, "in_progress")
  expect_identical(r_no_end$phase, "burn_in")
  expect_identical(r_no_end$windows, 1L)
  expect_identical(r_no_end$burn_in_windows, 1L)
  expect_identical(r_no_end$sampling_windows, 0L)
  expect_identical(r_no_end$sampling_draws, 0L)

  # Restore by running fresh, resuming with 2 extra Windows, then dropping last marker
  d_res <- tempfile("moire-runs-res-prog-")
  on.exit(unlink(d_res, recursive = TRUE), add = TRUE)
  run_mcmc(
    sim, is_missing = sim$is_missing,
    burnin = 8, samples_per_chain = 8, thin = 2, window = 8,
    output_dir = d_res, verbose = FALSE, seed = 4112L
  )
  resume_mcmc(d_res, samples_per_chain = 24)
  # Window 1 had run_ended("completed"), Window 2 has run_resumed, Window 3 has run_ended
  unlink(file.path(d_res, "chain-01", "_closed", "window-000003"))
  r_res_prog <- summarize_runs(d_res)
  expect_identical(r_res_prog$status, "in_progress")
  expect_identical(r_res_prog$resumes, 1L)
  expect_identical(r_res_prog$samples, 24L)

  # 2. interrupted: 0-sweep boundary interrupt (Window 0: 1..8, Window 1: 8..8)
  d_int <- tempfile("moire-runs-int-")
  on.exit(unlink(d_int, recursive = TRUE), add = TRUE)
  old_opt <- options(moire.interrupt_after = 8L)
  tryCatch(
    suppressMessages(run_mcmc(
      sim, is_missing = sim$is_missing,
      burnin = 16, samples_per_chain = 16, thin = 2, window = 8,
      output_dir = d_int, verbose = FALSE, seed = 4113L
    )),
    error = function(e) NULL,
    finally = options(old_opt)
  )
  r_int <- summarize_runs(d_int)
  expect_identical(r_int$status, "interrupted")
  expect_identical(r_int$windows, 2L)
  expect_identical(r_int$last_window, 1L)
  expect_identical(r_int$last_iteration, 8L)
  expect_identical(r_int$sampling_draws, 0L)
  # H2: Window 0 = 8 sweeps, Window 1 (8..8) = 0 sweeps -> total 8 sweeps, NOT 9
  if (r_int$seconds > 0) {
    expect_equal(r_int$sweeps_per_second, 8 / r_int$seconds, tolerance = 1e-12)
  }

  # 3. max_runtime = 0 (0-sweep Window 0)
  d_rt <- tempfile("moire-runs-maxrt-")
  on.exit(unlink(d_rt, recursive = TRUE), add = TRUE)
  run_mcmc(
    sim, is_missing = sim$is_missing,
    burnin = 16, samples_per_chain = 16, thin = 2, window = 8,
    max_runtime = 0, output_dir = d_rt, verbose = FALSE, seed = 4114L
  )
  r_rt <- summarize_runs(d_rt)
  expect_identical(r_rt$status, "max_runtime")
  expect_identical(r_rt$windows, 1L)
  expect_identical(r_rt$last_window, 0L)
  expect_identical(r_rt$last_iteration, 0L)
  expect_identical(r_rt$sampling_draws, 0L)
  # Even if seconds > 0, 0 sweeps must give sweeps_per_second == 0 (never 1/seconds)
  if (r_rt$seconds > 0) {
    expect_identical(r_rt$sweeps_per_second, 0)
  } else {
    expect_true(is.na(r_rt$sweeps_per_second))
  }
  # Force positive window_closed seconds in Window 0 to strictly prove 0 / 2 == 0 (not 1 / 2)
  ev_rt_p <- file.path(d_rt, "chain-01", "events", "window-000000.parquet")
  ev_rt_df <- as.data.frame(nanoparquet::read_parquet(ev_rt_p), stringsAsFactors = FALSE)
  wc_row <- which(ev_rt_df$type == "window_closed")[[1L]]
  p_obj <- jsonlite::fromJSON(ev_rt_df$payload[[wc_row]], simplifyVector = FALSE)
  p_obj$seconds <- 2.0
  ev_rt_df$payload[[wc_row]] <- moire:::encode_event_payload(p_obj)
  ev_schema <- moire:::store_schema(
    readRDS(file.path(d_rt, "analysis.rds"))$model,
    readRDS(file.path(d_rt, "analysis.rds"))$sampler_args
  )[["events"]]
  moire:::write_parquet_atomic(ev_rt_p, ev_rt_df, ev_schema)
  r_rt_pos <- summarize_runs(d_rt)
  expect_equal(r_rt_pos$seconds, 2.0, tolerance = 1e-12)
  expect_identical(r_rt_pos$sweeps_per_second, 0)

  # 4. initialization_failed (0-sweep Window 0)
  sim_fail <- sim
  sim_fail$data[[1L]][[1L]] <- c(1L, 1L, rep(0L, length(sim_fail$data[[1L]][[1L]]) - 2L))
  sim_fail$is_missing[1L, 1L] <- FALSE
  d_fail <- tempfile("moire-runs-initfail-")
  on.exit(unlink(d_fail, recursive = TRUE), add = TRUE)
  tryCatch(
    suppressMessages(run_mcmc(
      sim_fail, is_missing = sim_fail$is_missing,
      burnin = 8, samples_per_chain = 8, max_coi = 1, max_eps_pos = 0,
      max_initialization_tries = 2, window = 4, output_dir = d_fail,
      verbose = FALSE, seed = 4115L
    )),
    error = function(e) NULL
  )
  r_fail <- summarize_runs(d_fail)
  expect_identical(r_fail$status, "initialization_failed")
  expect_identical(r_fail$windows, 1L)
  expect_identical(r_fail$last_window, 0L)
  expect_identical(r_fail$last_iteration, 0L)
  expect_identical(r_fail$sampling_draws, 0L)
  expect_identical(r_fail$seconds, 0)
  expect_true(is.na(r_fail$sweeps_per_second))

  # 5. Run with 0 closed Windows (0 events -> updated_at = NA_character_, phase = NA)
  unlink(file.path(run_dir, "_closed", "window-000000"))
  r_empty <- summarize_runs(d_prog)
  expect_identical(r_empty$status, "in_progress")
  expect_identical(r_empty$phase, NA_character_)
  expect_identical(r_empty$windows, 0L)
  expect_identical(r_empty$burn_in_windows, 0L)
  expect_identical(r_empty$sampling_windows, 0L)
  expect_identical(r_empty$last_window, NA_integer_)
  expect_identical(r_empty$last_iteration, 0L)
  expect_identical(r_empty$burn_in, 8L)
  expect_identical(r_empty$samples, 8L)
  expect_identical(r_empty$sampling_draws, 0L)
  expect_identical(r_empty$resumes, 0L)
  expect_identical(r_empty$seconds, 0)
  expect_identical(r_empty$sweeps_per_second, NA_real_)
  expect_identical(r_empty$non_finite, 0L)
  expect_false(is.na(r_empty$started_at))
  expect_identical(r_empty$updated_at, NA_character_)

  # 6. Missing manifest.json / uncreated Run directory in Analysis handled gracefully
  unlink(file.path(run_dir, "manifest.json"))
  r_noman <- summarize_runs(d_prog)
  expect_identical(r_noman$status, "in_progress")
  expect_identical(r_noman$phase, NA_character_)
  expect_identical(r_noman$windows, 0L)
  expect_identical(r_noman$burn_in, NA_integer_)
  expect_identical(r_noman$samples, NA_integer_)
  expect_identical(r_noman$started_at, NA_character_)
  expect_identical(r_noman$updated_at, NA_character_)

  unlink(run_dir, recursive = TRUE)
  r_nodir <- summarize_runs(d_prog)
  expect_identical(r_nodir$status, "in_progress")
  expect_identical(r_nodir$windows, 0L)
  expect_identical(r_nodir$burn_in, NA_integer_)
  expect_identical(r_nodir$updated_at, NA_character_)

  # 7. Genuine 1-sweep Windows (window = 1, burnin = 0, samples_per_chain = 2) count 1 sweep each
  d_one <- tempfile("moire-runs-one-")
  on.exit(unlink(d_one, recursive = TRUE), add = TRUE)
  run_mcmc(
    sim, is_missing = sim$is_missing,
    burnin = 0, samples_per_chain = 2, thin = 1, window = 1,
    output_dir = d_one, verbose = FALSE, seed = 4116L
  )
  r_one <- summarize_runs(d_one)
  expect_identical(r_one$windows, 2L)
  expect_identical(r_one$last_iteration, 2L)
  if (r_one$seconds > 0) {
    expect_equal(r_one$sweeps_per_second, 2 / r_one$seconds, tolerance = 1e-12)
  }
})

test_that("summarize_runs tracks resumes, target_samples, non_finite events, single-Run handles, and standalone Runs", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_test_data(num_samples = 6L, num_loci = 3L, num_alleles = 4L, seed = 4120L)
  out_dir <- tempfile("moire-runs-res-nf-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

  run_mcmc(
    sim, is_missing = sim$is_missing,
    burnin = 8, samples_per_chain = 8, thin = 2, window = 8,
    num_chains = 2, num_cores = 1,
    output_dir = out_dir, verbose = FALSE, seed = 4121L
  )
  # Resume twice with increasing targets
  resume_mcmc(out_dir, samples_per_chain = 16)
  resume_mcmc(out_dir, samples_per_chain = 24)

  res_resumed <- summarize_runs(out_dir)
  expect_identical(res_resumed$resumes, c(2L, 2L))
  expect_identical(res_resumed$samples, c(24L, 24L))
  expect_identical(res_resumed$status, c("completed", "completed"))
  expect_identical(res_resumed$sampling_draws, c(12L, 12L))

  # Verify samples follows last run_resumed$target_samples even if manifest.json still holds original target
  man1_p <- file.path(out_dir, "chain-01", "manifest.json")
  man1 <- jsonlite::fromJSON(man1_p, simplifyVector = FALSE)
  man1$samples <- 8L
  moire:::write_json_atomic(man1_p, man1, pretty = TRUE)
  expect_identical(summarize_runs(out_dir)$samples[[1L]], 24L)

  # Inject two non_finite_value events into chain-02 Window 1 events parquet
  ev2_p <- file.path(out_dir, "chain-02", "events", "window-000001.parquet")
  ev2_df <- as.data.frame(nanoparquet::read_parquet(ev2_p), stringsAsFactors = FALSE)
  nf_rows <- data.frame(
    iteration = c(10, 12),
    phase = c("sampling", "sampling"),
    window = c(1, 1),
    wall_time = rep(ev2_df$wall_time[[1L]], 2L),
    type = c("non_finite_value", "non_finite_value"),
    payload = c(
      '{"sample_idx":1,"locus_idx":1,"prior_counts":{}}',
      '{"sample_idx":2,"locus_idx":1,"prior_counts":{}}'
    ),
    stringsAsFactors = FALSE
  )
  ev2_new <- rbind(nf_rows, ev2_df)
  rownames(ev2_new) <- NULL
  ev_schema <- moire:::store_schema(
    readRDS(file.path(out_dir, "analysis.rds"))$model,
    readRDS(file.path(out_dir, "analysis.rds"))$sampler_args
  )[["events"]]
  moire:::write_parquet_atomic(ev2_p, ev2_new, ev_schema)
  # Update marker table row count to stay consistent
  m2_p <- file.path(out_dir, "chain-02", "_closed", "window-000001")
  m2 <- jsonlite::fromJSON(m2_p, simplifyVector = FALSE)
  m2$tables$events <- nrow(ev2_new)
  moire:::write_json_atomic(m2_p, m2, pretty = TRUE)

  res_nf <- summarize_runs(out_dir)
  expect_identical(res_nf$non_finite, c(0L, 2L))

  # Works on single Run inside Analysis (open_moire_store(<analysis>/chain-01) and path)
  c1_dir <- file.path(out_dir, "chain-01")
  run_store <- open_moire_store(c1_dir)
  res_c1 <- summarize_runs(run_store)
  expect_identical(nrow(res_c1), 1L)
  expect_identical(res_c1$chain, 1L)
  expect_identical(res_c1$run, "chain-01")
  expect_identical(res_c1, res_nf[1L, , drop = FALSE])
  expect_identical(summarize_runs(c1_dir), res_c1)

  # Single Run for chain-02 inside Analysis gets chain = 1L and run = "chain-02"
  c2_store <- open_moire_store(file.path(out_dir, "chain-02"))
  res_c2 <- summarize_runs(c2_store)
  expect_identical(nrow(res_c2), 1L)
  expect_identical(res_c2$chain, 1L)
  expect_identical(res_c2$run, "chain-02")
  expect_identical(res_c2$non_finite, 2L)

  # Works on standalone Run directory copied away from analysis.rds
  solo_parent <- tempfile("moire-runs-solo-")
  dir.create(solo_parent, recursive = TRUE)
  on.exit(unlink(solo_parent, recursive = TRUE), add = TRUE)
  expect_true(file.copy(c1_dir, solo_parent, recursive = TRUE))
  solo_dir <- file.path(solo_parent, "chain-01")
  expect_false(file.exists(file.path(solo_parent, "analysis.rds")))

  solo_store <- open_moire_store(solo_dir)
  expect_null(solo_store$analysis)
  res_solo <- summarize_runs(solo_store)
  expect_identical(res_solo, res_c1)
  expect_identical(summarize_runs(solo_dir), res_c1)
})

test_that("print.moire_store prints one line per Run from summarize_runs with conditional non_finite= and never calls check_fit", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_test_data(num_samples = 6L, num_loci = 3L, num_alleles = 4L, seed = 4130L)
  out_dir <- tempfile("moire-runs-print-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

  store <- run_mcmc(
    sim, is_missing = sim$is_missing,
    burnin = 8, samples_per_chain = 16, thin = 2, window = 8,
    num_chains = 2, num_cores = 1,
    output_dir = out_dir, verbose = FALSE, seed = 4131L
  )

  # Inject 1 non_finite_value event into chain-02 only
  ev2_p <- file.path(out_dir, "chain-02", "events", "window-000001.parquet")
  ev2_df <- as.data.frame(nanoparquet::read_parquet(ev2_p), stringsAsFactors = FALSE)
  nf_row <- data.frame(
    iteration = 10,
    phase = "sampling",
    window = 1,
    wall_time = ev2_df$wall_time[[1L]],
    type = "non_finite_value",
    payload = '{"sample_idx":1,"locus_idx":1,"prior_counts":{}}',
    stringsAsFactors = FALSE
  )
  ev2_new <- rbind(nf_row, ev2_df)
  rownames(ev2_new) <- NULL
  ev_schema <- moire:::store_schema(
    readRDS(file.path(out_dir, "analysis.rds"))$model,
    readRDS(file.path(out_dir, "analysis.rds"))$sampler_args
  )[["events"]]
  moire:::write_parquet_atomic(ev2_p, ev2_new, ev_schema)
  m2_p <- file.path(out_dir, "chain-02", "_closed", "window-000001")
  m2 <- jsonlite::fromJSON(m2_p, simplifyVector = FALSE)
  m2$tables$events <- nrow(ev2_new)
  moire:::write_json_atomic(m2_p, m2, pretty = TRUE)

  check_fit_called <- FALSE
  testthat::local_mocked_bindings(
    check_fit = function(...) {
      check_fit_called <<- TRUE
      stop("check_fit must not be called by print.moire_store()")
    },
    .package = "moire"
  )

  lines <- capture.output(ret <- print(store))
  expect_false(check_fit_called)
  expect_identical(ret, store)
  expect_identical(length(lines), 3L)

  # Header line preserved
  expect_match(lines[[1L]], "^MOIRE run store \\(analysis, resumable\\):")

  # Chain 1: no non_finite=
  expect_match(lines[[2L]], "chain-01: completed")
  expect_match(lines[[2L]], "phase=sampling")
  expect_match(lines[[2L]], "windows=3 \\(last=2\\)")
  expect_match(lines[[2L]], "iteration=24")
  expect_match(lines[[2L]], "draws=8")
  expect_match(lines[[2L]], "sweeps/s=")
  expect_false(grepl("non_finite=", lines[[2L]]))

  # Chain 2: includes non_finite=1
  expect_match(lines[[3L]], "chain-02: completed")
  expect_match(lines[[3L]], "draws=8")
  expect_match(lines[[3L]], "non_finite=1")

  # Empty Run (0 closed Windows) prints in_progress with phase=none and last=none
  unlink(list.files(file.path(out_dir, "chain-01", "_closed"), full.names = TRUE))
  lines_empty <- capture.output(print(store))
  expect_match(lines_empty[[2L]], "chain-01: in_progress")
  expect_match(lines_empty[[2L]], "phase=none")
  expect_match(lines_empty[[2L]], "windows=0 \\(last=none\\)")
  expect_match(lines_empty[[2L]], "iteration=0")
  expect_match(lines_empty[[2L]], "draws=0")
  expect_match(lines_empty[[2L]], "sweeps/s=NA")
  expect_false(grepl("non_finite=", lines_empty[[2L]]))
})



