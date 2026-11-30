# Tests for graceful SIGINT handling, partial/0-sweep Window flush,
# `moire_interrupted` condition, and resume.

capture_messages_and_condition <- function(expr) {
  msgs <- character(0)
  cond <- NULL
  withCallingHandlers(
    tryCatch(
      expr,
      error = function(e) {
        cond <<- e
        NULL
      },
      interrupt = function(e) {
        cond <<- e
        NULL
      }
    ),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  list(condition = cond, messages = msgs)
}

test_that("interrupt_after mid-burn-in, at 0 sweeps of a new Window, and mid-sampling flushes cleanly and resumes to full sample count", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_test_data(num_samples = 8L, num_loci = 4L, num_alleles = 4L, seed = 1401L)

  # burnin = 20, samples_per_chain = 20, thin = 2, window = 10:
  #   Window 0: burn_in  iter 1..10
  #   Window 1: burn_in  iter 11..20
  #   Window 2: sampling iter 21..30
  #   Window 3: sampling iter 31..40
  cases <- list(
    list(
      label = "mid-burn-in",
      interrupt_after = 5L,
      expected_phase = "burn_in",
      expected_window = 0L,
      expected_first_iter = 1L,
      expected_last_iter = 5L,
      expected_recorded_rows = 3L, # steps 0, 2, 4 -> iters 1, 3, 5
      expected_burnin_done = 5L,
      expected_samples_done = 0L,
      expected_burn_in_ended = FALSE
    ),
    list(
      label = "0-sweep at Window boundary (burn-in)",
      interrupt_after = 10L,
      expected_phase = "burn_in",
      expected_window = 1L,
      expected_first_iter = 10L,
      expected_last_iter = 10L,
      expected_recorded_rows = 0L,
      expected_burnin_done = 10L,
      expected_samples_done = 0L,
      expected_burn_in_ended = FALSE
    ),
    list(
      label = "0-sweep at sampling start (after burn-in)",
      interrupt_after = 20L,
      expected_phase = "sampling",
      expected_window = 2L,
      expected_first_iter = 20L,
      expected_last_iter = 20L,
      expected_recorded_rows = 0L,
      expected_burnin_done = 20L,
      expected_samples_done = 0L,
      expected_burn_in_ended = TRUE
    ),
    list(
      label = "mid-sampling",
      interrupt_after = 25L,
      expected_phase = "sampling",
      expected_window = 2L,
      expected_first_iter = 21L,
      expected_last_iter = 25L,
      expected_recorded_rows = 3L, # sampling steps 0, 2, 4 -> iters 21, 23, 25
      expected_burnin_done = 20L,
      expected_samples_done = 5L,
      expected_burn_in_ended = TRUE
    )
  )

  for (tc in cases) {
    out_dir <- tempfile(paste0("moire-int-", gsub("[^a-z0-9]", "-", tc$label), "-"))
    on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

    old_opt <- options(moire.interrupt_after = tc$interrupt_after)
    res <- tryCatch(
      capture_messages_and_condition(
        run_mcmc(
          sim,
          is_missing = sim$is_missing,
          burnin = 20,
          samples_per_chain = 20,
          thin = 2,
          window = 10,
          pt_chains = 2,
          verbose = FALSE,
          seed = 1402L,
          output_dir = out_dir
        )
      ),
      finally = options(old_opt)
    )

    # 1. Raised classed `moire_interrupted` error naming `resume_mcmc(path)`
    expect_s3_class(res$condition, c("moire_interrupted", "error", "condition"))
    expect_true(
      grepl("resume_mcmc\\(", conditionMessage(res$condition)),
      info = paste(tc$label, "condition message:", conditionMessage(res$condition))
    )
    expect_true(
      grepl(basename(out_dir), conditionMessage(res$condition), fixed = TRUE),
      info = paste(tc$label, "path in condition message:", conditionMessage(res$condition))
    )

    # 2. Suppressed redundant on.exit() "did not complete" / "Re-run with seed" message
    expect_false(
      any(grepl("did not complete|Re-run with seed", res$messages)),
      info = paste(tc$label, "unexpected messages:", paste(res$messages, collapse = " | "))
    )

    # 3. Closed partial (or 0-sweep events-only) Window marker on disk
    run_dir <- file.path(out_dir, "chain-01")
    markers <- moire:::closed_windows(run_dir)
    expect_identical(length(markers), tc$expected_window + 1L, info = tc$label)
    last_m <- markers[[length(markers)]]
    expect_identical(as.integer(last_m$window), tc$expected_window, info = tc$label)
    expect_identical(as.character(last_m$phase), tc$expected_phase, info = tc$label)
    expect_identical(as.integer(last_m$first_iteration), tc$expected_first_iter, info = tc$label)
    expect_identical(as.integer(last_m$last_iteration), tc$expected_last_iter, info = tc$label)
    expect_identical(as.integer(last_m$recorded_rows), tc$expected_recorded_rows, info = tc$label)

    if (tc$expected_recorded_rows == 0L) {
      # 0-sweep interrupted Window writes no trace or block Parquet files
      pq_name <- sprintf("window-%06d.parquet", tc$expected_window)
      expect_false(file.exists(file.path(run_dir, "run_scalars", pq_name)), info = tc$label)
      expect_false(file.exists(file.path(run_dir, "acceptance", pq_name)), info = tc$label)
      expect_true(file.exists(file.path(run_dir, "events", pq_name)), info = tc$label)
    }

    # 4. Checkpoint matches interrupted sweep count and post-canonicalize check values
    ckpt <- readRDS(file.path(run_dir, "checkpoint.rds"))
    expect_identical(as.integer(ckpt$sweeps_done), tc$interrupt_after, info = tc$label)
    expect_identical(as.integer(ckpt$burnin_done), tc$expected_burnin_done, info = tc$label)
    expect_identical(as.integer(ckpt$samples_done), tc$expected_samples_done, info = tc$label)
    expect_identical(as.integer(ckpt$last_closed_window), tc$expected_window, info = tc$label)
    expect_identical(isTRUE(ckpt$burn_in_ended), tc$expected_burn_in_ended, info = tc$label)

    # 5. Events include `interrupted`, `window_closed`, and `run_ended(status = "interrupted")`
    st_mid <- open_moire_store(out_dir)
    ev <- read_store_table(st_mid, "events")
    ev_last <- ev[ev$window == tc$expected_window, , drop = FALSE]
    expect_true("interrupted" %in% ev_last$type, info = tc$label)
    expect_true("window_closed" %in% ev_last$type, info = tc$label)
    expect_true("run_ended" %in% ev_last$type, info = tc$label)

    int_row <- ev_last[ev_last$type == "interrupted", , drop = FALSE]
    expect_identical(nrow(int_row), 1L, info = tc$label)
    expect_identical(as.integer(int_row$iteration[[1L]]), tc$interrupt_after, info = tc$label)
    int_payload <- jsonlite::fromJSON(int_row$payload[[1L]], simplifyVector = FALSE)
    expect_identical(as.character(int_payload$signal), "SIGINT", info = tc$label)
    expect_identical(as.integer(int_payload$completed_sweeps), tc$interrupt_after, info = tc$label)

    end_row <- ev_last[ev_last$type == "run_ended", , drop = FALSE]
    expect_identical(nrow(end_row), 1L, info = tc$label)
    end_payload <- jsonlite::fromJSON(end_row$payload[[1L]], simplifyVector = FALSE)
    expect_identical(as.character(end_payload$status), "interrupted", info = tc$label)
    expect_identical(isTRUE(end_payload$max_runtime_reached), FALSE, info = tc$label)
    expect_true(is.numeric(end_payload$seconds) && end_payload$seconds >= 0, info = tc$label)

    # print(store) reports interrupted status
    printed <- capture.output(print(st_mid))
    expect_true(any(grepl("interrupted", printed)), info = tc$label)

    # 6. resume_mcmc() completes to full samples_per_chain (10 thinned draws = 20 / 2)
    st_done <- resume_mcmc(out_dir)
    expect_s3_class(st_done, "moire_store")
    ckpt_done <- readRDS(file.path(run_dir, "checkpoint.rds"))
    expect_identical(as.integer(ckpt_done$burnin_done), 20L, info = tc$label)
    expect_identical(as.integer(ckpt_done$samples_done), 20L, info = tc$label)
    expect_identical(as.integer(ckpt_done$sweeps_done), 40L, info = tc$label)

    rs_samp <- read_store_table(st_done, "run_scalars", phase = "sampling")
    expect_identical(nrow(rs_samp), 10L, info = tc$label)
    expect_identical(as.integer(rs_samp$iteration), seq(21L, 39L, by = 2L), info = tc$label)

    # Summaries run cleanly on the completed resumed store
    coi_sum <- summarize_coi(st_done)
    expect_identical(nrow(coi_sum), length(sim$sample_ids), info = tc$label)
  }
})

test_that("0-sweep interrupt at Window 0, interrupting resume_mcmc(), and clone-families C1 canonicalization all flush and resume cleanly", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_clone_data(
    num_samples = 8L, num_loci = 3L, num_alleles = 4L,
    clone_families = TRUE, seed = 1301L
  )

  # 1. 0-sweep interrupt before the very first sweep (Window 0)
  out0 <- tempfile("moire-int-zero-")
  on.exit(unlink(out0, recursive = TRUE), add = TRUE)
  old_opt <- options(moire.interrupt_after = 0L)
  res0 <- tryCatch(
    capture_messages_and_condition(
      run_mcmc(
        sim,
        is_missing = sim$is_missing,
        burnin = 12,
        samples_per_chain = 12,
        thin = 2,
        window = 6,
        clone_sharing = TRUE,
        clone_families = TRUE,
        group_parents = 0L,
        pt_chains = 2,
        verbose = FALSE,
        seed = 1412L,
        output_dir = out0
      )
    ),
    finally = options(old_opt)
  )
  expect_s3_class(res0$condition, c("moire_interrupted", "error", "condition"))
  expect_false(any(grepl("did not complete|Re-run with seed", res0$messages)))

  run0 <- file.path(out0, "chain-01")
  m0 <- moire:::closed_windows(run0)
  expect_length(m0, 1L)
  expect_identical(as.integer(m0[[1L]]$window), 0L)
  expect_identical(as.integer(m0[[1L]]$first_iteration), 0L)
  expect_identical(as.integer(m0[[1L]]$last_iteration), 0L)
  expect_identical(as.integer(m0[[1L]]$recorded_rows), 0L)
  ckpt0 <- readRDS(file.path(run0, "checkpoint.rds"))
  expect_identical(as.integer(ckpt0$sweeps_done), 0L)
  expect_identical(as.integer(ckpt0$last_closed_window), 0L)

  # 2. Interrupt resume_mcmc() itself mid-burn-in (after 4 sweeps of the resumed driver)
  old_opt <- options(moire.interrupt_after = 4L)
  res_r1 <- tryCatch(
    capture_messages_and_condition(resume_mcmc(out0)),
    finally = options(old_opt)
  )
  expect_s3_class(res_r1$condition, c("moire_interrupted", "error", "condition"))
  expect_true(grepl("resume_mcmc\\(", conditionMessage(res_r1$condition)))
  # Redundant resume_mcmc() on.exit message is suppressed on moire_interrupted
  expect_false(any(grepl("did not complete", res_r1$messages)))

  ckpt1 <- readRDS(file.path(run0, "checkpoint.rds"))
  expect_identical(as.integer(ckpt1$sweeps_done), 4L)
  expect_identical(as.integer(ckpt1$burnin_done), 4L)
  expect_identical(as.integer(ckpt1$last_closed_window), 1L)

  # 3. Second resume completes to full 12 samples (6 thinned draws) and passes C1 checks
  st_final <- resume_mcmc(out0)
  expect_s3_class(st_final, "moire_store")
  ckpt_final <- readRDS(file.path(run0, "checkpoint.rds"))
  expect_identical(as.integer(ckpt_final$burnin_done), 12L)
  expect_identical(as.integer(ckpt_final$samples_done), 12L)

  rs_samp <- read_store_table(st_final, "run_scalars", phase = "sampling")
  expect_identical(nrow(rs_samp), 6L)
  expect_identical(as.integer(rs_samp$iteration), seq(13L, 23L, by = 2L))

  ev_all <- read_store_table(st_final, "events")
  expect_identical(sum(ev_all$type == "interrupted"), 2L)
  expect_identical(sum(ev_all$type == "run_resumed"), 2L)

  # 4. Multi-chain num_cores = 2 propagates moire_interrupted across mclapply()
  if (.Platform$OS.type == "unix") {
    out_mc <- tempfile("moire-int-mc-")
    on.exit(unlink(out_mc, recursive = TRUE), add = TRUE)
    old_opt <- options(moire.interrupt_after = 3L)
    res_mc <- tryCatch(
      capture_messages_and_condition(
        run_mcmc(
          sim,
          is_missing = sim$is_missing,
          burnin = 10,
          samples_per_chain = 10,
          thin = 2,
          window = 6,
          num_chains = 2,
          num_cores = 2,
          verbose = FALSE,
          seed = 1413L,
          output_dir = out_mc
        )
      ),
      finally = options(old_opt)
    )
    expect_s3_class(res_mc$condition, c("moire_interrupted", "error", "condition"))
    expect_false(any(grepl("did not complete|Re-run with seed", res_mc$messages)))
    st_mc <- resume_mcmc(out_mc, num_cores = 2)
    rs_mc <- read_store_table(st_mc, "run_scalars", phase = "sampling")
    expect_identical(sum(rs_mc$chain == 1L), 5L)
    expect_identical(sum(rs_mc$chain == 2L), 5L)
  }
})

test_that("in-memory run_mcmc() with interrupt_after aborts with 'did not complete' message and writes no files", {
  sim <- store_test_data(num_samples = 6L, num_loci = 3L, num_alleles = 4L, seed = 1421L)

  tmp_wd <- tempfile("moire-int-mem-wd-")
  dir.create(tmp_wd)
  on.exit(unlink(tmp_wd, recursive = TRUE), add = TRUE)
  old_wd <- setwd(tmp_wd)
  on.exit(setwd(old_wd), add = TRUE)

  old_opt <- options(moire.interrupt_after = 4L)
  res <- tryCatch(
    capture_messages_and_condition(
      run_mcmc(
        sim,
        is_missing = sim$is_missing,
        burnin = 20,
        samples_per_chain = 20,
        thin = 2,
        verbose = FALSE,
        seed = 1422L
      )
    ),
    finally = options(old_opt)
  )

  # Normal R interrupt condition (NOT moire_interrupted)
  expect_true(inherits(res$condition, "interrupt"))
  expect_false(inherits(res$condition, "moire_interrupted"))

  # Emits today's "did not complete" / "Re-run with seed = 1422" message
  expect_true(
    any(grepl("did not complete", res$messages)),
    info = paste("messages:", paste(res$messages, collapse = " | "))
  )
  expect_true(
    any(grepl("Re-run with seed = 1422", res$messages)),
    info = paste("messages:", paste(res$messages, collapse = " | "))
  )

  # Writes no files
  expect_identical(list.files(tmp_wd, all.files = TRUE, no.. = TRUE), character(0))

  # Direct driver args$interrupt_after works identically without setting options()
  resolved <- resolve_mcmc_args(
    sim,
    is_missing = sim$is_missing,
    burnin = 12,
    samples_per_chain = 12,
    thin = 2,
    verbose = FALSE,
    seed = 1423L
  )
  cargs <- chain_args(resolved, 1L)
  cargs$interrupt_after <- 5L
  drv <- mcmc_driver_new(cargs, window = 10L, sink = "window")$driver
  st <- mcmc_driver_step(drv)
  expect_identical(st$status, "interrupted")
  expect_true(st$done)
  expect_identical(st$sweeps, 5L)
  expect_identical(st$first_iteration, 1L)
  expect_identical(st$last_iteration, 5L)
  ckpt <- mcmc_driver_checkpoint(drv)
  expect_identical(ckpt$sweeps_done, 5L)
  # Restoring verifies C1 post-canonicalize exact double check_llik / check_prior
  cargs_clean <- chain_args(resolved, 1L)
  restored <- mcmc_driver_restore(cargs_clean, ckpt, window = 10L, sink = "window")$driver
  st_next <- mcmc_driver_step(restored)
  expect_identical(st_next$first_iteration, 6L)
  expect_identical(st_next$last_iteration, 10L)
})

test_that("real SIGINT sent to a callr background process flushes partial Window cleanly and resumes", {
  skip_on_cran()
  skip_on_os("windows")
  skip_if_not_installed("callr")
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  pkg_root <- normalizePath(testthat::test_path("../.."), mustWork = TRUE)
  if (file.exists(file.path(pkg_root, "DESCRIPTION"))) {
    skip_if_not_installed("pkgload")
  }
  lib_paths <- .libPaths()
  sim <- store_clone_data(
    num_samples = 16L, num_loci = 6L, num_alleles = 5L,
    clone_families = TRUE, seed = 1431L
  )

  out_dir <- tempfile("moire-sigint-real-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

  # Window 0 closes burn-in quickly (20 sweeps), then Window 1 runs 200 sampling
  # sweeps continuously in C++ with no R-side commit boundary in between so
  # SIGINT reliably lands inside C++ even under -O2 builds.
  run_args <- list(
    data = sim,
    is_missing = sim$is_missing,
    burnin = 20,
    samples_per_chain = 200,
    thin = 4,
    window = 200,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 0L,
    pt_chains = 3,
    verbose = FALSE,
    seed = 1432L,
    output_dir = out_dir
  )

  proc <- callr::r_bg(
    function(pkg_root, lib_paths, run_args) {
      .libPaths(lib_paths)
      if (file.exists(file.path(pkg_root, "DESCRIPTION"))) {
        getExportedValue("pkgload", "load_all")(pkg_root, compile = FALSE, quiet = TRUE)
      } else {
        library(moire)
      }
      msgs <- character(0)
      cond <- NULL
      withCallingHandlers(
        tryCatch(
          do.call(run_mcmc, run_args),
          moire_interrupted = function(e) {
            cond <<- list(
              class = class(e),
              message = conditionMessage(e),
              completed_sweeps = e$completed_sweeps,
              window = e$window
            )
            NULL
          }
        ),
        message = function(m) {
          msgs <<- c(msgs, conditionMessage(m))
          invokeRestart("muffleMessage")
        }
      )
      list(condition = cond, messages = msgs)
    },
    args = list(pkg_root = pkg_root, lib_paths = lib_paths, run_args = run_args)
  )
  on.exit(if (proc$is_alive()) proc$kill(), add = TRUE)

  run_dir <- file.path(out_dir, "chain-01")
  first_marker <- file.path(run_dir, "_closed", "window-000000")
  ckpt_path <- file.path(run_dir, "checkpoint.rds")

  deadline <- Sys.time() + 30
  while (!(file.exists(first_marker) && file.exists(ckpt_path))) {
    if (!proc$is_alive() || Sys.time() > deadline) {
      break
    }
    Sys.sleep(0.02)
  }
  expect_true(file.exists(first_marker), info = "first Window marker appeared before SIGINT")
  expect_true(proc$is_alive(), info = "background process still running when sending SIGINT")

  # Give the process a brief moment to enter Window 1's C++ step, then send SIGINT.
  Sys.sleep(0.15)
  tools::pskill(proc$get_pid(), tools::SIGINT)
  proc$wait(15000)

  expect_false(proc$is_alive())
  expect_identical(proc$get_exit_status(), 0L)

  child_res <- proc$get_result()
  expect_false(is.null(child_res$condition))
  expect_true("moire_interrupted" %in% child_res$condition$class)
  expect_true(grepl("resume_mcmc\\(", child_res$condition$message))
  expect_false(any(grepl("did not complete|Re-run with seed", child_res$messages)))

  # Inspect the interrupted store on disk
  st_int <- open_moire_store(out_dir)
  ev_int <- read_store_table(st_int, "events")
  expect_true("interrupted" %in% ev_int$type)
  end_rows <- ev_int[ev_int$type == "run_ended", , drop = FALSE]
  expect_identical(nrow(end_rows), 1L)
  end_p <- jsonlite::fromJSON(end_rows$payload[[1L]], simplifyVector = FALSE)
  expect_identical(as.character(end_p$status), "interrupted")

  ckpt_int <- readRDS(ckpt_path)
  expect_true(as.integer(ckpt_int$sweeps_done) >= 20L)
  expect_true(as.integer(ckpt_int$sweeps_done) < 220L)
  expect_identical(
    as.integer(ckpt_int$sweeps_done),
    as.integer(child_res$condition$completed_sweeps)
  )

  # Resume the interrupted store to full completion
  st_done <- resume_mcmc(out_dir)
  expect_s3_class(st_done, "moire_store")
  ckpt_done <- readRDS(ckpt_path)
  expect_identical(as.integer(ckpt_done$burnin_done), 20L)
  expect_identical(as.integer(ckpt_done$samples_done), 200L)
  expect_identical(as.integer(ckpt_done$sweeps_done), 220L)

  rs_samp <- read_store_table(st_done, "run_scalars", phase = "sampling")
  expect_identical(nrow(rs_samp), 50L) # 200 / 4
  expect_identical(as.integer(rs_samp$iteration), seq(21L, 217L, by = 4L))
})
