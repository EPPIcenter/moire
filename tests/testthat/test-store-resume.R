# Exact resume, crash-kill recovery, and extension tests for `resume_mcmc()`.

# Strip wall-clock fields (`wall_time` column and `seconds` inside JSON
# payloads) and optional resume/intermediate-end rows from an `events` table
# so a resumed or extended run's events can be compared identically to a
# reference uninterrupted run.
normalize_events_for_parity <- function(ev, drop_resumed = FALSE,
                                        drop_intermediate_run_ended = FALSE) {
  if (nrow(ev) == 0L) {
    return(ev)
  }
  ev <- as.data.frame(ev, stringsAsFactors = FALSE)
  if (isTRUE(drop_resumed)) {
    ev <- ev[ev$type != "run_resumed", , drop = FALSE]
  }
  if (isTRUE(drop_intermediate_run_ended)) {
    if ("chain" %in% names(ev)) {
      keep <- rep(TRUE, nrow(ev))
      for (ch in unique(ev$chain)) {
        hits <- which(ev$chain == ch & ev$type == "run_ended")
        if (length(hits) > 1L) {
          keep[hits[-length(hits)]] <- FALSE
        }
      }
      ev <- ev[keep, , drop = FALSE]
    } else {
      hits <- which(ev$type == "run_ended")
      if (length(hits) > 1L) {
        ev <- ev[-hits[-length(hits)], , drop = FALSE]
      }
    }
  }
  ev$wall_time <- NULL
  ev$payload <- vapply(seq_len(nrow(ev)), function(i) {
    ty <- ev$type[[i]]
    if (ty %in% c("window_closed", "run_ended")) {
      p <- jsonlite::fromJSON(ev$payload[[i]], simplifyVector = FALSE)
      p$seconds <- NULL
      return(moire:::encode_event_payload(p))
    }
    if (isTRUE(drop_intermediate_run_ended) && identical(ty, "run_started")) {
      p <- jsonlite::fromJSON(ev$payload[[i]], simplifyVector = FALSE)
      p$samples <- NULL
      return(moire:::encode_event_payload(p))
    }
    ev$payload[[i]]
  }, character(1))
  rownames(ev) <- NULL
  ev
}

# Compare every fit_view field, every Parquet table, checkpoint.rds, and
# checkpoint-burn-in.rds between a resumed/extended store and an uninterrupted
# reference store.
expect_exact_store_parity <- function(resumed_dir, ref_dir,
                                      record_latent = FALSE,
                                      extended = FALSE,
                                      info = "") {
  st_res <- open_moire_store(resumed_dir)
  st_ref <- open_moire_store(ref_dir)

  model_ref <- moire:::fit_model(st_ref)
  expect_identical(moire:::fit_model(st_res), model_ref, info = paste(info, "model"))

  # 1. fit_view() of every posterior draw field
  omitted <- c(
    "llik_burnin", "llik_sample", "prior_burnin", "prior_sample",
    "posterior_burnin", "posterior_sample", "data_llik",
    "swap_store", "acceptance_rates",
    "sampling_variances",
    "max_runtime_reached", "total_runtime",
    if (!isTRUE(record_latent)) "latent_genotypes"
  )
  fields <- setdiff(moire:::model_chain_fields(model_ref), omitted)
  v_res <- moire:::fit_view(st_res, fields)
  v_ref <- moire:::fit_view(st_ref, fields)
  expect_identical(v_res$chains, v_ref$chains, info = paste(info, "fit_view chains"))

  # 2. Every Parquet table (structure, traces, blocks)
  schema <- moire:::store_schema(model_ref, st_ref$analysis$sampler_args)
  non_event_tables <- setdiff(names(schema), "events")
  for (tbl in non_event_tables) {
    df_res <- read_store_table(st_res, tbl)
    df_ref <- read_store_table(st_ref, tbl)
    expect_identical(df_res, df_ref, info = paste(info, "table:", tbl))
  }

  # 3. Events table less wall-clock fields and run_resumed (plus intermediate run_ended on extension)
  ev_res <- normalize_events_for_parity(
    read_store_table(st_res, "events"),
    drop_resumed = TRUE,
    drop_intermediate_run_ended = extended
  )
  ev_ref <- normalize_events_for_parity(
    read_store_table(st_ref, "events"),
    drop_resumed = FALSE,
    drop_intermediate_run_ended = extended
  )
  expect_identical(ev_res, ev_ref, info = paste(info, "events"))

  # 4. checkpoint.rds and checkpoint-burn-in.rds (less run_id which encodes timestamp + PID)
  for (cn in names(st_ref$run_dirs)) {
    ck_res <- readRDS(file.path(resumed_dir, cn, "checkpoint.rds"))
    ck_ref <- readRDS(file.path(ref_dir, cn, "checkpoint.rds"))
    ck_res$run_id <- NULL
    ck_ref$run_id <- NULL
    expect_identical(ck_res, ck_ref, info = paste(info, cn, "checkpoint.rds"))

    bi_res_p <- file.path(resumed_dir, cn, "checkpoint-burn-in.rds")
    bi_ref_p <- file.path(ref_dir, cn, "checkpoint-burn-in.rds")
    expect_identical(file.exists(bi_res_p), file.exists(bi_ref_p),
                     info = paste(info, cn, "checkpoint-burn-in.rds existence"))
    if (file.exists(bi_ref_p)) {
      bi_res <- readRDS(bi_res_p)
      bi_ref <- readRDS(bi_ref_p)
      bi_res$run_id <- NULL
      bi_ref$run_id <- NULL
      if (isTRUE(extended)) {
        # checkpoint-burn-in.rds is an immutable burn-in snapshot so its
        # samples_target keeps the original run's target.
        bi_res$samples_target <- NULL
        bi_ref$samples_target <- NULL
      }
      expect_identical(bi_res, bi_ref, info = paste(info, cn, "checkpoint-burn-in.rds"))
    }
  }

  # 5. plot_chain_swaps() parity when PT is active
  if (length(st_ref$analysis$sampler_args$pt_chains) > 1L) {
    p_res <- plot_chain_swaps(st_res)
    p_ref <- plot_chain_swaps(st_ref)
    expect_identical(length(p_res), length(p_ref), info = paste(info, "plot_chain_swaps len"))
    for (i in seq_along(p_ref)) {
      expect_identical(p_res[[i]]$data, p_ref[[i]]$data,
                       info = paste(info, "plot_chain_swaps chain", i))
    }
  }
}

# Launch run_mcmc() inside a fresh callr child process that self-kills via
# SIGKILL at `(kill_stage, kill_chain, kill_window)` through `moire.store_hook`.
run_and_sigkill_in_callr <- function(pkg_root, run_args, kill_stage,
                                     kill_window, kill_chain = 1L) {
  lib_paths <- .libPaths()
  err <- tryCatch(
    callr::r(
      function(pkg_root, lib_paths, run_args, kill_stage, kill_window, kill_chain) {
        .libPaths(lib_paths)
        if (file.exists(file.path(pkg_root, "DESCRIPTION"))) {
          getExportedValue("pkgload", "load_all")(pkg_root, compile = FALSE, quiet = TRUE)
        } else {
          library(moire)
        }
        options(moire.store_hook = function(stage, chain, window) {
          if (identical(stage, kill_stage) &&
              identical(as.integer(chain), as.integer(kill_chain)) &&
              identical(as.integer(window), as.integer(kill_window))) {
            tools::pskill(Sys.getpid(), tools::SIGKILL)
          }
        })
        do.call(run_mcmc, run_args)
      },
      args = list(
        pkg_root = pkg_root,
        lib_paths = lib_paths,
        run_args = run_args,
        kill_stage = kill_stage,
        kill_window = kill_window,
        kill_chain = kill_chain
      )
    ),
    error = function(e) e
  )
  expect_true(inherits(err, "error"),
              info = sprintf("expected SIGKILL error at %s window %d chain %d",
                             kill_stage, kill_window, kill_chain))
  invisible(err)
}

resume_in_callr <- function(pkg_root, path, ...) {
  resume_args <- c(list(path = path), list(...))
  lib_paths <- .libPaths()
  callr::r(
    function(pkg_root, lib_paths, resume_args) {
      .libPaths(lib_paths)
      if (file.exists(file.path(pkg_root, "DESCRIPTION"))) {
        getExportedValue("pkgload", "load_all")(pkg_root, compile = FALSE, quiet = TRUE)
      } else {
        library(moire)
      }
      do.call(resume_mcmc, resume_args)
      TRUE
    },
    args = list(pkg_root = pkg_root, lib_paths = lib_paths, resume_args = resume_args)
  )
}

test_that("SIGKILL at mid-burn-in, burn-in boundary, mid-sampling, and every commit stage resumes identically to uninterrupted reference", {
  skip_on_cran()
  skip_on_os("windows")
  skip_if_not_installed("callr")
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  pkg_root <- normalizePath(testthat::test_path("../.."), mustWork = TRUE)
  if (file.exists(file.path(pkg_root, "DESCRIPTION"))) {
    skip_if_not_installed("pkgload")
  }
  sim <- store_clone_data(num_samples = 8L, num_loci = 3L, num_alleles = 4L,
                          clone_families = TRUE, seed = 1301L)

  # window = 60 does NOT divide burnin = 200:
  #   Burn-in Windows: 0 (1..60), 1 (61..120), 2 (121..180), 3 (181..200, partial!)
  #   Sampling Windows: 4 (201..260), 5 (261..320), 6 (321..380), 7 (381..400, partial!)
  #   clone_formation_fraction = 0.25 -> clone formation ends at sweep 50 (Window 0).
  base_args <- list(
    data = sim,
    is_missing = sim$is_missing,
    burnin = 200,
    samples_per_chain = 200,
    thin = 5,
    window = 60,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 0L,
    clone_formation_fraction = 0.25,
    pt_chains = 3,
    verbose = FALSE,
    seed = 1302L
  )

  ref_dir <- tempfile("moire-resume-ref-")
  on.exit(unlink(ref_dir, recursive = TRUE), add = TRUE)
  do.call(run_mcmc, c(base_args, list(output_dir = ref_dir)))

  cases <- list(
    list(label = "mid-burn-in", stage = "checkpoint_written", window = 1L, expected_ckpt_win = 1L),
    list(label = "burn-in boundary", stage = "checkpoint_written", window = 3L, expected_ckpt_win = 3L),
    list(label = "mid-sampling tables_written", stage = "tables_written", window = 5L, expected_ckpt_win = 4L),
    list(label = "mid-sampling marker_written", stage = "marker_written", window = 5L, expected_ckpt_win = 4L),
    list(label = "mid-sampling checkpoint_written", stage = "checkpoint_written", window = 5L, expected_ckpt_win = 5L)
  )

  for (tc in cases) {
    kill_dir <- tempfile(paste0("moire-kill-", gsub("[^a-z0-9]", "-", tc$label), "-"))
    on.exit(unlink(kill_dir, recursive = TRUE), add = TRUE)

    run_and_sigkill_in_callr(
      pkg_root = pkg_root,
      run_args = c(base_args, list(output_dir = kill_dir)),
      kill_stage = tc$stage,
      kill_window = tc$window,
      kill_chain = 1L
    )

    run_dir <- file.path(kill_dir, "chain-01")
    ckpt_mid <- readRDS(file.path(run_dir, "checkpoint.rds"))
    expect_identical(
      as.integer(ckpt_mid$last_closed_window),
      tc$expected_ckpt_win,
      info = paste(tc$label, "checkpoint last_closed_window before resume")
    )

    # Confirm exact on-disk state left by SIGKILL at each commit stage
    if (identical(tc$stage, "tables_written")) {
      expect_true(file.exists(file.path(run_dir, "run_scalars", sprintf("window-%06d.parquet", tc$window))))
      expect_false(file.exists(file.path(run_dir, "_closed", sprintf("window-%06d", tc$window))))
    } else if (identical(tc$stage, "marker_written")) {
      expect_true(file.exists(file.path(run_dir, "run_scalars", sprintf("window-%06d.parquet", tc$window))))
      expect_true(file.exists(file.path(run_dir, "_closed", sprintf("window-%06d", tc$window))))
    }

    expect_true(resume_in_callr(pkg_root, kill_dir))

    # Verify run_resumed event payload
    ev <- read_store_table(open_moire_store(kill_dir), "events")
    resumed_rows <- ev[ev$type == "run_resumed", , drop = FALSE]
    expect_identical(nrow(resumed_rows), 1L, info = paste(tc$label, "run_resumed count"))
    payload <- jsonlite::fromJSON(resumed_rows$payload[[1L]], simplifyVector = FALSE)
    expect_identical(as.integer(payload$from_window), tc$expected_ckpt_win,
                     info = paste(tc$label, "from_window"))
    expect_identical(as.integer(payload$from_iteration), as.integer(ckpt_mid$sweeps_done),
                     info = paste(tc$label, "from_iteration"))
    expect_identical(as.integer(payload$target_samples), 200L,
                     info = paste(tc$label, "target_samples"))
    expect_identical(as.integer(payload$resumes), 1L,
                     info = paste(tc$label, "resumes"))

    expect_exact_store_parity(kill_dir, ref_dir, info = tc$label)
  }
})

test_that("known-sites clone-families with parent law resumes identically from SIGKILL during and after clone formation", {
  skip_on_cran()
  skip_on_os("windows")
  skip_if_not_installed("callr")
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  pkg_root <- normalizePath(testthat::test_path("../.."), mustWork = TRUE)
  if (file.exists(file.path(pkg_root, "DESCRIPTION"))) {
    skip_if_not_installed("pkgload")
  }
  sim <- store_clone_data(num_samples = 10L, num_loci = 4L, num_alleles = 4L,
                          clone_families = TRUE, seed = 301L)
  sites <- rep(c("North", "South"), each = 5L)
  coords <- cbind(c(0, 10), c(0, 5))
  rownames(coords) <- c("North", "South")

  # burnin = 30, clone_formation_fraction = 0.5 -> clone formation ends at sweep 15 (Window 1).
  # Window 0 = iter 1..10 (during clone formation), Window 3 = iter 31..40 (after clone formation).
  ks_args <- list(
    data = sim,
    is_missing = sim$is_missing,
    population_labels = sites,
    site_field = TRUE,
    site_coordinates = coords,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 2L,
    free_origin = TRUE,
    descent_share = TRUE,
    parent_sides = TRUE,
    outcross = TRUE,
    clone_formation_fraction = 0.5,
    burnin = 30,
    samples_per_chain = 20,
    thin = 2,
    window = 10,
    verbose = FALSE,
    seed = 1311L
  )

  ref_dir <- tempfile("moire-ks-ref-")
  on.exit(unlink(ref_dir, recursive = TRUE), add = TRUE)
  do.call(run_mcmc, c(ks_args, list(output_dir = ref_dir)))

  for (tc in list(
    list(label = "during clone formation", window = 0L),
    list(label = "after clone formation", window = 3L)
  )) {
    kill_dir <- tempfile("moire-ks-kill-")
    on.exit(unlink(kill_dir, recursive = TRUE), add = TRUE)
    run_and_sigkill_in_callr(
      pkg_root = pkg_root,
      run_args = c(ks_args, list(output_dir = kill_dir)),
      kill_stage = "checkpoint_written",
      kill_window = tc$window,
      kill_chain = 1L
    )
    expect_true(resume_in_callr(pkg_root, kill_dir))
    expect_exact_store_parity(kill_dir, ref_dir, info = tc$label)
  }
})

test_that("extending samples_per_chain = 100 to 200 matches the 200 run, re-resuming is a no-op, and shortening is refused", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_test_data(num_samples = 8L, num_loci = 3L, num_alleles = 4L, seed = 1320L)
  ext_dir <- tempfile("moire-ext-100-200-")
  ref_dir <- tempfile("moire-ref-200-")
  on.exit(unlink(c(ext_dir, ref_dir), recursive = TRUE), add = TRUE)

  common_args <- list(
    data = sim,
    is_missing = sim$is_missing,
    burnin = 40,
    thin = 5,
    window = 50, # divides 100
    pt_chains = 3,
    verbose = FALSE,
    seed = 1321L
  )

  do.call(run_mcmc, c(common_args, list(samples_per_chain = 100, output_dir = ext_dir)))
  do.call(run_mcmc, c(common_args, list(samples_per_chain = 200, output_dir = ref_dir)))

  st_ext <- resume_mcmc(ext_dir, samples_per_chain = 200)
  expect_s3_class(st_ext, "moire_store")

  # Updated metadata in analysis.rds, analysis.json, and manifest.json
  expect_identical(as.integer(st_ext$analysis$sampler_args$samples_per_chain), 200L)
  expect_identical(as.integer(st_ext$analysis$call_args$samples_per_chain), 200L)
  a_json <- jsonlite::fromJSON(file.path(ext_dir, "analysis.json"), simplifyVector = FALSE)
  expect_identical(as.integer(a_json$sampler_args$samples_per_chain), 200L)
  m_json <- jsonlite::fromJSON(file.path(ext_dir, "chain-01", "manifest.json"), simplifyVector = FALSE)
  expect_identical(as.integer(m_json$samples), 200L)

  expect_exact_store_parity(ext_dir, ref_dir, extended = TRUE, info = "extend 100->200")

  # Resuming the extended store again changes nothing (mtimes unchanged)
  files_before <- sort(list.files(ext_dir, all.files = TRUE, recursive = TRUE, full.names = TRUE))
  files_before <- files_before[!dir.exists(files_before)]
  mtimes_before <- file.info(files_before)$mtime
  Sys.sleep(1.1)
  st_noop <- resume_mcmc(ext_dir)
  expect_s3_class(st_noop, "moire_store")
  files_after <- sort(list.files(ext_dir, all.files = TRUE, recursive = TRUE, full.names = TRUE))
  files_after <- files_after[!dir.exists(files_after)]
  expect_identical(files_after, files_before)
  expect_identical(file.info(files_after)$mtime, mtimes_before)

  # Shortening to 150 is refused without modifying any file
  hashes_before <- unname(tools::md5sum(files_before))
  expect_error(resume_mcmc(ext_dir, samples_per_chain = 150), "samples_per_chain|shorten|smaller")
  expect_identical(unname(tools::md5sum(files_before)), hashes_before)
})

test_that("two-chain Analysis resumes only killed chain 2 and leaves finished chain 1 untouched (mtimes unchanged)", {
  skip_on_cran()
  skip_on_os("windows")
  skip_if_not_installed("callr")
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  pkg_root <- normalizePath(testthat::test_path("../.."), mustWork = TRUE)
  if (file.exists(file.path(pkg_root, "DESCRIPTION"))) {
    skip_if_not_installed("pkgload")
  }
  sim <- store_test_data(num_samples = 6L, num_loci = 3L, num_alleles = 4L, seed = 1330L)
  mc_args <- list(
    data = sim,
    is_missing = sim$is_missing,
    burnin = 16,
    samples_per_chain = 24,
    thin = 2,
    window = 8,
    num_chains = 2,
    num_cores = 2,
    pt_chains = 2,
    verbose = FALSE,
    seed = 1331L
  )

  ref_dir <- tempfile("moire-mc2-ref-")
  kill_dir <- tempfile("moire-mc2-kill-")
  on.exit(unlink(c(ref_dir, kill_dir), recursive = TRUE), add = TRUE)

  do.call(run_mcmc, c(mc_args, list(output_dir = ref_dir)))

  # Chain 2 kills itself at Window 2 (marker_written); chain 1 runs to completion.
  run_and_sigkill_in_callr(
    pkg_root = pkg_root,
    run_args = c(mc_args, list(output_dir = kill_dir)),
    kill_stage = "marker_written",
    kill_window = 2L,
    kill_chain = 2L
  )

  # Confirm chain 1 finished while chain 2 stopped at checkpoint Window 1
  ck1 <- readRDS(file.path(kill_dir, "chain-01", "checkpoint.rds"))
  ck2 <- readRDS(file.path(kill_dir, "chain-02", "checkpoint.rds"))
  expect_identical(as.integer(ck1$samples_done), 24L)
  expect_identical(as.integer(ck2$last_closed_window), 1L)

  # Snapshot chain-01 files and mtimes before resuming (pass chain-02 Run path to test parent resolution)
  c1_files <- sort(list.files(file.path(kill_dir, "chain-01"),
                              all.files = TRUE, recursive = TRUE, full.names = TRUE))
  c1_files <- c1_files[!dir.exists(c1_files)]
  c1_mtimes_before <- file.info(c1_files)$mtime

  Sys.sleep(1.1)
  st_res <- resume_mcmc(file.path(kill_dir, "chain-02"))
  expect_s3_class(st_res, "moire_store")
  expect_identical(st_res$kind, "analysis")

  # Every file in chain-01 is completely untouched (identical list and mtimes)
  c1_files_after <- sort(list.files(file.path(kill_dir, "chain-01"),
                                    all.files = TRUE, recursive = TRUE, full.names = TRUE))
  c1_files_after <- c1_files_after[!dir.exists(c1_files_after)]
  expect_identical(c1_files_after, c1_files)
  expect_identical(file.info(c1_files_after)$mtime, c1_mtimes_before)

  # Only chain 2 carries a run_resumed event
  ev <- read_store_table(st_res, "events")
  ev_resumed <- ev[ev$type == "run_resumed", , drop = FALSE]
  expect_identical(as.integer(ev_resumed$chain), 2L)

  expect_exact_store_parity(kill_dir, ref_dir, info = "two-chain partial kill")
})

test_that("read-count data resumes with count_observation = TRUE and FALSE, max_runtime resumes, and worker errors propagate", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  # Build synthetic read-count data via load_long_form_data()
  sim <- store_test_data(num_samples = 6L, num_loci = 3L, num_alleles = 4L, seed = 1340L)
  long_df <- as_long_form_data(sim)
  set.seed(1341L)
  long_df$reads <- sample(50:500, nrow(long_df), replace = TRUE)
  rc_data <- load_long_form_data(long_df, warn_uninformative = FALSE)

  # 1. count_observation = FALSE on read-count data (M3: input_sha256 parity)
  d_bin_ext <- tempfile("moire-rc-bin-ext-")
  d_bin_ref <- tempfile("moire-rc-bin-ref-")
  on.exit(unlink(c(d_bin_ext, d_bin_ref), recursive = TRUE), add = TRUE)
  run_mcmc(rc_data, count_observation = FALSE, burnin = 8, samples_per_chain = 8,
           thin = 2, window = 8, output_dir = d_bin_ext, verbose = FALSE, seed = 1342L)
  run_mcmc(rc_data, count_observation = FALSE, burnin = 8, samples_per_chain = 16,
           thin = 2, window = 8, output_dir = d_bin_ref, verbose = FALSE, seed = 1342L)
  resume_mcmc(d_bin_ext, samples_per_chain = 16)
  expect_exact_store_parity(d_bin_ext, d_bin_ref, extended = TRUE,
                            info = "count_observation = FALSE on read-count data")

  # 2. count_observation = TRUE on read-count data
  d_cnt_ext <- tempfile("moire-rc-cnt-ext-")
  d_cnt_ref <- tempfile("moire-rc-cnt-ref-")
  on.exit(unlink(c(d_cnt_ext, d_cnt_ref), recursive = TRUE), add = TRUE)
  run_mcmc(rc_data, count_observation = TRUE, burnin = 8, samples_per_chain = 8,
           thin = 2, window = 8, output_dir = d_cnt_ext, verbose = FALSE, seed = 1343L)
  run_mcmc(rc_data, count_observation = TRUE, burnin = 8, samples_per_chain = 16,
           thin = 2, window = 8, output_dir = d_cnt_ref, verbose = FALSE, seed = 1343L)
  resume_mcmc(d_cnt_ext, samples_per_chain = 16)
  expect_exact_store_parity(d_cnt_ext, d_cnt_ref, extended = TRUE,
                            info = "count_observation = TRUE on read-count data")

  # 3. max_runtime = 0 resumed with max_runtime = Inf, then extended (resumes count 1 -> 2)
  d_rt <- tempfile("moire-rt-resume-")
  on.exit(unlink(d_rt, recursive = TRUE), add = TRUE)
  run_mcmc(sim, is_missing = sim$is_missing, burnin = 8, samples_per_chain = 8,
           thin = 2, window = 8, max_runtime = 0, output_dir = d_rt,
           verbose = FALSE, seed = 1344L)
  out_verbose <- capture.output(
    st_rt <- resume_mcmc(d_rt, max_runtime = Inf, verbose = TRUE, use_message = FALSE)
  )
  expect_true(length(out_verbose) >= 2L)
  expect_true(all(grepl("^Chain 1 \\| window [1-9]", out_verbose)))
  expect_identical(as.integer(readRDS(file.path(d_rt, "chain-01", "checkpoint.rds"))$samples_done), 8L)

  msgs <- character(0)
  withCallingHandlers(
    st_rt2 <- resume_mcmc(d_rt, samples_per_chain = 16, max_runtime = Inf,
                          verbose = TRUE, use_message = TRUE),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_true(length(msgs) >= 1L)
  expect_true(all(grepl("Chain 1 \\| window ", msgs)))

  ev_rt <- read_store_table(st_rt2, "events")
  res_ev <- ev_rt[ev_rt$type == "run_resumed", , drop = FALSE]
  expect_identical(nrow(res_ev), 2L)
  expect_identical(
    unname(vapply(res_ev$payload, function(p) as.integer(jsonlite::fromJSON(p)$resumes), integer(1))),
    c(1L, 2L)
  )

  # 4. Worker error propagation across mclapply() when num_cores = 2 (Unix)
  if (.Platform$OS.type == "unix") {
    d_err <- tempfile("moire-resume-mc-err-")
    on.exit(unlink(d_err, recursive = TRUE), add = TRUE)
    run_mcmc(sim, is_missing = sim$is_missing, burnin = 8, samples_per_chain = 8,
             thin = 2, window = 8, num_chains = 2, num_cores = 1,
             output_dir = d_err, verbose = FALSE, seed = 1345L)
    orig_step <- moire:::mcmc_driver_step
    testthat::local_mocked_bindings(
      mcmc_driver_step = function(driver) {
        stop("synthetic resume worker boom")
      },
      .package = "moire"
    )
    expect_error(
      suppressMessages(resume_mcmc(d_err, samples_per_chain = 16, num_cores = 2)),
      "synthetic resume worker boom"
    )
  }
})

test_that("check_store_worker_results reports actual chain_indices when resuming a subset of chains", {
  expect_error(
    moire:::check_store_worker_results(
      list(list(ok = TRUE), NULL),
      chain_indices = c(2L, 4L)
    ),
    "Chain 4 worker exited unexpectedly"
  )

  expect_error(
    moire:::check_store_worker_results(
      list(list(ok = TRUE), list(ok = FALSE, message = "disk full")),
      chain_indices = c(2L, 4L)
    ),
    "Chain 4 failed: disk full"
  )

  expect_error(
    moire:::run_store_chains(
      chain_indices = c(2L, 4L),
      worker_fn = function(i) {
        if (i == 4L) list(ok = FALSE, message = "subset failure") else list(ok = TRUE)
      },
      num_cores = 1L
    ),
    "Chain 4 failed: subset failure"
  )
})
