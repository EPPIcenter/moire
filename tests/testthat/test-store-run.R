# Live Parquet run store tests (`run_mcmc(output_dir = ...)`).

# Normalize list/numeric types for draw-for-draw identical() comparison between
# fit_view(live_store, fields) and run_mcmc(window = w, seed = s).
normalize_draw_value <- function(x) {
  if (is.list(x)) {
    attrs <- attributes(x)
    out <- lapply(x, normalize_draw_value)
    attributes(out) <- attrs
    return(out)
  }
  if (is.matrix(x)) {
    if (is.integer(x)) {
      return(x)
    }
    vals <- as.numeric(x)
    vals[is.nan(vals)] <- NA_real_
    dim(vals) <- dim(x)
    return(vals)
  }
  if (is.integer(x)) {
    return(x)
  }
  if (is.numeric(x)) {
    vals <- as.numeric(x)
    vals[is.nan(vals)] <- NA_real_
    return(vals)
  }
  x
}

# All posterior draw fields served by fit_view() for a given model
# (excluding unthinned *_sample/*_burnin traces, data_llik, unthinned swap_store,
# per-sample acceptance_rates, sampling_variances, label_schedule EMAs that
# evolve during sampling, swap_barriers per-Window vs cumulative, and runtime).
store_posterior_draw_fields <- function(model, record_latent = FALSE) {
  omitted <- c(
    "llik_burnin", "llik_sample", "prior_burnin", "prior_sample",
    "posterior_burnin", "posterior_sample", "data_llik",
    "swap_store", "swap_barriers", "acceptance_rates",
    "sampling_variances", "label_schedule",
    "max_runtime_reached", "total_runtime",
    if (!isTRUE(record_latent)) "latent_genotypes"
  )
  setdiff(moire:::model_chain_fields(model), omitted)
}

expect_live_draw_parity <- function(fit, store, record_latent = FALSE) {
  model <- moire:::fit_model(fit)
  expect_identical(moire:::fit_model(store), model)

  fields <- store_posterior_draw_fields(model, record_latent = record_latent)
  v_store <- moire:::fit_view(store, fields)
  v_fit <- moire:::fit_view(fit, fields)

  expect_identical(length(v_store$chains), length(v_fit$chains))
  for (i in seq_along(v_fit$chains)) {
    for (f in fields) {
      expect_identical(
        normalize_draw_value(v_store$chains[[i]][[f]]),
        normalize_draw_value(v_fit$chains[[i]][[f]]),
        info = sprintf("chain %d field %s", i, f)
      )
    }
  }
}

# Compare every sampling-phase Trace table and every structure table of a live
# store against export_parquet(fit, window = w), row for row (offsetting the
# live store's burn-in Window count when comparing the `window` column).
expect_live_export_table_parity <- function(live_store, export_store) {
  schema <- moire:::store_schema(
    moire:::fit_model(live_store),
    live_store$analysis$sampler_args
  )

  # Structure tables
  struct_tables <- names(schema)[vapply(schema, function(d) identical(d$kind, "structure"), logical(1))]
  for (tbl in struct_tables) {
    df_live <- read_store_table(live_store, tbl)
    df_exp <- read_store_table(export_store, tbl)
    expect_identical(
      normalize_parquet_frame(df_live),
      normalize_parquet_frame(df_exp),
      info = paste("structure table:", tbl)
    )
  }

  # Burn-in Window offset per chain (export starts sampling at Window 0)
  burnin_offset <- vapply(live_store$run_dirs, function(rd) {
    ms <- moire:::closed_windows(rd)
    sum(vapply(ms, function(m) identical(m$phase, "burn_in"), logical(1)))
  }, integer(1))

  # Sampling Trace tables (exclude `chains` which export_parquet does not store,
  # and export-only Blocks `acceptance`, `swaps`, and `events` which have wall_time)
  trace_tables <- names(schema)[vapply(schema, function(d) {
    identical(d$kind, "trace") && ("sampling" %in% d$phases)
  }, logical(1))]
  trace_tables <- setdiff(trace_tables, "chains")

  for (tbl in trace_tables) {
    df_live <- normalize_parquet_frame(read_store_table(live_store, tbl, phase = "sampling"))
    df_exp <- normalize_parquet_frame(read_store_table(export_store, tbl, phase = "sampling"))
    if (nrow(df_live) > 0L && "window" %in% names(df_live)) {
      if ("chain" %in% names(df_live)) {
        df_live$window <- df_live$window - as.numeric(burnin_offset[as.integer(df_live$chain)])
      } else {
        df_live$window <- df_live$window - as.numeric(burnin_offset[[1L]])
      }
    }
    expect_identical(df_live, df_exp, info = paste("sampling table:", tbl))
  }
}

test_that("output_dir option validation, default window, and recorded_sampler_args stripping", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_test_data(num_samples = 6L, num_loci = 3L, num_alleles = 4L)

  # Invalid output_dir values error before starting
  for (bad_dir in list(123, "", NA_character_, c("a", "b"))) {
    expect_error(
      run_mcmc(sim, burnin = 4, samples_per_chain = 4, output_dir = bad_dir, verbose = FALSE),
      "output_dir"
    )
  }

  # Non-empty output_dir refused without touching existing files
  non_empty <- tempfile("moire-live-nonempty-")
  dir.create(non_empty, recursive = TRUE)
  on.exit(unlink(non_empty, recursive = TRUE), add = TRUE)
  writeLines("keep", file.path(non_empty, "sentinel.txt"))
  expect_error(
    run_mcmc(sim, burnin = 4, samples_per_chain = 4, output_dir = non_empty, verbose = FALSE),
    "not empty|non-empty"
  )
  expect_identical(list.files(non_empty, all.files = TRUE, no.. = TRUE), "sentinel.txt")

  # Default window = ceiling(250 / thin) * thin when output_dir is given and window is NULL
  r_def1 <- moire:::resolve_mcmc_args(sim, output_dir = tempfile(), thin = 1)
  expect_identical(r_def1$args$window, 250L)
  r_def3 <- moire:::resolve_mcmc_args(sim, output_dir = tempfile(), thin = 3)
  expect_identical(r_def3$args$window, 252L)
  expect_false("output_dir" %in% names(moire:::recorded_sampler_args(r_def1$args)))
})

test_that("live run_mcmc(output_dir) matches in-memory run_mcmc(window) and export_parquet for K=1 pt_chains=3", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_test_data(num_samples = 6L, num_loci = 3L, num_alleles = 4L)
  live_dir <- tempfile("moire-live-k1-pt3-")
  exp_dir <- tempfile("moire-exp-k1-pt3-")
  on.exit(unlink(c(live_dir, exp_dir), recursive = TRUE), add = TRUE)

  fit <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    burnin = 20,
    samples_per_chain = 32,
    thin = 2,
    pt_chains = 3,
    window = 12,
    verbose = FALSE,
    seed = 101L
  )

  store <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    burnin = 20,
    samples_per_chain = 32,
    thin = 2,
    pt_chains = 3,
    window = 12,
    output_dir = live_dir,
    verbose = FALSE,
    seed = 101L
  )

  expect_s3_class(store, "moire_store")
  expect_true(isTRUE(store$analysis$resumable))
  expect_false("output_dir" %in% names(store$analysis$sampler_args))
  expect_false("output_dir" %in% names(store$analysis$call_args))

  expect_live_draw_parity(fit, store)
  expect_store_base_parity(fit, store)

  exp_store <- export_parquet(fit, exp_dir, window = 12)
  expect_live_export_table_parity(store, exp_store)

  # Live store also records non-empty chains, acceptance, swaps, and events
  chains_df <- read_store_table(store, "chains", phase = "sampling")
  expect_equal(nrow(chains_df), 16L * 3L)
  acc_df <- read_store_table(store, "acceptance")
  expect_true(nrow(acc_df) > 0L)
  sw_df <- read_store_table(store, "swaps")
  expect_true(nrow(sw_df) > 0L)

  # Moving a store leaves no stale path: open + summaries still work
  moved_dir <- tempfile("moire-live-moved-")
  on.exit(unlink(moved_dir, recursive = TRUE), add = TRUE)
  expect_true(file.rename(live_dir, moved_dir))
  moved_store <- open_moire_store(moved_dir)
  expect_equal(summarize_coi(moved_store), summarize_coi(fit), tolerance = 1e-12)
})

test_that("live run_mcmc(output_dir) matches in-memory and export_parquet for unlabelled K=3 with population_coi", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- pop_store_test_data(n_per_pop = 3L, n_loci = 3L, n_alleles = 4L,
                             n_pops = 3L, seed = 202L)
  live_dir <- tempfile("moire-live-k3-")
  exp_dir <- tempfile("moire-exp-k3-")
  on.exit(unlink(c(live_dir, exp_dir), recursive = TRUE), add = TRUE)

  fit <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    num_populations = 3L,
    population_coi = TRUE,
    hierarchical_drift = TRUE,
    sample_ancestral = TRUE,
    burnin = 20,
    samples_per_chain = 24,
    thin = 2,
    pt_chains = 1,
    window = 10,
    verbose = FALSE,
    seed = 203L
  )

  store <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    num_populations = 3L,
    population_coi = TRUE,
    hierarchical_drift = TRUE,
    sample_ancestral = TRUE,
    burnin = 20,
    samples_per_chain = 24,
    thin = 2,
    pt_chains = 1,
    window = 10,
    output_dir = live_dir,
    verbose = FALSE,
    seed = 203L
  )

  expect_live_draw_parity(fit, store)
  expect_store_population_parity(fit, store)

  exp_store <- export_parquet(fit, exp_dir, window = 10)
  expect_live_export_table_parity(store, exp_store)

  # When pt_chains == 1, burn_in_ended.temperatures must still encode as a JSON array [1].
  ev <- read_store_table(store, "events")
  bi_payload <- ev$payload[ev$type == "burn_in_ended"][[1L]]
  expect_match(bi_payload, '"temperatures":\\[1\\]')
  decoded <- jsonlite::fromJSON(bi_payload, simplifyVector = FALSE)
  expect_true(is.list(decoded$temperatures))
  expect_identical(length(decoded$temperatures), 1L)
})

test_that("live run_mcmc(output_dir) matches in-memory and export_parquet for clone families with parent law", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_clone_data(num_samples = 10L, num_loci = 4L, num_alleles = 4L,
                          clone_families = TRUE, seed = 301L)
  sites <- rep(c("North", "South"), each = 5L)
  live_dir <- tempfile("moire-live-fam-")
  exp_dir <- tempfile("moire-exp-fam-")
  on.exit(unlink(c(live_dir, exp_dir), recursive = TRUE), add = TRUE)

  fit <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    population_labels = sites,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 2L,
    free_origin = TRUE,
    descent_share = TRUE,
    parent_sides = TRUE,
    outcross = TRUE,
    clone_formation_fraction = 0.4,
    record_latent_genotypes = TRUE,
    burnin = 20,
    samples_per_chain = 24,
    thin = 2,
    window = 10,
    verbose = FALSE,
    seed = 302L
  )

  store <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    population_labels = sites,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 2L,
    free_origin = TRUE,
    descent_share = TRUE,
    parent_sides = TRUE,
    outcross = TRUE,
    clone_formation_fraction = 0.4,
    record_latent_genotypes = TRUE,
    burnin = 20,
    samples_per_chain = 24,
    thin = 2,
    window = 10,
    output_dir = live_dir,
    verbose = FALSE,
    seed = 302L
  )

  expect_live_draw_parity(fit, store, record_latent = TRUE)
  expect_store_base_parity(fit, store)
  expect_shared_clones_parity(fit, store)

  exp_store <- export_parquet(fit, exp_dir, window = 10)
  expect_live_export_table_parity(store, exp_store)

  # clone_formation_ended event recorded during burn-in
  ev <- read_store_table(store, "events")
  expect_true("clone_formation_ended" %in% ev$type)
  expect_founders_list_int32_interop(live_dir)
})

test_that("live run_mcmc(output_dir) matches in-memory and export_parquet for co-transmission and independent strains", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_test_data(num_samples = 6L, num_loci = 3L, num_alleles = 4L, seed = 401L)

  # Co-transmission
  d_ct <- tempfile("moire-live-ct-")
  e_ct <- tempfile("moire-exp-ct-")
  on.exit(unlink(c(d_ct, e_ct), recursive = TRUE), add = TRUE)
  fit_ct <- run_mcmc(
    sim, co_transmission = TRUE, burnin = 10, samples_per_chain = 16,
    thin = 2, window = 8, verbose = FALSE, seed = 402L
  )
  st_ct <- run_mcmc(
    sim, co_transmission = TRUE, burnin = 10, samples_per_chain = 16,
    thin = 2, window = 8, output_dir = d_ct, verbose = FALSE, seed = 402L
  )
  expect_live_draw_parity(fit_ct, st_ct)
  expect_live_export_table_parity(st_ct, export_parquet(fit_ct, e_ct, window = 8))

  # Independent strains (allow_relatedness = FALSE)
  d_ind <- tempfile("moire-live-ind-")
  e_ind <- tempfile("moire-exp-ind-")
  on.exit(unlink(c(d_ind, e_ind), recursive = TRUE), add = TRUE)
  fit_ind <- run_mcmc(
    sim, allow_relatedness = FALSE, burnin = 10, samples_per_chain = 16,
    thin = 2, window = 8, verbose = FALSE, seed = 403L
  )
  st_ind <- run_mcmc(
    sim, allow_relatedness = FALSE, burnin = 10, samples_per_chain = 16,
    thin = 2, window = 8, output_dir = d_ind, verbose = FALSE, seed = 403L
  )
  expect_live_draw_parity(fit_ind, st_ind)
  expect_live_export_table_parity(st_ind, export_parquet(fit_ind, e_ind, window = 8))
})

test_that("burn-in Windows hold light traces only, checkpoint-burn-in.rds is an independent copy, and verbose reports per Window", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_clone_data(num_samples = 10L, num_loci = 4L, num_alleles = 4L,
                          clone_families = TRUE, seed = 301L)
  live_dir <- tempfile("moire-live-burnin-")
  on.exit(unlink(live_dir, recursive = TRUE), add = TRUE)

  # Capture stdout progress (verbose = TRUE, use_message = FALSE)
  out_lines <- capture.output(
    store <- run_mcmc(
      sim,
      is_missing = sim$is_missing,
      clone_sharing = TRUE,
      clone_families = TRUE,
      group_parents = 2L,
      record_latent_genotypes = TRUE,
      burnin = 16,
      samples_per_chain = 16,
      thin = 2,
      pt_chains = 2,
      window = 8,
      output_dir = live_dir,
      verbose = TRUE,
      use_message = FALSE,
      seed = 502L
    )
  )

  run_dir <- store$run_dirs[[1L]]
  markers <- moire:::closed_windows(run_dir)
  expect_identical(length(markers), 4L)
  expect_identical(
    vapply(markers, `[[`, character(1), "phase"),
    c("burn_in", "burn_in", "sampling", "sampling")
  )

  # Progress emitted one line per Window
  expect_identical(length(out_lines), 4L)
  expect_true(all(grepl("^Chain 1 \\| window [0-3] \\| (burn_in|sampling) \\| iter [0-9]+\\.\\.[0-9]+ \\| log_post = ", out_lines)))

  # use_message = TRUE emits through message() instead of stdout
  msg_dir <- tempfile("moire-live-msg-")
  on.exit(unlink(msg_dir, recursive = TRUE), add = TRUE)
  msgs <- character(0)
  out_msg <- capture.output(
    withCallingHandlers(
      invisible(run_mcmc(
        sim, burnin = 8, samples_per_chain = 8, thin = 2, window = 8,
        output_dir = msg_dir, verbose = TRUE, use_message = TRUE, seed = 503L
      )),
      message = function(m) {
        msgs <<- c(msgs, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
  )
  expect_identical(out_msg, character(0))
  expect_identical(length(msgs), 2L)
  expect_true(all(grepl("Chain 1 \\| window [0-1] \\|", msgs)))

  # Burn-in light traces exist
  rs_bi <- read_store_table(store, "run_scalars", phase = "burn_in")
  expect_equal(nrow(rs_bi), 8L)
  expect_true(all(rs_bi$phase == "burn_in"))
  smp_bi <- read_store_table(store, "samples", phase = "burn_in")
  expect_equal(nrow(smp_bi), 8L * 10L)
  ch_bi <- read_store_table(store, "chains", phase = "burn_in")
  expect_equal(nrow(ch_bi), 8L * 2L)

  # Heavy tables have NO burn-in files and are omitted from burn-in markers
  heavy_tables <- c("allele_frequencies", "ancestral_frequencies",
                    "clone_founders", "latent_genotypes")
  burnin_markers <- markers[1:2]
  for (m in burnin_markers) {
    expect_false(any(heavy_tables %in% names(m$tables)))
    pq_name <- moire:::store_window_parquet_name(m$window)
    for (ht in heavy_tables) {
      expect_false(file.exists(file.path(run_dir, ht, pq_name)))
    }
  }
  expect_equal(nrow(read_store_table(store, "allele_frequencies", phase = "burn_in")), 0L)
  expect_equal(nrow(read_store_table(store, "clone_founders", phase = "burn_in")), 0L)
  expect_equal(nrow(read_store_table(store, "latent_genotypes", phase = "burn_in")), 0L)

  # Checkpoints: checkpoint.rds and independent copy checkpoint-burn-in.rds
  ckpt_path <- file.path(run_dir, "checkpoint.rds")
  bi_ckpt_path <- file.path(run_dir, "checkpoint-burn-in.rds")
  expect_true(file.exists(ckpt_path))
  expect_true(file.exists(bi_ckpt_path))
  expect_identical(unname(Sys.readlink(bi_ckpt_path)), "")

  ckpt_final <- readRDS(ckpt_path)
  ckpt_bi <- readRDS(bi_ckpt_path)
  expect_true(isTRUE(ckpt_bi$burn_in_ended))
  expect_identical(ckpt_bi$burnin_done, 16L)
  expect_identical(ckpt_bi$samples_done, 0L)
  expect_identical(ckpt_bi$last_closed_window, 1L)
  expect_identical(ckpt_final$burnin_done, 16L)
  expect_identical(ckpt_final$samples_done, 16L)
  expect_identical(ckpt_final$last_closed_window, 3L)

  # Independent file (not a hardlink): removing checkpoint.rds leaves checkpoint-burn-in.rds intact
  unlink(ckpt_path)
  expect_true(file.exists(bi_ckpt_path))
  expect_identical(readRDS(bi_ckpt_path)$last_closed_window, 1L)
})

test_that("num_chains = 2 with num_cores = 2 (Unix) equals num_cores = 1, and chain 2 init failure propagates", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")
  skip_on_os("windows")

  sim <- store_test_data(num_samples = 6L, num_loci = 3L, num_alleles = 4L, seed = 601L)
  dir_seq <- tempfile("moire-live-mc1-")
  dir_par <- tempfile("moire-live-mc2-")
  on.exit(unlink(c(dir_seq, dir_par), recursive = TRUE), add = TRUE)

  st_seq <- run_mcmc(
    sim, is_missing = sim$is_missing,
    burnin = 16, samples_per_chain = 24, thin = 2, window = 8,
    num_chains = 2, num_cores = 1, pt_chains = 2,
    output_dir = dir_seq, verbose = FALSE, seed = 602L
  )
  st_par <- run_mcmc(
    sim, is_missing = sim$is_missing,
    burnin = 16, samples_per_chain = 24, thin = 2, window = 8,
    num_chains = 2, num_cores = 2, pt_chains = 2,
    output_dir = dir_par, verbose = FALSE, seed = 602L
  )

  expect_identical(names(st_seq$run_dirs), c("chain-01", "chain-02"))
  expect_identical(names(st_par$run_dirs), c("chain-01", "chain-02"))

  schema <- moire:::store_schema(moire:::fit_model(st_seq), st_seq$analysis$sampler_args)
  non_event_tables <- setdiff(names(schema), "events")
  for (tbl in non_event_tables) {
    expect_identical(
      normalize_parquet_frame(read_store_table(st_par, tbl)),
      normalize_parquet_frame(read_store_table(st_seq, tbl)),
      info = paste("num_cores = 2 vs 1 table:", tbl)
    )
  }

  for (cn in c("chain-01", "chain-02")) {
    ck_seq <- readRDS(file.path(dir_seq, cn, "checkpoint.rds"))
    ck_par <- readRDS(file.path(dir_par, cn, "checkpoint.rds"))
    ck_seq$run_id <- NULL
    ck_par$run_id <- NULL
    expect_identical(ck_par, ck_seq, info = paste("checkpoint:", cn))
  }

  # Initialization failure in chain 2 under num_cores = 2 propagates moire_initialization_failure
  sim_fail <- sim
  sim_fail$data[[1L]][[1L]] <- c(1L, 1L, rep(0L, length(sim_fail$data[[1L]][[1L]]) - 2L))
  sim_fail$is_missing[1L, 1L] <- FALSE

  orig_driver_new <- moire:::mcmc_driver_new
  testthat::local_mocked_bindings(
    mcmc_driver_new = function(args, window = NULL, sink = "accumulate") {
      if (identical(as.integer(args$chain_number), 2L)) {
        args$max_coi <- 1L
        args$max_eps_pos <- 0
        args$max_initialization_tries <- 2L
      }
      orig_driver_new(args, window = window, sink = sink)
    },
    .package = "moire"
  )

  dir_fail2 <- tempfile("moire-live-mc2-fail-")
  on.exit(unlink(dir_fail2, recursive = TRUE), add = TRUE)
  err <- tryCatch(
    suppressMessages(run_mcmc(
      sim_fail, is_missing = sim_fail$is_missing,
      burnin = 8, samples_per_chain = 8, thin = 2, window = 8,
      num_chains = 2, num_cores = 2,
      output_dir = dir_fail2, verbose = FALSE, seed = 603L
    )),
    error = function(e) e
  )
  expect_s3_class(err, "moire_initialization_failure")
  expect_true(is.list(err$diagnostics))

  # Chain 2 wrote its initialization-failure Window 0 and no checkpoint
  expect_false(file.exists(file.path(dir_fail2, "chain-02", "checkpoint.rds")))
  ev_c2 <- read_store_table(open_moire_store(file.path(dir_fail2, "chain-02")), "events")
  expect_identical(ev_c2$type, c("run_started", "initialization_failed", "run_ended"))

  # Generic worker error in chain 2 under num_cores = 2 propagates cleanly (not swallowed)
  testthat::local_mocked_bindings(
    mcmc_driver_new = function(args, window = NULL, sink = "accumulate") {
      if (identical(as.integer(args$chain_number), 2L)) {
        stop("synthetic worker boom")
      }
      orig_driver_new(args, window = window, sink = sink)
    },
    .package = "moire"
  )
  dir_err2 <- tempfile("moire-live-mc2-err-")
  on.exit(unlink(dir_err2, recursive = TRUE), add = TRUE)
  expect_error(
    suppressMessages(run_mcmc(
      sim, is_missing = sim$is_missing,
      burnin = 8, samples_per_chain = 8, thin = 2, window = 8,
      num_chains = 2, num_cores = 2,
      output_dir = dir_err2, verbose = FALSE, seed = 604L
    )),
    "synthetic worker boom"
  )
})

test_that("initialization failure leaves exact documented files and raises moire_initialization_failure", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_test_data(num_samples = 6L, num_loci = 3L, num_alleles = 4L, seed = 701L)
  sim$data[[1L]][[1L]] <- c(1L, 1L, rep(0L, length(sim$data[[1L]][[1L]]) - 2L))
  sim$is_missing[1L, 1L] <- FALSE

  fail_dir <- tempfile("moire-live-initfail-")
  on.exit(unlink(fail_dir, recursive = TRUE), add = TRUE)

  err <- tryCatch(
    suppressMessages(run_mcmc(
      sim,
      is_missing = sim$is_missing,
      burnin = 10,
      samples_per_chain = 10,
      max_coi = 1,
      max_eps_pos = 0,
      max_initialization_tries = 3,
      window = 5,
      output_dir = fail_dir,
      verbose = FALSE,
      seed = 702L
    )),
    error = function(e) e
  )

  expect_s3_class(err, "moire_initialization_failure")
  expect_true(is.list(err$diagnostics))

  actual_files <- sort(list.files(fail_dir, recursive = TRUE, all.files = TRUE))
  expected_files <- sort(c(
    "analysis.json",
    "analysis.rds",
    "chain-01/_closed/window-000000",
    "chain-01/events/window-000000.parquet",
    "chain-01/manifest.json",
    "chain-01/structure/loci.parquet",
    "chain-01/structure/observations.parquet",
    "chain-01/structure/samplers.parquet",
    "chain-01/structure/samples.parquet"
  ))
  expect_identical(actual_files, expected_files)

  store <- open_moire_store(fail_dir)
  ev <- read_store_table(store, "events")
  expect_identical(ev$type, c("run_started", "initialization_failed", "run_ended"))
  expect_identical(as.integer(ev$window), c(0L, 0L, 0L))

  fail_payload <- jsonlite::fromJSON(ev$payload[[2L]], simplifyVector = FALSE)
  expect_true(is.list(fail_payload$diagnostics))
  expect_identical(
    as.integer(fail_payload$diagnostics$max_initialization_tries),
    3L
  )
  end_payload <- jsonlite::fromJSON(ev$payload[[3L]], simplifyVector = FALSE)
  expect_identical(end_payload$status, "initialization_failed")
  expect_false(isTRUE(end_payload$max_runtime_reached))

  out_print <- capture.output(print(store))
  expect_match(paste(out_print, collapse = "\n"), "initialization_failed")
})

test_that("max_runtime = 0 closes Window 0 with run_ended(max_runtime) and a valid checkpoint", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_test_data(num_samples = 6L, num_loci = 3L, num_alleles = 4L, seed = 801L)
  rt_dir <- tempfile("moire-live-maxrt-")
  on.exit(unlink(rt_dir, recursive = TRUE), add = TRUE)

  store <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    burnin = 20,
    samples_per_chain = 20,
    thin = 2,
    window = 10,
    max_runtime = 0,
    output_dir = rt_dir,
    verbose = FALSE,
    seed = 802L
  )

  expect_s3_class(store, "moire_store")
  ev <- read_store_table(store, "events")
  expect_identical(ev$type[[nrow(ev)]], "run_ended")
  end_payload <- jsonlite::fromJSON(ev$payload[[nrow(ev)]], simplifyVector = FALSE)
  expect_identical(end_payload$status, "max_runtime")
  expect_true(isTRUE(end_payload$max_runtime_reached))

  ckpt_path <- file.path(store$run_dirs[[1L]], "checkpoint.rds")
  expect_true(file.exists(ckpt_path))
  ckpt <- readRDS(ckpt_path)
  expect_identical(ckpt$sweeps_done, 0L)
  expect_identical(ckpt$last_closed_window, 0L)

  # Checkpoint restores cleanly into a fresh driver
  r_restore <- moire:::resolve_mcmc_args(
    sim, is_missing = sim$is_missing,
    burnin = 20, samples_per_chain = 20, thin = 2, window = 10,
    max_runtime = Inf, verbose = FALSE, seed = 802L
  )
  cargs <- moire:::chain_args(r_restore, 1L)
  restored <- moire:::mcmc_driver_restore(cargs, ckpt, window = 10L, sink = "window")
  expect_true("driver" %in% names(restored))
})

test_that("open_moire_store reads only closed Windows mid-run from a background callr process", {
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
  live_dir <- tempfile("moire-live-bg-")
  bg <- callr::r_bg(
    function(pkg_root, lib_paths, live_dir) {
      .libPaths(lib_paths)
      if (file.exists(file.path(pkg_root, "DESCRIPTION"))) {
        getExportedValue("pkgload", "load_all")(pkg_root, compile = FALSE, quiet = TRUE)
      } else {
        library(moire)
      }
      set.seed(901L)
      sim <- simulate_data(
        coi_rate = 2,
        num_samples = 12L,
        epsilon_pos = 0.01,
        epsilon_neg = 0.1,
        locus_freq_alphas = rep(list(rep(1, 5L)), 6L)
      )
      run_mcmc(
        sim,
        is_missing = sim$is_missing,
        burnin = 20,
        samples_per_chain = 4000,
        thin = 2,
        pt_chains = 2,
        window = 20,
        output_dir = live_dir,
        verbose = FALSE,
        seed = 902L
      )
    },
    args = list(pkg_root = pkg_root, lib_paths = lib_paths, live_dir = live_dir)
  )
  on.exit({
    if (bg$is_alive()) bg$kill()
    unlink(live_dir, recursive = TRUE)
  }, add = TRUE)

  # Wait until at least one sampling Window has closed (Window 0 is burn-in,
  # Window 1 is the first sampling Window) while the background process runs.
  deadline <- Sys.time() + 30
  closed_sampling <- 0L
  while (Sys.time() < deadline) {
    if (!bg$is_alive()) {
      # Surface any background error immediately
      bg$get_result()
      break
    }
    if (file.exists(file.path(live_dir, "analysis.rds"))) {
      ms <- tryCatch(
        moire:::closed_windows(file.path(live_dir, "chain-01")),
        error = function(e) list()
      )
      closed_sampling <- sum(vapply(ms, function(m) identical(m$phase, "sampling"), logical(1)))
      if (closed_sampling >= 1L) {
        break
      }
    }
    Sys.sleep(0.05)
  }

  expect_true(closed_sampling >= 1L)
  expect_true(bg$is_alive())

  # Open the live store mid-run and run summaries while the worker is still writing
  s_mid <- open_moire_store(live_dir)
  expect_s3_class(s_mid, "moire_store")
  out_print <- capture.output(print(s_mid))
  expect_match(paste(out_print, collapse = "\n"), "in_progress")

  ecoi <- summarize_effective_coi(s_mid)
  expect_identical(nrow(ecoi), 12L)
  expect_true(all(is.finite(ecoi$post_effective_coi_mean)))

  coi <- summarize_coi(s_mid)
  expect_identical(nrow(coi), 12L)
  expect_true(all(is.finite(coi$post_coi_mean)))

  sf <- summarize_fit(s_mid)
  expect_true(is.list(sf))
  expect_identical(nrow(sf$samples), 12L)

  # Verify read_store_table respects closed Windows only (strictly less than
  # the 2000 sampling draws the full run would produce)
  rs_mid <- read_store_table(s_mid, "run_scalars", phase = "sampling")
  expect_true(nrow(rs_mid) >= 10L)
  expect_true(nrow(rs_mid) < 2000L)

  bg$kill()
})
