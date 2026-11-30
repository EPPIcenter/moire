# Tests for streamed co-carriage checking in check_fit() on Parquet run stores.

check_trace_parquet_opens <- function(expr) {
  opened <- character(0)
  record <- function(file) {
    if (is.character(file) && length(file) == 1L) {
      opened <<- c(opened, normalizePath(file, winslash = "/", mustWork = FALSE))
    }
  }
  suppressMessages(
    trace(
      nanoparquet::read_parquet,
      tracer = bquote(.(record)(file)),
      print = FALSE
    )
  )
  on.exit(suppressMessages(untrace(nanoparquet::read_parquet)), add = TRUE)
  val <- force(expr)
  list(value = val, files = opened)
}

check_sample_clones_opens <- function(files) {
  sc <- grep("/sample_clones/window-[0-9]+\\.parquet$", files, value = TRUE)
  if (!length(sc)) {
    return(integer(0))
  }
  tab <- table(sc)
  stats::setNames(as.integer(tab), names(tab))
}

check_capture_conditions <- function(expr) {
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

check_copy_store_dir <- function(src) {
  dst <- tempfile("moire-check-stream-copy-")
  dir.create(dst, recursive = TRUE, showWarnings = FALSE)
  entries <- list.files(src, all.files = TRUE, no.. = TRUE, full.names = TRUE)
  file.copy(entries, dst, recursive = TRUE)
  dst
}

quiet_check_fit <- function(...) {
  flags <- NULL
  capture.output(flags <- check_fit(...))
  flags
}

# Build a 2-chain clone-sharing fit with deterministic carried_clones so that:
# - S1 and S2 co-carry in all `n_steps` of chain 1 and the first `c2_together`
#   steps of chain 2 (divergent chains -> co-carriage flag fires at rhat_max = 1.01).
# - S3 and S4 alternate carrying a shared clone identically in both chains
#   (pooled co-carriage = 0.5, split-R-hat = 1 -> never flagged).
# - Remaining samples never share a clone.
make_two_chain_co_carriage_fit <- function(n_steps = 20L, c2_together = 4L,
                                           empty_range = integer(0),
                                           seed = 611L) {
  sim <- store_clone_data(num_samples = 6L, num_loci = 4L, num_alleles = 4L,
                          clone_families = FALSE, seed = seed)
  fit <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    clone_sharing = TRUE,
    burnin = 5,
    samples_per_chain = n_steps,
    thin = 1,
    num_chains = 2,
    pt_chains = 1,
    verbose = FALSE,
    seed = seed
  )
  n_loci <- length(sim$loci)
  n_samples <- length(sim$sample_ids)
  build_chain_clones <- function(pair12_active) {
    pair34_active <- rep(c(TRUE, FALSE), length.out = n_steps)
    if (length(empty_range)) {
      pair12_active[empty_range] <- FALSE
      pair34_active[empty_range] <- FALSE
    }
    carried <- lapply(seq_len(n_samples), function(s) {
      lapply(seq_len(n_steps), function(t) {
        if (s %in% c(1L, 2L) && pair12_active[[t]]) {
          1L
        } else if (s %in% c(3L, 4L) && pair34_active[[t]]) {
          if (pair12_active[[t]]) 2L else 1L
        } else {
          integer(0)
        }
      })
    })
    founders <- lapply(seq_len(n_steps), function(t) {
      nc <- as.integer(pair12_active[[t]]) + as.integer(pair34_active[[t]])
      if (nc == 0L) {
        matrix(integer(0), nrow = n_loci, ncol = 0L)
      } else {
        matrix(1L, nrow = n_loci, ncol = nc)
      }
    })
    list(carried = carried, founders = founders)
  }

  c1 <- build_chain_clones(rep(TRUE, n_steps))
  c2 <- build_chain_clones(seq_len(n_steps) <= c2_together)
  fit$chains[[1]]$carried_clones <- c1$carried
  fit$chains[[1]]$clone_founders <- c1$founders
  fit$chains[[2]]$carried_clones <- c2$carried
  fit$chains[[2]]$clone_founders <- c2$founders
  fit
}

# Slice an in-memory chain's recorded draws to `seq_len(n_keep)` for unequal
# chain parity checks against truncated Parquet stores.
slice_clone_chain <- function(ch, n_keep) {
  idx <- seq_len(n_keep)
  slice_per_sample <- function(x) lapply(x, function(v) v[idx])
  ch$coi <- slice_per_sample(ch$coi)
  ch$relatedness <- slice_per_sample(ch$relatedness)
  ch$eps_pos <- slice_per_sample(ch$eps_pos)
  ch$eps_neg <- slice_per_sample(ch$eps_neg)
  ch$carried_clones <- slice_per_sample(ch$carried_clones)
  ch$clone_founders <- ch$clone_founders[idx]
  ch$mean_coi <- ch$mean_coi[idx]
  ch$lam_coi <- ch$lam_coi[idx]
  ch$clone_fill_rate <- ch$clone_fill_rate[idx]
  ch$clone_concentration <- ch$clone_concentration[idx]
  ch$founder_mismatch_rate <- ch$founder_mismatch_rate[idx]
  ch$posterior_sample <- ch$posterior_sample[idx]
  ch$llik_sample <- ch$llik_sample[idx]
  ch$prior_sample <- ch$prior_sample[idx]
  ch
}

# Build shared fixtures once for the file.
cs_fit_fam <- NULL
cs_dir_fam <- NULL
cs_store_fam <- NULL
cs_fit_synth <- NULL
cs_dir_synth <- NULL
cs_store_synth <- NULL
cs_dir_k2_fam <- NULL

if (requireNamespace("nanoparquet", quietly = TRUE) &&
      requireNamespace("jsonlite", quietly = TRUE)) {
  cs_sim_fam <- store_clone_data(num_samples = 12L, num_loci = 5L, num_alleles = 5L,
                                 clone_families = TRUE, seed = 601L)
  cs_fit_fam <- run_mcmc(
    cs_sim_fam,
    is_missing = cs_sim_fam$is_missing,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 0L,
    burnin = 20,
    samples_per_chain = 30,
    thin = 2,
    num_chains = 2,
    pt_chains = 1,
    verbose = FALSE,
    seed = 601L
  )
  cs_dir_fam <- tempfile("moire-check-stream-fam-")
  cs_store_fam <- export_parquet(cs_fit_fam, cs_dir_fam, window = 10L)

  cs_fit_synth <- make_two_chain_co_carriage_fit(n_steps = 20L, c2_together = 4L,
                                                 seed = 611L)
  cs_dir_synth <- tempfile("moire-check-stream-synth-")
  cs_store_synth <- export_parquet(cs_fit_synth, cs_dir_synth, window = 10L)

  cs_sim_k2 <- store_clone_data(num_samples = 10L, num_loci = 4L, num_alleles = 4L,
                                clone_families = TRUE, seed = 440L)
  cs_dir_k2_fam <- tempfile("moire-check-stream-k2-")
  run_mcmc(
    cs_sim_k2,
    is_missing = cs_sim_k2$is_missing,
    num_populations = 2L,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 0L,
    burnin = 10,
    samples_per_chain = 20,
    thin = 2,
    window = 10,
    num_chains = 2,
    pt_chains = 1,
    output_dir = cs_dir_k2_fam,
    verbose = FALSE,
    seed = 621L
  )
}

test_that("check_fit() on a 2-chain clone-sharing store with families matches its in-memory twin", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  expect_store_base_parity(cs_fit_fam, cs_store_fam)

  # Fixture where a co-carriage flag fires at default rhat_max = 1.01
  flags_fit_fire <- quiet_check_fit(cs_fit_synth, ess_min = 1)
  flags_store_fire <- quiet_check_fit(cs_store_synth, ess_min = 1)
  expect_equal(flags_store_fire, flags_fit_fire, tolerance = 1e-12)
  cc_fire <- flags_store_fire[flags_store_fire$parameter == "co_carriage", , drop = FALSE]
  expect_identical(cc_fire$sample_id, "S1")
  expect_match(cc_fire$reason, "co-carriage with S2 \\(0\\.6\\): split-R-hat [0-9.]+ exceeds rhat_max 1\\.01")
  expect_true(is.na(cc_fire$population))

  # Same store with uncertain_pairs = 1 checks only S3-S4 (at 0.5, mixed) -> no co-carriage flag
  flags_fit_quiet <- quiet_check_fit(cs_fit_synth, ess_min = 1, uncertain_pairs = 1)
  flags_store_quiet <- quiet_check_fit(cs_store_synth, ess_min = 1, uncertain_pairs = 1)
  expect_equal(flags_store_quiet, flags_fit_quiet, tolerance = 1e-12)
  expect_false(any(flags_store_quiet$parameter == "co_carriage"))

  # Real MCMC families store: small rhat_max fires co-carriage; large rhat_max fires none
  flags_fam_strict_fit <- quiet_check_fit(cs_fit_fam, ess_min = 1, rhat_max = 0.5)
  flags_fam_strict_store <- quiet_check_fit(cs_store_fam, ess_min = 1, rhat_max = 0.5)
  expect_equal(flags_fam_strict_store, flags_fam_strict_fit, tolerance = 1e-12)
  expect_true(any(flags_fam_strict_store$parameter == "co_carriage"))

  flags_fam_loose_fit <- quiet_check_fit(cs_fit_fam, ess_min = 1, rhat_max = 1e6)
  flags_fam_loose_store <- quiet_check_fit(cs_store_fam, ess_min = 1, rhat_max = 1e6)
  expect_equal(flags_fam_loose_store, flags_fam_loose_fit, tolerance = 1e-12)
  expect_false(any(flags_fam_loose_store$parameter == "co_carriage"))
})

test_that("check_fit(store) streams sample_clones in <= 2 opens per Window and releases Windows", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  # 1. File-open count on multi-Window clone-families store (3 Windows x 2 chains = 6 files)
  tr_fam <- check_trace_parquet_opens(quiet_check_fit(cs_store_fam, ess_min = 1))
  sc_counts <- check_sample_clones_opens(tr_fam$files)
  expect_true(length(sc_counts) > 0L)
  expect_true(all(sc_counts <= 2L),
              info = paste("sample_clones opens:", paste(sc_counts, collapse = ",")))

  # 2. fit_view() never requests carried_clones and read_run_table() never reads sample_clones
  view_fields_seen <- character(0)
  run_tables_seen <- character(0)
  orig_fit_view <- moire:::fit_view
  orig_read_run_table <- moire:::read_run_table
  testthat::local_mocked_bindings(
    fit_view = function(x, fields) {
      view_fields_seen <<- c(view_fields_seen, fields)
      orig_fit_view(x, fields)
    },
    read_run_table = function(run_dir, table, ...) {
      run_tables_seen <<- c(run_tables_seen, table)
      orig_read_run_table(run_dir, table, ...)
    },
    .package = "moire"
  )
  flags_mocked <- quiet_check_fit(cs_store_fam, ess_min = 1)
  expect_false("carried_clones" %in% view_fields_seen)
  expect_false("sample_clones" %in% run_tables_seen)
  expect_equal(flags_mocked, quiet_check_fit(cs_fit_fam, ess_min = 1), tolerance = 1e-12)

  # 3. Never holds two Windows in memory at once during Pass 1 or Pass 2
  live_blocks <- 0L
  max_live_before_next <- 0L
  windows_loaded <- 0L
  orig_swb <- moire:::store_window_block
  testthat::local_mocked_bindings(
    store_window_block = function(...) {
      gc(FALSE)
      max_live_before_next <<- max(max_live_before_next, live_blocks)
      blk <- orig_swb(...)
      windows_loaded <<- windows_loaded + 1L
      sentinel <- new.env(parent = emptyenv())
      live_blocks <<- live_blocks + 1L
      reg.finalizer(sentinel, function(e) live_blocks <<- live_blocks - 1L)
      attr(blk, ".gc_sentinel") <- sentinel
      blk
    },
    .package = "moire"
  )
  flags_gc <- quiet_check_fit(cs_store_synth, ess_min = 1)
  expect_identical(windows_loaded, 8L) # 2 chains x 2 Windows x 2 passes
  expect_identical(max_live_before_next, 0L)
  expect_equal(flags_gc, quiet_check_fit(cs_fit_synth, ess_min = 1), tolerance = 1e-12)
})

test_that("check_fit(store) skips streaming on uncertain_pairs = 0 and single-chain stores", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  tr_zero <- check_trace_parquet_opens(
    quiet_check_fit(cs_store_synth, ess_min = 1, uncertain_pairs = 0)
  )
  expect_length(check_sample_clones_opens(tr_zero$files), 0L)
  expect_false(any(tr_zero$value$parameter == "co_carriage"))

  run1 <- open_moire_store(file.path(cs_dir_synth, "chain-01"))
  tr_one <- check_trace_parquet_opens(quiet_check_fit(run1, ess_min = 1))
  expect_length(check_sample_clones_opens(tr_one$files), 0L)
  expect_false(any(tr_one$value$parameter == "co_carriage"))
})

test_that("check_fit() on mid-run and unequal-chain stores emits notices once and skips 1-chain pass", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  # 1. Mid-run K = 2 clone-families store: chain-02 still in burn-in -> 1 active chain
  dir_mid <- check_copy_store_dir(cs_dir_k2_fam)
  on.exit(unlink(dir_mid, recursive = TRUE), add = TRUE)
  drop_sampling_windows(dir_mid, chain = 2L, keep = 0L)
  store_mid <- open_moire_store(dir_mid)
  run1 <- open_moire_store(file.path(dir_mid, "chain-01"))

  tr_mid <- check_trace_parquet_opens(
    check_capture_conditions(quiet_check_fit(store_mid, ess_min = 1))
  )
  cond_mid <- tr_mid$value
  # Skip message emitted once (not duplicated between fit_view and co_carriage_flags)
  expect_length(cond_mid$messages, 1L)
  expect_identical(
    trimws(cond_mid$messages[[1L]]),
    "Skipping chain-02: no sampling draws yet (in burn-in)."
  )
  expect_length(cond_mid$warnings, 0L)
  # Pass 1 & Pass 2 skipped when < 2 active chains -> zero sample_clones opens
  expect_length(check_sample_clones_opens(tr_mid$files), 0L)
  expect_false(any(cond_mid$value$parameter == "co_carriage"))
  expect_equal(cond_mid$value, quiet_check_fit(run1, ess_min = 1), tolerance = 1e-12)
  expect_null(store_mid$draw_chains)

  # 2. Unequal-chain clone-sharing store: chain-01 has 20 draws (2 Windows),
  #    chain-02 truncated to 10 draws (1 Window). Compare with sliced in-memory fit.
  dir_un <- check_copy_store_dir(cs_dir_synth)
  on.exit(unlink(dir_un, recursive = TRUE), add = TRUE)
  drop_sampling_windows(dir_un, chain = 2L, keep = 1L)
  store_un <- open_moire_store(dir_un)

  fit_un <- cs_fit_synth
  fit_un$chains[[2]] <- slice_clone_chain(fit_un$chains[[2]], 10L)

  tr_un <- check_trace_parquet_opens(
    check_capture_conditions(quiet_check_fit(store_un, ess_min = 1))
  )
  cond_un <- tr_un$value
  # Unequal-draws warning emitted once (not duplicated between fit_view and co_carriage_flags)
  expect_length(cond_un$messages, 0L)
  expect_length(cond_un$warnings, 1L)
  expect_match(cond_un$warnings[[1L]], "unequal sampling draw counts")
  sc_un <- check_sample_clones_opens(tr_un$files)
  expect_length(sc_un, 3L) # 2 Windows on chain-01 + 1 Window on chain-02
  expect_true(all(sc_un <= 2L))
  expect_equal(cond_un$value, quiet_check_fit(fit_un, ess_min = 1), tolerance = 1e-12)
  expect_true(any(cond_un$value$parameter == "co_carriage"))

  # 3. All chains in burn-in -> clear error
  drop_sampling_windows(dir_mid, chain = 1L, keep = 0L)
  store_empty <- open_moire_store(dir_mid)
  expect_error(
    quiet_check_fit(store_empty),
    "No chain has sampling draws yet"
  )
})

test_that("check_fit() handles empty-clone Windows accurately in pooled co-carriage and indicators", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  # 20 steps across 2 Windows of 10: Window 1 (steps 11..20) has 0 live clones
  fit_emp <- make_two_chain_co_carriage_fit(
    n_steps = 20L, c2_together = 4L, empty_range = 11:20, seed = 631L
  )
  dir_emp <- tempfile("moire-check-stream-empty-")
  on.exit(unlink(dir_emp, recursive = TRUE), add = TRUE)
  store_emp <- export_parquet(fit_emp, dir_emp, window = 10L)

  expect_false(file.exists(file.path(dir_emp, "chain-01", "sample_clones", "window-000001.parquet")))
  expect_false(file.exists(file.path(dir_emp, "chain-02", "sample_clones", "window-000001.parquet")))

  tr_emp <- check_trace_parquet_opens(quiet_check_fit(store_emp, ess_min = 1))
  sc_emp <- check_sample_clones_opens(tr_emp$files)
  expect_length(sc_emp, 2L) # Only Window 0 of each chain opened
  expect_true(all(sc_emp <= 2L))
  expect_equal(tr_emp$value, quiet_check_fit(fit_emp, ess_min = 1), tolerance = 1e-12)
  cc_emp <- tr_emp$value[tr_emp$value$parameter == "co_carriage", , drop = FALSE]
  expect_identical(cc_emp$sample_id, c("S1", "S3"))
  # 10/20 in chain 1 + 4/20 in chain 2 -> pooled 14/40 = 0.35;
  # 5/20 in each chain for S3-S4 (empty second half) -> pooled 10/40 = 0.25.
  expect_match(cc_emp$reason[[1L]], "co-carriage with S2 \\(0\\.35\\)")
  expect_match(cc_emp$reason[[2L]], "co-carriage with S4 \\(0\\.25\\)")
})

# Clean up top-level shared store directories at end of file.
unlink(c(cs_dir_fam, cs_dir_synth, cs_dir_k2_fam), recursive = TRUE)
