# Tests for mid-run and unequal-chain store handling (draw-chain selection,
# per-chain Run numbering, relabelling alignment, and check_fit()).

copy_store_dir <- function(src) {
  dst <- tempfile("moire-midrun-copy-")
  dir.create(dst, recursive = TRUE, showWarnings = FALSE)
  entries <- list.files(src, all.files = TRUE, no.. = TRUE, full.names = TRUE)
  file.copy(entries, dst, recursive = TRUE)
  dst
}

capture_conditions <- function(expr) {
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

set_chain_col <- function(obj, chain_id) {
  if (is.data.frame(obj)) {
    if ("chain" %in% names(obj)) {
      obj$chain <- rep(as.integer(chain_id), nrow(obj))
    }
    return(obj)
  }
  if (is.list(obj)) {
    return(lapply(obj, set_chain_col, chain_id = chain_id))
  }
  obj
}

expect_single_skip_message <- function(cond, expected_chain_label) {
  expected <- sprintf(
    "Skipping %s: no sampling draws yet (in burn-in).",
    expected_chain_label
  )
  expect_length(cond$messages, 1L)
  expect_identical(trimws(cond$messages[[1L]]), expected)
  expect_length(cond$warnings, 0L)
}

# Build base stores once per file and share immutable templates across tests.
midrun_k1_dir <- NULL
midrun_k2_dir <- NULL
midrun_k2_3ch_dir <- NULL
if (requireNamespace("nanoparquet", quietly = TRUE) &&
    requireNamespace("jsonlite", quietly = TRUE)) {
  midrun_k1_sim <- store_test_data(num_samples = 8L, num_loci = 4L,
                                   num_alleles = 4L, seed = 501L)
  midrun_k1_dir <- tempfile("moire-midrun-k1-base-")
  run_mcmc(
    midrun_k1_sim,
    is_missing = midrun_k1_sim$is_missing,
    burnin = 10,
    samples_per_chain = 20,
    thin = 2,
    window = 10,
    num_chains = 2,
    pt_chains = 1,
    output_dir = midrun_k1_dir,
    verbose = FALSE,
    seed = 501L
  )

  midrun_k2_sim <- store_clone_data(num_samples = 10L, num_loci = 4L,
                                    num_alleles = 4L, clone_families = TRUE,
                                    seed = 440L)
  midrun_k2_dir <- tempfile("moire-midrun-k2-base-")
  run_mcmc(
    midrun_k2_sim,
    is_missing = midrun_k2_sim$is_missing,
    num_populations = 2L,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 0L,
    burnin = 20,
    samples_per_chain = 20,
    thin = 2,
    window = 10,
    num_chains = 2,
    pt_chains = 1,
    output_dir = midrun_k2_dir,
    verbose = FALSE,
    seed = 502L
  )

  midrun_k2_3ch_dir <- tempfile("moire-midrun-k2-3ch-base-")
  run_mcmc(
    midrun_k2_sim,
    is_missing = midrun_k2_sim$is_missing,
    num_populations = 2L,
    burnin = 10,
    samples_per_chain = 20,
    thin = 2,
    window = 10,
    num_chains = 3,
    pt_chains = 1,
    output_dir = midrun_k2_3ch_dir,
    verbose = FALSE,
    seed = 503L
  )
}

test_that("K = 1 mid-run store skips burn-in chain once and preserves chain = 2", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  dir <- copy_store_dir(midrun_k1_dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  drop_sampling_windows(dir, chain = 1L, keep = 0L)

  store <- open_moire_store(dir)
  run2 <- open_moire_store(file.path(dir, "chain-02"))

  fns <- list(
    coi = summarize_coi,
    effective_coi = summarize_effective_coi,
    relatedness = summarize_relatedness,
    allele_freqs = summarize_allele_freqs,
    fit = summarize_fit
  )

  for (nm in names(fns)) {
    fn <- fns[[nm]]

    res_merged <- capture_conditions(fn(store, merge_chains = TRUE))
    expect_single_skip_message(res_merged, "chain-01")
    expect_equal(res_merged$value, fn(run2, merge_chains = TRUE),
                 tolerance = 1e-12, info = paste(nm, "merge_chains = TRUE"))

    res_split <- capture_conditions(fn(store, merge_chains = FALSE))
    expect_single_skip_message(res_split, "chain-01")
    ref_split <- set_chain_col(fn(run2, merge_chains = FALSE), 2L)
    expect_equal(res_split$value, ref_split, tolerance = 1e-12,
                 info = paste(nm, "merge_chains = FALSE"))
    if (is.data.frame(res_split$value)) {
      expect_true(all(res_split$value$chain == 2L), info = nm)
    } else {
      expect_true(all(res_split$value$samples$chain == 2L), info = nm)
      expect_true(all(res_split$value$parameters$chain == 2L), info = nm)
    }
  }

  capture.output(chk_mid <- capture_conditions(check_fit(store)))
  expect_single_skip_message(chk_mid, "chain-01")
  capture.output(chk_run2 <- check_fit(run2))
  expect_false(any(grepl("could not be computed", chk_mid$value$reason, fixed = TRUE)))
  expect_equal(chk_mid$value, chk_run2, tolerance = 1e-12)

  # chain_seeds on the view are subset to selected chains
  view_cond <- capture_conditions(moire:::fit_view(store, "coi"))
  expect_single_skip_message(view_cond, "chain-01")
  expect_identical(view_cond$value$chain_seeds, store$analysis$chain_seeds[2L])
})

test_that("K = 2 clone-sharing mid-run store aligns relabelling, skips chain 1 once, and matches chain-02", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  dir <- copy_store_dir(midrun_k2_dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  drop_sampling_windows(dir, chain = 1L, keep = 0L)
  # Also drop chain-01's final burn-in window (carrying burn_in_ended) so
  # chain-01 is genuinely mid-burn-in and store_label_gibbs_interval() must
  # scan past chain-01 to chain-02.
  c1_burn <- moire:::closed_windows(file.path(dir, "chain-01"))
  if (length(c1_burn) >= 2L) {
    last_burn <- c1_burn[[length(c1_burn)]]
    unlink(file.path(dir, "chain-01", "_closed",
                     moire:::store_window_stem(last_burn$window)))
  }

  store <- open_moire_store(dir)
  run2 <- open_moire_store(file.path(dir, "chain-02"))

  # H5: store_label_gibbs_interval() scans all run_dirs
  expect_identical(
    moire:::fit_model(store)$label_gibbs_interval,
    moire:::fit_model(run2)$label_gibbs_interval
  )

  # Population summaries (membership, weights, drift, population_coi, fit)
  pop_fns <- list(
    membership = summarize_population_membership,
    weights = summarize_population_weights,
    drift = summarize_population_drift,
    pop_coi = summarize_population_coi,
    fit = summarize_fit
  )
  for (nm in names(pop_fns)) {
    fn <- pop_fns[[nm]]

    res_m <- capture_conditions(fn(store, merge_chains = TRUE))
    expect_single_skip_message(res_m, "chain-01")
    expect_equal(res_m$value, fn(run2, merge_chains = TRUE),
                 tolerance = 1e-12, info = paste(nm, "merge_chains = TRUE"))

    res_s <- capture_conditions(fn(store, merge_chains = FALSE))
    expect_single_skip_message(res_s, "chain-01")
    ref_s <- set_chain_col(fn(run2, merge_chains = FALSE), 2L)
    expect_equal(res_s$value, ref_s, tolerance = 1e-12,
                 info = paste(nm, "merge_chains = FALSE"))
    if (is.data.frame(res_s$value)) {
      expect_true(all(res_s$value$chain == 2L), info = nm)
    } else {
      expect_true(all(res_s$value$samples$chain == 2L), info = nm)
      expect_true(all(res_s$value$parameters$chain == 2L), info = nm)
    }
  }

  # Explicit non-identity relabel permutation check: flip the MAP pivot so
  # chain-02 must actually permute labels (catches positional chain == 1 bugs).
  run2_rel <- relabel_populations(run2)
  flipped_pivot <- 3L - run2_rel$pivot
  store_flip <- relabel_populations(open_moire_store(dir), pivot = flipped_pivot)
  run2_flip <- relabel_populations(run2, pivot = flipped_pivot)
  expect_true(any(store_flip$relabel$permutations$old_pop !=
                    store_flip$relabel$permutations$new_pop))

  mem_flip <- capture_conditions(
    summarize_population_membership(store_flip, merge_chains = FALSE)
  )
  expect_single_skip_message(mem_flip, "chain-01")
  expect_equal(
    mem_flip$value,
    set_chain_col(summarize_population_membership(run2_flip, merge_chains = FALSE), 2L),
    tolerance = 1e-12
  )
  wt_flip <- capture_conditions(
    summarize_population_weights(store_flip, merge_chains = TRUE)
  )
  expect_single_skip_message(wt_flip, "chain-01")
  expect_equal(
    wt_flip$value,
    summarize_population_weights(run2_flip, merge_chains = TRUE),
    tolerance = 1e-12
  )

  # summarize_shared_clones() (all tables, multi-pass must emit skip message ONCE)
  sc_m <- capture_conditions(
    summarize_shared_clones(store, merge_chains = TRUE, threshold = 0.05)
  )
  expect_single_skip_message(sc_m, "chain-01")
  sc_run2_m <- summarize_shared_clones(run2, merge_chains = TRUE, threshold = 0.05)
  expect_identical(names(sc_m$value), names(sc_run2_m))
  for (tbl in names(sc_run2_m)) {
    ref_tbl <- if (identical(tbl, "steps")) {
      set_chain_col(sc_run2_m[[tbl]], 2L)
    } else {
      sc_run2_m[[tbl]]
    }
    expect_equal(sc_m$value[[tbl]], ref_tbl, tolerance = 1e-12,
                 info = paste("shared_clones merged:", tbl))
  }
  expect_true(all(sc_m$value$steps$chain == 2L))

  sc_s <- capture_conditions(
    summarize_shared_clones(store, merge_chains = FALSE, threshold = 0.05)
  )
  expect_single_skip_message(sc_s, "chain-01")
  sc_run2_s <- summarize_shared_clones(run2, merge_chains = FALSE, threshold = 0.05)
  for (tbl in names(sc_run2_s)) {
    expect_equal(sc_s$value[[tbl]], set_chain_col(sc_run2_s[[tbl]], 2L),
                 tolerance = 1e-12, info = paste("shared_clones split:", tbl))
    if (nrow(sc_s$value[[tbl]]) > 0L) {
      expect_true(all(sc_s$value[[tbl]]$chain == 2L), info = tbl)
    }
  }

  # shared_clone_pairs() uses chain_ids (H5)
  scp_s <- capture_conditions(moire:::shared_clone_pairs(store, merge_chains = FALSE))
  expect_single_skip_message(scp_s, "chain-01")
  expect_true(all(scp_s$value$chain == 2L))
  expect_equal(
    scp_s$value,
    set_chain_col(moire:::shared_clone_pairs(run2, merge_chains = FALSE), 2L),
    tolerance = 1e-12
  )

  # summarize_kin_rates() on mid-run store
  kr_s <- capture_conditions(summarize_kin_rates(store, merge_chains = FALSE))
  expect_single_skip_message(kr_s, "chain-01")
  expect_true(all(kr_s$value$chain == 2L))
  expect_equal(
    kr_s$value,
    set_chain_col(summarize_kin_rates(run2, merge_chains = FALSE), 2L),
    tolerance = 1e-12
  )

  # check_fit() on mid-run K = 2 clone-sharing store: no empty-chain artefacts
  capture.output(chk_mid <- capture_conditions(check_fit(store)))
  expect_single_skip_message(chk_mid, "chain-01")
  capture.output(chk_run2 <- check_fit(run2))
  expect_false(any(grepl("could not be computed", chk_mid$value$reason, fixed = TRUE)))
  expect_false(any(grepl("NaN", chk_mid$value$reason, fixed = TRUE)))
  expect_equal(chk_mid$value, chk_run2, tolerance = 1e-12)
})

test_that("3-chain K = 2 mid-run store skipping chain 2 keeps chain ids 1 and 3 and aligns chain 3", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  dir <- copy_store_dir(midrun_k2_3ch_dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  drop_sampling_windows(dir, chain = 2L, keep = 0L)

  store <- open_moire_store(dir)
  run1 <- open_moire_store(file.path(dir, "chain-01"))
  run3 <- open_moire_store(file.path(dir, "chain-03"))

  # Flip pivot from run1's MAP so both chains 1 and 3 get real permutations
  piv <- 3L - relabel_populations(run1)$pivot
  store_rel <- relabel_populations(store, pivot = piv)
  run1_rel <- relabel_populations(run1, pivot = piv)
  run3_rel <- relabel_populations(run3, pivot = piv)

  wt_s <- capture_conditions(
    summarize_population_weights(store_rel, merge_chains = FALSE)
  )
  expect_single_skip_message(wt_s, "chain-02")
  expect_identical(sort(unique(wt_s$value$chain)), c(1L, 3L))
  expect_equal(
    wt_s$value[wt_s$value$chain == 1L, setdiff(names(wt_s$value), "chain"), drop = FALSE],
    summarize_population_weights(run1_rel, merge_chains = TRUE),
    tolerance = 1e-12
  )
  wt_c3 <- wt_s$value[wt_s$value$chain == 3L, setdiff(names(wt_s$value), "chain"), drop = FALSE]
  rownames(wt_c3) <- NULL
  expect_equal(
    wt_c3,
    summarize_population_weights(run3_rel, merge_chains = TRUE),
    tolerance = 1e-12
  )

  # Multiple skipped chains are listed together in one message
  drop_sampling_windows(dir, chain = 1L, keep = 0L)
  store_only3 <- open_moire_store(dir)
  wt_only3 <- capture_conditions(
    summarize_population_weights(store_only3, merge_chains = FALSE)
  )
  expect_single_skip_message(wt_only3, "chain-01, chain-02")
  expect_identical(unique(wt_only3$value$chain), 3L)
})

test_that("unequal sampling draw counts warn once naming counts and match pooled raw draws", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  dir <- copy_store_dir(midrun_k1_dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  drop_sampling_windows(dir, chain = 1L, keep = 1L)

  store <- open_moire_store(dir)

  ecoi_cond <- capture_conditions(
    summarize_effective_coi(store, merge_chains = TRUE)
  )
  expect_length(ecoi_cond$messages, 0L)
  expect_length(ecoi_cond$warnings, 1L)
  w_msg <- ecoi_cond$warnings[[1L]]
  expect_match(w_msg, "chain-01 \\(5\\)")
  expect_match(w_msg, "chain-02 \\(10\\)")
  expect_match(w_msg, "weight chains by draws")
  expect_match(w_msg, "first 5 draws")

  # Independent truth: pooled effective_coi draws directly from read_store_table()
  raw_samp <- read_store_table(
    store, "samples", phase = "sampling",
    columns = c("sample_idx", "coi", "relatedness")
  )
  raw_ecoi <- 1 + (raw_samp$coi - 1) * (1 - raw_samp$relatedness)
  ids <- midrun_k1_sim$sample_ids
  expected <- do.call(rbind, lapply(seq_along(ids), function(s) {
    vals <- raw_ecoi[raw_samp$sample_idx == s]
    qs <- stats::quantile(vals, c(0.025, 0.5, 0.975), names = FALSE)
    data.frame(
      sample_id = ids[[s]],
      post_effective_coi_lower = qs[[1L]],
      post_effective_coi_med = qs[[2L]],
      post_effective_coi_upper = qs[[3L]],
      post_effective_coi_mean = mean(vals),
      stringsAsFactors = FALSE
    )
  }))
  expect_equal(ecoi_cond$value, expected, tolerance = 1e-12)

  # check_fit() runs without error and warns once
  capture.output(chk_cond <- capture_conditions(check_fit(store)))
  expect_length(chk_cond$messages, 0L)
  expect_length(chk_cond$warnings, 1L)
  expect_s3_class(chk_cond$value, "data.frame")

  # Multi-pass summarize_shared_clones() on unequal chains emits warning ONCE
  dir_k2 <- copy_store_dir(midrun_k2_dir)
  on.exit(unlink(dir_k2, recursive = TRUE), add = TRUE)
  drop_sampling_windows(dir_k2, chain = 1L, keep = 1L)
  store_k2 <- open_moire_store(dir_k2)
  sc_cond <- capture_conditions(
    summarize_shared_clones(store_k2, merge_chains = TRUE, threshold = 0.05)
  )
  expect_length(sc_cond$messages, 0L)
  expect_length(sc_cond$warnings, 1L)
  expect_match(sc_cond$warnings[[1L]], "chain-01 \\(5\\)")
  expect_match(sc_cond$warnings[[1L]], "chain-02 \\(10\\)")
})

test_that("stores with no sampling draws error clearly across all summaries", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  expected_err <- paste0(
    "No chain has sampling draws yet; use summarize_runs\\(\\) or ",
    "summarize_burnin\\(\\) to follow burn-in\\."
  )

  dir_k1 <- copy_store_dir(midrun_k1_dir)
  on.exit(unlink(dir_k1, recursive = TRUE), add = TRUE)
  drop_sampling_windows(dir_k1, chain = 1L, keep = 0L)
  drop_sampling_windows(dir_k1, chain = 2L, keep = 0L)
  store_k1 <- open_moire_store(dir_k1)
  run1_empty <- open_moire_store(file.path(dir_k1, "chain-01"))

  for (fn in list(summarize_coi, summarize_effective_coi, summarize_relatedness,
                  summarize_allele_freqs, summarize_fit, check_fit)) {
    expect_no_message(expect_error(fn(store_k1), expected_err))
  }
  expect_no_message(expect_error(summarize_coi(run1_empty), expected_err))

  dir_k2 <- copy_store_dir(midrun_k2_dir)
  on.exit(unlink(dir_k2, recursive = TRUE), add = TRUE)
  drop_sampling_windows(dir_k2, chain = 1L, keep = 0L)
  drop_sampling_windows(dir_k2, chain = 2L, keep = 0L)
  store_k2 <- open_moire_store(dir_k2)

  for (fn in list(summarize_population_membership, summarize_population_weights,
                  summarize_population_drift, summarize_population_coi,
                  summarize_shared_clones, summarize_kin_rates,
                  summarize_fit, check_fit)) {
    expect_no_message(expect_error(fn(store_k2), expected_err))
  }
})

test_that("store handle re-checks newly closed Windows on fresh top-level calls and in-memory fits are unchanged", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  dir <- copy_store_dir(midrun_k1_dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)

  # Save chain-01's closed markers so we can simulate them closing later
  c1_closed <- file.path(dir, "chain-01", "_closed")
  backup_closed <- tempfile("moire-midrun-markers-")
  dir.create(backup_closed, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(backup_closed, recursive = TRUE), add = TRUE)
  file.copy(list.files(c1_closed, full.names = TRUE), backup_closed)

  drop_sampling_windows(dir, chain = 1L, keep = 0L)
  store <- open_moire_store(dir)

  # First call skips chain-01
  first <- capture_conditions(summarize_coi(store, merge_chains = FALSE))
  expect_single_skip_message(first, "chain-01")
  expect_identical(unique(first$value$chain), 2L)
  expect_null(store$draw_chains)

  # Restore chain-01's sampling Windows and reuse the SAME `store` handle
  file.copy(list.files(backup_closed, full.names = TRUE), c1_closed,
            overwrite = TRUE)
  second <- capture_conditions(summarize_coi(store, merge_chains = FALSE))
  expect_length(second$messages, 0L)
  expect_length(second$warnings, 0L)
  expect_identical(sort(unique(second$value$chain)), c(1L, 2L))

  # In-memory fit: no message, no warning, positional chain ids unchanged
  fit <- run_mcmc(
    midrun_k1_sim,
    is_missing = midrun_k1_sim$is_missing,
    burnin = 10,
    samples_per_chain = 10,
    thin = 2,
    num_chains = 2,
    pt_chains = 1,
    verbose = FALSE,
    seed = 504L
  )
  fit_coi <- capture_conditions(summarize_coi(fit, merge_chains = FALSE))
  expect_length(fit_coi$messages, 0L)
  expect_length(fit_coi$warnings, 0L)
  expect_identical(sort(unique(fit_coi$value$chain)), c(1L, 2L))
})

test_that("mid-run summaries read structure/ from the first available Run when chain-01 is not yet created", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  dir <- copy_store_dir(midrun_k2_dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  unlink(file.path(dir, "chain-01"), recursive = TRUE)
  unlink(file.path(dir, "relabel"), recursive = TRUE)

  store <- open_moire_store(dir)
  ref_c2 <- open_moire_store(file.path(dir, "chain-02"))

  for (use_duck in c(FALSE, TRUE)) {
    if (use_duck && !(requireNamespace("duckdb", quietly = TRUE) &&
                      requireNamespace("DBI", quietly = TRUE))) {
      next
    }
    local_store_sql(use_duck)

    coi_res <- capture_conditions(summarize_coi(store, merge_chains = FALSE))
    expect_single_skip_message(coi_res, "chain-01")
    expect_identical(unique(coi_res$value$chain), 2L)
    expect_equal(coi_res$value$post_coi_mean, summarize_coi(ref_c2)$post_coi_mean,
                 tolerance = 1e-12)

    ecoi_res <- capture_conditions(summarize_effective_coi(store, merge_chains = FALSE))
    expect_single_skip_message(ecoi_res, "chain-01")
    expect_identical(unique(ecoi_res$value$chain), 2L)

    af_res <- capture_conditions(summarize_allele_freqs(store, merge_chains = FALSE))
    expect_single_skip_message(af_res, "chain-01")
    expect_identical(unique(af_res$value$chain), 2L)

    w_res <- capture_conditions(summarize_population_weights(store, merge_chains = FALSE))
    expect_single_skip_message(w_res, "chain-01")
    expect_identical(unique(w_res$value$chain), 2L)

    fit_res <- capture_conditions(summarize_fit(store, merge_chains = FALSE))
    expect_single_skip_message(fit_res, "chain-01")
    expect_identical(unique(fit_res$value$samples$chain), 2L)
  }
})
