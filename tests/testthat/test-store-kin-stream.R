# Tests for Window-by-Window streaming in summarize_kin_rates().

# Trace nanoparquet::read_parquet() calls during `expr` and return the opened
# file paths alongside the expression's value.
trace_kin_parquet_opens <- function(expr) {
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

kin_sample_clones_open_counts <- function(files) {
  sc_files <- grep("/sample_clones/window-[0-9]+\\.parquet$", files, value = TRUE)
  if (!length(sc_files)) {
    return(integer(0))
  }
  tab <- table(sc_files)
  stats::setNames(as.integer(tab), names(tab))
}

test_that("streamed summarize_kin_rates() opens sample_clones <= 1x per Window, skips observations.parquet, and never holds two Windows", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_clone_data(num_samples = 10L, num_loci = 4L, num_alleles = 4L,
                          clone_families = FALSE, seed = 501L)
  fit <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    clone_sharing = TRUE,
    burnin = 20,
    samples_per_chain = 24,
    thin = 2,
    num_chains = 2,
    pt_chains = 1,
    verbose = FALSE,
    seed = 501L
  )

  out_dir <- tempfile("moire-kin-stream-mem-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  store <- export_parquet(fit, out_dir, window = 8L)

  n_samp <- length(sim$sample_ids)
  sites <- rep(c("North", "South"), length.out = n_samp)

  for (mc in c(TRUE, FALSE)) {
    tr <- trace_kin_parquet_opens(
      summarize_kin_rates(store, sites = sites, merge_chains = mc)
    )
    counts <- kin_sample_clones_open_counts(tr$files)
    expect_true(length(counts) > 0L)
    expect_true(all(counts <= 1L),
                info = paste("sample_clones opens:", paste(counts, collapse = ",")))
    expect_length(grep("/observations\\.parquet$", tr$files), 0L)
    expect_equal(
      tr$value,
      summarize_kin_rates(fit, sites = sites, merge_chains = mc),
      tolerance = 1e-12
    )
  }

  # Verify never holding two Windows' rows in memory at once via GC finalizer.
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
  for (mc in c(TRUE, FALSE)) {
    gc(FALSE)
    max_live_before_next <- 0L
    windows_loaded <- 0L
    res_gc <- summarize_kin_rates(store, sites = sites, merge_chains = mc)
    expect_identical(windows_loaded, 6L)
    expect_identical(max_live_before_next, 0L)
    expect_equal(
      res_gc,
      summarize_kin_rates(fit, sites = sites, merge_chains = mc),
      tolerance = 1e-12
    )
  }
})

# Helper asserting full covariate parity between a fit and its store for both
# merge_chains values.
expect_all_kin_covariates_parity <- function(fit, store, ids, tol = 1e-12) {
  n_samp <- length(ids)
  sites <- rep(c("North", "South", "East"), length.out = n_samp)
  xy <- cbind(seq_len(n_samp) * 0.6, (seq_len(n_samp) %% 3L) * 0.9)
  dates <- as.Date("2026-01-01") + seq_len(n_samp) * 4L
  lag_breaks <- c(0, 10, 25, Inf)
  site_map <- stats::setNames(sites, ids)
  cov_fn <- function(a, b) site_map[a] == site_map[b]

  expect_kin_rates_parity(fit, store, sites = sites, coordinates = xy, tol = tol)

  for (mc in c(TRUE, FALSE)) {
    # Covariate-free (1 bin)
    expect_equal(
      summarize_kin_rates(store, merge_chains = mc),
      summarize_kin_rates(fit, merge_chains = mc),
      tolerance = tol,
      info = sprintf("covariate-free (merge_chains = %s)", mc)
    )
    # dates + lag_breaks
    expect_equal(
      summarize_kin_rates(store, dates = dates, lag_breaks = lag_breaks,
                          merge_chains = mc),
      summarize_kin_rates(fit, dates = dates, lag_breaks = lag_breaks,
                          merge_chains = mc),
      tolerance = tol,
      info = sprintf("dates + lag_breaks (merge_chains = %s)", mc)
    )
    # pair_covariates function
    expect_equal(
      summarize_kin_rates(store, pair_covariates = cov_fn, merge_chains = mc),
      summarize_kin_rates(fit, pair_covariates = cov_fn, merge_chains = mc),
      tolerance = tol,
      info = sprintf("pair_covariates fn (merge_chains = %s)", mc)
    )
  }

  # Dropped pairs message and dropped_pairs attribute parity
  xy_partial <- xy[seq_len(n_samp - 1L), , drop = FALSE]
  rownames(xy_partial) <- ids[seq_len(n_samp - 1L)]
  expect_message(
    res_store <- summarize_kin_rates(store, coordinates = xy_partial,
                                     distance_breaks = c(0, 2, Inf)),
    "pairs dropped"
  )
  expect_message(
    res_fit <- summarize_kin_rates(fit, coordinates = xy_partial,
                                   distance_breaks = c(0, 2, Inf)),
    "pairs dropped"
  )
  expect_equal(res_store, res_fit, tolerance = tol)
  expect_identical(attr(res_store, "dropped_pairs"), attr(res_fit, "dropped_pairs"))
}

test_that("streamed summarize_kin_rates() matches fit across families (group_parents = 0 and 2) and unlabelled K = 2", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_clone_data(num_samples = 12L, num_loci = 5L, num_alleles = 5L,
                          clone_families = TRUE, seed = 502L)
  ids <- sim$sample_ids

  # 1. Clone families under group tables (group_parents = 0L)
  fit_urn <- run_mcmc(
    sim, is_missing = sim$is_missing,
    clone_sharing = TRUE, clone_families = TRUE, group_parents = 0L,
    burnin = 20, samples_per_chain = 24, thin = 2, num_chains = 2, pt_chains = 1,
    verbose = FALSE, seed = 502L
  )
  dir_urn <- tempfile("moire-kin-urn-")
  on.exit(unlink(dir_urn, recursive = TRUE), add = TRUE)
  store_urn <- export_parquet(fit_urn, dir_urn, window = 8L)
  expect_all_kin_covariates_parity(fit_urn, store_urn, ids)

  tr_urn <- trace_kin_parquet_opens(summarize_kin_rates(store_urn))
  counts_urn <- kin_sample_clones_open_counts(tr_urn$files)
  expect_true(length(counts_urn) > 0L)
  expect_true(all(counts_urn <= 1L))
  expect_length(grep("/observations\\.parquet$", tr_urn$files), 0L)

  # 2. Clone families under parent law (group_parents = 2L) with descent_share, outcross, parent_sides
  fit_par <- run_mcmc(
    sim, is_missing = sim$is_missing,
    clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
    descent_share = TRUE, descent_share_beta = 1,
    outcross = TRUE, outcross_concentration = 1,
    parent_sides = TRUE,
    burnin = 20, samples_per_chain = 24, thin = 2, num_chains = 2, pt_chains = 1,
    verbose = FALSE, seed = 503L
  )
  dir_par <- tempfile("moire-kin-parent-")
  on.exit(unlink(dir_par, recursive = TRUE), add = TRUE)
  store_par <- export_parquet(fit_par, dir_par, window = 8L)
  expect_all_kin_covariates_parity(fit_par, store_par, ids)

  tr_par <- trace_kin_parquet_opens(summarize_kin_rates(store_par))
  counts_par <- kin_sample_clones_open_counts(tr_par$files)
  expect_true(length(counts_par) > 0L)
  expect_true(all(counts_par <= 1L))
  expect_length(grep("/observations\\.parquet$", tr_par$files), 0L)

  # 3. Unlabelled K = 2 store (population route; must not trigger ensure_relabeled())
  fit_k2 <- run_mcmc(
    sim, is_missing = sim$is_missing,
    num_populations = 2L, clone_sharing = TRUE,
    burnin = 20, samples_per_chain = 24, thin = 2, num_chains = 2, pt_chains = 1,
    verbose = FALSE, seed = 504L
  )
  dir_k2 <- tempfile("moire-kin-k2-")
  on.exit(unlink(dir_k2, recursive = TRUE), add = TRUE)
  store_k2 <- export_parquet(fit_k2, dir_k2, window = 8L)
  expect_false(dir.exists(file.path(dir_k2, "relabel")))
  expect_all_kin_covariates_parity(fit_k2, store_k2, ids)
  expect_false(dir.exists(file.path(dir_k2, "relabel")))

  tr_k2 <- trace_kin_parquet_opens(summarize_kin_rates(store_k2))
  counts_k2 <- kin_sample_clones_open_counts(tr_k2$files)
  expect_true(length(counts_k2) > 0L)
  expect_true(all(counts_k2 <= 1L))
  expect_length(grep("/observations\\.parquet$", tr_k2$files), 0L)
})

test_that("streamed summarize_kin_rates() handles 1-step partial Windows, 1-bin calls, empty-clone Windows, and burn-in chains", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_clone_data(num_samples = 8L, num_loci = 4L, num_alleles = 4L,
                          clone_families = FALSE, seed = 505L)
  n_samp <- length(sim$sample_ids)
  sites <- rep(c("A", "B"), length.out = n_samp)

  # 1. Trailing 1-step partial Window (7 steps across Windows of 3, 3, 1 steps)
  #    at unlabelled K = 2, testing both n_bins == 1L (no covariates) and
  #    n_bins > 1L (sites) with merge_chains TRUE and FALSE.
  fit_part <- run_mcmc(
    sim, is_missing = sim$is_missing,
    num_populations = 2L, clone_sharing = TRUE,
    burnin = 10, samples_per_chain = 7, thin = 1, num_chains = 2, pt_chains = 1,
    verbose = FALSE, seed = 505L
  )
  dir_part <- tempfile("moire-kin-1step-part-")
  on.exit(unlink(dir_part, recursive = TRUE), add = TRUE)
  store_part <- export_parquet(fit_part, dir_part, window = 3L)

  # Confirm final Window on chain-01 truly has 1 recorded step.
  c1_markers <- moire:::closed_windows(file.path(dir_part, "chain-01"))
  c1_rows <- vapply(c1_markers, function(m) as.integer(m$recorded_rows), integer(1))
  expect_identical(c1_rows, c(3L, 3L, 1L))

  for (mc in c(TRUE, FALSE)) {
    expect_equal(
      summarize_kin_rates(store_part, merge_chains = mc),
      summarize_kin_rates(fit_part, merge_chains = mc),
      tolerance = 1e-12,
      info = sprintf("1-step partial Window, 1 bin (merge_chains = %s)", mc)
    )
    expect_equal(
      summarize_kin_rates(store_part, sites = sites, merge_chains = mc),
      summarize_kin_rates(fit_part, sites = sites, merge_chains = mc),
      tolerance = 1e-12,
      info = sprintf("1-step partial Window, 2 bins (merge_chains = %s)", mc)
    )
  }

  # 2. Single 1-step Window (n_b == 1L total) with 1 bin and 2 bins
  fit_one <- run_mcmc(
    sim, is_missing = sim$is_missing,
    clone_sharing = TRUE,
    burnin = 10, samples_per_chain = 1, thin = 1, num_chains = 2, pt_chains = 1,
    verbose = FALSE, seed = 506L
  )
  dir_one <- tempfile("moire-kin-1step-only-")
  on.exit(unlink(dir_one, recursive = TRUE), add = TRUE)
  store_one <- export_parquet(fit_one, dir_one, window = 5L)

  for (mc in c(TRUE, FALSE)) {
    expect_equal(
      summarize_kin_rates(store_one, merge_chains = mc),
      summarize_kin_rates(fit_one, merge_chains = mc),
      tolerance = 1e-12,
      info = sprintf("single 1-step Window, 1 bin (merge_chains = %s)", mc)
    )
    expect_equal(
      summarize_kin_rates(store_one, sites = sites, merge_chains = mc),
      summarize_kin_rates(fit_one, sites = sites, merge_chains = mc),
      tolerance = 1e-12,
      info = sprintf("single 1-step Window, 2 bins (merge_chains = %s)", mc)
    )
  }

  # 3. Empty-clone Window: Window 1 (steps 4..6) has 0 live clones -> file omitted
  fit_emp <- run_mcmc(
    sim, is_missing = sim$is_missing,
    clone_sharing = TRUE,
    burnin = 10, samples_per_chain = 9, thin = 1, num_chains = 1, pt_chains = 1,
    verbose = FALSE, seed = 507L
  )
  n_loci <- length(sim$loci)
  for (t in 4:6) {
    fit_emp$chains[[1]]$clone_founders[[t]] <- matrix(integer(0), nrow = n_loci, ncol = 0L)
    for (i in seq_len(n_samp)) {
      fit_emp$chains[[1]]$carried_clones[[i]][[t]] <- integer(0)
    }
  }
  dir_emp <- tempfile("moire-kin-empty-win-")
  on.exit(unlink(dir_emp, recursive = TRUE), add = TRUE)
  store_emp <- export_parquet(fit_emp, dir_emp, window = 3L)

  expect_false(file.exists(file.path(dir_emp, "chain-01", "sample_clones", "window-000001.parquet")))
  tr_emp <- trace_kin_parquet_opens(summarize_kin_rates(store_emp, sites = sites))
  counts_emp <- kin_sample_clones_open_counts(tr_emp$files)
  expect_true(all(counts_emp <= 1L))
  expect_false(any(grepl("window-000001\\.parquet$", names(counts_emp))))
  expect_equal(tr_emp$value, summarize_kin_rates(fit_emp, sites = sites), tolerance = 1e-12)

  # 4. Mid-run store where chain-01 has no sampling Windows yet (still in burn-in):
  #    chain-01 yields no rows and chain-02 keeps chain == 2L.
  dir_mid <- tempfile("moire-kin-midrun-")
  on.exit(unlink(dir_mid, recursive = TRUE), add = TRUE)
  run_mcmc(
    sim, is_missing = sim$is_missing,
    clone_sharing = TRUE,
    burnin = 6, samples_per_chain = 6, thin = 1, window = 3,
    num_chains = 2, pt_chains = 1,
    output_dir = dir_mid, verbose = FALSE, seed = 508L
  )
  c1_mid <- moire:::closed_windows(file.path(dir_mid, "chain-01"))
  for (m in c1_mid) {
    if (identical(m$phase, "sampling")) {
      unlink(file.path(dir_mid, "chain-01", "_closed", moire:::store_window_stem(m$window)))
    }
  }
  store_mid <- open_moire_store(dir_mid)
  store_c2 <- open_moire_store(file.path(dir_mid, "chain-02"))

  expect_message(
    res_split <- summarize_kin_rates(store_mid, sites = sites, merge_chains = FALSE),
    "Skipping chain-01"
  )
  res_c2 <- summarize_kin_rates(store_c2, sites = sites, merge_chains = TRUE)
  expect_identical(unique(res_split$chain), 2L)
  expect_identical(attr(res_split, "dropped_pairs"), attr(res_c2, "dropped_pairs"))
  expect_equal(
    res_split[, setdiff(names(res_split), "chain"), drop = FALSE],
    res_c2[, names(res_c2), drop = FALSE],
    tolerance = 1e-12
  )
  expect_message(
    res_merged <- summarize_kin_rates(store_mid, sites = sites, merge_chains = TRUE),
    "Skipping chain-01"
  )
  expect_equal(
    res_merged,
    res_c2,
    tolerance = 1e-12
  )
})
