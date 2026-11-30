# Tests for summarize_burnin().

# Build one shared 2-chain store exercising clone_sharing, clone_families,
# num_populations = 2, and pt_chains = 3 so all four burn-in milestones fire.
make_burnin_fixture <- function() {
  sim <- store_clone_data(
    num_samples = 12L,
    num_loci = 4L,
    num_alleles = 4L,
    clone_families = TRUE,
    seed = 201L
  )
  out_dir <- tempfile("moire-burnin-fixture-")
  store <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    num_populations = 2L,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 0L,
    pt_chains = 3L,
    pt_grad = 0.3,
    adapt_temp = TRUE,
    pre_adapt_steps = 4L,
    temp_adapt_steps = 6L,
    burnin = 32L,
    samples_per_chain = 16L,
    thin = 2L,
    window = 8L,
    num_chains = 2L,
    num_cores = 1L,
    output_dir = out_dir,
    verbose = FALSE,
    seed = 6102L
  )
  env <- new.env(parent = emptyenv())
  env$sim <- sim
  env$dir <- out_dir
  env$store <- store
  reg.finalizer(env, function(e) {
    if (dir.exists(e$dir)) {
      unlink(e$dir, recursive = TRUE)
    }
  }, onexit = TRUE)
  env
}

# Independent reference join from read_store_table() for trace parity.
reference_burnin_trace <- function(store, phase = NULL) {
  rs <- read_store_table(store, "run_scalars", phase = phase)
  samp <- read_store_table(
    store,
    "samples",
    phase = phase,
    columns = c("iteration", "coi", "effective_coi")
  )
  rs$iteration <- as.integer(rs$iteration)
  rs$window <- as.integer(rs$window)
  rs <- rs[order(rs$chain, rs$iteration), , drop = FALSE]
  rownames(rs) <- NULL

  mean_coi <- numeric(nrow(rs))
  mean_ecoi <- numeric(nrow(rs))
  for (r in seq_len(nrow(rs))) {
    hits <- samp$chain == rs$chain[[r]] & as.integer(samp$iteration) == rs$iteration[[r]]
    mean_coi[[r]] <- mean(as.numeric(samp$coi[hits]))
    mean_ecoi[[r]] <- mean(as.numeric(samp$effective_coi[hits]))
  }
  rs$mean_sample_coi <- mean_coi
  rs$mean_sample_effective_coi <- mean_ecoi
  rs
}

has_store_pkgs <- requireNamespace("nanoparquet", quietly = TRUE) &&
  requireNamespace("jsonlite", quietly = TRUE)
burnin_fx <- if (has_store_pkgs) make_burnin_fixture() else NULL
withr_cleanup <- function() {
  if (!is.null(burnin_fx) && dir.exists(burnin_fx$dir)) {
    unlink(burnin_fx$dir, recursive = TRUE)
  }
}

test_that("summarize_burnin returns burn-in trace parity and all four milestones across phases", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  store <- burnin_fx$store
  res <- summarize_burnin(store)

  expect_type(res, "list")
  expect_identical(names(res), c("trace", "milestones"))
  expect_s3_class(res$trace, "data.frame")
  expect_s3_class(res$milestones, "data.frame")

  # Trace parity with read_store_table() + independent sample means
  ref <- reference_burnin_trace(store, phase = "burn_in")
  expect_identical(names(res$trace), names(ref))
  expect_true(all(res$trace$phase == "burn_in"))
  expect_true(all(c("clone_fill_rate", "clone_concentration",
                    "founder_mismatch_rate", "family_joining_rate",
                    "group_drift") %in% names(res$trace)))
  expect_type(res$trace$chain, "integer")
  expect_type(res$trace$iteration, "integer")
  expect_type(res$trace$phase, "character")
  expect_type(res$trace$window, "integer")
  expect_type(res$trace$mean_sample_coi, "double")
  expect_type(res$trace$mean_sample_effective_coi, "double")
  expect_equal(res$trace, ref, tolerance = 1e-12)

  # Rows are sorted by chain then iteration
  expect_identical(
    res$trace[, c("chain", "iteration")],
    res$trace[order(res$trace$chain, res$trace$iteration), c("chain", "iteration")]
  )

  # Milestones: all four types present for every chain (including
  # label_schedule_frozen emitted on sampling sweep 0)
  expected_m_cols <- c("chain", "milestone", "iteration", "window", "wall_time", "payload")
  expect_identical(names(res$milestones), expected_m_cols)
  expect_type(res$milestones$chain, "integer")
  expect_type(res$milestones$milestone, "character")
  expect_type(res$milestones$iteration, "integer")
  expect_type(res$milestones$window, "integer")
  expect_type(res$milestones$wall_time, "character")
  expect_type(res$milestones$payload, "character")

  all_types <- c(
    "clone_formation_ended",
    "temperatures_adapted",
    "label_schedule_frozen",
    "burn_in_ended"
  )
  for (ch in 1:2) {
    ch_types <- unique(res$milestones$milestone[res$milestones$chain == ch])
    expect_true(
      all(all_types %in% ch_types),
      info = sprintf("chain %d missing milestones: %s",
                     ch, paste(setdiff(all_types, ch_types), collapse = ", "))
    )
  }

  # Milestones match raw events table exactly
  ev <- read_store_table(store, "events")
  ev_m <- ev[ev$type %in% all_types, , drop = FALSE]
  ev_m <- ev_m[order(ev_m$chain, as.integer(ev_m$iteration)), , drop = FALSE]
  expect_identical(res$milestones$chain, as.integer(ev_m$chain))
  expect_identical(res$milestones$milestone, as.character(ev_m$type))
  expect_identical(res$milestones$iteration, as.integer(ev_m$iteration))
  expect_identical(res$milestones$window, as.integer(ev_m$window))
  expect_identical(res$milestones$wall_time, as.character(ev_m$wall_time))
  expect_identical(res$milestones$payload, as.character(ev_m$payload))

  # Every payload is valid JSON
  for (p in res$milestones$payload) {
    expect_type(jsonlite::fromJSON(p, simplifyVector = FALSE), "list")
  }

  # Path input produces identical result
  expect_identical(summarize_burnin(burnin_fx$dir), res)
})

test_that("summarize_burnin phase = 'all' continues into sampling and columns filters and validates", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  store <- burnin_fx$store

  # phase = "all" continues into sampling, sorted by chain and iteration
  res_all <- summarize_burnin(store, phase = "all")
  ref_all <- reference_burnin_trace(store, phase = NULL)
  expect_identical(names(res_all$trace), names(ref_all))
  expect_equal(res_all$trace, ref_all, tolerance = 1e-12)
  expect_true(all(c("burn_in", "sampling") %in% res_all$trace$phase))
  for (ch in 1:2) {
    iters <- res_all$trace$iteration[res_all$trace$chain == ch]
    expect_true(all(diff(iters) > 0L))
  }
  expect_identical(res_all$milestones, summarize_burnin(store, phase = "burn_in")$milestones)

  # columns subsetting: keys first + requested + sample means
  sub_cols <- c("likelihood", "lam_coi")
  res_sub <- summarize_burnin(store, columns = sub_cols)
  expect_identical(
    names(res_sub$trace),
    c("chain", "iteration", "phase", "window", "likelihood", "lam_coi",
      "mean_sample_coi", "mean_sample_effective_coi")
  )
  res_full <- summarize_burnin(store)
  expect_identical(res_sub$trace, res_full$trace[, names(res_sub$trace), drop = FALSE])

  # Passing a key column in `columns` keeps keys first without duplication
  res_key <- summarize_burnin(store, columns = c("iteration", "likelihood", "likelihood"))
  expect_identical(
    names(res_key$trace),
    c("chain", "iteration", "phase", "window", "likelihood",
      "mean_sample_coi", "mean_sample_effective_coi")
  )

  # Unknown column errors naming the unknown column and listing valid names
  expect_error(
    summarize_burnin(store, columns = c("likelihood", "not_a_real_column")),
    "not_a_real_column"
  )
  expect_error(
    summarize_burnin(store, columns = c("not_a_real_column")),
    "likelihood.*prior.*posterior.*lam_coi"
  )
  expect_error(summarize_burnin(store, columns = 123), "columns")
  expect_error(summarize_burnin(store, columns = NA_character_), "columns")
})

test_that("summarize_burnin handles mid-burn-in Analysis without skipping any chain", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  # Copy the 2-chain fixture and truncate chain-02 to Window 0 of burn-in only
  mid_parent <- tempfile("moire-burnin-mid-")
  dir.create(mid_parent, recursive = TRUE)
  on.exit(unlink(mid_parent, recursive = TRUE), add = TRUE)
  expect_true(file.copy(burnin_fx$dir, mid_parent, recursive = TRUE))
  mid_dir <- file.path(mid_parent, basename(burnin_fx$dir))

  c2_closed <- file.path(mid_dir, "chain-02", "_closed")
  c2_markers <- sort(list.files(c2_closed, pattern = "^window-[0-9]+$", full.names = TRUE))
  expect_true(length(c2_markers) >= 6L)
  # Keep only Windows 0..1 (burn-in iterations 1..16); drop later burn-in & all sampling markers
  unlink(c2_markers[-c(1L, 2L)])

  expect_no_message(expect_no_warning(res_mid <- summarize_burnin(mid_dir)))

  # Chain 1 is intact (4 burn-in Windows 0..3); chain 2 stops at Window 1
  tr1 <- res_mid$trace[res_mid$trace$chain == 1L, , drop = FALSE]
  tr2 <- res_mid$trace[res_mid$trace$chain == 2L, , drop = FALSE]
  expect_identical(max(tr1$window), 3L)
  expect_identical(sort(unique(tr2$window)), c(0L, 1L))
  expect_true(max(tr2$iteration) <= 16L)

  # Parity with reference on truncated store
  mid_store <- open_moire_store(mid_dir)
  expect_equal(res_mid$trace, reference_burnin_trace(mid_store, phase = "burn_in"), tolerance = 1e-12)

  # Milestones: chain 1 has all 4; chain 2 has only those closed in Windows 0..1
  m1 <- res_mid$milestones[res_mid$milestones$chain == 1L, , drop = FALSE]
  m2 <- res_mid$milestones[res_mid$milestones$chain == 2L, , drop = FALSE]
  expect_true(all(c("clone_formation_ended", "temperatures_adapted",
                    "label_schedule_frozen", "burn_in_ended") %in% m1$milestone))
  expect_true("clone_formation_ended" %in% m2$milestone)
  expect_true("temperatures_adapted" %in% m2$milestone)
  expect_lt(nrow(m2), nrow(m1))
  expect_false("burn_in_ended" %in% m2$milestone)
  expect_false("label_schedule_frozen" %in% m2$milestone)
  expect_true(all(m2$window <= 1L))

  ev2 <- read_store_table(mid_store, "events")
  ev2 <- ev2[ev2$chain == 2L & ev2$type %in% c(
    "clone_formation_ended", "temperatures_adapted",
    "label_schedule_frozen", "burn_in_ended"
  ), , drop = FALSE]
  expect_identical(nrow(m2), nrow(ev2))
  expect_identical(m2$milestone, as.character(ev2$type))
  expect_identical(m2$iteration, as.integer(ev2$iteration))

  # Dropping remaining markers on chain-02 still never skips or errors
  unlink(c2_markers[c(1L, 2L)])
  expect_no_message(expect_no_warning(res_one_empty <- summarize_burnin(mid_dir)))
  expect_identical(unique(res_one_empty$trace$chain), 1L)
  expect_identical(unique(res_one_empty$milestones$chain), 1L)
})

test_that("summarize_burnin handles 0 closed Windows, standalone Runs (M4), exports, stale files, and moire_fit errors", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  # 1. Analysis store with 0 closed Windows derives columns from store_schema()
  empty_parent <- tempfile("moire-burnin-empty-")
  dir.create(empty_parent, recursive = TRUE)
  on.exit(unlink(empty_parent, recursive = TRUE), add = TRUE)
  expect_true(file.copy(burnin_fx$dir, empty_parent, recursive = TRUE))
  empty_dir <- file.path(empty_parent, basename(burnin_fx$dir))
  for (ch in c("chain-01", "chain-02")) {
    unlink(list.files(file.path(empty_dir, ch, "_closed"), full.names = TRUE))
  }

  res_empty <- summarize_burnin(empty_dir)
  full_trace_cols <- names(summarize_burnin(burnin_fx$store)$trace)
  expect_identical(nrow(res_empty$trace), 0L)
  expect_identical(names(res_empty$trace), full_trace_cols)
  expect_type(res_empty$trace$chain, "integer")
  expect_type(res_empty$trace$iteration, "integer")
  expect_type(res_empty$trace$phase, "character")
  expect_type(res_empty$trace$window, "integer")
  expect_type(res_empty$trace$clone_fill_rate, "double")
  expect_type(res_empty$trace$mean_sample_coi, "double")
  expect_type(res_empty$trace$mean_sample_effective_coi, "double")
  expect_identical(nrow(res_empty$milestones), 0L)
  expect_identical(
    names(res_empty$milestones),
    c("chain", "milestone", "iteration", "window", "wall_time", "payload")
  )
  expect_error(summarize_burnin(empty_dir, columns = "bad_col"), "clone_fill_rate")

  # 2. Standalone Run directory (no analysis.rds): with closed Windows
  solo_parent <- tempfile("moire-burnin-solo-")
  dir.create(solo_parent, recursive = TRUE)
  on.exit(unlink(solo_parent, recursive = TRUE), add = TRUE)
  expect_true(file.copy(file.path(burnin_fx$dir, "chain-01"), solo_parent, recursive = TRUE))
  solo_dir <- file.path(solo_parent, "chain-01")
  expect_false(file.exists(file.path(solo_parent, "analysis.rds")))

  solo_store <- open_moire_store(solo_dir)
  expect_null(solo_store$analysis)
  res_solo <- summarize_burnin(solo_store)
  res_full <- summarize_burnin(burnin_fx$store)
  c1_trace <- res_full$trace[res_full$trace$chain == 1L, , drop = FALSE]
  rownames(c1_trace) <- NULL
  c1_miles <- res_full$milestones[res_full$milestones$chain == 1L, , drop = FALSE]
  rownames(c1_miles) <- NULL
  expect_identical(res_solo$trace, c1_trace)
  expect_identical(res_solo$milestones, c1_miles)

  # 3. M4: Standalone Run with 0 closed Windows falls back to base columns
  unlink(list.files(file.path(solo_dir, "_closed"), full.names = TRUE))
  res_solo_empty <- summarize_burnin(solo_dir)
  expect_identical(nrow(res_solo_empty$trace), 0L)
  expect_identical(
    names(res_solo_empty$trace),
    c("chain", "iteration", "phase", "window",
      "likelihood", "prior", "posterior",
      "mean_sample_coi", "mean_sample_effective_coi")
  )
  expect_type(res_solo_empty$trace$chain, "integer")
  expect_type(res_solo_empty$trace$iteration, "integer")
  expect_type(res_solo_empty$trace$phase, "character")
  expect_type(res_solo_empty$trace$window, "integer")
  expect_type(res_solo_empty$trace$likelihood, "double")
  expect_type(res_solo_empty$trace$prior, "double")
  expect_type(res_solo_empty$trace$posterior, "double")
  expect_type(res_solo_empty$trace$mean_sample_coi, "double")
  expect_type(res_solo_empty$trace$mean_sample_effective_coi, "double")
  expect_identical(nrow(res_solo_empty$milestones), 0L)
  expect_identical(
    names(res_solo_empty$milestones),
    c("chain", "milestone", "iteration", "window", "wall_time", "payload")
  )

  # 4. Exported store (sampling only) and moire_fit error wording
  sim_small <- store_test_data(num_samples = 6L, num_loci = 3L, num_alleles = 4L, seed = 6105L)
  fit <- run_mcmc(
    sim_small,
    is_missing = sim_small$is_missing,
    burnin = 8L,
    samples_per_chain = 16L,
    thin = 2L,
    verbose = FALSE,
    seed = 6106L
  )
  expect_error(
    summarize_burnin(fit),
    "summarize_burnin\\(\\) reads a run store; write one with export_parquet\\(fit, dir\\)"
  )
  expect_error(summarize_burnin(123), "moire_store")

  exp_dir <- tempfile("moire-burnin-exp-")
  on.exit(unlink(exp_dir, recursive = TRUE), add = TRUE)
  exp_store <- export_parquet(fit, exp_dir, window = 8L)
  res_exp_bi <- summarize_burnin(exp_store, phase = "burn_in")
  expect_identical(nrow(res_exp_bi$trace), 0L)
  expect_true(all(c("lam_coi", "mean_coi", "mean_sample_coi",
                    "mean_sample_effective_coi") %in% names(res_exp_bi$trace)))
  expect_true("burn_in_ended" %in% res_exp_bi$milestones$milestone)

  res_exp_all <- summarize_burnin(exp_store, phase = "all")
  expect_true(nrow(res_exp_all$trace) > 0L)
  expect_true(all(res_exp_all$trace$phase == "sampling"))

  # 5. Stale-file guard fires if a closed Window's run_scalars file is missing
  unlink(file.path(exp_dir, "chain-01", "run_scalars", "window-000000.parquet"))
  expect_error(summarize_burnin(exp_store, phase = "all"), "file is missing")

  withr_cleanup()
})
