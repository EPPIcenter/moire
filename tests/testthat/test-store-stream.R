# Tests for draw_blocks() and Window-by-Window streaming in
# summarize_shared_clones().

# Helper: trace nanoparquet::read_parquet() calls during `expr` and return the
# character vector of opened file paths together with `value`.
trace_parquet_opens <- function(expr) {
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

test_that("draw_blocks() yields one block per chain on a fit and lazy Window blocks on a store", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_clone_data(num_samples = 14L, num_loci = 5L, num_alleles = 5L,
                          clone_families = TRUE, seed = 305L)
  fit <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 2L,
    descent_share = TRUE,
    descent_share_beta = 1,
    outcross = TRUE,
    outcross_concentration = 1,
    parent_sides = TRUE,
    burnin = 30,
    samples_per_chain = 30,
    thin = 2,
    num_chains = 2,
    pt_chains = 1,
    verbose = FALSE,
    seed = 401L
  )

  fields <- moire:::shared_clone_fields(fit$model)

  # Fit path: one block per chain
  fit_merged <- moire:::draw_blocks(fit, fields, merge_chains = TRUE)
  expect_length(fit_merged, 1L)
  expect_length(fit_merged[[1]], 2L)
  blk1 <- fit_merged[[1]][[1]]()
  expect_identical(attr(blk1, "chain"), 1L)
  expect_true(is.na(attr(blk1, "window")))
  expect_identical(attr(blk1, "n_steps"), 15L)
  expect_identical(blk1$carried_clones, fit$chains[[1]]$carried_clones)
  expect_identical(blk1$clone_founders, fit$chains[[1]]$clone_founders)

  fit_split <- moire:::draw_blocks(fit, fields, merge_chains = FALSE)
  expect_length(fit_split, 2L)
  expect_length(fit_split[[1]], 1L)
  expect_length(fit_split[[2]], 1L)
  expect_identical(fit_split[[2]][[1]]()$carried_clones, fit$chains[[2]]$carried_clones)

  # Store path: 15 recorded steps per chain, window = 10 -> 3 Windows per chain (5, 5, 5 steps)
  out_dir <- tempfile("moire-stream-blocks-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  store <- export_parquet(fit, out_dir, window = 10L)

  # Calling draw_blocks() opens ZERO draw-table Window Parquet files (lazy)
  tr_init <- trace_parquet_opens(
    moire:::draw_blocks(store, fields, merge_chains = FALSE)
  )
  groups <- tr_init$value
  window_opens <- grep(
    "/(sample_clones|clones|clone_founders|families|samples|run_scalars|populations|population_membership)/window-[0-9]+\\.parquet$",
    tr_init$files,
    value = TRUE
  )
  expect_length(window_opens, 0L)
  expect_length(groups, 2L)
  expect_length(groups[[1]], 3L)
  expect_length(groups[[2]], 3L)

  # Invoking one thunk opens ONLY that Window's Parquet files
  tr_w0 <- trace_parquet_opens(groups[[1]][[1]]())
  blk_w0 <- tr_w0$value
  expect_identical(attr(blk_w0, "chain"), 1L)
  expect_identical(attr(blk_w0, "window"), 0L)
  expect_identical(attr(blk_w0, "n_steps"), 5L)
  w0_files <- grep("/window-[0-9]+\\.parquet$", tr_w0$files, value = TRUE)
  expect_true(length(w0_files) > 0L)
  expect_true(all(grepl("chain-01/.*/window-000000\\.parquet$", w0_files)))

  # Concatenating all Window blocks reproduces fit_view() identically
  view <- moire:::fit_view(store, fields)
  for (c_idx in seq_along(groups)) {
    blks <- lapply(groups[[c_idx]], function(fn) fn())
    expect_equal(sum(vapply(blks, attr, integer(1), "n_steps")), 15L)

    cat_carried <- lapply(seq_along(sim$sample_ids), function(i) {
      unlist(lapply(blks, function(b) b$carried_clones[[i]]), recursive = FALSE)
    })
    expect_identical(cat_carried, view$chains[[c_idx]]$carried_clones)

    for (f in c("clone_founders", "clone_family", "clone_side",
                "clone_outcross", "clone_descent_share", "clone_parent_likeness")) {
      cat_f <- unlist(lapply(blks, `[[`, f), recursive = FALSE)
      expect_equal(cat_f, view$chains[[c_idx]][[f]], tolerance = 1e-12, info = f)
    }
    cat_coi <- lapply(seq_along(sim$sample_ids), function(i) {
      unlist(lapply(blks, function(b) b$coi[[i]]), use.names = FALSE)
    })
    expect_identical(cat_coi, view$chains[[c_idx]]$coi)
  }

  # merge_chains = TRUE yields 1 group with all 6 Windows in chain order
  merged <- moire:::draw_blocks(store, c("carried_clones"), merge_chains = TRUE)
  expect_length(merged, 1L)
  expect_length(merged[[1]], 6L)
  chains_seen <- vapply(merged[[1]], function(fn) attr(fn(), "chain"), integer(1))
  windows_seen <- vapply(merged[[1]], function(fn) attr(fn(), "window"), integer(1))
  expect_identical(chains_seen, c(1L, 1L, 1L, 2L, 2L, 2L))
  expect_identical(windows_seen, c(0L, 1L, 2L, 0L, 1L, 2L))
})

test_that("draw_blocks() handles empty-clone Windows without reading missing files and enforces stale-file guard", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_clone_data(num_samples = 8L, num_loci = 4L, num_alleles = 4L,
                          clone_families = FALSE, seed = 402L)
  fit <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    clone_sharing = TRUE,
    burnin = 10,
    samples_per_chain = 20,
    thin = 2,
    num_chains = 1,
    pt_chains = 1,
    verbose = FALSE,
    seed = 402L
  )

  # Window 0 (steps 1..5): populated; Window 1 (steps 6..10): 0 live clones
  n_loci <- length(sim$loci)
  n_samples <- length(sim$sample_ids)
  for (t in 6:10) {
    fit$chains[[1]]$clone_founders[[t]] <- matrix(integer(0), nrow = n_loci, ncol = 0L)
    for (i in seq_len(n_samples)) {
      fit$chains[[1]]$carried_clones[[i]][[t]] <- integer(0)
    }
  }

  out_dir <- tempfile("moire-stream-empty-win-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  store <- export_parquet(fit, out_dir, window = 10L)

  groups <- moire:::draw_blocks(store, c("carried_clones", "clone_founders"),
                                merge_chains = TRUE)
  expect_length(groups[[1]], 2L)

  # Window 1 has 0 rows in clone tables -> opens ZERO window parquet files!
  tr_w1 <- trace_parquet_opens(groups[[1]][[2]]())
  blk_w1 <- tr_w1$value
  expect_identical(attr(blk_w1, "n_steps"), 5L)
  expect_length(grep("/window-000001\\.parquet$", tr_w1$files), 0L)
  expect_identical(
    blk_w1$carried_clones,
    lapply(seq_len(n_samples), function(...) rep(list(integer(0)), 5L))
  )
  expect_identical(
    blk_w1$clone_founders,
    rep(list(matrix(integer(0), nrow = n_loci, ncol = 0L)), 5L)
  )

  # Stale-file guard: removing a Window 0 file listed with rows > 0 must error
  sc_w0 <- file.path(out_dir, "chain-01", "sample_clones", "window-000000.parquet")
  if (file.exists(sc_w0)) {
    unlink(sc_w0)
    expect_error(groups[[1]][[1]](), "missing")
  }
})

# Helper: count opens per sample_clones Window file from traced paths.
sample_clones_open_counts <- function(files) {
  sc_files <- grep("/sample_clones/window-[0-9]+\\.parquet$", files, value = TRUE)
  if (!length(sc_files)) {
    return(integer(0))
  }
  tab <- table(sc_files)
  stats::setNames(as.integer(tab), names(tab))
}

# Build a synthetic multi-Window exportable fit with controlled clones so we can
# test exact no-merge vs core-merge pass counts deterministically.
make_synthetic_clone_fit <- function(steps, n_samples, n_loci = 2L,
                                     clone_families = FALSE, seed = 410L) {
  n_steps <- length(steps)
  set.seed(seed)
  sim <- simulate_data(
    coi_rate = 2,
    num_samples = n_samples,
    epsilon_pos = 0.01,
    epsilon_neg = 0.1,
    locus_freq_alphas = replicate(n_loci, rep(1, 4L), simplify = FALSE)
  )
  run_args <- list(
    data = sim,
    is_missing = sim$is_missing,
    clone_sharing = TRUE,
    clone_families = clone_families,
    burnin = 5,
    samples_per_chain = n_steps,
    thin = 1,
    num_chains = 1,
    pt_chains = 1,
    verbose = FALSE,
    seed = seed
  )
  if (clone_families) {
    run_args$group_parents <- 0L
  }
  fit <- do.call(run_mcmc, run_args)
  carried <- lapply(seq_len(n_samples), function(i) {
    lapply(seq_len(n_steps), function(t) {
      held <- which(vapply(steps[[t]], function(cl) i %in% cl$carriers, logical(1)))
      as.integer(held)
    })
  })
  founders <- lapply(seq_len(n_steps), function(t) {
    nc <- length(steps[[t]])
    if (nc == 0L) {
      return(matrix(integer(0), nrow = n_loci, ncol = 0L))
    }
    mat <- matrix(1L, nrow = n_loci, ncol = nc)
    for (c in seq_len(nc)) {
      mat[, c] <- as.integer(steps[[t]][[c]]$founders)
    }
    mat
  })
  fit$chains[[1]]$carried_clones <- carried
  fit$chains[[1]]$clone_founders <- founders
  fit$chains[[1]]$coi <- lapply(seq_len(n_samples), function(...) rep(3L, n_steps))
  if (clone_families) {
    fit$chains[[1]]$clone_family <- lapply(seq_len(n_steps), function(t) {
      if (!length(steps[[t]])) integer(0)
      else vapply(steps[[t]], function(cl) as.integer(cl$family), integer(1))
    })
    # C++ stores group_drift as float32 (PARQUET_FLOAT); match that precision.
    fit$chains[[1]]$group_drift <- rep(moire:::round_to_float32(0.8), n_steps)
  }
  fit
}

test_that("streamed summarize_shared_clones() opens sample_clones <= 2x without merges, <= 3x with merges, and never holds two Windows", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  # 1. No-merge case: two disjoint shared clones across 12 steps (3 Windows of 4 steps)
  st_nomerge <- rep(list(list(
    list(carriers = 1:3, founders = c(1L, 2L)),
    list(carriers = 4:5, founders = c(3L, 1L))
  )), 12L)
  fit_nm <- make_synthetic_clone_fit(st_nomerge, n_samples = 6L, seed = 411L)
  dir_nm <- tempfile("moire-stream-nomerge-")
  on.exit(unlink(dir_nm, recursive = TRUE), add = TRUE)
  store_nm <- export_parquet(fit_nm, dir_nm, window = 4L)

  for (mc in c(TRUE, FALSE)) {
    tr <- trace_parquet_opens(summarize_shared_clones(store_nm, merge_chains = mc))
    counts <- sample_clones_open_counts(tr$files)
    expect_length(counts, 3L)
    expect_true(all(counts <= 2L),
                info = paste("no-merge opens:", paste(counts, collapse = ",")))
    expect_length(grep("/observations\\.parquet$", tr$files), 0L)
    expect_equal(tr$value, summarize_shared_clones(fit_nm, merge_chains = mc),
                 tolerance = 1e-12)
  }

  # Verify never holding two Windows' rows in memory at once via GC finalizer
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
  res_gc <- summarize_shared_clones(store_nm, merge_chains = TRUE)
  expect_identical(windows_loaded, 6L)
  expect_identical(max_live_before_next, 0L)
  expect_equal(res_gc, summarize_shared_clones(fit_nm, merge_chains = TRUE),
               tolerance = 1e-12)

  # 2. Zero-core case (no shared clones): at most 1 open per sample_clones Window
  st_nocore <- rep(list(list(
    list(carriers = 1L, founders = c(1L, 1L)),
    list(carriers = 2L, founders = c(2L, 2L))
  )), 12L)
  fit_nc <- make_synthetic_clone_fit(st_nocore, n_samples = 4L, seed = 412L)
  dir_nc <- tempfile("moire-stream-nocore-")
  on.exit(unlink(dir_nc, recursive = TRUE), add = TRUE)
  store_nc <- export_parquet(fit_nc, dir_nc, window = 4L)

  tr_nc <- trace_parquet_opens(summarize_shared_clones(store_nc))
  counts_nc <- sample_clones_open_counts(tr_nc$files)
  expect_length(counts_nc, 3L)
  expect_true(all(counts_nc <= 1L))
  expect_equal(tr_nc$value, summarize_shared_clones(fit_nc), tolerance = 1e-12)

  # 3. Core-merge case: {1,2,3} and {2,3,4} form two maximal cliques that match
  # the same shared clone in all 10 steps -> merge in targeted Pass 3 (<= 3 opens)
  st_merge <- c(
    rep(list(list(list(carriers = 1:4, founders = c(1L, 2L)))), 4L),
    rep(list(list(list(carriers = 2:4, founders = c(1L, 2L)))), 2L),
    rep(list(list(list(carriers = 1:3, founders = c(1L, 3L)))), 4L)
  )
  fit_mg <- make_synthetic_clone_fit(st_merge, n_samples = 5L, seed = 413L)
  dir_mg <- tempfile("moire-stream-merge-")
  on.exit(unlink(dir_mg, recursive = TRUE), add = TRUE)
  store_mg <- export_parquet(fit_mg, dir_mg, window = 4L)

  tr_mg <- trace_parquet_opens(summarize_shared_clones(store_mg))
  counts_mg <- sample_clones_open_counts(tr_mg$files)
  expect_length(counts_mg, 3L)
  expect_true(all(counts_mg == 3L),
              info = paste("merge opens:", paste(counts_mg, collapse = ",")))
  expect_equal(tr_mg$value, summarize_shared_clones(fit_mg), tolerance = 1e-12)
  expect_identical(tr_mg$value$clones$carriers, 4L)
  expect_equal(tr_mg$value$carriers$post_carriage, c(0.8, 1, 1, 0.6))

  # 4. Group-core merge case with clone_families = TRUE (<= 3 opens, exact parity)
  st_gmerge <- c(
    rep(list(list(
      list(carriers = 1:2, founders = c(1L, 1L), family = 1L),
      list(carriers = 3:4, founders = c(2L, 2L), family = 1L)
    )), 4L),
    rep(list(list(
      list(carriers = 2L, founders = c(1L, 1L), family = 1L),
      list(carriers = 3:4, founders = c(2L, 2L), family = 1L)
    )), 2L),
    rep(list(list(
      list(carriers = 1:2, founders = c(1L, 1L), family = 1L),
      list(carriers = 3L, founders = c(2L, 2L), family = 1L)
    )), 4L)
  )
  fit_gm <- make_synthetic_clone_fit(st_gmerge, n_samples = 5L,
                                     clone_families = TRUE, seed = 414L)
  dir_gm <- tempfile("moire-stream-gmerge-")
  on.exit(unlink(dir_gm, recursive = TRUE), add = TRUE)
  store_gm <- export_parquet(fit_gm, dir_gm, window = 4L)

  tr_gm <- trace_parquet_opens(summarize_shared_clones(store_gm))
  counts_gm <- sample_clones_open_counts(tr_gm$files)
  expect_length(counts_gm, 3L)
  expect_true(all(counts_gm <= 3L))
  expect_equal(tr_gm$value, summarize_shared_clones(fit_gm), tolerance = 1e-12)
})

test_that("streamed summarize_shared_clones() matches non-streamed fit across clone/family configurations", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  # Config A: K = 1 clone_families (group_parents = 0), 2 chains, multiple Windows
  sim_a <- store_clone_data(num_samples = 12L, num_loci = 5L, num_alleles = 5L,
                            clone_families = TRUE, seed = 420L)
  fit_a <- run_mcmc(
    sim_a, is_missing = sim_a$is_missing,
    clone_sharing = TRUE, clone_families = TRUE, group_parents = 0L,
    burnin = 30, samples_per_chain = 30, thin = 2, num_chains = 2, pt_chains = 1,
    verbose = FALSE, seed = 420L
  )
  dir_a <- tempfile("moire-stream-urn-")
  on.exit(unlink(dir_a, recursive = TRUE), add = TRUE)
  store_a <- export_parquet(fit_a, dir_a, window = 10L)
  expect_shared_clones_parity(fit_a, store_a)

  # Config B: K = 1 parent law (group_parents = 2) + descent_share + outcross + parent_sides
  fit_b <- run_mcmc(
    sim_a, is_missing = sim_a$is_missing,
    clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
    descent_share = TRUE, descent_share_beta = 1,
    outcross = TRUE, outcross_concentration = 1,
    parent_sides = TRUE,
    burnin = 30, samples_per_chain = 30, thin = 2, num_chains = 2, pt_chains = 1,
    verbose = FALSE, seed = 421L
  )
  dir_b <- tempfile("moire-stream-parent-")
  on.exit(unlink(dir_b, recursive = TRUE), add = TRUE)
  store_b <- export_parquet(fit_b, dir_b, window = 10L)
  expect_shared_clones_parity(fit_b, store_b)

  # Config C: Known sites (K = 2, fixed_labels = TRUE) + free_origin + parent law
  n_samp <- length(sim_a$sample_ids)
  site_labels <- setNames(rep(c("East", "West"), length.out = n_samp), sim_a$sample_ids)
  fit_c <- run_mcmc(
    sim_a, is_missing = sim_a$is_missing,
    population_labels = site_labels,
    clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
    descent_share = TRUE, descent_share_beta = 1,
    outcross = TRUE, outcross_concentration = 1,
    free_origin = TRUE, parent_sides = TRUE,
    burnin = 30, samples_per_chain = 30, thin = 2, num_chains = 2, pt_chains = 1,
    verbose = FALSE, seed = 422L
  )
  dir_c <- tempfile("moire-stream-sites-")
  on.exit(unlink(dir_c, recursive = TRUE), add = TRUE)
  store_c <- export_parquet(fit_c, dir_c, window = 10L)
  expect_shared_clones_parity(fit_c, store_c)

  # Config D: Unlabelled K = 2 + clone_families (exercises relabelling & family_populations)
  fit_d <- run_mcmc(
    sim_a, is_missing = sim_a$is_missing,
    num_populations = 2L,
    clone_sharing = TRUE, clone_families = TRUE, group_parents = 0L,
    burnin = 30, samples_per_chain = 30, thin = 2, num_chains = 2, pt_chains = 1,
    verbose = FALSE, seed = 423L
  )
  dir_d <- tempfile("moire-stream-k2fam-")
  on.exit(unlink(dir_d, recursive = TRUE), add = TRUE)
  store_d <- export_parquet(fit_d, dir_d, window = 10L)
  expect_shared_clones_parity(fit_d, store_d)

  # Config E: K = 2 unlabelled clone_sharing = TRUE (no clone_families, post_co_population)
  fit_e <- run_mcmc(
    sim_a, is_missing = sim_a$is_missing,
    num_populations = 2L,
    clone_sharing = TRUE,
    burnin = 30, samples_per_chain = 30, thin = 2, num_chains = 2, pt_chains = 1,
    verbose = FALSE, seed = 424L
  )
  dir_e <- tempfile("moire-stream-k2clone-")
  on.exit(unlink(dir_e, recursive = TRUE), add = TRUE)
  store_e <- export_parquet(fit_e, dir_e, window = 10L)
  expect_shared_clones_parity(fit_e, store_e)
})

test_that("streamed summarize_shared_clones() handles empty-clone Windows accurately in denominators", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  # 12 steps across 3 Windows of 4 steps: Window 1 (steps 5..8) has 0 live clones
  st <- c(
    rep(list(list(list(carriers = 1:3, founders = c(1L, 2L), family = 1L))), 4L),
    rep(list(list()), 4L),
    rep(list(list(list(carriers = 1:3, founders = c(1L, 2L), family = 1L))), 4L)
  )
  fit <- make_synthetic_clone_fit(st, n_samples = 5L, clone_families = TRUE, seed = 430L)
  dir <- tempfile("moire-stream-empty-denom-")
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  store <- export_parquet(fit, dir, window = 4L)

  # Confirm Window 1 omitted clone files
  expect_false(file.exists(file.path(dir, "chain-01", "sample_clones", "window-000001.parquet")))
  expect_false(file.exists(file.path(dir, "chain-01", "clones", "window-000001.parquet")))
  expect_false(file.exists(file.path(dir, "chain-01", "clone_founders", "window-000001.parquet")))

  tr <- trace_parquet_opens(summarize_shared_clones(store))
  counts <- sample_clones_open_counts(tr$files)
  expect_length(counts, 2L) # Only Window 0 and Window 2 opened!
  expect_true(all(counts <= 2L))

  res <- tr$value
  expect_equal(res, summarize_shared_clones(fit), tolerance = 1e-12)
  # Denominator is 12 steps (8 populated + 4 empty), so co-carriage = 8/12 = 2/3
  p12 <- res$pairs[res$pairs$sample_1 == "S1" & res$pairs$sample_2 == "S2", ]
  expect_equal(p12$post_co_carriage, 8 / 12, tolerance = 1e-12)
  expect_equal(res$clones$post_present, 8 / 12, tolerance = 1e-12)
  expect_identical(res$steps$step, seq_len(12L))
  expect_identical(res$steps$shared_clones, c(rep(1L, 4L), rep(0L, 4L), rep(1L, 4L)))
})

test_that("block helpers match fit results on draw_blocks() streams and handle multi-pair merges", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  # Two independent merging pairs of cores across 10 steps (3 Windows):
  # Clone A: {1,2,3} & {2,3,4} merge -> {1,2,3,4}
  # Clone B: {5,6,7} & {6,7,8} merge -> {5,6,7,8}
  st_two_merges <- c(
    rep(list(list(
      list(carriers = 1:4, founders = c(1L, 2L)),
      list(carriers = 5:8, founders = c(3L, 4L))
    )), 4L),
    rep(list(list(
      list(carriers = 2:4, founders = c(1L, 2L)),
      list(carriers = 6:8, founders = c(3L, 4L))
    )), 2L),
    rep(list(list(
      list(carriers = 1:3, founders = c(1L, 3L)),
      list(carriers = 5:7, founders = c(2L, 4L))
    )), 4L)
  )
  fit_tm <- make_synthetic_clone_fit(st_two_merges, n_samples = 8L, seed = 435L)
  dir_tm <- tempfile("moire-stream-twomerge-")
  on.exit(unlink(dir_tm, recursive = TRUE), add = TRUE)
  store_tm <- export_parquet(fit_tm, dir_tm, window = 4L)

  # Both disjoint merges resolve in a single targeted 3rd pass (3 opens per Window)
  tr_tm <- trace_parquet_opens(summarize_shared_clones(store_tm))
  counts_tm <- sample_clones_open_counts(tr_tm$files)
  expect_length(counts_tm, 3L)
  expect_true(all(counts_tm == 3L))
  expect_equal(tr_tm$value, summarize_shared_clones(fit_tm), tolerance = 1e-12)
  expect_identical(tr_tm$value$clones$carriers, c(4L, 4L))

  # Standalone helpers accept draw_blocks() streams directly
  blks <- moire:::draw_blocks(store_tm, c("carried_clones", "clone_founders"),
                              merge_chains = TRUE)[[1L]]
  expect_equal(
    moire:::co_carriage_matrix(blks, 8L),
    moire:::co_carriage_matrix(fit_tm$chains, 8L),
    tolerance = 1e-12
  )
  expect_equal(
    moire:::descent_matrices(blks, 8L, FALSE, moire:::kin_law(fit_tm), 0.3),
    moire:::descent_matrices(fit_tm$chains, 8L, FALSE, moire:::kin_law(fit_tm), 0.3),
    tolerance = 1e-12
  )
  expect_equal(
    moire:::clone_steps_table(blks, families = FALSE),
    moire:::clone_steps_table(fit_tm$chains, families = FALSE),
    tolerance = 1e-12
  )
  expect_equal(
    moire:::shared_clone_pairs(store_tm),
    moire:::shared_clone_pairs(fit_tm),
    tolerance = 1e-12
  )
  expect_equal(
    moire:::posterior_clones(blks, fit_tm$args$data$sample_ids,
                             fit_tm$args$data$loci, 0.5, FALSE, fit_tm$model),
    moire:::posterior_clones(fit_tm$chains, fit_tm$args$data$sample_ids,
                             fit_tm$args$data$loci, 0.5, FALSE, fit_tm$model),
    tolerance = 1e-12
  )
})

test_that("stream_population_membership handles in-progress multi-chain K > 1 store with a chain still in burn-in", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_clone_data(num_samples = 10L, num_loci = 4L, num_alleles = 4L,
                          clone_families = TRUE, seed = 440L)
  dir <- tempfile("moire-stream-partial-k2-")
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)

  run_mcmc(
    sim,
    is_missing = sim$is_missing,
    num_populations = 2,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 0L,
    burnin = 10,
    samples_per_chain = 20,
    thin = 2,
    window = 10,
    num_chains = 2,
    pt_chains = 1,
    output_dir = dir,
    verbose = FALSE,
    seed = 443L
  )

  # Remove all sampling Window markers from chain-02 (leaving burn-in Window 1 only)
  c2_markers <- moire:::closed_windows(file.path(dir, "chain-02"))
  for (m in c2_markers) {
    if (identical(m$phase, "sampling")) {
      unlink(file.path(dir, "chain-02", "_closed", moire:::store_window_stem(m$window)))
    }
  }
  unlink(file.path(dir, "relabel"), recursive = TRUE)

  store <- open_moire_store(dir)
  ids <- sim$sample_ids

  # Chains still in burn-in (0 sampling draws) are skipped by draw-chain
  # selection rather than producing NA rows for the empty chain.
  expect_message(
    mem <- moire:::stream_population_membership(store, ids, merge_chains = FALSE),
    "Skipping chain-02: no sampling draws yet \\(in burn-in\\)\\."
  )
  expect_identical(sort(unique(mem$chain)), 1L)
  expect_true(all(is.finite(mem$post_prob)))
  expect_true(all(!is.na(mem$modal)))

  expect_message(
    sc_multi <- summarize_shared_clones(store, merge_chains = FALSE, threshold = 0.05),
    "Skipping chain-02: no sampling draws yet \\(in burn-in\\)\\."
  )
  expect_true(nrow(sc_multi$families) > 0L)
  expect_true(all(sc_multi$families$chain == 1L))
  expect_true(all(is.finite(sc_multi$families$post_population)))
  expect_true(all(sc_multi$families$population %in% c(1L, 2L)))

  sc_c1 <- summarize_shared_clones(
    open_moire_store(file.path(dir, "chain-01")),
    merge_chains = TRUE,
    threshold = 0.05
  )
  expect_equal(
    sc_multi$families[, setdiff(names(sc_multi$families), "chain"), drop = FALSE],
    sc_c1$families,
    tolerance = 1e-12
  )
})

