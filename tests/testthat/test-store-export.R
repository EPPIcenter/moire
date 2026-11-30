test_that("export_parquet and open_moire_store match fit summaries for K=1 pt_chains=1", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_test_data(num_samples = 6L, num_loci = 3L, num_alleles = 4L)
  fit <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    burnin = 20,
    samples_per_chain = 40,
    thin = 2,
    num_chains = 2,
    pt_chains = 1,
    verbose = FALSE,
    seed = 42L
  )

  out_dir <- tempfile("moire-export-k1-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

  store_ret <- export_parquet(fit, out_dir, window = 16L)
  expect_s3_class(store_ret, "moire_store")

  store <- open_moire_store(out_dir)
  expect_s3_class(store, "moire_store")
  expect_equal(store$kind, "analysis")
  expect_false(isTRUE(store$analysis$resumable))

  # No checkpoints and no leftover in-flight files
  for (rd in store$run_dirs) {
    expect_false(file.exists(file.path(rd, "checkpoint.rds")))
    expect_false(file.exists(file.path(rd, "checkpoint-burn-in.rds")))
  }
  expect_equal(
    list.files(out_dir, pattern = "in-flight", recursive = TRUE, all.files = TRUE),
    character(0)
  )

  # Summary parity (merge_chains = TRUE and FALSE)
  expect_store_base_parity(fit, store)

  # Model parity including label_gibbs_interval
  expect_equal(moire:::fit_model(store), moire:::fit_model(fit))

  # store_data() parity including missing locus
  rebuilt <- moire:::store_data(store)
  expect_equal(rebuilt$sample_ids, fit$args$data$sample_ids)
  expect_equal(rebuilt$loci, fit$args$data$loci)
  expect_true(isTRUE(all.equal(rebuilt$data, fit$args$data$data, check.attributes = FALSE)))
  expect_equal(unname(rebuilt$is_missing), unname(fit$sampler_args$is_missing))

  # Rebuilt data produces the exact same input_sha256 as analysis.rds
  rebuilt_sha <- moire:::compute_store_input_sha256(
    rebuilt, moire:::fit_model(store), store$analysis$sampler_args
  )
  expect_identical(rebuilt_sha, store$analysis$input_sha256)

  # read_store_table() returns chain column for Analysis and respects phase/columns
  rs <- read_store_table(store, "run_scalars", phase = "sampling",
                         columns = c("iteration", "posterior"))
  expect_equal(names(rs), c("chain", "iteration", "posterior"))
  expect_equal(sort(unique(rs$chain)), c(1L, 2L))
  expect_equal(nrow(rs), 2L * 20L)
})

test_that("export_parquet and open_moire_store match fit summaries for K=1 pt_chains=3", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_test_data(num_samples = 6L, num_loci = 3L, num_alleles = 4L)
  fit <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    burnin = 20,
    samples_per_chain = 40,
    thin = 2,
    num_chains = 2,
    pt_chains = 3,
    verbose = FALSE,
    seed = 43L
  )

  out_dir <- tempfile("moire-export-pt3-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

  store <- export_parquet(fit, out_dir, window = 20L)
  expect_store_base_parity(fit, store)

  view <- moire:::fit_view(store, c("swap_acceptances", "swap_barriers",
                                    "temp_gradient", "label_schedule"))
  for (i in seq_along(fit$chains)) {
    expect_equal(view$chains[[i]]$swap_acceptances, fit$chains[[i]]$swap_acceptances,
                 tolerance = 1e-12)
    expect_equal(view$chains[[i]]$temp_gradient, fit$chains[[i]]$temp_gradient,
                 tolerance = 1e-12)
    expect_equal(length(view$chains[[i]]$label_schedule), 3L)
  }
})

test_that("export_parquet synthesizes all-zero relatedness when allow_relatedness = FALSE", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_test_data(num_samples = 6L, num_loci = 3L, num_alleles = 4L)
  fit <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    allow_relatedness = FALSE,
    burnin = 20,
    samples_per_chain = 40,
    thin = 2,
    num_chains = 2,
    verbose = FALSE,
    seed = 44L
  )

  out_dir <- tempfile("moire-export-ind-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

  store <- export_parquet(fit, out_dir, window = 20L)

  # samples table on disk omits relatedness
  samp_df <- read_store_table(store, "samples")
  expect_false("relatedness" %in% names(samp_df))

  # fit_view synthesizes all-zero relatedness and all summaries match
  expect_store_base_parity(fit, store)
})

test_that("export_parquet refuses a non-empty directory and writes nothing", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_test_data(num_samples = 4L, num_loci = 2L, num_alleles = 3L)
  fit <- run_mcmc(sim, burnin = 10, samples_per_chain = 10, verbose = FALSE, seed = 1L)

  dir <- tempfile("moire-nonempty-")
  dir.create(dir, recursive = TRUE)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  writeLines("keep", file.path(dir, "existing.txt"))

  expect_error(export_parquet(fit, dir), "not empty|non-empty|already")
  expect_equal(list.files(dir, all.files = TRUE, no.. = TRUE), "existing.txt")
})

test_that("print.moire_store shows chains, windows, and status without calling check_fit", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_test_data(num_samples = 4L, num_loci = 2L, num_alleles = 3L)
  fit <- run_mcmc(sim, burnin = 10, samples_per_chain = 20, num_chains = 2,
                  verbose = FALSE, seed = 2L)

  out_dir <- tempfile("moire-print-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  store <- export_parquet(fit, out_dir, window = 10L)

  check_fit_called <- FALSE
  testthat::local_mocked_bindings(
    check_fit = function(...) {
      check_fit_called <<- TRUE
      stop("check_fit must not be called by print.moire_store()")
    },
    .package = "moire"
  )

  out <- capture.output(ret <- print(store))
  expect_false(check_fit_called)
  expect_identical(ret, store)
  joined <- paste(out, collapse = "\n")
  expect_match(joined, "chain-01")
  expect_match(joined, "chain-02")
  expect_match(joined, "completed")
  expect_match(joined, "2")
})

test_that("open_moire_store supports a single Run inside or outside an Analysis", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_test_data(num_samples = 4L, num_loci = 2L, num_alleles = 3L)
  fit <- run_mcmc(sim, burnin = 10, samples_per_chain = 20, num_chains = 2,
                  verbose = FALSE, seed = 3L)

  out_dir <- tempfile("moire-run-open-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  export_parquet(fit, out_dir, window = 10L)

  # Single Run inside Analysis finds parent analysis.rds and summarises chain 1
  run_store <- open_moire_store(file.path(out_dir, "chain-01"))
  expect_equal(run_store$kind, "run")
  expect_false(is.null(run_store$analysis))
  rs <- read_store_table(run_store, "run_scalars")
  expect_false("chain" %in% names(rs))
  expect_equal(nrow(rs), 20L)
  coi_c1 <- summarize_coi(fit, merge_chains = FALSE)
  coi_c1 <- coi_c1[coi_c1$chain == 1L, setdiff(names(coi_c1), "chain")]
  rownames(coi_c1) <- NULL
  expect_equal(summarize_coi(run_store), coi_c1, tolerance = 1e-12)

  # Standalone Run (no analysis.rds in parent) opens for read_store_table/print
  # but refuses summaries naming analysis.rds
  solo_parent <- tempfile("moire-solo-")
  dir.create(solo_parent, recursive = TRUE)
  on.exit(unlink(solo_parent, recursive = TRUE), add = TRUE)
  file.copy(file.path(out_dir, "chain-01"), solo_parent, recursive = TRUE)
  solo <- open_moire_store(file.path(solo_parent, "chain-01"))
  expect_equal(solo$kind, "run")
  expect_null(solo$analysis)
  expect_equal(nrow(read_store_table(solo, "run_scalars")), 20L)
  expect_output(print(solo), "chain-01")
  expect_error(summarize_coi(solo), "analysis\\.rds")
})

test_that("export_parquet swaps attempted counts match live run_mcmc even/odd parity for pt_chains = 3 and odd samples", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  sim <- store_test_data(num_samples = 6L, num_loci = 3L, num_alleles = 4L, seed = 61L)

  cases <- list(
    list(burnin = 0L, samples = 1L, window = 1L, seed = 62L),
    list(burnin = 10L, samples = 11L, window = 5L, seed = 63L),
    list(burnin = 11L, samples = 9L, window = 3L, seed = 64L)
  )

  for (tc in cases) {
    fit <- run_mcmc(
      sim,
      is_missing = sim$is_missing,
      burnin = tc$burnin,
      samples_per_chain = tc$samples,
      thin = 1,
      num_chains = 1,
      pt_chains = 3,
      verbose = FALSE,
      seed = tc$seed
    )
    export_dir <- tempfile("moire-swap-export-")
    live_dir <- tempfile("moire-swap-live-")
    on.exit(unlink(c(export_dir, live_dir), recursive = TRUE), add = TRUE)

    st_exp <- export_parquet(fit, export_dir, window = tc$window)
    st_live <- run_mcmc(
      sim,
      is_missing = sim$is_missing,
      burnin = tc$burnin,
      samples_per_chain = tc$samples,
      thin = 1,
      window = tc$window,
      num_chains = 1,
      pt_chains = 3,
      output_dir = live_dir,
      verbose = FALSE,
      seed = tc$seed
    )

    sw_exp <- read_store_table(st_exp, "swaps", phase = "sampling")
    sw_live <- read_store_table(st_live, "swaps", phase = "sampling")

    exp_att <- tapply(sw_exp$attempted, sw_exp$temperature_pair, sum)
    live_att <- tapply(sw_live$attempted, sw_live$temperature_pair, sum)
    exp_acc <- tapply(sw_exp$accepted, sw_exp$temperature_pair, sum)

    expect_equal(exp_att, live_att, info = sprintf("burnin=%d samples=%d", tc$burnin, tc$samples))
    expect_true(all(exp_acc <= exp_att),
                info = sprintf("accepted <= attempted failed for burnin=%d samples=%d", tc$burnin, tc$samples))
  }
})
