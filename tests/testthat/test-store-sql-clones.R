# The DuckDB summaries of relatedness and effective COI on a clone-sharing
# store agree with the in-memory fit. Under clone sharing a sample's reported
# relatedness counts only the strains that are not clones, (m - b) r / (m - 1)
# with b = max(1, clones carried), and its effective COI is
# b + (m - b)(1 - r) (ADR-0014, amended 2026-11-29); the raw `relatedness`
# column is r alone.

test_that("SQL relatedness and effective COI on a clone-sharing store match the fit", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")
  skip_if_not_installed("DBI")
  skip_if_not_installed("duckdb")

  sim <- store_clone_data(num_samples = 10L, num_loci = 4L, num_alleles = 4L,
                          clone_families = FALSE, seed = 311L)
  fit <- run_mcmc(
    sim,
    is_missing = sim$is_missing,
    clone_sharing = TRUE,
    burnin = 30,
    samples_per_chain = 40,
    thin = 2,
    num_chains = 2,
    pt_chains = 1,
    verbose = FALSE,
    seed = 311L
  )
  out_dir <- tempfile("moire-sql-clones-")
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  store <- export_parquet(fit, out_dir, window = 16L)

  # The test has teeth only if some polyclonal draw carries a clone, so that
  # the reported relatedness differs from r.
  carried <- unlist(lapply(fit$chains, function(ch) {
    unlist(lapply(seq_along(ch$coi), function(s) {
      n <- lengths(ch$carried_clones[[s]])
      n[ch$coi[[s]] > 1]
    }))
  }))
  expect_gt(sum(carried > 1), 0)

  for (f in list(summarize_relatedness, summarize_effective_coi)) {
    for (mc in c(TRUE, FALSE)) {
      want <- f(fit, merge_chains = mc)
      sql <- local({
        local_store_sql(TRUE)
        f(store, merge_chains = mc)
      })
      r_path <- local({
        local_store_sql(FALSE)
        f(store, merge_chains = mc)
      })
      expect_equal(sql, want, tolerance = 1e-6)
      expect_equal(r_path, want, tolerance = 1e-6)
    }
  }
})
