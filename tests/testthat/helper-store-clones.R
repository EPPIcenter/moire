# Reusable fixtures and assertions for clone/family/founders/latent_genotypes
# Run store tests. Kept separate from helper-store.R while Ticket 09 runs in
# parallel.

store_clone_data <- function(num_samples = 12L, num_loci = 5L, num_alleles = 5L,
                             clone_families = FALSE, missing_cell = c(1L, 1L),
                             seed = 201L) {
  set.seed(seed)
  sim <- simulate_data(
    coi_rate = 2,
    num_samples = num_samples,
    epsilon_pos = 0.01,
    epsilon_neg = 0.1,
    locus_freq_alphas = replicate(num_loci, rep(1, num_alleles), simplify = FALSE),
    clone_sharing_fraction = 0.8,
    clone_concentration = 2,
    clone_families = clone_families,
    group_drift = if (clone_families) 0.6 else 0.5,
    family_joining_rate = if (clone_families) 2 / 3 else 0.5
  )
  if (!is.null(missing_cell)) {
    sim$is_missing[missing_cell[1], missing_cell[2]] <- TRUE
  }
  sim
}

expect_shared_clones_parity <- function(fit, store, tol = 1e-12) {
  for (mc in c(TRUE, FALSE)) {
    sc_fit <- summarize_shared_clones(fit, merge_chains = mc)
    sc_store <- summarize_shared_clones(store, merge_chains = mc)
    expect_equal(names(sc_store), names(sc_fit))
    for (nm in names(sc_fit)) {
      expect_equal(
        sc_store[[nm]],
        sc_fit[[nm]],
        tolerance = tol,
        info = sprintf("summarize_shared_clones$%s (merge_chains = %s)", nm, mc)
      )
    }
  }
}

expect_kin_rates_parity <- function(fit, store, sites, coordinates,
                                    distance_breaks = c(0, 2, Inf),
                                    tol = 1e-12) {
  for (mc in c(TRUE, FALSE)) {
    expect_equal(
      summarize_kin_rates(store, coordinates = coordinates,
                          distance_breaks = distance_breaks, sites = sites,
                          merge_chains = mc),
      summarize_kin_rates(fit, coordinates = coordinates,
                          distance_breaks = distance_breaks, sites = sites,
                          merge_chains = mc),
      tolerance = tol,
      info = sprintf("summarize_kin_rates dist+sites (merge_chains = %s)", mc)
    )
    expect_equal(
      summarize_kin_rates(store, sites = sites, site_pairs = TRUE,
                          merge_chains = mc),
      summarize_kin_rates(fit, sites = sites, site_pairs = TRUE,
                          merge_chains = mc),
      tolerance = tol,
      info = sprintf("summarize_kin_rates site_pairs (merge_chains = %s)", mc)
    )
  }
}

expect_founders_list_int32_interop <- function(store_dir) {
  skip_if_not_installed("nanoparquet")
  cf_files <- sort(list.files(
    store_dir,
    pattern = "window-[0-9]+\\.parquet$",
    recursive = TRUE,
    full.names = TRUE
  ))
  cf_files <- cf_files[basename(dirname(cf_files)) == "clone_founders"]
  expect_true(length(cf_files) > 0L)

  has_arrow <- requireNamespace("arrow", quietly = TRUE)
  has_duckdb <- requireNamespace("DBI", quietly = TRUE) &&
    requireNamespace("duckdb", quietly = TRUE)

  con <- NULL
  if (has_duckdb) {
    con <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE))
    on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)
  }

  for (f in cf_files) {
    np <- nanoparquet::read_parquet(f)
    np_list <- unclass(np$founders)
    expect_true(is.list(np_list))
    expect_true(all(vapply(np_list, is.integer, logical(1))))

    if (has_arrow) {
      ar <- arrow::read_parquet(f)
      ar_list <- as.list(ar$founders)
      expect_true(all(vapply(ar_list, is.integer, logical(1))))
      expect_identical(ar_list, np_list)
    }
    if (has_duckdb) {
      q <- sprintf("SELECT founders FROM read_parquet('%s')", gsub("'", "''", f, fixed = TRUE))
      dk <- DBI::dbGetQuery(con, q)
      dk_list <- unclass(dk$founders)
      expect_true(is.list(dk_list))
      expect_true(all(vapply(dk_list, is.integer, logical(1))))
      expect_identical(dk_list, np_list)
    }
  }
}
