# Moved from tests/testthat/test-site-labels.R (formerly under make test-slow): run
# with data-raw/slow_checks/run.R from the package root.

# Recovery on uneven sites: data-raw/site_labels/site_recovery.R, at a size
# where the drift estimates mean something.
test_that("known sites recover their drift and the ancestral table", {
  lib <- file.path("data-raw", "site_labels", "site_recovery_lib.R")
  skip_if_not(file.exists(lib), "needs the source tree's data-raw/")
  source(lib, local = TRUE)
  res <- site_recovery(seed = 1, burnin = 1500, samples = 1000)
  # The large site's drift interval holds its truth, and so do at least
  # three of the four (over seeds 1 to 5, 19 of 20 did).
  covered <- res$drift$lower <= res$drift$truth & res$drift$truth <= res$drift$upper
  expect_true(covered[which.max(res$drift$samples)])
  expect_gte(sum(covered), 3)
  # The ancestral table is nearer the truth than the pooled sample
  # frequencies, which the large site dominates.
  expect_lt(res$ancestral_error[["fit"]], res$ancestral_error[["pooled"]])
  expect_lt(res$ancestral_error[["fit"]], res$ancestral_error[["large_site"]])
})
