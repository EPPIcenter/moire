missing_data <- function() {
  set.seed(1)
  moire::simulate_data(
    coi_rate = 2,
    num_samples = 6,
    epsilon_pos = 0.01,
    epsilon_neg = 0.1,
    locus_freq_alphas = list(rep(1, 3), rep(1, 3), rep(1, 3)),
    missingness = 0.3
  )
}

run_missing <- function(data, ...) {
  moire::run_mcmc(
    data, ...,
    verbose = FALSE, burnin = 5, samples_per_chain = 5,
    adapt_temp = FALSE, max_coi = 8, seed = 3L
  )
}

test_that("run_mcmc takes is_missing from the data when it is not given", {
  data <- missing_data()
  expect_true(any(data$is_missing))

  implicit <- run_missing(data)
  explicit <- run_missing(data, is_missing = data$is_missing)
  expect_identical(implicit$args$is_missing, data$is_missing)
  expect_identical(implicit$chains[[1]]$coi, explicit$chains[[1]]$coi)
  expect_identical(
    implicit$chains[[1]]$llik_sample, explicit$chains[[1]]$llik_sample
  )
})

test_that("an explicit is_missing overrides the data's", {
  data <- missing_data()
  none <- run_missing(data, is_missing = FALSE)
  expect_identical(dim(none$args$is_missing), dim(data$is_missing))
  expect_false(any(none$args$is_missing))

  all_missing <- data$is_missing
  all_missing[] <- TRUE
  res <- run_missing(data, is_missing = all_missing)
  expect_true(all(res$args$is_missing))
})

test_that("data without is_missing treats every observation as present", {
  data <- missing_data()
  data$is_missing <- NULL
  res <- run_missing(data)
  expect_identical(dim(res$args$is_missing), c(length(data$loci), length(data$sample_ids)))
  expect_false(any(res$args$is_missing))
})

test_that("an is_missing matrix of the wrong shape is rejected", {
  data <- missing_data()
  expect_error(
    run_missing(data, is_missing = t(data$is_missing)),
    "is_missing"
  )
})
