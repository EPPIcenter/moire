# A two-sample, two-chain fit built by hand: relatedness is only defined for
# draws with more than one strain, so those are the draws summarised.
relatedness_fit <- function(co_transmitting = NULL) {
  chain <- list(
    coi = list(c(1, 2, 3), c(2, 2, 1)),
    relatedness = list(c(0.9, 0.2, 0.4), c(0.1, 0.3, 0.8))
  )
  chain$co_transmitting <- co_transmitting
  list(
    chains = list(chain, chain),
    args = list(data = list(sample_ids = c("a", "b")))
  )
}

test_that("relatedness summarises only draws with more than one strain", {
  res <- moire::summarize_relatedness(relatedness_fit())
  expect_equal(res$post_relatedness_mean, c(0.3, 0.2))
})

test_that("per-chain relatedness matches the pooled summary for identical chains", {
  fit <- relatedness_fit()
  pooled <- moire::summarize_relatedness(fit)
  per_chain <- moire::summarize_relatedness(fit, merge_chains = FALSE)
  expect_equal(per_chain$chain, c(1L, 1L, 2L, 2L))
  expect_equal(per_chain$post_relatedness_mean, rep(pooled$post_relatedness_mean, 2))
  expect_equal(per_chain$post_relatedness_med, rep(pooled$post_relatedness_med, 2))
})

test_that("under co-transmission the strain count, not inoculations, decides", {
  # Sample a's first draw has one inoculation that co-transmitted: two strains.
  fit <- relatedness_fit(co_transmitting = list(c(1, 0, 0), c(0, 0, 0)))
  res <- moire::summarize_relatedness(fit)
  expect_equal(res$post_relatedness_mean, c(1.5 / 3, 0.2))
})
