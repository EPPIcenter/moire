# Every MH decision goes through Chain::mh_reject, which compares log u
# against the log ratio. The uniform is a float from 24 random bits, so it
# is exactly 0 about once in 2^24 draws; log u is then -inf, and a proposal
# of zero target (log ratio -inf, e.g. a COI below a kept latent
# genotype's size) must still be rejected. A fit of the full Namibia data
# accepted one and recorded a log-likelihood of -inf for two steps.

# Xoshiro256PlusPlus seeded with this draws 0 first (found by search).
zero_u_seed <- 5884661L

decision_args <- function() {
  set.seed(1)
  data <- moire::simulate_data(
    coi_rate = 2, num_samples = 3, epsilon_pos = 0.01, epsilon_neg = 0.1,
    locus_freq_alphas = list(rep(1, 3), rep(1, 3)), missingness = 0
  )
  probe_args(data, max_coi = 8)
}

test_that("a uniform of zero does not accept a proposal of zero target", {
  args <- decision_args()
  res <- moire:::mh_reject_probe(args, zero_u_seed, -Inf)
  expect_identical(res$u, 0)
  expect_true(res$reject)
})

test_that("a uniform of zero accepts any proposal of positive target", {
  args <- decision_args()
  for (r in c(-1e30, -50, 0)) {
    expect_false(moire:::mh_reject_probe(args, zero_u_seed, r)$reject)
  }
  expect_true(moire:::mh_reject_probe(args, zero_u_seed, NaN)$reject)
})
