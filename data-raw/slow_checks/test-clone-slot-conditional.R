# Moved from tests/testthat/test-clone-slot-conditional.R (formerly under make test-slow): run
# with data-raw/slow_checks/run.R from the package root.

# Pearson's statistic against the enumerated probabilities, the states
# expected fewer than 5 times pooled.
slot_probe_p_value <- function(res) {
  expected <- res$prob * sum(res$count)
  big <- expected >= 5
  obs <- c(res$count[big], sum(res$count[!big]))
  ex <- c(expected[big], sum(expected[!big]))
  stat <- sum((obs - ex)^2 / ex)
  stats::pchisq(stat, length(obs) - 1, lower.tail = FALSE)
}

# The family concentration grows with the clones, (n - 1)(1 - xi) / xi, so
# the partition's prior is not the Chinese restaurant process's sequential
# one: a clone entering the family process changes the weight of the
# partition already there. Here three samples of two strains each share a
# different clone pairwise, putting weight on three shared clones. Under
# the star this went red (p about 1e-22) on a clone's entry weighted at a
# fixed delta(n + 1), and on the family step using delta(n + 1) for
# delta(n). The new clone's Ewens ratio is in make test through the
# carried-once scenario below, so this runs under make test-slow.
test_that("the clone moves keep the clone posterior as shared clones enter the family process", {
  set.seed(1)
  data <- moire::simulate_data(
    coi_rate = 1, num_samples = 3, locus_freq_alphas = list(rep(1, 3)),
    epsilon_pos = 0.01, epsilon_neg = 0.1
  )
  args <- probe_args(data,
    clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 2L
  )
  # The slot move's error is in the few transitions into three shared
  # clones, so it takes more draws to see.
  draws <- c(slots = 120000L, families = 40000L, split_merge = 40000L, all = 40000L)
  for (move in names(draws)) {
    res <- moire:::clone_slot_probe(args,
      coi = c(2L, 2L, 2L), z = c(0L, 0L, 0L),
      latent = list(list(c(0L, 1L)), list(c(0L, 2L)), list(c(1L, 2L))),
      rho = 0.95, gamma = 2, eta = 0.05, draws = draws[[move]], move = move,
      xi = 0.6
    )
    families <- sub(".*\\|", "", res$key)
    shared <- lengths(regmatches(families, gregexpr("\\+", families)))
    expect_gt(sum(res$prob[shared == 3L]), 0.05)
    expect_lt(res$joint_spread, 1e-3)
    expect_identical(res$outside, 0L)
    expect_gt(slot_probe_p_value(res), 1e-4)
  }
})
