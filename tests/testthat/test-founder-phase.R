# The founder-phase move (src/founder_phase.cpp): two clones carried by one
# sample exchange their founders at a locus, a Gibbs step over the two
# states. Here the move alone against the exact posterior over the clone
# state (clone_slot_probe), from draws of it: a kernel that keeps the
# posterior leaves the draws' distribution as it is. Sample 1 carries two
# strains that differ at both loci, and samples 2 and 3 one of each, so
# that its clones are often shared with them or grouped with theirs, and
# their phase is read.
#
# Planted errors, each over these draws: the probability inverted failed
# every scenario at p 0; the clones' other carriers' terms dropped, every
# scenario at p 0; the groups' founder prior dropped, the sides and descent
# scenarios at p 0 and 1e-149; a group holding both clones counted twice,
# the descent scenario at p 1e-106 (with sides it changes little: two
# members of one group at one side exchange at no change in its prior).

phase_probe <- function(draws, ..., probe = list()) {
  set.seed(1)
  data <- moire::simulate_data(
    coi_rate = 1, num_samples = 3, locus_freq_alphas = list(rep(1, 2), rep(1, 2)),
    epsilon_pos = 0.01, epsilon_neg = 0.1
  )
  args <- probe_args(data, clone_sharing = TRUE, max_shared_clones = 2L, ...)
  res <- do.call(moire:::clone_slot_probe, c(list(args,
    coi = c(2L, 1L, 1L), z = c(0L, 0L, 0L),
    latent = list(list(c(0L, 1L), c(0L, 1L)), list(0L, 0L), list(1L, 1L)),
    rho = 0.9, gamma = 3, eta = 0.1, draws = draws, move = "phase"
  ), probe))
  expect_lt(res$joint_spread, 1e-3)
  expect_lt(res$drift, 1e-3)
  expect_identical(res$outside, 0L)
  expect_gt(res$moved, draws / 20)
  expect_gt(slot_probe_p_value(res), 1e-4)
  res
}

test_that("the founder-phase move keeps the clone posterior without groups", {
  phase_probe(30000L)
})

test_that("the founder-phase move keeps the clone posterior with sides", {
  res <- phase_probe(100000L,
    clone_families = TRUE, group_parents = 2L, descent_share = FALSE,
    probe = list(xi = 0.6, member_side = 0.5)
  )
  sided <- lengths(regmatches(res$key, gregexpr("s[12]", res$key)))
  expect_gt(sum(res$prob[sided > 0]), 0.2)
})

# A carrier missing a locus has no term there: slot_probe_data()'s third
# sample misses the second locus, where the first sample's strains
# differ. Scoring that locus for it failed this at p 4e-8 and 2e-6 over
# 40,000 draws on two seeds.
test_that("the founder-phase move skips a carrier's missing locus", {
  args <- probe_args(slot_probe_data(), clone_sharing = TRUE, max_shared_clones = 2L)
  res <- moire:::clone_slot_probe(args,
    coi = c(2L, 1L, 1L), z = c(0L, 0L, 0L),
    latent = list(list(0L, c(0L, 1L)), list(0L, 1L), list(1L, 2L)),
    rho = 0.9, gamma = 3, eta = 0.1, draws = 100000L, move = "phase"
  )
  expect_lt(res$joint_spread, 1e-3)
  expect_lt(res$drift, 1e-3)
  expect_identical(res$outside, 0L)
  expect_gt(res$moved, 2000L)
  expect_gt(slot_probe_p_value(res), 1e-4)
})

# A high joining rate, so that sample 1's two clones are often in one
# group, at different levels.
test_that("the founder-phase move keeps the clone posterior with descent shares", {
  res <- phase_probe(100000L,
    clone_families = TRUE, group_parents = 2L, descent_share = TRUE,
    descent_share_levels = 1L, descent_share_alpha = 1, descent_share_beta = 1,
    parent_sides = FALSE, probe = list(xi = 0.9)
  )
  partial <- lengths(regmatches(res$key, gregexpr("~[1-9]", res$key)))
  expect_gt(sum(res$prob[partial > 0]), 0.2)
})
