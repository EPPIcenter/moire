# outcross (ADR-0017, step 8) against the exact posterior over the clone
# state (clone_slot_probe). The law's sum is in test-outcross-law.R; the
# longer run, a second seed and the setting with two partial levels are in
# data-raw/shared_clone_checks/outcross_exact.R.

# Three samples at one locus of three alleles, COI (2, 1, 1) with two clone
# slots: up to four clones, so that one related group can hold a member or
# a partial member beside an outcross of two, or an outcross of three. Two
# sites with distinct tables and free origins, so that an outcross's
# outsider, drawn from its outsider origin's table, and its mismatches,
# from that table and its group's origin's equally, need not be its
# group's table's draws. One partial level (share 1/2) at prior
# chance 2/3 and outcross_concentration 1/4, so that about 30% of the
# posterior is in states with an outcross; the outsider local rate at 0.2
# and every group's parent likeness at 0.4, as in test-descent-share.R.
outcross_exact_args <- function() {
  set.seed(1)
  data <- moire::simulate_data(
    coi_rate = 1, num_samples = 3, locus_freq_alphas = list(rep(1, 3)),
    epsilon_pos = 0.01, epsilon_neg = 0.1
  )
  probe_args(data,
    clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 2L,
    population_labels = setNames(c(1L, 1L, 2L), data$sample_ids),
    group_parents = 2L, free_origin = TRUE,
    site_freqs = list(list(c(0.7, 0.2, 0.1)), list(c(0.1, 0.2, 0.7))),
    descent_share = TRUE, descent_share_levels = 1L,
    descent_share_alpha = 2, descent_share_beta = 1,
    outcross = TRUE, outcross_concentration = 0.25,
    outsider_local_alpha = 1, outsider_local_beta = 4,
    # Every side at * (the law before sides): test-clone-slot-conditional-sides.R
    # enumerates them.
    parent_sides = FALSE
  )
}

outcross_chisq_p <- function(prob, count) {
  expected <- prob * sum(count)
  big <- expected >= 5
  obs <- c(count[big], if (any(!big)) sum(count[!big]))
  ex <- c(expected[big], if (any(!big)) sum(expected[!big]))
  stats::pchisq(sum((obs - ex)^2 / ex), length(obs) - 1, lower.tail = FALSE)
}

# The enumeration scores each state from the definition: every partition
# of each group's partial members into blocks, the blocks' Chinese
# restaurant process, an outcross's clones by the law with their levels
# unread (a share of NaN) and a partial member alone by its level. So the
# joint (joint_spread, float rounding of about 1e-6 with or without
# outcrosses) checks the chain's prior and founder terms, and the counts
# check each move: the family step's options of joining a block, being a
# partial member alone or a member; the founders' step through an
# outcross; the slot move leaving an outcross clone carried once; and the
# split-merge and kin moves leaving partial members be. Three statistics
# each: every state; states pooled by their clones in outcrosses; and the
# states where a group holds an outcross beside another clone, the rest
# pooled. Planted errors, each caught by at least one move at p < 1e-6
# (z of the share of draws in outcross states, or the p-value): the
# family step without theta / (theta + n) for a partial member alone (z
# -64) or without the block's size for joining it (z -11); the slot move
# not leaving an outcross clone carried once (z -213, and states outside
# the enumeration); the founders' step passing outcross ids of 0 for the
# other clones of a group with an outcross (founders and sweep, last
# statistic, p 8e-9).
#
# The outcross exchange ("outcross", and within "sweep") turns a group of
# two or more members into an outcross of another group and back: 4% of the
# mass is in states it may absorb from and 8% in states it may release
# from. A fourth statistic pools the states by the exchange's choices (the
# groups it may absorb and the outcrosses it may release), where a ratio
# that leaves out their number is seen. Planted errors in the exchange,
# each caught by the outcross move alone at 300,000 draws: the number of
# choices left out (p 3e-15 on that statistic), the sum over the groups
# an absorb may join left out (p 0 over every state), the blocks' Chinese
# restaurant process term left out of the ratio (p 3e-84), and the levels'
# draw left out of it (p 0, at two partial levels in
# data-raw/shared_clone_checks/outcross_exact.R; at one level it is 0).
test_that("the clone moves keep the posterior with outcrosses", {
  moves <- c("slots", "founders", "families", "split_merge", "kin", "outcross", "sweep")
  res <- moire:::clone_slot_probe(outcross_exact_args(),
    coi = c(2L, 1L, 1L), z = c(0L, 0L, 1L),
    latent = list(list(c(0L, 1L)), list(0L), list(1L)),
    rho = 0.9, gamma = 3, eta = 0.2, draws = 150000L, move = moves, xi = 0.6
  )
  expect_gt(length(res$key), 100000L)
  expect_lt(res$joint_spread, 2e-6)
  crossed <- res$outcross_clones
  # The mass in states with an outcross, of three, and beside another
  # clone: 0.296, 0.042 and 0.080.
  expect_gt(sum(res$prob[crossed > 0]), 0.25)
  expect_gt(sum(res$prob[crossed >= 3]), 0.03)
  expect_gt(sum(res$prob[res$outcross_beside == 1]), 0.05)
  expect_gt(sum(res$prob[res$absorbable > 0]), 0.03)
  choices <- paste(res$absorbable, res$releasable)
  beside <- ifelse(res$outcross_beside == 1, seq_along(res$key), 0L)
  # Both directions of the exchange accepted, alone and in the sweep.
  for (move in c("outcross", "sweep")) {
    ex <- res$exchange[[move]]
    expect_gt(ex[["absorb_accept"]], 2000L, label = move)
    expect_gt(ex[["release_accept"]], 2000L, label = move)
  }
  for (move in moves) {
    count <- res$count[[move]]
    expect_lt(res$drift[[move]], 1e-3, label = move)
    expect_identical(res$outside[[move]], 0L, label = move)
    # The kin move changes the state least: 10,133 times in 150,000 draws
    # before a clone's strain held a lineage of its own (ADR-0014, amended
    # 2026-11-29), 7,660 after, where sample 1's two clones fix both its
    # lineages.
    floor <- switch(move, outcross = 4000L, kin = 5000L, 10000L)
    expect_gt(res$moved[[move]], floor, label = move)
    expect_gt(outcross_chisq_p(as.vector(tapply(res$prob, choices, sum)),
                               as.vector(tapply(count, choices, sum))),
              1e-4, label = move)
    expect_gt(outcross_chisq_p(res$prob, count), 1e-4, label = move)
    expect_gt(outcross_chisq_p(as.vector(tapply(res$prob, crossed, sum)),
                               as.vector(tapply(count, crossed, sum))),
              1e-4, label = move)
    expect_gt(outcross_chisq_p(as.vector(tapply(res$prob, beside, sum)),
                               as.vector(tapply(count, beside, sum))),
              1e-4, label = move)
  }
})
