# The clone moves against the exact posterior over the clone state with
# each related group's parent likeness (src/chain_probe.cpp,
# clone_slot_probe), on test-clone-slot-conditional.R's scenario with
# clone families; split from it to keep each file's time down.

# With two parents (group_parents = 2) each group's parent likeness h
# enters every move that weighs a group's clones (parent law, second
# version, (c)). Here h's prior is two points, 0.15 and 0.8 at 0.3 and 0.7,
# which the probe enumerates for each group of two or more clones (a group
# of one does not read it, so its prior sums out): the moves meet groups
# of either h, the family step, the slot move's new clone and the clone
# split-merge make groups whose h is drawn from that prior, and the
# likeness move draws each group's h from its conditional over the
# points. Planted errors (data-raw/shared_clone_checks/
# parent_likeness_planted.sh, run by parent_likeness_exact.R on this
# scenario at these draws): every group's predictive at h = 0 (slots,
# founders, families: p below 1e-300), the clone split-merge's new group
# without h's prior density (p 1e-12), the family step's new group at a
# fixed h (p below 1e-300) and the likeness move without h's prior (p
# below 1e-300). The kin births' densities show only in the `descent`
# setting there, at a lower fill rate and more draws.
test_that("the clone moves keep the clone posterior with a group's parent likeness", {
  args <- probe_args(slot_probe_data(),
    clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 2L,
    group_parents = 2L, descent_share = FALSE,
    # Every side at * (the law before sides): test-clone-slot-conditional-sides.R
    # enumerates them.
    parent_sides = FALSE
  )
  moves <- c("slots", "founders", "families", "split_merge", "likeness", "all")
  res <- moire:::clone_slot_probe(args,
    coi = c(2L, 1L, 1L), z = c(0L, 0L, 0L),
    latent = list(list(0L, c(0L, 1L)), list(0L, 1L), list(1L, 2L)),
    rho = 0.9, gamma = 3, eta = 0.1, draws = 40000L, move = moves,
    xi = 0.6, likeness = c(0.15, 0.8), likeness_prior = c(0.3, 0.7)
  )
  # States differing only in a group's h, and weight on both points.
  expect_gt(length(res$key), length(unique(gsub("h[0-9]", "", res$key))))
  at_high <- grepl("h1", res$key)
  expect_gt(sum(res$prob[at_high]), 0.1)
  expect_gt(sum(res$prob[grepl("h0", res$key)]), 0.05)
  expect_lt(res$joint_spread, 1e-3)
  for (move in moves) {
    one <- list(prob = res$prob, count = res$count[[move]])
    expect_lt(res$drift[[move]], 1e-3, label = move)
    expect_identical(res$outside[[move]], 0L, label = move)
    expect_gt(slot_probe_p_value(one), 1e-4, label = move)
    # Pooled by whether a group has h at the high point.
    high <- sum(res$prob[at_high])
    z <- (sum(one$count[at_high]) - high * sum(one$count)) /
      sqrt(high * (1 - high) * sum(one$count))
    expect_lt(abs(z), 4, label = move)
  }
})
