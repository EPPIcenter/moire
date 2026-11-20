# descent_share (ADR-0017, step 6): each clone of a related group at a
# member's share or a partial member's. The parents' sum with shares is in
# test-parent-law.R, the cached state in test-move-state.R and
# test-site-field.R, and the Geweke checks in
# data-raw/shared_clone_checks/geweke.R (DESCENT_SHARE=true) and
# data-raw/site_field/geweke.R (descent).

descent_probe_data <- function() {
  set.seed(1)
  moire::simulate_data(
    coi_rate = 1, num_samples = 3, locus_freq_alphas = list(rep(1, 3)),
    epsilon_pos = 0.01, epsilon_neg = 0.1
  )
}

# Two sites with distinct tables and free origins, so that a partial
# member's other alleles, drawn from its outsider origin's table, need not
# be its group's origin's; one partial level (share 1/2), as likely as a
# member's. The outsider local rate held at 0.2 (its prior mean): at a
# half with two sites every outsider origin's prior is a half, and a move
# that leaves that prior out of its weights or its ratio goes unseen.
# Every group's parent likeness is held at 0.4 (clone_slot_probe's
# default), so that the law mixes both readings of the parents in every
# move; data-raw/shared_clone_checks/parent_likeness_exact.R runs this
# setting with h on two points.
descent_probe_args <- function(data, levels = 1L) {
  probe_args(data,
    clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 2L,
    population_labels = setNames(c(1L, 1L, 2L), data$sample_ids),
    group_parents = 2L, free_origin = TRUE,
    site_freqs = list(list(c(0.7, 0.2, 0.1)), list(c(0.1, 0.2, 0.7))),
    descent_share = TRUE, descent_share_levels = levels,
    descent_share_alpha = 1, descent_share_beta = 1,
    outsider_local_alpha = 1, outsider_local_beta = 4,
    # Every side at * (the law before sides): test-clone-slot-conditional-sides.R
    # enumerates them.
    parent_sides = FALSE
  )
}

descent_chisq_p <- function(prob, count) {
  expected <- prob * sum(count)
  big <- expected >= 5
  obs <- c(count[big], if (any(!big)) sum(count[!big]))
  ex <- c(expected[big], if (any(!big)) sum(expected[!big]))
  stats::pchisq(sum((obs - ex)^2 / ex), length(obs) - 1, lower.tail = FALSE)
}

# The clone moves against the exact posterior over the clone state with
# every clone's level, outsider origin and every group's origin enumerated
# (clone_slot_probe). The enumeration scores each state from the model's
# definition: a member's other alleles from its group's origin's table, a
# partial member's from its outsider origin's, alone in its group too, and
# each outsider origin's prior given its group's origin (parent law,
# second version). So it checks the chain's joint (joint_spread) and every
# way a move weighs groups against each other: the level and outsider
# origin summed out in the family step and for the slot move's new clone,
# a group of one's level from its founders, the founders' step at a share,
# the outsider origins' step, and the split-merge taking members only.
test_that("the clone moves keep the posterior with descent shares", {
  data <- descent_probe_data()
  moves <- c("slots", "founders", "families", "split_merge", "outsiders", "status", "all")
  res <- moire:::clone_slot_probe(descent_probe_args(data),
    coi = c(2L, 1L, 1L), z = c(0L, 0L, 1L),
    latent = list(list(c(0L, 1L)), list(0L), list(1L)),
    rho = 0.9, gamma = 3, eta = 0.2, draws = 30000L, move = moves, xi = 0.6
  )
  expect_lt(res$joint_spread, 1e-3)
  # The states pooled by how many clones are partial members, and by how
  # many of those have their group's origin as outsider origin (the key
  # holds "@origin~level^outsider" for each partial member).
  partial <- lengths(regmatches(res$key, gregexpr("~[1-9]", res$key)))
  local <- vapply(regmatches(res$key, gregexpr("@[0-9]+~[1-9]\\^[0-9]+", res$key)),
                  function(parts) {
                    sum(vapply(strsplit(sub("^@", "", parts), "~[1-9]\\^"),
                               function(x) x[1] == x[2], logical(1)))
                  }, numeric(1))
  expect_gt(sum(res$prob[partial > 0]), 0.5)
  expect_gt(sum(res$prob[partial > local]), 0.1)
  for (move in moves) {
    count <- res$count[[move]]
    expect_lt(res$drift[[move]], 1e-3, label = move)
    expect_identical(res$outside[[move]], 0L, label = move)
    expect_gt(res$moved[[move]], 1000L, label = move)
    expect_gt(descent_chisq_p(res$prob, count), 1e-4, label = move)
    expect_gt(descent_chisq_p(as.vector(tapply(res$prob, partial, sum)),
                              as.vector(tapply(count, partial, sum))),
              1e-4, label = move)
    by_outsider <- paste(partial, local)
    expect_gt(descent_chisq_p(as.vector(tapply(res$prob, by_outsider, sum)),
                              as.vector(tapply(count, by_outsider, sum))),
              1e-4, label = move)
  }
})
