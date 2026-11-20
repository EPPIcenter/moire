# The clone moves against the exact posterior over the clone state with a
# side on each clone of a related group (parent law, second version, (b);
# src/chain_probe.cpp, clone_slot_probe), on test-clone-slot-conditional.R's
# scenario with clone families and two parents. The probe enumerates the
# side of every member of a group of two or more clones, but no two
# members of one group at one side, each group's sides under their prior
# product over its normaliser Z_n; a group of one's founders do not read
# its clone's side, whose prior sums out. Members are at a side with
# chance 0.5 here, so that groups with a sampled parent, and with both,
# are common. Every group's parent likeness is held at 0.4.
#
# Planted errors (data-raw/shared_clone_checks/sides_planted.sh, run by
# sides_exact.R on this scenario at these draws) are listed in ADR-0017's
# amendment for sides.
test_that("the clone moves keep the clone posterior with sides", {
  args <- probe_args(slot_probe_data(),
    clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 2L,
    group_parents = 2L, descent_share = FALSE
  )
  moves <- c("slots", "founders", "families", "split_merge", "sides", "status", "all")
  res <- moire:::clone_slot_probe(args,
    coi = c(2L, 1L, 1L), z = c(0L, 0L, 0L),
    latent = list(list(0L, c(0L, 1L)), list(0L, 1L), list(1L, 2L)),
    rho = 0.9, gamma = 3, eta = 0.1, draws = 30000L, move = moves,
    xi = 0.6, member_side = 0.5
  )
  # A state's members at a side, and whether a group holds both parents.
  sided <- lengths(regmatches(res$key, gregexpr("s[12]", res$key)))
  both <- grepl("s1", res$key) & grepl("s2", res$key)
  expect_gt(sum(res$prob[sided > 0]), 0.2)
  expect_gt(sum(res$prob[both]), 0.01)
  expect_lt(res$joint_spread, 1e-3)
  for (move in moves) {
    one <- list(prob = res$prob, count = res$count[[move]])
    expect_lt(res$drift[[move]], 1e-3, label = move)
    expect_identical(res$outside[[move]], 0L, label = move)
    expect_gt(slot_probe_p_value(one), 1e-4, label = move)
    # Pooled by the members at a side.
    p <- as.vector(tapply(res$prob, sided, sum))
    n <- as.vector(tapply(one$count, sided, sum))
    expect_gt(stats::chisq.test(n, p = p)$p.value, 1e-4, label = move)
  }
})
