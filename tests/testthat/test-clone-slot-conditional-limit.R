# The slot move with slot_group_limit (src/clone_sharing.cpp,
# fill_slot_families) against the exact posterior over the clone state
# (clone_slot_probe). A new clone may join only the related groups whose
# clones, but the slot's own where it has no other carrier, hold a
# founder in the sample's latent genotype at the most loci, and every
# group tied with the K-th; a slot whose clone, carried there only, is in
# a group of two or more outside them stays. At a limit of 1 the
# restriction binds wherever a sample could join two groups that differ
# in their score. The settings are the other probes': the urn
# (test-clone-slot-conditional.R), two parents with sides
# (-sides.R), descent shares with two origins (test-descent-share.R),
# outcrosses (test-outcross-exact.R) and free origins
# (test-free-origin.R).
#
# Planted errors (data-raw/shared_clone_checks/slot_group_limit_exact.R),
# the slot move's p-value in the urn, sides, descent, outcross and
# origins settings: the allowed groups read the slot's own clone (0,
# 7.5e-147, 1.8e-9, 1.4e-21, 1.4e-24); a slot outside the restricted
# states redrawn from them (0, 1.6e-86, 1.3e-22, 7.5e-17, 3.3e-41); the
# slot's clone's group always allowed (0, 5.2e-40, 2.1e-8, 1.5e-11,
# 2.9e-21); ties at the K-th score broken by group id (3.2e-17 in the urn
# at 160,000 draws; at one locus, where scores are 0 or 1, it does not
# show).
limit_probe_pass <- function(res, moves) {
  expect_lt(res$joint_spread, 1e-3)
  for (move in moves) {
    one <- list(prob = res$prob, count = res$count[[move]])
    expect_lt(res$drift[[move]], 1e-3, label = move)
    expect_identical(res$outside[[move]], 0L, label = move)
    expect_gt(slot_probe_p_value(one), 1e-4, label = move)
  }
}

limit_sites_args <- function(...) {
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
    outsider_local_alpha = 1, outsider_local_beta = 4, slot_group_limit = 1L, ...
  )
}

limit_sites_probe <- function(args, moves, draws, ...) {
  moire:::clone_slot_probe(args,
    coi = c(2L, 1L, 1L), z = c(0L, 0L, 1L),
    latent = list(list(c(0L, 1L)), list(0L), list(1L)),
    rho = 0.9, gamma = 3, eta = 0.2, draws = draws, move = moves, xi = 0.6, ...
  )
}

test_that("the slot move with a group limit keeps the clone posterior: the urn", {
  moves <- c("slots", "all")
  args <- probe_args(slot_probe_data(),
    clone_sharing = TRUE, clone_families = TRUE, group_parents = 0L,
    max_shared_clones = 2L, slot_group_limit = 1L
  )
  res <- moire:::clone_slot_probe(args,
    coi = c(2L, 1L, 1L), z = c(0L, 0L, 0L),
    latent = list(list(0L, c(0L, 1L)), list(0L, 1L), list(1L, 2L)),
    rho = 0.9, gamma = 3, eta = 0.1, draws = 80000L, move = moves, xi = 0.6
  )
  limit_probe_pass(res, moves)
})

test_that("the slot move with a group limit keeps the clone posterior: sides", {
  moves <- c("slots", "all")
  args <- probe_args(slot_probe_data(),
    clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 2L,
    group_parents = 2L, descent_share = FALSE, slot_group_limit = 1L
  )
  res <- moire:::clone_slot_probe(args,
    coi = c(2L, 1L, 1L), z = c(0L, 0L, 0L),
    latent = list(list(0L, c(0L, 1L)), list(0L, 1L), list(1L, 2L)),
    rho = 0.9, gamma = 3, eta = 0.1, draws = 30000L, move = moves, xi = 0.6,
    member_side = 0.5
  )
  limit_probe_pass(res, moves)
})

test_that("the slot move with a group limit keeps the clone posterior: descent shares", {
  moves <- c("slots", "all")
  args <- limit_sites_args(
    descent_share = TRUE, descent_share_levels = 1L, descent_share_alpha = 1,
    descent_share_beta = 1, parent_sides = FALSE
  )
  limit_probe_pass(limit_sites_probe(args, moves, 30000L), moves)
})

test_that("the slot move with a group limit keeps the clone posterior: outcrosses", {
  moves <- c("slots", "sweep")
  args <- limit_sites_args(
    descent_share = TRUE, descent_share_levels = 1L, descent_share_alpha = 2,
    descent_share_beta = 1, outcross = TRUE, outcross_concentration = 0.25,
    parent_sides = FALSE
  )
  limit_probe_pass(limit_sites_probe(args, moves, 60000L), moves)
})

test_that("the slot move with a group limit keeps the clone posterior: free origins", {
  moves <- c("slots", "all")
  args <- limit_sites_args(descent_share = FALSE, parent_sides = FALSE)
  limit_probe_pass(limit_sites_probe(args, moves, 30000L), moves)
})

test_that("slot_group_limit is checked", {
  data <- slot_probe_data()
  expect_error(
    probe_args(data, clone_sharing = TRUE, clone_families = TRUE, slot_group_limit = -1L),
    "slot_group_limit"
  )
  expect_error(
    probe_args(data, clone_sharing = TRUE, clone_families = TRUE, slot_group_limit = 1.5),
    "slot_group_limit"
  )
})
