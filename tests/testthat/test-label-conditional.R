# The label moves against the joint density, rescored from scratch
# (src/chain_probe.cpp). Every term that depends on a sample's population
# has to enter the Metropolized ratio, the Gibbs conditional and the
# split-merge ratio, and has to be rewritten when the label changes.

# Weak data, so that labels move: two loci, or ten with every observation
# missing.
probe_sim <- function(loci, all_missing, clone_sharing_fraction = 0) {
  set.seed(1)
  sim <- moire::simulate_data(
    coi_rate = 3, num_samples = 30,
    locus_freq_alphas = replicate(loci, rep(1, 6), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.1,
    co_transmission_fraction = 0.4, co_transmission_duplication = 1 / 3,
    clone_sharing_fraction = clone_sharing_fraction, clone_concentration = 2
  )
  if (all_missing) {
    sim$is_missing[] <- TRUE
  }
  sim
}

for (opts in list(
  list(co_transmission = FALSE, population_coi = FALSE),
  list(co_transmission = FALSE, population_coi = TRUE),
  list(co_transmission = TRUE, population_coi = FALSE),
  list(co_transmission = TRUE, population_coi = TRUE)
)) {
  label <- sprintf(
    "co_transmission = %s, population_coi = %s",
    opts$co_transmission, opts$population_coi
  )
  test_that(paste("label moves score the joint density:", label), {
    moved <- 0
    for (data in list(probe_sim(2, FALSE), probe_sim(10, TRUE))) {
      args <- do.call(probe_args, c(
        list(data, num_populations = 3, population_concentration = 1), opts
      ))
      res <- moire:::label_kernel_probe(args, sweeps = 30, split_merge_attempts = 200)
      expect_lt(res$start_drift, 1e-3)
      expect_lt(res$mh_ratio, 1e-3)
      expect_lt(res$gibbs_membership, 1e-4)
      expect_lt(res$after_gibbs, 1e-3)
      expect_lt(res$after_mh, 1e-3)
      expect_lt(res$after_split_merge, 1e-3)
      moved <- moved + res$mh_accepts + res$split_accepts + res$merge_accepts
    }
    # Otherwise the checks after each move would hold trivially.
    expect_gt(moved, 0)
  })
}

test_that("label moves score the joint density with shared clones", {
  # A clone's founders come from its population's table and its carriers
  # share that population, so carriers move only with their clone group,
  # whose Gibbs conditional sums the founders out under each table.
  moved <- 0
  carried <- 0
  groups <- 0
  for (data in list(probe_sim(4, FALSE, 0.7), probe_sim(10, TRUE, 0.7))) {
    args <- probe_args(data, num_populations = 3, population_concentration = 1,
                       clone_sharing = TRUE, max_coi = 8)
    res <- moire:::label_kernel_probe(args, sweeps = 30, split_merge_attempts = 200)
    expect_lt(res$start_drift, 1e-3)
    expect_lt(res$mh_ratio, 1e-3)
    expect_lt(res$gibbs_membership, 1e-4)
    expect_lt(res$after_gibbs, 1e-3)
    expect_lt(res$after_mh, 1e-3)
    expect_lt(res$group_membership, 1e-4)
    expect_lt(res$after_groups, 1e-3)
    expect_lt(res$after_split_merge, 1e-3)
    expect_true(res$carriers_share_labels)
    moved <- moved + res$mh_accepts + res$split_accepts + res$merge_accepts +
      res$group_moves
    carried <- carried + res$carriers
    groups <- groups + res$groups_checked
  }
  expect_gt(moved, 0)
  # Otherwise no label move would have met a founder.
  expect_gt(carried, 0)
  expect_gt(groups, 0)
})
