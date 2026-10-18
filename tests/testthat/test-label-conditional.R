# The label moves against the joint density, rescored from scratch
# (src/chain_probe.cpp). Every term that depends on a sample's population
# has to enter the Metropolized ratio, the Gibbs conditional and the
# split-merge ratio, and has to be rewritten when the label changes.

# Weak data, so that labels move: two loci, or ten with every observation
# missing.
probe_sim <- function(loci, all_missing, clone_sharing_fraction = 0,
                      clone_families = FALSE) {
  set.seed(1)
  sim <- moire::simulate_data(
    coi_rate = 3, num_samples = 30,
    locus_freq_alphas = replicate(loci, rep(1, 6), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.1,
    co_transmission_fraction = 0.4, co_transmission_duplication = 1 / 3,
    clone_sharing_fraction = clone_sharing_fraction, clone_concentration = 2,
    clone_families = clone_families, family_copying_rate = 0.7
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

test_that("label moves score the joint density with clone families", {
  # A family's clones share a population too, so carriers move with their
  # family group, whose Gibbs conditional sums out the founders and the
  # family founders under each table.
  moved <- 0
  groups <- 0
  for (data in list(probe_sim(4, FALSE, 0.8, TRUE), probe_sim(10, TRUE, 0.8, TRUE))) {
    args <- probe_args(data, num_populations = 3, population_concentration = 1,
                       clone_sharing = TRUE, clone_families = TRUE, max_coi = 8)
    res <- moire:::label_kernel_probe(args, sweeps = 30, split_merge_attempts = 200)
    expect_lt(res$start_drift, 1e-3)
    expect_lt(res$mh_ratio, 1e-3)
    expect_lt(res$gibbs_membership, 1e-4)
    expect_lt(res$group_membership, 1e-4)
    expect_lt(res$after_groups, 1e-3)
    expect_lt(res$after_split_merge, 1e-3)
    expect_true(res$carriers_share_labels)
    moved <- moved + res$mh_accepts + res$split_accepts + res$merge_accepts +
      res$group_moves
    groups <- groups + res$groups_checked
  }
  expect_gt(moved, 0)
  expect_gt(groups, 0)
})

# The group-label move against the exact conditional of one group's
# population and founders (src/chain_probe.cpp, group_label_probe), on three
# or four samples and two loci with weak data, so that both populations keep
# weight. Every population and founder state is enumerated from the joint;
# the move's draws should be multinomial with those probabilities.
group_probe_data <- function(num_samples) {
  set.seed(1)
  sim <- moire::simulate_data(
    coi_rate = 1, num_samples = num_samples,
    locus_freq_alphas = list(rep(1, 2), rep(1, 3)),
    epsilon_pos = 0.01, epsilon_neg = 0.1
  )
  # A missing locus tells the founders nothing.
  sim$is_missing[2, 3] <- TRUE
  sim
}

group_probe_p_value <- function(res) {
  expected <- res$prob * sum(res$count)
  big <- expected >= 5
  obs <- c(res$count[big], sum(res$count[!big]))
  ex <- c(expected[big], sum(expected[!big]))
  stats::pchisq(sum((obs - ex)^2 / ex), length(obs) - 1, lower.tail = FALSE)
}

group_scenarios <- list(
  # One clone group: the first sample carries both clones.
  clone_group = list(
    families = FALSE, coi = c(2L, 1L, 1L),
    latent = list(list(c(0L, 1L), c(0L, 2L)), list(0L, 1L), list(1L, 2L)),
    carried = list(c(0L, 1L), 1L, 0L), family = c(0L, 1L)
  ),
  # One family group of three clones: shared clones 0 (the first two
  # samples) and 1 (the last two) form a family, and clone 2, carried once
  # by the first sample, is in no family (-1) but in the group through its
  # carrier.
  family_group = list(
    families = TRUE, coi = c(2L, 1L, 1L, 1L),
    latent = list(
      list(c(0L, 1L), c(0L, 2L)), list(0L, 1L), list(1L, 2L), list(1L, 1L)
    ),
    carried = list(c(0L, 2L), 0L, 1L, 1L), family = c(0L, 0L, -1L)
  )
)

for (name in names(group_scenarios)) {
  test_that(paste("the group-label move draws from its exact conditional:", name), {
    sc <- group_scenarios[[name]]
    args <- probe_args(group_probe_data(length(sc$coi)),
      clone_sharing = TRUE, clone_families = sc$families,
      max_shared_clones = 2L, num_populations = 2L
    )
    res <- moire:::group_label_probe(args,
      coi = sc$coi, z = rep(0L, length(sc$coi)), latent = sc$latent,
      carried = sc$carried, family = sc$family,
      tables = list(
        list(c(0.8, 0.2), c(0.6, 0.3, 0.1)), list(c(0.5, 0.5), c(0.2, 0.2, 0.6))
      ),
      eta = 0.1, phi = 0.7, draws = 40000L
    )
    # Both populations carry weight, or the check would be trivial.
    by_population <- tapply(res$prob, sub(":.*", "", res$key), sum)
    expect_gt(min(by_population), 0.2)
    expect_identical(res$capped, 0L)
    expect_identical(res$outside, 0L)
    expect_lt(res$drift, 1e-3)
    expect_gt(group_probe_p_value(res), 1e-4)
  })
}

# Under the urn founder law the group-label move is a Metropolis-Hastings
# step given the families' group tables (ADR-0016): the population proposed
# from its conditional given the founders, the tables summed out, then the
# tables and founders drawn under it. The probe's conditional sums the
# tables out; each run starts from an exact draw of the population and
# founders with the tables drawn from their conditional given those, so a
# move that keeps the joint leaves exact draws. The drawn table's mean is
# checked against its conditional mean, (theta p_a + n_a) / (theta + n).
# Under the urn every clone is in a family: clone 2, carried once by the
# first sample, alone in one, and clone 3, carried once by the fifth
# sample, in the family of clones 0 and 1, so that the fifth sample, which
# shares no clone, is in the group through its family.
test_that("the group-label move keeps its conditional under the urn founder law", {
  sc <- list(
    coi = c(2L, 1L, 1L, 1L, 1L),
    latent = list(
      list(c(0L, 1L), c(0L, 2L)), list(0L, 1L), list(1L, 2L), list(1L, 1L),
      list(0L, 0L)
    ),
    carried = list(c(0L, 2L), 0L, 1L, 1L, 3L), family = c(0L, 0L, 1L, 0L)
  )
  args <- probe_args(group_probe_data(length(sc$coi)),
    clone_sharing = TRUE, clone_families = TRUE, family_founder_law = "urn",
    max_shared_clones = 2L, num_populations = 2L
  )
  draws <- 40000L
  res <- moire:::group_label_probe(args,
    coi = sc$coi, z = rep(0L, length(sc$coi)), latent = sc$latent,
    carried = sc$carried, family = sc$family,
    tables = list(
      list(c(0.8, 0.2), c(0.6, 0.3, 0.1)), list(c(0.5, 0.5), c(0.2, 0.2, 0.6))
    ),
    eta = 0.1, phi = 0.7, draws = draws, family_drift = 0.6
  )
  by_population <- tapply(res$prob, sub(":.*", "", res$key), sum)
  expect_gt(min(by_population), 0.2)
  expect_gt(res$moves, draws / 10)
  expect_identical(res$capped, 0L)
  expect_identical(res$outside, 0L)
  expect_lt(res$drift, 1e-3)
  expect_gt(group_probe_p_value(res), 1e-4)
  expect_lt(abs(res$group_table - res$group_table_expected),
            4 * res$group_table_sd / sqrt(draws))
})

test_that("label moves score the joint density under the urn founder law", {
  # With the group tables held, the label moves and the population
  # split-merge score each family's founders given its group table; the
  # group-label move's conditional is the population's given the founders.
  moved <- 0
  groups <- 0
  for (data in list(probe_sim(4, FALSE, 0.8, TRUE), probe_sim(10, TRUE, 0.8, TRUE))) {
    args <- probe_args(data, num_populations = 3, population_concentration = 1,
                       clone_sharing = TRUE, clone_families = TRUE,
                       family_founder_law = "urn", max_coi = 8)
    res <- moire:::label_kernel_probe(args, sweeps = 30, split_merge_attempts = 200)
    expect_lt(res$start_drift, 1e-3)
    expect_lt(res$mh_ratio, 1e-3)
    expect_lt(res$gibbs_membership, 1e-4)
    expect_lt(res$group_membership, 1e-4)
    expect_lt(res$after_groups, 1e-3)
    expect_lt(res$after_split_merge, 1e-3)
    expect_true(res$carriers_share_labels)
    moved <- moved + res$mh_accepts + res$split_accepts + res$merge_accepts +
      res$group_moves
    groups <- groups + res$groups_checked
  }
  expect_gt(moved, 0)
  expect_gt(groups, 0)
})
