# The state every move leaves behind (src/chain_probe.cpp, state_error):
# each cached likelihood and prior term equals its fresh rescore, and each
# saved copy equals its live one. A move that forgets to rescore a term, or
# a rejected move that rolls back only part of what it changed, fails here
# by name, where the running-total checks would not see it.

state_sim <- function(within_host_evenness = NULL, clone_sharing_fraction = 0,
                      clone_families = FALSE) {
  set.seed(1)
  moire::simulate_data(
    coi_rate = 3, num_samples = 25,
    locus_freq_alphas = replicate(4, rep(1, 6), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.1,
    co_transmission_fraction = 0.4, co_transmission_duplication = 1 / 3,
    within_host_evenness = within_host_evenness,
    clone_sharing_fraction = clone_sharing_fraction, clone_concentration = 2,
    clone_families = clone_families, group_drift = 0.6,
    # Concentration 1 at its three shared clones, as these data were drawn.
    family_joining_rate = 2 / 3
  )
}

# Stale state persists into the moves after it, so the first bad move is
# the one to look at.
expect_clean_state <- function(args) {
  res <- moire:::sweep_state_probe(args, sweeps = 30)
  if (isTRUE(args$clone_sharing)) {
    expect_true(all(c("clone_slots", "founders", "founder_phase", "clone_fill",
                      "clone_concentration", "founder_mismatch") %in% res$move))
    if (isTRUE(args$num_populations > 1)) expect_true("clone_groups" %in% res$move)
    expect_identical("kin_tables" %in% res$move, isTRUE(args$kin_table_moves))
  }
  if (isTRUE(args$clone_families)) {
    expect_true(all(c("clone_families", "clone_split_merge", "group_drift",
                      "family_joining") %in% res$move))
    expect_identical("parent_likeness" %in% res$move, identical(args$group_parents, 2L))
    expect_identical(all(c("clone_sides", "side_rates") %in% res$move),
                     isTRUE(args$parent_sides))
    # With sides or descent shares, and no outcrosses, the group-status
    # move.
    expect_identical("group_status" %in% res$move,
                     (isTRUE(args$parent_sides) || isTRUE(args$descent_share)) &&
                       !isTRUE(args$outcross))
  }
  # Outcrosses formed, so the moves met them, and the outcross exchange
  # changed the state.
  if (isTRUE(args$outcross)) {
    expect_gt(max(res$in_outcross), 0)
    expect_true("outcross_exchange" %in% res$move)
    ex <- attr(res, "outcross_exchange")
    expect_gt(ex[["absorb_accept"]] + ex[["release_accept"]], 0)
  } else {
    expect_false("outcross_exchange" %in% res$move)
  }
  expect_clean_moves(res)
}

expect_clean_moves <- function(res) {
  bad <- res[res$fresh > 1e-3 | res$saved > 0 | res$total > 1e-3, ]
  expect(
    nrow(bad) == 0,
    with(bad[1, ], sprintf(
      "stale state after %s: fresh %s %.3g, saved %s %.3g, total %.3g",
      move, fresh_field, fresh, saved_field, saved, total
    ))
  )
}

configurations <- list(
  independent_strains = list(allow_relatedness = FALSE),
  related_strains = list(),
  co_transmission = list(co_transmission = TRUE),
  populations = list(
    num_populations = 3, population_concentration = 1, co_transmission = TRUE,
    population_coi = TRUE, sample_ancestral = TRUE, hierarchical_drift = TRUE
  ),
  counts = list(.evenness = 2, num_populations = 3, population_concentration = 1),
  clone_sharing = list(.clones = 0.6, clone_sharing = TRUE, max_coi = 8),
  clone_sharing_independent = list(
    .clones = 0.6, clone_sharing = TRUE, allow_relatedness = FALSE, max_coi = 8
  ),
  clone_sharing_populations = list(
    .clones = 0.6, clone_sharing = TRUE, max_coi = 8,
    num_populations = 3, population_concentration = 1, population_coi = TRUE,
    sample_ancestral = TRUE, hierarchical_drift = TRUE
  ),
  clone_sharing_counts = list(
    .evenness = 2, .clones = 0.6, clone_sharing = TRUE, max_coi = 8
  ),
  clone_families = list(
    .clones = 0.8, .families = TRUE, clone_sharing = TRUE,
    clone_families = TRUE, max_coi = 8
  ),
  clone_families_populations = list(
    .clones = 0.8, .families = TRUE, clone_sharing = TRUE,
    clone_families = TRUE, max_coi = 8, num_populations = 3,
    population_concentration = 1, population_coi = TRUE,
    sample_ancestral = TRUE, hierarchical_drift = TRUE
  ),
  # Known sites: labels and weights fixed, groups within each site.
  site_labels = list(
    .clones = 0.8, .families = TRUE, clone_sharing = TRUE,
    clone_families = TRUE, max_coi = 8, population_coi = TRUE,
    population_labels = rep(c("a", "b", "c"), length.out = 25)
  ),
  # Clone sharing runs the kin moves by default (ADR-0017); here without.
  no_kin_moves = list(
    .clones = 0.6, clone_sharing = TRUE, max_coi = 8, kin_table_moves = FALSE
  ),
  kin_moves_populations = list(
    .clones = 0.8, .families = TRUE, clone_sharing = TRUE,
    clone_families = TRUE, max_coi = 8, num_populations = 3,
    population_concentration = 1
  ),
  kin_moves_sites = list(
    .clones = 0.8, .families = TRUE, clone_sharing = TRUE,
    clone_families = TRUE, max_coi = 8, group_parents = 2, free_origin = TRUE,
    population_labels = rep(c("a", "b", "c"), length.out = 25)
  ),
  # Short partner lists, so the kin moves draw through them, not only
  # uniformly: across sites with free origins, and within sites without,
  # where a listed partner at another site is refused.
  kin_neighbours_sites = list(
    .clones = 0.8, .families = TRUE, clone_sharing = TRUE,
    clone_families = TRUE, max_coi = 8, group_parents = 2, free_origin = TRUE,
    population_labels = rep(c("a", "b", "c"), length.out = 25), kin_neighbours = 3
  ),
  kin_neighbours_fixed_origin = list(
    .clones = 0.8, .families = TRUE, clone_sharing = TRUE,
    clone_families = TRUE, max_coi = 8, group_parents = 2,
    population_labels = rep(c("a", "b"), length.out = 25), kin_neighbours = 3
  ),
  # Descent shares (ADR-0017, step 6): partial members made likely, so the
  # family step, the slot move's new clone and the founders' step meet
  # them, at K = 1 and across sites with free origins.
  descent_share = list(
    .clones = 0.8, .families = TRUE, clone_sharing = TRUE,
    clone_families = TRUE, max_coi = 8, group_parents = 2,
    descent_share = TRUE, descent_share_beta = 1
  ),
  descent_share_sites = list(
    .clones = 0.8, .families = TRUE, clone_sharing = TRUE,
    clone_families = TRUE, max_coi = 8, group_parents = 2, free_origin = TRUE,
    descent_share = TRUE, descent_share_beta = 1,
    population_labels = rep(c("a", "b", "c"), length.out = 25)
  ),
  # Outcrosses (ADR-0017, step 8): partial members likely and a small
  # outcross concentration, so that the family step forms outcrosses and
  # breaks them and every other move meets them.
  outcross = list(
    .clones = 0.8, .families = TRUE, clone_sharing = TRUE,
    clone_families = TRUE, max_coi = 8, group_parents = 2,
    descent_share = TRUE, descent_share_beta = 1, outcross = TRUE,
    outcross_concentration = 0.3
  ),
  outcross_sites = list(
    .clones = 0.8, .families = TRUE, clone_sharing = TRUE,
    clone_families = TRUE, max_coi = 8, group_parents = 2, free_origin = TRUE,
    descent_share = TRUE, descent_share_beta = 1, outcross = TRUE,
    outcross_concentration = 0.3,
    population_labels = rep(c("a", "b", "c"), length.out = 25)
  ),
  # Parent likeness (parent law, second version, (c)) under a prior that
  # is not flat, so that every family's h enters the clone hyper-prior.
  parent_likeness = list(
    .clones = 0.8, .families = TRUE, clone_sharing = TRUE,
    clone_families = TRUE, max_coi = 8, group_parents = 2, free_origin = TRUE,
    descent_share = TRUE, descent_share_beta = 1, outcross = TRUE,
    outcross_concentration = 0.3, parent_likeness_alpha = 2, parent_likeness_beta = 3,
    population_labels = rep(c("a", "b", "c"), length.out = 25)
  ),
  # Sides (parent law, second version, (b)) made common, members' and
  # partial members' alike, with every other part of the parent law on,
  # so that each move meets clones at a side and families with a sampled
  # parent, and the sides' prior with its normalisers enters the clone
  # hyper-prior.
  parent_sides = list(
    .clones = 0.8, .families = TRUE, clone_sharing = TRUE,
    clone_families = TRUE, max_coi = 8, group_parents = 2, free_origin = TRUE,
    descent_share = TRUE, descent_share_beta = 1, outcross = TRUE,
    outcross_concentration = 0.3, parent_likeness_alpha = 2, parent_likeness_beta = 3,
    member_side_alpha = 3, member_side_beta = 2, partial_side_alpha = 3,
    partial_side_beta = 2,
    population_labels = rep(c("a", "b", "c"), length.out = 25)
  ),
  # The slot move's new clone limited to two groups, with the rest of the
  # parent law on, so that it weighs some groups and leaves slots it may
  # not redraw.
  slot_group_limit = list(
    .clones = 0.8, .families = TRUE, clone_sharing = TRUE,
    clone_families = TRUE, max_coi = 8, group_parents = 2, free_origin = TRUE,
    descent_share = TRUE, descent_share_beta = 1, outcross = TRUE,
    outcross_concentration = 0.3, member_side_alpha = 3, member_side_beta = 2,
    population_labels = rep(c("a", "b", "c"), length.out = 25), slot_group_limit = 2L
  ),
  # Drift piled against its bound, so the spare populations' tables are
  # drawn from Dirichlet concentrations near 0.003.
  drift_near_bound = list(
    num_populations = 3, population_concentration = 1, sample_ancestral = TRUE,
    drift_alpha = 20, drift_beta = 1, hierarchical_drift = FALSE
  )
)

for (name in names(configurations)) {
  test_that(paste("every move leaves its cached state current:", name), {
    opts <- configurations[[name]]
    data <- state_sim(opts$.evenness, if (is.null(opts$.clones)) 0 else opts$.clones,
                      isTRUE(opts$.families))
    opts$.evenness <- NULL
    opts$.clones <- NULL
    opts$.families <- NULL
    expect_clean_state(do.call(probe_args, c(list(data), opts)))
  })
}

test_that("every move leaves its cached state current: spatial", {
  knots <- cbind(seq(0, 100, by = 20), 0)
  coordinates <- cbind(rep(knots[, 1], each = 6), 0)
  set.seed(11)
  sim <- moire::simulate_spatial_data(
    coordinates, knots, ell = 60, knot_field = as.numeric(scale(knots[, 1])),
    baselines = rep(list(c(-0.2, 0.4, 0.1, -0.3)), 4),
    loadings = rep(list(c(1.4, 0.4, -0.4, -1.4)), 4),
    resistance = list(
      alpha = -0.2, knot_field = c(-1.2, -1.2, 1.3, 1.3, -1.2, -1.2),
      ell = 25, allele = 2L
    ),
    mean_coi = NULL, sample_cois = rep(2L, nrow(coordinates)),
    epsilon_pos = 0.01, epsilon_neg = 0.05,
    internal_relatedness = rep(0.3, nrow(coordinates)), missingness = 0
  )
  expect_clean_state(probe_args(
    sim, spatial = TRUE, coordinates = sim$coordinates, knots = sim$knots,
    resistance_loci = sim$resistance$locus, resistance_allele = 2L,
    spatial_length_range = c(10, 150), max_coi = 5
  ))
})

# Clone formation holds only the family layer: the label, mixing-weight
# and split-merge moves and the clone split-merge run from the first sweep
# (ADR-0015, 2026-10-15; held at their random start, two populations' labels
# converged and one drained into the other).
test_that("clone formation leaves the labels, weights and split-merges running", {
  data <- state_sim(clone_sharing_fraction = 0.8, clone_families = TRUE)
  args <- probe_args(
    data, clone_sharing = TRUE, clone_families = TRUE, max_coi = 8,
    num_populations = 3, population_concentration = 1, burnin = 60,
    clone_formation_fraction = 0.5
  )
  forming <- moire:::sweep_state_probe(args, sweeps = 30)
  expect_true(all(c("z", "clone_groups", "pi", "split_merge", "clone_split_merge",
                    "clone_slots", "founders") %in% forming$move))
  expect_false(any(c("clone_families", "group_drift", "family_joining") %in% forming$move))
  expect_clean_moves(forming)
})

# Families wait for clones (ADR-0015): through clone formation the family
# moves do not run and no clone is in a family, though clones become shared;
# when formation ends every clone with a carrier, carried once included
# (ADR-0016), starts alone in a family, and the family moves run. Every
# cached term stays current across both changes.
test_that("clone formation holds the family layer, with no clone in a family, then starts it", {
  data <- state_sim(clone_sharing_fraction = 0.8, clone_families = TRUE)
  probe <- function(burnin, num_populations, seed = 5L) {
    args <- probe_args(
      data, clone_sharing = TRUE, clone_families = TRUE, max_coi = 8,
      num_populations = num_populations, burnin = burnin,
      clone_formation_fraction = 0.5, seed = seed
    )
    moire:::sweep_state_probe(args, sweeps = 30)
  }
  family_moves <- c("clone_families", "group_drift", "family_joining")
  for (k in c(1L, 3L)) {
    # Burn-in of 60: all 30 sweeps form clones.
    forming <- probe(60, k)
    expect_true("hold_families" %in% forming$move)
    expect_false(any(c("start_families", family_moves) %in% forming$move))
    expect_gt(max(forming$shared), 0)
    expect_true(all(forming$in_family == 0))
    expect_clean_moves(forming)
    # Burn-in of 40: families start at sweep 20.
    started <- probe(40, k)
    expect_true(all(c("hold_families", "start_families", family_moves) %in% started$move))
    # Every clone with a carrier joins a family as they start, so more
    # than the shared ones.
    start <- started[started$move == "start_families", ]
    expect_gt(start$in_family, start$shared)
    expect_clean_moves(started)
    if (k == 1L) {
      # Whether any clone is shared when families start depends on the
      # chain's path: try further seeds, checking each the same way.
      seed <- 5L
      while (start$shared == 0 && seed < 9L) {
        seed <- seed + 1L
        started <- probe(40, k, seed)
        start <- started[started$move == "start_families", ]
        expect_gt(start$in_family, start$shared)
        expect_clean_moves(started)
      }
      expect_gt(start$shared, 0)
    }
  }
})
