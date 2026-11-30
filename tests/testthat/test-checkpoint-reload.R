# Checkpoint reload state check (src/chain_probe.cpp, sweep_state_probe):
# every `reload_every` sweeps, save_state() writes primary state and
# load_state() reloads it into a fresh load-mode MCMC built from the existing
# GenotypingData. ChainProbe::state_error() checks every cached term and saved
# copy after each reload ("reload" row) and after every subsequent move.

reload_sim <- function(within_host_evenness = NULL, clone_sharing_fraction = 0,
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
    family_joining_rate = 2 / 3
  )
}

reload_site_field_data <- function() {
  set.seed(1)
  moire::simulate_data(
    coi_rate = 2, num_samples = 30,
    locus_freq_alphas = replicate(4, rep(1, 4), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.1,
    clone_sharing_fraction = 0.4, clone_concentration = 2
  )
}

reload_site_field_labels <- function(data) {
  setNames(rep(1:5, length.out = length(data$sample_ids)), data$sample_ids)
}

reload_site_field_coords <- cbind(c(0, 10, 20, 0, 10), c(0, 0, 0, 10, 10))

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

expect_clean_reload <- function(args, sweeps = 12L, reload_every = 3L) {
  res <- moire:::sweep_state_probe(args, sweeps = sweeps, reload_every = reload_every)
  expect_true("reload" %in% res$move)
  expect_clean_moves(res)
  invisible(res)
}

reload_configurations <- list(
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
    clone_families = TRUE, group_parents = 0L, max_coi = 8
  ),
  clone_families_populations = list(
    .clones = 0.8, .families = TRUE, clone_sharing = TRUE,
    clone_families = TRUE, group_parents = 0L, max_coi = 8, num_populations = 3,
    population_concentration = 1, population_coi = TRUE,
    sample_ancestral = TRUE, hierarchical_drift = TRUE
  ),
  site_labels = list(
    .clones = 0.8, .families = TRUE, clone_sharing = TRUE,
    clone_families = TRUE, group_parents = 0L, max_coi = 8, population_coi = TRUE,
    population_labels = rep(c("a", "b", "c"), length.out = 25)
  ),
  no_kin_moves = list(
    .clones = 0.6, clone_sharing = TRUE, max_coi = 8, kin_table_moves = FALSE
  ),
  kin_moves_populations = list(
    .clones = 0.8, .families = TRUE, clone_sharing = TRUE,
    clone_families = TRUE, group_parents = 0L, max_coi = 8, num_populations = 3,
    population_concentration = 1
  ),
  kin_moves_sites = list(
    .clones = 0.8, .families = TRUE, clone_sharing = TRUE,
    clone_families = TRUE, max_coi = 8, group_parents = 2, free_origin = TRUE,
    population_labels = rep(c("a", "b", "c"), length.out = 25)
  ),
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
  parent_likeness = list(
    .clones = 0.8, .families = TRUE, clone_sharing = TRUE,
    clone_families = TRUE, max_coi = 8, group_parents = 2, free_origin = TRUE,
    descent_share = TRUE, descent_share_beta = 1, outcross = TRUE,
    outcross_concentration = 0.3, parent_likeness_alpha = 2, parent_likeness_beta = 3,
    population_labels = rep(c("a", "b", "c"), length.out = 25)
  ),
  parent_sides = list(
    .clones = 0.8, .families = TRUE, clone_sharing = TRUE,
    clone_families = TRUE, max_coi = 8, group_parents = 2, free_origin = TRUE,
    descent_share = TRUE, descent_share_beta = 1, outcross = TRUE,
    outcross_concentration = 0.3, parent_likeness_alpha = 2, parent_likeness_beta = 3,
    member_side_alpha = 3, member_side_beta = 2, partial_side_alpha = 3,
    partial_side_beta = 2,
    population_labels = rep(c("a", "b", "c"), length.out = 25)
  ),
  slot_group_limit = list(
    .clones = 0.8, .families = TRUE, clone_sharing = TRUE,
    clone_families = TRUE, max_coi = 8, group_parents = 2, free_origin = TRUE,
    descent_share = TRUE, descent_share_beta = 1, outcross = TRUE,
    outcross_concentration = 0.3, member_side_alpha = 3, member_side_beta = 2,
    population_labels = rep(c("a", "b", "c"), length.out = 25), slot_group_limit = 2L
  ),
  drift_near_bound = list(
    num_populations = 3, population_concentration = 1, sample_ancestral = TRUE,
    drift_alpha = 20, drift_beta = 1, hierarchical_drift = FALSE
  )
)

test_that("sweep_state_probe with reload_every = 0 matches default behavior", {
  data <- reload_sim()
  args <- probe_args(data)
  res_default <- moire:::sweep_state_probe(args, sweeps = 6L)
  res_zero <- moire:::sweep_state_probe(args, sweeps = 6L, reload_every = 0L)
  expect_false("reload" %in% res_default$move)
  expect_identical(res_zero, res_default)
})

for (name in names(reload_configurations)) {
  test_that(paste("fresh checkpoint reload leaves cached state current:", name), {
    opts <- reload_configurations[[name]]
    data <- reload_sim(opts$.evenness, if (is.null(opts$.clones)) 0 else opts$.clones,
                       isTRUE(opts$.families))
    opts$.evenness <- NULL
    opts$.clones <- NULL
    opts$.families <- NULL
    args <- do.call(probe_args, c(list(data), opts))
    expect_clean_reload(args, sweeps = 12L, reload_every = 3L)
  })
}

test_that("fresh checkpoint reload leaves cached state current across clone formation", {
  data <- reload_sim(clone_sharing_fraction = 0.8, clone_families = TRUE)
  args <- probe_args(
    data, clone_sharing = TRUE, clone_families = TRUE, group_parents = 0L,
    max_coi = 8, num_populations = 3, population_concentration = 1,
    burnin = 12, clone_formation_fraction = 0.5
  )
  res <- expect_clean_reload(args, sweeps = 12L, reload_every = 3L)
  expect_true(all(c("hold_families", "start_families", "reload") %in% res$move))
})

site_field_reload_configurations <- list(
  site_field_plain = list(burnin = 6),
  site_field_clones_no_shift = list(
    clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
    free_origin = TRUE, max_coi = 6,
    kin_table_moves = TRUE, kin_table_shift = 0, burnin = 20
  ),
  site_field_kin_shift = list(
    clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
    free_origin = TRUE, max_coi = 6,
    kin_table_moves = TRUE, kin_table_shift = 2, burnin = 20
  ),
  site_field_outcross = list(
    clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
    free_origin = TRUE, max_coi = 6,
    kin_table_moves = TRUE, kin_table_shift = 0,
    descent_share = TRUE, descent_share_beta = 1,
    outcross = TRUE, outcross_concentration = 0.3, burnin = 6
  )
)

for (name in names(site_field_reload_configurations)) {
  test_that(paste("fresh checkpoint reload leaves site_field state current:", name), {
    data <- reload_site_field_data()
    args <- do.call(probe_args, c(
      list(
        data,
        population_labels = reload_site_field_labels(data),
        site_field = TRUE,
        site_coordinates = reload_site_field_coords
      ),
      site_field_reload_configurations[[name]]
    ))
    res <- expect_clean_reload(args, sweeps = 12L, reload_every = 3L)
    expect_true("p" %in% res$move)
    if (isTRUE(args$clone_sharing) && isTRUE(args$kin_table_moves)) {
      expect_true("kin_tables" %in% res$move)
    }
  })
}
