# initial_clones and initial_families: a fit can start from given shared
# clones and related groups, to test whether it keeps them.

initial_clone_data <- function() {
  set.seed(4)
  moire::simulate_data(
    coi_rate = 1, num_samples = 12, locus_freq_alphas = rep(list(rep(1, 8)), 12),
    epsilon_pos = 0.005, epsilon_neg = 0.05, clone_sharing_fraction = 0.6,
    clone_concentration = 3, clone_families = TRUE, family_sizes = 3,
    family_clones_carried_once = TRUE
  )
}

test_that("starting clones and families are checked and coded", {
  data <- initial_clone_data()
  ids <- data$sample_ids
  r <- moire:::resolve_mcmc_args(data, seed = 1L, clone_sharing = TRUE,
    clone_families = TRUE, initial_clones = c("a", NA, "b", "a", rep(NA, 8)),
    initial_families = setNames(c(7, 7), ids[c(4, 2)]))
  expect_identical(r$args$initial_clones, c(0L, -1L, 1L, 0L, rep(-1L, 8)))
  expect_identical(r$args$initial_families, c(-1L, 0L, -1L, 0L, rep(-1L, 8)))
  expect_identical(r$args$clone_formation_fraction, 0)
  # Without the layers they start, they are dropped with a note.
  expect_warning(
    r <- moire:::resolve_mcmc_args(data, seed = 1L, clone_sharing = TRUE,
                                   initial_families = rep(1, 12)),
    "`initial_families` has no effect without `clone_families = TRUE`"
  )
  expect_null(r$args$initial_families)
  expect_identical(r$args$clone_formation_fraction, 0.25)
  expect_error(
    moire:::resolve_mcmc_args(data, seed = 1L, clone_sharing = TRUE,
                              initial_clones = 1:3),
    "`initial_clones` must have one label per sample"
  )
  expect_error(
    moire:::resolve_mcmc_args(data, seed = 1L, clone_sharing = TRUE,
                              initial_clones = c(x = 1, y = 2)),
    "`initial_clones` is named, but not by the data's sample IDs"
  )
})

test_that("a fit starts from the clones and families it is given", {
  data <- initial_clone_data()
  family <- data$clone_family[data$sample_clone]
  members <- which(family == 1)
  expect_length(members, 6)
  # The step recorded follows one sweep at burnin = 0, in which a member can
  # leave depending on the RNG draw (under SALT 117/150 seeds keep all 6
  # members intact on sweep 1; unadapted step-0 NUTS takes wider initial
  # simplex moves so 76/150 stay intact at burnin = 0 while burnin = 50 matches
  # at ~90% for both). Pin SALT here so the 1-sweep starting-state check stays
  # non-fragile.
  fit <- moire::run_mcmc(data, data$is_missing,
    verbose = FALSE, burnin = 0, samples_per_chain = 1, num_chains = 1,
    seed = 3L, freq_sampler = "salt", clone_sharing = TRUE,
    clone_families = TRUE, group_parents = 2L,
    founder_mismatch_beta = 1e5, initial_clones = data$sample_clone,
    initial_families = family
  )
  related <- moire:::related_matrix(fit$chains, 12, TRUE, FALSE)
  expect_true(all(related[members, members] == 1))
  expect_true(all(is.finite(fit$chains[[1]]$llik_sample)))
})

test_that("a starting family across sites needs free_origin", {
  data <- initial_clone_data()
  family <- data$clone_family[data$sample_clone]
  labels <- setNames(rep(1:2, 6), data$sample_ids)
  args <- list(data, data$is_missing,
    verbose = FALSE, burnin = 0, samples_per_chain = 1, num_chains = 1,
    seed = 1L, clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
    population_labels = labels, initial_families = family
  )
  expect_error(do.call(moire::run_mcmc, c(args, list(free_origin = FALSE))),
    "`initial_families` puts samples at different sites in one family; that needs `free_origin = TRUE`")
  # Free origins take it (and are enabled by default for site-labelled families);
  # the shared clones (each carried at both sites) are kept through the first sweep.
  fit <- do.call(moire::run_mcmc, c(args,
                                    list(initial_clones = data$sample_clone)))
  related <- moire:::related_matrix(fit$chains, 12, TRUE, FALSE)
  for (clone in 1:2) {
    carriers <- which(data$sample_clone == clone)
    expect_gt(length(unique(labels[carriers])), 1)
    expect_true(all(related[carriers, carriers] == 1))
  }
})
