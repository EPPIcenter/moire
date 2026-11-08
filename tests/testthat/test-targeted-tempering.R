# Targeted tempering (ADR-0016, ticket 14): a chain at temperature beta
# targets p(x) L_S(x)^beta L_rest(x), S the tempered samples. The exact
# probes run on a chain at beta = 0.3 with S a strict subset of the
# samples, where every probe scores the tempered joint from scratch
# (ChainProbe::fresh, each sample's likelihood at its own temperature): a
# move that reads the chain's temperature where it should read a sample's
# targets neither the posterior nor pi_beta, and goes red. Planted errors
# and what each probe gave on them are in ADR-0016, "Ticket 14".

# probe_args() with S the samples at positions `tempered`, and the chain at
# `temp`.
tempered_args <- function(data, tempered, temp = 0.3, ...) {
  args <- probe_args(data, tempered_samples = data$sample_ids[tempered], ...)
  args$pt_chains <- temp
  args
}

# label_kernel_probe() checks the group conditional only at the related
# groups its chain has formed, which depends on the chain's path. Run it on
# the given seed and then the next ones until a group has been checked,
# with the accuracy expectations in `check` on every run.
label_probe_with_groups <- function(args, sweeps, check, attempts = 5L) {
  first <- args$seed
  for (k in seq_len(attempts)) {
    args$seed <- first + k - 1L
    res <- moire:::label_kernel_probe(args, sweeps = sweeps,
                                      split_merge_attempts = 200)
    check(res)
    if (res$groups_checked > 0) {
      break
    }
  }
  res
}

tempering_probe_p_value <- function(count, prob) {
  expected <- prob * sum(count)
  big <- expected >= 5
  obs <- c(count[big], sum(count[!big]))
  ex <- c(expected[big], sum(expected[!big]))
  stats::pchisq(sum((obs - ex)^2 / ex), length(obs) - 1, lower.tail = FALSE)
}

tempering_probe_data <- function(num_samples, missing = TRUE) {
  set.seed(1)
  sim <- moire::simulate_data(
    coi_rate = 1, num_samples = num_samples,
    locus_freq_alphas = list(rep(1, 2), rep(1, 3)),
    epsilon_pos = 0.01, epsilon_neg = 0.1
  )
  if (missing) {
    sim$is_missing[2, num_samples] <- TRUE
  }
  sim
}

test_that("tempered_samples takes sample IDs and turns targeting on", {
  data <- tempering_probe_data(4)
  resolved <- moire:::resolve_mcmc_args(data,
    tempered_samples = data$sample_ids[c(3, 1)], pt_chains = 2
  )
  expect_true(resolved$args$targeted_tempering)
  expect_identical(resolved$args$tempered_samples, c(3L, 1L))
  expect_true(resolved$model$targeted_tempering)
  expect_error(
    moire:::resolve_mcmc_args(data, tempered_samples = "not a sample"),
    "tempered_samples"
  )
  expect_error(
    moire:::resolve_mcmc_args(data, targeted_tempering = TRUE,
                              tempering_freeze_fraction = 1.5),
    "tempering_freeze_fraction"
  )
  expect_false(moire:::resolve_mcmc_args(data)$model$targeted_tempering)
})

test_that("the tempered samples are the ones outside the main population and in large groups", {
  data <- tempering_probe_data(8, missing = FALSE)
  z <- c(0L, 0L, 0L, 0L, 0L, 1L, 0L, 2L)
  # Without clone sharing, the samples outside the main population.
  args <- probe_args(data, num_populations = 3L)
  expect_identical(moire:::tempered_choice_probe(args, z, list(), integer(0), 3L),
                   c(6L, 8L))
  # A family of three carriers (samples 1 to 3, through two clones) is
  # tempered at a minimum of 3, a clone of two carriers alone (4 and 5) is
  # not; at a minimum of 2 both are.
  args <- probe_args(data, num_populations = 3L, clone_sharing = TRUE,
                     clone_families = TRUE)
  carriers <- list(c(0L, 1L), c(1L, 2L), c(3L, 4L))
  family <- c(0L, 0L, 1L)
  expect_identical(moire:::tempered_choice_probe(args, z, carriers, family, 3L),
                   c(1L, 2L, 3L, 6L, 8L))
  expect_identical(moire:::tempered_choice_probe(args, z, carriers, family, 2L),
                   c(1L, 2L, 3L, 4L, 5L, 6L, 8L))
  # With families held, a clone's carriers.
  expect_identical(
    moire:::tempered_choice_probe(args, z, carriers, c(-1L, -1L, -1L), 3L,
                                  hold_families = TRUE),
    c(6L, 8L)
  )
})

test_that("a fit records the tempered samples and when they were frozen", {
  set.seed(2)
  data <- moire::simulate_data(
    coi_rate = 1.5, num_samples = 12,
    locus_freq_alphas = replicate(4, rep(1, 4), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.1
  )
  fit <- moire::run_mcmc(data,
    verbose = FALSE, burnin = 20, samples_per_chain = 10, pt_chains = 3,
    num_populations = 2L, population_concentration = 1,
    targeted_tempering = TRUE, tempering_freeze_fraction = 0.5, seed = 3L
  )
  chain <- fit$chains[[1]]
  expect_identical(chain$tempering_frozen_at, 10L)
  expect_true(all(chain$tempered_samples %in% data$sample_ids))
  fit <- moire::run_mcmc(data,
    verbose = FALSE, burnin = 20, samples_per_chain = 10, pt_chains = 3,
    tempered_samples = data$sample_ids[c(2, 5)], seed = 3L
  )
  expect_identical(fit$chains[[1]]$tempering_frozen_at, 0L)
  expect_identical(fit$chains[[1]]$tempered_samples, data$sample_ids[c(2, 5)])
  # Off, the fit has neither field.
  fit <- moire::run_mcmc(data,
    verbose = FALSE, burnin = 5, samples_per_chain = 5, pt_chains = 2, seed = 3L
  )
  expect_null(fit$chains[[1]]$tempered_samples)
})

# Each sample's conditional of m given e and e's marginal (related
# strains), its (J, B) conditional and psi's target (co-transmission), on a
# chain at 0.3 tempering three of six samples, against the fresh joint.
test_that("the within-host moves target the tempered joint", {
  set.seed(1)
  for (co_transmission in c(FALSE, TRUE)) {
    data <- moire::simulate_data(
      coi_rate = 2, num_samples = 6,
      locus_freq_alphas = replicate(3, rep(1, 4), simplify = FALSE),
      epsilon_pos = 0.01, epsilon_neg = 0.1,
      co_transmission_fraction = 0.4, co_transmission_duplication = 1 / 3
    )
    args <- tempered_args(data, 1:3,
      burnin = 20, max_coi = 6, co_transmission = co_transmission
    )
    res <- moire:::tempered_target_probe(args, sweeps = 10)
    expect_equal(res$temp, 0.3, tolerance = 1e-6)
    expect_identical(res$tempered, 3L)
    expect_lt(res$drift, 1e-3)
    expect_lt(res$eff_coi_conditional, 1e-4)
    expect_lt(res$eff_coi_marginal, 1e-3)
    expect_lt(res$jb_conditional, 1e-4)
    expect_lt(res$psi_target, 1e-3)
  }
})

# The clone moves one by one (the slot move's new clone draws its family) on clone_slot_probe's four samples, two of them
# tempered.
test_that("the clone moves keep the tempered clone posterior", {
  data <- tempering_probe_data(4, missing = FALSE)
  args <- tempered_args(data, c(1, 3),
    clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 2L
  )
  draws <- c(slots = 40000L, founders = 40000L, families = 40000L,
             split_merge = 100000L)
  for (move in names(draws)) {
    res <- moire:::clone_slot_probe(args,
      coi = rep(1L, 4), z = rep(0L, 4),
      latent = list(list(0L, 1L), list(0L, 1L), list(0L, 2L), list(0L, 2L)),
      rho = 0.9, gamma = 3, eta = 0.1, draws = draws[[move]], move = move,
      xi = 0.6, group_drift = 0.6, shuffle_ids = move != "founders"
    )
    expect_gt(res$moved, draws[[move]] / 10)
    expect_lt(res$joint_spread, 1e-3)
    expect_lt(res$drift, 1e-3)
    expect_identical(res$outside, 0L)
    expect_gt(tempering_probe_p_value(res$count, res$prob), 1e-4)
  }
  # The split-merge where clones of three carriers hold much of the mass,
  # so that its allocation scores tempered and untempered carriers of one
  # clone together.
  data <- tempering_probe_data(4, missing = FALSE)
  args <- tempered_args(data, c(1, 4),
    clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 2L
  )
  res <- moire:::clone_slot_probe(args,
    coi = rep(1L, 4), z = rep(0L, 4),
    latent = c(rep(list(list(0L, 1L)), 3), list(list(1L, 1L))),
    rho = 0.9, gamma = 3, eta = 0.1, draws = 40000L, move = "split_merge",
    xi = 0.6
  )
  expect_gt(res$moved, 10000L)
  expect_lt(res$joint_spread, 1e-3)
  expect_identical(res$outside, 0L)
  expect_gt(tempering_probe_p_value(res$count, res$prob), 1e-4)
})

# The group-label move, whose conditional sums each carrier's tempered
# transmission terms per joint founder class: one family group of four
# carriers, two of them tempered.
test_that("the group-label move keeps its tempered conditional", {
  sc <- list(
    coi = c(2L, 1L, 1L, 1L),
    latent = list(
      list(c(0L, 1L), c(0L, 2L)), list(0L, 1L), list(1L, 2L), list(1L, 1L)
    ),
    carried = list(c(0L, 2L), 0L, 1L, 1L), family = c(0L, 0L, 1L)
  )
  tables <- list(
    list(c(0.8, 0.2), c(0.6, 0.3, 0.1)), list(c(0.5, 0.5), c(0.2, 0.2, 0.6))
  )
  args <- tempered_args(tempering_probe_data(4), c(1, 3),
    clone_sharing = TRUE, clone_families = TRUE,
    max_shared_clones = 2L, num_populations = 2L
  )
  res <- moire:::group_label_probe(args,
    coi = sc$coi, z = rep(0L, 4), latent = sc$latent,
    carried = sc$carried, family = sc$family, tables = tables,
    eta = 0.1, draws = 40000L, group_drift = 0.6
  )
  by_population <- tapply(res$prob, sub(":.*", "", res$key), sum)
  expect_gt(min(by_population), 0.1)
  expect_identical(res$capped, 0L)
  expect_identical(res$outside, 0L)
  expect_lt(res$drift, 1e-3)
  expect_gt(tempering_probe_p_value(res$count, res$prob), 1e-4)
})

# The COI and latent-genotype moves with the clone state, one of two
# samples tempered.
test_that("the COI and latent-genotype moves keep the tempered joint", {
  set.seed(1)
  data <- moire::simulate_data(
    coi_rate = 1.5, num_samples = 2, locus_freq_alphas = list(rep(1, 2)),
    epsilon_pos = 0.05, epsilon_neg = 0.1
  )
  args <- tempered_args(data, 1,
    clone_sharing = TRUE, clone_families = TRUE,
    max_shared_clones = 2L, max_coi = 3L
  )
  for (moves in list("m", "latent")) {
    res <- moire:::coi_slot_probe(args,
      z = c(0L, 0L), rho = 0.6, gamma = 1.5, eta = 0.1, draws = 100000L,
      moves = moves, xi = 0.6, group_drift = 0.4, coi_rate = 2
    )
    expect_lt(res$joint_spread, 1e-3)
    expect_lt(res$drift, 1e-3)
    expect_identical(res$outside, 0L)
    expect_gt(res$moved, 5000L)
    expect_gt(tempering_probe_p_value(res$count, res$prob), 1e-4)
  }
})

# The label moves (Metropolized ratio, Gibbs conditional, group conditional,
# population split-merge) against the tempered joint, ten of thirty
# samples tempered.
test_that("the label moves score the tempered joint", {
  set.seed(1)
  data <- moire::simulate_data(
    coi_rate = 3, num_samples = 30,
    locus_freq_alphas = replicate(4, rep(1, 6), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.1,
    clone_sharing_fraction = 0.8, clone_concentration = 2,
    clone_families = TRUE, group_drift = 0.2
  )
  args <- tempered_args(data, seq(1, 30, by = 3),
    num_populations = 3, population_concentration = 1,
    clone_sharing = TRUE, clone_families = TRUE, max_coi = 8
  )
  res <- label_probe_with_groups(args, sweeps = 30, check = function(res) {
    expect_lt(res$start_drift, 1e-3)
    expect_lt(res$mh_ratio, 1e-3)
    expect_lt(res$gibbs_membership, 1e-4)
    expect_lt(res$group_membership, 1e-4)
    expect_lt(res$after_groups, 1e-3)
    expect_lt(res$after_split_merge, 1e-3)
    expect_gt(res$mh_accepts + res$split_accepts + res$merge_accepts +
                res$group_moves, 0)
  })
  expect_gt(res$groups_checked, 0)
})

# The swap between rungs at 1 and 0.3 with two of four samples tempered
# (swap_probe): from exact draws of each rung's clone posterior, a swap on
# the tempered samples' likelihood leaves exact draws at each temperature.
test_that("the swap keeps each rung's tempered posterior", {
  data <- tempering_probe_data(4, missing = FALSE)
  args <- tempered_args(data, c(1, 3),
    clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 2L
  )
  args$pt_chains <- c(1, 0.3)
  draws <- 40000L
  res <- moire:::swap_probe(args,
    coi = rep(1L, 4), z = rep(0L, 4),
    latent = list(list(0L, 1L), list(0L, 1L), list(0L, 2L), list(0L, 2L)),
    rho = 0.9, gamma = 3, eta = 0.1, draws = draws
  )
  # The rungs differ, and swaps are neither always nor never accepted.
  expect_gt(sum(abs(res$prob_cold - res$prob_hot)), 0.1)
  expect_gt(res$accepted, draws / 20)
  expect_lt(res$accepted, draws * 0.95)
  expect_identical(res$outside, 0L)
  expect_gt(tempering_probe_p_value(res$count_cold, res$prob_cold), 1e-4)
  expect_gt(tempering_probe_p_value(res$count_hot, res$prob_hot), 1e-4)
})

# Transmission tempering (ADR-0016, ticket 15): a chain at beta targets
# p(x) prod_{i in S} T_i(x)^beta O_i(x) L_rest(x), T_i and O_i sample i's
# transmission and observation terms, and swaps read the tempered samples'
# transmission terms alone. The probes below rerun ticket 14's on that
# target (ChainProbe::fresh keeps the observation terms at 1), and
# coi_swap_probe swaps between rungs whose states differ in their latent
# genotypes, where the observation terms move.
transmission_args <- function(data, tempered, temp = 0.3, ...) {
  tempered_args(data, tempered, temp, tempering_terms = "transmission", ...)
}

test_that("tempering_terms is likelihood or transmission", {
  data <- tempering_probe_data(4)
  resolved <- moire:::resolve_mcmc_args(data,
    tempered_samples = data$sample_ids[1], tempering_terms = "transmission"
  )
  expect_identical(resolved$args$tempering_terms, "transmission")
  expect_identical(resolved$model$tempering_terms, "transmission")
  expect_identical(
    moire:::resolve_mcmc_args(data, targeted_tempering = TRUE)$model$tempering_terms,
    "likelihood"
  )
  expect_identical(moire:::resolve_mcmc_args(data)$model$tempering_terms, NA_character_)
  expect_error(
    moire:::resolve_mcmc_args(data, targeted_tempering = TRUE,
                              tempering_terms = "observation"),
    "tempering_terms"
  )
  expect_warning(
    moire:::resolve_mcmc_args(data, tempering_terms = "transmission"),
    "tempering_terms"
  )
})

test_that("the within-host moves target the transmission-tempered joint", {
  set.seed(1)
  for (co_transmission in c(FALSE, TRUE)) {
    data <- moire::simulate_data(
      coi_rate = 2, num_samples = 6,
      locus_freq_alphas = replicate(3, rep(1, 4), simplify = FALSE),
      epsilon_pos = 0.01, epsilon_neg = 0.1,
      co_transmission_fraction = 0.4, co_transmission_duplication = 1 / 3
    )
    args <- transmission_args(data, 1:3,
      burnin = 20, max_coi = 6, co_transmission = co_transmission
    )
    res <- moire:::tempered_target_probe(args, sweeps = 10)
    expect_identical(res$tempered, 3L)
    expect_lt(res$drift, 1e-3)
    expect_lt(res$eff_coi_conditional, 1e-4)
    expect_lt(res$eff_coi_marginal, 1e-3)
    expect_lt(res$jb_conditional, 1e-4)
    expect_lt(res$psi_target, 1e-3)
  }
})

test_that("the COI and latent-genotype moves keep the transmission-tempered joint", {
  set.seed(1)
  data <- moire::simulate_data(
    coi_rate = 1.5, num_samples = 2, locus_freq_alphas = list(rep(1, 2)),
    epsilon_pos = 0.05, epsilon_neg = 0.1
  )
  args <- transmission_args(data, 1,
    clone_sharing = TRUE, clone_families = TRUE,
    max_shared_clones = 2L, max_coi = 3L
  )
  for (moves in list("m", "latent")) {
    res <- moire:::coi_slot_probe(args,
      z = c(0L, 0L), rho = 0.6, gamma = 1.5, eta = 0.1, draws = 100000L,
      moves = moves, xi = 0.6, group_drift = 0.4, coi_rate = 2
    )
    expect_lt(res$joint_spread, 1e-3)
    expect_lt(res$drift, 1e-3)
    expect_identical(res$outside, 0L)
    expect_gt(res$moved, 5000L)
    expect_gt(tempering_probe_p_value(res$count, res$prob), 1e-4)
  }
})

test_that("the clone moves keep the transmission-tempered clone posterior", {
  data <- tempering_probe_data(4, missing = FALSE)
  args <- transmission_args(data, c(1, 3),
    clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 2L
  )
  draws <- c(slots = 40000L, founders = 40000L, families = 40000L,
             split_merge = 100000L)
  for (move in names(draws)) {
    res <- moire:::clone_slot_probe(args,
      coi = rep(1L, 4), z = rep(0L, 4),
      latent = list(list(0L, 1L), list(0L, 1L), list(0L, 2L), list(0L, 2L)),
      rho = 0.9, gamma = 3, eta = 0.1, draws = draws[[move]], move = move,
      xi = 0.6, group_drift = 0.6, shuffle_ids = move != "founders"
    )
    expect_gt(res$moved, draws[[move]] / 10)
    expect_lt(res$joint_spread, 1e-3)
    expect_lt(res$drift, 1e-3)
    expect_identical(res$outside, 0L)
    expect_gt(tempering_probe_p_value(res$count, res$prob), 1e-4)
  }
})

test_that("the group-label move keeps its transmission-tempered conditional", {
  sc <- list(
    coi = c(2L, 1L, 1L, 1L),
    latent = list(
      list(c(0L, 1L), c(0L, 2L)), list(0L, 1L), list(1L, 2L), list(1L, 1L)
    ),
    carried = list(c(0L, 2L), 0L, 1L, 1L), family = c(0L, 0L, 1L)
  )
  tables <- list(
    list(c(0.8, 0.2), c(0.6, 0.3, 0.1)), list(c(0.5, 0.5), c(0.2, 0.2, 0.6))
  )
  args <- transmission_args(tempering_probe_data(4), c(1, 3),
    clone_sharing = TRUE, clone_families = TRUE,
    max_shared_clones = 2L, num_populations = 2L
  )
  res <- moire:::group_label_probe(args,
    coi = sc$coi, z = rep(0L, 4), latent = sc$latent,
    carried = sc$carried, family = sc$family, tables = tables,
    eta = 0.1, draws = 40000L, group_drift = 0.6
  )
  expect_identical(res$outside, 0L)
  expect_lt(res$drift, 1e-3)
  expect_gt(tempering_probe_p_value(res$count, res$prob), 1e-4)
})

test_that("the label moves score the transmission-tempered joint", {
  set.seed(1)
  data <- moire::simulate_data(
    coi_rate = 3, num_samples = 30,
    locus_freq_alphas = replicate(4, rep(1, 6), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.1,
    clone_sharing_fraction = 0.8, clone_concentration = 2,
    clone_families = TRUE, group_drift = 0.2
  )
  args <- transmission_args(data, seq(1, 30, by = 3),
    num_populations = 3, population_concentration = 1,
    clone_sharing = TRUE, clone_families = TRUE, max_coi = 8
  )
  res <- label_probe_with_groups(args, sweeps = 60, check = function(res) {
    expect_lt(res$start_drift, 1e-3)
    expect_lt(res$mh_ratio, 1e-3)
    expect_lt(res$gibbs_membership, 1e-4)
    expect_lt(res$group_membership, 1e-4)
    expect_lt(res$after_groups, 1e-3)
    expect_lt(res$after_split_merge, 1e-3)
  })
  expect_gt(res$groups_checked, 0)
})

# The swap between rungs at 1 and 0.3, one of two samples tempered, over
# states that differ in COI and latent genotypes as well as clones: under
# either mode a swap on the right energy leaves exact draws at each rung.
test_that("the swap keeps each rung's tempered joint when the latents move", {
  set.seed(1)
  data <- moire::simulate_data(
    coi_rate = 1.5, num_samples = 2, locus_freq_alphas = list(rep(1, 2)),
    epsilon_pos = 0.05, epsilon_neg = 0.1
  )
  draws <- 40000L
  for (terms in c("likelihood", "transmission")) {
    args <- tempered_args(data, 1,
      clone_sharing = TRUE, clone_families = TRUE,
      max_shared_clones = 2L, max_coi = 3L, tempering_terms = terms
    )
    args$pt_chains <- c(1, 0.3)
    res <- moire:::coi_swap_probe(args,
      z = c(0L, 0L), rho = 0.6, gamma = 1.5, eta = 0.1, draws = draws,
      xi = 0.6, group_drift = 0.4, coi_rate = 2
    )
    expect_gt(sum(abs(res$prob_cold - res$prob_hot)), 0.1)
    expect_gt(res$accepted, draws / 20)
    expect_lt(res$accepted, draws * 0.95)
    expect_identical(res$outside, 0L)
    expect_gt(tempering_probe_p_value(res$count_cold, res$prob_cold), 1e-4)
    expect_gt(tempering_probe_p_value(res$count_hot, res$prob_hot), 1e-4)
  }
})
