# Adaptive-tempering SMC validation oracle: beta = 0 prior
# invariance across every model layer and medium-scale smoke check.

check_prior_invariance <- function(args, cols, num_particles = 200L,
                                   sweeps = 4L, label = "") {
  res <- moire:::smc_prior_invariance_probe(
    args, num_particles = num_particles, sweeps = sweeps, num_threads = 1L
  )
  expect_true(res$all_finite, info = paste(label, "all_finite"))
  for (col in cols) {
    diff <- res$after[, col] - res$before[, col]
    sd_d <- stats::sd(diff)
    if (!is.finite(sd_d) || sd_d <= 1e-8) {
      next
    }
    z <- mean(diff) / (sd_d / sqrt(length(diff)))
    expect_lt(abs(z), 4.0,
              label = sprintf("%s [%s] paired |z| = %.2f", label, col, abs(z)))
  }
}

test_that("exact prior is invariant under beta = 0 observation-only sweeps across core models", {
  set.seed(101)
  sim <- moire::simulate_data(
    coi_rate = 1.8, num_samples = 4,
    locus_freq_alphas = list(rep(1, 3), rep(1, 3)),
    epsilon_pos = 0.02, epsilon_neg = 0.1
  )

  # 1. Relatedness model (K = 1).
  args_rel <- probe_args(
    sim, allow_relatedness = TRUE, max_coi = 4L,
    mean_coi_shape = 2, mean_coi_scale = 0.5,
    freq_sampler = "salt",
    burnin = 0L, seed = 701L
  )
  check_prior_invariance(
    args_rel,
    cols = c("mean_coi", "lam_coi", "mean_r", "mean_eps_pos", "mean_eps_neg", "tx_llik"),
    label = "relatedness"
  )

  # 2. Co-transmission model (joint rejection of (lambda, omega, J, B)).
  args_cotx <- probe_args(
    sim, co_transmission = TRUE, max_coi = 4L,
    mean_coi_shape = 2, mean_coi_scale = 0.5,
    omega_alpha = 2, omega_beta = 3, psi_alpha = 2, psi_beta = 4,
    freq_sampler = "salt",
    burnin = 0L, seed = 702L
  )
  check_prior_invariance(
    args_cotx,
    cols = c("mean_coi", "lam_coi", "mean_b", "psi", "omega", "tx_llik"),
    label = "co_transmission"
  )

  # 3. Unlabelled K = 2 F-model with hierarchical drift and sampled ancestor.
  args_fmod <- probe_args(
    sim, num_populations = 2L, population_concentration = 1,
    hierarchical_drift = TRUE, sample_ancestral = TRUE,
    allow_relatedness = TRUE, max_coi = 3L,
    mean_coi_shape = 2, mean_coi_scale = 0.5,
    split_merge_interval = 1L, label_gibbs_interval = 1L,
    freq_sampler = "salt",
    burnin = 0L, seed = 703L
  )
  check_prior_invariance(
    args_fmod,
    cols = c("mean_coi", "lam_coi", "occupied_pops", "mean_drift", "tx_llik"),
    label = "f_model_hierarchical"
  )
})

test_that("exact prior is invariant under beta = 0 sweeps for count obs, site field, and clone families", {
  # 4. Count observation model with within-host evenness kappa.
  set.seed(104)
  sim_cnt <- moire::simulate_data(
    coi_rate = 1.6, num_samples = 4,
    locus_freq_alphas = list(rep(1, 3), rep(1, 3)),
    epsilon_pos = 0.02, epsilon_neg = 0.1,
    read_depth = c(500, 1000), within_host_evenness = 1.0,
    detection_floor = 0.01
  )
  args_cnt <- probe_args(
    sim_cnt, count_observation = TRUE, allow_relatedness = TRUE, max_coi = 4L,
    mean_coi_shape = 2, mean_coi_scale = 0.5,
    freq_sampler = "salt", within_host_sampler = "rw",
    burnin = 0L, seed = 704L
  )
  check_prior_invariance(
    args_cnt,
    cols = c("mean_coi", "mean_log_kappa", "kappa_mu", "kappa_sigma", "tx_llik"),
    label = "count_observation"
  )

  # 5. Site field over known sites.
  set.seed(105)
  sim_sf <- moire::simulate_data(
    coi_rate = 1.5, num_samples = 4,
    locus_freq_alphas = list(rep(1, 3), rep(1, 3)),
    epsilon_pos = 0.02, epsilon_neg = 0.1
  )
  coords <- matrix(c(0, 0, 10, 0), nrow = 2, byrow = TRUE,
                   dimnames = list(c("A", "B"), c("x", "y")))
  args_sf <- probe_args(
    sim_sf, population_labels = c("A", "A", "B", "B"),
    site_coordinates = coords, site_field = TRUE,
    allow_relatedness = TRUE, max_coi = 3L,
    mean_coi_shape = 2, mean_coi_scale = 0.5,
    site_field_sampler = "rw",
    burnin = 0L, seed = 705L
  )
  check_prior_invariance(
    args_sf,
    cols = c("mean_coi", "sf_var", "sf_log_len", "sf_nugget", "tx_llik"),
    label = "site_field"
  )

  # 6. Clone families with descent_share, outcross, free_origin, and parent_sides.
  set.seed(106)
  sim_fam <- moire::simulate_data(
    coi_rate = 1.5, num_samples = 4,
    locus_freq_alphas = list(rep(1, 3), rep(1, 3)),
    epsilon_pos = 0.02, epsilon_neg = 0.1
  )
  args_fam <- probe_args(
    sim_fam,
    population_labels = c("A", "A", "B", "B"),
    allow_relatedness = FALSE,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 2L,
    descent_share = TRUE,
    outcross = TRUE,
    free_origin = TRUE,
    parent_sides = TRUE,
    max_coi = 3L,
    max_shared_clones = 2L,
    mean_coi_shape = 2,
    mean_coi_scale = 0.5,
    clone_fill_alpha = 2,
    clone_fill_beta = 2,
    clone_concentration_shape = 2,
    clone_concentration_rate = 1,
    founder_mismatch_alpha = 1,
    founder_mismatch_beta = 9,
    family_join_alpha = 2,
    family_join_beta = 2,
    descent_share_alpha = 2,
    descent_share_beta = 2,
    freq_sampler = "salt",
    burnin = 0L,
    seed = 706L
  )
  check_prior_invariance(
    args_fam,
    cols = c("mean_coi", "n_clones", "n_shared", "n_filled", "clone_fill",
             "clone_conc", "founder_mismatch", "n_families_2plus",
             "n_partial", "n_outcross", "n_sided", "mean_likeness", "tx_llik"),
    num_particles = 160L,
    sweeps = 3L,
    label = "clone_families_full"
  )
})

test_that("SMC oracle scales cleanly to a 20-sample fixture intractable for enumeration", {
  set.seed(1)
  sim <- moire::simulate_data(
    coi_rate = 2.5, num_samples = 20,
    locus_freq_alphas = replicate(8, rep(1, 5), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.1,
    clone_sharing_fraction = 0.6, clone_concentration = 2,
    clone_families = TRUE, group_drift = 0.6, family_joining_rate = 2 / 3
  )
  args <- probe_args(
    sim,
    allow_relatedness = TRUE,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 2L,
    max_coi = 8L,
    freq_sampler = "salt",
    burnin = 0L,
    seed = 505L
  )
  smc <- moire:::smc_oracle_probe(
    args,
    num_particles = 16L,
    rejuv_sweeps = 1L,
    ess_fraction = 0.5,
    replicates = 1L
  )
  expect_true(is.finite(smc$log_z))
  expect_true(is.finite(smc$log_z_se) && smc$log_z_se > 0)
  expect_equal(tail(smc$betas, 1), 1, tolerance = 1e-12)
  expect_gt(smc$n_stages, 1L)
  expect_false(smc$hit_max_stages)
  expect_false(smc$nonfinite_exit)
  expect_true(all(is.finite(smc$mean_coi)))
  expect_true(all(is.finite(smc$mean_relatedness)))
})
