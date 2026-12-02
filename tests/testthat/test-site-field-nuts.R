# Unit tests for Helmert ILR, exact reverse-mode adjoints for
# TransmissionProcess and UrnFounderLaw, and site_field_sampler = "nuts".

nuts_test_data <- function() {
  set.seed(11)
  moire::simulate_data(
    coi_rate = 2, num_samples = 25,
    locus_freq_alphas = replicate(4, rep(1, 5), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.1,
    clone_sharing_fraction = 0.5, clone_concentration = 2
  )
}

nuts_test_labels <- function(data) {
  setNames(rep(1:4, length.out = length(data$sample_ids)), data$sample_ids)
}

nuts_test_coords <- cbind(c(0, 10, 20, 10), c(0, 0, 5, 15))

test_that("Helmert ILR round-trip, orthogonality, Jacobian, and VJP are exact", {
  set.seed(101)
  for (k in c(2L, 3L, 5L, 12L, 30L, 50L)) {
    raw <- rgamma(k, shape = 1.5)
    p <- raw / sum(raw)
    res <- moire:::helmert_ilr_probe(p, eps = 1e-5)
    expect_lt(res$roundtrip_err, 1e-13)
    expect_lt(res$ortho_err, 1e-13)
    det_num <- determinant(res$jacobian_matrix, logarithm = TRUE)
    expect_lt(abs(res$log_jac_analytic - as.numeric(det_num$modulus)), 1e-7)
    expect_lt(res$vjp_err, 1e-7)
  }
})

test_that("TransmissionProcess reverse-mode gradients match central finite differences", {
  set.seed(202)
  num_alleles <- 12L
  p <- rgamma(num_alleles, shape = 2.0)
  p <- p / sum(p)

  # Plain transmission across |g| = 1..8, both point-mass and stochastic laws.
  for (g_size in 1:8) {
    latent <- seq_len(g_size) - 1L
    laws <- list(
      list(base = max(g_size, 1L), trials = 0L, rate = 0.0),
      list(base = 1L, trials = max(g_size + 3L, 8L), rate = 0.65),
      list(base = 2L, trials = max(g_size + 2L, 6L), rate = 0.35)
    )
    for (lw in laws) {
      res <- moire:::transmission_grad_probe(
        latent, p, lw$base, lw$trials, lw$rate, integer(0), 0.02, eps = 1e-6
      )
      expect_lt(abs(res$log_lik - res$log_lik_float_ref), 1e-5)
      expect_lt(res$max_rel_err, 1e-7)
    }
  }

  # Very rare allele frequencies (exercises log-space underflow fallback).
  p_rare <- c(rep(1e-4, 4), rep((1 - 4e-4) / 8, 8))
  res_rare <- moire:::transmission_grad_probe(
    0:3, p_rare, 1L, 12L, 0.5, integer(0), 0.02, eps = 1e-7
  )
  expect_lt(res_rare$max_rel_err, 1e-6)

  # With shared-clone founders (1..4 founders: repeated, covered, uncovered, mismatched).
  founder_cases <- list(
    list(latent = 0L, founders = c(0L)),
    list(latent = 0L, founders = c(0L, 0L, 3L)),
    list(latent = 0L, founders = c(4L, 5L)),
    list(latent = c(0L, 1L), founders = c(0L)),
    list(latent = c(0L, 1L), founders = c(0L, 1L)),
    list(latent = c(0L, 1L, 2L), founders = c(0L, 0L, 5L)),
    list(latent = 0:4, founders = c(0L, 2L, 7L, 2L)),
    list(latent = 0:6, founders = c(1L, 3L, 5L, 8L)),
    list(latent = 0:7, founders = c(0L, 1L, 2L, 3L))
  )
  for (fc in founder_cases) {
    res <- moire:::transmission_grad_probe(
      fc$latent, p, 1L, 10L, 0.6, fc$founders, 0.08, eps = 1e-6
    )
    expect_lt(abs(res$log_lik - res$log_lik_float_ref), 1e-5)
    expect_lt(res$max_rel_err, 1e-7)
  }

  # Clone-slot raised lineage law (ADR-0014 amended 2026-11-29): num_founders = 2, 3
  # at m = 3, 4 (base = 1, trials = m - 1) and r = 0.4 (rate = 0.6), including
  # exact boundary m == num_founders (where r drops out) and num_founders > m (-Inf).
  raised_cases <- list(
    list(latent = 0L, founders = c(0L, 2L), m = 3L),
    list(latent = c(0L, 1L), founders = c(0L, 2L), m = 3L),
    list(latent = c(0L, 1L, 2L), founders = c(0L, 2L), m = 4L),
    list(latent = 0L, founders = c(0L, 1L, 2L), m = 3L),
    list(latent = c(0L, 1L), founders = c(0L, 1L, 4L), m = 3L),
    list(latent = c(0L, 1L, 2L), founders = c(0L, 1L, 4L), m = 4L)
  )
  for (rc in raised_cases) {
    res <- moire:::transmission_grad_probe(
      rc$latent, p, 1L, rc$m - 1L, 0.6, rc$founders, 0.1, eps = 1e-6
    )
    expect_lt(abs(res$log_lik - res$log_lik_float_ref), 1e-5)
    expect_lt(res$max_rel_err, 1e-7)
  }
  # At m == |F|, changing r leaves the raised law (point mass at |F|) unchanged.
  res_r1 <- moire:::transmission_grad_probe(
    c(0L, 1L), p, 1L, 2L, 0.2, c(0L, 1L, 4L), 0.1, eps = 1e-6
  )
  res_r2 <- moire:::transmission_grad_probe(
    c(0L, 1L), p, 1L, 2L, 0.8, c(0L, 1L, 4L), 0.1, eps = 1e-6
  )
  expect_equal(res_r1$log_lik, res_r2$log_lik, tolerance = 1e-14)
  expect_equal(res_r1$grad_analytic, res_r2$grad_analytic, tolerance = 1e-14)
  # More founders than max_lineages -> -Inf.
  res_over <- moire:::transmission_grad_probe(
    c(0L, 1L), p, 1L, 1L, 0.6, c(0L, 1L, 4L), 0.1, eps = 1e-6
  )
  expect_true(is.infinite(res_over$log_lik) && res_over$log_lik < 0)
  expect_true(is.infinite(res_over$log_lik_float_ref) && res_over$log_lik_float_ref < 0)
})

test_that("UrnFounderLaw reverse-mode gradients match central finite differences", {
  set.seed(303)
  p <- rgamma(8, shape = 1.8)
  p <- p / sum(p)
  q_out <- rgamma(8, shape = 1.5)
  q_out <- q_out / sum(q_out)

  # 1. Urn law (parents = 0)
  for (f_vec in list(c(0L), c(0L, 0L, 2L), c(0L, 1L, 2L, 3L, 1L))) {
    res <- moire:::founder_law_grad_probe(
      p, f_vec, parents = 0L, drift = 0.55, mismatch = 0.02,
      shares_in = NULL, fresh_in = NULL, outcross_in = NULL,
      likeness = 0.0, sides_in = NULL, eps = 1e-6
    )
    expect_lt(abs(res$log_mass - res$log_mass_ref), 1e-5)
    expect_lt(res$table_max_rel_err, 1e-7)
  }

  # 2. 2-parent and 3-parent plain
  for (mp in c(2L, 3L)) {
    for (f_vec in list(c(1L), c(0L, 1L, 0L, 2L))) {
      res <- moire:::founder_law_grad_probe(
        p, f_vec, parents = mp, drift = 0.5, mismatch = 0.05,
        shares_in = NULL, fresh_in = NULL, outcross_in = NULL,
        likeness = 0.0, sides_in = NULL, eps = 1e-6
      )
      expect_lt(abs(res$log_mass - res$log_mass_ref), 1e-5)
      expect_lt(res$table_max_rel_err, 1e-7)
    }
  }

  # 3. 2-parent with descent_share, two-origin fresh, outcross, likeness, and sides
  f_vec <- c(0L, 1L, 0L, 2L, 3L, 2L)
  shares <- c(0.95, 0.95, 0.5, 0.4, 0.5, 0.5)
  fresh <- q_out[f_vec + 1L]
  outcross <- c(0L, 0L, 0L, 0L, 1L, 1L)
  sides <- c(1L, 2L, 0L, 1L, 2L, 2L)

  for (lik in c(0.0, 0.4)) {
    for (use_fresh in c(FALSE, TRUE)) {
      res <- moire:::founder_law_grad_probe(
        p, f_vec, parents = 2L, drift = 0.5, mismatch = 0.05,
        shares_in = shares,
        fresh_in = if (use_fresh) fresh else NULL,
        outcross_in = outcross,
        likeness = lik,
        sides_in = sides,
        eps = 1e-6
      )
      expect_lt(abs(res$log_mass - res$log_mass_ref), 1e-5)
      expect_lt(res$table_max_rel_err, 1e-7)
      if (use_fresh) {
        expect_lt(res$fresh_max_rel_err, 1e-7)
      }
    }
  }

  # Single founder with descent_share + fresh
  res1 <- moire:::founder_law_grad_probe(
    p, c(2L), parents = 2L, drift = 0.5, mismatch = 0.05,
    shares_in = c(0.4), fresh_in = c(q_out[3L]),
    outcross_in = NULL, likeness = 0.3, sides_in = NULL, eps = 1e-6
  )
  expect_lt(abs(res1$log_mass - res1$log_mass_ref), 1e-5)
  expect_lt(res1$table_max_rel_err, 1e-7)
  expect_lt(res1$fresh_max_rel_err, 1e-7)
})

test_that("all three site_field NUTS potentials match finite differences and posterior assembly on live Chains", {
  data <- nuts_test_data()
  labels <- nuts_test_labels(data)

  # Plain site_field (untempered)
  args_plain <- probe_args(
    data, population_labels = labels, site_field = TRUE,
    site_coordinates = nuts_test_coords, site_field_sampler = "nuts",
    burnin = 20, seed = 7L
  )
  res_plain <- moire:::site_field_grad_probe(args_plain, sweeps_before = 8L, eps = 1e-6)
  expect_lt(res_plain$joint$max_rel_err, 1e-7)
  expect_lt(res_plain$anc_held_max_rel_err, 1e-7)
  expect_lt(res_plain$hyper_centered$max_rel_err, 1e-7)
  expect_lt(res_plain$joint_assembly_err, 1e-4)
  expect_lt(res_plain$anc_held_assembly_err, 1e-4)
  expect_lt(res_plain$hyper_centered_assembly_err, 1e-4)

  # Tempered plain site_field (guards against wrong tempering weights)
  res_temp <- moire:::site_field_grad_probe(
    args_plain, sweeps_before = 8L, eps = 1e-6, temperature = 0.6
  )
  expect_lt(res_temp$joint$max_rel_err, 1e-7)
  expect_lt(res_temp$joint_assembly_err, 1e-4)
  expect_lt(res_temp$anc_held_assembly_err, 1e-4)
  expect_lt(res_temp$hyper_centered_assembly_err, 1e-4)

  # Full parent-law stack: clones + families + 2 parents + free_origin +
  # descent_share + outcross + parent_sides + non-flat parent_likeness.
  # Run enough sweeps with generous partial/outcross priors so live families,
  # partial members (descent_share), and cross-site outsiders (fresh routing)
  # are all active when gradients and posterior assembly are checked.
  args_full <- probe_args(
    data, population_labels = labels, site_field = TRUE,
    site_coordinates = nuts_test_coords, site_field_sampler = "nuts",
    clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
    free_origin = TRUE,
    clone_fill_alpha = 5, clone_fill_beta = 1,
    family_join_alpha = 5, family_join_beta = 1,
    descent_share = TRUE, descent_share_alpha = 5, descent_share_beta = 1,
    outsider_local_alpha = 1, outsider_local_beta = 5,
    # Low outcross_concentration keeps the outcross branch populated under the
    # raised clone-strain lineage law so the outcross adjoints stay exercised.
    outcross = TRUE, outcross_concentration = 0.3,
    parent_likeness_alpha = 2, parent_likeness_beta = 3,
    parent_sides = TRUE, member_side_alpha = 3, member_side_beta = 2,
    partial_side_alpha = 3, partial_side_beta = 2,
    max_coi = 6, burnin = 40, seed = 1L
  )
  res_full <- moire:::site_field_grad_probe(
    args_full, sweeps_before = 30L, eps = 1e-6, temperature = 0.75
  )
  expect_gt(res_full$num_families, 0L)
  expect_gt(res_full$num_partial, 0L)
  expect_gt(res_full$num_outsiders, 0L)
  expect_gt(res_full$num_outcross, 0L)
  expect_lt(res_full$joint$max_rel_err, 1e-7)
  expect_lt(res_full$anc_held_max_rel_err, 1e-7)
  expect_lt(res_full$hyper_centered$max_rel_err, 1e-7)
  expect_lt(res_full$joint_assembly_err, 1e-4)
  expect_lt(res_full$anc_held_assembly_err, 1e-4)
  expect_lt(res_full$hyper_centered_assembly_err, 1e-4)
})

test_that("site_field_sampler = 'nuts' keeps all Chain caches consistent across moves", {
  data <- nuts_test_data()
  labels <- nuts_test_labels(data)
  for (mode in c("none", "clones", "kin_tables", "descent", "outcross")) {
    descent <- mode %in% c("descent", "outcross")
    extra <- if (mode != "none") {
      list(
        clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
        free_origin = TRUE, max_coi = 6,
        kin_table_moves = mode %in% c("kin_tables", "descent", "outcross"),
        descent_share = descent, descent_share_beta = 1,
        outcross = mode == "outcross", outcross_concentration = 0.3
      )
    } else {
      list()
    }
    args <- do.call(probe_args, c(list(
      data, population_labels = labels, site_field = TRUE,
      site_coordinates = nuts_test_coords, site_field_sampler = "nuts",
      burnin = 15, seed = 13L
    ), extra))
    res <- moire:::sweep_state_probe(args, sweeps = 25)
    bad <- res[res$fresh > 1e-3 | res$saved > 0 | res$total > 1e-3, ]
    expect_identical(nrow(bad), 0L, label = paste(mode, paste(bad$move, collapse = ", ")))
  }
})

test_that("site_field_sampler options are validated and checkpoint resume is bit-identical", {
  data <- nuts_test_data()
  labels <- nuts_test_labels(data)
  resolve <- function(...) moire:::resolve_mcmc_args(data, seed = 1L, ...)

  r_def <- resolve(population_labels = labels, site_field = TRUE,
                   site_coordinates = nuts_test_coords)
  expect_identical(r_def$args$site_field_sampler, "nuts")
  expect_true(r_def$args$site_field_use_nuts)
  expect_false(r_def$args$freq_use_nuts)

  r_rw <- resolve(population_labels = labels, site_field = TRUE,
                  site_coordinates = nuts_test_coords,
                  site_field_sampler = "rw")
  expect_identical(r_rw$args$site_field_sampler, "rw")
  expect_false(r_rw$args$site_field_use_nuts)

  expect_error(
    resolve(population_labels = labels, site_field = TRUE,
            site_coordinates = nuts_test_coords, site_field_sampler = "hmc"),
    '`site_field_sampler` must be "rw" or "nuts"'
  )
  expect_no_warning(r_off <- resolve(site_field = FALSE))
  expect_false(r_off$args$site_field_use_nuts)
  expect_warning(resolve(site_field = FALSE, site_field_sampler = "rw"),
                 "no effect without `site_field = TRUE`")

  # Checkpoint trace across both burnin and post-burnin windows: bit-identical.
  args <- probe_args(
    data, population_labels = labels, site_field = TRUE,
    site_coordinates = nuts_test_coords, site_field_sampler = "nuts",
    clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
    free_origin = TRUE, descent_share = TRUE, max_coi = 6,
    burnin = 12, samples_per_chain = 18, seed = 17L
  )
  tr <- moire:::checkpoint_trace_probe(args, sweeps = 24L, checkpoint_every = 6L)
  expect_identical(tr$in_place, tr$resumed)

  # Fresh reload via sweep_state_probe(reload_every = 4L) keeps all caches current.
  rel <- moire:::sweep_state_probe(args, sweeps = 16L, reload_every = 4L)
  expect_true("reload" %in% rel$move)
  bad_rel <- rel[rel$fresh > 1e-3 | rel$saved > 0 | rel$total > 1e-3, ]
  expect_identical(nrow(bad_rel), 0L)

  # Strict adaptation freeze at iteration >= burnin: step_size and mass matrix
  # must not change after sweep 12.
  st_after_burn <- tr$in_place[[12]]$chains[[1]]
  st_end <- tr$in_place[[24]]$chains[[1]]
  expect_true(st_after_burn$site_field.nuts_hyper_centered$frozen)
  expect_identical(st_after_burn$site_field.nuts_hyper_centered$step_size,
                   st_end$site_field.nuts_hyper_centered$step_size)
  expect_identical(st_after_burn$site_field.nuts_hyper_centered$metric.blocks,
                   st_end$site_field.nuts_hyper_centered$metric.blocks)
  expect_true(st_after_burn$site_field.nuts_joint$frozen)
  expect_identical(st_after_burn$site_field.nuts_joint$step_size,
                   st_end$site_field.nuts_joint$step_size)
  expect_identical(st_after_burn$site_field.nuts_joint$metric.inv_mass_diag,
                   st_end$site_field.nuts_joint$metric.inv_mass_diag)
  expect_identical(st_after_burn$site_field.nuts_joint$metric.blocks,
                   st_end$site_field.nuts_joint$metric.blocks)
})

test_that("prior-only site_field NUTS recovers exact prior moments", {
  data <- nuts_test_data()
  labels <- nuts_test_labels(data)
  all_missing <- matrix(TRUE, nrow = length(data$loci),
                        ncol = length(data$sample_ids))
  fit <- moire::run_mcmc(
    data, is_missing = all_missing, verbose = FALSE,
    population_labels = labels, site_field = TRUE,
    site_coordinates = nuts_test_coords, site_field_length_range = c(5, 50),
    site_field_sampler = "nuts",
    burnin = 300, samples_per_chain = 1200, thin = 1,
    pt_chains = 1, num_chains = 1, seed = 23L
  )
  ch <- fit$chains[[1]]
  var_draws <- unlist(ch$site_field_variance)
  nug_draws <- unlist(ch$site_field_nugget)
  log_len_draws <- log(unlist(ch$site_field_length))
  anc_l1 <- do.call(rbind, ch$ancestral_freqs[[1]])

  # Exact priors: variance ~ U(0, 1), nugget ~ U(0, 1),
  # log(length) ~ U(log 5, log 50), p_anc ~ Dir(1, ..., 1) (mean 0.2).
  expect_lt(abs(mean(var_draws) - 0.5), 0.05)
  expect_lt(abs(mean(nug_draws) - 0.5), 0.05)
  expect_lt(abs(mean(log_len_draws) - mean(log(c(5, 50)))), 0.15)
  expect_lt(max(abs(colMeans(anc_l1) - 0.2)), 0.05)

  diag <- ch$site_field_nuts_diagnostics
  expect_true(is.list(diag))
  expect_lt(diag$hyper_centered$divergence_rate, 0.02)
  expect_lt(diag$anc_held$divergence_rate, 0.02)

  # With data present, divergence rate across all blocks stays well below 1%.
  fit_data <- moire::run_mcmc(
    data, verbose = FALSE,
    population_labels = labels, site_field = TRUE,
    site_coordinates = nuts_test_coords, site_field_length_range = c(5, 50),
    site_field_sampler = "nuts",
    burnin = 150, samples_per_chain = 300, thin = 1,
    pt_chains = 1, num_chains = 1, seed = 29L
  )
  diag_data <- fit_data$chains[[1]]$site_field_nuts_diagnostics
  expect_lt(diag_data$joint$divergence_rate, 0.01)
  expect_lt(diag_data$anc_held$divergence_rate, 0.01)
  expect_lt(diag_data$hyper_centered$divergence_rate, 0.01)
})

test_that("unified clone_families + site_field + read counts works under default NUTS with bit-identical Parquet resume", {
  set.seed(113L)
  sim <- moire::simulate_data(
    coi_rate = 2.0, num_samples = 18L,
    locus_freq_alphas = replicate(5L, rep(1, 5L), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.08,
    within_host_evenness = 0.8, read_depth = c(300, 1500),
    detection_floor = 0.01,
    clone_sharing_fraction = 0.4, clone_concentration = 2,
    clone_families = TRUE, group_drift = 0.6, family_joining_rate = 0.6
  )
  labels <- nuts_test_labels(sim)

  args <- probe_args(
    sim, population_labels = labels, site_coordinates = nuts_test_coords,
    clone_families = TRUE, max_coi = 6,
    burnin = 10, samples_per_chain = 10, seed = 114L
  )
  expect_true(args$site_field_use_nuts)
  expect_true(args$within_host_use_nuts)
  expect_false(args$freq_use_nuts)

  sp <- moire:::sweep_state_probe(args, sweeps = 16L)
  bad <- sp[sp$fresh > 1e-3 | sp$saved > 0 | sp$total > 1e-3, ]
  expect_identical(nrow(bad), 0L)
  expect_true("within_host_count_nuts" %in% sp$move)
  expect_true("p" %in% sp$move)

  fit <- moire::run_mcmc(
    sim, population_labels = labels, site_coordinates = nuts_test_coords,
    clone_families = TRUE, max_coi = 6,
    burnin = 20, samples_per_chain = 20, pt_chains = 1,
    seed = 115L, verbose = FALSE
  )
  ch <- fit$chains[[1]]
  expect_true(all(is.finite(ch$llik_sample)))
  expect_true(all(is.finite(ch$prior_sample)))
  expect_false(is.null(ch$site_field_nuts_diagnostics))
  expect_false(is.null(ch$within_host_nuts_diagnostics))
  expect_null(ch$freq_nuts_diagnostics)

  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")
  dir_full <- tempfile("moire_unified_full_")
  dir_ext <- tempfile("moire_unified_ext_")
  on.exit(unlink(c(dir_full, dir_ext), recursive = TRUE), add = TRUE)

  st_full <- moire::run_mcmc(
    sim, population_labels = labels, site_coordinates = nuts_test_coords,
    clone_families = TRUE, max_coi = 6,
    burnin = 12, samples_per_chain = 24, pt_chains = 1,
    output_dir = dir_full, window = 12L, seed = 116L, verbose = FALSE
  )
  moire::run_mcmc(
    sim, population_labels = labels, site_coordinates = nuts_test_coords,
    clone_families = TRUE, max_coi = 6,
    burnin = 12, samples_per_chain = 12, pt_chains = 1,
    output_dir = dir_ext, window = 12L, seed = 116L, verbose = FALSE
  )
  st_ext <- moire::resume_mcmc(dir_ext, samples_per_chain = 24, verbose = FALSE)

  rs_full <- moire::read_store_table(st_full, "run_scalars", phase = "sampling")
  rs_ext <- moire::read_store_table(st_ext, "run_scalars", phase = "sampling")
  expect_identical(rs_full$posterior, rs_ext$posterior)
  expect_identical(rs_full$site_field_variance, rs_ext$site_field_variance)
  expect_identical(rs_full$kappa_mu, rs_ext$kappa_mu)
})
