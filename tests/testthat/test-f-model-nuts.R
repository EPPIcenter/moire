# Validation suite for the NUTS allele-frequency and F-model drift sampler (`freq_sampler = "nuts"`):
#   - math_fast::lgamma_digamma_pos precision across [1e-10, 1e7]
#   - R/options.R validation and site_field incompatibility
#   - Finite-difference gradient parity <= 1e-7 across all 6 NUTS potentials
#     (p, p_anc, joint_locus, drift_centered, drift_nc, drift_hyper), covering
#     plain, co_transmission, clone_sharing, clone_families (urn & 2-parent,
#     free_origin, descent_share, parent_sides, outcross), and truncated drift
#   - Potential-vs-posterior assembly probe against ChainProbe::fresh
#   - State probe (sweep_state_probe) across all active configurations
#   - Label conditional probe (label_kernel_probe)
#   - Exact bit-identical checkpoint trace and MCMCDriver resumption
#   - Prior-only Dirichlet & F-model checks and basic posterior recovery

nuts_sim <- function(n_samples = 24, n_loci = 4, n_alleles = 6,
                     clones = 0, families = FALSE, seed = 41L) {
  set.seed(seed)
  moire::simulate_data(
    coi_rate = 2.5, num_samples = n_samples,
    locus_freq_alphas = replicate(n_loci, rep(1, n_alleles), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.08,
    co_transmission_fraction = 0.35, co_transmission_duplication = 1 / 3,
    clone_sharing_fraction = clones, clone_concentration = 2,
    clone_families = families, group_drift = 0.6,
    family_joining_rate = 2 / 3
  )
}

resolve_chain_args <- function(data, ...) {
  args <- list(
    data = data, is_missing = data$is_missing, verbose = FALSE,
    burnin = 50, samples_per_chain = 20, max_coi = 8, pt_chains = 1,
    seed = 77L, freq_sampler = "nuts"
  )
  dots <- list(...)
  args[names(dots)] <- dots
  res <- do.call(moire:::resolve_mcmc_args, args)
  moire:::chain_args(res, 1L)
}

test_that("math_fast::lgamma_digamma_pos matches R::lgammafn and R::digamma", {
  xs <- c(1e-10, 1e-6, 1e-3, 0.1, 0.5, 1.0, 2.5, 6.99, 7.0, 7.01,
          15.0, 100.0, 1e4, 1e6, 1e7)
  res <- moire:::math_fast_probe(xs)
  expect_lt(max(res$lg_rel_err), 1e-13)
  expect_lt(max(res$dg_rel_err), 1e-13)
})

test_that("freq_sampler option validation and site_field incompatibility", {
  sim <- nuts_sim(n_samples = 12, n_loci = 3, n_alleles = 4)
  expect_error(
    moire::run_mcmc(sim, freq_sampler = "bad", burnin = 5, samples_per_chain = 5,
                    verbose = FALSE),
    "`freq_sampler` must be"
  )
  coords <- matrix(c(0, 0, 10, 0, 0, 10), ncol = 2, byrow = TRUE,
                   dimnames = list(c("a", "b", "c"), NULL))
  expect_error(
    moire::run_mcmc(
      sim,
      population_labels = rep(c("a", "b", "c"), length.out = 12),
      site_coordinates = coords,
      freq_sampler = "nuts",
      burnin = 5, samples_per_chain = 5, verbose = FALSE
    ),
    "cannot be combined with `site_field = TRUE`"
  )
  # Omitting freq_sampler alongside site_field = TRUE works with zero warning
  # and activates site-field NUTS while disabling F-model NUTS.
  expect_no_warning(
    fit_sf <- moire::run_mcmc(
      sim,
      population_labels = rep(c("a", "b", "c"), length.out = 12),
      site_coordinates = coords,
      burnin = 5, samples_per_chain = 5, pt_chains = 1, seed = 1L,
      verbose = FALSE
    )
  )
  expect_false(fit_sf$sampler_args$freq_use_nuts)
  expect_true(fit_sf$sampler_args$site_field_use_nuts)
  expect_null(fit_sf$chains[[1]]$freq_nuts_diagnostics)
  expect_false(is.null(fit_sf$chains[[1]]$site_field_nuts_diagnostics))
})

test_that("finite-difference gradient parity <= 1e-7 across plain, F-model, clones, and families", {
  check_grad <- function(res, label, tol = 1e-7) {
    for (nm in names(res)) {
      entry <- res[[nm]]
      expect_true(is.finite(entry$max_rel),
                  info = paste(label, nm, "non-finite"))
      expect_lt(entry$max_rel, tol,
                label = sprintf("%s %s max_rel=%.3e (max_abs=%.3e)",
                                label, nm, entry$max_rel, entry$max_abs))
    }
  }

  # 1. K = 1 plain, independent strains, co-transmission, clone_sharing, clone_families
  sim_plain <- nuts_sim(n_samples = 18, n_loci = 4, n_alleles = 6, seed = 101L)
  check_grad(
    moire:::f_model_nuts_grad_probe(resolve_chain_args(sim_plain), warmup_sweeps = 10),
    "K1_plain"
  )
  check_grad(
    moire:::f_model_nuts_grad_probe(
      resolve_chain_args(sim_plain, allow_relatedness = FALSE), warmup_sweeps = 10
    ),
    "K1_independent"
  )
  check_grad(
    moire:::f_model_nuts_grad_probe(
      resolve_chain_args(sim_plain, co_transmission = TRUE), warmup_sweeps = 10
    ),
    "K1_cotx"
  )

  sim_clones <- nuts_sim(n_samples = 24, n_loci = 4, n_alleles = 6,
                         clones = 0.8, families = TRUE, seed = 1L)
  check_grad(
    moire:::f_model_nuts_grad_probe(
      resolve_chain_args(sim_clones, clone_sharing = TRUE,
                         clone_formation_fraction = 0),
      warmup_sweeps = 15
    ),
    "K1_clone_sharing"
  )
  check_grad(
    moire:::f_model_nuts_grad_probe(
      resolve_chain_args(sim_clones, clone_sharing = TRUE, clone_families = TRUE,
                         group_parents = 0L, clone_formation_fraction = 0),
      warmup_sweeps = 15
    ),
    "K1_families_urn"
  )
  check_grad(
    moire:::f_model_nuts_grad_probe(
      resolve_chain_args(sim_clones, clone_sharing = TRUE, clone_families = TRUE,
                         group_parents = 2L, descent_share = TRUE,
                         parent_sides = TRUE, outcross = TRUE,
                         clone_formation_fraction = 0),
      warmup_sweeps = 15
    ),
    "K1_families_2parent_outcross"
  )

  # 2. K = 3 known-site F-model: plain, truncated drift, non-zero offset, fixed hyper
  sites <- rep(c("s1", "s2", "s3"), length.out = 18)
  sites_clones <- rep(c("s1", "s2", "s3"), length.out = 24)
  check_grad(
    moire:::f_model_nuts_grad_probe(
      resolve_chain_args(sim_plain, population_labels = sites,
                         hierarchical_drift = TRUE, sample_ancestral = TRUE,
                         max_population_drift = 0.35),
      warmup_sweeps = 15, eps = 5e-6
    ),
    "K3_sites_trunc_hier"
  )
  check_grad(
    moire:::f_model_nuts_grad_probe(
      resolve_chain_args(sim_plain, population_labels = sites,
                         hierarchical_drift = FALSE, sample_ancestral = TRUE,
                         ancestral_offset = 1, max_population_drift = 0.99),
      warmup_sweeps = 15
    ),
    "K3_sites_offset1_fixedhyper"
  )

  # 3. K = 3 known-site F-model with clone_families + free_origin + descent_share + outcross
  check_grad(
    moire:::f_model_nuts_grad_probe(
      resolve_chain_args(sim_clones, population_labels = sites_clones,
                         clone_sharing = TRUE, clone_families = TRUE,
                         group_parents = 2L, free_origin = TRUE,
                         descent_share = TRUE, parent_sides = TRUE,
                         outcross = TRUE, clone_formation_fraction = 0),
      warmup_sweeps = 15, eps = 5e-6
    ),
    "K3_sites_families_free_origin"
  )

  # 4. K = 3 unlabelled mixture (with occupied + potentially empty populations)
  check_grad(
    moire:::f_model_nuts_grad_probe(
      resolve_chain_args(sim_plain, num_populations = 3,
                         population_concentration = 1),
      warmup_sweeps = 15, eps = 5e-6
    ),
    "K3_unlabelled"
  )
})

test_that("potential-vs-posterior assembly probe matches ChainProbe::fresh", {
  # ChainProbe::fresh accumulates float transmission terms and float
  # get_dirichlet_log_prior terms across K * L tables (each O(1e-4) rounding
  # when theta is large), while NUTS evaluates potentials in double.
  check_pot <- function(res, label, tol = 5e-3) {
    for (nm in names(res)) {
      err <- res[[nm]]
      expect_true(is.finite(err), info = paste(label, nm, "non-finite"))
      expect_lt(err, tol,
                label = sprintf("%s %s err=%.3e", label, nm, err))
    }
  }

  sim_plain <- nuts_sim(n_samples = 18, n_loci = 4, n_alleles = 6, seed = 201L)
  sites <- rep(c("s1", "s2", "s3"), length.out = 18)

  check_pot(
    moire:::f_model_nuts_potential_probe(resolve_chain_args(sim_plain), warmup_sweeps = 10),
    "K1_plain"
  )
  check_pot(
    moire:::f_model_nuts_potential_probe(
      resolve_chain_args(sim_plain, pt_chains = c(0.4, 0.2)), warmup_sweeps = 10
    ),
    "K1_tempered"
  )
  check_pot(
    moire:::f_model_nuts_potential_probe(
      resolve_chain_args(sim_plain, population_labels = sites,
                         hierarchical_drift = TRUE, sample_ancestral = TRUE,
                         max_population_drift = 0.35),
      warmup_sweeps = 15
    ),
    "K3_sites_hier_trunc"
  )
  check_pot(
    moire:::f_model_nuts_potential_probe(
      resolve_chain_args(sim_plain, population_labels = sites,
                         hierarchical_drift = FALSE, sample_ancestral = TRUE,
                         ancestral_offset = 1),
      warmup_sweeps = 15
    ),
    "K3_sites_fixedhyper_offset1"
  )

  sim_clones <- nuts_sim(n_samples = 18, n_loci = 4, n_alleles = 6,
                         clones = 0.7, families = TRUE, seed = 202L)
  check_pot(
    moire:::f_model_nuts_potential_probe(
      resolve_chain_args(sim_clones, population_labels = sites,
                         clone_sharing = TRUE, clone_families = TRUE,
                         group_parents = 2L, free_origin = TRUE,
                         descent_share = TRUE, parent_sides = TRUE,
                         clone_formation_fraction = 0),
      warmup_sweeps = 15
    ),
    "K3_sites_families_free_origin"
  )
})

test_that("sweep_state_probe leaves clean state after every move under freq_sampler = 'nuts'", {
  check_state <- function(args, label) {
    res <- moire:::sweep_state_probe(args, sweeps = 25)
    bad <- res[res$fresh > 1e-3 | res$saved > 0 | res$total > 1e-3, ]
    expect_equal(
      nrow(bad), 0L,
      info = if (nrow(bad) > 0) {
        with(bad[1, ], sprintf(
          "%s stale after %s: fresh %s %.3g, saved %s %.3g, total %.3g",
          label, move, fresh_field, fresh, saved_field, saved, total
        ))
      } else label
    )
  }

  sim_plain <- nuts_sim(n_samples = 21, n_loci = 4, n_alleles = 6, seed = 301L)
  sim_clones <- nuts_sim(n_samples = 21, n_loci = 4, n_alleles = 6,
                         clones = 0.7, families = TRUE, seed = 302L)
  sites <- rep(c("a", "b", "c"), length.out = 21)

  check_state(resolve_chain_args(sim_plain), "K1_plain")
  check_state(resolve_chain_args(sim_plain, co_transmission = TRUE), "K1_cotx")
  check_state(
    resolve_chain_args(sim_plain, num_populations = 3,
                       population_concentration = 1, population_coi = TRUE),
    "K3_unlabelled"
  )
  check_state(
    resolve_chain_args(sim_plain, population_labels = sites,
                       population_coi = TRUE, max_population_drift = 0.4),
    "K3_sites_joint"
  )
  check_state(
    resolve_chain_args(sim_clones, population_labels = sites,
                       clone_sharing = TRUE, clone_families = TRUE,
                       group_parents = 2L, free_origin = TRUE,
                       descent_share = TRUE, parent_sides = TRUE,
                       clone_formation_fraction = 0),
    "K3_sites_families"
  )
  check_state(
    resolve_chain_args(sim_clones, num_populations = 3,
                       population_concentration = 1,
                       clone_sharing = TRUE, clone_families = TRUE,
                       group_parents = 0L, clone_formation_fraction = 0),
    "K3_unlabelled_families_urn"
  )
})

test_that("label_kernel_probe passes under freq_sampler = 'nuts'", {
  sim <- nuts_sim(n_samples = 20, n_loci = 4, n_alleles = 6, seed = 401L)
  args <- resolve_chain_args(sim, num_populations = 3,
                             population_concentration = 1)
  res <- moire:::label_kernel_probe(args, sweeps = 20, split_merge_attempts = 20)
  expect_lt(res$start_drift, 1e-3)
  expect_lt(res$mh_ratio, 1e-3)
  expect_lt(res$gibbs_membership, 1e-4)
  expect_lt(res$after_gibbs, 1e-3)
  expect_lt(res$after_mh, 1e-3)
  expect_lt(res$after_split_merge, 1e-3)
})

test_that("checkpoint_trace_probe and MCMCDriver restore are bit-identical under freq_sampler = 'nuts'", {
  sim <- nuts_sim(n_samples = 18, n_loci = 4, n_alleles = 6, seed = 501L)
  sites <- rep(c("a", "b", "c"), length.out = 18)

  for (cfg in list(
    list(name = "K1", args = resolve_chain_args(sim, burnin = 20, samples_per_chain = 20)),
    list(name = "K3_unlabelled", args = resolve_chain_args(sim, num_populations = 3,
                                                           population_concentration = 1,
                                                           burnin = 20, samples_per_chain = 20)),
    list(name = "K3_sites", args = resolve_chain_args(sim, population_labels = sites,
                                                      burnin = 20, samples_per_chain = 20))
  )) {
    tr <- moire:::checkpoint_trace_probe(cfg$args, sweeps = 40,
                                         checkpoint_every = 10, resume_at = 20)
    expect_identical(tr$in_place, tr$resumed, info = paste(cfg$name, "checkpoint_trace"))

    # Also test driver checkpoint/restore across burnin -> sampling boundary.
    d_full <- moire:::mcmc_driver_new(cfg$args, window = 10L)
    while (!moire:::mcmc_driver_step(d_full$driver)$done) {}
    res_full <- moire:::mcmc_driver_result(d_full$driver)

    d_part <- moire:::mcmc_driver_new(cfg$args, window = 10L)
    moire:::mcmc_driver_step(d_part$driver)
    moire:::mcmc_driver_step(d_part$driver)
    ckpt <- moire:::mcmc_driver_checkpoint(d_part$driver)

    d_rest <- moire:::mcmc_driver_restore(cfg$args, ckpt, window = 10L)
    while (!moire:::mcmc_driver_step(d_rest$driver)$done) {}
    res_rest <- moire:::mcmc_driver_result(d_rest$driver)

    expect_identical(res_full$llik_sample, res_rest$llik_sample,
                     info = paste(cfg$name, "driver_llik"))
    expect_identical(res_full$allele_freqs, res_rest$allele_freqs,
                     info = paste(cfg$name, "driver_freqs"))
    expect_identical(res_full$population_drift, res_rest$population_drift,
                     info = paste(cfg$name, "driver_drift"))
  }
})

test_that("prior-only Dirichlet check passes under freq_sampler = 'nuts'", {
  alleles <- c(2L, 5L, 12L)
  set.seed(601L)
  sim <- moire::simulate_data(
    coi_rate = 1, num_samples = 4,
    locus_freq_alphas = lapply(alleles, function(a) rep(1, a)),
    epsilon_pos = 0.01, epsilon_neg = 0.05
  )
  sim$is_missing[] <- TRUE
  fit <- moire::run_mcmc(
    sim, is_missing = sim$is_missing, verbose = FALSE,
    burnin = 300, samples_per_chain = 2000, thin = 2,
    pt_chains = 1, max_coi = 6, seed = 602L, freq_sampler = "nuts"
  )
  draws <- fit$chains[[1]]$allele_freqs[[1]]
  diag <- fit$chains[[1]]$freq_nuts_diagnostics
  expect_true(all(diag$p$divergences == 0L))

  for (l in seq_along(alleles)) {
    a <- alleles[l]
    m <- do.call(rbind, draws[[l]])
    x <- m[, 1]
    b <- split(x, cut(seq_along(x), 20))
    se_mean <- sd(vapply(b, mean, numeric(1))) / sqrt(20)
    z_mean <- (mean(x) - 1 / a) / se_mean
    expect_lt(abs(z_mean), 3.5,
              label = sprintf("A=%d mean z=%.2f", a, z_mean))
    # Median of Beta(1, A - 1) is 1 - 0.5^(1 / (A - 1))
    q50 <- qbeta(0.5, 1, a - 1)
    ind <- as.numeric(x < q50)
    b50 <- split(ind, cut(seq_along(ind), 20))
    se50 <- sd(vapply(b50, mean, numeric(1))) / sqrt(20)
    z50 <- (mean(ind) - 0.5) / se50
    expect_lt(abs(z50), 3.5,
              label = sprintf("A=%d median z=%.2f", a, z50))
  }
})

test_that("two separated populations and F-model diagnostics work under freq_sampler = 'nuts'", {
  set.seed(701L)
  make_freqs <- function(v) {
    af <- lapply(seq_len(6), function(l) {
      names(v) <- paste0("L", l, "_", 1:4)
      v
    })
    names(af) <- paste0("L", seq_len(6))
    af
  }
  a <- moire::simulate_data(
    coi_rate = 1.5, num_samples = 16, epsilon_pos = 0.01, epsilon_neg = 0.05,
    allele_freqs = make_freqs(c(0.45, 0.45, 0.05, 0.05)),
    sample_ids = paste0("A", seq_len(16))
  )
  b <- moire::simulate_data(
    coi_rate = 1.5, num_samples = 16, epsilon_pos = 0.01, epsilon_neg = 0.05,
    allele_freqs = make_freqs(c(0.05, 0.05, 0.45, 0.45)),
    sample_ids = paste0("B", seq_len(16))
  )
  comb <- moire::combine_simulated_data(a, b)
  fit <- moire::run_mcmc(
    comb, num_populations = 2, burnin = 150, samples_per_chain = 100,
    max_coi = 6, pt_chains = 1, seed = 702L, verbose = FALSE,
    freq_sampler = "nuts"
  )
  ch <- fit$chains[[1]]
  labels <- do.call(rbind, ch$population_labels)
  modal <- apply(labels, 1, function(x) as.integer(names(which.max(table(x)))))
  agree <- mean(modal == comb$group)
  expect_gt(max(agree, 1 - agree), 0.95)
  expect_true(is.list(ch$freq_nuts_diagnostics))
  expect_true(isTRUE(ch$freq_nuts_diagnostics$drift_centered$frozen))
})

test_that("prior-only F-model drift recovery works under freq_sampler = 'nuts'", {
  set.seed(801L)
  sim <- moire::simulate_data(
    coi_rate = 1, num_samples = 6,
    locus_freq_alphas = replicate(4, rep(1, 5), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.05
  )
  sim$is_missing[] <- TRUE
  sites <- rep(c("a", "b"), each = 3)
  # Use ancestral_offset = 1 so every Dirichlet concentration >= 1 and the
  # simplex support floor removes negligible prior mass; the exact marginal
  # prior on each F_k is then Beta(2, 8) (mean 0.2).
  fit <- moire::run_mcmc(
    sim, is_missing = sim$is_missing, population_labels = sites,
    hierarchical_drift = FALSE, drift_alpha = 2, drift_beta = 8,
    ancestral_offset = 1, sample_ancestral = TRUE, verbose = FALSE,
    burnin = 400, samples_per_chain = 2000, thin = 2,
    pt_chains = 1, max_coi = 6, seed = 802L, freq_sampler = "nuts"
  )
  ch <- fit$chains[[1]]
  f1 <- ch$population_drift[[1]]
  f2 <- ch$population_drift[[2]]
  b1 <- split(f1, cut(seq_along(f1), 20))
  se1 <- sd(vapply(b1, mean, numeric(1))) / sqrt(20)
  expect_lt(abs(mean(f1) - 0.2) / se1, 3.5)
  b2 <- split(f2, cut(seq_along(f2), 20))
  se2 <- sd(vapply(b2, mean, numeric(1))) / sqrt(20)
  expect_lt(abs(mean(f2) - 0.2) / se2, 3.5)
  dg <- ch$freq_nuts_diagnostics
  for (nm in names(dg)) {
    expect_identical(dg[[nm]]$infeasible_starts, 0L, info = nm)
  }
})

test_that("spare-population reoccupation has zero infeasible starts and no frozen occupied tables", {
  # Unlabelled K = 4 on a 1-population simulation with 16 alleles per locus and
  # ancestral_offset = 0 so empty-population prior draws routinely hit the
  # 1e-12f floor in sample_dirichlet(). When a spare population is later
  # reoccupied, NUTS must never stall at an infeasible initial point.
  set.seed(901L)
  sim <- moire::simulate_data(
    coi_rate = 2.0, num_samples = 24,
    locus_freq_alphas = replicate(6, rep(1, 16), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.05
  )
  fit <- moire::run_mcmc(
    sim, is_missing = sim$is_missing, num_populations = 4,
    population_concentration = 0.25, hierarchical_drift = TRUE,
    sample_ancestral = TRUE, ancestral_offset = 0,
    burnin = 150, samples_per_chain = 200, thin = 1,
    pt_chains = 1, max_coi = 8, seed = 902L, verbose = FALSE,
    freq_sampler = "nuts"
  )
  ch <- fit$chains[[1]]
  dg <- ch$freq_nuts_diagnostics
  for (nm in names(dg)) {
    expect_identical(dg[[nm]]$infeasible_starts, 0L,
                     info = paste("infeasible_starts in", nm))
  }
  expect_gt(dg$p$accepts, 0L)
  expect_gt(dg$drift_centered$accepts, 0L)
  expect_gt(dg$drift_nc$attempts, 0L)
  expect_gt(dg$drift_nc$accepts, 0L)

  # Check every population that held samples for >= 10 steps has non-frozen
  # tables at every locus (no allele stuck constant across its occupied steps).
  z_mat <- do.call(rbind, ch$population_labels)
  for (k in seq_len(4L)) {
    occ_steps <- which(colSums(z_mat == k) > 0L)
    if (length(occ_steps) < 10L) next
    for (l in seq_along(ch$allele_freqs[[k]])) {
      m <- do.call(rbind, ch$allele_freqs[[k]][[l]])[occ_steps, , drop = FALSE]
      col_vars <- apply(m, 2, var)
      expect_true(all(col_vars > 0),
                  info = sprintf("pop %d locus %d had frozen allele(s)", k, l))
    }
  }
})

test_that("unlabelled K > 1 prior-only F-model passes with zero infeasible starts", {
  set.seed(951L)
  sim <- moire::simulate_data(
    coi_rate = 1, num_samples = 6,
    locus_freq_alphas = replicate(4, rep(1, 5), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.05
  )
  sim$is_missing[] <- TRUE
  fit <- moire::run_mcmc(
    sim, is_missing = sim$is_missing, num_populations = 3,
    population_concentration = 1, hierarchical_drift = FALSE,
    drift_alpha = 2, drift_beta = 8, ancestral_offset = 1,
    sample_ancestral = TRUE, verbose = FALSE,
    burnin = 300, samples_per_chain = 1500, thin = 2,
    pt_chains = 1, max_coi = 6, seed = 952L, freq_sampler = "nuts"
  )
  ch <- fit$chains[[1]]
  dg <- ch$freq_nuts_diagnostics
  for (nm in names(dg)) {
    expect_identical(dg[[nm]]$infeasible_starts, 0L,
                     info = paste("prior-only unlabelled infeasible_starts in", nm))
  }
  # Label-invariant checks: pooled drift mean across K = 3 populations should
  # equal Beta(2, 8) mean 0.2, and ancestral allele 1 mean should equal 1 / 5.
  f_bar <- Reduce(`+`, ch$population_drift) / 3
  bf <- split(f_bar, cut(seq_along(f_bar), 20))
  sef <- sd(vapply(bf, mean, numeric(1))) / sqrt(20)
  expect_lt(abs(mean(f_bar) - 0.2) / sef, 3.5)

  anc1 <- vapply(ch$ancestral_freqs[[1]], `[`, numeric(1), 1L)
  ba <- split(anc1, cut(seq_along(anc1), 20))
  sea <- sd(vapply(ba, mean, numeric(1))) / sqrt(20)
  expect_lt(abs(mean(anc1) - 0.2) / sea, 3.5)
})
