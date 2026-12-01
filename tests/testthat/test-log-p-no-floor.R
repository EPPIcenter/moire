# Unit tests for log-space allele frequency state (log_p, log_p_anc, log_pi)
# and removal of the 1e-12 simplex floor (ADR-0028).

test_that("exact log-Dirichlet matches Beta marginals below 1e-12 and 1e-38 with zero floor", {
  alpha <- rep(0.005, 5)
  n_draws <- 10000L
  res <- moire:::log_dirichlet_probe(alpha, n_draws = n_draws, seed = 42L)
  expect_true(res$all_finite)
  expect_lt(res$max_lse_err, 1e-12)

  draws <- res$draws
  expect_equal(dim(draws), c(n_draws, 5L))
  expect_true(all(is.finite(draws)))
  # Verify draws actually reach deep sub-float and sub-double regimes.
  expect_true(min(draws) < log(1e-38))
  expect_true(min(draws) < -745)

  # Marginal of each coordinate is Beta(0.005, 0.02).
  # Evaluate empirical CDF across all 5 coordinates (each coordinate checked
  # independently so SE uses n_draws, avoiding cross-coordinate correlation).
  for (thr in c(1e-12, 1e-38)) {
    p_true <- stats::pbeta(thr, shape1 = 0.005, shape2 = 0.02)
    se <- sqrt(p_true * (1 - p_true) / n_draws)
    for (j in seq_len(5L)) {
      emp <- mean(draws[, j] < log(thr))
      expect_lt(abs(emp - p_true), 4 * se,
                label = sprintf("coord %d thr=%.0e emp=%.4f true=%.4f",
                                j, thr, emp, p_true))
    }
  }
})

test_that("Helmert ILR log-space round-trip is exact up to |w| = 1e4", {
  for (k in c(2L, 5L, 25L)) {
    d <- k - 1L
    # Moderate, large, and extreme ILR vectors including |w| = 1e4.
    w_cases <- list(
      seq(-2, 2, length.out = d),
      seq(-200, 200, length.out = d),
      c(1e4, rep(-1e4 / max(1, d - 1L), d - 1L))
    )
    for (w in w_cases) {
      res <- moire:::helmert_log_ilr_probe(w)
      expect_true(all(is.finite(res$log_p)))
      expect_true(all(is.finite(res$p)))
      expect_lt(abs(res$lse), 1e-10)
      expect_lt(res$max_rel_err, 1e-11)
    }
  }
})

test_that("F-model log-space density and gradients match finite differences at extreme log_p and log_p_anc", {
  lp_cases <- list(
    c(0, -1, -50, -200),
    c(0, -50, -200, -800),
    c(-1, 0, -500, -800, -3)
  )
  la_cases <- list(
    c(0, -1, -50, -50),
    c(0, -50, -200, -500),
    c(-2, 0, -50, -500, -1)
  )
  for (i in seq_along(lp_cases)) {
    for (offset in c(0, 1)) {
      for (drift in c(0.02, 0.5, 0.9)) {
        res <- moire:::f_model_extreme_grad_probe(
          lp_cases[[i]], la_cases[[i]],
          drift = drift, ancestral_offset = offset, eps = 1e-5
        )
        expect_true(res$all_finite,
                    info = sprintf("case=%d offset=%g drift=%g", i, offset, drift))
        expect_lt(res$wp_max_rel, 1e-5,
                  label = sprintf("wp case=%d offset=%g drift=%g", i, offset, drift))
        expect_lt(res$wa_max_rel, 1e-5,
                  label = sprintf("wa case=%d offset=%g drift=%g", i, offset, drift))
        expect_lt(res$f_rel, 1e-5,
                  label = sprintf("f case=%d offset=%g drift=%g", i, offset, drift))
      }
    }
  }
})

test_that("F-model and site-field NUTS gradient and potential probes pass at ancestral_offset = 0 and 1", {
  set.seed(2028)
  sim <- simulate_data(
    coi_rate = 1.6, num_samples = 12,
    locus_freq_alphas = list(rep(0.3, 4), rep(0.3, 5), rep(0.5, 3)),
    epsilon_pos = 0.02, epsilon_neg = 0.08
  )
  sites <- rep(c("A", "B", "C"), length.out = 12)

  for (offset in c(0, 1)) {
    for (known in c(FALSE, TRUE)) {
      opts <- list(
        sim,
        ancestral_offset = offset,
        sample_ancestral = TRUE,
        hierarchical_drift = TRUE,
        freq_sampler = "nuts",
        seed = 31L + as.integer(offset) * 10L + as.integer(known)
      )
      if (known) {
        opts$population_labels <- sites
      } else {
        opts$num_populations <- 3L
        opts$split_merge_interval <- 1L
        opts$label_gibbs_interval <- 1L
      }
      args <- do.call(probe_args, opts)
      g <- moire:::f_model_nuts_grad_probe(args, warmup_sweeps = 6L, eps = 5e-6)
      for (nm in names(g)) {
        expect_lt(g[[nm]]$max_rel, 1e-6,
                  label = sprintf("offset=%g known=%s block=%s", offset, known, nm))
      }
      p <- moire:::f_model_nuts_potential_probe(args, warmup_sweeps = 6L)
      for (nm in names(p)) {
        expect_true(is.finite(p[[nm]]),
                    info = sprintf("pot finite offset=%g known=%s block=%s", offset, known, nm))
        expect_lt(p[[nm]], 5e-3,
                  label = sprintf("pot offset=%g known=%s block=%s", offset, known, nm))
      }
    }
  }

  coords <- matrix(c(0, 0, 10, 0, 5, 8), nrow = 3, byrow = TRUE,
                   dimnames = list(c("A", "B", "C"), c("x", "y")))
  sf_args <- probe_args(
    sim,
    population_labels = sites,
    site_coordinates = coords,
    site_field = TRUE,
    site_field_sampler = "nuts",
    seed = 55L
  )
  sfg <- moire:::site_field_grad_probe(sf_args, sweeps_before = 4L, eps = 1e-6)
  expect_lt(sfg$joint$max_rel_err, 1e-6)
  expect_lt(sfg$anc_held_max_rel_err, 1e-6)
  expect_lt(sfg$hyper_centered$max_rel_err, 1e-6)
})

test_that("sweep_state_probe, label_kernel_probe, checkpoint_trace_probe, and Parquet resume pass at offset 0", {
  set.seed(2029)
  sim <- simulate_data(
    coi_rate = 1.8, num_samples = 10,
    locus_freq_alphas = list(rep(0.4, 4), rep(0.4, 5), rep(0.5, 3)),
    epsilon_pos = 0.02, epsilon_neg = 0.08
  )

  for (sampler in c("salt", "nuts")) {
    args <- probe_args(
      sim,
      num_populations = 3L,
      ancestral_offset = 0,
      sample_ancestral = TRUE,
      hierarchical_drift = TRUE,
      freq_sampler = sampler,
      split_merge_interval = 1L,
      label_gibbs_interval = 1L,
      seed = if (sampler == "nuts") 81L else 82L
    )
    sp <- moire:::sweep_state_probe(args, sweeps = 8L)
    bad <- sp[sp$fresh > 1e-3 | sp$saved > 0 | sp$total > 1e-3, ]
    expect_equal(nrow(bad), 0L,
                 info = if (nrow(bad) > 0L) paste(sampler, bad$move[1], bad$fresh_field[1], bad$saved_field[1]) else sampler)

    lk <- moire:::label_kernel_probe(args, sweeps = 5L, split_merge_attempts = 40L)
    expect_lt(lk$start_drift, 1e-3, label = paste(sampler, "start_drift"))
    expect_lt(lk$mh_ratio, 1e-3, label = paste(sampler, "mh_ratio"))
    expect_lt(lk$gibbs_membership, 1e-4, label = paste(sampler, "gibbs"))
    expect_lt(lk$after_gibbs, 1e-3, label = paste(sampler, "after_gibbs"))
    expect_lt(lk$after_mh, 1e-3, label = paste(sampler, "after_mh"))
    expect_lt(lk$after_split_merge, 1e-3, label = paste(sampler, "split_merge"))

    tr <- moire:::checkpoint_trace_probe(args, sweeps = 12L, checkpoint_every = 4L, resume_at = 4L)
    expect_identical(tr$in_place, tr$resumed, label = paste(sampler, "checkpoint_trace"))
  }

  # Parquet resume_mcmc() bit-identity for both SALT and NUTS at ancestral_offset = 0.
  for (sampler in c("salt", "nuts")) {
    ref_dir <- tempfile(paste0("moire-ref-", sampler, "-"))
    res_dir <- tempfile(paste0("moire-res-", sampler, "-"))
    on.exit(unlink(c(ref_dir, res_dir), recursive = TRUE), add = TRUE)

    common <- list(
      data = sim,
      num_populations = 2L,
      ancestral_offset = 0,
      sample_ancestral = TRUE,
      hierarchical_drift = TRUE,
      freq_sampler = sampler,
      split_merge_interval = 2L,
      label_gibbs_interval = 2L,
      burnin = 6L,
      window = 4L,
      pt_chains = 1L,
      num_chains = 1L,
      verbose = FALSE,
      seed = if (sampler == "nuts") 91L else 92L
    )
    do.call(run_mcmc, c(common, list(samples_per_chain = 12L, output_dir = ref_dir)))
    do.call(run_mcmc, c(common, list(samples_per_chain = 4L, output_dir = res_dir)))
    resume_mcmc(res_dir, samples_per_chain = 12L, verbose = FALSE)

    st_ref <- open_moire_store(ref_dir)
    st_res <- open_moire_store(res_dir)
    for (tbl in c("allele_freqs", "ancestral_freqs", "population_weights",
                  "population_drift", "coi")) {
      expect_identical(
        read_store_table(st_res, tbl),
        read_store_table(st_ref, tbl),
        label = paste(sampler, tbl)
      )
    }
  }
})

test_that("thread-count bit-identity holds across SALT, NUTS, site_field, marginalize_latents, and clone_sharing", {
  set.seed(2030)
  sim <- simulate_data(
    coi_rate = 1.6, num_samples = 12,
    locus_freq_alphas = list(rep(0.4, 4), rep(0.4, 5), rep(0.5, 3)),
    epsilon_pos = 0.02, epsilon_neg = 0.08
  )
  sites <- rep(c("A", "B", "C"), length.out = 12)
  coords <- matrix(c(0, 0, 10, 0, 5, 8), nrow = 3, byrow = TRUE,
                   dimnames = list(c("A", "B", "C"), c("x", "y")))

  strip_nondet <- function(fit) {
    fit$runtime <- NULL
    fit$args$within_chain_threads <- NULL
    fit$sampler_args$within_chain_threads <- NULL
    fit
  }

  check_bit_id <- function(extra, label) {
    old_opt <- getOption("moire.parallel_kernels")
    on.exit(options(moire.parallel_kernels = old_opt), add = TRUE)
    fits <- lapply(c(1L, 2L, 4L), function(nt) {
      options(moire.parallel_kernels = (nt == 1L))
      fit <- do.call(run_mcmc, c(
        list(data = sim, burnin = 6L, samples_per_chain = 6L, pt_chains = 1L,
             num_chains = 1L, within_chain_threads = nt, verbose = FALSE, seed = 17L),
        extra
      ))
      strip_nondet(fit)
    })
    expect_identical(fits[[2]], fits[[1]], label = paste(label, "2 vs 1"))
    expect_identical(fits[[3]], fits[[1]], label = paste(label, "4 vs 1"))
  }

  check_bit_id(list(num_populations = 2L, ancestral_offset = 0,
                    freq_sampler = "salt", split_merge_interval = 2L), "salt")
  check_bit_id(list(num_populations = 2L, ancestral_offset = 0,
                    freq_sampler = "nuts", split_merge_interval = 2L), "nuts")
  check_bit_id(list(population_labels = sites, site_coordinates = coords,
                    site_field = TRUE, site_field_sampler = "rw"), "site_field")
  check_bit_id(list(num_populations = 2L, ancestral_offset = 0,
                    marginalize_latents = TRUE, freq_sampler = "salt"), "marginalize_latents")
  check_bit_id(list(population_labels = sites, ancestral_offset = 0,
                    clone_sharing = TRUE, clone_families = TRUE,
                    freq_sampler = "salt"), "clone_sharing")
})

test_that("exact SMC prior invariance holds on unlabelled K=2 and K=3 at ancestral_offset = 0", {
  set.seed(2031)
  sim <- simulate_data(
    coi_rate = 1.6, num_samples = 4,
    locus_freq_alphas = list(rep(0.4, 3), rep(0.4, 4)),
    epsilon_pos = 0.02, epsilon_neg = 0.08
  )
  cols <- c("mean_coi", "lam_coi", "occupied_pops", "mean_drift", "tx_llik")
  for (K in c(2L, 3L)) {
    args <- probe_args(
      sim,
      num_populations = K,
      population_concentration = 1,
      ancestral_offset = 0,
      hierarchical_drift = TRUE,
      sample_ancestral = TRUE,
      freq_sampler = "salt",
      allow_relatedness = TRUE,
      max_coi = 3L,
      mean_coi_shape = 2,
      mean_coi_scale = 0.5,
      split_merge_interval = 1L,
      label_gibbs_interval = 1L,
      burnin = 0L,
      seed = 740L + K
    )
    res <- moire:::smc_prior_invariance_probe(
      args, num_particles = 160L, sweeps = 3L, num_threads = 1L
    )
    expect_true(res$all_finite, info = sprintf("K=%d all_finite", K))
    for (col in cols) {
      diff <- res$after[, col] - res$before[, col]
      sd_d <- stats::sd(diff)
      if (!is.finite(sd_d) || sd_d <= 1e-8) next
      z <- mean(diff) / (sd_d / sqrt(length(diff)))
      expect_lt(abs(z), 4.0,
                label = sprintf("K=%d [%s] paired |z| = %.2f", K, col, abs(z)))
    }
  }
})

test_that("extreme rare allele (log_p = -120, float p == 0) stays finite across all moves", {
  set.seed(2032)
  sim <- simulate_data(
    coi_rate = 1.8, num_samples = 10,
    locus_freq_alphas = list(rep(0.5, 4), rep(0.5, 5), rep(0.5, 4)),
    epsilon_pos = 0.02, epsilon_neg = 0.08
  )

  sites_ext <- rep(c("A", "B"), length.out = 10)
  configs <- list(
    salt = list(num_populations = 2L, ancestral_offset = 0, freq_sampler = "salt",
                split_merge_interval = 1L, label_gibbs_interval = 1L),
    nuts = list(num_populations = 2L, ancestral_offset = 0, freq_sampler = "nuts",
                split_merge_interval = 1L, label_gibbs_interval = 1L),
    marginalize = list(num_populations = 2L, ancestral_offset = 0, freq_sampler = "salt",
                       marginalize_latents = TRUE, split_merge_interval = 1L),
    clones = list(population_labels = sites_ext, ancestral_offset = 0, freq_sampler = "salt",
                  clone_sharing = TRUE, clone_families = TRUE)
  )

  for (nm in names(configs)) {
    args <- do.call(probe_args, c(list(sim, seed = 301L), configs[[nm]]))
    res <- moire:::extreme_rare_allele_probe(args, rare_log_p = -120.0, n_sweeps = 4L)
    expect_true(res$before$ecoi_finite, info = paste(nm, "ecoi_finite"))
    expect_true(res$before$llik_finite, info = paste(nm, "before llik"))
    expect_true(res$before$prior_finite, info = paste(nm, "before prior"))
    expect_equal(res$before$min_float_p, 0.0, info = paste(nm, "float underflows to 0"))
    expect_lt(res$before$min_log_p, -100.0, label = paste(nm, "log_p stays deep negative"))
    expect_lt(res$before$fresh_err, 1e-3, label = paste(nm, "before fresh", res$before$fresh_field))
    expect_lt(res$before$saved_err, 1e-3, label = paste(nm, "before saved", res$before$saved_field))
    if (length(res$grads) > 0L) {
      for (blk in names(res$grads)) {
        expect_lt(res$grads[[blk]]$max_rel, 1e-5,
                  label = paste(nm, "grad", blk))
      }
    }
    expect_true(res$after_llik_finite, info = paste(nm, "after llik"))
    expect_true(res$after_prior_finite, info = paste(nm, "after prior"))
    expect_lt(res$after_fresh_err, 1e-3, label = paste(nm, "after fresh", res$after_fresh_field))
    expect_lt(res$after_saved_err, 1e-3, label = paste(nm, "after saved", res$after_saved_field))
  }
})
