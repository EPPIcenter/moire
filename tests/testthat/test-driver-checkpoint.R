# Tests for driver Window canonicalization, in-memory checkpoints, restore,
# run extension, and run_mcmc(window = ...) parity (Ticket 07).

ckpt_sim_data <- function(seed = 17L, num_samples = 18L, num_loci = 5L,
                          num_alleles = 4L, clone_families = TRUE) {
  set.seed(seed)
  simulate_data(
    coi_rate = 1.5,
    num_samples = num_samples,
    locus_freq_alphas = replicate(num_loci, rep(1, num_alleles), simplify = FALSE),
    epsilon_pos = 0.01,
    epsilon_neg = 0.05,
    missingness = 0,
    clone_sharing_fraction = 0.6,
    clone_concentration = 2,
    clone_families = clone_families,
    group_drift = 0.4
  )
}

ckpt_drop_step_timing <- function(step) {
  step$seconds <- NULL
  step
}

ckpt_drop_result_timing <- function(res) {
  res$total_runtime <- NULL
  res
}

ckpt_step_all <- function(driver) {
  steps <- list()
  repeat {
    st <- mcmc_driver_step(driver)
    steps[[length(steps) + 1L]] <- st
    if (isTRUE(st$done)) {
      break
    }
  }
  steps
}

ckpt_rbind_table <- function(steps, table_name, phase = NULL) {
  dfs <- list()
  for (st in steps) {
    if (!is.null(phase) && !identical(st$phase, phase)) {
      next
    }
    tbl <- st$tables[[table_name]]
    if (is.null(tbl) || length(tbl) == 0L || length(tbl[[1L]]) == 0L) {
      next
    }
    dfs[[length(dfs) + 1L]] <- tbl
  }
  if (length(dfs) == 0L) {
    return(NULL)
  }
  cols <- names(dfs[[1L]])
  out <- vector("list", length(cols))
  names(out) <- cols
  for (col in cols) {
    pieces <- lapply(dfs, `[[`, col)
    if (is.list(pieces[[1L]])) {
      out[[col]] <- do.call(c, pieces)
    } else {
      out[[col]] <- unlist(pieces, recursive = FALSE, use.names = FALSE)
    }
  }
  out
}

ckpt_reshape_sampling_buffers <- function(steps, cargs) {
  rs <- ckpt_rbind_table(steps, "run_scalars", phase = "sampling")
  smp <- ckpt_rbind_table(steps, "samples", phase = "sampling")
  pops <- ckpt_rbind_table(steps, "populations", phase = "sampling")
  mem <- ckpt_rbind_table(steps, "population_membership", phase = "sampling")
  af <- ckpt_rbind_table(steps, "allele_frequencies", phase = "sampling")
  anc <- ckpt_rbind_table(steps, "ancestral_frequencies", phase = "sampling")
  sc <- ckpt_rbind_table(steps, "sample_clones", phase = "sampling")
  cl <- ckpt_rbind_table(steps, "clones", phase = "sampling")
  cf <- ckpt_rbind_table(steps, "clone_founders", phase = "sampling")

  iters <- rs$iteration
  n_steps <- length(iters)
  n_loci <- length(cargs$data)
  n_samples <- length(cargs$data[[1L]])
  n_pops <- as.integer(cargs$num_populations)

  sample_vec <- function(col) {
    lapply(seq_len(n_samples), function(i) smp[[col]][smp$sample_idx == i])
  }

  out <- list(
    likelihood = rs$likelihood,
    prior = rs$prior,
    posterior = rs$posterior,
    coi = sample_vec("coi"),
    eps_pos = sample_vec("eps_pos"),
    eps_neg = sample_vec("eps_neg")
  )
  if ("relatedness" %in% names(smp)) {
    out$relatedness <- sample_vec("relatedness")
  }
  if ("population" %in% names(smp)) {
    out$population_labels <- sample_vec("population")
  }
  if (isTRUE(cargs$population_coi)) {
    out$lam_coi <- lapply(seq_len(n_pops), function(k) {
      pops$lam_coi[pops$population == k]
    })
  } else {
    out$lam_coi <- rs$lam_coi
  }
  if (!is.null(pops)) {
    if ("weight" %in% names(pops)) {
      out$population_weights <- lapply(seq_len(n_steps), function(t) {
        idx <- pops$iteration == iters[[t]]
        pops$weight[idx][order(pops$population[idx])]
      })
    }
    if ("drift" %in% names(pops)) {
      out$population_drift <- lapply(seq_len(n_pops), function(k) {
        pops$drift[pops$population == k]
      })
    }
  }
  if (!is.null(mem)) {
    out$population_membership <- lapply(seq_len(n_samples), function(i) {
      sub_i <- mem$sample_idx == i
      it_i <- mem$iteration[sub_i]
      pop_i <- mem$population[sub_i]
      pr_i <- mem$prob[sub_i]
      lapply(seq_len(n_steps), function(t) {
        idx <- it_i == iters[[t]]
        pr_i[idx][order(pop_i[idx])]
      })
    })
  }
  for (nm in c(
    "population_drift_mean", "population_drift_concentration",
    "clone_fill_rate", "clone_concentration", "founder_mismatch_rate",
    "family_joining_rate", "group_drift"
  )) {
    if (nm %in% names(rs)) {
      out[[nm]] <- rs[[nm]]
    }
  }
  out$allele_freqs <- lapply(seq_len(n_pops), function(k) {
    sub_k <- af$population == k
    loc_k <- af$locus_idx[sub_k]
    all_k <- af$allele_idx[sub_k]
    it_k <- af$iteration[sub_k]
    fr_k <- af$frequency[sub_k]
    lapply(seq_len(n_loci), function(l) {
      sub_l <- loc_k == l
      all_l <- all_k[sub_l]
      it_l <- it_k[sub_l]
      fr_l <- fr_k[sub_l]
      lapply(seq_len(n_steps), function(t) {
        idx <- it_l == iters[[t]]
        fr_l[idx][order(all_l[idx])]
      })
    })
  })
  if (!is.null(anc)) {
    out$ancestral_freqs <- lapply(seq_len(n_loci), function(l) {
      sub_l <- anc$locus_idx == l
      all_l <- anc$allele_idx[sub_l]
      it_l <- anc$iteration[sub_l]
      fr_l <- anc$frequency[sub_l]
      lapply(seq_len(n_steps), function(t) {
        idx <- it_l == iters[[t]]
        fr_l[idx][order(all_l[idx])]
      })
    })
  }
  if (isTRUE(cargs$clone_sharing)) {
    out$carried_clones <- lapply(seq_len(n_samples), function(i) {
      lapply(seq_len(n_steps), function(t) {
        if (is.null(sc)) return(integer(0))
        idx <- sc$sample_idx == i & sc$iteration == iters[[t]]
        if (!any(idx)) integer(0) else sort(sc$clone_id[idx])
      })
    })
    out$clone_founders <- lapply(seq_len(n_steps), function(t) {
      if (is.null(cf)) return(matrix(integer(0), nrow = n_loci, ncol = 0L))
      idx <- which(cf$iteration == iters[[t]])
      if (length(idx) == 0L) return(matrix(integer(0), nrow = n_loci, ncol = 0L))
      ord <- idx[order(cf$clone_id[idx])]
      mat <- do.call(cbind, cf$founders[ord])
      storage.mode(mat) <- "integer"
      dimnames(mat) <- NULL
      mat
    })
    if (isTRUE(cargs$clone_families)) {
      out$clone_family <- lapply(seq_len(n_steps), function(t) {
        if (is.null(cl)) return(integer(0))
        idx <- which(cl$iteration == iters[[t]])
        if (length(idx) == 0L) return(integer(0))
        cl$family_id[idx[order(cl$clone_id[idx])]]
      })
    }
  }
  out
}

test_that("checkpoint and restore mid-burn-in, at burn-in boundary, and mid-sampling give identical remaining Window buffers and final accumulating result", {
  sim <- ckpt_sim_data(seed = 17L, num_samples = 18L, num_loci = 5L, num_alleles = 4L)
  resolved <- resolve_mcmc_args(
    sim,
    verbose = FALSE,
    burnin = 24,
    samples_per_chain = 24,
    thin = 2,
    num_populations = 3,
    hierarchical_drift = TRUE,
    sample_ancestral = TRUE,
    population_coi = TRUE,
    label_gibbs_interval = "auto",
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 0L,
    clone_formation_fraction = 0.25,
    pt_chains = 3,
    pt_grad = 2,
    adapt_temp = TRUE,
    pre_adapt_steps = 4,
    temp_adapt_steps = 6,
    seed = 307L
  )
  cargs <- chain_args(resolved, 1L)
  win <- 8L

  # Reference uninterrupted runs in both sinks.
  ref_win_drv <- mcmc_driver_new(cargs, window = win, sink = "window")$driver
  ref_win_steps <- ckpt_step_all(ref_win_drv)
  ref_win_final_ckpt <- mcmc_driver_checkpoint(ref_win_drv)

  ref_acc_drv <- mcmc_driver_new(cargs, window = win, sink = "accumulate")$driver
  ref_acc_steps <- ckpt_step_all(ref_acc_drv)
  ref_acc_res <- mcmc_driver_result(ref_acc_drv)

  expect_length(ref_win_steps, 6L)
  expect_identical(
    vapply(ref_win_steps, `[[`, character(1), "phase"),
    c("burn_in", "burn_in", "burn_in", "sampling", "sampling", "sampling")
  )

  # Checkpoint header contract check.
  expect_identical(ref_win_final_ckpt$format_version, 1L)
  expect_identical(ref_win_final_ckpt$input_sha256, input_sha256(cargs))
  expect_identical(
    ref_win_final_ckpt$package_version,
    as.character(utils::packageVersion("moire"))
  )
  expect_true(is.character(ref_win_final_ckpt$compiler_id) && nzchar(ref_win_final_ckpt$compiler_id))
  expect_true(is.character(ref_win_final_ckpt$stdlib_id) && nzchar(ref_win_final_ckpt$stdlib_id))
  expect_identical(ref_win_final_ckpt$window, win)
  expect_identical(ref_win_final_ckpt$sweeps_done, 48L)
  expect_identical(ref_win_final_ckpt$burnin_done, 24L)
  expect_identical(ref_win_final_ckpt$samples_done, 24L)
  expect_identical(ref_win_final_ckpt$samples_target, 24L)
  expect_identical(ref_win_final_ckpt$last_closed_window, 5L)
  expect_true(ref_win_final_ckpt$burn_in_ended)
  expect_identical(ref_win_final_ckpt$num_tempered_chains, 3L)
  expect_identical(ref_win_final_ckpt$num_samples, length(sim$sample_ids))
  expect_identical(ref_win_final_ckpt$num_loci, length(sim$loci))
  expect_identical(ref_win_final_ckpt$num_populations, 3L)
  expect_true(is.double(ref_win_final_ckpt$check_llik))
  expect_true(is.double(ref_win_final_ckpt$check_prior))
  expect_length(ref_win_final_ckpt$check_llik, 3L)
  expect_length(ref_win_final_ckpt$check_prior, 3L)
  expect_true(is.list(ref_win_final_ckpt$state))

  # Helper stripping only pre-checkpoint unthinned burn-in / swap histories and runtime.
  drop_burn_histories <- function(r) {
    r$total_runtime <- NULL
    r$llik_burnin <- NULL
    r$prior_burnin <- NULL
    r$posterior_burnin <- NULL
    r$swap_store <- NULL
    r
  }

  # Checkpoint and restore after Window k:
  #   k = 0 (mid-burn-in, across clone formation boundary)
  #   k = 2 (burn-in boundary)
  #   k = 3 (mid-sampling)
  for (k in c(0L, 2L, 3L)) {
    drv1 <- mcmc_driver_new(cargs, window = win, sink = "window")$driver
    for (w in 0:k) {
      mcmc_driver_step(drv1)
    }
    ckpt <- mcmc_driver_checkpoint(drv1)
    expect_identical(ckpt$last_closed_window, k)
    # Checkpointing draws nothing and is idempotent.
    expect_identical(mcmc_driver_checkpoint(drv1), ckpt)

    # Window sink: remaining Window buffers and final checkpoint match identically.
    restored_win <- mcmc_driver_restore(cargs, ckpt, window = win, sink = "window")$driver
    rem_steps <- ckpt_step_all(restored_win)
    expected_rem <- ref_win_steps[(k + 2L):length(ref_win_steps)]
    expect_identical(
      lapply(rem_steps, ckpt_drop_step_timing),
      lapply(expected_rem, ckpt_drop_step_timing),
      info = paste("window-sink remaining buffers after Window", k)
    )
    expect_identical(mcmc_driver_checkpoint(restored_win), ref_win_final_ckpt)

    # Accumulate sink restored from the same checkpoint.
    restored_acc <- mcmc_driver_restore(cargs, ckpt, window = win, sink = "accumulate")$driver
    rem_acc_steps <- ckpt_step_all(restored_acc)
    expect_identical(
      lapply(rem_acc_steps, ckpt_drop_step_timing),
      lapply(ref_acc_steps[(k + 2L):length(ref_acc_steps)], ckpt_drop_step_timing),
      info = paste("accumulate-sink remaining step reports after Window", k)
    )
    res_acc <- mcmc_driver_result(restored_acc)
    expect_identical(
      res_acc$swap_store,
      ref_acc_res$swap_store[(ckpt$sweeps_done + 1L):48L],
      info = paste("swap_store suffix after Window", k)
    )

    if (k == 0L || k == 2L) {
      # All sampling draws and end-of-run diagnostics are identical.
      expect_identical(
        drop_burn_histories(res_acc),
        drop_burn_histories(ref_acc_res),
        info = paste("accumulate-sink sampling result after Window", k)
      )
      if (k == 0L) {
        expect_identical(res_acc$llik_burnin, ref_acc_res$llik_burnin[9:24])
        expect_identical(res_acc$prior_burnin, ref_acc_res$prior_burnin[9:24])
        expect_identical(res_acc$posterior_burnin, ref_acc_res$posterior_burnin[9:24])
      } else {
        expect_length(res_acc$llik_burnin, 0L)
      }
    } else {
      # Mid-sampling (k = 3, 8 sampling sweeps / 4 recorded draws already done):
      # end-of-run diagnostics and remaining sampling draw suffixes match.
      expect_identical(res_acc$acceptance_rates, ref_acc_res$acceptance_rates)
      expect_identical(res_acc$sampling_variances, ref_acc_res$sampling_variances)
      expect_identical(res_acc$label_schedule, ref_acc_res$label_schedule)
      expect_identical(res_acc$temp_gradient, ref_acc_res$temp_gradient)
      expect_identical(res_acc$swap_acceptances, ref_acc_res$swap_acceptances)
      expect_identical(res_acc$swap_barriers, ref_acc_res$swap_barriers)
      expect_identical(res_acc$llik_sample, ref_acc_res$llik_sample[9:24])
      expect_identical(res_acc$prior_sample, ref_acc_res$prior_sample[9:24])
      expect_identical(res_acc$posterior_sample, ref_acc_res$posterior_sample[9:24])
      expect_identical(res_acc$coi, lapply(ref_acc_res$coi, function(v) v[5:12]))
      expect_identical(res_acc$lam_coi, lapply(ref_acc_res$lam_coi, function(v) v[5:12]))
      expect_identical(res_acc$clone_family, ref_acc_res$clone_family[5:12])
    }
  }
})

test_that("extending a 100-sample run to 200 with window dividing 100 equals a 200-sample run", {
  sim <- ckpt_sim_data(seed = 19L, num_samples = 10L, num_loci = 4L,
                       num_alleles = 4L, clone_families = FALSE)
  resolved_100 <- resolve_mcmc_args(
    sim,
    verbose = FALSE,
    burnin = 25,
    samples_per_chain = 100,
    thin = 5,
    pt_chains = 2,
    clone_sharing = TRUE,
    seed = 409L
  )
  resolved_200 <- resolve_mcmc_args(
    sim,
    verbose = FALSE,
    burnin = 25,
    samples_per_chain = 200,
    thin = 5,
    pt_chains = 2,
    clone_sharing = TRUE,
    seed = 409L
  )
  cargs_100 <- chain_args(resolved_100, 1L)
  cargs_200 <- chain_args(resolved_200, 1L)
  win <- 25L  # divides 100

  # Reference 200-sample runs (both sinks).
  ref_acc_drv <- mcmc_driver_new(cargs_200, window = win, sink = "accumulate")$driver
  ckpt_step_all(ref_acc_drv)
  ref_acc_res <- mcmc_driver_result(ref_acc_drv)

  ref_win_drv <- mcmc_driver_new(cargs_200, window = win, sink = "window")$driver
  ref_win_steps <- ckpt_step_all(ref_win_drv)

  # 1. In-place extension on accumulating sink.
  acc_drv <- mcmc_driver_new(cargs_100, window = win, sink = "accumulate")$driver
  acc_steps_1 <- ckpt_step_all(acc_drv)
  expect_true(acc_steps_1[[length(acc_steps_1)]]$done)
  expect_error(mcmc_driver_step(acc_drv), "completed")

  # Refuses smaller target and invalid targets; equal target is a no-op.
  expect_error(mcmc_driver_extend(acc_drv, 99L), "smaller")
  expect_error(mcmc_driver_extend(acc_drv, -1L), "samples")
  expect_error(mcmc_driver_extend(acc_drv, 150.5), "samples")
  expect_error(mcmc_driver_extend(acc_drv, NA_integer_), "samples")
  mcmc_driver_extend(acc_drv, 100L)
  expect_error(mcmc_driver_step(acc_drv), "completed")

  mcmc_driver_extend(acc_drv, 200L)
  acc_steps_2 <- ckpt_step_all(acc_drv)
  expect_length(acc_steps_2, 4L)
  expect_identical(
    ckpt_drop_result_timing(mcmc_driver_result(acc_drv)),
    ckpt_drop_result_timing(ref_acc_res)
  )

  # 2. Checkpoint at 100, restore into fresh window-sink driver, extend to 200.
  win_drv <- mcmc_driver_new(cargs_100, window = win, sink = "window")$driver
  win_steps_1 <- ckpt_step_all(win_drv)
  ckpt_100 <- mcmc_driver_checkpoint(win_drv)
  expect_identical(ckpt_100$samples_done, 100L)
  expect_identical(ckpt_100$samples_target, 100L)

  restored_win <- mcmc_driver_restore(cargs_100, ckpt_100, window = win, sink = "window")$driver
  expect_error(mcmc_driver_step(restored_win), "completed")
  expect_error(mcmc_driver_extend(restored_win, 50L), "smaller")
  mcmc_driver_extend(restored_win, 200L)
  win_steps_2 <- ckpt_step_all(restored_win)

  combined_steps <- c(win_steps_1, win_steps_2)
  # The Window closing at 100 had status "completed" / done = TRUE in the 100-sample
  # run whereas in the 200-sample run it had status "running" / done = FALSE.
  # All data buffers, events, iterations, and window numbers must match identically.
  expect_length(combined_steps, length(ref_win_steps))
  for (idx in seq_along(ref_win_steps)) {
    got <- combined_steps[[idx]]
    want <- ref_win_steps[[idx]]
    expect_identical(got$window, want$window)
    expect_identical(got$phase, want$phase)
    expect_identical(got$first_iteration, want$first_iteration)
    expect_identical(got$last_iteration, want$last_iteration)
    expect_identical(got$sweeps, want$sweeps)
    expect_identical(got$burn_in_ended, want$burn_in_ended)
    expect_identical(got$tables, want$tables)
    expect_identical(got$events, want$events)
  }
})

test_that("run_mcmc(window = w) matches row-bound sampling buffers of a window-sink driver", {
  sim <- ckpt_sim_data(seed = 23L, num_samples = 14L, num_loci = 4L, num_alleles = 4L)
  win <- 10L

  fit <- run_mcmc(
    sim,
    verbose = FALSE,
    burnin = 20,
    samples_per_chain = 20,
    thin = 2,
    window = win,
    num_populations = 2,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 0L,
    pt_chains = 2,
    seed = 503L
  )

  resolved <- resolve_mcmc_args(
    sim,
    verbose = FALSE,
    burnin = 20,
    samples_per_chain = 20,
    thin = 2,
    window = win,
    num_populations = 2,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 0L,
    pt_chains = 2,
    seed = 503L
  )
  cargs <- chain_args(resolved, 1L)

  drv <- mcmc_driver_new(cargs, window = win, sink = "window")$driver
  steps <- ckpt_step_all(drv)
  reshaped <- ckpt_reshape_sampling_buffers(steps, cargs)

  ch <- fit$chains[[1L]]
  thin_idx <- seq(1L, length(ch$llik_sample), by = cargs$thin)
  expect_identical(ch$llik_sample[thin_idx], reshaped$likelihood)
  expect_identical(ch$prior_sample[thin_idx], reshaped$prior)
  expect_identical(ch$posterior_sample[thin_idx], reshaped$posterior)
  expect_identical(ch$coi, reshaped$coi)
  expect_identical(ch$relatedness, reshaped$relatedness)
  expect_identical(ch$eps_pos, reshaped$eps_pos)
  expect_identical(ch$eps_neg, reshaped$eps_neg)
  expect_identical(ch$lam_coi, reshaped$lam_coi)
  expect_identical(ch$mean_coi, moire:::coi_prior_mean(reshaped$lam_coi, cargs$max_coi))
  expect_identical(ch$allele_freqs, reshaped$allele_freqs)
  expect_identical(ch$ancestral_freqs, reshaped$ancestral_freqs)
  expect_identical(ch$population_labels, reshaped$population_labels)
  expect_identical(ch$population_membership, reshaped$population_membership)
  expect_identical(ch$population_weights, reshaped$population_weights)
  expect_identical(ch$population_drift, reshaped$population_drift)
  expect_identical(ch$population_drift_mean, reshaped$population_drift_mean)
  expect_identical(ch$population_drift_concentration, reshaped$population_drift_concentration)
  expect_identical(ch$carried_clones, reshaped$carried_clones)
  expect_identical(ch$clone_founders, reshaped$clone_founders)
  expect_identical(ch$clone_family, reshaped$clone_family)
  expect_identical(ch$clone_fill_rate, reshaped$clone_fill_rate)
  expect_identical(ch$clone_concentration, reshaped$clone_concentration)
  expect_identical(ch$founder_mismatch_rate, reshaped$founder_mismatch_rate)
  expect_identical(ch$family_joining_rate, reshaped$family_joining_rate)
  expect_identical(ch$group_drift, reshaped$group_drift)

  # Confirm canonicalization actually distinguishes window = w from window = NULL.
  fit_nowin <- run_mcmc(
    sim,
    verbose = FALSE,
    burnin = 20,
    samples_per_chain = 20,
    thin = 2,
    window = NULL,
    num_populations = 2,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 0L,
    pt_chains = 2,
    seed = 503L
  )
  expect_false(identical(fit$chains[[1L]]$llik_sample, fit_nowin$chains[[1L]]$llik_sample))
})

test_that("partial Windows (phase end, run end, max_runtime) canonicalize unconditionally so restore passes exact double checks", {
  sim <- ckpt_sim_data(seed = 29L, num_samples = 10L, num_loci = 4L,
                       num_alleles = 4L, clone_families = FALSE)
  # Partial burn-in Window (13 %% 6 == 1) and partial sampling Window (14 %% 6 == 2).
  resolved <- resolve_mcmc_args(
    sim,
    verbose = FALSE,
    burnin = 13,
    samples_per_chain = 14,
    thin = 2,
    pt_chains = 2,
    clone_sharing = TRUE,
    seed = 601L
  )
  cargs <- chain_args(resolved, 1L)
  win <- 6L

  ref_drv <- mcmc_driver_new(cargs, window = win, sink = "window")$driver
  ref_steps <- ckpt_step_all(ref_drv)
  expect_identical(vapply(ref_steps, `[[`, integer(1), "sweeps"), c(6L, 6L, 1L, 6L, 6L, 2L))

  # Checkpoint right after the 1-sweep partial burn-in Window (Window 2).
  drv_p <- mcmc_driver_new(cargs, window = win, sink = "window")$driver
  for (i in 1:3) st <- mcmc_driver_step(drv_p)
  expect_identical(st$sweeps, 1L)
  expect_true(st$burn_in_ended)
  ckpt_partial_burn <- mcmc_driver_checkpoint(drv_p)
  restored_p <- mcmc_driver_restore(cargs, ckpt_partial_burn, window = win, sink = "window")$driver
  rem_p <- ckpt_step_all(restored_p)
  expect_identical(
    lapply(rem_p, ckpt_drop_step_timing),
    lapply(ref_steps[4:6], ckpt_drop_step_timing)
  )

  # Checkpoint right after the 2-sweep partial end-of-run Window (Window 5) and restore.
  ckpt_partial_end <- mcmc_driver_checkpoint(restored_p)
  restored_end <- mcmc_driver_restore(cargs, ckpt_partial_end, window = win, sink = "window")$driver
  expect_identical(mcmc_driver_checkpoint(restored_end), ckpt_partial_end)

  # Partial 0-sweep max_runtime Window canonicalizes and restores cleanly.
  cargs_mr <- cargs
  cargs_mr$max_runtime <- 0
  drv_mr <- mcmc_driver_new(cargs_mr, window = win, sink = "window")$driver
  st_mr <- mcmc_driver_step(drv_mr)
  expect_identical(st_mr$status, "max_runtime")
  expect_identical(st_mr$sweeps, 0L)
  ckpt_mr <- mcmc_driver_checkpoint(drv_mr)
  expect_identical(ckpt_mr$sweeps_done, 0L)
  expect_identical(ckpt_mr$last_closed_window, 0L)

  # Restore with max_runtime = Inf and verify stepping proceeds cleanly from sweep 0.
  restored_mr <- mcmc_driver_restore(cargs, ckpt_mr, window = win, sink = "window")$driver
  st_after_mr <- mcmc_driver_step(restored_mr)
  expect_identical(st_after_mr$window, 1L)
  expect_identical(st_after_mr$first_iteration, 1L)
  expect_identical(st_after_mr$last_iteration, 6L)
  expect_identical(st_after_mr$sweeps, 6L)
})

test_that("mcmc_driver_restore refuses mismatched window, data, build ids, dimensions, or tampered double check values before any sweep", {
  sim <- ckpt_sim_data(seed = 31L, num_samples = 10L, num_loci = 4L,
                       num_alleles = 4L, clone_families = FALSE)
  resolved <- resolve_mcmc_args(
    sim,
    verbose = FALSE,
    burnin = 12,
    samples_per_chain = 12,
    thin = 2,
    pt_chains = 2,
    seed = 701L
  )
  cargs <- chain_args(resolved, 1L)
  win <- 6L

  drv <- mcmc_driver_new(cargs, window = win, sink = "window")$driver
  mcmc_driver_step(drv)
  ckpt <- mcmc_driver_checkpoint(drv)

  # Different window (both another positive integer and NA/NULL).
  expect_error(mcmc_driver_restore(cargs, ckpt, window = 4L, sink = "window"), "window")
  expect_error(mcmc_driver_restore(cargs, ckpt, window = NA, sink = "window"), "window")
  expect_error(mcmc_driver_restore(cargs, ckpt, window = NULL, sink = "window"), "window")

  # Different data (flips one observed allele bit).
  cargs_diff_data <- cargs
  cargs_diff_data$data[[1L]][[1L]][[1L]] <- 1L - cargs_diff_data$data[[1L]][[1L]][[1L]]
  expect_error(
    mcmc_driver_restore(cargs_diff_data, ckpt, window = win, sink = "window"),
    "input_sha256"
  )

  # Different missingness mask.
  cargs_diff_miss <- cargs
  cargs_diff_miss$is_missing[1L, 1L] <- !cargs_diff_miss$is_missing[1L, 1L]
  expect_error(
    mcmc_driver_restore(cargs_diff_miss, ckpt, window = win, sink = "window"),
    "input_sha256"
  )

  # Tampered check_llik: both coarse and sub-float (1e-12) perturbation must error!
  bad_llik_coarse <- ckpt
  bad_llik_coarse$check_llik[[1L]] <- bad_llik_coarse$check_llik[[1L]] + 1.0
  expect_error(
    mcmc_driver_restore(cargs, bad_llik_coarse, window = win, sink = "window"),
    "check_llik"
  )

  bad_llik_tiny <- ckpt
  bad_llik_tiny$check_llik[[2L]] <- bad_llik_tiny$check_llik[[2L]] + 1e-12
  expect_error(
    mcmc_driver_restore(cargs, bad_llik_tiny, window = win, sink = "window"),
    "check_llik"
  )

  bad_llik_na <- ckpt
  bad_llik_na$check_llik[[1L]] <- NA_real_
  expect_error(
    mcmc_driver_restore(cargs, bad_llik_na, window = win, sink = "window"),
    "check_llik"
  )

  # Tampered check_prior (sub-float perturbation).
  bad_prior <- ckpt
  bad_prior$check_prior[[1L]] <- bad_prior$check_prior[[1L]] + 1e-12
  expect_error(
    mcmc_driver_restore(cargs, bad_prior, window = win, sink = "window"),
    "check_prior"
  )

  # Format version and build guards.
  bad_fmt <- ckpt
  bad_fmt$format_version <- 99L
  expect_error(mcmc_driver_restore(cargs, bad_fmt, window = win, sink = "window"), "format_version")

  bad_pkg <- ckpt
  bad_pkg$package_version <- "0.0.0-other"
  expect_error(mcmc_driver_restore(cargs, bad_pkg, window = win, sink = "window"), "package_version")

  bad_cc <- ckpt
  bad_cc$compiler_id <- "other-compiler 0.0"
  expect_error(mcmc_driver_restore(cargs, bad_cc, window = win, sink = "window"), "compiler_id")

  bad_std <- ckpt
  bad_std$stdlib_id <- "other-stdlib 0"
  expect_error(mcmc_driver_restore(cargs, bad_std, window = win, sink = "window"), "stdlib_id")

  # Dimension mismatch (e.g. different pt_chains count in args).
  cargs_pt3 <- cargs
  cargs_pt3$pt_chains <- c(1, 0.5, 0)
  expect_error(
    mcmc_driver_restore(cargs_pt3, ckpt, window = win, sink = "window"),
    "num_tempered_chains"
  )

  # Cleared external pointer errors with documented message on checkpoint and extend.
  tf <- tempfile(fileext = ".rds")
  on.exit(unlink(tf), add = TRUE)
  saveRDS(drv, tf)
  reloaded <- readRDS(tf)
  expected_msg <- "the sampler for this run is gone; open the store and call resume_mcmc\\(\\)"
  expect_error(mcmc_driver_checkpoint(reloaded), expected_msg)
  expect_error(mcmc_driver_extend(reloaded, 24L), expected_msg)
  expect_error(mcmc_driver_checkpoint(NULL), expected_msg)
  expect_error(mcmc_driver_extend(NULL, 24L), expected_msg)

  # GenotypingData generation guard fires on checkpoint and extend.
  sim2 <- ckpt_sim_data(seed = 37L, num_samples = 8L, num_loci = 3L,
                        num_alleles = 4L, clone_families = FALSE)
  cargs2 <- chain_args(
    resolve_mcmc_args(sim2, verbose = FALSE, burnin = 6, samples_per_chain = 6, seed = 702L),
    1L
  )
  drv_a <- mcmc_driver_new(cargs, window = win, sink = "window")$driver
  drv_b <- mcmc_driver_new(cargs2, window = win, sink = "window")$driver
  expect_error(mcmc_driver_checkpoint(drv_a), "GenotypingData")
  expect_error(mcmc_driver_extend(drv_a, 24L), "GenotypingData")
  expect_identical(mcmc_driver_step(drv_b)$window, 0L)
})
