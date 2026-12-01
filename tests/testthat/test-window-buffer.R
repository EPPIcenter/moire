# Helpers for comparing the window-buffer sink against the accumulating sink.

wb_sim_data <- function(seed = 101L, num_samples = 12L, num_loci = 4L,
                        num_alleles = 4L, ...) {
  set.seed(seed)
  simulate_data(
    coi_rate = 1.5,
    num_samples = num_samples,
    locus_freq_alphas = replicate(num_loci, rep(1, num_alleles), simplify = FALSE),
    epsilon_pos = 0.01,
    epsilon_neg = 0.05,
    missingness = 0,
    ...
  )
}

wb_run_driver <- function(cargs, window, sink) {
  created <- mcmc_driver_new(cargs, window = window, sink = sink)
  expect_false(isTRUE(created$initialization_failed))
  steps <- list()
  repeat {
    st <- mcmc_driver_step(created$driver)
    steps[[length(steps) + 1L]] <- st
    if (isTRUE(st$done)) {
      break
    }
  }
  list(driver = created$driver, steps = steps)
}

wb_rbind_table <- function(steps, table_name, phase = NULL) {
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

wb_collect_events <- function(steps, type = NULL) {
  out <- list()
  for (st in steps) {
    for (ev in st$events) {
      if (is.null(type) || identical(ev$type, type)) {
        ev$window <- st$window
        ev$phase <- st$phase
        out[[length(out) + 1L]] <- ev
      }
    }
  }
  out
}

# Reshape row-bound sampling-phase Window buffers back to the accumulating
# sink's exact field shapes so identical() can compare them field by field.
wb_reshape_sampling <- function(steps, cargs) {
  rs <- wb_rbind_table(steps, "run_scalars", phase = "sampling")
  smp <- wb_rbind_table(steps, "samples", phase = "sampling")
  pops <- wb_rbind_table(steps, "populations", phase = "sampling")
  mem <- wb_rbind_table(steps, "population_membership", phase = "sampling")
  af <- wb_rbind_table(steps, "allele_frequencies", phase = "sampling")
  anc <- wb_rbind_table(steps, "ancestral_frequencies", phase = "sampling")
  sc <- wb_rbind_table(steps, "sample_clones", phase = "sampling")
  cl <- wb_rbind_table(steps, "clones", phase = "sampling")
  fam <- wb_rbind_table(steps, "families", phase = "sampling")
  cf <- wb_rbind_table(steps, "clone_founders", phase = "sampling")
  lg <- wb_rbind_table(steps, "latent_genotypes", phase = "sampling")

  iters <- rs$iteration
  n_steps <- length(iters)
  # cargs$data is indexed [locus][sample][allele]
  n_loci <- length(cargs$data)
  n_samples <- length(cargs$data[[1L]])
  n_pops <- as.integer(cargs$num_populations)
  num_alleles <- vapply(cargs$data, function(loc) length(loc[[1L]]), integer(1))

  out <- list()
  out$likelihood <- rs$likelihood
  out$prior <- rs$prior
  out$posterior <- rs$posterior

  # Per-sample traces
  sample_vec <- function(col) {
    lapply(seq_len(n_samples), function(i) smp[[col]][smp$sample_idx == i])
  }
  out$coi <- sample_vec("coi")
  out$eps_pos <- sample_vec("eps_pos")
  out$eps_neg <- sample_vec("eps_neg")
  if ("relatedness" %in% names(smp)) {
    out$relatedness <- sample_vec("relatedness")
  }
  if ("population" %in% names(smp)) {
    out$population_labels <- sample_vec("population")
  }
  if ("within_host_evenness" %in% names(smp)) {
    out$within_host_evenness <- sample_vec("within_host_evenness")
  }
  if ("co_transmitting" %in% names(smp)) {
    out$co_transmitting <- sample_vec("co_transmitting")
  }

  # lam_coi
  if (isTRUE(cargs$population_coi)) {
    out$lam_coi <- lapply(seq_len(n_pops), function(k) {
      pops$lam_coi[pops$population == k]
    })
  } else {
    out$lam_coi <- rs$lam_coi
  }

  # Population-level traces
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
    if ("co_transmission_fraction" %in% names(pops)) {
      out$co_transmission_fraction <- lapply(seq_len(n_pops), function(k) {
        pops$co_transmission_fraction[pops$population == k]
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

  # Scalar traces on run_scalars
  for (nm in c(
    "population_drift_mean", "population_drift_concentration",
    "site_field_variance", "site_field_length", "site_field_nugget",
    "clone_fill_rate", "clone_concentration", "founder_mismatch_rate",
    "family_joining_rate", "group_drift",
    "partial_member_rate", "member_side_rate", "partial_side_rate",
    "outsider_local_rate",
    "evenness_log_mean", "evenness_log_sd",
    "co_transmission_duplication"
  )) {
    if (nm %in% names(rs)) {
      out[[nm]] <- rs[[nm]]
    }
  }

  # Allele frequencies: [pop][locus][step] -> numeric(A_l)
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

  # Ancestral frequencies: [locus][step] -> numeric(A_l)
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

  # Shared clones & families
  if (isTRUE(cargs$clone_sharing)) {
    out$carried_clones <- lapply(seq_len(n_samples), function(i) {
      lapply(seq_len(n_steps), function(t) {
        if (is.null(sc)) {
          return(integer(0))
        }
        idx <- sc$sample_idx == i & sc$iteration == iters[[t]]
        if (!any(idx)) integer(0) else sort(sc$clone_id[idx])
      })
    })
    out$clone_founders <- lapply(seq_len(n_steps), function(t) {
      if (is.null(cf)) {
        return(matrix(integer(0), nrow = n_loci, ncol = 0L))
      }
      idx <- which(cf$iteration == iters[[t]])
      if (length(idx) == 0L) {
        return(matrix(integer(0), nrow = n_loci, ncol = 0L))
      }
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
        ord <- idx[order(cl$clone_id[idx])]
        cl$family_id[ord]
      })
      if ("origin" %in% names(cl)) {
        out$clone_origin <- lapply(seq_len(n_steps), function(t) {
          idx <- which(cl$iteration == iters[[t]])
          if (length(idx) == 0L) return(integer(0))
          cl$origin[idx[order(cl$clone_id[idx])]]
        })
      }
      if ("outsider_origin" %in% names(cl)) {
        out$clone_outsider_origin <- lapply(seq_len(n_steps), function(t) {
          idx <- which(cl$iteration == iters[[t]])
          if (length(idx) == 0L) return(integer(0))
          cl$outsider_origin[idx[order(cl$clone_id[idx])]]
        })
      }
      if ("descent_share" %in% names(cl)) {
        out$clone_descent_share <- lapply(seq_len(n_steps), function(t) {
          idx <- which(cl$iteration == iters[[t]])
          if (length(idx) == 0L) return(numeric(0))
          cl$descent_share[idx[order(cl$clone_id[idx])]]
        })
        out$clone_partial <- lapply(seq_len(n_steps), function(t) {
          idx <- which(cl$iteration == iters[[t]])
          if (length(idx) == 0L) return(integer(0))
          as.integer(cl$is_partial[idx[order(cl$clone_id[idx])]])
        })
      }
      if ("side" %in% names(cl)) {
        out$clone_side <- lapply(seq_len(n_steps), function(t) {
          idx <- which(cl$iteration == iters[[t]])
          if (length(idx) == 0L) return(integer(0))
          cl$side[idx[order(cl$clone_id[idx])]]
        })
      }
      if ("outcross_id" %in% names(cl)) {
        out$clone_outcross <- lapply(seq_len(n_steps), function(t) {
          idx <- which(cl$iteration == iters[[t]])
          if (length(idx) == 0L) return(integer(0))
          cl$outcross_id[idx[order(cl$clone_id[idx])]]
        })
      }
      if (!is.null(fam) && "parent_likeness" %in% names(fam)) {
        out$clone_parent_likeness <- lapply(seq_len(n_steps), function(t) {
          idx <- which(cl$iteration == iters[[t]])
          if (length(idx) == 0L) return(numeric(0))
          fids <- cl$family_id[idx[order(cl$clone_id[idx])]]
          f_idx <- which(fam$iteration == iters[[t]])
          f_map <- fam$parent_likeness[f_idx]
          names(f_map) <- as.character(fam$family_id[f_idx])
          unname(vapply(fids, function(fid) {
            if (is.na(fid)) NA_real_ else f_map[[as.character(fid)]]
          }, numeric(1)))
        })
      }
    }
  }

  # Latent genotypes: bitstring -> sorted 0-based integer vector
  if (!is.null(lg)) {
    out$latent_genotypes <- lapply(seq_len(n_samples), function(i) {
      sub_i <- lg$sample_idx == i
      loc_i <- lg$locus_idx[sub_i]
      it_i <- lg$iteration[sub_i]
      al_i <- lg$alleles[sub_i]
      lapply(seq_len(n_loci), function(l) {
        sub_l <- loc_i == l
        it_l <- it_i[sub_l]
        al_l <- al_i[sub_l]
        lapply(seq_len(n_steps), function(t) {
          bits <- al_l[it_l == iters[[t]]]
          expect_length(bits, 1L)
          expect_identical(nchar(bits), num_alleles[[l]])
          which(strsplit(bits, "", fixed = TRUE)[[1L]] == "1") - 1L
        })
      })
    })
  }

  out
}

# Verify acceptance deltas summed across all Windows equal fit's acceptance_rates.
wb_expect_acceptance_parity <- function(steps, acc_res, cargs) {
  acc <- wb_rbind_table(steps, "acceptance")
  expect_false(is.null(acc))
  samplers <- mcmc_samplers(cargs)
  n_pt <- length(acc_res$acceptance_rates)

  expect_setequal(unique(acc$sampler), samplers$sampler)
  expect_identical(sort(unique(acc$tempered_chain)), as.double(seq_len(n_pt) - 1L))

  sum_for <- function(r0, name, col = "accepted") {
    vals <- acc[[col]][acc$tempered_chain == r0 & acc$sampler == name]
    if (all(is.na(vals))) NA_real_ else sum(vals)
  }

  for (r in seq_len(n_pt)) {
    r0 <- as.double(r - 1L)
    rates <- acc_res$acceptance_rates[[r]]

    expect_identical(sum_for(r0, "allele_freq"), as.double(sum(unlist(rates$allele_freq_accept))))
    expect_identical(sum_for(r0, "coi"), as.double(sum(rates$coi_accept)))
    expect_identical(sum_for(r0, "eps_neg"), as.double(sum(rates$eps_neg_accept)))
    expect_identical(sum_for(r0, "eps_pos"), as.double(sum(rates$eps_pos_accept)))
    expect_identical(sum_for(r0, "eff_coi"), as.double(sum(rates$eff_coi_accept)))
    expect_identical(sum_for(r0, "full_sample"), as.double(sum(rates$full_sample_accept)))
    expect_identical(sum_for(r0, "mean_coi"), as.double(sum(rates$mean_coi_accept)))
    expect_identical(sum_for(r0, "drift"), as.double(sum(rates$drift_accept)))
    expect_identical(sum_for(r0, "ancestral_freq"), as.double(sum(unlist(rates$ancestral_freq_accept))))
    expect_identical(sum_for(r0, "drift_mean"), as.double(rates$drift_hyper_accept[[1L]]))
    expect_identical(sum_for(r0, "drift_conc"), as.double(rates$drift_hyper_accept[[2L]]))
    expect_identical(sum_for(r0, "split"), as.double(rates$split_accept))
    expect_identical(sum_for(r0, "split", "proposed"), as.double(rates$split_attempt))
    expect_identical(sum_for(r0, "split_blocked"), as.double(rates$split_blocked))
    expect_true(is.na(sum_for(r0, "split_blocked", "proposed")))
    expect_identical(sum_for(r0, "label"), as.double(rates$label_accept))
    expect_identical(sum_for(r0, "label", "proposed"), as.double(rates$label_attempt))
    expect_identical(sum_for(r0, "merge"), as.double(rates$merge_accept))
    expect_identical(sum_for(r0, "merge", "proposed"), as.double(rates$merge_attempt))

    if (isTRUE(cargs$clone_sharing)) {
      expect_identical(sum_for(r0, "founder_mismatch"), as.double(rates$founder_mismatch_accept))
      expect_identical(sum_for(r0, "founder_phase"), as.double(rates$founder_phase_accept))
      expect_identical(sum_for(r0, "founder_phase", "proposed"), as.double(rates$founder_phase_attempt))
      if (as.integer(cargs$num_populations) > 1L) {
        expect_identical(sum_for(r0, "clone_group", "proposed"), as.double(rates$clone_group_attempt))
        expect_identical(sum_for(r0, "clone_group_capped"), as.double(rates$clone_group_capped))
        expect_true(is.na(sum_for(r0, "clone_group_capped", "proposed")))
      }
    }
    if (isTRUE(cargs$clone_sharing) && isTRUE(cargs$kin_table_moves)) {
      expect_identical(sum_for(r0, "kin_carrier"), as.double(rates$kin_carrier_accept))
      expect_identical(sum_for(r0, "kin_carrier", "proposed"), as.double(rates$kin_carrier_attempt))
      expect_identical(sum_for(r0, "kin_member"), as.double(rates$kin_member_accept))
      expect_identical(sum_for(r0, "kin_member", "proposed"), as.double(rates$kin_member_attempt))
      expect_identical(sum_for(r0, "kin_pair"), as.double(rates$kin_pair_accept))
      expect_identical(sum_for(r0, "kin_pair", "proposed"), as.double(rates$kin_pair_attempt))
      expect_identical(sum_for(r0, "kin_sib"), as.double(rates$kin_sib_accept))
      expect_identical(sum_for(r0, "kin_sib", "proposed"), as.double(rates$kin_sib_attempt))
    }
    if (isTRUE(cargs$clone_families)) {
      expect_identical(sum_for(r0, "group_drift"), as.double(rates$group_drift_accept))
      expect_identical(sum_for(r0, "clone_split"), as.double(rates$clone_split_accept))
      expect_identical(sum_for(r0, "clone_split", "proposed"), as.double(rates$clone_split_attempt))
      expect_identical(sum_for(r0, "clone_merge"), as.double(rates$clone_merge_accept))
      expect_identical(sum_for(r0, "clone_merge", "proposed"), as.double(rates$clone_merge_attempt))
      expect_identical(sum_for(r0, "group_status"), as.double(rates$group_status_accept))
      expect_identical(sum_for(r0, "group_status", "proposed"), as.double(rates$group_status_attempt))
    }
  }
}

test_that("K = 1 window-buffer sink matches accumulating sink identically and resets buffers between Windows", {
  sim <- wb_sim_data(seed = 101L, num_samples = 10L, num_loci = 4L)
  resolved <- resolve_mcmc_args(
    sim,
    verbose = FALSE,
    burnin = 14,
    samples_per_chain = 16,
    thin = 2,
    pt_chains = 1,
    seed = 201L
  )
  cargs <- chain_args(resolved, 1L)

  samplers <- mcmc_samplers(cargs)
  expect_s3_class(samplers, "data.frame")
  expect_identical(names(samplers), c("sampler", "type", "target"))
  expect_identical(
    samplers$sampler,
    c(
      "allele_freq", "coi", "eps_neg", "eps_pos", "eff_coi", "full_sample",
      "mean_coi", "drift", "ancestral_freq", "drift_mean", "drift_conc",
      "split", "split_blocked", "label", "merge"
    )
  )

  acc_run <- wb_run_driver(cargs, window = 6L, sink = "accumulate")
  acc_res <- mcmc_driver_result(acc_run$driver)
  win_run <- wb_run_driver(cargs, window = 6L, sink = "window")

  # Burn-in Windows have light traces and acceptance only (no heavy tables, no populations for K = 1).
  burn_steps <- Filter(function(s) identical(s$phase, "burn_in"), win_run$steps)
  samp_steps <- Filter(function(s) identical(s$phase, "sampling"), win_run$steps)
  expect_length(burn_steps, 3L)
  expect_length(samp_steps, 3L)

  for (st in burn_steps) {
    expect_true(all(c("run_scalars", "samples", "acceptance") %in% names(st$tables)))
    expect_false("allele_frequencies" %in% names(st$tables))
    expect_false("ancestral_frequencies" %in% names(st$tables))
    expect_false("clone_founders" %in% names(st$tables))
    expect_false("latent_genotypes" %in% names(st$tables))
    expect_false("populations" %in% names(st$tables))
    expect_false("chains" %in% names(st$tables))
    expect_false("swaps" %in% names(st$tables))
    # Every recorded iteration belongs strictly to this Window (buffers reset cleanly).
    iters <- st$tables$run_scalars$iteration
    expect_true(all(iters >= st$first_iteration & iters <= st$last_iteration))
  }
  for (st in samp_steps) {
    expect_true(all(c("run_scalars", "samples", "allele_frequencies", "acceptance") %in% names(st$tables)))
    iters <- st$tables$run_scalars$iteration
    expect_true(all(iters >= st$first_iteration & iters <= st$last_iteration))
  }

  # Reshaped sampling buffers match accumulating sink identically.
  reshaped <- wb_reshape_sampling(win_run$steps, cargs)
  thin_idx <- seq(1L, length(acc_res$llik_sample), by = cargs$thin)
  expect_identical(reshaped$likelihood, acc_res$llik_sample[thin_idx])
  expect_identical(reshaped$prior, acc_res$prior_sample[thin_idx])
  expect_identical(reshaped$posterior, acc_res$posterior_sample[thin_idx])
  expect_identical(reshaped$coi, acc_res$coi)
  expect_identical(reshaped$relatedness, acc_res$relatedness)
  expect_identical(reshaped$eps_pos, acc_res$eps_pos)
  expect_identical(reshaped$eps_neg, acc_res$eps_neg)
  expect_identical(reshaped$lam_coi, acc_res$lam_coi)
  expect_identical(reshaped$allele_freqs, acc_res$allele_freqs)

  # Acceptance deltas sum to cumulative acceptance_rates.
  wb_expect_acceptance_parity(win_run$steps, acc_res, cargs)

  # burn_in_ended appears once, on the Window closing burn-in.
  bie <- wb_collect_events(win_run$steps, "burn_in_ended")
  expect_length(bie, 1L)
  expect_identical(bie[[1L]]$window, 2L)
  expect_identical(bie[[1L]]$iteration, 14)
  expect_identical(bie[[1L]]$payload$temperatures, acc_res$temp_gradient)
  expect_identical(
    bie[[1L]]$payload$label_schedule[[1L]]$gibbs_interval,
    as.integer(acc_res$label_schedule[[1L]][["gibbs_interval"]])
  )
  # NaN -> NA_real_ (not NaN) so JSON encodes null
  expect_true(is.na(bie[[1L]]$payload$label_schedule[[1L]]$velocity_gibbs))
  expect_false(is.nan(bie[[1L]]$payload$label_schedule[[1L]]$velocity_gibbs))
  expect_identical(bie[[1L]]$payload$sampling_variances, acc_res$sampling_variances)

  # mcmc_driver_result() is refused for the window sink.
  expect_error(mcmc_driver_result(win_run$driver), "accumulate")
})

test_that("unlabelled K = 3 with PT = 3, auto label schedule, and temp adaptation matches accumulating sink", {
  sim <- wb_sim_data(seed = 102L, num_samples = 18L, num_loci = 4L, num_alleles = 4L)
  resolved <- resolve_mcmc_args(
    sim,
    verbose = FALSE,
    burnin = 30,
    samples_per_chain = 18,
    thin = 2,
    num_populations = 3,
    hierarchical_drift = TRUE,
    sample_ancestral = TRUE,
    population_coi = TRUE,
    label_gibbs_interval = "auto",
    pt_chains = 3,
    pt_grad = 3,
    adapt_temp = TRUE,
    pre_adapt_steps = 4,
    temp_adapt_steps = 8,
    seed = 202L
  )
  cargs <- chain_args(resolved, 1L)

  acc_run <- wb_run_driver(cargs, window = 10L, sink = "accumulate")
  acc_res <- mcmc_driver_result(acc_run$driver)
  win_run <- wb_run_driver(cargs, window = 10L, sink = "window")

  # Burn-in vs sampling table presence.
  burn_steps <- Filter(function(s) identical(s$phase, "burn_in"), win_run$steps)
  samp_steps <- Filter(function(s) identical(s$phase, "sampling"), win_run$steps)
  for (st in burn_steps) {
    expect_true(all(c(
      "run_scalars", "samples", "populations", "population_membership",
      "chains", "acceptance", "swaps"
    ) %in% names(st$tables)))
    expect_false("allele_frequencies" %in% names(st$tables))
    expect_false("ancestral_frequencies" %in% names(st$tables))
  }
  for (st in samp_steps) {
    expect_true(all(c(
      "run_scalars", "samples", "populations", "population_membership",
      "allele_frequencies", "ancestral_frequencies", "chains", "acceptance", "swaps"
    ) %in% names(st$tables)))
    # Sampling swaps have NA barriers.
    expect_true(all(is.na(st$tables$swaps$barrier)))
  }

  # Reshaped sampling buffers match accumulating sink identically.
  reshaped <- wb_reshape_sampling(win_run$steps, cargs)
  thin_idx <- seq(1L, length(acc_res$llik_sample), by = cargs$thin)
  expect_identical(reshaped$likelihood, acc_res$llik_sample[thin_idx])
  expect_identical(reshaped$prior, acc_res$prior_sample[thin_idx])
  expect_identical(reshaped$posterior, acc_res$posterior_sample[thin_idx])
  expect_identical(reshaped$coi, acc_res$coi)
  expect_identical(reshaped$relatedness, acc_res$relatedness)
  expect_identical(reshaped$eps_pos, acc_res$eps_pos)
  expect_identical(reshaped$eps_neg, acc_res$eps_neg)
  expect_identical(reshaped$lam_coi, acc_res$lam_coi)
  expect_identical(reshaped$population_labels, acc_res$population_labels)
  expect_identical(reshaped$population_membership, acc_res$population_membership)
  expect_identical(reshaped$population_weights, acc_res$population_weights)
  expect_identical(reshaped$population_drift, acc_res$population_drift)
  expect_identical(reshaped$population_drift_mean, acc_res$population_drift_mean)
  expect_identical(
    reshaped$population_drift_concentration,
    acc_res$population_drift_concentration
  )
  expect_identical(reshaped$allele_freqs, acc_res$allele_freqs)
  expect_identical(reshaped$ancestral_freqs, acc_res$ancestral_freqs)

  # chains table slot 0 matches run_scalars.
  ch_samp <- wb_rbind_table(win_run$steps, "chains", phase = "sampling")
  slot0 <- ch_samp$temperature_slot == 0
  expect_identical(ch_samp$likelihood[slot0], reshaped$likelihood)
  expect_identical(ch_samp$prior[slot0], reshaped$prior)
  expect_identical(sort(unique(ch_samp$tempered_chain)), c(0, 1, 2))

  # Acceptance deltas sum to cumulative acceptance_rates per tempered chain.
  wb_expect_acceptance_parity(win_run$steps, acc_res, cargs)

  # Summing sampling-phase swaps.accepted per pair equals swap_acceptances.
  sw_samp <- wb_rbind_table(win_run$steps, "swaps", phase = "sampling")
  pair_sums <- vapply(
    c(0, 1),
    function(k) sum(sw_samp$accepted[sw_samp$temperature_pair == k]),
    numeric(1)
  )
  expect_identical(pair_sums, as.double(acc_res$swap_acceptances))

  # Adaptive burn-in swap barriers are finite in late burn-in Windows, and NA in pure PreAdapt Windows.
  sw_burn <- wb_rbind_table(win_run$steps, "swaps", phase = "burn_in")
  expect_true(any(is.finite(sw_burn$barrier)))
  cargs_pa <- cargs
  cargs_pa$burnin <- 12L
  cargs_pa$samples <- 4L
  cargs_pa$pre_adapt_steps <- 6L
  pa_run <- wb_run_driver(cargs_pa, window = 4L, sink = "window")
  expect_true(all(is.na(pa_run$steps[[1L]]$tables$swaps$barrier)))
  expect_true(all(is.finite(pa_run$steps[[3L]]$tables$swaps$barrier)))
  expect_true(all(is.na(pa_run$steps[[4L]]$tables$swaps$barrier)))

  # temperatures_adapted fires during burn-in and ends at acc_res$temp_gradient.
  ta <- wb_collect_events(win_run$steps, "temperatures_adapted")
  expect_gt(length(ta), 0L)
  expect_true(all(vapply(ta, function(e) identical(e$phase, "burn_in"), logical(1))))
  expect_identical(ta[[length(ta)]]$payload$temperatures, acc_res$temp_gradient)
  expect_length(ta[[length(ta)]]$payload$barriers, 2L)

  # No non_finite_value events on a healthy run.
  expect_length(wb_collect_events(win_run$steps, "non_finite_value"), 0L)

  # Every event payload serializes cleanly to JSON with NA_real_ -> null (no "NaN").
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    for (ev in wb_collect_events(win_run$steps)) {
      js <- jsonlite::toJSON(ev$payload, auto_unbox = TRUE, na = "null")
      expect_false(grepl('"NaN"', js, fixed = TRUE))
    }
  }

  # label_schedule_frozen fires once on sampling sweep 0 (iteration = burnin + 1).
  lsf <- wb_collect_events(win_run$steps, "label_schedule_frozen")
  expect_length(lsf, 1L)
  expect_identical(lsf[[1L]]$iteration, as.double(cargs$burnin + 1L))
  expect_true(all(c("use_mh", "gibbs_interval", "velocity_gibbs", "velocity_mixed") %in%
    names(lsf[[1L]]$payload)))

  # burn_in_ended appears once with frozen decision fields matching fit$label_schedule.
  bie <- wb_collect_events(win_run$steps, "burn_in_ended")
  expect_length(bie, 1L)
  expect_identical(bie[[1L]]$iteration, as.double(cargs$burnin))
  expect_identical(bie[[1L]]$payload$temperatures, acc_res$temp_gradient)
  expect_length(bie[[1L]]$payload$label_schedule, 3L)
  for (r in 1:3) {
    ev_ls <- bie[[1L]]$payload$label_schedule[[r]]
    fit_ls <- acc_res$label_schedule[[r]]
    expect_identical(ev_ls$gibbs_interval, as.integer(fit_ls[["gibbs_interval"]]))
    if (is.na(fit_ls[["velocity_gibbs"]])) {
      expect_true(is.na(ev_ls$velocity_gibbs) && !is.nan(ev_ls$velocity_gibbs))
    } else {
      expect_identical(ev_ls$velocity_gibbs, unname(fit_ls[["velocity_gibbs"]]))
    }
    if (is.na(fit_ls[["velocity_mixed"]])) {
      expect_true(is.na(ev_ls$velocity_mixed) && !is.nan(ev_ls$velocity_mixed))
    } else {
      expect_identical(ev_ls$velocity_mixed, unname(fit_ls[["velocity_mixed"]]))
    }
  }
})

test_that("known sites with site_field omits populations when no value column is active", {
  sim <- wb_sim_data(seed = 103L, num_samples = 15L, num_loci = 4L, num_alleles = 4L)
  site_labels <- setNames(rep(1:3, length.out = length(sim$sample_ids)), sim$sample_ids)
  site_coords <- cbind(c(0, 10, 20), c(0, 5, 0))

  resolved <- resolve_mcmc_args(
    sim,
    verbose = FALSE,
    burnin = 12,
    samples_per_chain = 12,
    thin = 2,
    population_labels = site_labels,
    site_field = TRUE,
    site_coordinates = site_coords,
    pt_chains = 1,
    seed = 203L
  )
  cargs <- chain_args(resolved, 1L)

  samplers <- mcmc_samplers(cargs)
  expect_true(all(c("site_field_pcn", "site_field_hyper", "site_field_anc") %in% samplers$sampler))

  acc_run <- wb_run_driver(cargs, window = 6L, sink = "accumulate")
  acc_res <- mcmc_driver_result(acc_run$driver)
  win_run <- wb_run_driver(cargs, window = 6L, sink = "window")

  for (st in win_run$steps) {
    expect_false("populations" %in% names(st$tables))
    expect_false("population_membership" %in% names(st$tables))
    expect_false("population" %in% names(st$tables$samples))
    expect_false("population_drift_mean" %in% names(st$tables$run_scalars))
    expect_true(all(c("site_field_variance", "site_field_length", "site_field_nugget") %in%
      names(st$tables$run_scalars)))
  }

  reshaped <- wb_reshape_sampling(win_run$steps, cargs)
  expect_identical(reshaped$site_field_variance, acc_res$site_field_variance)
  expect_identical(reshaped$site_field_length, acc_res$site_field_length)
  expect_identical(reshaped$site_field_nugget, acc_res$site_field_nugget)
  expect_identical(reshaped$allele_freqs, acc_res$allele_freqs)
  expect_identical(reshaped$ancestral_freqs, acc_res$ancestral_freqs)

  wb_expect_acceptance_parity(win_run$steps, acc_res, cargs)

  # RW site-field counters (site_field_pcn, site_field_hyper, site_field_anc)
  # are populated under site_field_sampler = "rw".
  resolved_rw <- resolve_mcmc_args(
    sim,
    verbose = FALSE,
    burnin = 12,
    samples_per_chain = 12,
    thin = 2,
    population_labels = site_labels,
    site_field = TRUE,
    site_coordinates = site_coords,
    site_field_sampler = "rw",
    pt_chains = 1,
    seed = 203L
  )
  cargs_rw <- chain_args(resolved_rw, 1L)
  acc_run_rw <- wb_run_driver(cargs_rw, window = 6L, sink = "accumulate")
  acc_res_rw <- mcmc_driver_result(acc_run_rw$driver)
  win_run_rw <- wb_run_driver(cargs_rw, window = 6L, sink = "window")
  wb_expect_acceptance_parity(win_run_rw$steps, acc_res_rw, cargs_rw)
  acc_tbl <- wb_rbind_table(win_run_rw$steps, "acceptance")
  for (sf_name in c("site_field_pcn", "site_field_hyper", "site_field_anc")) {
    rows <- acc_tbl$sampler == sf_name
    expect_true(any(rows))
    expect_gt(sum(acc_tbl$proposed[rows]), 0)
  }
})

test_that("allow_relatedness = FALSE omits samples.relatedness, burnin = 0 emits burn_in_ended at Window 0, and pt_chains = 2 skips unchanged temperatures_adapted", {
  sim <- wb_sim_data(seed = 104L, num_samples = 8L, num_loci = 3L, num_alleles = 4L)
  resolved <- resolve_mcmc_args(
    sim,
    verbose = FALSE,
    burnin = 0,
    samples_per_chain = 10,
    thin = 2,
    allow_relatedness = FALSE,
    pt_chains = 1,
    seed = 204L
  )
  cargs <- chain_args(resolved, 1L)

  acc_run <- wb_run_driver(cargs, window = 6L, sink = "accumulate")
  acc_res <- mcmc_driver_result(acc_run$driver)
  win_run <- wb_run_driver(cargs, window = 6L, sink = "window")

  expect_length(win_run$steps, 2L)
  expect_true(win_run$steps[[1L]]$burn_in_ended)
  expect_false(win_run$steps[[2L]]$burn_in_ended)
  for (st in win_run$steps) {
    expect_false("relatedness" %in% names(st$tables$samples))
    expect_false("populations" %in% names(st$tables))
  }

  bie <- wb_collect_events(win_run$steps, "burn_in_ended")
  expect_length(bie, 1L)
  expect_identical(bie[[1L]]$window, 0L)
  expect_identical(bie[[1L]]$iteration, 0)
  expect_identical(bie[[1L]]$payload$temperatures, acc_res$temp_gradient)

  reshaped <- wb_reshape_sampling(win_run$steps, cargs)
  expect_identical(reshaped$coi, acc_res$coi)
  expect_identical(reshaped$eps_pos, acc_res$eps_pos)
  expect_identical(reshaped$eps_neg, acc_res$eps_neg)
  expect_identical(reshaped$allele_freqs, acc_res$allele_freqs)
  wb_expect_acceptance_parity(win_run$steps, acc_res, cargs)

  # max_runtime = 0 produces an empty-sweeps Window with no acceptance/swaps rows.
  cargs_mr <- cargs
  cargs_mr$burnin <- 10L
  cargs_mr$max_runtime <- 0
  mr_run <- wb_run_driver(cargs_mr, window = 5L, sink = "window")
  expect_length(mr_run$steps, 1L)
  expect_identical(mr_run$steps[[1L]]$status, "max_runtime")
  expect_identical(mr_run$steps[[1L]]$sweeps, 0L)
  expect_length(mr_run$steps[[1L]]$tables, 0L)

  # pt_chains = 2 keeps ladder endpoints fixed, so temperatures_adapted is never emitted.
  resolved_pt2 <- resolve_mcmc_args(
    sim,
    verbose = FALSE,
    burnin = 16,
    samples_per_chain = 6,
    thin = 2,
    pt_chains = 2,
    adapt_temp = TRUE,
    pre_adapt_steps = 2,
    temp_adapt_steps = 4,
    seed = 204L
  )
  pt2_run <- wb_run_driver(chain_args(resolved_pt2, 1L), window = 8L, sink = "window")
  expect_length(wb_collect_events(pt2_run$steps, "temperatures_adapted"), 0L)
})

test_that("count observation and co-transmission models match accumulating sink identically", {
  # Count observation
  set.seed(105L)
  sim_cnt <- simulate_data(
    coi_rate = 2.0,
    num_samples = 10L,
    locus_freq_alphas = replicate(4, rep(1, 4), simplify = FALSE),
    epsilon_pos = 0.01,
    epsilon_neg = 0.05,
    within_host_evenness = 1.0,
    read_depth = c(500, 1500),
    detection_floor = 0.01
  )
  resolved_cnt <- resolve_mcmc_args(
    sim_cnt,
    verbose = FALSE,
    burnin = 10,
    samples_per_chain = 10,
    thin = 2,
    count_observation = TRUE,
    pt_chains = 1,
    seed = 205L
  )
  cargs_cnt <- chain_args(resolved_cnt, 1L)
  expect_true("within_host_evenness" %in% mcmc_samplers(cargs_cnt)$sampler)

  acc_cnt <- mcmc_driver_result(wb_run_driver(cargs_cnt, window = 6L, sink = "accumulate")$driver)
  win_cnt <- wb_run_driver(cargs_cnt, window = 6L, sink = "window")
  reshaped_cnt <- wb_reshape_sampling(win_cnt$steps, cargs_cnt)
  expect_identical(reshaped_cnt$within_host_evenness, acc_cnt$within_host_evenness)
  expect_identical(reshaped_cnt$evenness_log_mean, acc_cnt$evenness_log_mean)
  expect_identical(reshaped_cnt$evenness_log_sd, acc_cnt$evenness_log_sd)
  expect_identical(reshaped_cnt$coi, acc_cnt$coi)
  expect_identical(reshaped_cnt$allele_freqs, acc_cnt$allele_freqs)
  wb_expect_acceptance_parity(win_cnt$steps, acc_cnt, cargs_cnt)
  acc_tbl_cnt <- wb_rbind_table(win_cnt$steps, "acceptance")
  ev_rows <- acc_tbl_cnt$sampler == "within_host_evenness"
  expect_true(any(ev_rows))
  expect_true(all(is.na(acc_tbl_cnt$proposed[ev_rows])))

  # Co-transmission (K = 1 exercises populations with co_transmission_fraction only;
  # K = 2 with population_coi exercises all 4 populations value columns together)
  sim_ct <- wb_sim_data(seed = 106L, num_samples = 10L, num_loci = 4L)
  resolved_ct <- resolve_mcmc_args(
    sim_ct,
    verbose = FALSE,
    burnin = 10,
    samples_per_chain = 10,
    thin = 2,
    co_transmission = TRUE,
    pt_chains = 1,
    seed = 206L
  )
  cargs_ct <- chain_args(resolved_ct, 1L)
  expect_true(all(c("omega", "psi") %in% mcmc_samplers(cargs_ct)$sampler))
  expect_identical(mcmc_samplers(cargs_ct), mcmc_samplers(recorded_sampler_args(resolved_ct$args)))

  acc_ct <- mcmc_driver_result(wb_run_driver(cargs_ct, window = 6L, sink = "accumulate")$driver)
  win_ct <- wb_run_driver(cargs_ct, window = 6L, sink = "window")
  reshaped_ct <- wb_reshape_sampling(win_ct$steps, cargs_ct)
  expect_identical(reshaped_ct$co_transmitting, acc_ct$co_transmitting)
  expect_identical(reshaped_ct$co_transmission_fraction, acc_ct$co_transmission_fraction)
  expect_identical(reshaped_ct$co_transmission_duplication, acc_ct$co_transmission_duplication)
  expect_identical(reshaped_ct$relatedness, acc_ct$relatedness)
  expect_identical(reshaped_ct$coi, acc_ct$coi)
  wb_expect_acceptance_parity(win_ct$steps, acc_ct, cargs_ct)

  resolved_ct2 <- resolve_mcmc_args(
    sim_ct,
    verbose = FALSE,
    burnin = 8,
    samples_per_chain = 8,
    thin = 2,
    num_populations = 2,
    population_coi = TRUE,
    co_transmission = TRUE,
    pt_chains = 1,
    seed = 210L
  )
  cargs_ct2 <- chain_args(resolved_ct2, 1L)
  acc_ct2 <- mcmc_driver_result(wb_run_driver(cargs_ct2, window = 4L, sink = "accumulate")$driver)
  win_ct2 <- wb_run_driver(cargs_ct2, window = 4L, sink = "window")
  for (st in win_ct2$steps) {
    expect_identical(
      names(st$tables$populations),
      c("iteration", "population", "weight", "drift", "lam_coi", "co_transmission_fraction")
    )
  }
  reshaped_ct2 <- wb_reshape_sampling(win_ct2$steps, cargs_ct2)
  expect_identical(reshaped_ct2$co_transmitting, acc_ct2$co_transmitting)
  expect_identical(reshaped_ct2$co_transmission_fraction, acc_ct2$co_transmission_fraction)
  expect_identical(reshaped_ct2$co_transmission_duplication, acc_ct2$co_transmission_duplication)
  expect_identical(reshaped_ct2$lam_coi, acc_ct2$lam_coi)
  expect_identical(reshaped_ct2$population_weights, acc_ct2$population_weights)
  expect_identical(reshaped_ct2$population_drift, acc_ct2$population_drift)
  wb_expect_acceptance_parity(win_ct2$steps, acc_ct2, cargs_ct2)
})

test_that("clone families (urn and parent law with descent shares, outcrosses, free origins, sides) and record_latent_genotypes match accumulating sink identically", {
  # Case A: clone families with group_parents = 0 (urn / group_drift), clone formation, and record_latent_genotypes = TRUE
  sim_urn <- wb_sim_data(
    seed = 4L, num_samples = 20L, num_loci = 5L, num_alleles = 4L,
    clone_sharing_fraction = 0.6, clone_concentration = 2,
    clone_families = TRUE, group_drift = 0.4
  )
  resolved_urn <- resolve_mcmc_args(
    sim_urn,
    verbose = FALSE,
    burnin = 16,
    samples_per_chain = 12,
    thin = 2,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 0L,
    clone_formation_fraction = 0.5,
    record_latent_genotypes = TRUE,
    pt_chains = 1,
    seed = 207L
  )
  cargs_urn <- chain_args(resolved_urn, 1L)

  acc_urn <- mcmc_driver_result(wb_run_driver(cargs_urn, window = 6L, sink = "accumulate")$driver)
  win_urn <- wb_run_driver(cargs_urn, window = 6L, sink = "window")

  # Burn-in Windows omit clone_founders and latent_genotypes.
  burn_urn <- Filter(function(s) identical(s$phase, "burn_in"), win_urn$steps)
  for (st in burn_urn) {
    expect_false("clone_founders" %in% names(st$tables))
    expect_false("latent_genotypes" %in% names(st$tables))
  }
  # During clone formation (Window 0: iterations 1..6 <= 8), clones.family_id is NA and families is absent.
  w0 <- win_urn$steps[[1L]]
  expect_false("families" %in% names(w0$tables))
  if ("clones" %in% names(w0$tables)) {
    expect_true(all(is.na(w0$tables$clones$family_id)))
  }

  # clone_formation_ended event fires once at sweep clone_formation_steps + 1 (= 9).
  cfe <- wb_collect_events(win_urn$steps, "clone_formation_ended")
  expect_length(cfe, 1L)
  expect_identical(cfe[[1L]]$iteration, 9)
  expect_true(all(c("num_clones", "filled_slots") %in% names(cfe[[1L]]$payload)))

  # Sampling buffers match accumulating sink identically.
  reshaped_urn <- wb_reshape_sampling(win_urn$steps, cargs_urn)
  expect_identical(reshaped_urn$carried_clones, acc_urn$carried_clones)
  expect_identical(reshaped_urn$clone_founders, acc_urn$clone_founders)
  expect_identical(reshaped_urn$clone_family, acc_urn$clone_family)
  expect_identical(reshaped_urn$clone_fill_rate, acc_urn$clone_fill_rate)
  expect_identical(reshaped_urn$clone_concentration, acc_urn$clone_concentration)
  expect_identical(reshaped_urn$founder_mismatch_rate, acc_urn$founder_mismatch_rate)
  expect_identical(reshaped_urn$family_joining_rate, acc_urn$family_joining_rate)
  expect_identical(reshaped_urn$group_drift, acc_urn$group_drift)

  # Latent genotypes bitstrings decode to the same unordered sets as accumulating sink.
  acc_lg_sorted <- lapply(acc_urn$latent_genotypes, function(by_loc) {
    lapply(by_loc, function(by_step) lapply(by_step, sort))
  })
  expect_identical(reshaped_urn$latent_genotypes, acc_lg_sorted)
  wb_expect_acceptance_parity(win_urn$steps, acc_urn, cargs_urn)

  # Case B: parent law (group_parents = 2) with descent_share, outcross, free_origin, parent_sides, known sites, site_field, kin_table_moves
  sim_pl <- wb_sim_data(
    seed = 108L, num_samples = 24L, num_loci = 4L, num_alleles = 4L,
    clone_sharing_fraction = 0.6, clone_concentration = 2
  )
  pl_labels <- setNames(rep(1:3, length.out = length(sim_pl$sample_ids)), sim_pl$sample_ids)
  pl_coords <- cbind(c(0, 10, 20), c(0, 5, 0))
  resolved_pl <- resolve_mcmc_args(
    sim_pl,
    verbose = FALSE,
    burnin = 16,
    samples_per_chain = 12,
    thin = 2,
    population_labels = pl_labels,
    site_field = TRUE,
    site_coordinates = pl_coords,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 2L,
    descent_share = TRUE,
    descent_share_beta = 1,
    outcross = TRUE,
    outcross_concentration = 0.3,
    free_origin = TRUE,
    parent_sides = TRUE,
    kin_table_moves = TRUE,
    clone_formation_fraction = 0.25,
    pt_chains = 1,
    seed = 208L
  )
  cargs_pl <- chain_args(resolved_pl, 1L)

  samplers_pl <- mcmc_samplers(cargs_pl)
  expect_true(all(c(
    "founder_mismatch", "founder_phase", "clone_group", "clone_group_capped",
    "kin_carrier", "kin_member", "kin_pair", "kin_sib",
    "group_drift", "clone_split", "clone_merge", "group_status",
    "site_field_pcn", "site_field_hyper", "site_field_anc",
    "outcross_absorb", "outcross_release"
  ) %in% samplers_pl$sampler))

  acc_pl <- mcmc_driver_result(wb_run_driver(cargs_pl, window = 6L, sink = "accumulate")$driver)
  win_pl <- wb_run_driver(cargs_pl, window = 6L, sink = "window")

  # group_drift is omitted from run_scalars when group_parents > 0.
  for (st in win_pl$steps) {
    expect_false("group_drift" %in% names(st$tables$run_scalars))
  }

  # clone_founders$founders is a list of 1-based integer vectors of length num_loci.
  cf_pl <- wb_rbind_table(win_pl$steps, "clone_founders", phase = "sampling")
  expect_false(is.null(cf_pl))
  expect_true(is.list(cf_pl$founders))
  expect_true(all(vapply(cf_pl$founders, function(v) is.integer(v) && length(v) == 4L && all(v >= 1L), logical(1))))

  reshaped_pl <- wb_reshape_sampling(win_pl$steps, cargs_pl)
  expect_identical(reshaped_pl$carried_clones, acc_pl$carried_clones)
  expect_identical(reshaped_pl$clone_founders, acc_pl$clone_founders)
  expect_identical(reshaped_pl$clone_family, acc_pl$clone_family)
  expect_identical(reshaped_pl$clone_parent_likeness, acc_pl$clone_parent_likeness)
  expect_identical(reshaped_pl$clone_side, acc_pl$clone_side)
  expect_identical(reshaped_pl$member_side_rate, acc_pl$member_side_rate)
  expect_identical(reshaped_pl$partial_side_rate, acc_pl$partial_side_rate)
  expect_identical(reshaped_pl$clone_origin, acc_pl$clone_origin)
  expect_identical(reshaped_pl$clone_outsider_origin, acc_pl$clone_outsider_origin)
  expect_identical(reshaped_pl$outsider_local_rate, acc_pl$outsider_local_rate)
  expect_identical(reshaped_pl$clone_descent_share, acc_pl$clone_descent_share)
  expect_identical(reshaped_pl$clone_partial, acc_pl$clone_partial)
  expect_identical(reshaped_pl$partial_member_rate, acc_pl$partial_member_rate)
  expect_identical(reshaped_pl$clone_outcross, acc_pl$clone_outcross)
  expect_identical(reshaped_pl$clone_fill_rate, acc_pl$clone_fill_rate)
  expect_identical(reshaped_pl$clone_concentration, acc_pl$clone_concentration)
  expect_identical(reshaped_pl$founder_mismatch_rate, acc_pl$founder_mismatch_rate)
  expect_identical(reshaped_pl$family_joining_rate, acc_pl$family_joining_rate)
  expect_identical(reshaped_pl$site_field_variance, acc_pl$site_field_variance)
  expect_identical(reshaped_pl$site_field_length, acc_pl$site_field_length)
  expect_identical(reshaped_pl$site_field_nugget, acc_pl$site_field_nugget)
  expect_identical(reshaped_pl$allele_freqs, acc_pl$allele_freqs)
  expect_identical(reshaped_pl$ancestral_freqs, acc_pl$ancestral_freqs)
  wb_expect_acceptance_parity(win_pl$steps, acc_pl, cargs_pl)

  # Case C: clone_sharing = TRUE, clone_families = FALSE, unlabelled K = 2
  resolved_cs <- resolve_mcmc_args(
    sim_urn,
    verbose = FALSE,
    burnin = 10,
    samples_per_chain = 10,
    thin = 2,
    num_populations = 2,
    clone_sharing = TRUE,
    clone_families = FALSE,
    pt_chains = 1,
    seed = 209L
  )
  cargs_cs <- chain_args(resolved_cs, 1L)
  acc_cs <- mcmc_driver_result(wb_run_driver(cargs_cs, window = 5L, sink = "accumulate")$driver)
  win_cs <- wb_run_driver(cargs_cs, window = 5L, sink = "window")
  for (st in win_cs$steps) {
    expect_false("families" %in% names(st$tables))
    if ("clones" %in% names(st$tables)) {
      expect_false("family_id" %in% names(st$tables$clones))
    }
  }
  reshaped_cs <- wb_reshape_sampling(win_cs$steps, cargs_cs)
  expect_identical(reshaped_cs$carried_clones, acc_cs$carried_clones)
  expect_identical(reshaped_cs$clone_founders, acc_cs$clone_founders)
  wb_expect_acceptance_parity(win_cs$steps, acc_cs, cargs_cs)
})
