# Store schema, export, draw view, and persisted ECR relabelling for
# population-level, site-field, count-observation, and co-transmission fields.

# Active value columns for the `populations` table. The table itself is
# present in the store schema only when at least one of these is active.
populations_value_columns <- function(model) {
  k_pop <- as.integer(model$num_populations)
  cols <- list()
  if (k_pop > 1L && !isTRUE(model$fixed_labels)) {
    cols$weight <- PARQUET_FLOAT
  }
  if (k_pop > 1L && !isTRUE(model$site_field)) {
    cols$drift <- PARQUET_FLOAT
  }
  if (isTRUE(model$population_coi)) {
    cols$lam_coi <- PARQUET_FLOAT
    cols$mean_coi <- PARQUET_DOUBLE
  }
  if (identical(model$within_host, "co_transmission")) {
    cols$co_transmission_fraction <- PARQUET_FLOAT
  }
  cols
}

schema_populations <- function(model, sampler_args) {
  k_pop <- as.integer(model$num_populations)
  tables <- list()

  if (isTRUE(model$fixed_labels) || isTRUE(model$site_field)) {
    tables[["structure/sites"]] <- list(
      kind = "structure",
      phases = character(0),
      columns = list(
        site_idx = PARQUET_INT32,
        site = PARQUET_STRING,
        x = PARQUET_DOUBLE,
        y = PARQUET_DOUBLE
      )
    )
  }

  pop_val_cols <- populations_value_columns(model)
  if (length(pop_val_cols)) {
    tables[["populations"]] <- list(
      kind = "trace",
      phases = c("burn_in", "sampling"),
      columns = c(
        store_trace_key_columns(),
        list(population = PARQUET_INT32),
        pop_val_cols
      )
    )
  }

  if (k_pop > 1L && !isTRUE(model$fixed_labels)) {
    tables[["population_membership"]] <- list(
      kind = "trace",
      phases = c("burn_in", "sampling"),
      columns = c(
        store_trace_key_columns(),
        list(
          sample_idx = PARQUET_INT32,
          population = PARQUET_INT32,
          prob = PARQUET_FLOAT
        )
      )
    )
  }

  if (isTRUE(model$sampled_ancestor)) {
    tables[["ancestral_frequencies"]] <- list(
      kind = "trace",
      phases = "sampling",
      columns = c(
        store_trace_key_columns(),
        list(
          locus_idx = PARQUET_INT32,
          allele_idx = PARQUET_INT32,
          frequency = PARQUET_FLOAT
        )
      )
    )
  }

  batch_val_cols <- batches_value_columns(model)
  if (length(batch_val_cols)) {
    tables[["batches"]] <- list(
      kind = "trace",
      phases = c("burn_in", "sampling"),
      columns = c(
        store_trace_key_columns(),
        list(batch_idx = PARQUET_INT32),
        batch_val_cols
      )
    )
  }

  tables
}

batches_value_columns <- function(model) {
  cols <- list()
  if (isTRUE(model$biomass_dropout) && isTRUE(model$has_parasite_density)) {
    cols$biomass_calibration <- PARQUET_FLOAT
  }
  if (isTRUE(model$eps_pos_density)) {
    cols$eps_pos_hier_mu <- PARQUET_FLOAT
  }
  cols
}

run_scalars_population_columns <- function(model, sampler_args) {
  cols <- list()
  if (isTRUE(model$learned_drift_prior)) {
    cols$population_drift_mean <- PARQUET_FLOAT
    cols$population_drift_concentration <- PARQUET_FLOAT
  }
  if (isTRUE(model$site_field)) {
    cols$site_field_variance <- PARQUET_DOUBLE
    cols$site_field_length <- PARQUET_DOUBLE
    cols$site_field_nugget <- PARQUET_DOUBLE
  }
  if (identical(model$observation, "counts")) {
    cols$evenness_log_mean <- PARQUET_FLOAT
    cols$evenness_log_sd <- PARQUET_FLOAT
  }
  if (isTRUE(model$eps_pos_density)) {
    cols$eps_pos_density_slope <- PARQUET_FLOAT
    cols$eps_pos_hier_sigma <- PARQUET_FLOAT
  }
  if (identical(model$within_host, "co_transmission")) {
    cols$co_transmission_duplication <- PARQUET_FLOAT
  }
  cols
}

samples_population_columns <- function(model, sampler_args) {
  k_pop <- as.integer(model$num_populations)
  cols <- list()
  if (k_pop > 1L && !isTRUE(model$fixed_labels)) {
    cols$population <- PARQUET_INT32
  }
  if (identical(model$observation, "counts")) {
    cols$within_host_evenness <- PARQUET_FLOAT
  }
  if (isTRUE(model$biomass_dropout)) {
    cols$template_biomass <- PARQUET_FLOAT
  }
  if (identical(model$within_host, "co_transmission")) {
    cols$co_transmitting <- PARQUET_INT32
  }
  cols
}

export_structure_populations <- function(run_dir, fit, model, sampler_args, schema) {
  if (!"structure/sites" %in% names(schema)) {
    return(invisible(NULL))
  }
  sites <- as.character(sampler_args$sites)
  k_pop <- length(sites)
  x <- if (!is.null(sampler_args$site_x)) {
    as.numeric(sampler_args$site_x)
  } else {
    rep(NA_real_, k_pop)
  }
  y <- if (!is.null(sampler_args$site_y)) {
    as.numeric(sampler_args$site_y)
  } else {
    rep(NA_real_, k_pop)
  }
  sites_df <- data.frame(
    site_idx = seq_len(k_pop),
    site = sites,
    x = x,
    y = y,
    stringsAsFactors = FALSE
  )
  write_parquet_atomic(
    file.path(run_dir, "structure", "sites.parquet"),
    sites_df,
    schema[["structure/sites"]]
  )
  invisible(sites_df)
}

export_populations <- function(fit, chain, step_indices, iterations, window,
                               tables, model, sampler_args) {
  n_w <- length(step_indices)
  n_samples <- length(fit$args$data$sample_ids)
  n_loci <- length(fit$args$data$loci)
  k_pop <- as.integer(model$num_populations)
  pop_schema <- schema_populations(model, sampler_args)

  # run_scalars additions
  if (n_w > 0L) {
    if (isTRUE(model$learned_drift_prior)) {
      tables$run_scalars$population_drift_mean <-
        as.numeric(chain$population_drift_mean[step_indices])
      tables$run_scalars$population_drift_concentration <-
        as.numeric(chain$population_drift_concentration[step_indices])
    }
    if (isTRUE(model$site_field)) {
      tables$run_scalars$site_field_variance <-
        as.numeric(chain$site_field_variance[step_indices])
      tables$run_scalars$site_field_length <-
        as.numeric(chain$site_field_length[step_indices])
      tables$run_scalars$site_field_nugget <-
        as.numeric(chain$site_field_nugget[step_indices])
    }
    if (identical(model$observation, "counts")) {
      tables$run_scalars$evenness_log_mean <-
        as.numeric(chain$evenness_log_mean[step_indices])
      tables$run_scalars$evenness_log_sd <-
        as.numeric(chain$evenness_log_sd[step_indices])
    }
    if (isTRUE(model$eps_pos_density)) {
      tables$run_scalars$eps_pos_density_slope <-
        as.numeric(chain$eps_pos_density_slope[step_indices])
      tables$run_scalars$eps_pos_hier_sigma <-
        as.numeric(chain$eps_pos_hier_sigma[step_indices])
    }
    if (identical(model$within_host, "co_transmission")) {
      tables$run_scalars$co_transmission_duplication <-
        as.numeric(chain$co_transmission_duplication[step_indices])
    }

    # samples additions (step-major: iteration outer, sample_idx inner)
    if (k_pop > 1L && !isTRUE(model$fixed_labels)) {
      z_mat <- vapply(seq_len(n_samples), function(s) {
        as.integer(chain$population_labels[[s]][step_indices])
      }, integer(n_w))
      if (n_w == 1L) z_mat <- matrix(z_mat, nrow = 1L)
      tables$samples$population <- as.integer(as.vector(t(z_mat)))
    }
    if (identical(model$observation, "counts")) {
      k_mat <- vapply(seq_len(n_samples), function(s) {
        as.numeric(chain$within_host_evenness[[s]][step_indices])
      }, numeric(n_w))
      if (n_w == 1L) k_mat <- matrix(k_mat, nrow = 1L)
      tables$samples$within_host_evenness <- as.numeric(as.vector(t(k_mat)))
    }
    if (isTRUE(model$biomass_dropout)) {
      bm_mat <- vapply(seq_len(n_samples), function(s) {
        as.numeric(chain$template_biomass[[s]][step_indices])
      }, numeric(n_w))
      if (n_w == 1L) bm_mat <- matrix(bm_mat, nrow = 1L)
      tables$samples$template_biomass <- as.numeric(as.vector(t(bm_mat)))
    }
    if (identical(model$within_host, "co_transmission")) {
      b_mat <- vapply(seq_len(n_samples), function(s) {
        as.integer(chain$co_transmitting[[s]][step_indices])
      }, integer(n_w))
      if (n_w == 1L) b_mat <- matrix(b_mat, nrow = 1L)
      tables$samples$co_transmitting <- as.integer(as.vector(t(b_mat)))
    }
  }

  # batches table (ADR-0030)
  if ("batches" %in% names(pop_schema)) {
    n_batches <- max(1L, as.integer(if (is.null(model$num_batches)) 1L else model$num_batches))
    if (n_w > 0L) {
      batch_df <- data.frame(
        iteration = rep(iterations, each = n_batches),
        phase = rep("sampling", n_w * n_batches),
        window = rep(as.numeric(window), n_w * n_batches),
        batch_idx = rep(seq_len(n_batches), times = n_w),
        stringsAsFactors = FALSE
      )
      if (isTRUE(model$biomass_dropout) && isTRUE(model$has_parasite_density)) {
        cal_mat <- vapply(seq_len(n_batches), function(b) {
          as.numeric(chain$biomass_calibration[[b]][step_indices])
        }, numeric(n_w))
        if (n_w == 1L) cal_mat <- matrix(cal_mat, nrow = 1L)
        batch_df$biomass_calibration <- as.numeric(as.vector(t(cal_mat)))
      }
      if (isTRUE(model$eps_pos_density)) {
        mu_mat <- vapply(seq_len(n_batches), function(b) {
          as.numeric(chain$eps_pos_hier_mu[[b]][step_indices])
        }, numeric(n_w))
        if (n_w == 1L) mu_mat <- matrix(mu_mat, nrow = 1L)
        batch_df$eps_pos_hier_mu <- as.numeric(as.vector(t(mu_mat)))
      }
      tables$batches <- batch_df
    } else {
      tables$batches <- empty_table_for_schema(pop_schema[["batches"]])
    }
  }

  # populations table
  if ("populations" %in% names(pop_schema)) {
    if (n_w > 0L) {
      pop_df <- data.frame(
        iteration = rep(iterations, each = k_pop),
        phase = rep("sampling", n_w * k_pop),
        window = rep(as.numeric(window), n_w * k_pop),
        population = rep(seq_len(k_pop), times = n_w),
        stringsAsFactors = FALSE
      )
      pop_cols <- names(pop_schema$populations$columns)
      if ("weight" %in% pop_cols) {
        pop_df$weight <- as.numeric(unlist(
          chain$population_weights[step_indices],
          use.names = FALSE
        ))
      }
      if ("drift" %in% pop_cols) {
        d_mat <- vapply(seq_len(k_pop), function(k) {
          as.numeric(chain$population_drift[[k]][step_indices])
        }, numeric(n_w))
        if (n_w == 1L) d_mat <- matrix(d_mat, nrow = 1L)
        pop_df$drift <- as.numeric(as.vector(t(d_mat)))
      }
      if ("lam_coi" %in% pop_cols) {
        l_mat <- vapply(seq_len(k_pop), function(k) {
          as.numeric(chain$lam_coi[[k]][step_indices])
        }, numeric(n_w))
        if (n_w == 1L) l_mat <- matrix(l_mat, nrow = 1L)
        pop_df$lam_coi <- as.numeric(as.vector(t(l_mat)))
      }
      if ("mean_coi" %in% pop_cols) {
        m_mat <- vapply(seq_len(k_pop), function(k) {
          as.numeric(chain$mean_coi[[k]][step_indices])
        }, numeric(n_w))
        if (n_w == 1L) m_mat <- matrix(m_mat, nrow = 1L)
        pop_df$mean_coi <- as.numeric(as.vector(t(m_mat)))
      }
      if ("co_transmission_fraction" %in% pop_cols) {
        omega <- chain$co_transmission_fraction
        o_mat <- vapply(seq_len(k_pop), function(k) {
          vals <- if (is.list(omega)) omega[[k]] else omega
          as.numeric(vals[step_indices])
        }, numeric(n_w))
        if (n_w == 1L) o_mat <- matrix(o_mat, nrow = 1L)
        pop_df$co_transmission_fraction <- as.numeric(as.vector(t(o_mat)))
      }
      tables$populations <- pop_df
    } else {
      tables$populations <- empty_table_for_schema(pop_schema$populations)
    }
  }

  # population_membership table (unlabelled K > 1)
  if ("population_membership" %in% names(pop_schema)) {
    if (n_w > 0L) {
      raw_probs <- unlist(lapply(seq_len(n_samples), function(s) {
        unlist(chain$population_membership[[s]][step_indices], use.names = FALSE)
      }), use.names = FALSE)
      arr <- array(as.numeric(raw_probs), dim = c(k_pop, n_w, n_samples))
      tables$population_membership <- data.frame(
        iteration = rep(iterations, each = n_samples * k_pop),
        phase = rep("sampling", n_w * n_samples * k_pop),
        window = rep(as.numeric(window), n_w * n_samples * k_pop),
        sample_idx = rep(rep(seq_len(n_samples), each = k_pop), times = n_w),
        population = rep(seq_len(k_pop), times = n_w * n_samples),
        prob = as.numeric(aperm(arr, c(1L, 3L, 2L))),
        stringsAsFactors = FALSE
      )
    } else {
      tables$population_membership <-
        empty_table_for_schema(pop_schema$population_membership)
    }
  }

  # ancestral_frequencies table (sampling only)
  if ("ancestral_frequencies" %in% names(pop_schema)) {
    if (n_w > 0L) {
      n_alleles <- vapply(seq_len(n_loci), function(l) {
        length(fit$args$data$data[[l]][[1]])
      }, integer(1))
      anc_parts <- lapply(seq_len(n_loci), function(l) {
        a_l <- n_alleles[[l]]
        vals <- as.numeric(unlist(
          chain$ancestral_freqs[[l]][step_indices],
          use.names = FALSE
        ))
        data.frame(
          iteration = rep(iterations, each = a_l),
          phase = rep("sampling", n_w * a_l),
          window = rep(as.numeric(window), n_w * a_l),
          locus_idx = rep(as.integer(l), n_w * a_l),
          allele_idx = rep(seq_len(a_l), times = n_w),
          frequency = vals,
          stringsAsFactors = FALSE
        )
      })
      anc_df <- do.call(rbind, anc_parts)
      ord <- order(anc_df$iteration, anc_df$locus_idx, anc_df$allele_idx)
      anc_df <- anc_df[ord, , drop = FALSE]
      rownames(anc_df) <- NULL
      tables$ancestral_frequencies <- anc_df
    } else {
      tables$ancestral_frequencies <-
        empty_table_for_schema(pop_schema$ancestral_frequencies)
    }
  }

  tables
}

# Round a numeric vector to IEEE-754 single precision, matching C++ float
# storage widened to R double (used when deriving fixed-site weights to match
# Chain::pi).
round_to_float32 <- function(x) {
  if (!length(x)) {
    return(numeric(0))
  }
  readBin(
    writeBin(as.numeric(x), raw(), size = 4L),
    what = "numeric",
    n = length(x),
    size = 4L
  )
}

run_sampling_draws <- function(run_dir) {
  markers <- closed_windows(run_dir)
  samp_m <- Filter(function(m) identical(m$phase, "sampling"), markers)
  if (!length(samp_m)) {
    return(0L)
  }
  sum(vapply(samp_m, function(m) as.integer(m$recorded_rows), integer(1)))
}

view_populations <- function(store, fields, chain_views, model, sampler_args,
                             selected_chains = NULL) {
  if (is.null(selected_chains)) {
    selected_chains <- store_selected_chains(store)
  }
  k_pop <- as.integer(model$num_populations)
  fixed <- isTRUE(model$fixed_labels)

  # Fields from run_scalars
  rs_candidates <- c(
    if (isTRUE(model$learned_drift_prior)) {
      c("population_drift_mean", "population_drift_concentration")
    },
    if (isTRUE(model$site_field)) {
      c("site_field_variance", "site_field_length", "site_field_nugget")
    },
    if (identical(model$observation, "counts")) {
      c("evenness_log_mean", "evenness_log_sd")
    },
    if (isTRUE(model$eps_pos_density)) {
      c("eps_pos_density_slope", "eps_pos_hier_sigma")
    },
    if (identical(model$within_host, "co_transmission")) {
      "co_transmission_duplication"
    }
  )
  need_rs <- intersect(fields, rs_candidates)

  # Fields from samples table
  need_samp_pop <- k_pop > 1L && !fixed && ("population_labels" %in% fields)
  need_evenness <- identical(model$observation, "counts") &&
    ("within_host_evenness" %in% fields)
  need_biomass <- isTRUE(model$biomass_dropout) &&
    ("template_biomass" %in% fields)
  need_co_tx <- identical(model$within_host, "co_transmission") &&
    ("co_transmitting" %in% fields)
  samp_disk_cols <- c(
    if (need_samp_pop) "population",
    if (need_evenness) "within_host_evenness",
    if (need_biomass) "template_biomass",
    if (need_co_tx) "co_transmitting"
  )

  # Fields from batches table (ADR-0030)
  batch_field_map <- list()
  if (isTRUE(model$biomass_dropout) && isTRUE(model$has_parasite_density) &&
      ("biomass_calibration" %in% fields)) {
    batch_field_map$biomass_calibration <- "biomass_calibration"
  }
  if (isTRUE(model$eps_pos_density) && ("eps_pos_hier_mu" %in% fields)) {
    batch_field_map$eps_pos_hier_mu <- "eps_pos_hier_mu"
  }

  # Fixed-site fields synthesized from structure/samples.parquet (K > 1)
  need_fixed_labels <- k_pop > 1L && fixed && ("population_labels" %in% fields)
  need_fixed_memb <- k_pop > 1L && fixed && ("population_membership" %in% fields)
  need_fixed_weights <- k_pop > 1L && fixed && ("population_weights" %in% fields)
  need_fixed_any <- need_fixed_labels || need_fixed_memb || need_fixed_weights

  # Fields from populations table
  pop_field_map <- list()
  if (k_pop > 1L && !fixed && ("population_weights" %in% fields)) {
    pop_field_map$population_weights <- "weight"
  }
  if (k_pop > 1L && !isTRUE(model$site_field) && ("population_drift" %in% fields)) {
    pop_field_map$population_drift <- "drift"
  }
  if (isTRUE(model$population_coi)) {
    if ("lam_coi" %in% fields) pop_field_map$lam_coi <- "lam_coi"
    if ("mean_coi" %in% fields) pop_field_map$mean_coi <- "mean_coi"
  }
  if (identical(model$within_host, "co_transmission") &&
      ("co_transmission_fraction" %in% fields)) {
    pop_field_map$co_transmission_fraction <- "co_transmission_fraction"
  }

  # population_membership table (unlabelled K > 1)
  need_memb_table <- k_pop > 1L && !fixed && ("population_membership" %in% fields)

  # ancestral_frequencies table
  need_anc <- isTRUE(model$sampled_ancestor) && ("ancestral_freqs" %in% fields)

  handled <- unique(c(
    need_rs,
    if (need_samp_pop || need_fixed_labels) "population_labels",
    if (need_evenness) "within_host_evenness",
    if (need_biomass) "template_biomass",
    if (need_co_tx) "co_transmitting",
    if (need_memb_table || need_fixed_memb) "population_membership",
    if (need_fixed_weights) "population_weights",
    names(pop_field_map),
    names(batch_field_map),
    if (need_anc) "ancestral_freqs"
  ))
  if (!length(handled)) {
    return(list(chains = chain_views, handled = character(0)))
  }

  # Read sample/locus dimensions once from the first selected Run's structure tables if needed
  struct_run_dir <- store$run_dirs[[selected_chains[[1L]]]]
  n_samples <- NULL
  site_idx_fixed <- NULL
  if (length(samp_disk_cols) || need_memb_table || need_fixed_any) {
    samp_struct <- read_run_table(
      struct_run_dir, "structure/samples",
      columns = c("sample_idx", if (need_fixed_any) "site_idx")
    )
    samp_struct <- samp_struct[order(samp_struct$sample_idx), , drop = FALSE]
    n_samples <- nrow(samp_struct)
    if (need_fixed_any) {
      site_idx_fixed <- as.integer(samp_struct$site_idx)
    }
  }

  n_loci <- NULL
  n_alleles <- NULL
  if (need_anc) {
    loci_struct <- read_run_table(
      struct_run_dir, "structure/loci",
      columns = c("locus_idx", "allele_idx")
    )
    loci_struct <- loci_struct[order(loci_struct$locus_idx, loci_struct$allele_idx),
                               , drop = FALSE]
    n_loci <- max(as.integer(loci_struct$locus_idx))
    n_alleles <- tabulate(as.integer(loci_struct$locus_idx), nbins = n_loci)
  }

  for (pos in seq_along(selected_chains)) {
    c_idx <- selected_chains[[pos]]
    run_dir <- store$run_dirs[[c_idx]]
    ch <- chain_views[[pos]]
    n_draws <- NULL

    # run_scalars fields
    if (length(need_rs)) {
      rs <- read_run_table(
        run_dir, "run_scalars", phase = "sampling",
        columns = c("iteration", need_rs)
      )
      if (nrow(rs) > 0L) {
        rs <- rs[order(rs$iteration), , drop = FALSE]
        n_draws <- nrow(rs)
        for (col in need_rs) {
          ch[[col]] <- as.numeric(rs[[col]])
        }
      } else {
        n_draws <- 0L
        for (col in need_rs) {
          ch[[col]] <- numeric(0)
        }
      }
    }

    # samples table fields
    if (length(samp_disk_cols)) {
      df <- read_run_table(
        run_dir, "samples", phase = "sampling",
        columns = c("iteration", "sample_idx", samp_disk_cols)
      )
      if (nrow(df) > 0L) {
        df <- df[order(df$iteration, df$sample_idx), , drop = FALSE]
        n_draws <- nrow(df) %/% n_samples
        if (need_samp_pop) {
          mat <- matrix(as.integer(df$population), nrow = n_samples, ncol = n_draws)
          ch$population_labels <- lapply(seq_len(n_samples), function(s) mat[s, ])
        }
        if (need_evenness) {
          mat <- matrix(as.numeric(df$within_host_evenness),
                        nrow = n_samples, ncol = n_draws)
          ch$within_host_evenness <- lapply(seq_len(n_samples), function(s) mat[s, ])
        }
        if (need_biomass) {
          mat <- matrix(as.numeric(df$template_biomass),
                        nrow = n_samples, ncol = n_draws)
          ch$template_biomass <- lapply(seq_len(n_samples), function(s) mat[s, ])
        }
        if (need_co_tx) {
          mat <- matrix(as.integer(df$co_transmitting),
                        nrow = n_samples, ncol = n_draws)
          ch$co_transmitting <- lapply(seq_len(n_samples), function(s) mat[s, ])
        }
      } else {
        n_draws <- 0L
        if (need_samp_pop) {
          ch$population_labels <- rep(list(integer(0)), n_samples)
        }
        if (need_evenness) {
          ch$within_host_evenness <- rep(list(numeric(0)), n_samples)
        }
        if (need_biomass) {
          ch$template_biomass <- rep(list(numeric(0)), n_samples)
        }
        if (need_co_tx) {
          ch$co_transmitting <- rep(list(integer(0)), n_samples)
        }
      }
    }

    # batches table fields (ADR-0030)
    if (length(batch_field_map)) {
      n_batches <- max(1L, as.integer(if (is.null(model$num_batches)) 1L else model$num_batches))
      bdf <- read_run_table(
        run_dir, "batches", phase = "sampling",
        columns = c("iteration", "batch_idx", unique(unname(unlist(batch_field_map))))
      )
      if (nrow(bdf) > 0L) {
        bdf <- bdf[order(bdf$iteration, bdf$batch_idx), , drop = FALSE]
        n_draws <- nrow(bdf) %/% n_batches
        for (fname in names(batch_field_map)) {
          col <- batch_field_map[[fname]]
          mat <- matrix(as.numeric(bdf[[col]]), nrow = n_batches, ncol = n_draws)
          ch[[fname]] <- lapply(seq_len(n_batches), function(b) mat[b, ])
        }
      } else {
        n_draws <- 0L
        for (fname in names(batch_field_map)) {
          ch[[fname]] <- rep(list(numeric(0)), n_batches)
        }
      }
    }

    # Fixed-site fields synthesized from structure/samples.parquet
    if (need_fixed_any) {
      if (is.null(n_draws)) {
        n_draws <- run_sampling_draws(run_dir)
      }
      if (need_fixed_labels) {
        ch$population_labels <- lapply(site_idx_fixed, function(k) rep(k, n_draws))
      }
      if (need_fixed_memb) {
        ch$population_membership <- lapply(site_idx_fixed, function(k) {
          v <- numeric(k_pop)
          v[[k]] <- 1
          rep(list(v), n_draws)
        })
      }
      if (need_fixed_weights) {
        counts <- tabulate(site_idx_fixed, nbins = k_pop)
        w <- round_to_float32(counts / n_samples)
        ch$population_weights <- rep(list(w), n_draws)
      }
    }

    # populations table fields
    if (length(pop_field_map)) {
      pop_cols <- unique(unlist(pop_field_map, use.names = FALSE))
      pdf <- read_run_table(
        run_dir, "populations", phase = "sampling",
        columns = c("iteration", "population", pop_cols)
      )
      if (nrow(pdf) > 0L) {
        pdf <- pdf[order(pdf$iteration, pdf$population), , drop = FALSE]
        n_draws <- nrow(pdf) %/% k_pop
        for (field in names(pop_field_map)) {
          col <- pop_field_map[[field]]
          mat <- matrix(as.numeric(pdf[[col]]), nrow = k_pop, ncol = n_draws)
          if (identical(field, "population_weights")) {
            ch[[field]] <- lapply(seq_len(n_draws), function(t) mat[, t])
          } else {
            ch[[field]] <- lapply(seq_len(k_pop), function(k) mat[k, ])
          }
        }
      } else {
        n_draws <- 0L
        for (field in names(pop_field_map)) {
          if (identical(field, "population_weights")) {
            ch[[field]] <- list()
          } else {
            ch[[field]] <- rep(list(numeric(0)), k_pop)
          }
        }
      }
    }

    # population_membership table (unlabelled K > 1)
    if (need_memb_table) {
      mdf <- read_run_table(
        run_dir, "population_membership", phase = "sampling",
        columns = c("iteration", "sample_idx", "population", "prob")
      )
      if (nrow(mdf) > 0L) {
        ord <- order(mdf$sample_idx, mdf$iteration, mdf$population)
        mdf <- mdf[ord, , drop = FALSE]
        n_draws <- nrow(mdf) %/% (n_samples * k_pop)
        probs_all <- as.numeric(mdf$prob)
        stride <- k_pop * n_draws
        memb_out <- vector("list", n_samples)
        offset <- 0L
        for (s in seq_len(n_samples)) {
          mat <- matrix(
            probs_all[seq.int(offset + 1L, offset + stride)],
            nrow = k_pop, ncol = n_draws
          )
          memb_out[[s]] <- lapply(seq_len(n_draws), function(t) mat[, t])
          offset <- offset + stride
        }
        ch$population_membership <- memb_out
      } else {
        n_draws <- 0L
        ch$population_membership <- rep(list(list()), n_samples)
      }
    }

    # ancestral_frequencies table
    if (need_anc) {
      adf <- read_run_table(
        run_dir, "ancestral_frequencies", phase = "sampling",
        columns = c("iteration", "locus_idx", "allele_idx", "frequency")
      )
      if (nrow(adf) > 0L) {
        ord <- order(adf$locus_idx, adf$iteration, adf$allele_idx)
        adf <- adf[ord, , drop = FALSE]
        n_draws <- nrow(adf) %/% sum(n_alleles)
        freqs_all <- as.numeric(adf$frequency)
        anc_out <- vector("list", n_loci)
        offset <- 0L
        for (l in seq_len(n_loci)) {
          a_l <- n_alleles[[l]]
          count <- a_l * n_draws
          mat <- matrix(
            freqs_all[seq.int(offset + 1L, offset + count)],
            nrow = a_l, ncol = n_draws
          )
          anc_out[[l]] <- lapply(seq_len(n_draws), function(t) mat[, t])
          offset <- offset + count
        }
        ch$ancestral_freqs <- anc_out
      } else {
        n_draws <- 0L
        ch$ancestral_freqs <- rep(list(list()), n_loci)
      }
    }

    chain_views[[pos]] <- ch
  }

  list(chains = chain_views, handled = handled)
}

# ------------------------------------------------------------------------------
# Persisted ECR relabelling under `<analysis>/relabel/`
# ------------------------------------------------------------------------------

relabel_permutations_table_def <- function() {
  list(
    kind = "relabel",
    phases = "sampling",
    columns = list(
      chain = PARQUET_INT32,
      iteration = PARQUET_INT64,
      old_pop = PARQUET_INT32,
      new_pop = PARQUET_INT32
    )
  )
}

relabel_dir_path <- function(store_path) {
  file.path(store_path, "relabel")
}

relabel_files_exist <- function(store_path) {
  rdir <- relabel_dir_path(store_path)
  file.exists(file.path(rdir, "relabel.json")) &&
    file.exists(file.path(rdir, "permutations.parquet"))
}

# Map each chain name to its last closed sampling Window number (or NULL if no
# sampling Windows have closed yet).
store_sampling_through_window <- function(run_dirs) {
  out <- vector("list", length(run_dirs))
  names(out) <- names(run_dirs)
  for (nm in names(run_dirs)) {
    markers <- closed_windows(run_dirs[[nm]])
    samp_m <- Filter(function(m) identical(m$phase, "sampling"), markers)
    if (!length(samp_m)) {
      out[[nm]] <- NULL
    } else {
      out[[nm]] <- as.integer(max(vapply(
        samp_m, function(m) as.numeric(m$window), numeric(1)
      )))
    }
  }
  out
}

relabel_through_window_matches <- function(saved_tw, current_tw) {
  if (!is.list(saved_tw)) {
    return(FALSE)
  }
  for (nm in names(current_tw)) {
    cur <- current_tw[[nm]]
    sav <- if (nm %in% names(saved_tw)) saved_tw[[nm]] else NULL
    if (is.null(cur) && is.null(sav)) {
      next
    }
    if (is.null(cur) || is.null(sav)) {
      return(FALSE)
    }
    if (!identical(as.integer(cur), as.integer(sav))) {
      return(FALSE)
    }
  }
  TRUE
}

read_persisted_relabel_meta <- function(store_path) {
  j <- jsonlite::fromJSON(
    file.path(relabel_dir_path(store_path), "relabel.json"),
    simplifyVector = FALSE
  )
  list(
    pivot = as.integer(unlist(j$pivot, use.names = FALSE)),
    through_window = j$through_window
  )
}

read_persisted_relabel_perms <- function(store_path) {
  df <- as.data.frame(
    nanoparquet::read_parquet(
      file.path(relabel_dir_path(store_path), "permutations.parquet")
    ),
    stringsAsFactors = FALSE
  )
  rownames(df) <- NULL
  df
}

# Called by open_moire_store() when opening an Analysis directory. Loads
# relabel/ metadata silently only if it exists and covers all closed sampling
# Windows; leaves stale relabel/ unloaded so summaries warn and realign.
init_store_relabel <- function(norm_path, run_dirs, analysis) {
  empty <- list(pivot = NULL, relabel = NULL)
  if (is.null(analysis) || is.null(analysis$model)) {
    return(empty)
  }
  model <- analysis$model
  if (as.integer(model$num_populations) < 2L || isTRUE(model$fixed_labels)) {
    return(empty)
  }
  if (!relabel_files_exist(norm_path)) {
    return(empty)
  }
  meta <- tryCatch(
    read_persisted_relabel_meta(norm_path),
    error = function(e) NULL
  )
  if (is.null(meta)) {
    return(empty)
  }
  current_tw <- store_sampling_through_window(run_dirs)
  if (!relabel_through_window_matches(meta$through_window, current_tw)) {
    return(empty)
  }
  list(
    pivot = meta$pivot,
    relabel = list(
      pivot = meta$pivot,
      through_window = meta$through_window,
      permutations = NULL,
      persisted = TRUE,
      custom = FALSE
    )
  )
}

# Write permutations.parquet first, then relabel.json, both atomically so no
# reader sees a relabel.json whose permutations.parquet is not yet in place.
write_persisted_relabel <- function(store_path, pivot, through_window, perms_df) {
  rdir <- relabel_dir_path(store_path)
  store_dir_create(rdir)
  write_parquet_atomic(
    file.path(rdir, "permutations.parquet"),
    perms_df,
    relabel_permutations_table_def()
  )
  meta <- list(
    pivot = I(as.integer(pivot)),
    through_window = through_window
  )
  write_json_atomic(file.path(rdir, "relabel.json"), meta, pretty = TRUE)
  invisible(rdir)
}

# Compute MAP pivot (when pivot = NULL) and per-step ECR permutations directly
# from closed sampling Windows without going through fit_view().
compute_store_relabel <- function(store, model, pivot = NULL) {
  k_pop <- as.integer(model$num_populations)
  n_chains <- length(store$run_dirs)
  samp_struct <- read_run_table(
    store_structure_run_dir(store), "structure/samples",
    columns = "sample_idx"
  )
  n_samples <- nrow(samp_struct)

  if (!is.null(pivot)) {
    pivot <- as.integer(pivot)
    if (length(pivot) != n_samples || anyNA(pivot) ||
        any(pivot < 1L | pivot > k_pop)) {
      stop("`pivot` must give one label in 1..num_populations per sample")
    }
  }

  chain_labels <- vector("list", n_chains)
  chain_iters <- vector("list", n_chains)
  best_val <- -Inf
  best_labels <- NULL
  total_steps <- 0L

  for (c_idx in seq_len(n_chains)) {
    run_dir <- store$run_dirs[[c_idx]]
    sdf <- read_run_table(
      run_dir, "samples", phase = "sampling",
      columns = c("iteration", "sample_idx", "population")
    )
    if (!nrow(sdf)) {
      chain_labels[[c_idx]] <- matrix(integer(0), nrow = 0L, ncol = n_samples)
      chain_iters[[c_idx]] <- numeric(0)
      next
    }
    sdf <- sdf[order(sdf$iteration, sdf$sample_idx), , drop = FALSE]
    n_draws <- nrow(sdf) %/% n_samples
    iters <- as.numeric(sdf$iteration[seq.int(1L, nrow(sdf), by = n_samples)])
    # [n_draws x n_samples]
    lmat <- matrix(as.integer(sdf$population), nrow = n_draws, ncol = n_samples,
                   byrow = TRUE)
    chain_labels[[c_idx]] <- lmat
    chain_iters[[c_idx]] <- iters
    total_steps <- total_steps + n_draws

    if (is.null(pivot)) {
      rs <- read_run_table(
        run_dir, "run_scalars", phase = "sampling",
        columns = c("iteration", "posterior")
      )
      rs <- rs[order(rs$iteration), , drop = FALSE]
      post <- as.numeric(rs$posterior)
      step <- which.max(post)
      if (length(step) == 1L && (is.null(best_labels) || post[[step]] > best_val)) {
        best_val <- post[[step]]
        best_labels <- lmat[step, ]
      }
    }
  }

  if (total_steps == 0L) {
    return(NULL)
  }
  if (is.null(pivot)) {
    pivot <- as.integer(best_labels)
  }

  perm_parts <- vector("list", n_chains)
  for (c_idx in seq_len(n_chains)) {
    lmat <- chain_labels[[c_idx]]
    iters <- chain_iters[[c_idx]]
    n_draws <- nrow(lmat)
    if (n_draws == 0L) {
      next
    }
    perms <- matrix(0L, nrow = n_draws, ncol = k_pop)
    for (t in seq_len(n_draws)) {
      perms[t, ] <- best_permutation(lmat[t, ], pivot, k_pop)
    }
    perm_parts[[c_idx]] <- data.frame(
      chain = rep(as.integer(c_idx), n_draws * k_pop),
      iteration = rep(iters, each = k_pop),
      old_pop = rep(seq_len(k_pop), times = n_draws),
      new_pop = as.integer(as.vector(t(perms))),
      stringsAsFactors = FALSE
    )
  }
  perm_parts <- Filter(Negate(is.null), perm_parts)
  perms_df <- do.call(rbind, perm_parts)
  rownames(perms_df) <- NULL

  list(
    pivot = as.integer(pivot),
    through_window = store_sampling_through_window(store$run_dirs),
    permutations = perms_df
  )
}

warn_stale_relabel <- function() {
  warning(
    "Persisted population relabelling covers fewer closed Windows than exist; ",
    "realigning over all closed Windows.",
    call. = FALSE
  )
}

relabel_store <- function(store, pivot = NULL, force = FALSE) {
  require_store_packages()
  model <- fit_model(store)
  if (as.integer(model$num_populations) < 2L || isTRUE(model$fixed_labels)) {
    return(store)
  }

  is_custom <- !is.null(pivot)
  is_analysis <- identical(store$kind, "analysis")
  current_tw <- store_sampling_through_window(store$run_dirs)

  if (!is_custom && !force) {
    if (!is.null(store$relabel) && !isTRUE(store$relabel$custom)) {
      if (relabel_through_window_matches(store$relabel$through_window, current_tw)) {
        return(store)
      }
      warn_stale_relabel()
    } else if (is_analysis && relabel_files_exist(store$path)) {
      meta <- read_persisted_relabel_meta(store$path)
      if (relabel_through_window_matches(meta$through_window, current_tw)) {
        store$pivot <- meta$pivot
        store$relabel <- list(
          pivot = meta$pivot,
          through_window = meta$through_window,
          permutations = NULL,
          persisted = TRUE,
          custom = FALSE
        )
        return(store)
      }
      warn_stale_relabel()
    }
  }

  res <- compute_store_relabel(store, model, pivot = pivot)
  if (is.null(res)) {
    return(store)
  }

  persisted <- FALSE
  if (is_analysis && !is_custom) {
    persisted <- tryCatch({
      write_persisted_relabel(store$path, res$pivot, res$through_window,
                              res$permutations)
      TRUE
    }, error = function(e) {
      warning(
        "Could not persist population relabelling to ",
        relabel_dir_path(store$path), " (", conditionMessage(e),
        "); falling back to in-memory alignment.",
        call. = FALSE
      )
      FALSE
    })
  }

  store$pivot <- res$pivot
  store$relabel <- list(
    pivot = res$pivot,
    through_window = res$through_window,
    permutations = res$permutations,
    persisted = persisted,
    custom = is_custom
  )
  store
}

ensure_store_relabeled <- function(store) {
  model <- fit_model(store)
  if (as.integer(model$num_populations) < 2L || isTRUE(model$fixed_labels)) {
    return(store)
  }
  current_tw <- store_sampling_through_window(store$run_dirs)
  if (!is.null(store$relabel)) {
    if (relabel_through_window_matches(store$relabel$through_window, current_tw)) {
      return(store)
    }
    warn_stale_relabel()
    return(relabel_store(
      store,
      pivot = if (isTRUE(store$relabel$custom)) store$relabel$pivot else NULL,
      force = TRUE
    ))
  }
  relabel_store(store, pivot = NULL, force = FALSE)
}

# Apply stored or in-memory ECR permutations to all population-indexed fields
# materialized in `chain_views`.
apply_store_relabel <- function(store, fields, chain_views, model,
                                selected_chains = NULL) {
  if (is.null(selected_chains)) {
    selected_chains <- store_selected_chains(store)
  }
  k_pop <- as.integer(model$num_populations)
  if (k_pop < 2L || isTRUE(model$fixed_labels)) {
    return(list(chains = chain_views, pivot = store$pivot))
  }
  rel_fields <- relabel_fields(model)
  active_fields <- intersect(fields, rel_fields)
  if (!length(active_fields)) {
    return(list(chains = chain_views, pivot = store$pivot))
  }

  current_tw <- store_sampling_through_window(store$run_dirs)
  perms_df <- NULL
  pivot <- store$pivot

  if (!is.null(store$relabel)) {
    if (!relabel_through_window_matches(store$relabel$through_window, current_tw)) {
      warn_stale_relabel()
      store <- relabel_store(
        store,
        pivot = if (isTRUE(store$relabel$custom)) store$relabel$pivot else NULL,
        force = TRUE
      )
    }
    perms_df <- if (!is.null(store$relabel$permutations)) {
      store$relabel$permutations
    } else if (isTRUE(store$relabel$persisted) && relabel_files_exist(store$path)) {
      read_persisted_relabel_perms(store$path)
    } else {
      NULL
    }
    pivot <- store$relabel$pivot
  } else if (identical(store$kind, "analysis") && relabel_files_exist(store$path)) {
    meta <- read_persisted_relabel_meta(store$path)
    if (!relabel_through_window_matches(meta$through_window, current_tw)) {
      warn_stale_relabel()
      store <- relabel_store(store, pivot = NULL, force = TRUE)
      perms_df <- store$relabel$permutations
      pivot <- store$relabel$pivot
    } else {
      perms_df <- read_persisted_relabel_perms(store$path)
      pivot <- meta$pivot
    }
  }

  if (is.null(perms_df) || !nrow(perms_df)) {
    return(list(chains = chain_views, pivot = pivot))
  }

  pop_fields <- population_fields(model)
  for (pos in seq_along(selected_chains)) {
    c_idx <- selected_chains[[pos]]
    sub <- perms_df[perms_df$chain == c_idx, , drop = FALSE]
    if (!nrow(sub)) {
      next
    }
    sub <- sub[order(sub$iteration, sub$old_pop), , drop = FALSE]
    n_steps <- nrow(sub) %/% k_pop
    if (n_steps == 0L) {
      next
    }
    perms <- matrix(as.integer(sub$new_pop), nrow = n_steps, ncol = k_pop,
                    byrow = TRUE)
    identity <- all(perms == rep(seq_len(k_pop), each = n_steps))
    if (identity) {
      next
    }
    ch <- chain_views[[pos]]
    if ("population_labels" %in% active_fields && !is.null(ch$population_labels)) {
      labels <- label_matrix(ch)
      new_labels <- labels
      for (t in seq_len(n_steps)) {
        new_labels[t, ] <- perms[t, labels[t, ]]
      }
      ch$population_labels <- lapply(seq_len(ncol(labels)), function(i) new_labels[, i])
    }
    inverse <- t(apply(perms, 1L, order))
    if ("population_membership" %in% active_fields &&
        !is.null(ch$population_membership)) {
      ch$population_membership <- lapply(ch$population_membership, function(per_sample) {
        permute_population_field(per_sample, "per_step", inverse, k_pop)
      })
    }
    for (field in intersect(names(pop_fields), active_fields)) {
      if (!is.null(ch[[field]]) && length(ch[[field]])) {
        ch[[field]] <- permute_population_field(
          ch[[field]], pop_fields[[field]], inverse, k_pop
        )
      }
    }
    chain_views[[pos]] <- ch
  }

  list(chains = chain_views, pivot = pivot)
}
