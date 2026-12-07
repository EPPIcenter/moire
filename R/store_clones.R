# Store schema, export producer, and draw view for shared clones, related
# groups, clone founders, and latent genotypes.

LATENT_BIT_ZERO <- charToRaw("0")
LATENT_BIT_ONE <- charToRaw("1")

schema_clones <- function(model, sampler_args) {
  tables <- list()
  if (isTRUE(model$clone_sharing)) {
    families <- isTRUE(model$clone_families)
    parents <- if (is.null(model$group_parents)) 0L else as.integer(model$group_parents)
    free_origin <- isTRUE(model$free_origin)
    descent_share <- isTRUE(model$descent_share)
    parent_sides <- isTRUE(model$parent_sides)
    outcross <- isTRUE(model$outcross)

    tables[["sample_clones"]] <- list(
      kind = "trace",
      phases = c("burn_in", "sampling"),
      columns = c(
        store_trace_key_columns(),
        list(
          sample_idx = PARQUET_INT32,
          clone_id = PARQUET_INT32
        )
      )
    )

    clones_cols <- c(
      store_trace_key_columns(),
      list(clone_id = PARQUET_INT32),
      if (families) list(family_id = PARQUET_INT32),
      if (free_origin) list(origin = PARQUET_INT32, outsider_origin = PARQUET_INT32),
      if (descent_share) list(descent_share = PARQUET_DOUBLE, is_partial = PARQUET_BOOLEAN),
      if (parent_sides) list(side = PARQUET_INT8),
      if (outcross) list(outcross_id = PARQUET_INT32)
    )
    tables[["clones"]] <- list(
      kind = "trace",
      phases = c("burn_in", "sampling"),
      columns = clones_cols
    )

    if (families) {
      fam_cols <- c(
        store_trace_key_columns(),
        list(family_id = PARQUET_INT32),
        if (free_origin) list(origin = PARQUET_INT32),
        if (parents == 2L) list(parent_likeness = PARQUET_DOUBLE)
      )
      tables[["families"]] <- list(
        kind = "trace",
        phases = c("burn_in", "sampling"),
        columns = fam_cols
      )
    }

    tables[["clone_founders"]] <- list(
      kind = "trace",
      phases = "sampling",
      columns = c(
        store_trace_key_columns(),
        list(
          clone_id = PARQUET_INT32,
          founders = PARQUET_LIST_INT32
        )
      )
    )
  }

  if (isTRUE(sampler_args$record_latent_genotypes)) {
    tables[["latent_genotypes"]] <- list(
      kind = "trace",
      phases = "sampling",
      columns = c(
        store_trace_key_columns(),
        list(
          sample_idx = PARQUET_INT32,
          locus_idx = PARQUET_INT32,
          alleles = PARQUET_STRING
        )
      )
    )
  }

  tables
}

run_scalars_clone_columns <- function(model, sampler_args) {
  if (!isTRUE(model$clone_sharing)) {
    return(list())
  }
  cols <- list(
    clone_fill_rate = PARQUET_FLOAT,
    clone_concentration = PARQUET_FLOAT,
    founder_mismatch_rate = PARQUET_FLOAT
  )
  if (isTRUE(model$clone_families)) {
    parents <- if (is.null(model$group_parents)) 0L else as.integer(model$group_parents)
    cols$family_joining_rate <- PARQUET_FLOAT
    if (parents == 0L) {
      cols$group_drift <- PARQUET_FLOAT
    }
    if (isTRUE(model$descent_share)) {
      cols$partial_member_rate <- PARQUET_DOUBLE
    }
    if (isTRUE(model$parent_sides)) {
      cols$member_side_rate <- PARQUET_DOUBLE
      cols$partial_side_rate <- PARQUET_DOUBLE
    }
    if (isTRUE(model$free_origin) && isTRUE(model$descent_share)) {
      cols$outsider_local_rate <- PARQUET_DOUBLE
    }
  }
  cols
}

encode_latent_bitstring <- function(alleles_0based, zero_raw) {
  buf <- zero_raw
  if (length(alleles_0based) > 0L) {
    buf[as.integer(alleles_0based) + 1L] <- LATENT_BIT_ONE
  }
  rawToChar(buf)
}

decode_latent_bitstring <- function(bitstring) {
  which(charToRaw(bitstring) == LATENT_BIT_ONE) - 1L
}

export_latent_genotypes_table <- function(fit, chain, step_indices, iterations,
                                          window, table_def) {
  n_w <- length(step_indices)
  if (n_w == 0L) {
    return(empty_table_for_schema(table_def))
  }
  n_samples <- length(fit$args$data$sample_ids)
  n_loci <- length(fit$args$data$loci)
  n_alleles <- vapply(seq_len(n_loci), function(l) {
    length(fit$args$data$data[[l]][[1]])
  }, integer(1))
  zero_raws <- lapply(n_alleles, function(a) rep.int(LATENT_BIT_ZERO, a))

  n_rows <- n_w * n_samples * n_loci
  alleles_vec <- character(n_rows)
  pos <- 0L
  lg <- chain$latent_genotypes
  for (k in seq_len(n_w)) {
    s <- step_indices[[k]]
    for (i in seq_len(n_samples)) {
      lg_i <- lg[[i]]
      for (l in seq_len(n_loci)) {
        pos <- pos + 1L
        alleles_vec[[pos]] <- encode_latent_bitstring(lg_i[[l]][[s]], zero_raws[[l]])
      }
    }
  }

  data.frame(
    iteration = rep(iterations, each = n_samples * n_loci),
    phase = rep("sampling", n_rows),
    window = rep(as.numeric(window), n_rows),
    sample_idx = rep(rep(seq_len(n_samples), each = n_loci), times = n_w),
    locus_idx = rep(seq_len(n_loci), times = n_w * n_samples),
    alleles = alleles_vec,
    stringsAsFactors = FALSE
  )
}

export_clone_tables <- function(fit, chain, step_indices, iterations, window,
                                tables, model, clone_schema) {
  n_w <- length(step_indices)
  n_samples <- length(fit$args$data$sample_ids)
  families <- isTRUE(model$clone_families)
  parents <- if (is.null(model$group_parents)) 0L else as.integer(model$group_parents)
  free_origin <- isTRUE(model$free_origin)
  descent_share <- isTRUE(model$descent_share)
  parent_sides <- isTRUE(model$parent_sides)
  outcross <- isTRUE(model$outcross)
  has_likeness <- families && parents == 2L

  if (n_w > 0L) {
    tables$run_scalars$clone_fill_rate <- as.numeric(chain$clone_fill_rate[step_indices])
    tables$run_scalars$clone_concentration <- as.numeric(chain$clone_concentration[step_indices])
    tables$run_scalars$founder_mismatch_rate <- as.numeric(chain$founder_mismatch_rate[step_indices])
    if (families) {
      tables$run_scalars$family_joining_rate <- as.numeric(chain$family_joining_rate[step_indices])
      if (parents == 0L) {
        tables$run_scalars$group_drift <- as.numeric(chain$group_drift[step_indices])
      }
      if (descent_share) {
        tables$run_scalars$partial_member_rate <- as.numeric(chain$partial_member_rate[step_indices])
      }
      if (parent_sides) {
        tables$run_scalars$member_side_rate <- as.numeric(chain$member_side_rate[step_indices])
        tables$run_scalars$partial_side_rate <- as.numeric(chain$partial_side_rate[step_indices])
      }
      if (free_origin && descent_share) {
        tables$run_scalars$outsider_local_rate <- as.numeric(chain$outsider_local_rate[step_indices])
      }
    }
  }

  sc_iter <- list()
  sc_sample <- list()
  sc_clone <- list()

  cl_iter <- list()
  cl_id <- list()
  cl_family <- list()
  cl_origin <- list()
  cl_outsider <- list()
  cl_descent <- list()
  cl_partial <- list()
  cl_side <- list()
  cl_outcross <- list()
  cf_founders <- list()

  fam_iter <- list()
  fam_id <- list()
  fam_origin <- list()
  fam_likeness <- list()

  for (k in seq_len(n_w)) {
    s <- step_indices[[k]]
    iter <- iterations[[k]]

    carried_s <- lapply(seq_len(n_samples), function(i) {
      as.integer(chain$carried_clones[[i]][[s]])
    })
    lens <- lengths(carried_s)
    tot <- sum(lens)
    if (tot > 0L) {
      idx <- length(sc_iter) + 1L
      sc_iter[[idx]] <- rep(iter, tot)
      sc_sample[[idx]] <- rep(seq_len(n_samples), times = lens)
      sc_clone[[idx]] <- unlist(carried_s, use.names = FALSE)
    }

    mat <- chain$clone_founders[[s]]
    n_clones <- ncol(mat)
    if (n_clones > 0L) {
      idx <- length(cl_iter) + 1L
      cl_iter[[idx]] <- rep(iter, n_clones)
      cl_id[[idx]] <- seq_len(n_clones)
      cf_founders[[idx]] <- lapply(seq_len(n_clones), function(c) as.integer(mat[, c]))

      if (families) {
        fids <- as.integer(chain$clone_family[[s]])
        lik <- if (has_likeness) as.numeric(chain$clone_parent_likeness[[s]]) else NULL
        if (has_likeness && anyNA(lik)) {
          # Clones with NA parent_likeness are outside any real family (clone formation).
          fids[is.na(lik)] <- NA_integer_
        }
        cl_family[[idx]] <- fids

        u_fams <- sort(unique(fids[!is.na(fids)]))
        if (length(u_fams) > 0L) {
          f_idx <- length(fam_iter) + 1L
          first_clone <- match(u_fams, fids)
          fam_iter[[f_idx]] <- rep(iter, length(u_fams))
          fam_id[[f_idx]] <- u_fams
          if (free_origin) {
            fam_origin[[f_idx]] <- as.integer(chain$clone_origin[[s]][first_clone])
          }
          if (has_likeness) {
            fam_likeness[[f_idx]] <- as.numeric(lik[first_clone])
          }
        }
      }
      if (free_origin) {
        cl_origin[[idx]] <- as.integer(chain$clone_origin[[s]])
        cl_outsider[[idx]] <- as.integer(chain$clone_outsider_origin[[s]])
      }
      if (descent_share) {
        cl_descent[[idx]] <- as.numeric(chain$clone_descent_share[[s]])
        cl_partial[[idx]] <- as.logical(chain$clone_partial[[s]] != 0L)
      }
      if (parent_sides) {
        cl_side[[idx]] <- as.integer(chain$clone_side[[s]])
      }
      if (outcross) {
        cl_outcross[[idx]] <- as.integer(chain$clone_outcross[[s]])
      }
    }
  }

  if (length(sc_iter)) {
    iter_vec <- unlist(sc_iter, use.names = FALSE)
    n_rows <- length(iter_vec)
    tables$sample_clones <- data.frame(
      iteration = iter_vec,
      phase = rep("sampling", n_rows),
      window = rep(as.numeric(window), n_rows),
      sample_idx = unlist(sc_sample, use.names = FALSE),
      clone_id = unlist(sc_clone, use.names = FALSE),
      stringsAsFactors = FALSE
    )
  } else {
    tables$sample_clones <- empty_table_for_schema(clone_schema$sample_clones)
  }

  if (length(cl_iter)) {
    iter_vec <- unlist(cl_iter, use.names = FALSE)
    n_rows <- length(iter_vec)
    id_vec <- unlist(cl_id, use.names = FALSE)
    cl_df <- data.frame(
      iteration = iter_vec,
      phase = rep("sampling", n_rows),
      window = rep(as.numeric(window), n_rows),
      clone_id = id_vec,
      stringsAsFactors = FALSE
    )
    if (families) cl_df$family_id <- unlist(cl_family, use.names = FALSE)
    if (free_origin) {
      cl_df$origin <- unlist(cl_origin, use.names = FALSE)
      cl_df$outsider_origin <- unlist(cl_outsider, use.names = FALSE)
    }
    if (descent_share) {
      cl_df$descent_share <- unlist(cl_descent, use.names = FALSE)
      cl_df$is_partial <- unlist(cl_partial, use.names = FALSE)
    }
    if (parent_sides) cl_df$side <- unlist(cl_side, use.names = FALSE)
    if (outcross) cl_df$outcross_id <- unlist(cl_outcross, use.names = FALSE)
    tables$clones <- cl_df

    cf_df <- data.frame(
      iteration = iter_vec,
      phase = rep("sampling", n_rows),
      window = rep(as.numeric(window), n_rows),
      clone_id = id_vec,
      stringsAsFactors = FALSE
    )
    cf_df$founders <- unlist(cf_founders, recursive = FALSE, use.names = FALSE)
    tables$clone_founders <- cf_df
  } else {
    tables$clones <- empty_table_for_schema(clone_schema$clones)
    tables$clone_founders <- empty_table_for_schema(clone_schema$clone_founders)
  }

  if (families) {
    if (length(fam_iter)) {
      iter_vec <- unlist(fam_iter, use.names = FALSE)
      n_rows <- length(iter_vec)
      fam_df <- data.frame(
        iteration = iter_vec,
        phase = rep("sampling", n_rows),
        window = rep(as.numeric(window), n_rows),
        family_id = unlist(fam_id, use.names = FALSE),
        stringsAsFactors = FALSE
      )
      if (free_origin) fam_df$origin <- unlist(fam_origin, use.names = FALSE)
      if (has_likeness) fam_df$parent_likeness <- unlist(fam_likeness, use.names = FALSE)
      tables$families <- fam_df
    } else {
      tables$families <- empty_table_for_schema(clone_schema$families)
    }
  }

  tables
}

export_clones <- function(fit, chain, step_indices, iterations, window,
                          tables, model, sampler_args) {
  clone_schema <- schema_clones(model, sampler_args)
  if (isTRUE(model$clone_sharing)) {
    tables <- export_clone_tables(
      fit, chain, step_indices, iterations, window, tables, model, clone_schema
    )
  }
  if (isTRUE(sampler_args$record_latent_genotypes)) {
    tables$latent_genotypes <- export_latent_genotypes_table(
      fit, chain, step_indices, iterations, window, clone_schema$latent_genotypes
    )
  }
  tables
}

read_sampling_iterations <- function(run_dir) {
  rs <- read_run_table(run_dir, "run_scalars", phase = "sampling",
                       columns = "iteration")
  if (!nrow(rs)) {
    return(numeric(0))
  }
  sort(as.numeric(rs$iteration))
}

# Renumber NA family_id (family-less clones during clone formation) sequentially
# after the real families in clone_id order, matching MCMC::record_clone_families().
renumber_step_families <- function(fam) {
  fam <- as.integer(fam)
  if (anyNA(fam)) {
    next_id <- max(c(0L, fam[!is.na(fam)]))
    na_idx <- which(is.na(fam))
    fam[na_idx] <- seq.int(next_id + 1L, length.out = length(na_idx))
  }
  fam
}

view_clones <- function(store, fields, chain_views, model, sampler_args,
                        selected_chains = NULL) {
  if (is.null(selected_chains)) {
    selected_chains <- store_selected_chains(store)
  }
  scalar_fields <- c(
    "clone_fill_rate", "clone_concentration", "founder_mismatch_rate",
    "family_joining_rate", "group_drift", "partial_member_rate",
    "member_side_rate", "partial_side_rate", "outsider_local_rate"
  )
  clone_col_map <- c(
    clone_family = "family_id",
    clone_side = "side",
    clone_origin = "origin",
    clone_outsider_origin = "outsider_origin",
    clone_descent_share = "descent_share",
    clone_partial = "is_partial",
    clone_outcross = "outcross_id"
  )

  req_scalars <- intersect(fields, scalar_fields)
  need_carried <- "carried_clones" %in% fields
  need_founders <- "clone_founders" %in% fields
  req_clone_fields <- intersect(fields, names(clone_col_map))
  need_likeness <- "clone_parent_likeness" %in% fields
  need_latent <- "latent_genotypes" %in% fields

  handled <- unique(c(
    req_scalars,
    if (need_carried) "carried_clones",
    if (need_founders) "clone_founders",
    req_clone_fields,
    if (need_likeness) "clone_parent_likeness",
    if (need_latent) "latent_genotypes"
  ))
  if (!length(handled)) {
    return(list(chains = chain_views, handled = character(0)))
  }

  need_clones_tbl <- length(req_clone_fields) > 0L || need_likeness
  clones_cols <- unique(c(
    "iteration", "clone_id",
    unname(clone_col_map[req_clone_fields]),
    if (need_likeness) "family_id"
  ))
  recorded_latent <- isTRUE(sampler_args$record_latent_genotypes)

  struct_run_dir <- store$run_dirs[[selected_chains[[1L]]]]
  n_samples <- nrow(read_run_table(struct_run_dir, "structure/samples",
                                   columns = "sample_idx"))
  loci_struct <- read_run_table(struct_run_dir, "structure/loci",
                                columns = "locus_idx")
  n_loci <- length(unique(loci_struct$locus_idx))

  for (pos in seq_along(selected_chains)) {
    c_idx <- selected_chains[[pos]]
    run_dir <- store$run_dirs[[c_idx]]
    ch <- chain_views[[pos]]
    iters <- NULL

    if (length(req_scalars)) {
      rs <- read_run_table(run_dir, "run_scalars", phase = "sampling",
                           columns = c("iteration", req_scalars))
      if (nrow(rs) > 0L) {
        rs <- rs[order(rs$iteration), , drop = FALSE]
        iters <- as.numeric(rs$iteration)
        for (col in req_scalars) {
          ch[[col]] <- as.numeric(rs[[col]])
        }
      } else {
        iters <- numeric(0)
        for (col in req_scalars) {
          ch[[col]] <- numeric(0)
        }
      }
    }

    if (need_carried || need_founders || need_clones_tbl ||
        (need_latent && recorded_latent)) {
      if (is.null(iters)) {
        iters <- read_sampling_iterations(run_dir)
      }
      n_draws <- length(iters)
    }

    if (need_carried) {
      carried <- lapply(seq_len(n_samples), function(...) {
        rep(list(integer(0)), n_draws)
      })
      if (n_draws > 0L) {
        sc <- read_run_table(run_dir, "sample_clones", phase = "sampling",
                             columns = c("iteration", "sample_idx", "clone_id"))
        if (nrow(sc) > 0L) {
          ord <- order(sc$sample_idx, sc$iteration, sc$clone_id)
          sc <- sc[ord, , drop = FALSE]
          step_pos <- match(as.numeric(sc$iteration), iters)
          samp_idx <- as.integer(sc$sample_idx)
          clone_id <- as.integer(sc$clone_id)
          by_sample <- split(seq_len(nrow(sc)), samp_idx)
          for (s_nm in names(by_sample)) {
            s_i <- as.integer(s_nm)
            rows_s <- by_sample[[s_nm]]
            by_step <- split(clone_id[rows_s], step_pos[rows_s])
            for (t_nm in names(by_step)) {
              carried[[s_i]][[as.integer(t_nm)]] <- by_step[[t_nm]]
            }
          }
        }
      }
      ch$carried_clones <- carried
    }

    if (need_founders) {
      empty_mat <- matrix(integer(0), nrow = n_loci, ncol = 0L)
      founders <- rep(list(empty_mat), n_draws)
      if (n_draws > 0L) {
        cf <- read_run_table(run_dir, "clone_founders", phase = "sampling",
                             columns = c("iteration", "clone_id", "founders"))
        if (nrow(cf) > 0L) {
          ord <- order(cf$iteration, cf$clone_id)
          cf <- cf[ord, , drop = FALSE]
          step_pos <- match(as.numeric(cf$iteration), iters)
          row_groups <- split(seq_len(nrow(cf)), step_pos)
          for (nm in names(row_groups)) {
            t_i <- as.integer(nm)
            idx <- row_groups[[nm]]
            vec <- as.integer(unlist(cf$founders[idx], use.names = FALSE))
            founders[[t_i]] <- matrix(vec, nrow = n_loci, ncol = length(idx))
          }
        }
      }
      ch$clone_founders <- founders
    }

    if (need_clones_tbl) {
      for (f in req_clone_fields) {
        empty_v <- if (f == "clone_descent_share") numeric(0) else integer(0)
        ch[[f]] <- rep(list(empty_v), n_draws)
      }
      if (need_likeness) {
        ch$clone_parent_likeness <- rep(list(numeric(0)), n_draws)
      }

      if (n_draws > 0L) {
        cl <- read_run_table(run_dir, "clones", phase = "sampling",
                             columns = clones_cols)
        if (nrow(cl) > 0L) {
          ord <- order(cl$iteration, cl$clone_id)
          cl <- cl[ord, , drop = FALSE]
          step_pos <- match(as.numeric(cl$iteration), iters)
          cl_groups <- split(seq_len(nrow(cl)), step_pos)

          fam_groups <- NULL
          fam_df <- NULL
          if (need_likeness) {
            fam_df <- read_run_table(
              run_dir, "families", phase = "sampling",
              columns = c("iteration", "family_id", "parent_likeness")
            )
            if (nrow(fam_df) > 0L) {
              f_pos <- match(as.numeric(fam_df$iteration), iters)
              fam_groups <- split(seq_len(nrow(fam_df)), f_pos)
            }
          }

          for (nm in names(cl_groups)) {
            t_i <- as.integer(nm)
            idx <- cl_groups[[nm]]

            if ("clone_family" %in% req_clone_fields) {
              ch$clone_family[[t_i]] <- renumber_step_families(cl$family_id[idx])
            }
            if ("clone_side" %in% req_clone_fields) {
              ch$clone_side[[t_i]] <- as.integer(cl$side[idx])
            }
            if ("clone_origin" %in% req_clone_fields) {
              ch$clone_origin[[t_i]] <- as.integer(cl$origin[idx])
            }
            if ("clone_outsider_origin" %in% req_clone_fields) {
              ch$clone_outsider_origin[[t_i]] <- as.integer(cl$outsider_origin[idx])
            }
            if ("clone_descent_share" %in% req_clone_fields) {
              ch$clone_descent_share[[t_i]] <- as.numeric(cl$descent_share[idx])
            }
            if ("clone_partial" %in% req_clone_fields) {
              ch$clone_partial[[t_i]] <- as.integer(cl$is_partial[idx])
            }
            if ("clone_outcross" %in% req_clone_fields) {
              ch$clone_outcross[[t_i]] <- as.integer(cl$outcross_id[idx])
            }
            if (need_likeness) {
              fids <- as.integer(cl$family_id[idx])
              lik <- rep(NA_real_, length(fids))
              ok <- !is.na(fids)
              f_rows <- if (!is.null(fam_groups)) fam_groups[[nm]] else NULL
              if (any(ok) && !is.null(f_rows)) {
                m <- match(fids[ok], as.integer(fam_df$family_id[f_rows]))
                lik[ok] <- as.numeric(fam_df$parent_likeness[f_rows][m])
              }
              ch$clone_parent_likeness[[t_i]] <- lik
            }
          }
        }
      }
    }

    if (need_latent) {
      if (!recorded_latent || n_draws == 0L) {
        ch$latent_genotypes <- rep(list(rep(list(list()), n_loci)), n_samples)
      } else {
        lg_out <- lapply(seq_len(n_samples), function(...) {
          lapply(seq_len(n_loci), function(...) rep(list(integer(0)), n_draws))
        })
        lg_df <- read_run_table(
          run_dir, "latent_genotypes", phase = "sampling",
          columns = c("iteration", "sample_idx", "locus_idx", "alleles")
        )
        if (nrow(lg_df) > 0L) {
          step_pos <- match(as.numeric(lg_df$iteration), iters)
          s_vec <- as.integer(lg_df$sample_idx)
          l_vec <- as.integer(lg_df$locus_idx)
          a_vec <- as.character(lg_df$alleles)
          uniq_bits <- unique(a_vec)
          decoded <- lapply(uniq_bits, decode_latent_bitstring)
          idx_map <- match(a_vec, uniq_bits)

          by_sample <- split(seq_len(nrow(lg_df)), s_vec)
          for (s_nm in names(by_sample)) {
            s_i <- as.integer(s_nm)
            rows_s <- by_sample[[s_nm]]
            by_locus <- split(rows_s, l_vec[rows_s])
            for (l_nm in names(by_locus)) {
              l_i <- as.integer(l_nm)
              rows_sl <- by_locus[[l_nm]]
              lg_out[[s_i]][[l_i]][step_pos[rows_sl]] <- decoded[idx_map[rows_sl]]
            }
          }
        }
        ch$latent_genotypes <- lg_out
      }
    }

    chain_views[[pos]] <- ch
  }

  list(chains = chain_views, handled = handled)
}

# ------------------------------------------------------------------------------
# Single-Window block reader backing draw_blocks() for `moire_store`
# ------------------------------------------------------------------------------

marker_table_rows <- function(marker, table) {
  rc <- marker$tables[[table]]
  if (is.null(rc)) 0L else as.integer(rc)
}

# Read one table from a single closed Window, enforcing the stale-file guard
# without opening any file when the commit marker records 0 rows.
read_window_table <- function(run_dir, marker, table, columns = NULL) {
  rc <- marker_table_rows(marker, table)
  if (rc <= 0L) {
    return(data.frame())
  }
  pq <- file.path(run_dir, table, store_window_parquet_name(marker$window))
  if (!file.exists(pq)) {
    stop(
      sprintf(
        "Closed window %d lists %d row(s) for table '%s', but file is missing: %s",
        as.integer(marker$window), rc, table, pq
      ),
      call. = FALSE
    )
  }
  df <- as.data.frame(
    nanoparquet::read_parquet(pq, col_select = columns),
    stringsAsFactors = FALSE
  )
  rownames(df) <- NULL
  df
}

# Resolve persisted or in-memory relabelling permutations once before streaming
# Windows, matching apply_store_relabel()'s staleness and fallback rules.
resolve_store_relabel_perms <- function(store, model) {
  k_pop <- as.integer(model$num_populations)
  if (k_pop < 2L || isTRUE(model$fixed_labels)) {
    return(NULL)
  }
  current_tw <- store_sampling_through_window(store$run_dirs)
  perms_df <- NULL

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
  } else if (identical(store$kind, "analysis") && relabel_files_exist(store$path)) {
    meta <- read_persisted_relabel_meta(store$path)
    if (!relabel_through_window_matches(meta$through_window, current_tw)) {
      warn_stale_relabel()
      store <- relabel_store(store, pivot = NULL, force = TRUE)
      perms_df <- store$relabel$permutations
    } else {
      perms_df <- read_persisted_relabel_perms(store$path)
    }
  }

  if (is.null(perms_df) || !nrow(perms_df)) {
    return(NULL)
  }
  perms_df
}

apply_window_relabel <- function(ch, iters, perms_chain, active_fields, model) {
  if (is.null(perms_chain) || !nrow(perms_chain) || !length(iters)) {
    return(ch)
  }
  k_pop <- as.integer(model$num_populations)
  sub <- perms_chain[as.numeric(perms_chain$iteration) %in% iters, , drop = FALSE]
  if (!nrow(sub)) {
    return(ch)
  }
  sub <- sub[order(sub$iteration, sub$old_pop), , drop = FALSE]
  n_steps <- nrow(sub) %/% k_pop
  if (n_steps == 0L) {
    return(ch)
  }
  perms <- matrix(as.integer(sub$new_pop), nrow = n_steps, ncol = k_pop,
                  byrow = TRUE)
  if (all(perms == rep(seq_len(k_pop), each = n_steps))) {
    return(ch)
  }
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
  pop_fields <- population_fields(model)
  for (field in intersect(names(pop_fields), active_fields)) {
    if (!is.null(ch[[field]]) && length(ch[[field]])) {
      ch[[field]] <- permute_population_field(
        ch[[field]], pop_fields[[field]], inverse, k_pop
      )
    }
  }
  ch
}

store_draw_blocks <- function(store, fields, model, merge_chains) {
  require_store_packages()
  if (is.null(store$analysis)) {
    stop(
      "Cannot build draw blocks for a standalone Run store without `analysis.rds`",
      call. = FALSE
    )
  }
  store <- resolve_store_draw_chains(store)
  selected_chains <- store$draw_chains$chains
  struct_run_dir <- store$run_dirs[[selected_chains[[1L]]]]
  sampler_args <- store$analysis$sampler_args
  k_pop <- as.integer(model$num_populations)
  fixed <- isTRUE(model$fixed_labels)

  # Read small static structure metadata once (never observations.parquet).
  need_site_idx <- k_pop > 1L && fixed &&
    any(c("population_labels", "population_membership", "population_weights") %in% fields)
  samp_struct <- read_run_table(
    struct_run_dir, "structure/samples",
    columns = c("sample_idx", if (need_site_idx) "site_idx")
  )
  samp_struct <- samp_struct[order(samp_struct$sample_idx), , drop = FALSE]
  n_samples <- nrow(samp_struct)
  site_idx_fixed <- if (need_site_idx) as.integer(samp_struct$site_idx) else NULL

  need_loci <- any(c("clone_founders", "allele_freqs", "ancestral_freqs",
                     "latent_genotypes") %in% fields)
  n_loci <- NULL
  n_alleles <- NULL
  if (need_loci) {
    loci_struct <- read_run_table(
      struct_run_dir, "structure/loci",
      columns = c("locus_idx", "allele_idx")
    )
    loci_struct <- loci_struct[order(loci_struct$locus_idx, loci_struct$allele_idx),
                               , drop = FALSE]
    n_loci <- max(as.integer(loci_struct$locus_idx))
    n_alleles <- tabulate(as.integer(loci_struct$locus_idx), nbins = n_loci)
  }

  active_rel_fields <- if (k_pop > 1L && !fixed) {
    intersect(fields, relabel_fields(model))
  } else {
    character(0)
  }
  perms_all <- if (length(active_rel_fields)) {
    resolve_store_relabel_perms(store, model)
  } else {
    NULL
  }

  chain_thunks <- vector("list", length(selected_chains))
  for (pos in seq_along(selected_chains)) {
    c_idx <- selected_chains[[pos]]
    run_dir <- store$run_dirs[[c_idx]]
    markers <- closed_windows(run_dir)
    samp_markers <- Filter(function(m) {
      identical(m$phase, "sampling") && as.integer(m$recorded_rows) > 0L
    }, markers)
    perms_chain <- if (!is.null(perms_all)) {
      perms_all[perms_all$chain == c_idx, , drop = FALSE]
    } else {
      NULL
    }
    chain_thunks[[pos]] <- lapply(samp_markers, function(m) {
      make_window_block_thunk(
        run_dir = run_dir,
        c_idx = c_idx,
        marker = m,
        fields = fields,
        model = model,
        sampler_args = sampler_args,
        n_samples = n_samples,
        n_loci = n_loci,
        n_alleles = n_alleles,
        site_idx_fixed = site_idx_fixed,
        perms_chain = perms_chain,
        active_rel_fields = active_rel_fields
      )
    })
  }

  groups <- if (merge_chains) {
    list(unlist(chain_thunks, recursive = FALSE))
  } else {
    chain_thunks
  }
  attr(groups, "chain_ids") <- as.integer(selected_chains)
  groups
}

make_window_block_thunk <- function(run_dir, c_idx, marker, fields, model,
                                    sampler_args, n_samples, n_loci, n_alleles,
                                    site_idx_fixed, perms_chain,
                                    active_rel_fields) {
  force(run_dir)
  force(c_idx)
  force(marker)
  force(fields)
  force(model)
  force(sampler_args)
  force(n_samples)
  force(n_loci)
  force(n_alleles)
  force(site_idx_fixed)
  force(perms_chain)
  force(active_rel_fields)
  function() {
    store_window_block(
      run_dir = run_dir,
      c_idx = c_idx,
      marker = marker,
      fields = fields,
      model = model,
      sampler_args = sampler_args,
      n_samples = n_samples,
      n_loci = n_loci,
      n_alleles = n_alleles,
      site_idx_fixed = site_idx_fixed,
      perms_chain = perms_chain,
      active_rel_fields = active_rel_fields
    )
  }
}

# Materialize one sampling Window as a chain-shaped list holding `fields`.
store_window_block <- function(run_dir, c_idx, marker, fields, model,
                               sampler_args, n_samples, n_loci, n_alleles,
                               site_idx_fixed, perms_chain, active_rel_fields) {
  n_draws <- as.integer(marker$recorded_rows)
  k_pop <- as.integer(model$num_populations)
  fixed <- isTRUE(model$fixed_labels)
  ch <- list()
  iters <- NULL
  handled <- character(0)

  load_iters <- function() {
    if (!is.null(iters)) {
      return(iters)
    }
    rs_it <- read_window_table(run_dir, marker, "run_scalars", columns = "iteration")
    iters <<- sort(as.numeric(rs_it$iteration))
    iters
  }

  # 1. run_scalars fields
  rs_field_map <- c(
    posterior_recorded = "posterior",
    if (!isTRUE(model$population_coi)) c(lam_coi = "lam_coi", mean_coi = "mean_coi"),
    population_drift_mean = "population_drift_mean",
    population_drift_concentration = "population_drift_concentration",
    site_field_variance = "site_field_variance",
    site_field_length = "site_field_length",
    site_field_nugget = "site_field_nugget",
    evenness_log_mean = "evenness_log_mean",
    evenness_log_sd = "evenness_log_sd",
    eps_pos_density_slope = "eps_pos_density_slope",
    eps_pos_hier_sigma = "eps_pos_hier_sigma",
    co_transmission_duplication = "co_transmission_duplication",
    clone_fill_rate = "clone_fill_rate",
    clone_concentration = "clone_concentration",
    founder_mismatch_rate = "founder_mismatch_rate",
    family_joining_rate = "family_joining_rate",
    group_drift = "group_drift",
    partial_member_rate = "partial_member_rate",
    member_side_rate = "member_side_rate",
    partial_side_rate = "partial_side_rate",
    outsider_local_rate = "outsider_local_rate"
  )
  req_rs <- intersect(fields, names(rs_field_map))
  if (length(req_rs)) {
    rs_cols <- unique(unname(rs_field_map[req_rs]))
    rs <- read_window_table(run_dir, marker, "run_scalars",
                            columns = c("iteration", rs_cols))
    rs <- rs[order(rs$iteration), , drop = FALSE]
    iters <- as.numeric(rs$iteration)
    for (f in req_rs) {
      ch[[f]] <- as.numeric(rs[[rs_field_map[[f]]]])
    }
    handled <- c(handled, req_rs)
  }

  # 2. samples table fields
  need_rel <- "relatedness" %in% fields
  rel_on_disk <- need_rel && !identical(model$within_host, "independent_strains")
  need_samp_pop <- k_pop > 1L && !fixed && ("population_labels" %in% fields)
  need_evenness <- identical(model$observation, "counts") &&
    ("within_host_evenness" %in% fields)
  need_biomass <- isTRUE(model$biomass_dropout) &&
    ("template_biomass" %in% fields)
  need_co_tx <- identical(model$within_host, "co_transmission") &&
    ("co_transmitting" %in% fields)

  samp_col_map <- c(
    if ("coi" %in% fields) c(coi = "coi"),
    if ("eps_pos" %in% fields) c(eps_pos = "eps_pos"),
    if ("eps_neg" %in% fields) c(eps_neg = "eps_neg"),
    if (rel_on_disk) c(relatedness = "relatedness"),
    if (need_samp_pop) c(population_labels = "population"),
    if (need_evenness) c(within_host_evenness = "within_host_evenness"),
    if (need_biomass) c(template_biomass = "template_biomass"),
    if (need_co_tx) c(co_transmitting = "co_transmitting")
  )
  if (length(samp_col_map)) {
    sdf <- read_window_table(
      run_dir, marker, "samples",
      columns = c("iteration", "sample_idx", unname(samp_col_map))
    )
    sdf <- sdf[order(sdf$iteration, sdf$sample_idx), , drop = FALSE]
    if (is.null(iters) && nrow(sdf) > 0L) {
      iters <- as.numeric(sdf$iteration[seq.int(1L, nrow(sdf), by = n_samples)])
    }
    int_fields <- c("coi", "population_labels", "co_transmitting")
    for (f in names(samp_col_map)) {
      col <- samp_col_map[[f]]
      mat <- matrix(sdf[[col]], nrow = n_samples, ncol = n_draws)
      if (f %in% int_fields) {
        ch[[f]] <- lapply(seq_len(n_samples), function(s) as.integer(mat[s, ]))
      } else {
        ch[[f]] <- lapply(seq_len(n_samples), function(s) as.numeric(mat[s, ]))
      }
    }
    handled <- c(handled, names(samp_col_map))
  }
  if (need_rel && !rel_on_disk) {
    ch$relatedness <- rep(list(numeric(n_draws)), n_samples)
    handled <- c(handled, "relatedness")
  }

  # 3. Trivial K = 1 and fixed-site synthesized population fields
  if (k_pop == 1L) {
    if ("population_labels" %in% fields) {
      ch$population_labels <- rep(list(rep(1L, n_draws)), n_samples)
      handled <- c(handled, "population_labels")
    }
    if ("population_membership" %in% fields) {
      ch$population_membership <- rep(list(rep(list(1), n_draws)), n_samples)
      handled <- c(handled, "population_membership")
    }
    if ("population_weights" %in% fields) {
      ch$population_weights <- rep(list(1), n_draws)
      handled <- c(handled, "population_weights")
    }
  } else if (fixed) {
    if ("population_labels" %in% fields) {
      ch$population_labels <- lapply(site_idx_fixed, function(k) rep(k, n_draws))
      handled <- c(handled, "population_labels")
    }
    if ("population_membership" %in% fields) {
      ch$population_membership <- lapply(site_idx_fixed, function(k) {
        v <- numeric(k_pop)
        v[[k]] <- 1
        rep(list(v), n_draws)
      })
      handled <- c(handled, "population_membership")
    }
    if ("population_weights" %in% fields) {
      counts <- tabulate(site_idx_fixed, nbins = k_pop)
      w <- round_to_float32(counts / n_samples)
      ch$population_weights <- rep(list(w), n_draws)
      handled <- c(handled, "population_weights")
    }
  }

  # 4. populations table fields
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
  if (length(pop_field_map)) {
    pop_cols <- unique(unlist(pop_field_map, use.names = FALSE))
    pdf <- read_window_table(
      run_dir, marker, "populations",
      columns = c("iteration", "population", pop_cols)
    )
    pdf <- pdf[order(pdf$iteration, pdf$population), , drop = FALSE]
    if (is.null(iters) && nrow(pdf) > 0L) {
      iters <- as.numeric(pdf$iteration[seq.int(1L, nrow(pdf), by = k_pop)])
    }
    for (f in names(pop_field_map)) {
      mat <- matrix(as.numeric(pdf[[pop_field_map[[f]]]]), nrow = k_pop, ncol = n_draws)
      if (identical(f, "population_weights")) {
        ch[[f]] <- lapply(seq_len(n_draws), function(t) mat[, t])
      } else {
        ch[[f]] <- lapply(seq_len(k_pop), function(k) mat[k, ])
      }
    }
    handled <- c(handled, names(pop_field_map))
  }

  # 4b. batches table fields (ADR-0030)
  batch_field_map <- list()
  if (isTRUE(model$biomass_dropout) && isTRUE(model$has_parasite_density) &&
      ("biomass_calibration" %in% fields)) {
    batch_field_map$biomass_calibration <- "biomass_calibration"
  }
  if (isTRUE(model$eps_pos_density) && ("eps_pos_hier_mu" %in% fields)) {
    batch_field_map$eps_pos_hier_mu <- "eps_pos_hier_mu"
  }
  if (length(batch_field_map)) {
    n_batches <- max(1L, as.integer(if (is.null(model$num_batches)) 1L else model$num_batches))
    batch_cols <- unique(unlist(batch_field_map, use.names = FALSE))
    bdf <- read_window_table(
      run_dir, marker, "batches",
      columns = c("iteration", "batch_idx", batch_cols)
    )
    bdf <- bdf[order(bdf$iteration, bdf$batch_idx), , drop = FALSE]
    if (is.null(iters) && nrow(bdf) > 0L) {
      iters <- as.numeric(bdf$iteration[seq.int(1L, nrow(bdf), by = n_batches)])
    }
    for (f in names(batch_field_map)) {
      mat <- matrix(as.numeric(bdf[[batch_field_map[[f]]]]), nrow = n_batches, ncol = n_draws)
      ch[[f]] <- lapply(seq_len(n_batches), function(b) mat[b, ])
    }
    handled <- c(handled, names(batch_field_map))
  }

  # 5. population_membership table (unlabelled K > 1)
  if (k_pop > 1L && !fixed && ("population_membership" %in% fields)) {
    mdf <- read_window_table(
      run_dir, marker, "population_membership",
      columns = c("iteration", "sample_idx", "population", "prob")
    )
    ord <- order(mdf$sample_idx, mdf$iteration, mdf$population)
    mdf <- mdf[ord, , drop = FALSE]
    if (is.null(iters) && nrow(mdf) > 0L) {
      iters <- as.numeric(mdf$iteration[seq.int(1L, k_pop * n_draws, by = k_pop)])
    }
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
    handled <- c(handled, "population_membership")
  }

  # 6. sample_clones -> carried_clones
  if ("carried_clones" %in% fields) {
    empty_steps <- rep(list(integer(0)), n_draws)
    carried <- rep(list(empty_steps), n_samples)
    if (marker_table_rows(marker, "sample_clones") > 0L) {
      sc <- read_window_table(
        run_dir, marker, "sample_clones",
        columns = c("iteration", "sample_idx", "clone_id")
      )
      if (nrow(sc) > 0L) {
        w_iters <- load_iters()
        ord <- order(sc$sample_idx, sc$iteration, sc$clone_id)
        sc <- sc[ord, , drop = FALSE]
        step_pos <- match(as.numeric(sc$iteration), w_iters)
        samp_idx <- as.integer(sc$sample_idx)
        clone_id <- as.integer(sc$clone_id)
        by_sample <- split(seq_len(nrow(sc)), samp_idx)
        for (s_nm in names(by_sample)) {
          s_i <- as.integer(s_nm)
          rows_s <- by_sample[[s_nm]]
          steps_s <- empty_steps
          by_step <- split(clone_id[rows_s], step_pos[rows_s])
          for (t_nm in names(by_step)) {
            steps_s[[as.integer(t_nm)]] <- by_step[[t_nm]]
          }
          carried[[s_i]] <- steps_s
        }
      }
    }
    ch$carried_clones <- carried
    handled <- c(handled, "carried_clones")
  }

  # 7. clone_founders
  if ("clone_founders" %in% fields) {
    empty_mat <- matrix(integer(0), nrow = n_loci, ncol = 0L)
    founders <- rep(list(empty_mat), n_draws)
    if (marker_table_rows(marker, "clone_founders") > 0L) {
      cf <- read_window_table(
        run_dir, marker, "clone_founders",
        columns = c("iteration", "clone_id", "founders")
      )
      if (nrow(cf) > 0L) {
        w_iters <- load_iters()
        ord <- order(cf$iteration, cf$clone_id)
        cf <- cf[ord, , drop = FALSE]
        step_pos <- match(as.numeric(cf$iteration), w_iters)
        row_groups <- split(seq_len(nrow(cf)), step_pos)
        for (nm in names(row_groups)) {
          t_i <- as.integer(nm)
          idx <- row_groups[[nm]]
          vec <- as.integer(unlist(cf$founders[idx], use.names = FALSE))
          founders[[t_i]] <- matrix(vec, nrow = n_loci, ncol = length(idx))
        }
      }
    }
    ch$clone_founders <- founders
    handled <- c(handled, "clone_founders")
  }

  # 8. clones + families tables
  clone_col_map <- c(
    clone_family = "family_id",
    clone_side = "side",
    clone_origin = "origin",
    clone_outsider_origin = "outsider_origin",
    clone_descent_share = "descent_share",
    clone_partial = "is_partial",
    clone_outcross = "outcross_id"
  )
  req_clone_fields <- intersect(fields, names(clone_col_map))
  need_likeness <- "clone_parent_likeness" %in% fields
  if (length(req_clone_fields) || need_likeness) {
    for (f in req_clone_fields) {
      empty_v <- if (f == "clone_descent_share") numeric(0) else integer(0)
      ch[[f]] <- rep(list(empty_v), n_draws)
    }
    if (need_likeness) {
      ch$clone_parent_likeness <- rep(list(numeric(0)), n_draws)
    }
    if (marker_table_rows(marker, "clones") > 0L) {
      clones_cols <- unique(c(
        "iteration", "clone_id",
        unname(clone_col_map[req_clone_fields]),
        if (need_likeness) "family_id"
      ))
      cl <- read_window_table(run_dir, marker, "clones", columns = clones_cols)
      if (nrow(cl) > 0L) {
        w_iters <- load_iters()
        ord <- order(cl$iteration, cl$clone_id)
        cl <- cl[ord, , drop = FALSE]
        step_pos <- match(as.numeric(cl$iteration), w_iters)
        cl_groups <- split(seq_len(nrow(cl)), step_pos)

        fam_groups <- NULL
        fam_df <- NULL
        if (need_likeness && marker_table_rows(marker, "families") > 0L) {
          fam_df <- read_window_table(
            run_dir, marker, "families",
            columns = c("iteration", "family_id", "parent_likeness")
          )
          if (nrow(fam_df) > 0L) {
            f_pos <- match(as.numeric(fam_df$iteration), w_iters)
            fam_groups <- split(seq_len(nrow(fam_df)), f_pos)
          }
        }

        for (nm in names(cl_groups)) {
          t_i <- as.integer(nm)
          idx <- cl_groups[[nm]]

          if ("clone_family" %in% req_clone_fields) {
            ch$clone_family[[t_i]] <- renumber_step_families(cl$family_id[idx])
          }
          if ("clone_side" %in% req_clone_fields) {
            ch$clone_side[[t_i]] <- as.integer(cl$side[idx])
          }
          if ("clone_origin" %in% req_clone_fields) {
            ch$clone_origin[[t_i]] <- as.integer(cl$origin[idx])
          }
          if ("clone_outsider_origin" %in% req_clone_fields) {
            ch$clone_outsider_origin[[t_i]] <- as.integer(cl$outsider_origin[idx])
          }
          if ("clone_descent_share" %in% req_clone_fields) {
            ch$clone_descent_share[[t_i]] <- as.numeric(cl$descent_share[idx])
          }
          if ("clone_partial" %in% req_clone_fields) {
            ch$clone_partial[[t_i]] <- as.integer(cl$is_partial[idx])
          }
          if ("clone_outcross" %in% req_clone_fields) {
            ch$clone_outcross[[t_i]] <- as.integer(cl$outcross_id[idx])
          }
          if (need_likeness) {
            fids <- as.integer(cl$family_id[idx])
            lik <- rep(NA_real_, length(fids))
            ok <- !is.na(fids)
            f_rows <- if (!is.null(fam_groups)) fam_groups[[nm]] else NULL
            if (any(ok) && !is.null(f_rows)) {
              m <- match(fids[ok], as.integer(fam_df$family_id[f_rows]))
              lik[ok] <- as.numeric(fam_df$parent_likeness[f_rows][m])
            }
            ch$clone_parent_likeness[[t_i]] <- lik
          }
        }
      }
    }
    handled <- c(handled, req_clone_fields, if (need_likeness) "clone_parent_likeness")
  }

  # 9. allele_freqs, ancestral_freqs, latent_genotypes
  if ("allele_freqs" %in% fields) {
    af <- read_window_table(
      run_dir, marker, "allele_frequencies",
      columns = c("iteration", "population", "locus_idx", "allele_idx", "frequency")
    )
    ord <- order(af$population, af$locus_idx, af$iteration, af$allele_idx)
    af <- af[ord, , drop = FALSE]
    freqs_all <- as.numeric(af$frequency)
    offset <- 0L
    af_out <- vector("list", k_pop)
    for (k in seq_len(k_pop)) {
      loc_list <- vector("list", n_loci)
      for (l in seq_len(n_loci)) {
        a_l <- n_alleles[[l]]
        count <- a_l * n_draws
        mat <- matrix(
          freqs_all[seq.int(offset + 1L, offset + count)],
          nrow = a_l, ncol = n_draws
        )
        loc_list[[l]] <- lapply(seq_len(n_draws), function(t) mat[, t])
        offset <- offset + count
      }
      af_out[[k]] <- loc_list
    }
    ch$allele_freqs <- af_out
    handled <- c(handled, "allele_freqs")
  }

  if ("ancestral_freqs" %in% fields) {
    adf <- read_window_table(
      run_dir, marker, "ancestral_frequencies",
      columns = c("iteration", "locus_idx", "allele_idx", "frequency")
    )
    ord <- order(adf$locus_idx, adf$iteration, adf$allele_idx)
    adf <- adf[ord, , drop = FALSE]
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
    handled <- c(handled, "ancestral_freqs")
  }

  if ("latent_genotypes" %in% fields) {
    if (!isTRUE(sampler_args$record_latent_genotypes)) {
      ch$latent_genotypes <- rep(list(rep(list(list()), n_loci)), n_samples)
    } else {
      lg_out <- lapply(seq_len(n_samples), function(...) {
        lapply(seq_len(n_loci), function(...) rep(list(integer(0)), n_draws))
      })
      lg_df <- read_window_table(
        run_dir, marker, "latent_genotypes",
        columns = c("iteration", "sample_idx", "locus_idx", "alleles")
      )
      if (nrow(lg_df) > 0L) {
        w_iters <- load_iters()
        step_pos <- match(as.numeric(lg_df$iteration), w_iters)
        s_vec <- as.integer(lg_df$sample_idx)
        l_vec <- as.integer(lg_df$locus_idx)
        a_vec <- as.character(lg_df$alleles)
        uniq_bits <- unique(a_vec)
        decoded <- lapply(uniq_bits, decode_latent_bitstring)
        idx_map <- match(a_vec, uniq_bits)
        by_sample <- split(seq_len(nrow(lg_df)), s_vec)
        for (s_nm in names(by_sample)) {
          s_i <- as.integer(s_nm)
          rows_s <- by_sample[[s_nm]]
          by_locus <- split(rows_s, l_vec[rows_s])
          for (l_nm in names(by_locus)) {
            l_i <- as.integer(l_nm)
            rows_sl <- by_locus[[l_nm]]
            lg_out[[s_i]][[l_i]][step_pos[rows_sl]] <- decoded[idx_map[rows_sl]]
          }
        }
      }
      ch$latent_genotypes <- lg_out
    }
    handled <- c(handled, "latent_genotypes")
  }

  remaining <- setdiff(fields, handled)
  if (length(remaining)) {
    stop(
      "draw_blocks() does not support field(s) on a store: ",
      paste(remaining, collapse = ", "),
      call. = FALSE
    )
  }

  if (length(active_rel_fields) && !is.null(perms_chain)) {
    w_iters <- load_iters()
    ch <- apply_window_relabel(ch, w_iters, perms_chain, active_rel_fields, model)
  }

  attr(ch, "chain") <- as.integer(c_idx)
  attr(ch, "window") <- as.integer(marker$window)
  attr(ch, "n_steps") <- n_draws
  ch
}
