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

view_clones <- function(store, fields, chain_views, model, sampler_args) {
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

  n_samples <- nrow(read_run_table(store$run_dirs[[1]], "structure/samples",
                                   columns = "sample_idx"))
  loci_struct <- read_run_table(store$run_dirs[[1]], "structure/loci",
                                columns = "locus_idx")
  n_loci <- length(unique(loci_struct$locus_idx))

  for (c_idx in seq_along(store$run_dirs)) {
    run_dir <- store$run_dirs[[c_idx]]
    ch <- chain_views[[c_idx]]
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

    chain_views[[c_idx]] <- ch
  }

  list(chains = chain_views, handled = handled)
}
