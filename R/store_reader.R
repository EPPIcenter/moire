# Run store reader: open_moire_store(), closed-Window reader rule with
# stale-file guard, read_store_table(), store_data(), print.moire_store(), and
# store_fit_view() backing fit_view().

#' Open a MOIRE Parquet run store
#'
#' Opens either a multi-chain Analysis directory (containing `analysis.rds`) or
#' a single-chain Run directory (containing `manifest.json`). Reads only closed
#' Windows committed in `_closed/`.
#'
#' @export
#'
#' @param path Path to an Analysis directory or a single Run directory.
#'
#' @return An object of class `"moire_store"` that can be passed to
#'   [read_store_table()], [summarize_fit()], [check_fit()], and every
#'   `summarize_*()` function.
#'
#' @examples
#' if (requireNamespace("nanoparquet", quietly = TRUE) &&
#'     requireNamespace("jsonlite", quietly = TRUE)) {
#'   sim <- simulate_data(
#'     coi_rate = 2,
#'     num_samples = 8,
#'     epsilon_pos = 0.01,
#'     epsilon_neg = 0.1,
#'     locus_freq_alphas = list(rep(1, 4), rep(1, 4), rep(1, 4))
#'   )
#'   out_dir <- tempfile("moire_store_")
#'   run_mcmc(
#'     sim,
#'     burnin = 20,
#'     samples_per_chain = 20,
#'     pt_chains = 1L,
#'     output_dir = out_dir,
#'     window = 10L,
#'     verbose = FALSE,
#'     seed = 1
#'   )
#'   store <- open_moire_store(out_dir)
#'   print(store)
#'   head(summarize_effective_coi(store))
#'   unlink(out_dir, recursive = TRUE)
#' }
open_moire_store <- function(path) {
  require_store_packages()
  if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path)) {
    stop("`path` must be a single non-empty directory path", call. = FALSE)
  }
  if (!dir.exists(path)) {
    stop("Store directory does not exist: ", path, call. = FALSE)
  }
  norm_path <- normalizePath(path, winslash = "/", mustWork = TRUE)

  analysis_file <- file.path(norm_path, "analysis.rds")
  manifest_file <- file.path(norm_path, "manifest.json")

  if (file.exists(analysis_file)) {
    analysis <- readRDS(analysis_file)
    chain_names <- as.character(analysis$chains)
    run_dirs <- stats::setNames(
      file.path(norm_path, chain_names),
      chain_names
    )
    kind <- "analysis"
  } else if (file.exists(manifest_file)) {
    parent_analysis <- file.path(dirname(norm_path), "analysis.rds")
    analysis <- if (file.exists(parent_analysis)) readRDS(parent_analysis) else NULL
    run_dirs <- stats::setNames(norm_path, basename(norm_path))
    kind <- "run"
  } else {
    stop(
      "Not a MOIRE run store (neither `analysis.rds` nor `manifest.json` found): ",
      norm_path,
      call. = FALSE
    )
  }

  rel_init <- if (identical(kind, "analysis")) {
    init_store_relabel(norm_path, run_dirs, analysis)
  } else {
    list(pivot = NULL, relabel = NULL)
  }

  structure(
    list(
      path = norm_path,
      kind = kind,
      run_dirs = run_dirs,
      analysis = analysis,
      model = if (!is.null(analysis)) analysis$model else NULL,
      sampler_args = if (!is.null(analysis)) analysis$sampler_args else NULL,
      seed = if (!is.null(analysis)) analysis$seed else NULL,
      chain_seeds = if (!is.null(analysis)) analysis$chain_seeds else NULL,
      pivot = rel_init$pivot,
      relabel = rel_init$relabel
    ),
    class = "moire_store"
  )
}

# List closed-Window commit markers for one Run directory in integer Window
# order (never lexicographical). Ignores hidden `.in-flight` files.
closed_windows <- function(run_dir) {
  closed_dir <- file.path(run_dir, "_closed")
  if (!dir.exists(closed_dir)) {
    return(list())
  }
  files <- list.files(closed_dir, pattern = "^window-[0-9]+$", full.names = TRUE)
  if (!length(files)) {
    return(list())
  }
  markers <- lapply(files, function(f) {
    jsonlite::fromJSON(f, simplifyVector = FALSE)
  })
  ord <- order(vapply(markers, function(m) as.numeric(m$window), numeric(1)))
  markers[ord]
}

# Map a Run and table name to its closed-Window Parquet files. Enforces the
# stale-file guard: if a marker records row_count > 0 for `table` and the
# Parquet file is missing on disk, stops with an error naming the file.
table_files <- function(run_dir, table, phase = NULL, windows = NULL) {
  markers <- closed_windows(run_dir)
  if (!length(markers)) {
    return(character(0))
  }
  if (!is.null(phase)) {
    markers <- Filter(function(m) isTRUE(m$phase %in% phase), markers)
  }
  if (!is.null(windows)) {
    win_num <- as.numeric(windows)
    markers <- Filter(function(m) as.numeric(m$window) %in% win_num, markers)
  }
  files <- character(0)
  for (m in markers) {
    rc <- m$tables[[table]]
    if (!is.null(rc) && as.numeric(rc) > 0) {
      pq <- file.path(run_dir, table, store_window_parquet_name(m$window))
      if (!file.exists(pq)) {
        stop(
          sprintf(
            "Closed window %d lists %d row(s) for table '%s', but file is missing: %s",
            as.integer(m$window), as.integer(rc), table, pq
          ),
          call. = FALSE
        )
      }
      files <- c(files, pq)
    }
  }
  files
}

# Read one windowed table from a single Run directory across closed Windows.
read_run_table <- function(run_dir, table, phase = NULL, windows = NULL,
                           columns = NULL) {
  if (startsWith(table, "structure/")) {
    sub_name <- substring(table, nchar("structure/") + 1L)
    if (!endsWith(sub_name, ".parquet")) {
      sub_name <- paste0(sub_name, ".parquet")
    }
    pq <- file.path(run_dir, "structure", sub_name)
    if (!file.exists(pq)) {
      return(data.frame())
    }
    df <- nanoparquet::read_parquet(pq, col_select = columns)
    df <- as.data.frame(df, stringsAsFactors = FALSE)
    rownames(df) <- NULL
    return(df)
  }

  files <- table_files(run_dir, table, phase = phase, windows = windows)
  if (!length(files)) {
    return(data.frame())
  }
  parts <- lapply(files, function(f) {
    as.data.frame(
      nanoparquet::read_parquet(f, col_select = columns),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, parts)
  rownames(out) <- NULL
  out
}

#' Read a table from a MOIRE run store
#'
#' Reads one Trace, Block, events, or structure table over closed Windows. For
#' an Analysis store, rows from every Run are bound together with a 1-based
#' `chain` column.
#'
#' @export
#'
#' @param x A `moire_store` returned by [open_moire_store()], or a path to one.
#' @param table Table name (e.g. `"run_scalars"`, `"samples"`,
#'   `"allele_frequencies"`, `"acceptance"`, `"swaps"`, `"events"`, or
#'   `"structure/samples"`).
#' @param phase Optional character vector of phases to include (`"burn_in"`,
#'   `"sampling"`). Ignored for structure tables.
#' @param windows Optional integer vector of Window numbers to include.
#' @param columns Optional character vector of column names to read.
#'
#' @return A data frame combining the selected closed Windows (with a leading
#'   `chain` column when `x` is an Analysis store).
#'
#' @examples
#' if (requireNamespace("nanoparquet", quietly = TRUE) &&
#'     requireNamespace("jsonlite", quietly = TRUE)) {
#'   sim <- simulate_data(
#'     coi_rate = 2,
#'     num_samples = 8,
#'     epsilon_pos = 0.01,
#'     epsilon_neg = 0.1,
#'     locus_freq_alphas = list(rep(1, 4), rep(1, 4), rep(1, 4))
#'   )
#'   out_dir <- tempfile("moire_table_")
#'   store <- run_mcmc(
#'     sim,
#'     burnin = 20,
#'     samples_per_chain = 20,
#'     pt_chains = 1L,
#'     output_dir = out_dir,
#'     window = 10L,
#'     verbose = FALSE,
#'     seed = 1
#'   )
#'   head(read_store_table(store, "run_scalars", phase = "burn_in"))
#'   read_store_table(store, "events", columns = c("iteration", "phase", "type"))
#'   unlink(out_dir, recursive = TRUE)
#' }
read_store_table <- function(x, table, phase = NULL, windows = NULL,
                             columns = NULL) {
  require_store_packages()
  if (is.character(x)) {
    x <- open_moire_store(x)
  }
  if (!inherits(x, "moire_store")) {
    stop("`x` must be a `moire_store` or a path to one", call. = FALSE)
  }
  if (!is.character(table) || length(table) != 1L || is.na(table) || !nzchar(table)) {
    stop("`table` must be a single non-empty table name", call. = FALSE)
  }

  if (identical(x$kind, "run")) {
    return(read_run_table(x$run_dirs[[1]], table, phase = phase,
                          windows = windows, columns = columns))
  }

  parts <- list()
  for (i in seq_along(x$run_dirs)) {
    df <- read_run_table(x$run_dirs[[i]], table, phase = phase,
                         windows = windows, columns = columns)
    if (nrow(df) > 0L) {
      df <- cbind(
        data.frame(chain = rep(as.integer(i), nrow(df)), stringsAsFactors = FALSE),
        df
      )
      parts[[length(parts) + 1L]] <- df
    }
  }
  if (!length(parts)) {
    return(data.frame())
  }
  out <- do.call(rbind, parts)
  rownames(out) <- NULL
  out
}

# Rebuild `args$data` (`data`, `sample_ids`, `loci`, `is_missing`, and when
# present `read_counts`, `depth`) from `<run>/structure/`.
store_data <- function(x) {
  require_store_packages()
  if (is.character(x)) {
    x <- open_moire_store(x)
  }
  if (!inherits(x, "moire_store")) {
    stop("`x` must be a `moire_store` or a path to one", call. = FALSE)
  }
  run_dir <- x$run_dirs[[1]]
  struct_dir <- file.path(run_dir, "structure")

  samples_df <- as.data.frame(
    nanoparquet::read_parquet(file.path(struct_dir, "samples.parquet")),
    stringsAsFactors = FALSE
  )
  samples_df <- samples_df[order(samples_df$sample_idx), , drop = FALSE]
  sample_ids <- as.character(samples_df$sample_id)
  n_samples <- length(sample_ids)

  loci_df <- as.data.frame(
    nanoparquet::read_parquet(file.path(struct_dir, "loci.parquet")),
    stringsAsFactors = FALSE
  )
  loci_df <- loci_df[order(loci_df$locus_idx, loci_df$allele_idx), , drop = FALSE]
  first_locus_rows <- !duplicated(loci_df$locus_idx)
  loci <- as.character(loci_df$locus[first_locus_rows])
  n_loci <- length(loci)
  alleles_by_locus <- split(as.character(loci_df$allele), loci_df$locus_idx)
  n_alleles <- vapply(seq_len(n_loci), function(l) length(alleles_by_locus[[l]]), integer(1))

  obs_df <- as.data.frame(
    nanoparquet::read_parquet(file.path(struct_dir, "observations.parquet")),
    stringsAsFactors = FALSE
  )
  ord <- order(obs_df$locus_idx, obs_df$sample_idx, obs_df$allele_idx)
  obs_df <- obs_df[ord, , drop = FALSE]

  has_reads <- "reads" %in% names(obs_df)
  data_list <- vector("list", n_loci)
  read_counts <- if (has_reads) vector("list", n_loci) else NULL
  is_missing <- matrix(FALSE, nrow = n_loci, ncol = n_samples)

  present_all <- as.integer(obs_df$present)
  missing_all <- as.logical(obs_df$missing)
  reads_all <- if (has_reads) as.numeric(obs_df$reads) else NULL

  offset <- 0L
  for (l in seq_len(n_loci)) {
    a_l <- n_alleles[[l]]
    al_names <- alleles_by_locus[[l]]
    loc_data <- vector("list", n_samples)
    loc_reads <- if (has_reads) vector("list", n_samples) else NULL
    for (s in seq_len(n_samples)) {
      idx <- seq.int(offset + 1L, offset + a_l)
      v <- present_all[idx]
      names(v) <- al_names
      loc_data[[s]] <- v
      is_missing[l, s] <- isTRUE(missing_all[[offset + 1L]])
      if (has_reads) {
        loc_reads[[s]] <- reads_all[idx]
      }
      offset <- offset + a_l
    }
    data_list[[l]] <- loc_data
    if (has_reads) {
      read_counts[[l]] <- loc_reads
    }
  }

  out <- list(
    sample_ids = sample_ids,
    loci = loci,
    data = data_list,
    is_missing = is_missing
  )
  if (has_reads) {
    out$read_counts <- read_counts
  }
  depth_file <- file.path(struct_dir, "depth.parquet")
  if (file.exists(depth_file)) {
    depth_df <- as.data.frame(
      nanoparquet::read_parquet(depth_file),
      stringsAsFactors = FALSE
    )
    depth_mat <- matrix(NA_real_, nrow = n_loci, ncol = n_samples)
    depth_mat[cbind(as.integer(depth_df$locus_idx),
                    as.integer(depth_df$sample_idx))] <- as.numeric(depth_df$depth)
    out$depth <- depth_mat
  }
  out
}

# Read the decoded payload of the `burn_in_ended` event for a single Run, or
# NULL if burn-in has not closed yet.
store_burn_in_ended_payload <- function(run_dir) {
  ev <- read_run_table(run_dir, "events", columns = c("type", "payload"))
  if (!nrow(ev)) {
    return(NULL)
  }
  hits <- which(ev$type == "burn_in_ended")
  if (!length(hits)) {
    return(NULL)
  }
  jsonlite::fromJSON(ev$payload[[hits[[length(hits)]]]], simplifyVector = FALSE)
}

# Resolve `label_gibbs_interval` for a store from the first Run with a
# `burn_in_ended` event payload (NA_integer_ when fixed_labels or before any
# Run finishes burn-in).
store_label_gibbs_interval <- function(store, model) {
  if (isTRUE(model$fixed_labels)) {
    return(NA_integer_)
  }
  for (run_dir in store$run_dirs) {
    payload <- store_burn_in_ended_payload(run_dir)
    if (!is.null(payload) && !is.null(payload$label_schedule) &&
        length(payload$label_schedule)) {
      gi <- payload$label_schedule[[1]]$gibbs_interval
      return(if (is.null(gi)) NA_integer_ else as.integer(gi))
    }
  }
  NA_integer_
}

# Inspect one Run's status from markers and events only (never runs check_fit).
run_status_summary <- function(run_dir) {
  markers <- closed_windows(run_dir)
  n_win <- length(markers)
  if (n_win == 0L) {
    return(list(
      n_windows = 0L,
      last_window = NA_integer_,
      phase = "none",
      last_iteration = 0L,
      status = "empty"
    ))
  }
  last_m <- markers[[n_win]]
  status <- "in_progress"
  ev <- read_run_table(run_dir, "events", columns = c("type", "payload"))
  if (nrow(ev) > 0L) {
    ended <- which(ev$type == "run_ended")
    resumed <- which(ev$type == "run_resumed")
    last_ended <- if (length(ended)) ended[[length(ended)]] else 0L
    last_resumed <- if (length(resumed)) resumed[[length(resumed)]] else 0L
    if (last_ended > last_resumed) {
      payload <- jsonlite::fromJSON(
        ev$payload[[last_ended]],
        simplifyVector = FALSE
      )
      if (!is.null(payload$status)) {
        status <- as.character(payload$status)
      }
    }
  }
  list(
    n_windows = n_win,
    last_window = as.integer(last_m$window),
    phase = as.character(last_m$phase),
    last_iteration = as.integer(last_m$last_iteration),
    status = status
  )
}

#' Print a MOIRE run store
#'
#' Displays each chain's phase, closed Window count, last iteration, and status
#' by reading commit markers and events only (never runs [check_fit()]).
#'
#' @param x A `moire_store` returned by [open_moire_store()].
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @export
#'
#' @examples
#' if (requireNamespace("nanoparquet", quietly = TRUE) &&
#'     requireNamespace("jsonlite", quietly = TRUE)) {
#'   sim <- simulate_data(
#'     coi_rate = 2,
#'     num_samples = 8,
#'     epsilon_pos = 0.01,
#'     epsilon_neg = 0.1,
#'     locus_freq_alphas = list(rep(1, 4), rep(1, 4), rep(1, 4))
#'   )
#'   out_dir <- tempfile("moire_print_")
#'   store <- run_mcmc(
#'     sim,
#'     burnin = 20,
#'     samples_per_chain = 20,
#'     pt_chains = 1L,
#'     output_dir = out_dir,
#'     window = 10L,
#'     verbose = FALSE,
#'     seed = 1
#'   )
#'   print(store)
#'   unlink(out_dir, recursive = TRUE)
#' }
print.moire_store <- function(x, ...) {
  resumable_str <- if (is.null(x$analysis)) {
    "standalone"
  } else if (isTRUE(x$analysis$resumable)) {
    "resumable"
  } else {
    "exported"
  }
  cat(sprintf("MOIRE run store (%s, %s): %s\n", x$kind, resumable_str, x$path))
  for (nm in names(x$run_dirs)) {
    st <- run_status_summary(x$run_dirs[[nm]])
    last_str <- if (is.na(st$last_window)) "none" else as.character(st$last_window)
    cat(sprintf(
      "  %s: %s | phase=%s | windows=%d (last=%s) | iteration=%d\n",
      nm, st$status, st$phase, st$n_windows, last_str, st$last_iteration
    ))
  }
  invisible(x)
}

decode_label_schedule <- function(payload, n_pt) {
  sched_keys <- c(
    "gibbs_interval", "velocity_gibbs", "velocity_mixed",
    "switches_gibbs", "switches_mh", "cost_gibbs", "cost_mh", "cost_other"
  )
  if (is.null(payload) || is.null(payload$label_schedule)) {
    return(lapply(seq_len(n_pt), function(...) {
      stats::setNames(rep(NA_real_, length(sched_keys)), sched_keys)
    }))
  }
  lapply(payload$label_schedule, function(entry) {
    vals <- vapply(sched_keys, function(k) {
      v <- entry[[k]]
      if (is.null(v)) NA_real_ else as.numeric(v)
    }, numeric(1))
    stats::setNames(vals, sched_keys)
  })
}

# Materialise the requested chain fields from closed sampling Windows of a
# `moire_store` into a `moire_fit` view with the exact shapes documented in
# `design/fit-object.md`.
store_fit_view <- function(store, fields, model) {
  require_store_packages()
  if (is.null(store$analysis)) {
    stop(
      "Cannot build a draw view for a standalone Run store without `analysis.rds`",
      call. = FALSE
    )
  }

  store <- resolve_store_draw_chains(store)
  selected_chains <- store$draw_chains$chains

  sampler_args <- store$analysis$sampler_args
  data <- store_data(store)
  n_samples <- length(data$sample_ids)
  n_loci <- length(data$loci)
  k_pop <- as.integer(model$num_populations)
  n_pt <- length(sampler_args$pt_chains)
  n_alleles <- vapply(seq_len(n_loci), function(l) length(data$data[[l]][[1]]), integer(1))
  n_chains <- length(selected_chains)

  # Fields handled directly by the core reader (non-population, non-clone)
  sample_scalar_fields <- intersect(fields, c("coi", "eps_pos", "eps_neg"))
  need_rel <- "relatedness" %in% fields
  rel_on_disk <- need_rel && !identical(model$within_host, "independent_strains")
  sample_disk_cols <- c(sample_scalar_fields, if (rel_on_disk) "relatedness")

  need_run_scalars <- character(0)
  if ("posterior_recorded" %in% fields) {
    need_run_scalars <- c(need_run_scalars, "posterior")
  }
  if (!isTRUE(model$population_coi)) {
    if ("lam_coi" %in% fields) need_run_scalars <- c(need_run_scalars, "lam_coi")
    if ("mean_coi" %in% fields) need_run_scalars <- c(need_run_scalars, "mean_coi")
  }

  need_af <- "allele_freqs" %in% fields
  need_swaps <- any(c("swap_acceptances", "swap_barriers") %in% fields)
  need_burn_in_ev <- any(c("temp_gradient", "label_schedule") %in% fields)
  need_obs_coi <- "observed_coi" %in% fields

  # K = 1 trivial population fields if requested directly
  trivial_pop <- k_pop == 1L

  chain_views <- vector("list", n_chains)
  for (pos in seq_len(n_chains)) {
    c_idx <- selected_chains[[pos]]
    run_dir <- store$run_dirs[[c_idx]]
    ch <- list()
    n_draws <- NULL

    # Samples table fields
    if (length(sample_disk_cols)) {
      df <- read_run_table(
        run_dir, "samples", phase = "sampling",
        columns = c("iteration", "sample_idx", sample_disk_cols)
      )
      if (nrow(df) > 0L) {
        ord <- order(df$iteration, df$sample_idx)
        df <- df[ord, , drop = FALSE]
        n_draws <- nrow(df) %/% n_samples
        for (col in sample_disk_cols) {
          mat <- matrix(df[[col]], nrow = n_samples, ncol = n_draws)
          if (col == "coi") {
            ch[[col]] <- lapply(seq_len(n_samples), function(s) as.integer(mat[s, ]))
          } else {
            ch[[col]] <- lapply(seq_len(n_samples), function(s) as.numeric(mat[s, ]))
          }
        }
      } else {
        n_draws <- 0L
        for (col in sample_disk_cols) {
          empty_v <- if (col == "coi") integer(0) else numeric(0)
          ch[[col]] <- rep(list(empty_v), n_samples)
        }
      }
    }

    # run_scalars fields
    if (length(need_run_scalars)) {
      rs <- read_run_table(
        run_dir, "run_scalars", phase = "sampling",
        columns = c("iteration", need_run_scalars)
      )
      if (nrow(rs) > 0L) {
        rs <- rs[order(rs$iteration), , drop = FALSE]
        n_draws <- nrow(rs)
        if ("posterior_recorded" %in% fields) {
          ch$posterior_recorded <- as.numeric(rs$posterior)
        }
        if (!isTRUE(model$population_coi) && "lam_coi" %in% fields) {
          ch$lam_coi <- as.numeric(rs$lam_coi)
        }
        if (!isTRUE(model$population_coi) && "mean_coi" %in% fields) {
          ch$mean_coi <- as.numeric(rs$mean_coi)
        }
      } else {
        n_draws <- 0L
        if ("posterior_recorded" %in% fields) ch$posterior_recorded <- numeric(0)
        if (!isTRUE(model$population_coi) && "lam_coi" %in% fields) ch$lam_coi <- numeric(0)
        if (!isTRUE(model$population_coi) && "mean_coi" %in% fields) ch$mean_coi <- numeric(0)
      }
    }

    # Synthesize all-0 relatedness when model$within_host == "independent_strains"
    if (need_rel && !rel_on_disk) {
      if (is.null(n_draws)) {
        markers <- closed_windows(run_dir)
        samp_m <- Filter(function(m) identical(m$phase, "sampling"), markers)
        n_draws <- sum(vapply(samp_m, function(m) as.integer(m$recorded_rows), integer(1)))
      }
      ch$relatedness <- rep(list(numeric(n_draws)), n_samples)
    }

    # allele_freqs: list[K][L][n_draws] of numeric(A_l)
    if (need_af) {
      af <- read_run_table(
        run_dir, "allele_frequencies", phase = "sampling",
        columns = c("iteration", "population", "locus_idx", "allele_idx", "frequency")
      )
      if (nrow(af) > 0L) {
        ord <- order(af$population, af$locus_idx, af$iteration, af$allele_idx)
        af <- af[ord, , drop = FALSE]
        n_draws <- nrow(af) %/% (k_pop * sum(n_alleles))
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
      } else {
        n_draws <- 0L
        ch$allele_freqs <- rep(list(rep(list(list()), n_loci)), k_pop)
      }
    }

    # swaps
    if (need_swaps) {
      if (n_pt <= 1L) {
        if ("swap_acceptances" %in% fields) ch$swap_acceptances <- numeric(0)
        if ("swap_barriers" %in% fields) ch$swap_barriers <- numeric(0)
      } else {
        n_pairs <- n_pt - 1L
        if ("swap_acceptances" %in% fields) {
          sw_samp <- read_run_table(
            run_dir, "swaps", phase = "sampling",
            columns = c("temperature_pair", "accepted")
          )
          acc <- numeric(n_pairs)
          if (nrow(sw_samp) > 0L) {
            for (p in seq.int(0L, n_pairs - 1L)) {
              hits <- sw_samp$temperature_pair == p
              if (any(hits)) {
                acc[[p + 1L]] <- sum(as.numeric(sw_samp$accepted[hits]), na.rm = TRUE)
              }
            }
          }
          ch$swap_acceptances <- acc
        }
        if ("swap_barriers" %in% fields) {
          sw_all <- read_run_table(
            run_dir, "swaps",
            columns = c("window", "temperature_pair", "barrier")
          )
          bar <- rep(NaN, n_pairs)
          if (nrow(sw_all) > 0L) {
            sw_all <- sw_all[order(sw_all$window), , drop = FALSE]
            for (p in seq.int(0L, n_pairs - 1L)) {
              vals <- as.numeric(sw_all$barrier[sw_all$temperature_pair == p])
              vals <- vals[is.finite(vals)]
              if (length(vals)) {
                bar[[p + 1L]] <- vals[[length(vals)]]
              }
            }
          }
          ch$swap_barriers <- bar
        }
      }
    }

    # temp_gradient & label_schedule from burn_in_ended event
    if (need_burn_in_ev) {
      payload <- store_burn_in_ended_payload(run_dir)
      if ("temp_gradient" %in% fields) {
        if (!is.null(payload) && !is.null(payload$temperatures)) {
          ch$temp_gradient <- as.numeric(unlist(payload$temperatures))
        } else {
          ch$temp_gradient <- as.numeric(sampler_args$pt_chains)
        }
      }
      if ("label_schedule" %in% fields) {
        ch$label_schedule <- decode_label_schedule(payload, n_pt)
      }
    }

    if (need_obs_coi) {
      samp_struct <- read_run_table(
        run_dir, "structure/samples",
        columns = c("sample_idx", "observed_coi")
      )
      samp_struct <- samp_struct[order(samp_struct$sample_idx), , drop = FALSE]
      ch$observed_coi <- as.integer(samp_struct$observed_coi)
    }

    # Trivial K = 1 population fields
    if (trivial_pop) {
      if (any(c("population_labels", "population_membership", "population_weights") %in% fields)) {
        if (is.null(n_draws)) {
          markers <- closed_windows(run_dir)
          samp_m <- Filter(function(m) identical(m$phase, "sampling"), markers)
          n_draws <- sum(vapply(samp_m, function(m) as.integer(m$recorded_rows), integer(1)))
        }
        if ("population_labels" %in% fields) {
          ch$population_labels <- rep(list(rep(1L, n_draws)), n_samples)
        }
        if ("population_membership" %in% fields) {
          ch$population_membership <- rep(list(rep(list(1), n_draws)), n_samples)
        }
        if ("population_weights" %in% fields) {
          ch$population_weights <- rep(list(1), n_draws)
        }
      }
    }

    chain_views[[pos]] <- ch
  }

  handled <- unique(c(
    sample_scalar_fields,
    if (need_rel) "relatedness",
    if ("posterior_recorded" %in% fields) "posterior_recorded",
    if (!isTRUE(model$population_coi)) intersect(fields, c("lam_coi", "mean_coi")),
    if (need_af) "allele_freqs",
    intersect(fields, c("swap_acceptances", "swap_barriers",
                        "temp_gradient", "label_schedule", "observed_coi")),
    if (trivial_pop) intersect(fields, c("population_labels",
                                         "population_membership",
                                         "population_weights"))
  ))

  remaining <- setdiff(fields, handled)
  if (length(remaining)) {
    pop_res <- view_populations(store, remaining, chain_views, model, sampler_args,
                                selected_chains = selected_chains)
    chain_views <- pop_res$chains
    handled <- union(handled, pop_res$handled)
    remaining <- setdiff(fields, handled)
  }
  if (length(remaining)) {
    clone_res <- view_clones(store, remaining, chain_views, model, sampler_args,
                             selected_chains = selected_chains)
    chain_views <- clone_res$chains
    handled <- union(handled, clone_res$handled)
    remaining <- setdiff(fields, handled)
  }
  if (length(remaining)) {
    stop(
      "Store draw view does not yet serve field(s): ",
      paste(remaining, collapse = ", "),
      call. = FALSE
    )
  }

  rel_res <- apply_store_relabel(store, fields, chain_views, model,
                                 selected_chains = selected_chains)
  chain_views <- rel_res$chains

  call_args <- c(list(data = data), store$analysis$call_args)
  chain_seeds <- if (!is.null(store$analysis$chain_seeds)) {
    store$analysis$chain_seeds[selected_chains]
  } else {
    NULL
  }
  fit_out <- new_moire_fit(
    chains = chain_views,
    args = call_args,
    model = model,
    sampler_args = sampler_args,
    seed = store$analysis$seed,
    chain_seeds = chain_seeds
  )
  if (!is.null(rel_res$pivot)) {
    fit_out$pivot <- rel_res$pivot
  }
  attr(fit_out, "chain_ids") <- as.integer(selected_chains)
  fit_out
}
