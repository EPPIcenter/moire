# Summary cache under `<analysis>/summaries/`: write_summaries(),
# read_summaries(), print.moire_summaries(), closed-Window snapshot pin, and
# generic atomic data-frame Parquet writer.

# Format version written to and validated in `summaries.json`.
SUMMARY_CACHE_FORMAT_VERSION <- 1L

# Package-level snapshot pin mapping normalized Run directory paths to their
# maximum visible Window index (-1L when a Run has zero closed Windows).
# Consulted by `closed_windows()` only when non-empty.
store_window_pin_env <- new.env(parent = emptyenv())

# Package-level monotonic integer counter for per-write cache file tokens
# (`<utc>-<pid>-<seq>`), ensuring same-second writes never collide without
# touching `.Random.seed`.
summary_token_state <- new.env(parent = emptyenv())
summary_token_state$seq <- 0L

next_summary_token <- function() {
  summary_token_state$seq <- summary_token_state$seq + 1L
  stamp <- format(Sys.time(), "%Y%m%dT%H%M%SZ", tz = "UTC")
  sprintf("%s-%d-%d", stamp, Sys.getpid(), summary_token_state$seq)
}

summaries_dir_path <- function(store_path) {
  file.path(store_path, "summaries")
}

store_run_names <- function(run_dirs) {
  nms <- names(run_dirs)
  if (is.null(nms)) basename(unname(run_dirs)) else nms
}

# Pin every Run in `run_dirs` to its current last closed Window (or -1L when
# none have closed so a Window 0 closing mid-call is excluded). Returns the
# pinned Window map and a restore callback for `on.exit()`.
pin_store_windows <- function(run_dirs) {
  run_names <- store_run_names(run_dirs)
  norm_dirs <- vapply(
    unname(run_dirs),
    function(d) normalizePath(d, winslash = "/", mustWork = FALSE),
    character(1)
  )
  prev_exists <- vapply(
    norm_dirs,
    function(d) exists(d, envir = store_window_pin_env, inherits = FALSE),
    logical(1)
  )
  prev_vals <- lapply(seq_along(norm_dirs), function(i) {
    if (prev_exists[[i]]) {
      get(norm_dirs[[i]], envir = store_window_pin_env, inherits = FALSE)
    } else {
      NULL
    }
  })

  # Compute every Run's maximum Window before mutating `store_window_pin_env`
  # so a read error leaves no half-installed pins.
  pinned <- integer(length(run_dirs))
  names(pinned) <- run_names
  for (i in seq_along(run_dirs)) {
    markers <- closed_windows(run_dirs[[i]])
    pinned[[i]] <- if (length(markers)) {
      as.integer(max(vapply(markers, function(m) as.numeric(m$window), numeric(1))))
    } else {
      -1L
    }
  }

  for (i in seq_along(norm_dirs)) {
    assign(norm_dirs[[i]], pinned[[i]], envir = store_window_pin_env)
  }

  restore <- function() {
    for (i in seq_along(norm_dirs)) {
      d <- norm_dirs[[i]]
      if (prev_exists[[i]]) {
        assign(d, prev_vals[[i]], envir = store_window_pin_env)
      } else if (exists(d, envir = store_window_pin_env, inherits = FALSE)) {
        rm(list = d, envir = store_window_pin_env)
      }
    }
  }

  list(pinned = pinned, restore = restore)
}

# Map each Run name to its last closed Window of any Phase, or NULL when none.
store_through_window <- function(run_dirs) {
  run_names <- store_run_names(run_dirs)
  out <- vector("list", length(run_dirs))
  names(out) <- run_names
  for (i in seq_along(run_dirs)) {
    markers <- closed_windows(run_dirs[[i]])
    if (length(markers)) {
      out[[i]] <- as.integer(max(vapply(
        markers, function(m) as.numeric(m$window), numeric(1)
      )))
    }
  }
  out
}

# Map each Run name to its last closed sampling Window, or NULL when none
# (keeping every Run's key in the list so JSON records `"chain-02": null`).
store_sampling_window_map <- function(run_dirs) {
  run_names <- store_run_names(run_dirs)
  out <- vector("list", length(run_dirs))
  names(out) <- run_names
  for (i in seq_along(run_dirs)) {
    markers <- closed_windows(run_dirs[[i]])
    samp_m <- Filter(function(m) identical(m$phase, "sampling"), markers)
    if (length(samp_m)) {
      out[[i]] <- as.integer(max(vapply(
        samp_m, function(m) as.numeric(m$window), numeric(1)
      )))
    }
  }
  out
}

pinned_to_through_window <- function(pinned) {
  out <- vector("list", length(pinned))
  names(out) <- names(pinned)
  for (i in seq_along(pinned)) {
    if (pinned[[i]] >= 0L) {
      out[[i]] <- as.integer(pinned[[i]])
    }
  }
  out
}

normalize_window_map <- function(x) {
  if (is.null(x) || !length(x)) {
    return(structure(list(), names = character(0)))
  }
  out <- lapply(x, function(v) {
    if (is.null(v)) NULL else as.integer(v)
  })
  names(out) <- names(x)
  out
}

through_window_differs <- function(saved_tw, current_tw) {
  if (!is.list(saved_tw) || !is.list(current_tw)) {
    return(TRUE)
  }
  s_names <- names(saved_tw)
  c_names <- names(current_tw)
  if (length(s_names) != length(c_names) || !setequal(s_names, c_names)) {
    return(TRUE)
  }
  for (nm in c_names) {
    sav <- saved_tw[[nm]]
    cur <- current_tw[[nm]]
    if (is.null(sav) && is.null(cur)) {
      next
    }
    if (is.null(sav) || is.null(cur)) {
      return(TRUE)
    }
    if (!identical(as.integer(sav), as.integer(cur))) {
      return(TRUE)
    }
  }
  FALSE
}

format_window_map <- function(tw) {
  if (!length(tw)) {
    return("none")
  }
  parts <- vapply(names(tw), function(nm) {
    val <- tw[[nm]]
    sprintf("%s=%s", nm, if (is.null(val)) "none" else as.character(val))
  }, character(1))
  paste(parts, collapse = ", ")
}

summary_column_type <- function(col, col_name, table_name) {
  if (is.object(col)) {
    stop(
      sprintf(
        "Internal error: unsupported column class (%s) for '%s' in summary table '%s'",
        paste(class(col), collapse = "/"), col_name, table_name
      ),
      call. = FALSE
    )
  }
  tp <- typeof(col)
  if (!(tp %in% c("integer", "double", "character", "logical"))) {
    stop(
      sprintf(
        "Internal error: unsupported column type '%s' for '%s' in summary table '%s'",
        tp, col_name, table_name
      ),
      call. = FALSE
    )
  }
  tp
}

summary_table_columns <- function(df, table_name) {
  nms <- names(df)
  if (!length(nms)) {
    return(structure(list(), names = character(0)))
  }
  out <- vector("list", length(nms))
  names(out) <- nms
  for (nm in nms) {
    out[[nm]] <- summary_column_type(df[[nm]], nm, table_name)
  }
  out
}

summary_parquet_type <- function(r_type) {
  switch(
    r_type,
    integer = PARQUET_INT32,
    double = PARQUET_DOUBLE,
    character = PARQUET_STRING,
    logical = PARQUET_BOOLEAN,
    stop("Internal error: unknown summary column type: ", r_type, call. = FALSE)
  )
}

coerce_summary_column <- function(col, r_type) {
  out <- switch(
    r_type,
    integer = as.integer(col),
    double = as.numeric(col),
    character = as.character(col),
    logical = as.logical(col),
    stop("Unknown summary column type in manifest: ", r_type, call. = FALSE)
  )
  names(out) <- NULL
  out
}

normalize_summary_df <- function(df, col_types = NULL) {
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  if (!is.null(col_types)) {
    col_names <- names(col_types)
    missing <- setdiff(col_names, names(df))
    if (length(missing)) {
      stop(
        "Summary cache Parquet file is missing column(s): ",
        paste(missing, collapse = ", "),
        call. = FALSE
      )
    }
    df <- df[col_names]
    for (nm in col_names) {
      df[[nm]] <- coerce_summary_column(df[[nm]], col_types[[nm]])
    }
  } else {
    for (nm in names(df)) {
      if (!is.null(names(df[[nm]]))) {
        names(df[[nm]]) <- NULL
      }
    }
  }
  rownames(df) <- NULL
  df
}

empty_summary_df <- function(col_types) {
  if (!length(col_types)) {
    df <- data.frame()
    rownames(df) <- NULL
    return(df)
  }
  cols <- lapply(col_types, function(tp) {
    switch(
      tp,
      integer = integer(0),
      double = numeric(0),
      character = character(0),
      logical = logical(0),
      stop("Unknown summary column type in manifest: ", tp, call. = FALSE)
    )
  })
  df <- as.data.frame(cols, stringsAsFactors = FALSE)
  rownames(df) <- NULL
  df
}

# Generic atomic data-frame writer for summary cache tables: maps R integer,
# double, character, logical to INT32, DOUBLE, STRING, BOOLEAN and writes zstd
# level 3 via write_atomic(). Any other column class or type is an internal
# error.
write_summary_parquet_atomic <- function(path, df, table_name, col_types = NULL) {
  if (is.null(col_types)) {
    col_types <- summary_table_columns(df, table_name)
  }
  pq_cols <- lapply(col_types, summary_parquet_type)
  write_parquet_atomic(path, df, list(columns = pq_cols))
}

validate_summary_cache_args <- function(lower_quantile, upper_quantile,
                                        merge_chains, threshold,
                                        min_shared_descent) {
  one_num <- function(val, name) {
    if (!is.numeric(val) || length(val) != 1L || !is.finite(val)) {
      stop(sprintf("`%s` must be a single finite number", name), call. = FALSE)
    }
    as.numeric(val)
  }
  lower_quantile <- one_num(lower_quantile, "lower_quantile")
  upper_quantile <- one_num(upper_quantile, "upper_quantile")
  if (lower_quantile < 0 || upper_quantile > 1 || lower_quantile >= upper_quantile) {
    stop(
      "`lower_quantile` and `upper_quantile` must satisfy 0 <= lower < upper <= 1",
      call. = FALSE
    )
  }
  if (!is.logical(merge_chains) || length(merge_chains) != 1L || is.na(merge_chains)) {
    stop("`merge_chains` must be a single logical value", call. = FALSE)
  }
  threshold <- one_num(threshold, "threshold")
  if (threshold < 0 || threshold > 1) {
    stop("`threshold` must be a single number in [0, 1]", call. = FALSE)
  }
  require_shared_descent(min_shared_descent)
  list(
    lower_quantile = lower_quantile,
    upper_quantile = upper_quantile,
    merge_chains = as.logical(merge_chains),
    threshold = threshold,
    min_shared_descent = as.numeric(min_shared_descent)
  )
}

summary_manifest_for_json <- function(meta) {
  out <- meta
  if (!is.null(out$pivot)) {
    # Box as a JSON array even when length 1 under auto_unbox = TRUE.
    out$pivot <- I(as.integer(out$pivot))
  }
  out
}

read_summaries_manifest <- function(sum_dir) {
  manifest_path <- file.path(sum_dir, "summaries.json")
  if (!file.exists(manifest_path)) {
    stop(
      sprintf("No summary cache found in %s; run write_summaries() first.", sum_dir),
      call. = FALSE
    )
  }
  j <- jsonlite::fromJSON(manifest_path, simplifyVector = FALSE)
  fv <- j$format_version
  if (is.null(fv) || length(fv) != 1L || !is.numeric(fv) ||
      !identical(as.integer(fv), SUMMARY_CACHE_FORMAT_VERSION)) {
    got <- if (is.null(fv)) "missing" else as.character(fv[[1L]])
    stop(
      sprintf(
        "Unsupported summary cache format_version (%s); expected %d.",
        got, SUMMARY_CACHE_FORMAT_VERSION
      ),
      call. = FALSE
    )
  }

  p <- j$parameters
  params <- list(
    lower_quantile = as.numeric(p$lower_quantile),
    upper_quantile = as.numeric(p$upper_quantile),
    merge_chains = as.logical(p$merge_chains),
    threshold = as.numeric(p$threshold),
    min_shared_descent = as.numeric(p$min_shared_descent)
  )

  pivot <- if (is.null(j$pivot)) {
    NULL
  } else {
    as.integer(unlist(j$pivot, use.names = FALSE))
  }

  raw_tables <- j$tables
  tables <- vector("list", length(raw_tables))
  names(tables) <- names(raw_tables)
  for (nm in names(raw_tables)) {
    entry <- raw_tables[[nm]]
    cols <- entry$columns
    norm_cols <- if (length(cols)) {
      stats::setNames(lapply(cols, as.character), names(cols))
    } else {
      structure(list(), names = character(0))
    }
    tables[[nm]] <- list(
      file = if (is.null(entry$file)) NULL else as.character(entry$file),
      rows = as.integer(entry$rows),
      columns = norm_cols
    )
  }

  list(
    format_version = as.integer(fv),
    written_at = as.character(j$written_at),
    engine_version = as.character(j$engine_version),
    computed_with = as.character(j$computed_with),
    through_window = normalize_window_map(j$through_window),
    sampling_through_window = normalize_window_map(j$sampling_through_window),
    parameters = params,
    pivot = pivot,
    tables = tables
  )
}

# Read every table listed by `meta$tables` from `sum_dir`.
#
# Concurrency / generation isolation: `write_summaries()` writes every Parquet
# file under a fresh per-write token, commits `summaries.json` atomically, and
# only then deletes Parquet files belonging to older tokens. Because a reader
# opens exclusively the exact token-named files recorded in the manifest it
# read, a rewrite completing between reading `summaries.json` and opening a
# Parquet file results in a missing-file error rather than silently mixing
# tables from two generations.
read_summaries_tables <- function(sum_dir, meta) {
  out <- vector("list", length(meta$tables))
  names(out) <- names(meta$tables)
  for (nm in names(meta$tables)) {
    entry <- meta$tables[[nm]]
    if (is.null(entry$file)) {
      out[[nm]] <- empty_summary_df(entry$columns)
    } else {
      pq_path <- file.path(sum_dir, entry$file)
      if (!file.exists(pq_path)) {
        stop(
          sprintf(
            "Summary cache table '%s' references missing file: %s",
            nm, pq_path
          ),
          call. = FALSE
        )
      }
      raw <- nanoparquet::read_parquet(pq_path)
      out[[nm]] <- normalize_summary_df(raw, entry$columns)
    }
  }
  out
}

new_moire_summaries <- function(fit, shared_clones, runs, acceptance, swaps,
                                meta, persisted, stale = FALSE) {
  structure(
    list(
      fit = fit,
      shared_clones = shared_clones,
      runs = runs,
      acceptance = acceptance,
      swaps = swaps,
      meta = meta
    ),
    persisted = isTRUE(persisted),
    stale = isTRUE(stale),
    class = "moire_summaries"
  )
}

#' Write a summary cache for a MOIRE run store
#'
#' Computes the sample and parameter tables ([summarize_fit()]), the
#' shared-clone tables ([summarize_shared_clones()] when clone sharing is
#' active), and the Run, acceptance, and swap diagnostics ([summarize_runs()],
#' [summarize_acceptance()], [summarize_swaps()]) over one pinned snapshot of
#' closed Windows. For an Analysis store, persists the tables as zstd Parquet
#' files under `<analysis>/summaries/` with an atomic `summaries.json`
#' manifest.
#'
#' @details Before computing any table, `write_summaries()` pins every Run in
#'   the store to its current last closed Window (clearing the pin on exit,
#'   even on error), so every table, any population relabelling, and the
#'   recorded `through_window` agree even while Runs continue closing Windows.
#'
#'   Only Analysis stores persist to disk. On a single-Run handle, tables are
#'   computed and returned in memory with `attr(, "persisted") = FALSE`. If an
#'   Analysis directory cannot be written (for example, on a read-only share),
#'   `write_summaries()` warns and returns the tables in memory.
#'
#' @export
#'
#' @param x A `moire_store` returned by [open_moire_store()], or a path to one
#'   (for `print()`, a `moire_summaries` object).
#' @param lower_quantile,upper_quantile Posterior interval quantiles passed to
#'   [summarize_fit()].
#' @param merge_chains Logical; pool chains (`TRUE`, default) or keep per-chain
#'   rows (`FALSE`) in [summarize_fit()] and [summarize_shared_clones()].
#' @param threshold Posterior probability threshold passed to
#'   [summarize_shared_clones()].
#' @param min_shared_descent Shared-descent threshold passed to
#'   [summarize_shared_clones()].
#'
#' @return Invisibly, an object of class `"moire_summaries"` with elements:
#'   - `fit`: list of `samples` and `parameters` data frames.
#'   - `shared_clones`: list of shared-clone data frames when clone sharing is
#'     active, otherwise `NULL`.
#'   - `runs`: data frame from [summarize_runs()].
#'   - `acceptance`: data frame from
#'     `summarize_acceptance(phase = "all", by_chain = TRUE)`.
#'   - `swaps`: data frame from
#'     `summarize_swaps(phase = "all", by_chain = TRUE)` when `pt_chains > 1`,
#'     otherwise `NULL`.
#'   - `meta`: manifest metadata (`format_version`, `written_at`,
#'     `engine_version`, `computed_with`, `through_window`,
#'     `sampling_through_window`, `parameters`, `pivot`, `tables`).
#'
#'   Attributes `persisted` (logical) and `stale` (`FALSE`) indicate whether
#'   the cache was written to disk and whether it is stale.
#'
#' @seealso [read_summaries()]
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
#'   out_dir <- tempfile("moire_cache_")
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
#'   write_summaries(store)
#'   cached <- read_summaries(store)
#'   print(cached)
#'   unlink(out_dir, recursive = TRUE)
#' }
write_summaries <- function(x,
                            lower_quantile = 0.025,
                            upper_quantile = 0.975,
                            merge_chains = TRUE,
                            threshold = 0.5,
                            min_shared_descent = 0.3) {
  store <- resolve_store_diagnostic_input(x, "write_summaries")
  params <- validate_summary_cache_args(
    lower_quantile = lower_quantile,
    upper_quantile = upper_quantile,
    merge_chains = merge_chains,
    threshold = threshold,
    min_shared_descent = min_shared_descent
  )

  # Pin every Run to its current last closed Window for the full call so all
  # summaries, relabelling, and manifest metadata cover one snapshot.
  pin <- pin_store_windows(store$run_dirs)
  on.exit(pin$restore(), add = TRUE)

  model <- fit_model(store)

  # Resolve sampling draw chains before creating `<analysis>/summaries/` so a
  # 0-sampling-draw store errors cleanly without leaving an empty directory.
  store$draw_chains <- NULL
  store <- resolve_store_draw_chains(store)
  store <- ensure_relabeled(store)

  fit_res <- summarize_fit(
    store,
    lower_quantile = params$lower_quantile,
    upper_quantile = params$upper_quantile,
    merge_chains = params$merge_chains
  )
  fit_tbls <- list(
    samples = normalize_summary_df(fit_res$samples),
    parameters = normalize_summary_df(fit_res$parameters)
  )

  sc_tbls <- if (isTRUE(model$clone_sharing)) {
    sc_raw <- summarize_shared_clones(
      store,
      merge_chains = params$merge_chains,
      threshold = params$threshold,
      min_shared_descent = params$min_shared_descent
    )
    lapply(sc_raw, normalize_summary_df)
  } else {
    NULL
  }

  runs_tbl <- normalize_summary_df(summarize_runs(store))
  acc_tbl <- normalize_summary_df(
    summarize_acceptance(store, phase = "all", by_chain = TRUE, per_window = FALSE)
  )

  has_pt <- !is.null(store$sampler_args) &&
    length(store$sampler_args$pt_chains) > 1L
  swaps_tbl <- if (has_pt) {
    normalize_summary_df(
      summarize_swaps(store, phase = "all", by_chain = TRUE, per_window = FALSE)
    )
  } else {
    NULL
  }

  through_window <- pinned_to_through_window(pin$pinned)
  sampling_through_window <- store_sampling_window_map(store$run_dirs)

  flat_tables <- list(
    fit_samples = fit_tbls$samples,
    fit_parameters = fit_tbls$parameters
  )
  if (!is.null(sc_tbls)) {
    for (nm in names(sc_tbls)) {
      flat_tables[[paste0("shared_clones_", nm)]] <- sc_tbls[[nm]]
    }
  }
  flat_tables$runs <- runs_tbl
  flat_tables$acceptance <- acc_tbl
  if (!is.null(swaps_tbl)) {
    flat_tables$swaps <- swaps_tbl
  }

  # Validate all column types upfront before attempting any disk writes.
  col_types_map <- lapply(names(flat_tables), function(nm) {
    summary_table_columns(flat_tables[[nm]], nm)
  })
  names(col_types_map) <- names(flat_tables)

  is_analysis <- identical(store$kind, "analysis")
  token <- if (is_analysis) next_summary_token() else NULL

  table_entries <- vector("list", length(flat_tables))
  names(table_entries) <- names(flat_tables)
  for (nm in names(flat_tables)) {
    n_rows <- as.integer(nrow(flat_tables[[nm]]))
    file_name <- if (is_analysis && n_rows > 0L) {
      paste0(nm, ".", token, ".parquet")
    } else {
      NULL
    }
    table_entries[[nm]] <- list(
      file = file_name,
      rows = n_rows,
      columns = col_types_map[[nm]]
    )
  }

  meta <- list(
    format_version = SUMMARY_CACHE_FORMAT_VERSION,
    written_at = store_utc_timestamp(),
    engine_version = store_engine_version(),
    computed_with = "r",
    through_window = through_window,
    sampling_through_window = sampling_through_window,
    parameters = params,
    pivot = if (is.null(store$pivot)) NULL else as.integer(store$pivot),
    tables = table_entries
  )

  persisted <- FALSE
  if (is_analysis) {
    sum_dir <- summaries_dir_path(store$path)
    written_paths <- character(0)
    manifest_committed <- FALSE
    persisted <- tryCatch({
      store_dir_create(sum_dir)
      for (nm in names(flat_tables)) {
        entry <- table_entries[[nm]]
        if (!is.null(entry$file)) {
          pq_path <- file.path(sum_dir, entry$file)
          write_summary_parquet_atomic(
            pq_path, flat_tables[[nm]], nm, col_types = entry$columns
          )
          written_paths <- c(written_paths, pq_path)
        }
      }
      write_json_atomic(
        file.path(sum_dir, "summaries.json"),
        summary_manifest_for_json(meta),
        pretty = TRUE
      )
      manifest_committed <- TRUE

      keep_files <- unlist(
        Filter(Negate(is.null), lapply(table_entries, `[[`, "file")),
        use.names = FALSE
      )
      existing_pq <- list.files(sum_dir, pattern = "\\.parquet$", full.names = FALSE)
      stale_pq <- setdiff(existing_pq, keep_files)
      if (length(stale_pq)) {
        unlink(file.path(sum_dir, stale_pq))
        fsync_path(sum_dir)
      }
      TRUE
    }, error = function(e) {
      if (!manifest_committed && length(written_paths)) {
        unlink(written_paths)
      }
      warning(
        sprintf(
          "Could not persist summaries to %s (%s); returning them in memory.",
          sum_dir, conditionMessage(e)
        ),
        call. = FALSE
      )
      FALSE
    })

    if (!persisted) {
      for (nm in names(meta$tables)) {
        meta$tables[[nm]]$file <- NULL
      }
    }
  }

  invisible(new_moire_summaries(
    fit = fit_tbls,
    shared_clones = sc_tbls,
    runs = runs_tbl,
    acceptance = acc_tbl,
    swaps = swaps_tbl,
    meta = meta,
    persisted = persisted,
    stale = FALSE
  ))
}

#' Read a cached summary from a MOIRE run store
#'
#' Reads the tables and manifest written by [write_summaries()] under
#' `<analysis>/summaries/`, checking whether any Run's last closed Window has
#' changed since the cache was written.
#'
#' @export
#'
#' @param x A `moire_store` returned by [open_moire_store()], or a path to an
#'   Analysis directory.
#' @param stale Action when any Run's last closed Window differs from the
#'   cached `through_window`: `"warn"` (default) warns and returns the cached
#'   tables with `attr(, "stale") = TRUE`; `"error"` stops with an error;
#'   `"refresh"` recomputes and rewrites the cache with the cached parameters.
#'
#' @return An object of class `"moire_summaries"` matching the structure
#'   returned by [write_summaries()], with `attr(, "stale")` indicating whether
#'   the returned cache is behind the store's closed Windows.
#'
#' @seealso [write_summaries()]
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
#'   out_dir <- tempfile("moire_read_cache_")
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
#'   write_summaries(store)
#'   cached <- read_summaries(store)
#'   head(cached$fit$samples)
#'   unlink(out_dir, recursive = TRUE)
#' }
read_summaries <- function(x, stale = c("warn", "error", "refresh")) {
  store <- resolve_store_diagnostic_input(x, "read_summaries")
  stale <- match.arg(stale)

  if (!identical(store$kind, "analysis")) {
    stop(
      "read_summaries() requires an Analysis store; single-Run stores do not persist a summary cache.",
      call. = FALSE
    )
  }

  sum_dir <- summaries_dir_path(store$path)
  meta <- read_summaries_manifest(sum_dir)

  current_tw <- store_through_window(store$run_dirs)
  is_stale <- through_window_differs(meta$through_window, current_tw)

  if (is_stale) {
    detail <- sprintf(
      "cached: %s; current: %s",
      format_window_map(meta$through_window),
      format_window_map(current_tw)
    )
    if (identical(stale, "error")) {
      stop(
        sprintf(
          "Summary cache in %s is stale (%s); run write_summaries() or read_summaries(stale = \"refresh\").",
          sum_dir, detail
        ),
        call. = FALSE
      )
    }
    if (identical(stale, "refresh")) {
      p <- meta$parameters
      res <- write_summaries(
        store,
        lower_quantile = p$lower_quantile,
        upper_quantile = p$upper_quantile,
        merge_chains = p$merge_chains,
        threshold = p$threshold,
        min_shared_descent = p$min_shared_descent
      )
      return(res)
    }
    warning(
      sprintf(
        "Summary cache in %s is stale (%s); pass stale = \"refresh\" or rerun write_summaries() to update.",
        sum_dir, detail
      ),
      call. = FALSE
    )
  }

  tbls <- read_summaries_tables(sum_dir, meta)

  fit_tbls <- list(
    samples = tbls[["fit_samples"]],
    parameters = tbls[["fit_parameters"]]
  )
  sc_keys <- names(tbls)[startsWith(names(tbls), "shared_clones_")]
  sc_tbls <- if (length(sc_keys)) {
    stats::setNames(
      tbls[sc_keys],
      substring(sc_keys, nchar("shared_clones_") + 1L)
    )
  } else {
    NULL
  }
  swaps_tbl <- if ("swaps" %in% names(tbls)) tbls[["swaps"]] else NULL

  new_moire_summaries(
    fit = fit_tbls,
    shared_clones = sc_tbls,
    runs = tbls[["runs"]],
    acceptance = tbls[["acceptance"]],
    swaps = swaps_tbl,
    meta = meta,
    persisted = TRUE,
    stale = is_stale
  )
}

#' @param ... Ignored.
#' @rdname write_summaries
#' @export
print.moire_summaries <- function(x, ...) {
  meta <- x$meta
  p <- meta$parameters
  state_parts <- c(
    if (isTRUE(attr(x, "stale"))) "stale" else "fresh",
    if (isFALSE(attr(x, "persisted"))) "in-memory"
  )
  param_str <- sprintf(
    "quantiles=[%g, %g], merge_chains=%s",
    p$lower_quantile, p$upper_quantile, p$merge_chains
  )
  if (!is.null(x$shared_clones)) {
    param_str <- paste0(
      param_str,
      sprintf(", threshold=%g, min_shared_descent=%g",
              p$threshold, p$min_shared_descent)
    )
  }
  cat(sprintf(
    "MOIRE summary cache (written %s | windows: %s | %s | %s)\n",
    meta$written_at,
    format_window_map(meta$through_window),
    param_str,
    paste(state_parts, collapse = ", ")
  ))
  cat(sprintf("  fit$samples: %d rows\n", nrow(x$fit$samples)))
  cat(sprintf("  fit$parameters: %d rows\n", nrow(x$fit$parameters)))
  if (!is.null(x$shared_clones)) {
    for (nm in names(x$shared_clones)) {
      cat(sprintf("  shared_clones$%s: %d rows\n", nm, nrow(x$shared_clones[[nm]])))
    }
  }
  cat(sprintf("  runs: %d rows\n", nrow(x$runs)))
  cat(sprintf("  acceptance: %d rows\n", nrow(x$acceptance)))
  if (!is.null(x$swaps)) {
    cat(sprintf("  swaps: %d rows\n", nrow(x$swaps)))
  }
  invisible(x)
}
