# Durable, atomic store writer. Every Parquet, JSON and RDS file goes through
# write_atomic() (hidden in-flight sibling -> fsync -> rename -> fsync parent),
# and every Parquet file uses nanoparquet with zstd level 3.

# Zstd compression level used for every Parquet file in the store
# (design/specs/store-layout.md, section 2).
STORE_PARQUET_ZSTD_LEVEL <- 3L

# Format version written to analysis.rds, analysis.json, and manifest.json.
STORE_FORMAT_VERSION <- 1L

# Default Window size in sweeps when the caller omits `window`
# (smallest multiple of `thin` at or above 250).
STORE_DEFAULT_WINDOW_TARGET <- 250L

require_store_packages <- function() {
  needed <- c("nanoparquet", "jsonlite")
  missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop(
      "Parquet run stores require the `nanoparquet` and `jsonlite` packages ",
      "(missing: ", paste(missing, collapse = ", "), "). ",
      "Install them with: install.packages(c(\"nanoparquet\", \"jsonlite\"))",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

store_default_window <- function(thin) {
  thin <- max(1L, as.integer(thin))
  as.integer(ceiling(STORE_DEFAULT_WINDOW_TARGET / thin) * thin)
}

validate_store_window <- function(window, thin) {
  thin <- max(1L, as.integer(thin))
  if (is.null(window)) {
    return(store_default_window(thin))
  }
  if (!is.numeric(window) || length(window) != 1L || !is.finite(window) ||
      window < 1 || window != round(window) || window > .Machine$integer.max) {
    stop("`window` must be a single positive integer", call. = FALSE)
  }
  window <- as.integer(window)
  if (window %% thin != 0L) {
    stop(
      sprintf("`window` (%d) must be a positive multiple of `thin` (%d)",
              window, thin),
      call. = FALSE
    )
  }
  window
}

store_window_stem <- function(window) {
  sprintf("window-%06.0f", as.numeric(window))
}

store_window_parquet_name <- function(window) {
  paste0(store_window_stem(window), ".parquet")
}

# Create `dir` (and any missing ancestors) and fsync each created directory
# together with its parent.
store_dir_create <- function(dir) {
  if (dir.exists(dir)) {
    return(invisible(dir))
  }
  missing_dirs <- character()
  cur <- dir
  while (!dir.exists(cur)) {
    missing_dirs <- c(cur, missing_dirs)
    parent <- dirname(cur)
    if (identical(parent, cur)) {
      break
    }
    cur <- parent
  }
  for (d in missing_dirs) {
    ok <- dir.create(d, recursive = FALSE, showWarnings = FALSE)
    if (!ok && !dir.exists(d)) {
      stop("Failed to create store directory: ", d, call. = FALSE)
    }
    fsync_path(d)
    parent <- dirname(d)
    if (!identical(parent, d) && dir.exists(parent)) {
      fsync_path(parent)
    }
  }
  invisible(dir)
}

# Build the hidden sibling temp path for an atomic write, matching the
# store-layout convention: `.window-000000.in-flight.parquet`,
# `.window-000000.in-flight`, `.checkpoint.in-flight.rds`.
in_flight_sibling <- function(path) {
  parent <- dirname(path)
  base <- basename(path)
  dot <- regexpr("\\.[^.]+$", base)
  if (dot > 1L) {
    stem <- substr(base, 1L, dot - 1L)
    ext <- substr(base, dot, nchar(base))
    tmp_name <- paste0(".", stem, ".in-flight", ext)
  } else {
    tmp_name <- paste0(".", base, ".in-flight")
  }
  file.path(parent, tmp_name)
}

# Write a file atomically: hidden in-flight sibling -> fsync -> rename -> fsync
# parent directory. Removes the in-flight file if writing or renaming fails.
write_atomic <- function(path, writer) {
  parent <- dirname(path)
  store_dir_create(parent)
  tmp <- in_flight_sibling(path)
  if (file.exists(tmp)) {
    unlink(tmp)
  }
  ok <- FALSE
  on.exit({
    if (!ok && file.exists(tmp)) {
      unlink(tmp)
    }
  }, add = TRUE)

  writer(tmp)
  fsync_path(tmp)
  if (!isTRUE(file.rename(tmp, path))) {
    stop("Failed to rename in-flight file into place: ", path, call. = FALSE)
  }
  ok <- TRUE
  fsync_path(parent)
  invisible(path)
}

# Write a data frame to Parquet atomically with nanoparquet using zstd level 3.
# `table_def` is an entry from store_schema() whose `$columns` map column names
# to nanoparquet schema type specifications.
write_parquet_atomic <- function(path, df, table_def) {
  require_store_packages()
  cols <- table_def$columns
  missing_cols <- setdiff(names(cols), names(df))
  if (length(missing_cols)) {
    stop(
      "Table is missing schema column(s): ",
      paste(missing_cols, collapse = ", "),
      call. = FALSE
    )
  }
  df <- df[names(cols)]
  pq_schema <- do.call(nanoparquet::parquet_schema, cols)
  pq_opts <- nanoparquet::parquet_options(
    compression_level = STORE_PARQUET_ZSTD_LEVEL
  )
  write_atomic(path, function(tmp) {
    nanoparquet::write_parquet(
      df,
      file = tmp,
      schema = pq_schema,
      compression = "zstd",
      options = pq_opts
    )
  })
}

write_json_atomic <- function(path, obj, pretty = TRUE) {
  require_store_packages()
  txt <- jsonlite::toJSON(
    obj,
    auto_unbox = TRUE,
    pretty = pretty,
    na = "null",
    null = "null",
    digits = NA
  )
  write_atomic(path, function(tmp) {
    con <- file(tmp, open = "wb")
    on.exit(close(con), add = TRUE)
    writeBin(charToRaw(paste0(as.character(txt), "\n")), con)
  })
}

write_rds_atomic <- function(path, obj, compress = FALSE) {
  write_atomic(path, function(tmp) {
    saveRDS(obj, file = tmp, compress = compress)
  })
}

# Commit one Window atomically:
# 1. Write every non-empty table to `<run_dir>/<table>/window-NNNNNN.parquet`.
#    Zero-row tables write no file and create no directory.
# 2. Write the JSON commit marker to `<run_dir>/_closed/window-NNNNNN` listing
#    each table's row count (0 for empty tables).
commit_window <- function(run_dir, window, tables, meta, schema,
                          on_tables_written = NULL) {
  require_store_packages()
  store_dir_create(run_dir)
  row_counts <- list()
  pq_name <- store_window_parquet_name(window)

  for (tbl_name in names(tables)) {
    df <- tables[[tbl_name]]
    n <- if (is.null(df)) 0L else as.integer(nrow(df))
    row_counts[[tbl_name]] <- n
    if (n > 0L) {
      table_def <- schema[[tbl_name]]
      if (is.null(table_def)) {
        stop("Unknown store table in commit_window(): ", tbl_name, call. = FALSE)
      }
      pq_path <- file.path(run_dir, tbl_name, pq_name)
      write_parquet_atomic(pq_path, df, table_def)
    }
  }

  if (is.function(on_tables_written)) {
    on_tables_written()
  }

  if (!length(row_counts)) {
    row_counts <- structure(list(), names = character())
  }

  marker <- list(
    window = as.integer(window),
    first_iteration = as.integer(meta$first_iteration),
    last_iteration = as.integer(meta$last_iteration),
    phase = as.character(meta$phase),
    recorded_rows = as.integer(meta$recorded_rows),
    tables = row_counts
  )
  marker_path <- file.path(run_dir, "_closed", store_window_stem(window))
  write_json_atomic(marker_path, marker, pretty = TRUE)
  invisible(marker)
}

# Write the state-only checkpoint. When burn-in ended in this Window, write the
# independent copy `checkpoint-burn-in.rds` before renaming the in-flight
# checkpoint over `checkpoint.rds`, so a kill between the two never leaves a
# `burn_in_ended = TRUE` checkpoint without `checkpoint-burn-in.rds`.
write_checkpoint <- function(run_dir, state, burn_in_ended = FALSE) {
  store_dir_create(run_dir)
  ckpt_path <- file.path(run_dir, "checkpoint.rds")
  tmp_ckpt <- in_flight_sibling(ckpt_path)
  if (file.exists(tmp_ckpt)) {
    unlink(tmp_ckpt)
  }
  ok <- FALSE
  on.exit({
    if (!ok && file.exists(tmp_ckpt)) {
      unlink(tmp_ckpt)
    }
  }, add = TRUE)

  saveRDS(state, file = tmp_ckpt, compress = FALSE)
  fsync_path(tmp_ckpt)

  if (isTRUE(burn_in_ended)) {
    burn_in_path <- file.path(run_dir, "checkpoint-burn-in.rds")
    write_rds_atomic(burn_in_path, state, compress = FALSE)
  }

  if (!isTRUE(file.rename(tmp_ckpt, ckpt_path))) {
    stop("Failed to rename in-flight checkpoint into place: ", ckpt_path,
         call. = FALSE)
  }
  ok <- TRUE
  fsync_path(run_dir)
  invisible(ckpt_path)
}
