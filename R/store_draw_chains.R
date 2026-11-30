# Draw-chain selection for Parquet run stores: resolve which Runs hold sampling
# draws, emit skip/unequal notices once per call, and expose chain-id helpers
# for per-chain summaries and downstream store readers (DuckDB, cache, check).

# Count closed sampling draws per Run in `store$run_dirs`, named by Run name.
store_chain_sampling_draws <- function(store) {
  run_names <- names(store$run_dirs)
  if (is.null(run_names)) {
    run_names <- basename(unname(store$run_dirs))
  }
  counts <- vapply(store$run_dirs, function(run_dir) {
    markers <- closed_windows(run_dir)
    samp_m <- Filter(function(m) identical(m$phase, "sampling"), markers)
    if (!length(samp_m)) {
      return(0L)
    }
    sum(vapply(samp_m, function(m) {
      if (is.null(m$recorded_rows)) 0L else as.integer(m$recorded_rows)
    }, integer(1)))
  }, integer(1))
  stats::setNames(as.integer(counts), run_names)
}

# Resolve which chains of a `moire_store` have closed sampling draws. Records
# the selection as a plain list on `store$draw_chains` (copy-on-modify, so
# fresh top-level calls re-check newly closed Windows while repeated seam calls
# inside one summary reuse the handle without re-emitting notices).
resolve_store_draw_chains <- function(store) {
  if (!inherits(store, "moire_store")) {
    return(store)
  }
  if (!is.null(store$draw_chains)) {
    return(store)
  }
  counts <- store_chain_sampling_draws(store)
  run_names <- names(counts)
  selected <- which(counts > 0L)
  skipped <- which(counts == 0L)

  if (!length(selected)) {
    stop(
      "No chain has sampling draws yet; use summarize_runs() or ",
      "summarize_burnin() to follow burn-in.",
      call. = FALSE
    )
  }

  if (length(skipped) > 0L) {
    message(sprintf(
      "Skipping %s: no sampling draws yet (in burn-in).",
      paste(run_names[skipped], collapse = ", ")
    ))
  }

  sel_counts <- counts[selected]
  unequal <- length(selected) > 1L && length(unique(sel_counts)) > 1L
  if (unequal) {
    count_desc <- paste(
      sprintf("%s (%d)", run_names[selected], sel_counts),
      collapse = ", "
    )
    warning(
      sprintf(
        paste0(
          "Selected chains have unequal sampling draw counts: %s. ",
          "Pooled summaries weight chains by draws, population membership ",
          "averages chain means with equal weight, and split-R-hat uses ",
          "the first %d draws of each chain."
        ),
        count_desc, min(sel_counts)
      ),
      call. = FALSE
    )
  }

  store$draw_chains <- list(
    chains = as.integer(selected),
    draws = stats::setNames(as.integer(sel_counts), run_names[selected]),
    all_draws = stats::setNames(as.integer(counts), run_names),
    unequal = unequal
  )
  store
}

# 1-based positions of selected chains in `store$run_dirs`.
store_selected_chains <- function(store) {
  if (!is.null(store$draw_chains)) {
    return(as.integer(store$draw_chains$chains))
  }
  seq_along(store$run_dirs)
}

# 1-based Run numbers for a `moire_fit` or store draw view, falling back to
# positional chain indices for in-memory fits.
fit_chain_ids <- function(x) {
  ids <- attr(x, "chain_ids")
  if (!is.null(ids)) {
    return(as.integer(ids))
  }
  seq_along(x$chains)
}

# 1-based Run numbers for draw-block groups returned by `draw_blocks()`,
# falling back to positional indices for in-memory fits.
block_group_chain_ids <- function(groups) {
  ids <- attr(groups, "chain_ids")
  if (!is.null(ids)) {
    return(as.integer(ids))
  }
  seq_along(groups)
}
