# Burn-in Trace and milestone diagnostics for Parquet run stores:
# summarize_burnin().

BURNIN_TRACE_KEYS <- c("iteration", "phase", "window")

BURNIN_BASE_SCALARS <- c("likelihood", "prior", "posterior")

BURNIN_MILESTONE_TYPES <- c(
  "clone_formation_ended",
  "temperatures_adapted",
  "label_schedule_frozen",
  "burn_in_ended"
)

# Resolve the non-key `run_scalars` columns available in `store`.
# When `analysis.rds` is present, derives them from `store_schema()`; on a
# standalone Run, inspects the first closed `run_scalars` file if one exists,
# falling back to the always-present base columns when no Window has closed.
store_run_scalar_columns <- function(store, phase_filter = NULL) {
  if (!is.null(store$model)) {
    schema_cols <- names(
      store_schema(store$model, store$sampler_args)[["run_scalars"]]$columns
    )
    return(setdiff(schema_cols, BURNIN_TRACE_KEYS))
  }

  for (ph in list(phase_filter, NULL)) {
    for (run_dir in store$run_dirs) {
      files <- table_files(run_dir, "run_scalars", phase = ph)
      if (length(files)) {
        pq_schema <- nanoparquet::read_parquet_schema(files[[1L]])
        disk_cols <- as.character(pq_schema$name[!is.na(pq_schema$r_col)])
        return(setdiff(disk_cols, BURNIN_TRACE_KEYS))
      }
    }
    if (is.null(ph)) {
      break
    }
  }

  BURNIN_BASE_SCALARS
}

# Validate user-requested `columns` against the store's `run_scalars` columns
# and return the deduplicated non-key scalar columns to read.
validate_burnin_columns <- function(columns, available_cols) {
  if (is.null(columns)) {
    return(available_cols)
  }
  if (!is.character(columns) || anyNA(columns)) {
    stop(
      "`columns` must be NULL or a character vector of `run_scalars` column names",
      call. = FALSE
    )
  }
  valid_all <- c(BURNIN_TRACE_KEYS, available_cols)
  unknown <- setdiff(columns, valid_all)
  if (length(unknown)) {
    stop(
      sprintf(
        "Unknown `run_scalars` column(s): %s. Valid columns: %s",
        paste(unknown, collapse = ", "),
        paste(available_cols, collapse = ", ")
      ),
      call. = FALSE
    )
  }
  setdiff(unique(columns), BURNIN_TRACE_KEYS)
}

empty_burnin_trace <- function(selected_cols) {
  cols <- list(
    chain = integer(0),
    iteration = integer(0),
    phase = character(0),
    window = integer(0)
  )
  for (nm in selected_cols) {
    cols[[nm]] <- numeric(0)
  }
  cols$mean_sample_coi <- numeric(0)
  cols$mean_sample_effective_coi <- numeric(0)
  as.data.frame(cols, stringsAsFactors = FALSE)
}

empty_burnin_milestones <- function() {
  data.frame(
    chain = integer(0),
    milestone = character(0),
    iteration = integer(0),
    window = integer(0),
    wall_time = character(0),
    payload = character(0),
    stringsAsFactors = FALSE
  )
}

# Read one Run's `run_scalars` Trace and join per-sweep sample COI and
# effective COI means computed from `samples`.
summarize_one_run_burnin_trace <- function(run_dir, chain, phase_filter,
                                           selected_cols) {
  rs_cols <- c(BURNIN_TRACE_KEYS, selected_cols)
  rs <- read_run_table(
    run_dir,
    "run_scalars",
    phase = phase_filter,
    columns = rs_cols
  )
  if (!nrow(rs)) {
    return(NULL)
  }

  iter <- as.integer(rs$iteration)
  ord <- order(iter)
  rs <- rs[ord, , drop = FALSE]
  iter <- iter[ord]
  n_rows <- nrow(rs)

  samp <- read_run_table(
    run_dir,
    "samples",
    phase = phase_filter,
    columns = c("iteration", "coi", "effective_coi")
  )
  if (nrow(samp) > 0L) {
    samp_iter <- as.integer(samp$iteration)
    coi_means <- vapply(
      split(as.numeric(samp$coi), samp_iter),
      mean,
      numeric(1)
    )
    ecoi_means <- vapply(
      split(as.numeric(samp$effective_coi), samp_iter),
      mean,
      numeric(1)
    )
    idx <- match(as.character(iter), names(coi_means))
    mean_coi <- unname(coi_means[idx])
    mean_ecoi <- unname(ecoi_means[idx])
  } else {
    mean_coi <- rep(NA_real_, n_rows)
    mean_ecoi <- rep(NA_real_, n_rows)
  }

  cols <- list(
    chain = rep(as.integer(chain), n_rows),
    iteration = iter,
    phase = as.character(rs$phase),
    window = as.integer(rs$window)
  )
  for (nm in selected_cols) {
    cols[[nm]] <- as.numeric(rs[[nm]])
  }
  cols$mean_sample_coi <- as.numeric(mean_coi)
  cols$mean_sample_effective_coi <- as.numeric(mean_ecoi)
  out <- as.data.frame(cols, stringsAsFactors = FALSE)
  rownames(out) <- NULL
  out
}

# Extract burn-in milestones across all closed Windows' events (unfiltered by
# phase) so milestones emitted at the burn-in/sampling boundary — such as
# `label_schedule_frozen` on sampling sweep 0 — are included.
summarize_one_run_milestones <- function(run_dir, chain) {
  ev <- read_run_events(run_dir)
  if (!nrow(ev)) {
    return(NULL)
  }
  keep <- ev$type %in% BURNIN_MILESTONE_TYPES
  if (!any(keep)) {
    return(NULL)
  }
  ev <- ev[keep, , drop = FALSE]
  ord <- order(ev$iteration)
  ev <- ev[ord, , drop = FALSE]
  out <- data.frame(
    chain = rep(as.integer(chain), nrow(ev)),
    milestone = as.character(ev$type),
    iteration = as.integer(ev$iteration),
    window = as.integer(ev$window),
    wall_time = as.character(ev$wall_time),
    payload = as.character(ev$payload),
    stringsAsFactors = FALSE
  )
  rownames(out) <- NULL
  out
}

#' Summarize burn-in Trace and milestones in a MOIRE run store
#'
#' Reads each Run's `run_scalars` Trace, joins the per-sweep mean sample COI
#' and mean sample effective COI from `samples`, and lists the burn-in
#' milestones recorded in `events`. Works mid-run (including Runs still in
#' burn-in or with no closed Window) and on a standalone Run directory without
#' `analysis.rds`. Never skips a chain.
#'
#' @export
#'
#' @param x A `moire_store` returned by [open_moire_store()], or a path to one.
#' @param phase Which Phase(s) to include in `trace`: `"burn_in"` (default) or
#'   `"all"` (burn-in followed by sampling). `milestones` always inspects all
#'   closed Windows so boundary milestones such as `label_schedule_frozen`
#'   (emitted on sampling sweep 0) are included.
#' @param columns Optional character vector naming `run_scalars` columns
#'   present in the store to keep in `trace`. Key columns (`chain`,
#'   `iteration`, `phase`, `window`) always come first, and
#'   `mean_sample_coi` and `mean_sample_effective_coi` always follow. `NULL`
#'   (default) keeps every `run_scalars` column present in the store.
#'
#' @return A list with two data frames:
#'   - `trace`: One row per recorded sweep per Run, ordered by `chain` then
#'     `iteration`, with columns `chain`, `iteration`, `phase`, `window`, the
#'     selected `run_scalars` columns, `mean_sample_coi`, and
#'     `mean_sample_effective_coi`.
#'   - `milestones`: Burn-in milestone events that occurred
#'     (`"clone_formation_ended"`, `"temperatures_adapted"`,
#'     `"label_schedule_frozen"`, `"burn_in_ended"`), ordered by `chain` then
#'     `iteration`, with columns `chain`, `milestone`, `iteration`, `window`,
#'     `wall_time`, and `payload` (raw JSON string).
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
#'   out_dir <- tempfile("moire_burnin_")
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
#'   bi <- summarize_burnin(store)
#'   head(bi$trace)
#'   bi$milestones
#'   unlink(out_dir, recursive = TRUE)
#' }
summarize_burnin <- function(x, phase = c("burn_in", "all"), columns = NULL) {
  store <- resolve_store_diagnostic_input(x, "summarize_burnin")
  phase <- match.arg(phase)
  phase_filter <- if (identical(phase, "burn_in")) "burn_in" else NULL

  available_cols <- store_run_scalar_columns(store, phase_filter = phase_filter)
  selected_cols <- validate_burnin_columns(columns, available_cols)

  n_runs <- length(store$run_dirs)
  if (n_runs == 0L) {
    return(list(
      trace = empty_burnin_trace(selected_cols),
      milestones = empty_burnin_milestones()
    ))
  }

  trace_parts <- lapply(seq_len(n_runs), function(i) {
    summarize_one_run_burnin_trace(
      store$run_dirs[[i]],
      chain = i,
      phase_filter = phase_filter,
      selected_cols = selected_cols
    )
  })
  trace_parts <- Filter(Negate(is.null), trace_parts)
  trace <- if (length(trace_parts)) {
    df <- do.call(rbind, trace_parts)
    rownames(df) <- NULL
    df
  } else {
    empty_burnin_trace(selected_cols)
  }

  milestone_parts <- lapply(seq_len(n_runs), function(i) {
    summarize_one_run_milestones(store$run_dirs[[i]], chain = i)
  })
  milestone_parts <- Filter(Negate(is.null), milestone_parts)
  milestones <- if (length(milestone_parts)) {
    df <- do.call(rbind, milestone_parts)
    rownames(df) <- NULL
    df
  } else {
    empty_burnin_milestones()
  }

  list(trace = trace, milestones = milestones)
}
