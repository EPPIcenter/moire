# Run-level diagnostics for Parquet run stores: summarize_runs(), internal
# events reader read_run_events(), per-Window sweep counter
# marker_window_sweeps(), and print.moire_store().

# Validate and resolve a store input (moire_store or path); rejects moire_fit.
resolve_store_diagnostic_input <- function(x, fn) {
  require_store_packages()
  if (inherits(x, "moire_fit")) {
    stop(
      sprintf("%s() reads a run store; write one with export_parquet(fit, dir)", fn),
      call. = FALSE
    )
  }
  if (is.character(x)) {
    x <- open_moire_store(x)
  }
  if (!inherits(x, "moire_store")) {
    stop("`x` must be a `moire_store` or a path to one", call. = FALSE)
  }
  x
}

# Read one Run's closed-Window events in integer Window then file-row order.
# Returns a data frame with columns `iteration` (integer), `phase` (character),
# `window` (integer), `wall_time` (character), `type` (character), `payload`
# (character JSON string), and `parsed` (list column of decoded JSON payloads).
read_run_events <- function(run_dir) {
  df <- read_run_table(run_dir, "events")
  if (!nrow(df)) {
    out <- data.frame(
      iteration = integer(0),
      phase = character(0),
      window = integer(0),
      wall_time = character(0),
      type = character(0),
      payload = character(0),
      stringsAsFactors = FALSE
    )
    out$parsed <- list()
    return(out)
  }
  out <- data.frame(
    iteration = as.integer(df$iteration),
    phase = as.character(df$phase),
    window = as.integer(df$window),
    wall_time = as.character(df$wall_time),
    type = as.character(df$type),
    payload = as.character(df$payload),
    stringsAsFactors = FALSE
  )
  out$parsed <- lapply(out$payload, function(p) {
    if (is.na(p) || !nzchar(p)) {
      return(list())
    }
    val <- jsonlite::fromJSON(p, simplifyVector = FALSE)
    if (is.null(val)) list() else val
  })
  rownames(out) <- NULL
  out
}

# Compute swept iterations per closed Window from ordered commit markers.
# Returns an integer vector parallel to `markers` with `prev_last` starting at
# 0L so zero-sweep Windows (`max_runtime = 0`, `SIGINT` at sweep 0 or a Window
# boundary, `initialization_failed`) contribute 0L rather than 1L.
marker_window_sweeps <- function(markers) {
  n <- length(markers)
  if (n == 0L) {
    return(integer(0))
  }
  sweeps <- integer(n)
  prev_last <- 0L
  for (i in seq_len(n)) {
    m <- markers[[i]]
    first_it <- if (is.null(m$first_iteration)) NA_integer_ else as.integer(m$first_iteration)
    last_it <- if (is.null(m$last_iteration)) NA_integer_ else as.integer(m$last_iteration)
    if (is.na(last_it) || last_it == 0L ||
        (!is.na(first_it) && first_it == prev_last && last_it == prev_last)) {
      sweeps[[i]] <- 0L
    } else {
      sweeps[[i]] <- as.integer(last_it - first_it + 1L)
    }
    if (!is.na(last_it)) {
      prev_last <- last_it
    }
  }
  sweeps
}

# Summarise one Run directory from its markers, manifest.json, and events.
summarize_one_run <- function(run_dir, chain = 1L, run = basename(run_dir)) {
  markers <- closed_windows(run_dir)
  n_win <- length(markers)
  ev <- read_run_events(run_dir)

  manifest_path <- file.path(run_dir, "manifest.json")
  manifest <- if (file.exists(manifest_path)) {
    jsonlite::fromJSON(manifest_path, simplifyVector = FALSE)
  } else {
    NULL
  }

  burn_in <- if (!is.null(manifest) && !is.null(manifest$burn_in)) {
    as.integer(manifest$burn_in)
  } else {
    NA_integer_
  }
  samples <- if (!is.null(manifest) && !is.null(manifest$samples)) {
    as.integer(manifest$samples)
  } else {
    NA_integer_
  }
  started_at <- if (!is.null(manifest) && !is.null(manifest$started_at)) {
    as.character(manifest$started_at)
  } else {
    NA_character_
  }

  phases <- if (n_win > 0L) {
    vapply(markers, function(m) as.character(m$phase), character(1))
  } else {
    character(0)
  }
  burn_in_windows <- as.integer(sum(phases == "burn_in"))
  sampling_windows <- as.integer(sum(phases == "sampling"))
  phase <- if (n_win > 0L) phases[[n_win]] else NA_character_
  last_window <- if (n_win > 0L) as.integer(markers[[n_win]]$window) else NA_integer_
  last_iteration <- if (n_win > 0L) as.integer(markers[[n_win]]$last_iteration) else 0L

  samp_idx <- which(phases == "sampling")
  sampling_draws <- if (length(samp_idx)) {
    as.integer(sum(vapply(markers[samp_idx], function(m) {
      if (is.null(m$recorded_rows)) 0L else as.integer(m$recorded_rows)
    }, integer(1))))
  } else {
    0L
  }

  resumed_idx <- which(ev$type == "run_resumed")
  ended_idx <- which(ev$type == "run_ended")
  resumes <- as.integer(length(resumed_idx))
  if (length(resumed_idx)) {
    last_resumed_payload <- ev$parsed[[resumed_idx[[length(resumed_idx)]]]]
    if (!is.null(last_resumed_payload$target_samples)) {
      samples <- as.integer(last_resumed_payload$target_samples)
    }
  }

  status <- "in_progress"
  last_ended <- if (length(ended_idx)) ended_idx[[length(ended_idx)]] else 0L
  last_resumed <- if (length(resumed_idx)) resumed_idx[[length(resumed_idx)]] else 0L
  if (last_ended > last_resumed) {
    end_payload <- ev$parsed[[last_ended]]
    if (!is.null(end_payload$status)) {
      status <- as.character(end_payload$status)
    }
  }

  wc_idx <- which(ev$type == "window_closed")
  seconds <- if (length(wc_idx)) {
    sum(vapply(ev$parsed[wc_idx], function(p) {
      if (is.null(p$seconds)) 0 else as.numeric(p$seconds)
    }, numeric(1)), na.rm = TRUE)
  } else {
    0
  }

  total_sweeps <- sum(as.numeric(marker_window_sweeps(markers)))
  sweeps_per_second <- if (is.finite(seconds) && seconds > 0) {
    total_sweeps / seconds
  } else {
    NA_real_
  }

  non_finite <- as.integer(sum(ev$type == "non_finite_value"))
  updated_at <- if (nrow(ev) > 0L) {
    as.character(ev$wall_time[[nrow(ev)]])
  } else {
    NA_character_
  }

  data.frame(
    chain = as.integer(chain),
    run = as.character(run),
    status = status,
    phase = phase,
    windows = as.integer(n_win),
    burn_in_windows = burn_in_windows,
    sampling_windows = sampling_windows,
    last_window = last_window,
    last_iteration = last_iteration,
    burn_in = burn_in,
    samples = samples,
    sampling_draws = sampling_draws,
    resumes = resumes,
    seconds = as.numeric(seconds),
    sweeps_per_second = as.numeric(sweeps_per_second),
    non_finite = non_finite,
    started_at = started_at,
    updated_at = updated_at,
    stringsAsFactors = FALSE
  )
}

#' Summarize Runs in a MOIRE run store
#'
#' Returns one row per Run in an Analysis or single-Run store, read from commit
#' markers, `manifest.json`, and the `events` table only. Works mid-run and on a
#' standalone Run directory without `analysis.rds`.
#'
#' @export
#'
#' @param x A `moire_store` returned by [open_moire_store()], or a path to one.
#'
#' @return A data frame with one row per Run and columns:
#'   - `chain`: 1-based integer position of the Run in the Analysis (`1L` for a
#'     single Run).
#'   - `run`: Run directory name (e.g. `"chain-01"`).
#'   - `status`: `"completed"`, `"in_progress"`, `"interrupted"`,
#'     `"max_runtime"`, or `"initialization_failed"`.
#'   - `phase`: Phase of the last closed Window (`"burn_in"`, `"sampling"`, or
#'     `NA` when no Window has closed).
#'   - `windows`, `burn_in_windows`, `sampling_windows`: Closed Window counts.
#'   - `last_window`, `last_iteration`: Last closed Window index (`NA` when
#'     none) and last sweep iteration (`0L` when none).
#'   - `burn_in`, `samples`: Manifest sweep targets (`samples` tracks the last
#'     `run_resumed` `target_samples` after a resume).
#'   - `sampling_draws`: Total recorded sampling rows across closed sampling
#'     Windows.
#'   - `resumes`: Count of `run_resumed` events.
#'   - `seconds`: Sum of `seconds` from `window_closed` events.
#'   - `sweeps_per_second`: Total swept iterations divided by `seconds` (`NA`
#'     when `seconds` is 0).
#'   - `non_finite`: Count of `non_finite_value` events.
#'   - `started_at`, `updated_at`: ISO-8601 UTC timestamps from `manifest.json`
#'     and the last committed event (`NA` when absent).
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
#'   out_dir <- tempfile("moire_runs_")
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
#'   summarize_runs(store)
#'   unlink(out_dir, recursive = TRUE)
#' }
summarize_runs <- function(x) {
  store <- resolve_store_diagnostic_input(x, "summarize_runs")
  run_dirs <- store$run_dirs
  n_runs <- length(run_dirs)
  if (n_runs == 0L) {
    return(data.frame(
      chain = integer(0),
      run = character(0),
      status = character(0),
      phase = character(0),
      windows = integer(0),
      burn_in_windows = integer(0),
      sampling_windows = integer(0),
      last_window = integer(0),
      last_iteration = integer(0),
      burn_in = integer(0),
      samples = integer(0),
      sampling_draws = integer(0),
      resumes = integer(0),
      seconds = numeric(0),
      sweeps_per_second = numeric(0),
      non_finite = integer(0),
      started_at = character(0),
      updated_at = character(0),
      stringsAsFactors = FALSE
    ))
  }
  run_names <- names(run_dirs)
  if (is.null(run_names)) {
    run_names <- basename(run_dirs)
  }
  rows <- lapply(seq_len(n_runs), function(i) {
    summarize_one_run(run_dirs[[i]], chain = i, run = run_names[[i]])
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' Print a MOIRE run store
#'
#' Displays each Run's status, Phase, closed Window count, last iteration,
#' sampling draws, throughput, and any non-finite events from
#' [summarize_runs()] (never runs [check_fit()]).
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
  runs <- summarize_runs(x)
  for (i in seq_len(nrow(runs))) {
    phase_str <- if (is.na(runs$phase[[i]])) "none" else runs$phase[[i]]
    last_str <- if (is.na(runs$last_window[[i]])) {
      "none"
    } else {
      as.character(runs$last_window[[i]])
    }
    rate_str <- if (is.na(runs$sweeps_per_second[[i]])) {
      "NA"
    } else {
      sprintf("%.1f", runs$sweeps_per_second[[i]])
    }
    nf_str <- if (runs$non_finite[[i]] > 0L) {
      sprintf(" | non_finite=%d", runs$non_finite[[i]])
    } else {
      ""
    }
    cat(sprintf(
      "  %s: %s | phase=%s | windows=%d (last=%s) | iteration=%d | draws=%d | sweeps/s=%s%s\n",
      runs$run[[i]],
      runs$status[[i]],
      phase_str,
      runs$windows[[i]],
      last_str,
      runs$last_iteration[[i]],
      runs$sampling_draws[[i]],
      rate_str,
      nf_str
    ))
  }
  invisible(x)
}

