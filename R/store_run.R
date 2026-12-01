# Live windowed Parquet run store execution (`run_mcmc(output_dir = ...)`).
# Also exposes reusable helpers (`run_store_chain_loop()`, `run_store_chains()`,
# `check_store_worker_results()`, `convert_window_tables()`,
# `build_window_events_table()`) for `resume_mcmc()` and `SIGINT` handling.

store_utc_timestamp <- function() {
  format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
}

# Build a data.frame from a named list of equal-length column vectors without
# copying or expanding list-columns (such as `clone_founders$founders`).
as_store_data_frame <- function(cols, n_rows) {
  structure(
    cols,
    class = "data.frame",
    row.names = .set_row_names(as.integer(n_rows))
  )
}

# Compute `samples$effective_coi` from a flat Window buffer using the same
# `sample_effective_coi()` helper that summaries use.
window_samples_effective_coi <- function(smp_raw, rs_raw, model,
                                         sample_clones = NULL) {
  n_rows <- length(smp_raw$coi)
  if (identical(model$within_host, "co_transmission")) {
    psi_idx <- match(smp_raw$iteration, rs_raw$iteration)
    psi_vec <- as.numeric(rs_raw$co_transmission_duplication[psi_idx])
    dummy <- list(
      coi = list(smp_raw$coi),
      co_transmitting = list(smp_raw$co_transmitting),
      co_transmission_duplication = psi_vec
    )
    return(as.numeric(sample_effective_coi(dummy, 1L, model)))
  }
  rel <- if (identical(model$within_host, "independent_strains")) {
    numeric(n_rows)
  } else {
    as.numeric(smp_raw$relatedness)
  }
  dummy <- list(coi = list(smp_raw$coi), relatedness = list(rel))
  if (isTRUE(model$clone_sharing)) {
    # Each row's clone count, from the window's sample_clones rows: one
    # list entry per row, of the right length, is all lineage_base reads.
    key <- paste(smp_raw$iteration, smp_raw$sample_idx)
    held <- if (is.null(sample_clones) || !length(sample_clones$iteration)) {
      integer(0)
    } else {
      table(paste(sample_clones$iteration, sample_clones$sample_idx))
    }
    counts <- as.integer(held[key])
    counts[is.na(counts)] <- 0L
    dummy$carried_clones <- list(lapply(counts, seq_len))
  }
  as.numeric(sample_effective_coi(dummy, 1L, model))
}

# Convert C++ `mcmc_driver_step()$tables` into schema-ordered data frames for
# `commit_window()`. Adds `phase`, `window`, `samples$effective_coi`, and
# `mean_coi` (on `populations` when `model$population_coi`, else on
# `run_scalars`). Tables active in `phase` with 0 rows are returned as `NULL`
# so `commit_window()` records 0 in the marker and writes no empty file.
convert_window_tables <- function(step_tables, window, phase, model,
                                  sampler_args, schema) {
  out <- list()
  win_num <- as.numeric(window)
  phase_str <- as.character(phase)
  rs_raw <- step_tables[["run_scalars"]]

  for (tbl_name in names(schema)) {
    table_def <- schema[[tbl_name]]
    if (table_def$kind %in% c("structure", "events")) {
      next
    }
    if (!(phase_str %in% table_def$phases)) {
      next
    }

    raw <- step_tables[[tbl_name]]
    if (is.null(raw) || length(raw) == 0L || length(raw[[1L]]) == 0L) {
      out[[tbl_name]] <- NULL
      next
    }

    n_rows <- length(raw[[1L]])
    cols <- raw
    cols$phase <- rep(phase_str, n_rows)
    cols$window <- rep(win_num, n_rows)

    col_names <- names(table_def$columns)
    if (identical(tbl_name, "run_scalars") && ("mean_coi" %in% col_names)) {
      cols$mean_coi <- coi_prior_mean(
        as.numeric(cols$lam_coi),
        sampler_args$max_coi
      )
    } else if (identical(tbl_name, "samples") && ("effective_coi" %in% col_names)) {
      cols$effective_coi <- window_samples_effective_coi(
        raw, rs_raw, model, step_tables[["sample_clones"]]
      )
    } else if (identical(tbl_name, "populations") && ("mean_coi" %in% col_names)) {
      cols$mean_coi <- coi_prior_mean(
        as.numeric(cols$lam_coi),
        sampler_args$max_coi
      )
    }

    missing_cols <- setdiff(col_names, names(cols))
    if (length(missing_cols)) {
      stop(
        sprintf(
          "Window buffer table '%s' is missing schema column(s): %s",
          tbl_name, paste(missing_cols, collapse = ", ")
        ),
        call. = FALSE
      )
    }
    out[[tbl_name]] <- as_store_data_frame(cols[col_names], n_rows)
  }

  out
}

# Normalize a C++ event payload before JSON encoding so array fields remain
# JSON arrays even when length 1 (under `auto_unbox = TRUE`).
normalize_driver_event_payload <- function(type, payload) {
  if (is.null(payload)) {
    return(structure(list(), names = character(0)))
  }
  if (identical(type, "burn_in_ended")) {
    temps <- as.numeric(payload$temperatures)
    sched <- if (!is.null(payload$label_schedule)) {
      lapply(payload$label_schedule, sanitize_for_json)
    } else {
      list()
    }
    vars <- if (!is.null(payload$sampling_variances)) {
      lapply(payload$sampling_variances, sanitize_for_json)
    } else {
      list()
    }
    return(list(
      temperatures = I(temps),
      label_schedule = sched,
      sampling_variances = vars
    ))
  }
  if (identical(type, "temperatures_adapted")) {
    return(list(
      temperatures = I(as.numeric(payload$temperatures)),
      barriers = I(as.numeric(payload$barriers))
    ))
  }
  if (identical(type, "non_finite_value")) {
    out <- sanitize_for_json(payload)
    pc <- payload$prior_counts
    out$prior_counts <- if (is.null(pc) || length(pc) == 0L) {
      structure(list(), names = character(0))
    } else {
      as.list(pc)
    }
    return(out)
  }
  sanitize_for_json(payload)
}

build_window_events_table <- function(window, phase, wall_time,
                                      leading_events = list(),
                                      step_events = list(),
                                      trailing_events = list()) {
  normalized_step <- lapply(step_events, function(ev) {
    list(
      iteration = ev$iteration,
      type = as.character(ev$type),
      payload = normalize_driver_event_payload(ev$type, ev$payload)
    )
  })
  all_events <- c(leading_events, normalized_step, trailing_events)
  n <- length(all_events)
  if (n == 0L) {
    return(NULL)
  }

  data.frame(
    iteration = vapply(all_events, function(ev) as.numeric(ev$iteration), numeric(1)),
    phase = rep(as.character(phase), n),
    window = rep(as.numeric(window), n),
    wall_time = rep(as.character(wall_time), n),
    type = vapply(all_events, function(ev) as.character(ev$type), character(1)),
    payload = vapply(all_events, function(ev) encode_event_payload(ev$payload), character(1)),
    stringsAsFactors = FALSE
  )
}

make_run_started_event <- function(chain_seed, model, sampler_args, window,
                                   iteration = NULL) {
  list(
    iteration = iteration,
    type = "run_started",
    payload = list(
      seed = if (is.null(chain_seed) || is.na(chain_seed)) NULL else as.integer(chain_seed),
      burn_in = as.integer(sampler_args$burnin),
      samples = as.integer(round(sampler_args$samples_per_chain)),
      thin = as.integer(model$thin),
      window = as.integer(window),
      pt_chains = length(sampler_args$pt_chains)
    )
  )
}

# Test hook called at each Window commit stage (`"tables_written"`,
# `"marker_written"`, `"checkpoint_written"`). Accepts either a function
# `function(stage, chain_number, window)` or a named list of stage functions
# each taking `(chain_number, window)`.
invoke_store_hook <- function(stage, chain_number, window) {
  hook <- getOption("moire.store_hook")
  if (is.null(hook)) {
    return(invisible(NULL))
  }
  chain_i <- as.integer(chain_number)
  win_i <- as.integer(window)
  if (is.function(hook)) {
    hook(stage, chain_i, win_i)
  } else if (is.list(hook) && is.function(hook[[stage]])) {
    hook[[stage]](chain_i, win_i)
  }
  invisible(NULL)
}

emit_store_window_progress <- function(chain_number, step, run_scalars,
                                       use_message = FALSE) {
  post_str <- "NA"
  if (!is.null(run_scalars) && nrow(run_scalars) > 0L) {
    last_post <- as.numeric(run_scalars$posterior[[nrow(run_scalars)]])
    if (is.finite(last_post)) {
      post_str <- sprintf("%.2f", last_post)
    }
  }
  line <- sprintf(
    "Chain %d | window %d | %s | iter %d..%d | log_post = %s",
    as.integer(chain_number),
    as.integer(step$window),
    as.character(step$phase),
    as.integer(step$first_iteration),
    as.integer(step$last_iteration),
    post_str
  )
  if (isTRUE(use_message)) {
    message(line)
  } else {
    cat(line, "\n", sep = "")
  }
  invisible(line)
}

stop_moire_interrupted <- function(path, chain_number = NULL,
                                   completed_sweeps = NULL, window = NULL) {
  msg <- sprintf(
    "MCMC run interrupted by SIGINT; closed Window and saved Checkpoint. Resume with resume_mcmc(\"%s\").",
    path
  )
  err <- structure(
    list(
      message = msg,
      call = NULL,
      path = path,
      chain_number = if (is.null(chain_number)) NULL else as.integer(chain_number),
      completed_sweeps = if (is.null(completed_sweeps)) NULL else as.integer(completed_sweeps),
      window = if (is.null(window)) NULL else as.integer(window)
    ),
    class = c("moire_interrupted", "error", "condition")
  )
  stop(err)
}

# Reusable per-chain step loop for live runs (`run_mcmc(output_dir = ...)`) and
# resumed runs (`resume_mcmc()`). Steps `driver` one Window at a time, converts
# buffers through `schema`, commits the Window atomically, writes the state-only
# checkpoint (and `checkpoint-burn-in.rds` when burn-in closes), and reports
# per-Window progress when `verbose = TRUE`.
run_store_chain_loop <- function(driver, run_dir, chain_number, model,
                                 sampler_args, schema,
                                 initial_events = list(),
                                 verbose = FALSE, use_message = FALSE,
                                 start_time = Sys.time(),
                                 resume_path = dirname(run_dir)) {
  pending_leading <- initial_events
  last_status <- "completed"
  last_window <- NA_integer_

  repeat {
    step <- mcmc_driver_step(driver)
    now_utc <- store_utc_timestamp()
    phase <- as.character(step$phase)
    win <- as.integer(step$window)
    last_window <- win
    last_status <- as.character(step$status)
    was_interrupted <- identical(last_status, "interrupted")

    tables <- convert_window_tables(
      step_tables = step$tables,
      window = win,
      phase = phase,
      model = model,
      sampler_args = sampler_args,
      schema = schema
    )
    recorded_rows <- if (!is.null(tables$run_scalars)) {
      as.integer(nrow(tables$run_scalars))
    } else {
      0L
    }

    leading <- pending_leading
    if (length(leading)) {
      leading <- lapply(leading, function(ev) {
        if (is.null(ev$iteration)) {
          ev$iteration <- step$first_iteration
        }
        ev
      })
      pending_leading <- list()
    }

    trailing <- list()
    if (was_interrupted) {
      trailing[[length(trailing) + 1L]] <- list(
        iteration = step$last_iteration,
        type = "interrupted",
        payload = list(
          signal = "SIGINT",
          completed_sweeps = as.integer(step$last_iteration)
        )
      )
    }

    trailing[[length(trailing) + 1L]] <- list(
      iteration = step$last_iteration,
      type = "window_closed",
      payload = list(
        first_iteration = as.integer(step$first_iteration),
        last_iteration = as.integer(step$last_iteration),
        recorded_rows = recorded_rows,
        seconds = as.numeric(step$seconds)
      )
    )

    if (isTRUE(step$done)) {
      total_sec <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
      trailing[[length(trailing) + 1L]] <- list(
        iteration = step$last_iteration,
        type = "run_ended",
        payload = list(
          status = last_status,
          max_runtime_reached = identical(last_status, "max_runtime"),
          seconds = total_sec
        )
      )
    }

    tables$events <- build_window_events_table(
      window = win,
      phase = phase,
      wall_time = now_utc,
      leading_events = leading,
      step_events = step$events,
      trailing_events = trailing
    )

    commit_window(
      run_dir = run_dir,
      window = win,
      tables = tables,
      meta = list(
        first_iteration = step$first_iteration,
        last_iteration = step$last_iteration,
        phase = phase,
        recorded_rows = recorded_rows
      ),
      schema = schema,
      on_tables_written = function() {
        invoke_store_hook("tables_written", chain_number, win)
      }
    )
    invoke_store_hook("marker_written", chain_number, win)

    ckpt <- mcmc_driver_checkpoint(driver)
    write_checkpoint(
      run_dir = run_dir,
      state = ckpt,
      burn_in_ended = isTRUE(step$burn_in_ended)
    )
    invoke_store_hook("checkpoint_written", chain_number, win)

    if (isTRUE(verbose)) {
      emit_store_window_progress(
        chain_number = chain_number,
        step = step,
        run_scalars = tables$run_scalars,
        use_message = use_message
      )
    }

    if (was_interrupted) {
      stop_moire_interrupted(
        path = resume_path,
        chain_number = chain_number,
        completed_sweeps = step$last_iteration,
        window = win
      )
    }

    if (isTRUE(step$done)) {
      break
    }
  }

  list(
    ok = TRUE,
    chain_number = as.integer(chain_number),
    status = last_status,
    last_window = last_window
  )
}

# Commit Window 0 for an initialization-failure Run: `events` containing
# `run_started`, `initialization_failed` (structured diagnostics), and
# `run_ended(status = "initialization_failed")`, plus `_closed/window-000000`.
# Writes no checkpoint and creates no other table directories.
write_init_failure_window <- function(run_dir, chain_seed, model, sampler_args,
                                      window, schema, diagnostics,
                                      elapsed_seconds) {
  init_phase <- if (as.integer(sampler_args$burnin) > 0L) "burn_in" else "sampling"
  now_utc <- store_utc_timestamp()
  ev_list <- list(
    make_run_started_event(
      chain_seed = chain_seed,
      model = model,
      sampler_args = sampler_args,
      window = window,
      iteration = 0L
    ),
    list(
      iteration = 0L,
      type = "initialization_failed",
      payload = list(diagnostics = sanitize_for_json(diagnostics))
    ),
    list(
      iteration = 0L,
      type = "run_ended",
      payload = list(
        status = "initialization_failed",
        max_runtime_reached = FALSE,
        seconds = as.numeric(elapsed_seconds)
      )
    )
  )
  events_df <- build_window_events_table(
    window = 0L,
    phase = init_phase,
    wall_time = now_utc,
    leading_events = ev_list
  )
  commit_window(
    run_dir = run_dir,
    window = 0L,
    tables = list(events = events_df),
    meta = list(
      first_iteration = 0L,
      last_iteration = 0L,
      phase = init_phase,
      recorded_rows = 0L
    ),
    schema = schema
  )
}

# Inspect structured worker results returned across `mclapply()` or sequential
# execution and re-signal `moire_initialization_failure`, `moire_interrupted`,
# or any worker error in the parent process.
check_store_worker_results <- function(results,
                                       chain_indices = seq_along(results),
                                       sample_ids = NULL, loci = NULL) {
  for (idx in seq_along(results)) {
    res <- results[[idx]]
    chain_num <- if (idx <= length(chain_indices)) as.integer(chain_indices[[idx]]) else idx
    if (is.null(res)) {
      stop(
        sprintf("Chain %d worker exited unexpectedly without returning a result", chain_num),
        call. = FALSE
      )
    }
    if (inherits(res, "try-error")) {
      cond <- attr(res, "condition")
      if (inherits(cond, "condition")) {
        stop(cond)
      }
      stop(as.character(res), call. = FALSE)
    }
    if (!isTRUE(res$ok)) {
      if (identical(res$kind, "initialization_failure")) {
        stop_initialization_failure(
          res$diagnostics,
          sample_ids = sample_ids,
          loci = loci
        )
      }
      if (inherits(res$condition, "condition")) {
        stop(res$condition)
      }
      msg <- if (!is.null(res$message)) as.character(res$message) else "unknown worker error"
      stop(sprintf("Chain %d failed: %s", chain_num, msg), call. = FALSE)
    }
  }
  invisible(results)
}

# Execute `worker_fn(i)` over `chain_indices` in forked children when
# `length(chain_indices) > 1L && num_cores > 1L`, otherwise sequentially in the
# current process (never interleaving two drivers in one process). Captures
# worker conditions into structured results so `mclapply()` never swallows them.
run_store_chains <- function(chain_indices, worker_fn, num_cores = 1L,
                             sample_ids = NULL, loci = NULL) {
  safe_worker <- function(i) {
    tryCatch(
      worker_fn(i),
      moire_initialization_failure = function(e) {
        list(
          ok = FALSE,
          kind = "initialization_failure",
          chain_number = as.integer(i),
          diagnostics = e$diagnostics
        )
      },
      moire_interrupted = function(e) {
        list(
          ok = FALSE,
          kind = "interrupted",
          chain_number = as.integer(i),
          condition = e
        )
      },
      error = function(e) {
        list(
          ok = FALSE,
          kind = "error",
          chain_number = as.integer(i),
          condition = e,
          message = conditionMessage(e)
        )
      }
    )
  }

  if (length(chain_indices) > 1L && num_cores > 1L) {
    results <- parallel::mclapply(chain_indices, safe_worker, mc.cores = num_cores)
    return(check_store_worker_results(
      results,
      chain_indices = chain_indices,
      sample_ids = sample_ids,
      loci = loci
    ))
  }

  results <- vector("list", length(chain_indices))
  for (pos in seq_along(chain_indices)) {
    res <- safe_worker(chain_indices[[pos]])
    check_store_worker_results(
      list(res),
      chain_indices = chain_indices[[pos]],
      sample_ids = sample_ids,
      loci = loci
    )
    results[[pos]] <- res
  }
  invisible(results)
}

# Entry point called by `run_mcmc()` when `output_dir` is supplied.
run_mcmc_store <- function(resolved, start_time) {
  mcmc_args <- resolved$args
  output_dir <- mcmc_args$output_dir
  window <- as.integer(mcmc_args$window)
  model <- resolved$model
  sampler_args <- recorded_sampler_args(mcmc_args)
  data <- resolved$call_args$data
  schema <- store_schema(model, sampler_args)

  num_chains <- as.integer(mcmc_args$num_chains)
  num_cores <- as.integer(mcmc_args$num_cores)
  chain_names <- sprintf("chain-%02d", seq_len(num_chains))

  sha <- compute_store_input_sha256(data, model, sampler_args)
  started_at <- store_utc_timestamp()
  analysis_id <- make_store_id(sha, started_at)

  call_args_clean <- resolved$call_args[setdiff(names(resolved$call_args), c("data", "output_dir"))]
  store_dir_create(output_dir)
  write_analysis_metadata(
    output_dir = output_dir,
    analysis_id = analysis_id,
    input_sha256 = sha,
    call_args = call_args_clean,
    model = model,
    sampler_args = sampler_args,
    seed = mcmc_args$seed,
    chain_seeds = resolved$chain_seeds,
    chains = chain_names,
    resumable = TRUE
  )

  run_chain_worker <- function(i) {
    chain_start <- Sys.time()
    chain_name <- chain_names[[i]]
    run_dir <- file.path(output_dir, chain_name)
    run_id <- paste0(analysis_id, "-", chain_name)
    chain_seed <- as.integer(resolved$chain_seeds[[i]])

    cargs <- chain_args(resolved, i)
    cargs$run_id <- run_id

    # Build the driver strictly inside the worker (never before a fork).
    created <- mcmc_driver_new(cargs, window = window, sink = "window")

    store_dir_create(run_dir)
    write_run_manifest(
      run_dir = run_dir,
      run_id = run_id,
      started_at = started_at,
      input_sha256 = sha,
      chain_number = i,
      chain_seed = chain_seed,
      model = model,
      sampler_args = sampler_args,
      window = window,
      resumable = TRUE
    )
    write_run_structure_data(
      run_dir = run_dir,
      data = data,
      model = model,
      sampler_args = sampler_args,
      schema = schema
    )

    if (isTRUE(created$initialization_failed)) {
      elapsed <- as.numeric(difftime(Sys.time(), chain_start, units = "secs"))
      write_init_failure_window(
        run_dir = run_dir,
        chain_seed = chain_seed,
        model = model,
        sampler_args = sampler_args,
        window = window,
        schema = schema,
        diagnostics = created$diagnostics,
        elapsed_seconds = elapsed
      )
      return(list(
        ok = FALSE,
        kind = "initialization_failure",
        chain_number = as.integer(i),
        diagnostics = created$diagnostics
      ))
    }

    run_started <- make_run_started_event(
      chain_seed = chain_seed,
      model = model,
      sampler_args = sampler_args,
      window = window
    )
    run_store_chain_loop(
      driver = created$driver,
      run_dir = run_dir,
      chain_number = i,
      model = model,
      sampler_args = sampler_args,
      schema = schema,
      initial_events = list(run_started),
      verbose = isTRUE(mcmc_args$verbose),
      use_message = isTRUE(mcmc_args$use_message),
      start_time = chain_start,
      resume_path = output_dir
    )
  }

  run_store_chains(
    chain_indices = seq_len(num_chains),
    worker_fn = run_chain_worker,
    num_cores = num_cores,
    sample_ids = mcmc_args$sample_ids,
    loci = mcmc_args$loci
  )

  open_moire_store(output_dir)
}
