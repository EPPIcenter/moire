# Resuming, extending, and crash-recovering live Parquet run stores
# (`resume_mcmc()`).

# Resolve an Analysis root directory from either an Analysis path, a Run path
# (resolved to its parent), or a `moire_store` handle. Refuses standalone Runs
# without a parent `analysis.rds`.
resolve_resume_analysis_dir <- function(path) {
  if (inherits(path, "moire_store")) {
    path <- path$path
  }
  if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path)) {
    stop("`path` must be a single non-empty directory path or `moire_store`",
         call. = FALSE)
  }
  if (!dir.exists(path)) {
    stop("Store directory does not exist: ", path, call. = FALSE)
  }
  norm_path <- normalizePath(path, winslash = "/", mustWork = TRUE)
  if (file.exists(file.path(norm_path, "analysis.rds"))) {
    return(norm_path)
  }
  if (file.exists(file.path(norm_path, "manifest.json"))) {
    parent_dir <- dirname(norm_path)
    if (file.exists(file.path(parent_dir, "analysis.rds"))) {
      return(parent_dir)
    }
    stop(
      "Cannot resume a standalone Run store without a parent `analysis.rds`: ",
      norm_path,
      call. = FALSE
    )
  }
  stop(
    "Not a MOIRE run store (neither `analysis.rds` nor `manifest.json` found): ",
    norm_path,
    call. = FALSE
  )
}

validate_resume_runtime_args <- function(samples_per_chain, verbose,
                                         use_message, num_cores, max_runtime) {
  if (!is.null(samples_per_chain)) {
    if (!is.numeric(samples_per_chain) || length(samples_per_chain) != 1L ||
        !is.finite(samples_per_chain) || samples_per_chain < 0 ||
        samples_per_chain != round(samples_per_chain) ||
        samples_per_chain > .Machine$integer.max) {
      stop("`samples_per_chain` must be a single non-negative whole number",
           call. = FALSE)
    }
  }
  if (!is.null(verbose)) {
    require_flag(verbose, "verbose")
  }
  if (!is.null(use_message)) {
    require_flag(use_message, "use_message")
  }
  if (!is.null(num_cores)) {
    if (!is.numeric(num_cores) || length(num_cores) != 1L ||
        !is.finite(num_cores) || num_cores < 1 ||
        num_cores != round(num_cores) || num_cores > .Machine$integer.max) {
      stop("`num_cores` must be a single positive integer", call. = FALSE)
    }
  }
  if (!is.null(max_runtime)) {
    if (!is.numeric(max_runtime) || length(max_runtime) != 1L ||
        is.na(max_runtime) || max_runtime < 0) {
      stop("`max_runtime` must be a single non-negative number (or `Inf`)",
           call. = FALSE)
    }
  }
  invisible(TRUE)
}

# Rebuild C++ sampler arguments for independent chain `chain_number` from
# `analysis.rds` and the Run's own `structure/` tables. Gates `read_counts` on
# `isTRUE(sampler_args$count_observation)` so binary fits on read-count data
# produce the exact same `input_sha256` on resume.
resume_chain_args <- function(analysis, run_dir, manifest, chain_number,
                              target_samples, verbose, use_message,
                              num_cores, max_runtime) {
  sampler_args <- analysis$sampler_args
  run_data <- store_data(open_moire_store(run_dir))

  cargs <- sampler_args
  cargs$data <- run_data$data
  cargs$is_missing <- run_data$is_missing
  cargs$sample_ids <- run_data$sample_ids
  cargs$loci <- run_data$loci
  cargs$read_counts <- if (isTRUE(sampler_args$count_observation)) {
    run_data$read_counts
  } else {
    NULL
  }

  if (isTRUE(sampler_args$site_field)) {
    sites_file <- file.path(run_dir, "structure", "sites.parquet")
    if (file.exists(sites_file)) {
      sites_df <- as.data.frame(
        nanoparquet::read_parquet(sites_file),
        stringsAsFactors = FALSE
      )
      sites_df <- sites_df[order(sites_df$site_idx), , drop = FALSE]
      cargs$site_x <- as.numeric(sites_df$x)
      cargs$site_y <- as.numeric(sites_df$y)
    }
  }

  cargs$chain_number <- as.integer(chain_number)
  cargs$seed <- as.integer(analysis$chain_seeds[[chain_number]])
  cargs$simple_verbose <- length(analysis$chains) > 1L
  cargs$samples_per_chain <- as.numeric(target_samples)
  cargs$samples <- round(target_samples)
  cargs$verbose <- isTRUE(verbose)
  cargs$use_message <- isTRUE(use_message)
  cargs$num_cores <- as.integer(num_cores)
  cargs$max_runtime <- as.numeric(max_runtime)
  cargs$run_id <- manifest$run_id
  interrupt_after <- getOption("moire.interrupt_after")
  if (!is.null(interrupt_after)) {
    cargs$interrupt_after <- interrupt_after
  }
  parallel_kernels <- getOption("moire.parallel_kernels")
  if (!is.null(parallel_kernels)) {
    cargs$parallel_kernels <- isTRUE(parallel_kernels)
  }
  cargs
}

store_unlink <- function(path) {
  unlink(path)
}

# Enumerate uncommitted files above `last_closed_window` and any leftover
# hidden `.in-flight*` temporary files inside one Run directory.
find_run_recovery_targets <- function(run_dir, last_closed_window) {
  w_ckpt <- as.numeric(last_closed_window)

  closed_dir <- file.path(run_dir, "_closed")
  markers <- character(0)
  if (dir.exists(closed_dir)) {
    m_files <- list.files(closed_dir, pattern = "^window-[0-9]+$", full.names = TRUE)
    if (length(m_files)) {
      m_wins <- as.numeric(sub("^window-", "", basename(m_files)))
      keep <- !is.na(m_wins) & m_wins > w_ckpt
      markers <- sort(m_files[keep])
    }
  }

  tables <- character(0)
  subdirs <- list.dirs(run_dir, full.names = TRUE, recursive = FALSE)
  table_dirs <- subdirs[!(basename(subdirs) %in% c("_closed", "structure"))]
  for (td in table_dirs) {
    t_files <- list.files(td, pattern = "^window-[0-9]+\\.parquet$", full.names = TRUE)
    if (length(t_files)) {
      t_wins <- as.numeric(sub("^window-([0-9]+)\\.parquet$", "\\1", basename(t_files)))
      keep <- !is.na(t_wins) & t_wins > w_ckpt
      if (any(keep)) {
        tables <- c(tables, sort(t_files[keep]))
      }
    }
  }

  # Must pass `all.files = TRUE` so hidden `.in-flight*` dotfiles are discovered.
  in_flight <- list.files(
    run_dir,
    pattern = "\\.in-flight",
    all.files = TRUE,
    full.names = TRUE,
    recursive = TRUE
  )
  in_flight <- sort(in_flight[!dir.exists(in_flight)])

  list(markers = markers, tables = tables, in_flight = in_flight)
}

# Recover one Run directory in the strict store-layout order:
# 1. Remove `_closed/window-NNNNNN` markers with window > last_closed_window,
#    then `fsync_path(_closed/)` so no partial window can ever appear closed.
# 2. Remove `window-NNNNNN.parquet` table files with window > last_closed_window.
# 3. Remove leftover `.in-flight*` temp files across the Run directory.
recover_run_dir <- function(run_dir, last_closed_window) {
  targets <- find_run_recovery_targets(run_dir, last_closed_window)

  if (length(targets$markers)) {
    for (f in targets$markers) {
      res <- store_unlink(f)
      if (!identical(as.integer(res), 0L) && file.exists(f)) {
        stop("Failed to remove uncommitted window marker: ", f, call. = FALSE)
      }
    }
    fsync_path(file.path(run_dir, "_closed"))
  }

  if (length(targets$tables)) {
    touched_dirs <- unique(dirname(targets$tables))
    for (f in targets$tables) {
      res <- store_unlink(f)
      if (!identical(as.integer(res), 0L) && file.exists(f)) {
        stop("Failed to remove uncommitted table file: ", f, call. = FALSE)
      }
    }
    for (d in touched_dirs) {
      fsync_path(d)
    }
  }

  if (length(targets$in_flight)) {
    touched_dirs <- unique(dirname(targets$in_flight))
    for (f in targets$in_flight) {
      res <- store_unlink(f)
      if (!identical(as.integer(res), 0L) && file.exists(f)) {
        stop("Failed to remove leftover in-flight file: ", f, call. = FALSE)
      }
    }
    for (d in touched_dirs) {
      fsync_path(d)
    }
  }

  invisible(targets)
}

# Atomically update `samples_per_chain` in `analysis.rds` and `analysis.json`
# when extending a store so `plot_chain_swaps()` and subsequent `resume_mcmc()`
# calls observe the extended target.
update_analysis_samples <- function(analysis_dir, analysis, target_samples) {
  target_num <- as.numeric(target_samples)
  analysis$sampler_args$samples_per_chain <- target_num
  if (is.list(analysis$call_args)) {
    analysis$call_args$samples_per_chain <- target_num
  }

  write_rds_atomic(
    file.path(analysis_dir, "analysis.rds"),
    analysis,
    compress = FALSE
  )

  analysis_json <- list(
    format_version = analysis$format_version,
    analysis_id = analysis$analysis_id,
    engine = analysis$engine,
    engine_version = analysis$engine_version,
    git_commit = analysis$git_commit,
    input_sha256 = analysis$input_sha256,
    model = sanitize_for_json(analysis$model),
    sampler_args = sanitize_for_json(analysis$sampler_args),
    seed = analysis$seed,
    chain_seeds = if (is.null(analysis$chain_seeds)) {
      NULL
    } else {
      I(as.integer(analysis$chain_seeds))
    },
    chains = I(as.character(analysis$chains)),
    resumable = isTRUE(analysis$resumable)
  )
  write_json_atomic(
    file.path(analysis_dir, "analysis.json"),
    analysis_json,
    pretty = TRUE
  )
  invisible(analysis)
}

update_run_manifest_samples <- function(run_dir, manifest, target_samples) {
  manifest$samples <- as.integer(target_samples)
  write_json_atomic(file.path(run_dir, "manifest.json"), manifest, pretty = TRUE)
  invisible(manifest)
}

# Count committed `run_resumed` events in a Run directory (call after
# `recover_run_dir()` so uncommitted Windows are excluded).
count_prior_resumes <- function(run_dir) {
  ev <- read_run_table(run_dir, "events", columns = "type")
  if (!nrow(ev)) {
    return(0L)
  }
  as.integer(sum(ev$type == "run_resumed"))
}

make_run_resumed_event <- function(from_window, from_iteration,
                                   target_samples, resumes) {
  list(
    iteration = NULL,
    type = "run_resumed",
    payload = list(
      from_window = as.integer(from_window),
      from_iteration = as.integer(from_iteration),
      target_samples = as.integer(target_samples),
      resumes = as.integer(resumes)
    )
  )
}

# Validate every Run's manifest, checkpoint header, input data hash, and exact
# post-rebuild `check_llik` / `check_prior` BEFORE touching any file on disk.
preflight_resume_runs <- function(analysis_dir, analysis, target_samples,
                                  verbose, use_message, num_cores, max_runtime) {
  chain_names <- as.character(analysis$chains)
  if (!length(chain_names)) {
    stop("Analysis contains no chains: ", analysis_dir, call. = FALSE)
  }

  analysis_window <- analysis$sampler_args$window
  burnin <- as.integer(analysis$sampler_args$burnin)
  plans <- vector("list", length(chain_names))

  for (i in seq_along(chain_names)) {
    chain_name <- chain_names[[i]]
    run_dir <- file.path(analysis_dir, chain_name)
    if (!dir.exists(run_dir)) {
      stop(sprintf("Run directory '%s' is missing in %s", chain_name, analysis_dir),
           call. = FALSE)
    }
    manifest_path <- file.path(run_dir, "manifest.json")
    if (!file.exists(manifest_path)) {
      stop(sprintf("Run '%s' is missing `manifest.json`", chain_name), call. = FALSE)
    }
    manifest <- jsonlite::fromJSON(manifest_path, simplifyVector = FALSE)
    if (isFALSE(manifest$moire$resumable)) {
      stop(
        sprintf("Run '%s' is marked non-resumable (`resumable = FALSE`)", chain_name),
        call. = FALSE
      )
    }

    ckpt_path <- file.path(run_dir, "checkpoint.rds")
    if (!file.exists(ckpt_path)) {
      stop(
        sprintf("Run '%s' has no checkpoint (`checkpoint.rds` missing) and cannot be resumed",
                chain_name),
        call. = FALSE
      )
    }
    ckpt <- readRDS(ckpt_path)

    man_win <- manifest$window
    ckpt_win <- ckpt$window
    if (is.null(man_win) || is.na(man_win)) {
      stop(sprintf("Run '%s' manifest.json is missing `window`", chain_name),
           call. = FALSE)
    }
    if (is.null(ckpt_win) || is.na(ckpt_win)) {
      stop(sprintf("Run '%s' checkpoint.rds is missing `window`", chain_name),
           call. = FALSE)
    }
    man_win <- as.integer(man_win)
    ckpt_win <- as.integer(ckpt_win)
    if (!identical(man_win, ckpt_win)) {
      stop(
        sprintf(
          "Run '%s' manifest window (%d) differs from checkpoint window (%d)",
          chain_name, man_win, ckpt_win
        ),
        call. = FALSE
      )
    }
    if (!is.null(analysis_window) && !is.na(analysis_window) &&
        !identical(as.integer(analysis_window), ckpt_win)) {
      stop(
        sprintf(
          "Run '%s' checkpoint window (%d) differs from analysis window (%d)",
          chain_name, ckpt_win, as.integer(analysis_window)
        ),
        call. = FALSE
      )
    }

    cargs <- resume_chain_args(
      analysis = analysis,
      run_dir = run_dir,
      manifest = manifest,
      chain_number = i,
      target_samples = target_samples,
      verbose = verbose,
      use_message = use_message,
      num_cores = num_cores,
      max_runtime = max_runtime
    )

    # Validates format_version, package_version, compiler_id, stdlib_id, window,
    # input_sha256, dimensions, state schema, and exact double check_llik/prior
    # without modifying any file on disk.
    invisible(mcmc_driver_restore(cargs, ckpt, window = man_win, sink = "window"))

    if (as.integer(ckpt$samples_target) > as.integer(target_samples)) {
      stop(
        sprintf(
          "Run '%s' checkpoint samples_target (%d) exceeds requested samples_per_chain (%d)",
          chain_name, as.integer(ckpt$samples_target), as.integer(target_samples)
        ),
        call. = FALSE
      )
    }

    needs_step <- !isTRUE(ckpt$burn_in_ended) ||
      as.integer(ckpt$burnin_done) < burnin ||
      as.integer(ckpt$samples_done) < as.integer(target_samples)
    manifest_needs_update <- !identical(
      as.integer(manifest$samples),
      as.integer(target_samples)
    )

    plans[[i]] <- list(
      chain_number = as.integer(i),
      chain_name = chain_name,
      run_dir = run_dir,
      manifest = manifest,
      checkpoint = ckpt,
      window = man_win,
      cargs = cargs,
      needs_step = needs_step,
      manifest_needs_update = manifest_needs_update
    )
  }

  plans
}

#' Resume or extend a MOIRE Parquet run store
#'
#' Continues an interrupted or killed Analysis store from each unfinished Run's
#' last committed Checkpoint, or extends a finished Analysis to a larger
#' `samples_per_chain`. Every refusal check (non-resumable exported store,
#' missing checkpoint, shorter `samples_per_chain`, disallowed options, build or
#' data hash mismatch, manifest/checkpoint `window` mismatch, or cache check
#' mismatch) runs before modifying any file on disk.
#'
#' @details Before stepping an unfinished or extended Run, `resume_mcmc()`
#' removes any uncommitted artifacts above the Checkpoint's
#' `last_closed_window` in strict order: `_closed/` commit markers first
#' (followed by syncing `_closed/`), then table Parquet files, then hidden
#' `.in-flight*` temporary files. Already-finished Runs that are not extended
#' and have no uncommitted artifacts are left untouched.
#'
#' On the Window grid (same build and `window`), resuming after a hard kill
#' produces draws identical to an uninterrupted run, and extending a completed
#' run whose original `samples_per_chain` was a multiple of `window` matches a
#' run asked for the longer length from the start. A Window closed early off
#' the grid by `max_runtime` or `SIGINT` canonicalizes unconditionally before
#' writing its Checkpoint and resumes validly from that state.
#'
#' @section Interrupts and Slurm:
#' During `resume_mcmc()`, `SIGINT` is checked once per sweep outside OpenMP
#' regions. When caught, the sampler canonicalizes caches, closes the Window
#' in flight (or writes an events-only Window at 0 sweeps), commits the marker
#' and Checkpoint, writes `interrupted` and `run_ended(status = "interrupted")`
#' events, and signals a classed `moire_interrupted` error naming
#' `resume_mcmc(path)`. An interrupt arriving while R is writing files is not
#' caught; atomic commits and `resume_mcmc()`'s crash recovery discard the
#' uncommitted Window and continue from the last committed Checkpoint.
#'
#' For Slurm preemption or wall-time handoff, run one process per chain (or a
#' job array writing per-chain stores such as `chain-01/`, `chain-02/`, ...),
#' request `#SBATCH --signal=INT@<seconds>` (for example `INT@120`), start R
#' via `exec Rscript` so `SIGINT` reaches R directly, and requeue calling
#' `resume_mcmc()` once the store exists. See
#' `data-raw/store_checks/slurm_store_example.sh`.
#'
#' @export
#'
#' @param path Path to an Analysis directory, a Run directory inside an
#'   Analysis (resolved to its parent Analysis), or a `moire_store` handle.
#' @param samples_per_chain `NULL` (default) to continue toward the store's
#'   current sample target, or a larger whole number to extend sampling. Passing
#'   a value below the existing target is refused.
#' @param verbose Optional logical override for per-Window progress output;
#'   `NULL` uses the store's saved setting.
#' @param use_message Optional logical override for emitting progress via
#'   [base::message()] rather than [base::cat()]; `NULL` uses the store's saved
#'   setting.
#' @param num_cores Optional positive integer override for parallel independent
#'   chains; `NULL` uses the store's saved setting.
#' @param max_runtime Optional non-negative numeric runtime limit in minutes
#'   (counted from this call; `Inf` for no limit); `NULL` uses the store's saved
#'   setting.
#' @param ... Disallowed. Passing any option other than the five runtime options
#'   above errors before touching any file.
#'
#' @return A `moire_store` handle opened on the Analysis directory (as returned
#'   by [open_moire_store()]).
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
#'   out_dir <- tempfile("moire_resume_")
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
#'   # Extend sampling without repeating burn-in
#'   store <- resume_mcmc(out_dir, samples_per_chain = 40, verbose = FALSE)
#'   print(store)
#'   unlink(out_dir, recursive = TRUE)
#' }
resume_mcmc <- function(path,
                        samples_per_chain = NULL,
                        verbose = NULL,
                        use_message = NULL,
                        num_cores = NULL,
                        max_runtime = NULL,
                        ...) {
  require_store_packages()

  extra <- list(...)
  if (length(extra) > 0L) {
    bad <- names(extra)
    bad_str <- if (is.null(bad) || any(!nzchar(bad))) {
      "additional arguments"
    } else {
      paste0("`", bad, "`", collapse = ", ")
    }
    stop(
      "resume_mcmc() does not accept ", bad_str,
      "; only `samples_per_chain`, `verbose`, `use_message`, `num_cores`, ",
      "and `max_runtime` may be changed on resume",
      call. = FALSE
    )
  }

  validate_resume_runtime_args(
    samples_per_chain = samples_per_chain,
    verbose = verbose,
    use_message = use_message,
    num_cores = num_cores,
    max_runtime = max_runtime
  )

  analysis_dir <- resolve_resume_analysis_dir(path)
  analysis <- readRDS(file.path(analysis_dir, "analysis.rds"))

  if (!identical(as.integer(analysis$format_version), STORE_FORMAT_VERSION)) {
    stop(
      sprintf(
        "Unsupported store format_version (%s); expected %d",
        as.character(analysis$format_version), STORE_FORMAT_VERSION
      ),
      call. = FALSE
    )
  }
  if (!isTRUE(analysis$resumable)) {
    stop(
      "Cannot resume an exported (non-resumable) MOIRE store (`resumable = FALSE`)",
      call. = FALSE
    )
  }

  sampler_args <- analysis$sampler_args
  current_samples <- as.integer(round(sampler_args$samples_per_chain))
  if (!is.null(samples_per_chain)) {
    req_samples <- as.integer(round(samples_per_chain))
    if (req_samples < current_samples) {
      stop(
        sprintf(
          "`samples_per_chain` (%d) is smaller than the current target (%d); resume_mcmc() can extend a run, not shorten it",
          req_samples, current_samples
        ),
        call. = FALSE
      )
    }
    target_samples <- req_samples
  } else {
    target_samples <- current_samples
  }

  verbose_eff <- if (is.null(verbose)) isTRUE(sampler_args$verbose) else isTRUE(verbose)
  use_message_eff <- if (is.null(use_message)) isTRUE(sampler_args$use_message) else isTRUE(use_message)
  num_cores_eff <- if (is.null(num_cores)) as.integer(sampler_args$num_cores) else as.integer(num_cores)
  max_runtime_eff <- if (is.null(max_runtime)) as.numeric(sampler_args$max_runtime) else as.numeric(max_runtime)

  extending <- target_samples > current_samples

  plans <- preflight_resume_runs(
    analysis_dir = analysis_dir,
    analysis = analysis,
    target_samples = target_samples,
    verbose = verbose_eff,
    use_message = use_message_eff,
    num_cores = num_cores_eff,
    max_runtime = max_runtime_eff
  )

  # All refusal checks have passed; safe to update metadata and recover Runs.
  if (extending) {
    analysis <- update_analysis_samples(analysis_dir, analysis, target_samples)
    sampler_args <- analysis$sampler_args
  }

  for (p in plans) {
    recover_run_dir(p$run_dir, p$checkpoint$last_closed_window)
    if (isTRUE(p$manifest_needs_update)) {
      update_run_manifest_samples(p$run_dir, p$manifest, target_samples)
    }
  }

  active_indices <- which(vapply(plans, function(p) isTRUE(p$needs_step), logical(1)))
  if (length(active_indices) > 0L) {
    if (length(active_indices) > 1L && num_cores_eff > 1L) {
      # Reclaim preflight MCMCDriver external pointers before mclapply() forks.
      gc(FALSE)
    }
    run_completed <- FALSE
    on.exit({
      if (!run_completed) {
        message(sprintf(
          "moire::resume_mcmc() did not complete. Continue it with resume_mcmc(\"%s\").",
          analysis_dir
        ))
      }
    }, add = TRUE)

    model <- analysis$model
    schema <- store_schema(model, sampler_args)

    resume_chain_worker <- function(i) {
      chain_start <- Sys.time()
      p <- plans[[i]]
      prior_resumes <- count_prior_resumes(p$run_dir)

      # Build the driver strictly inside the worker (never before a fork).
      restored <- mcmc_driver_restore(
        p$cargs,
        p$checkpoint,
        window = p$window,
        sink = "window"
      )
      driver <- restored$driver
      if (target_samples > as.integer(p$checkpoint$samples_target)) {
        mcmc_driver_extend(driver, target_samples)
      }

      run_resumed <- make_run_resumed_event(
        from_window = p$checkpoint$last_closed_window,
        from_iteration = p$checkpoint$sweeps_done,
        target_samples = target_samples,
        resumes = prior_resumes + 1L
      )

      run_store_chain_loop(
        driver = driver,
        run_dir = p$run_dir,
        chain_number = p$chain_number,
        model = model,
        sampler_args = sampler_args,
        schema = schema,
        initial_events = list(run_resumed),
        verbose = verbose_eff,
        use_message = use_message_eff,
        start_time = chain_start,
        resume_path = analysis_dir
      )
    }

    tryCatch(
      run_store_chains(
        chain_indices = active_indices,
        worker_fn = resume_chain_worker,
        num_cores = num_cores_eff,
        sample_ids = plans[[1L]]$cargs$sample_ids,
        loci = plans[[1L]]$cargs$loci
      ),
      moire_interrupted = function(e) {
        run_completed <<- TRUE
        stop(e)
      }
    )
    run_completed <- TRUE
  }

  open_moire_store(analysis_dir)
}
