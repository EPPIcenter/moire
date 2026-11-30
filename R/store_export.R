# Export an in-memory moire_fit to the windowed Parquet Run store layout.

#' Export a fitted MOIRE object to a Parquet run store
#'
#' Writes an in-memory `moire_fit` returned by [run_mcmc()] as a multi-chain
#' Analysis directory matching the MOIRE run store layout. Exported stores are
#' marked `resumable = FALSE`, hold sampling Windows only, and contain no
#' checkpoint files.
#'
#' @export
#'
#' @param fit A `moire_fit` returned by [run_mcmc()].
#' @param output_dir Path to a new or empty directory where the Analysis store
#'   will be written. Errors without writing if `output_dir` is non-empty.
#' @param window Positive integer Window size in sweeps (must be a multiple of
#'   `thin`). Defaults to the smallest multiple of `thin` at or above 250.
#'
#' @return A `moire_store` handle opened on `output_dir` (as returned by
#'   [open_moire_store()]).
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
#'   fit <- run_mcmc(
#'     sim,
#'     burnin = 20,
#'     samples_per_chain = 20,
#'     pt_chains = 1L,
#'     verbose = FALSE,
#'     seed = 1
#'   )
#'   out_dir <- tempfile("moire_export_")
#'   store <- export_parquet(fit, out_dir, window = 10L)
#'   print(store)
#'   head(summarize_effective_coi(store))
#'   unlink(out_dir, recursive = TRUE)
#' }
export_parquet <- function(fit, output_dir, window = NULL) {
  require_store_packages()
  if (!inherits(fit, "moire_fit")) {
    stop("`fit` must be a `moire_fit` object returned by `run_mcmc()`",
         call. = FALSE)
  }
  model <- fit_model(fit)
  sampler_args <- fit$sampler_args
  if (is.null(sampler_args)) {
    stop("`fit` is missing `sampler_args`", call. = FALSE)
  }
  if (!is.character(output_dir) || length(output_dir) != 1L ||
      is.na(output_dir) || !nzchar(output_dir)) {
    stop("`output_dir` must be a single non-empty directory path", call. = FALSE)
  }
  check_empty_output_dir(output_dir)

  thin <- model$thin
  window <- validate_store_window(window, thin)
  schema <- store_schema(model, sampler_args)

  n_chains <- length(fit$chains)
  chain_names <- sprintf("chain-%02d", seq_len(n_chains))
  sha <- compute_store_input_sha256(fit$args$data, model, sampler_args)
  started_at <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  analysis_id <- make_store_id(sha, started_at)

  store_dir_create(output_dir)
  write_analysis_metadata(
    output_dir = output_dir,
    analysis_id = analysis_id,
    input_sha256 = sha,
    call_args = fit$args[setdiff(names(fit$args), "data")],
    model = model,
    sampler_args = sampler_args,
    seed = fit$seed,
    chain_seeds = fit$chain_seeds,
    chains = chain_names,
    resumable = FALSE
  )

  for (i in seq_len(n_chains)) {
    run_dir <- file.path(output_dir, chain_names[[i]])
    store_dir_create(run_dir)
    chain_seed <- if (!is.null(fit$chain_seeds) && length(fit$chain_seeds) >= i) {
      as.integer(fit$chain_seeds[[i]])
    } else if (!is.null(fit$seed)) {
      as.integer(fit$seed)
    } else {
      NA_integer_
    }
    export_single_run(
      run_dir = run_dir,
      run_id = paste0(analysis_id, "-", chain_names[[i]]),
      chain_number = i,
      chain_seed = chain_seed,
      started_at = started_at,
      input_sha256 = sha,
      fit = fit,
      chain = fit$chains[[i]],
      model = model,
      sampler_args = sampler_args,
      window = window,
      schema = schema
    )
  }

  open_moire_store(output_dir)
}

check_empty_output_dir <- function(output_dir) {
  if (file.exists(output_dir) && !dir.exists(output_dir)) {
    stop("`output_dir` exists and is not a directory: ", output_dir,
         call. = FALSE)
  }
  if (dir.exists(output_dir)) {
    existing <- list.files(output_dir, all.files = TRUE, no.. = TRUE)
    if (length(existing) > 0L) {
      stop("`output_dir` is not empty: ", output_dir, call. = FALSE)
    }
  }
  invisible(TRUE)
}

store_engine_version <- function() {
  as.character(utils::packageVersion("moire"))
}

store_git_commit <- function() {
  desc <- tryCatch(utils::packageDescription("moire"), error = function(e) NULL)
  if (is.list(desc)) {
    for (field in c("RemoteSha", "GithubSHA1", "git_commit")) {
      val <- desc[[field]]
      if (is.character(val) && length(val) == 1L && nzchar(val)) {
        return(val)
      }
    }
  }
  NULL
}

make_store_id <- function(sha, started_at) {
  stamp <- gsub("[^0-9T]", "", started_at)
  sprintf("moire-%s-%s-%d", stamp, substr(sha, 1L, 8L), Sys.getpid())
}

compute_store_input_sha256 <- function(data, model, sampler_args) {
  hash_args <- sampler_args
  hash_args$data <- data$data
  hash_args$read_counts <- if (identical(model$observation, "counts")) {
    data$read_counts
  } else {
    NULL
  }
  input_sha256(hash_args)
}

# Sanitize an R list for analysis.json: drop matrices and encode Inf/-Inf as
# strings, preserving plain JSON scalars/arrays.
sanitize_for_json <- function(x) {
  if (is.null(x) || is.matrix(x) || is.array(x)) {
    return(NULL)
  }
  if (is.list(x)) {
    out <- lapply(x, sanitize_for_json)
    keep <- !vapply(x, function(el) is.matrix(el) || is.array(el), logical(1))
    return(out[keep])
  }
  if (is.numeric(x)) {
    if (any(is.infinite(x))) {
      res <- as.character(x)
      res[is.na(x) | is.nan(x)] <- NA_character_
      return(res)
    }
    x[is.nan(x)] <- NA_real_
    return(x)
  }
  x
}

write_analysis_metadata <- function(output_dir, analysis_id, input_sha256,
                                    call_args, model, sampler_args,
                                    seed, chain_seeds, chains, resumable) {
  sampler_args_clean <- sampler_args[setdiff(names(sampler_args), "output_dir")]
  engine_version <- store_engine_version()
  git_commit <- store_git_commit()

  analysis_rds <- list(
    format_version = STORE_FORMAT_VERSION,
    analysis_id = analysis_id,
    engine = "moire",
    engine_version = engine_version,
    git_commit = git_commit,
    input_sha256 = input_sha256,
    call_args = call_args,
    model = model,
    sampler_args = sampler_args_clean,
    seed = seed,
    chain_seeds = chain_seeds,
    chains = chains,
    resumable = isTRUE(resumable)
  )
  write_rds_atomic(file.path(output_dir, "analysis.rds"), analysis_rds,
                   compress = FALSE)

  analysis_json <- list(
    format_version = STORE_FORMAT_VERSION,
    analysis_id = analysis_id,
    engine = "moire",
    engine_version = engine_version,
    git_commit = git_commit,
    input_sha256 = input_sha256,
    model = sanitize_for_json(model),
    sampler_args = sanitize_for_json(sampler_args_clean),
    seed = seed,
    chain_seeds = if (is.null(chain_seeds)) NULL else I(as.integer(chain_seeds)),
    chains = I(as.character(chains)),
    resumable = isTRUE(resumable)
  )
  write_json_atomic(file.path(output_dir, "analysis.json"), analysis_json,
                    pretty = TRUE)
  invisible(analysis_rds)
}

write_run_manifest <- function(run_dir, run_id, started_at, input_sha256,
                               chain_number, chain_seed, model, sampler_args,
                               window, resumable, started_from = NULL) {
  burnin <- as.integer(sampler_args$burnin)
  samples_target <- as.integer(round(sampler_args$samples_per_chain))
  clone_formation_sweeps <- if (isTRUE(model$clone_sharing)) {
    as.integer(floor(sampler_args$clone_formation_fraction * burnin))
  } else {
    0L
  }
  manifest <- list(
    format_version = STORE_FORMAT_VERSION,
    run_id = run_id,
    started_at = started_at,
    engine = "moire",
    engine_version = store_engine_version(),
    git_commit = store_git_commit(),
    input_sha256 = input_sha256,
    seed = if (is.null(chain_seed) || is.na(chain_seed)) NULL else as.integer(chain_seed),
    burn_in = burnin,
    samples = samples_target,
    chains = length(sampler_args$pt_chains),
    thin = as.integer(model$thin),
    window = as.integer(window),
    started_from = started_from,
    moire = list(
      chain_number = as.integer(chain_number),
      resumable = isTRUE(resumable),
      record_latent_genotypes = isTRUE(sampler_args$record_latent_genotypes),
      record_data_llik = FALSE,
      clone_formation_sweeps = clone_formation_sweeps
    )
  )
  write_json_atomic(file.path(run_dir, "manifest.json"), manifest, pretty = TRUE)
  invisible(manifest)
}

write_run_structure <- function(run_dir, fit, chain, model, sampler_args, schema) {
  write_run_structure_data(
    run_dir = run_dir,
    data = fit$args$data,
    model = model,
    sampler_args = sampler_args,
    schema = schema,
    observed_coi = if (!is.null(chain)) chain$observed_coi else NULL
  )
}

write_run_structure_data <- function(run_dir, data, model, sampler_args, schema,
                                     observed_coi = NULL) {
  struct_dir <- file.path(run_dir, "structure")
  store_dir_create(struct_dir)

  sample_ids <- as.character(data$sample_ids)
  n_samples <- length(sample_ids)
  loci <- as.character(data$loci)
  n_loci <- length(loci)
  is_missing <- sampler_args$is_missing

  obs_coi <- if (!is.null(observed_coi)) {
    as.integer(observed_coi)
  } else {
    as.integer(calculate_naive_coi(data$data))
  }
  fixed <- isTRUE(model$fixed_labels)
  site_idx <- if (fixed) {
    as.integer(sampler_args$population_labels)
  } else {
    rep(NA_integer_, n_samples)
  }
  site <- if (fixed) {
    as.character(sampler_args$sites[site_idx])
  } else {
    rep(NA_character_, n_samples)
  }

  samples_df <- data.frame(
    sample_idx = seq_len(n_samples),
    sample_id = sample_ids,
    site_idx = site_idx,
    site = site,
    observed_coi = obs_coi,
    stringsAsFactors = FALSE
  )
  write_parquet_atomic(
    file.path(struct_dir, "samples.parquet"),
    samples_df,
    schema[["structure/samples"]]
  )

  alleles_per_locus <- lapply(seq_len(n_loci), function(l) {
    names_or_idxs(data$data[[l]][[1]])
  })
  n_alleles <- vapply(alleles_per_locus, length, integer(1))
  loci_df <- data.frame(
    locus_idx = rep(seq_len(n_loci), times = n_alleles),
    locus = rep(loci, times = n_alleles),
    allele_idx = unlist(lapply(n_alleles, seq_len), use.names = FALSE),
    allele = unlist(alleles_per_locus, use.names = FALSE),
    stringsAsFactors = FALSE
  )
  write_parquet_atomic(
    file.path(struct_dir, "loci.parquet"),
    loci_df,
    schema[["structure/loci"]]
  )

  has_counts <- identical(model$observation, "counts")
  obs_parts <- lapply(seq_len(n_loci), function(l) {
    a_l <- n_alleles[[l]]
    df <- data.frame(
      sample_idx = rep(seq_len(n_samples), each = a_l),
      locus_idx = rep(as.integer(l), n_samples * a_l),
      allele_idx = rep(seq_len(a_l), times = n_samples),
      present = as.integer(unlist(data$data[[l]], use.names = FALSE)),
      missing = rep(as.logical(is_missing[l, ]), each = a_l),
      stringsAsFactors = FALSE
    )
    if (has_counts) {
      df$reads <- as.numeric(unlist(data$read_counts[[l]], use.names = FALSE))
    }
    df
  })
  obs_df <- do.call(rbind, obs_parts)
  rownames(obs_df) <- NULL
  write_parquet_atomic(
    file.path(struct_dir, "observations.parquet"),
    obs_df,
    schema[["structure/observations"]]
  )

  if (has_counts && !is.null(data$depth)) {
    depth_df <- data.frame(
      sample_idx = rep(seq_len(n_samples), each = n_loci),
      locus_idx = rep(seq_len(n_loci), times = n_samples),
      depth = as.numeric(data$depth),
      stringsAsFactors = FALSE
    )
    write_parquet_atomic(
      file.path(struct_dir, "depth.parquet"),
      depth_df,
      schema[["structure/depth"]]
    )
  }

  samplers_df <- active_samplers_table(model, sampler_args)
  write_parquet_atomic(
    file.path(struct_dir, "samplers.parquet"),
    samplers_df,
    schema[["structure/samplers"]]
  )

  export_structure_populations(run_dir, NULL, model, sampler_args, schema)
  invisible(struct_dir)
}

encode_event_payload <- function(payload) {
  as.character(jsonlite::toJSON(
    payload,
    auto_unbox = TRUE,
    na = "null",
    null = "null",
    digits = NA
  ))
}

build_burn_in_ended_payload <- function(chain) {
  temps <- as.numeric(chain$temp_gradient)
  n_pt <- length(temps)

  schedules <- lapply(seq_len(n_pt), function(r) {
    ls <- chain$label_schedule[[r]]
    get_num <- function(nm) {
      val <- if (!is.null(ls) && nm %in% names(ls)) as.numeric(ls[[nm]]) else NA_real_
      if (is.nan(val)) NA_real_ else val
    }
    gi <- if (!is.null(ls) && "gibbs_interval" %in% names(ls)) {
      as.integer(ls[["gibbs_interval"]])
    } else {
      NA_integer_
    }
    list(
      gibbs_interval = gi,
      use_mh = isTRUE(!is.na(gi) && gi > 1L),
      velocity_gibbs = get_num("velocity_gibbs"),
      velocity_mixed = get_num("velocity_mixed"),
      switches_gibbs = get_num("switches_gibbs"),
      switches_mh = get_num("switches_mh"),
      cost_gibbs = get_num("cost_gibbs"),
      cost_mh = get_num("cost_mh"),
      cost_other = get_num("cost_other")
    )
  })

  variances <- if (!is.null(chain$sampling_variances)) {
    lapply(chain$sampling_variances, sanitize_for_json)
  } else {
    vector("list", n_pt)
  }

  list(
    temperatures = I(temps),
    label_schedule = schedules,
    sampling_variances = variances
  )
}

sum_nested_count <- function(x) {
  if (is.null(x) || !length(x)) {
    return(0)
  }
  sum(as.numeric(unlist(x, use.names = FALSE)))
}

export_acceptance_block <- function(chain, window, model, sampler_args) {
  rates <- chain$acceptance_rates
  if (is.null(rates) || !length(rates)) {
    return(data.frame(
      window = numeric(0),
      phase = character(0),
      tempered_chain = numeric(0),
      sampler = character(0),
      accepted = numeric(0),
      proposed = numeric(0),
      stringsAsFactors = FALSE
    ))
  }

  rows <- list()
  add_row <- function(tc, sampler, accepted, proposed = NA_real_) {
    rows[[length(rows) + 1L]] <<- data.frame(
      window = as.numeric(window),
      phase = "sampling",
      tempered_chain = as.numeric(tc),
      sampler = sampler,
      accepted = as.numeric(accepted),
      proposed = as.numeric(proposed),
      stringsAsFactors = FALSE
    )
  }

  for (r in seq_along(rates)) {
    ar <- rates[[r]]
    tc <- r - 1L
    if (!is.null(ar$allele_freq_accept)) {
      add_row(tc, "allele_freq", sum_nested_count(ar$allele_freq_accept))
    }
    if (!is.null(ar$coi_accept)) {
      add_row(tc, "coi", sum_nested_count(ar$coi_accept))
    }
    if (!is.null(ar$eps_neg_accept)) {
      add_row(tc, "eps_neg", sum_nested_count(ar$eps_neg_accept))
    }
    if (!is.null(ar$eps_pos_accept)) {
      add_row(tc, "eps_pos", sum_nested_count(ar$eps_pos_accept))
    }
    if (!is.null(ar$eff_coi_accept)) {
      add_row(tc, "eff_coi", sum_nested_count(ar$eff_coi_accept))
    }
    if (!is.null(ar$full_sample_accept)) {
      add_row(tc, "full_sample", sum_nested_count(ar$full_sample_accept))
    }
    if (!is.null(ar$mean_coi_accept)) {
      add_row(tc, "mean_coi", sum_nested_count(ar$mean_coi_accept))
    }
    if (!is.null(ar$drift_accept)) {
      add_row(tc, "drift", sum_nested_count(ar$drift_accept))
    }
    if (!is.null(ar$ancestral_freq_accept)) {
      add_row(tc, "ancestral_freq", sum_nested_count(ar$ancestral_freq_accept))
    }
    if (!is.null(ar$drift_hyper_accept) && length(ar$drift_hyper_accept) >= 2L) {
      add_row(tc, "drift_mean", ar$drift_hyper_accept[[1]])
      add_row(tc, "drift_conc", ar$drift_hyper_accept[[2]])
    }
    if (!is.null(ar$split_accept)) {
      add_row(tc, "split", ar$split_accept, or_default(ar$split_attempt, NA_real_))
    }
    if (!is.null(ar$split_blocked)) {
      add_row(tc, "split_blocked", ar$split_blocked)
    }
    if (!is.null(ar$label_accept)) {
      add_row(tc, "label", ar$label_accept, or_default(ar$label_attempt, NA_real_))
    }
    if (!is.null(ar$merge_accept)) {
      add_row(tc, "merge", ar$merge_accept, or_default(ar$merge_attempt, NA_real_))
    }
    if (!is.null(ar$founder_mismatch_accept)) {
      add_row(tc, "founder_mismatch", ar$founder_mismatch_accept)
    }
    if (!is.null(ar$founder_phase_accept)) {
      add_row(tc, "founder_phase", ar$founder_phase_accept,
              or_default(ar$founder_phase_attempt, NA_real_))
    }
    if (!is.null(ar$clone_group_attempt)) {
      add_row(tc, "clone_group", or_default(ar$clone_group_moves, NA_real_),
              ar$clone_group_attempt)
    }
    if (!is.null(ar$clone_group_capped)) {
      add_row(tc, "clone_group_capped", ar$clone_group_capped)
    }
    for (kin in c("kin_carrier", "kin_member", "kin_pair", "kin_sib")) {
      acc_nm <- paste0(kin, "_accept")
      att_nm <- paste0(kin, "_attempt")
      if (!is.null(ar[[acc_nm]])) {
        add_row(tc, kin, ar[[acc_nm]], or_default(ar[[att_nm]], NA_real_))
      }
    }
    if (!is.null(ar$group_drift_accept)) {
      add_row(tc, "group_drift", ar$group_drift_accept)
    }
    if (!is.null(ar$clone_split_accept)) {
      add_row(tc, "clone_split", ar$clone_split_accept,
              or_default(ar$clone_split_attempt, NA_real_))
    }
    if (!is.null(ar$clone_merge_accept)) {
      add_row(tc, "clone_merge", ar$clone_merge_accept,
              or_default(ar$clone_merge_attempt, NA_real_))
    }
    if (!is.null(ar$group_status_accept)) {
      add_row(tc, "group_status", ar$group_status_accept,
              or_default(ar$group_status_attempt, NA_real_))
    }
  }

  if (!length(rows)) {
    return(data.frame(
      window = numeric(0),
      phase = character(0),
      tempered_chain = numeric(0),
      sampler = character(0),
      accepted = numeric(0),
      proposed = numeric(0),
      stringsAsFactors = FALSE
    ))
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

export_swaps_block <- function(chain, window, burnin_done, samples_done) {
  n_pairs <- length(chain$swap_acceptances)
  if (n_pairs == 0L) {
    return(data.frame(
      window = numeric(0),
      phase = character(0),
      temperature_pair = numeric(0),
      accepted = numeric(0),
      attempted = numeric(0),
      barrier = numeric(0),
      stringsAsFactors = FALSE
    ))
  }
  pairs <- seq.int(0L, n_pairs - 1L)
  # Even/odd swap schedule: MCMC::even_swap starts at true (1) on burn-in sweep
  # 0 and flips each sweep, so sampling sweep s (0-based) swaps pairs matching
  # (burnin_done + s + 1L) %% 2L.
  attempted <- vapply(pairs, function(k) {
    if (samples_done <= 0L) return(0)
    steps <- seq.int(0L, samples_done - 1L)
    as.numeric(sum(((burnin_done + steps + 1L) %% 2L) == (k %% 2L)))
  }, numeric(1))
  barriers <- as.numeric(chain$swap_barriers)
  barriers[!is.finite(barriers)] <- NA_real_

  data.frame(
    window = rep(as.numeric(window), n_pairs),
    phase = rep("sampling", n_pairs),
    temperature_pair = as.numeric(pairs),
    accepted = as.numeric(chain$swap_acceptances),
    attempted = attempted,
    barrier = barriers,
    stringsAsFactors = FALSE
  )
}

export_single_run <- function(run_dir, run_id, chain_number, chain_seed,
                              started_at, input_sha256, fit, chain, model,
                              sampler_args, window, schema) {
  write_run_manifest(
    run_dir = run_dir,
    run_id = run_id,
    started_at = started_at,
    input_sha256 = input_sha256,
    chain_number = chain_number,
    chain_seed = chain_seed,
    model = model,
    sampler_args = sampler_args,
    window = window,
    resumable = FALSE
  )
  write_run_structure(run_dir, fit, chain, model, sampler_args, schema)

  thin <- as.integer(model$thin)
  burnin <- as.integer(sampler_args$burnin)
  n_samples <- length(fit$args$data$sample_ids)
  n_loci <- length(fit$args$data$loci)
  k_pop <- as.integer(model$num_populations)
  n_pt <- length(sampler_args$pt_chains)

  n_recorded <- length(chain$coi[[1]])
  samples_done <- if (!is.null(chain$llik_sample) && length(chain$llik_sample) > 0L) {
    length(chain$llik_sample)
  } else if (n_recorded > 0L) {
    (n_recorded - 1L) * thin + 1L
  } else {
    0L
  }
  burnin_done <- if (!is.null(chain$llik_burnin)) length(chain$llik_burnin) else burnin

  rec_steps <- if (n_recorded > 0L) (seq_len(n_recorded) - 1L) * thin else integer(0)
  sweep_idx_all <- rec_steps + 1L

  llik_rec <- if (length(chain$llik_sample) >= max(c(0L, sweep_idx_all))) {
    as.numeric(chain$llik_sample[sweep_idx_all])
  } else {
    rep(NA_real_, n_recorded)
  }
  prior_rec <- if (length(chain$prior_sample) >= max(c(0L, sweep_idx_all))) {
    as.numeric(chain$prior_sample[sweep_idx_all])
  } else {
    rep(NA_real_, n_recorded)
  }
  post_rec <- if (length(chain$posterior_sample) >= max(c(0L, sweep_idx_all))) {
    as.numeric(chain$posterior_sample[sweep_idx_all])
  } else {
    rep(NA_real_, n_recorded)
  }

  # Precompute per-sample effective COI once per chain using the summary helper.
  ecoi_by_sample <- lapply(seq_len(n_samples), function(s) {
    as.numeric(sample_effective_coi(chain, s, model))
  })
  has_rel <- !identical(model$within_host, "independent_strains")
  n_alleles <- vapply(seq_len(n_loci), function(l) {
    length(fit$args$data$data[[l]][[1]])
  }, integer(1))

  n_windows <- max(1L, as.integer(ceiling(samples_done / window)))
  now_utc <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")

  for (w in seq.int(0L, n_windows - 1L)) {
    step_start <- w * window
    step_end <- if (samples_done > 0L) {
      min((w + 1L) * window - 1L, samples_done - 1L)
    } else {
      -1L
    }
    first_iter <- if (samples_done > 0L) burnin + step_start + 1L else burnin
    last_iter <- if (samples_done > 0L) burnin + step_end + 1L else burnin

    step_indices <- which(rec_steps >= step_start & rec_steps <= step_end)
    n_w <- length(step_indices)
    iterations <- as.numeric(burnin + rec_steps[step_indices] + 1L)

    tables <- list()

    # run_scalars
    if (n_w > 0L) {
      rs <- data.frame(
        iteration = iterations,
        phase = rep("sampling", n_w),
        window = rep(as.numeric(w), n_w),
        likelihood = llik_rec[step_indices],
        prior = prior_rec[step_indices],
        posterior = post_rec[step_indices],
        stringsAsFactors = FALSE
      )
      if (!isTRUE(model$population_coi)) {
        rs$lam_coi <- as.numeric(chain$lam_coi[step_indices])
        rs$mean_coi <- as.numeric(chain$mean_coi[step_indices])
      }
      tables$run_scalars <- rs
    } else {
      tables$run_scalars <- empty_table_for_schema(schema$run_scalars)
    }

    # samples
    if (n_w > 0L) {
      coi_mat <- vapply(seq_len(n_samples), function(s) {
        as.integer(chain$coi[[s]][step_indices])
      }, integer(n_w))
      if (n_w == 1L) coi_mat <- matrix(coi_mat, nrow = 1L)
      ecoi_mat <- vapply(seq_len(n_samples), function(s) {
        ecoi_by_sample[[s]][step_indices]
      }, numeric(n_w))
      if (n_w == 1L) ecoi_mat <- matrix(ecoi_mat, nrow = 1L)
      ep_mat <- vapply(seq_len(n_samples), function(s) {
        as.numeric(chain$eps_pos[[s]][step_indices])
      }, numeric(n_w))
      if (n_w == 1L) ep_mat <- matrix(ep_mat, nrow = 1L)
      en_mat <- vapply(seq_len(n_samples), function(s) {
        as.numeric(chain$eps_neg[[s]][step_indices])
      }, numeric(n_w))
      if (n_w == 1L) en_mat <- matrix(en_mat, nrow = 1L)

      # t(mat) puts samples in rows and steps in cols so as.vector() is
      # step-major (iteration outer, sample_idx inner).
      samp_df <- data.frame(
        iteration = rep(iterations, each = n_samples),
        phase = rep("sampling", n_w * n_samples),
        window = rep(as.numeric(w), n_w * n_samples),
        sample_idx = rep(seq_len(n_samples), times = n_w),
        coi = as.integer(as.vector(t(coi_mat))),
        stringsAsFactors = FALSE
      )
      if (has_rel) {
        rel_mat <- vapply(seq_len(n_samples), function(s) {
          as.numeric(chain$relatedness[[s]][step_indices])
        }, numeric(n_w))
        if (n_w == 1L) rel_mat <- matrix(rel_mat, nrow = 1L)
        samp_df$relatedness <- as.numeric(as.vector(t(rel_mat)))
      }
      samp_df$effective_coi <- as.numeric(as.vector(t(ecoi_mat)))
      samp_df$eps_pos <- as.numeric(as.vector(t(ep_mat)))
      samp_df$eps_neg <- as.numeric(as.vector(t(en_mat)))
      tables$samples <- samp_df
    } else {
      tables$samples <- empty_table_for_schema(schema$samples)
    }

    # allele_frequencies
    if (n_w > 0L) {
      af_parts <- vector("list", k_pop * n_loci)
      idx <- 0L
      for (k in seq_len(k_pop)) {
        for (l in seq_len(n_loci)) {
          idx <- idx + 1L
          a_l <- n_alleles[[l]]
          vals <- as.numeric(unlist(
            chain$allele_freqs[[k]][[l]][step_indices],
            use.names = FALSE
          ))
          af_parts[[idx]] <- data.frame(
            iteration = rep(iterations, each = a_l),
            phase = rep("sampling", n_w * a_l),
            window = rep(as.numeric(w), n_w * a_l),
            population = rep(as.integer(k), n_w * a_l),
            locus_idx = rep(as.integer(l), n_w * a_l),
            allele_idx = rep(seq_len(a_l), times = n_w),
            frequency = vals,
            stringsAsFactors = FALSE
          )
        }
      }
      af_df <- do.call(rbind, af_parts)
      ord <- order(af_df$iteration, af_df$population, af_df$locus_idx, af_df$allele_idx)
      af_df <- af_df[ord, , drop = FALSE]
      rownames(af_df) <- NULL
      tables$allele_frequencies <- af_df
    } else {
      tables$allele_frequencies <- empty_table_for_schema(schema$allele_frequencies)
    }

    # Feature-specific disjoint area hooks
    tables <- export_populations(
      fit = fit, chain = chain, step_indices = step_indices,
      iterations = iterations, window = w, tables = tables,
      model = model, sampler_args = sampler_args
    )
    tables <- export_clones(
      fit = fit, chain = chain, step_indices = step_indices,
      iterations = iterations, window = w, tables = tables,
      model = model, sampler_args = sampler_args
    )

    # Exported fits do not store non-cold tempered-chain traces; chains is 0 rows.
    if (n_pt > 1L) {
      tables$chains <- empty_table_for_schema(schema$chains)
    }

    # Cumulative acceptance and swaps blocks in the final Window only.
    is_last <- (w == n_windows - 1L)
    if (is_last) {
      tables$acceptance <- export_acceptance_block(chain, w, model, sampler_args)
      if (n_pt > 1L) {
        tables$swaps <- export_swaps_block(chain, w, burnin_done, samples_done)
      }
    } else {
      tables$acceptance <- empty_table_for_schema(schema$acceptance)
      if (n_pt > 1L) {
        tables$swaps <- empty_table_for_schema(schema$swaps)
      }
    }

    # Events for this Window
    ev_rows <- list()
    add_event <- function(iter, type, payload) {
      ev_rows[[length(ev_rows) + 1L]] <<- data.frame(
        iteration = as.numeric(iter),
        phase = "sampling",
        window = as.numeric(w),
        wall_time = now_utc,
        type = type,
        payload = encode_event_payload(payload),
        stringsAsFactors = FALSE
      )
    }
    if (w == 0L) {
      add_event(first_iter, "run_started", list(
        seed = chain_seed,
        burn_in = burnin,
        samples = as.integer(round(sampler_args$samples_per_chain)),
        thin = thin,
        window = as.integer(window),
        pt_chains = n_pt
      ))
      add_event(burnin, "burn_in_ended", build_burn_in_ended_payload(chain))
    }
    add_event(last_iter, "window_closed", list(
      first_iteration = first_iter,
      last_iteration = last_iter,
      recorded_rows = n_w,
      seconds = 0
    ))
    if (is_last) {
      max_rt <- isTRUE(chain$max_runtime_reached)
      add_event(last_iter, "run_ended", list(
        status = if (max_rt) "max_runtime" else "completed",
        max_runtime_reached = max_rt,
        seconds = as.numeric(or_default(chain$total_runtime, 0)) * 60
      ))
    }
    ev_df <- do.call(rbind, ev_rows)
    rownames(ev_df) <- NULL
    tables$events <- ev_df

    commit_window(
      run_dir = run_dir,
      window = w,
      tables = tables,
      meta = list(
        first_iteration = first_iter,
        last_iteration = last_iter,
        phase = "sampling",
        recorded_rows = n_w
      ),
      schema = schema
    )
  }

  invisible(run_dir)
}

empty_table_for_schema <- function(table_def) {
  cols <- lapply(table_def$columns, function(spec) {
    if (is.list(spec)) {
      if (identical(spec[[1]], "LIST")) {
        return(list())
      }
      return(integer(0))
    }
    switch(spec,
      INT64 = numeric(0),
      INT32 = integer(0),
      FLOAT = numeric(0),
      DOUBLE = numeric(0),
      STRING = character(0),
      BOOLEAN = logical(0),
      numeric(0)
    )
  })
  df <- as.data.frame(
    cols[!vapply(cols, is.list, logical(1))],
    stringsAsFactors = FALSE
  )
  for (nm in names(cols)) {
    if (is.list(cols[[nm]])) {
      df[[nm]] <- list()
    }
  }
  df[names(cols)]
}

or_default <- function(x, y) {
  if (is.null(x)) y else x
}
