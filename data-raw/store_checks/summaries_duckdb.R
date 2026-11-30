#!/usr/bin/env Rscript
# Benchmark comparing DuckDB SQL summaries against the fit_view() R path on a
# synthetic Namibia-scale Parquet run store written directly through the store
# writer (no sampler run).
#
# Checks every summary with a DuckDB SQL path:
#   - relative numeric parity within 1e-12 (exact match on keys, types, order)
#   - bit-identical results between 1 and 4 DuckDB threads
#   - wall time and speed-up for R vs DuckDB (1 thread and 4 threads)
#   - peak RSS (Linux VmHWM; NA on macOS)

if (requireNamespace("pkgload", quietly = TRUE) && file.exists("DESCRIPTION")) {
  pkgload::load_all(quiet = TRUE)
} else {
  library(moire)
}

for (pkg in c("nanoparquet", "jsonlite", "DBI", "duckdb")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("Package `%s` is required to run this benchmark", pkg),
         call. = FALSE)
  }
}

PARITY_REL_TOL <- 1e-12

usage <- function() {
  cat(paste0(
    "Usage: Rscript data-raw/store_checks/summaries_duckdb.R [options]\n",
    "  --out <dir>       Output directory for the synthetic store (default: temp dir)\n",
    "  --samples <int>   Number of samples (default: 2585)\n",
    "  --loci <int>      Number of loci (default: 26)\n",
    "  --alleles <int>   Alleles per locus (default: 6)\n",
    "  --chains <int>    Number of independent Runs (default: 4)\n",
    "  --draws <int>     Sampling draws per Run (default: 400)\n",
    "  --window <int>    Sweeps per Window (default: 50)\n",
    "  --K <int>         Number of populations (default: 3; supports 1 or >= 2)\n",
    "  --seed <int>      RNG seed (default: 1101)\n",
    "  --help            Show this help message\n"
  ))
}

parse_pos_int <- function(flag, val) {
  num <- suppressWarnings(as.numeric(val))
  if (is.na(num) || !is.finite(num) || num < 1 || num != floor(num) ||
      num > .Machine$integer.max) {
    stop(sprintf("%s must be a positive integer, got: %s", flag, val),
         call. = FALSE)
  }
  as.integer(num)
}

parse_cli_args <- function(args) {
  cfg <- list(
    out = NULL,
    samples = 2585L,
    loci = 26L,
    alleles = 6L,
    chains = 4L,
    draws = 400L,
    window = 50L,
    K = 3L,
    seed = 1101L
  )
  i <- 1L
  n <- length(args)
  while (i <= n) {
    arg <- args[[i]]
    if (arg %in% c("-h", "--help")) {
      usage()
      quit(status = 0L, save = "no")
    }
    if (grepl("^--[^=]+=", arg)) {
      parts <- strsplit(arg, "=", fixed = TRUE)[[1L]]
      flag <- parts[[1L]]
      val <- paste(parts[-1L], collapse = "=")
      i <- i + 1L
    } else {
      if (i == n) {
        stop(sprintf("Missing value for argument: %s", arg), call. = FALSE)
      }
      flag <- arg
      val <- args[[i + 1L]]
      i <- i + 2L
    }
    if (flag == "--out") {
      cfg$out <- val
    } else if (flag == "--samples") {
      cfg$samples <- parse_pos_int(flag, val)
    } else if (flag == "--loci") {
      cfg$loci <- parse_pos_int(flag, val)
    } else if (flag == "--alleles") {
      cfg$alleles <- parse_pos_int(flag, val)
    } else if (flag == "--chains") {
      cfg$chains <- parse_pos_int(flag, val)
    } else if (flag == "--draws") {
      cfg$draws <- parse_pos_int(flag, val)
    } else if (flag == "--window") {
      cfg$window <- parse_pos_int(flag, val)
    } else if (flag == "--K") {
      cfg$K <- parse_pos_int(flag, val)
    } else if (flag == "--seed") {
      cfg$seed <- parse_pos_int(flag, val)
    } else {
      stop(sprintf("Unknown argument: %s", flag), call. = FALSE)
    }
  }
  if (cfg$window > cfg$draws) {
    cfg$window <- cfg$draws
  }
  cfg
}

machine_info <- function() {
  si <- Sys.info()
  cpu <- ""
  if (identical(si[["sysname"]], "Darwin")) {
    cpu <- tryCatch(
      trimws(system2("sysctl", c("-n", "machdep.cpu.brand_string"),
                     stdout = TRUE)[[1L]]),
      error = function(e) ""
    )
  } else if (file.exists("/proc/cpuinfo")) {
    lines <- readLines("/proc/cpuinfo", warn = FALSE)
    m <- grep("^model name", lines, value = TRUE)
    if (length(m)) cpu <- trimws(sub("^[^:]+:", "", m[[1L]]))
  }
  list(
    sysinfo = si,
    cpu = cpu,
    r_version = R.version.string,
    duckdb_version = as.character(utils::packageVersion("duckdb")),
    dbi_version = as.character(utils::packageVersion("DBI")),
    nanoparquet_version = as.character(utils::packageVersion("nanoparquet"))
  )
}

# Read process high-water mark RSS (MiB) from Linux /proc/self/status; returns
# NA_real_ on macOS and other platforms without VmHWM.
read_peak_rss_mib <- function() {
  if (!identical(Sys.info()[["sysname"]], "Linux") ||
      !file.exists("/proc/self/status")) {
    return(NA_real_)
  }
  lines <- readLines("/proc/self/status", warn = FALSE)
  hit <- grep("^VmHWM:", lines, value = TRUE)
  if (!length(hit)) {
    return(NA_real_)
  }
  kb <- suppressWarnings(as.numeric(gsub("[^0-9]", "", hit[[1L]])))
  if (is.na(kb)) NA_real_ else kb / 1024
}

# Deterministic chain/window label permutation so unlabelled K > 1 stores
# exercise non-identity ECR relabelling joins across Runs and Windows.
chain_window_perm <- function(chain_idx, window_idx, k_pop) {
  if (k_pop <= 1L) {
    return(1L)
  }
  if (chain_idx == 1L) {
    return(seq_len(k_pop))
  }
  shift <- (chain_idx - 1L + (window_idx %% 2L)) %% k_pop
  if (shift == 0L) {
    return(rev(seq_len(k_pop)))
  }
  ((seq_len(k_pop) - 1L + shift) %% k_pop) + 1L
}

# Write a synthetic Parquet run store directly via the store writer. Uses
# co_transmission (with sampled_ancestor and learned_drift_prior when K > 1) so
# every summary with a DuckDB SQL path is active on one store.
write_synthetic_store <- function(out_dir, cfg) {
  set.seed(cfg$seed)
  n_samples <- cfg$samples
  n_loci <- cfg$loci
  n_alleles <- cfg$alleles
  n_chains <- cfg$chains
  n_draws <- cfg$draws
  window <- cfg$window
  k_pop <- cfg$K
  multi_pop <- k_pop > 1L

  if (dir.exists(out_dir)) {
    unlink(list.files(out_dir, all.files = TRUE, no.. = TRUE, full.names = TRUE),
           recursive = TRUE)
  }
  moire:::store_dir_create(out_dir)

  sample_ids <- sprintf("S%04d", seq_len(n_samples))
  loci <- sprintf("L%03d", seq_len(n_loci))
  alleles <- sprintf("A%02d", seq_len(n_alleles))
  chain_names <- sprintf("chain-%02d", seq_len(n_chains))
  chain_seeds <- as.integer(cfg$seed + seq_len(n_chains))

  model <- list(
    within_host = "co_transmission",
    observation = "binary",
    num_populations = k_pop,
    fixed_labels = FALSE,
    population_coi = FALSE,
    learned_drift_prior = multi_pop,
    sampled_ancestor = multi_pop,
    clone_sharing = FALSE,
    clone_families = FALSE,
    group_parents = 0L,
    descent_share = FALSE,
    outcross = FALSE,
    parent_sides = FALSE,
    free_origin = FALSE,
    fixed_site_freqs = FALSE,
    site_field = FALSE,
    thin = 1L,
    label_gibbs_interval = if (multi_pop) 1L else NA_integer_
  )
  sampler_args <- list(
    max_coi = 20L,
    parent_mismatch_rate = 0.02,
    pt_chains = 1,
    burnin = 0L,
    samples_per_chain = n_draws,
    thin = 1L,
    clone_formation_fraction = 0,
    record_latent_genotypes = FALSE
  )
  schema <- moire:::store_schema(model, sampler_args)
  started_at <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  sha <- paste(rep("0", 64L), collapse = "")
  analysis_id <- sprintf("duckdb-bench-n%d-l%d-k%d-d%d",
                         n_samples, n_loci, k_pop, n_draws)

  moire:::write_analysis_metadata(
    output_dir = out_dir,
    analysis_id = analysis_id,
    input_sha256 = sha,
    call_args = list(
      num_populations = k_pop,
      co_transmission = TRUE,
      hierarchical_drift = multi_pop,
      sample_ancestral = multi_pop,
      samples_per_chain = n_draws,
      thin = 1L
    ),
    model = model,
    sampler_args = sampler_args,
    seed = cfg$seed,
    chain_seeds = chain_seeds,
    chains = chain_names,
    resumable = FALSE
  )

  # Build static structure tables once, then copy to sibling Runs.
  n_obs <- n_samples * n_loci * n_alleles
  present <- as.integer(stats::rbinom(n_obs, 1L, 0.35))
  # Guarantee at least one allele called per (sample, locus) except a small set
  # of cells, giving varied naive COI and offset-naive COI across samples.
  dim_obs <- c(n_alleles, n_loci, n_samples)
  pres_arr <- array(present, dim = dim_obs)
  col_sums <- apply(pres_arr, c(2L, 3L), sum)
  zero_cells <- which(col_sums == 0L, arr.ind = TRUE)
  if (nrow(zero_cells) > 0L) {
    pres_arr[cbind(1L, zero_cells[, 1L], zero_cells[, 2L])] <- 1L
  }
  obs_coi <- as.integer(apply(apply(pres_arr, c(2L, 3L), sum), 2L, max))
  present <- as.integer(pres_arr)

  struct_samples_df <- data.frame(
    sample_idx = seq_len(n_samples),
    sample_id = sample_ids,
    site_idx = rep(NA_integer_, n_samples),
    site = rep(NA_character_, n_samples),
    observed_coi = obs_coi,
    stringsAsFactors = FALSE
  )
  struct_loci_df <- data.frame(
    locus_idx = rep(seq_len(n_loci), each = n_alleles),
    locus = rep(loci, each = n_alleles),
    allele_idx = rep(seq_len(n_alleles), times = n_loci),
    allele = rep(alleles, times = n_loci),
    stringsAsFactors = FALSE
  )
  struct_obs_df <- data.frame(
    sample_idx = rep(seq_len(n_samples), each = n_loci * n_alleles),
    locus_idx = rep(rep(seq_len(n_loci), each = n_alleles), times = n_samples),
    allele_idx = rep(seq_len(n_alleles), times = n_samples * n_loci),
    present = present,
    missing = rep(FALSE, n_obs),
    stringsAsFactors = FALSE
  )
  struct_samplers_df <- moire:::active_samplers_table(model, sampler_args)

  # Latent population template per sample and population-distinct base allele
  # frequencies so relabelling aligns chains unambiguously.
  true_pop <- ((seq_len(n_samples) - 1L) %% k_pop) + 1L
  base_anc <- matrix(
    stats::rgamma(n_alleles * n_loci, shape = 2.0),
    nrow = n_alleles, ncol = n_loci
  )
  base_anc <- sweep(base_anc, 2L, colSums(base_anc), "/")
  base_af <- array(0.0, dim = c(n_alleles, n_loci, k_pop))
  for (k in seq_len(k_pop)) {
    raw_k <- base_anc * stats::rgamma(n_alleles * n_loci, shape = 4.0)
    raw_k[1L + ((k - 1L) %% n_alleles), ] <-
      raw_k[1L + ((k - 1L) %% n_alleles), ] + 0.5
    base_af[, , k] <- sweep(raw_k, 2L, colSums(raw_k), "/")
  }
  base_weights <- seq.int(k_pop, 1L) / sum(seq_len(k_pop))
  base_drift <- seq(0.06, 0.22, length.out = k_pop)
  base_omega <- seq(0.15, 0.45, length.out = k_pop)

  n_windows <- as.integer(ceiling(n_draws / window))
  first_struct_dir <- NULL

  for (c_idx in seq_len(n_chains)) {
    set.seed(chain_seeds[[c_idx]])
    run_dir <- file.path(out_dir, chain_names[[c_idx]])
    moire:::store_dir_create(run_dir)
    moire:::write_run_manifest(
      run_dir = run_dir,
      run_id = paste0(analysis_id, "-", chain_names[[c_idx]]),
      started_at = started_at,
      input_sha256 = sha,
      chain_number = c_idx,
      chain_seed = chain_seeds[[c_idx]],
      model = model,
      sampler_args = sampler_args,
      window = window,
      resumable = FALSE
    )

    struct_dir <- file.path(run_dir, "structure")
    moire:::store_dir_create(struct_dir)
    if (is.null(first_struct_dir)) {
      moire:::write_parquet_atomic(
        file.path(struct_dir, "samples.parquet"),
        struct_samples_df,
        schema[["structure/samples"]]
      )
      moire:::write_parquet_atomic(
        file.path(struct_dir, "loci.parquet"),
        struct_loci_df,
        schema[["structure/loci"]]
      )
      moire:::write_parquet_atomic(
        file.path(struct_dir, "observations.parquet"),
        struct_obs_df,
        schema[["structure/observations"]]
      )
      moire:::write_parquet_atomic(
        file.path(struct_dir, "samplers.parquet"),
        struct_samplers_df,
        schema[["structure/samplers"]]
      )
      first_struct_dir <- struct_dir
    } else {
      for (fn in c("samples.parquet", "loci.parquet",
                   "observations.parquet", "samplers.parquet")) {
        file.copy(file.path(first_struct_dir, fn),
                  file.path(struct_dir, fn), overwrite = TRUE)
      }
    }

    for (w in seq.int(0L, n_windows - 1L)) {
      first_iter <- w * window + 1L
      last_iter <- min((w + 1L) * window, n_draws)
      iters <- as.numeric(seq.int(first_iter, last_iter))
      n_w <- length(iters)

      # Permutation mapping canonical population -> stored (unrelabeled) pop.
      perm <- chain_window_perm(c_idx, w, k_pop)
      inv_perm <- order(perm)

      psi_raw <- stats::rbeta(n_w, 4, 6)
      # Match C++ float storage widened to R double so samples.effective_coi
      # equals sample_effective_coi() on the fit_view() path.
      psi_f32 <- moire:::round_to_float32(psi_raw)
      lam_coi <- stats::rgamma(n_w, shape = 4, rate = 2)

      rs_cols <- list(
        iteration = iters,
        phase = rep("sampling", n_w),
        window = rep(as.numeric(w), n_w),
        likelihood = -10000 - stats::rexp(n_w, rate = 0.05),
        prior = -200 - stats::rexp(n_w, rate = 0.2),
        posterior = numeric(n_w),
        lam_coi = lam_coi,
        mean_coi = moire:::coi_prior_mean(lam_coi, sampler_args$max_coi)
      )
      rs_cols$posterior <- rs_cols$likelihood + rs_cols$prior
      if (multi_pop) {
        rs_cols$population_drift_mean <- stats::rbeta(n_w, 2, 12)
        rs_cols$population_drift_concentration <- stats::rgamma(n_w, 5, 0.5)
      }
      rs_cols$co_transmission_duplication <- psi_raw
      rs_df <- moire:::as_store_data_frame(rs_cols, n_w)

      n_samp_rows <- n_w * n_samples
      coi_vals <- sample.int(4L, n_samp_rows, replace = TRUE,
                             prob = c(0.35, 0.30, 0.20, 0.15))
      cotx_vals <- as.integer(stats::rbinom(n_samp_rows, 2L, 0.25))
      rel_vals <- stats::rbeta(n_samp_rows, 2, 5)
      psi_rep <- rep(psi_f32, each = n_samples)
      eff_coi_vals <- as.numeric(coi_vals) + as.numeric(cotx_vals) * psi_rep

      samp_cols <- list(
        iteration = rep(iters, each = n_samples),
        phase = rep("sampling", n_samp_rows),
        window = rep(as.numeric(w), n_samp_rows),
        sample_idx = rep(seq_len(n_samples), times = n_w),
        coi = coi_vals,
        relatedness = rel_vals,
        effective_coi = eff_coi_vals,
        eps_pos = stats::rbeta(n_samp_rows, 1.5, 100),
        eps_neg = stats::rbeta(n_samp_rows, 2, 30)
      )
      if (multi_pop) {
        stored_base <- perm[true_pop]
        base_rep <- rep(stored_base, times = n_w)
        flip <- stats::runif(n_samp_rows) < 0.08
        if (any(flip)) {
          base_rep[flip] <- sample.int(k_pop, sum(flip), replace = TRUE)
        }
        samp_cols$population <- as.integer(base_rep)
      }
      samp_cols$co_transmitting <- cotx_vals
      samples_df <- moire:::as_store_data_frame(samp_cols, n_samp_rows)

      # Allele frequencies: [allele, locus, population, draw]
      n_af_rows <- n_w * k_pop * n_loci * n_alleles
      af_arr <- array(0.0, dim = c(n_alleles, n_loci, k_pop, n_w))
      for (k in seq_len(k_pop)) {
        canon_k <- inv_perm[[k]]
        base_mat <- base_af[, , canon_k]
        noise <- array(
          stats::rgamma(n_alleles * n_loci * n_w, shape = 25, rate = 25),
          dim = c(n_alleles, n_loci, n_w)
        )
        raw_k <- sweep(noise, c(1L, 2L), base_mat, "*")
        sums_k <- apply(raw_k, c(2L, 3L), sum)
        af_arr[, , k, ] <- sweep(raw_k, c(2L, 3L), sums_k, "/")
      }
      af_df <- moire:::as_store_data_frame(
        list(
          iteration = rep(iters, each = k_pop * n_loci * n_alleles),
          phase = rep("sampling", n_af_rows),
          window = rep(as.numeric(w), n_af_rows),
          population = rep(rep(seq_len(k_pop), each = n_loci * n_alleles),
                           times = n_w),
          locus_idx = rep(rep(seq_len(n_loci), each = n_alleles),
                          times = n_w * k_pop),
          allele_idx = rep(seq_len(n_alleles), times = n_w * k_pop * n_loci),
          frequency = as.numeric(af_arr)
        ),
        n_af_rows
      )

      # Populations table: weight/drift (K > 1) and co_transmission_fraction
      n_pop_rows <- n_w * k_pop
      pop_cols <- list(
        iteration = rep(iters, each = k_pop),
        phase = rep("sampling", n_pop_rows),
        window = rep(as.numeric(w), n_pop_rows),
        population = rep(seq_len(k_pop), times = n_w)
      )
      if (multi_pop) {
        w_mat <- matrix(
          stats::rgamma(k_pop * n_w, shape = 30 * base_weights[inv_perm], rate = 1),
          nrow = k_pop, ncol = n_w
        )
        w_mat <- sweep(w_mat, 2L, colSums(w_mat), "/")
        pop_cols$weight <- as.numeric(w_mat)

        d_mat <- matrix(
          pmin(0.95, pmax(0.005, stats::rnorm(k_pop * n_w,
                                              mean = base_drift[inv_perm],
                                              sd = 0.015))),
          nrow = k_pop, ncol = n_w
        )
        pop_cols$drift <- as.numeric(d_mat)
      }
      o_mat <- matrix(
        pmin(0.95, pmax(0.01, stats::rnorm(k_pop * n_w,
                                           mean = base_omega[inv_perm],
                                           sd = 0.03))),
        nrow = k_pop, ncol = n_w
      )
      pop_cols$co_transmission_fraction <- as.numeric(o_mat)
      pop_df <- moire:::as_store_data_frame(pop_cols, n_pop_rows)

      tables <- list(
        run_scalars = rs_df,
        samples = samples_df,
        allele_frequencies = af_df,
        populations = pop_df
      )

      if (multi_pop) {
        # Population membership probabilities: [population, sample, draw]
        n_memb_rows <- n_w * n_samples * k_pop
        stored_base <- perm[true_pop]
        prob_mat <- matrix(
          stats::runif(k_pop * n_samples * n_w, 0.02, 0.12),
          nrow = k_pop, ncol = n_samples * n_w
        )
        idx_hi <- cbind(
          rep(stored_base, times = n_w),
          seq_len(n_samples * n_w)
        )
        prob_mat[idx_hi] <- prob_mat[idx_hi] + 0.85
        prob_mat <- sweep(prob_mat, 2L, colSums(prob_mat), "/")
        tables$population_membership <- moire:::as_store_data_frame(
          list(
            iteration = rep(iters, each = n_samples * k_pop),
            phase = rep("sampling", n_memb_rows),
            window = rep(as.numeric(w), n_memb_rows),
            sample_idx = rep(rep(seq_len(n_samples), each = k_pop),
                             times = n_w),
            population = rep(seq_len(k_pop), times = n_w * n_samples),
            prob = as.numeric(prob_mat)
          ),
          n_memb_rows
        )

        # Ancestral frequencies: [allele, locus, draw]
        n_anc_rows <- n_w * n_loci * n_alleles
        anc_noise <- array(
          stats::rgamma(n_alleles * n_loci * n_w, shape = 30, rate = 30),
          dim = c(n_alleles, n_loci, n_w)
        )
        anc_raw <- sweep(anc_noise, c(1L, 2L), base_anc, "*")
        anc_sums <- apply(anc_raw, c(2L, 3L), sum)
        anc_arr <- sweep(anc_raw, c(2L, 3L), anc_sums, "/")
        tables$ancestral_frequencies <- moire:::as_store_data_frame(
          list(
            iteration = rep(iters, each = n_loci * n_alleles),
            phase = rep("sampling", n_anc_rows),
            window = rep(as.numeric(w), n_anc_rows),
            locus_idx = rep(rep(seq_len(n_loci), each = n_alleles),
                            times = n_w),
            allele_idx = rep(seq_len(n_alleles), times = n_w * n_loci),
            frequency = as.numeric(anc_arr)
          ),
          n_anc_rows
        )
      }

      ev_rows <- list()
      if (w == 0L) {
        ev_rows[[1L]] <- data.frame(
          iteration = 1,
          phase = "sampling",
          window = 0,
          wall_time = started_at,
          type = "burn_in_ended",
          payload = '{"temperatures":[1]}',
          stringsAsFactors = FALSE
        )
      }
      if (w == n_windows - 1L) {
        ev_rows[[length(ev_rows) + 1L]] <- data.frame(
          iteration = as.numeric(last_iter),
          phase = "sampling",
          window = as.numeric(w),
          wall_time = started_at,
          type = "run_ended",
          payload = '{"status":"completed"}',
          stringsAsFactors = FALSE
        )
      }
      tables$events <- if (length(ev_rows)) {
        do.call(rbind, ev_rows)
      } else {
        data.frame(
          iteration = numeric(0), phase = character(0), window = numeric(0),
          wall_time = character(0), type = character(0), payload = character(0),
          stringsAsFactors = FALSE
        )
      }

      moire:::commit_window(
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
  }

  out_dir
}

# Sum closed sampling-Window row counts for a vector of store tables.
store_table_rows <- function(store, tables) {
  total <- 0
  for (tbl in tables) {
    if (identical(tbl, "structure/observations")) {
      obs_pq <- file.path(store$run_dirs[[1L]], "structure",
                          "observations.parquet")
      total <- total + as.numeric(nanoparquet::read_parquet_info(obs_pq)$num_rows)
      next
    }
    for (run_dir in store$run_dirs) {
      markers <- moire:::closed_windows(run_dir)
      for (m in markers) {
        if (identical(m$phase, "sampling")) {
          rc <- m$tables[[tbl]]
          if (!is.null(rc)) {
            total <- total + as.numeric(rc)
          }
        }
      }
    }
  }
  total
}

# Compare DuckDB and R data frames for exact structure, keys, and numeric
# relative parity; returns list(ok, max_rel_diff, message).
compare_summary_frames <- function(sql_df, r_df, tol = PARITY_REL_TOL) {
  if (!is.data.frame(sql_df) || !is.data.frame(r_df)) {
    return(list(ok = FALSE, max_rel_diff = Inf,
                message = "result is not a data.frame"))
  }
  if (!identical(names(sql_df), names(r_df))) {
    return(list(ok = FALSE, max_rel_diff = Inf,
                message = "column names differ"))
  }
  if (!identical(lapply(sql_df, class), lapply(r_df, class))) {
    return(list(ok = FALSE, max_rel_diff = Inf,
                message = "column classes differ"))
  }
  if (!identical(nrow(sql_df), nrow(r_df))) {
    return(list(ok = FALSE, max_rel_diff = Inf,
                message = sprintf("row counts differ (%d vs %d)",
                                  nrow(sql_df), nrow(r_df))))
  }

  worst <- 0.0
  for (col in names(r_df)) {
    a <- sql_df[[col]]
    b <- r_df[[col]]
    if (is.double(b)) {
      if (!identical(is.na(a), is.na(b)) || !identical(is.nan(a), is.nan(b))) {
        return(list(ok = FALSE, max_rel_diff = Inf,
                    message = sprintf("NA/NaN pattern differs in column `%s`", col)))
      }
      ok <- !is.na(a) & !is.na(b)
      if (any(ok)) {
        av <- a[ok]
        bv <- b[ok]
        scale <- ifelse(bv == 0, 1, abs(bv))
        col_err <- max(abs(av - bv) / scale)
        if (col_err > worst) {
          worst <- col_err
        }
      }
    } else if (!identical(a, b)) {
      return(list(ok = FALSE, max_rel_diff = Inf,
                  message = sprintf("non-double column `%s` differs", col)))
    }
  }

  if (worst > tol) {
    return(list(
      ok = FALSE,
      max_rel_diff = worst,
      message = sprintf("max relative diff %.3e exceeds %.3e", worst, tol)
    ))
  }
  list(ok = TRUE, max_rel_diff = worst, message = "")
}

time_call <- function(fn, duckdb_enabled, threads = NULL) {
  old_duck <- getOption("moire.duckdb")
  old_thr <- getOption("moire.duckdb_threads")
  on.exit({
    options(moire.duckdb = old_duck, moire.duckdb_threads = old_thr)
  }, add = TRUE)
  options(moire.duckdb = duckdb_enabled, moire.duckdb_threads = threads)

  t0 <- proc.time()[[3L]]
  val <- fn()
  elapsed <- proc.time()[[3L]] - t0
  list(value = val, elapsed = elapsed, peak_rss_mib = read_peak_rss_mib())
}

build_summary_specs <- function(store, k_pop) {
  multi_pop <- k_pop > 1L
  specs <- list(
    list(
      name = "summarize_coi",
      tables = c("samples", "structure/observations"),
      call = function() summarize_coi(store)
    ),
    list(
      name = "summarize_effective_coi",
      tables = "samples",
      call = function() summarize_effective_coi(store)
    ),
    list(
      name = "summarize_relatedness",
      tables = "samples",
      call = function() summarize_relatedness(store)
    ),
    list(
      name = "summarize_epsilon_pos",
      tables = "samples",
      call = function() summarize_epsilon_pos(store)
    ),
    list(
      name = "summarize_epsilon_neg",
      tables = "samples",
      call = function() summarize_epsilon_neg(store)
    ),
    list(
      name = "summarize_allele_freqs",
      tables = "allele_frequencies",
      call = function() summarize_allele_freqs(store)
    ),
    list(
      name = "summarize_he",
      tables = "allele_frequencies",
      call = function() summarize_he(store)
    )
  )

  if (multi_pop) {
    specs <- c(specs, list(
      list(
        name = "summarize_ancestral_freqs",
        tables = "ancestral_frequencies",
        call = function() summarize_ancestral_freqs(store)
      ),
      list(
        name = "summarize_population_weights",
        tables = c("populations", "samples"),
        call = function() summarize_population_weights(store)
      ),
      list(
        name = "summarize_population_drift",
        tables = c("populations", "samples", "run_scalars"),
        call = function() summarize_population_drift(store)
      ),
      list(
        name = "summarize_population_membership",
        tables = "population_membership",
        call = function() summarize_population_membership(store)
      ),
      list(
        name = "summarize_population_assignments",
        tables = "population_membership",
        call = function() suppressWarnings(summarize_population_assignments(store))
      ),
      list(
        name = "summarize_population_coi",
        tables = "samples",
        call = function() summarize_population_coi(store)
      )
    ))
  }

  specs <- c(specs, list(
    list(
      name = "summarize_co_transmission",
      tables = c("populations", if (multi_pop) "samples", "run_scalars"),
      call = function() summarize_co_transmission(store)
    )
  ))
  specs
}

format_rss <- function(x) {
  if (is.na(x)) "NA" else sprintf("%.1f", x)
}

main <- function() {
  cfg <- parse_cli_args(commandArgs(trailingOnly = TRUE))
  cleanup_out <- is.null(cfg$out)
  out_dir <- if (cleanup_out) tempfile("moire-duckdb-bench-") else cfg$out
  if (cleanup_out) {
    on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  }

  mi <- machine_info()
  cat("=== MOIRE DuckDB Store Summaries Benchmark ===\n")
  cat(sprintf("Machine: %s %s (%s)%s\n",
              mi$sysinfo[["sysname"]],
              mi$sysinfo[["release"]],
              mi$sysinfo[["machine"]],
              if (nzchar(mi$cpu)) paste0(" | ", mi$cpu) else ""))
  cat(sprintf("Runtime: %s | duckdb %s | DBI %s | nanoparquet %s\n",
              mi$r_version, mi$duckdb_version, mi$dbi_version,
              mi$nanoparquet_version))
  cat(sprintf(
    "Store:   samples=%d, loci=%d, alleles=%d, chains=%d, draws/chain=%d, window=%d, K=%d\n",
    cfg$samples, cfg$loci, cfg$alleles, cfg$chains, cfg$draws, cfg$window, cfg$K
  ))

  t_write <- proc.time()[[3L]]
  write_synthetic_store(out_dir, cfg)
  write_sec <- proc.time()[[3L]] - t_write
  cat(sprintf("Wrote synthetic store to %s in %.2fs\n", out_dir, write_sec))

  store <- open_moire_store(out_dir)
  if (cfg$K > 1L) {
    t_rel <- proc.time()[[3L]]
    store <- relabel_populations(store)
    rel_sec <- proc.time()[[3L]] - t_rel
    perms <- moire:::resolve_store_relabel_perms(store, moire:::fit_model(store))
    n_non_id <- sum(perms$old_pop != perms$new_pop)
    if (n_non_id == 0L) {
      stop("Expected non-identity relabelling permutations for K > 1",
           call. = FALSE)
    }
    # Reopen so persisted relabel/permutations.parquet is read as in a fresh session.
    store <- open_moire_store(out_dir)
    cat(sprintf("Relabelled K=%d store in %.2fs (%d/%d non-identity permutation rows)\n",
                cfg$K, rel_sec, n_non_id, nrow(perms)))
  }

  specs <- build_summary_specs(store, cfg$K)
  rows <- vector("list", length(specs))
  failures <- character(0)

  for (idx in seq_along(specs)) {
    sp <- specs[[idx]]
    n_rows <- store_table_rows(store, sp$tables)

    r_run <- time_call(sp$call, duckdb_enabled = FALSE)
    gc(FALSE)
    d1_run <- time_call(sp$call, duckdb_enabled = TRUE, threads = 1L)
    gc(FALSE)
    d4_run <- time_call(sp$call, duckdb_enabled = TRUE, threads = 4L)
    gc(FALSE)

    cmp_1t <- compare_summary_frames(d1_run$value, r_run$value, PARITY_REL_TOL)
    cmp_4t <- compare_summary_frames(d4_run$value, r_run$value, PARITY_REL_TOL)
    det_ok <- identical(d1_run$value, d4_run$value)

    max_diff <- max(cmp_1t$max_rel_diff, cmp_4t$max_rel_diff)
    if (!cmp_1t$ok) {
      failures <- c(failures, sprintf("%s (duckdb_1t vs r): %s",
                                      sp$name, cmp_1t$message))
    }
    if (!cmp_4t$ok) {
      failures <- c(failures, sprintf("%s (duckdb_4t vs r): %s",
                                      sp$name, cmp_4t$message))
    }
    if (!det_ok) {
      diff_cols <- character(0)
      if (is.data.frame(d1_run$value) && is.data.frame(d4_run$value) &&
          identical(names(d1_run$value), names(d4_run$value))) {
        for (cn in names(d1_run$value)) {
          if (!identical(d1_run$value[[cn]], d4_run$value[[cn]])) {
            diff_cols <- c(diff_cols, cn)
          }
        }
      }
      failures <- c(failures, sprintf(
        "%s (duckdb_1t vs duckdb_4t): not identical (columns: %s)",
        sp$name,
        if (length(diff_cols)) paste(diff_cols, collapse = ", ") else "structure"
      ))
    }

    rows[[idx]] <- data.frame(
      summary = sp$name,
      rows_read = n_rows,
      r_sec = r_run$elapsed,
      duckdb_1t_sec = d1_run$elapsed,
      duckdb_4t_sec = d4_run$elapsed,
      speedup_1t = r_run$elapsed / max(d1_run$elapsed, 1e-6),
      speedup_4t = r_run$elapsed / max(d4_run$elapsed, 1e-6),
      max_rel_diff = max_diff,
      det_1t_4t = det_ok,
      peak_rss_mib = max(c(r_run$peak_rss_mib, d1_run$peak_rss_mib,
                           d4_run$peak_rss_mib)),
      stringsAsFactors = FALSE
    )

    rm(r_run, d1_run, d4_run)
    gc(FALSE)
  }

  res <- do.call(rbind, rows)
  cat("\n")
  cat(sprintf(
    "%-32s %11s %8s %9s %9s %8s %8s %11s %5s %8s\n",
    "summary", "rows_read", "r_s", "duck_1t_s", "duck_4t_s",
    "x_1t", "x_4t", "max_rel_dif", "1t=4t", "rss_MiB"
  ))
  cat(paste(rep("-", 118L), collapse = ""), "\n")
  for (i in seq_len(nrow(res))) {
    cat(sprintf(
      "%-32s %11.0f %8.3f %9.3f %9.3f %7.2fx %7.2fx %11.2e %5s %8s\n",
      res$summary[[i]],
      res$rows_read[[i]],
      res$r_sec[[i]],
      res$duckdb_1t_sec[[i]],
      res$duckdb_4t_sec[[i]],
      res$speedup_1t[[i]],
      res$speedup_4t[[i]],
      res$max_rel_diff[[i]],
      if (res$det_1t_4t[[i]]) "PASS" else "FAIL",
      format_rss(res$peak_rss_mib[[i]])
    ))
  }
  cat(paste(rep("-", 118L), collapse = ""), "\n")
  tot_r <- sum(res$r_sec)
  tot_1t <- sum(res$duckdb_1t_sec)
  tot_4t <- sum(res$duckdb_4t_sec)
  cat(sprintf(
    "%-32s %11s %8.3f %9.3f %9.3f %7.2fx %7.2fx %11.2e %5s %8s\n",
    "TOTAL", "",
    tot_r, tot_1t, tot_4t,
    tot_r / max(tot_1t, 1e-6),
    tot_r / max(tot_4t, 1e-6),
    max(res$max_rel_diff),
    if (all(res$det_1t_4t)) "PASS" else "FAIL",
    format_rss(max(res$peak_rss_mib))
  ))

  if (length(failures)) {
    cat("\nFAILURES:\n")
    for (msg in failures) {
      cat("  - ", msg, "\n", sep = "")
    }
    quit(status = 1L, save = "no")
  }
  cat("\nAll summaries passed 1e-12 parity and 1t/4t determinism checks.\n")
}

main()
