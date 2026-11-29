#!/usr/bin/env Rscript
# Memory benchmark for streamed summarize_shared_clones() on a synthetic
# Namibia-scale Parquet run store (N = 2,585 samples, 26 loci, sparse shared
# clones). Writes stores directly through the store writer (no sampler run) at
# two step counts (200 vs 400 recorded steps, window = 50) and measures OS peak
# RSS of summarize_shared_clones() in fresh subprocesses.

if (requireNamespace("pkgload", quietly = TRUE) && file.exists("DESCRIPTION")) {
  pkgload::load_all(quiet = TRUE)
} else {
  library(moire)
}

N_SAMPLES <- 2585L
N_LOCI <- 26L
N_ALLELES <- 6L
WINDOW_STEPS <- 50L
STEP_COUNTS <- c(200L, 400L)
N_PERSISTENT_CLONES <- 30L
CARRIERS_PER_CLONE <- 6L

write_synthetic_namibia_store <- function(out_dir, n_steps, window = WINDOW_STEPS,
                                          seed = 1301L) {
  set.seed(seed)
  unlink(out_dir, recursive = TRUE)
  moire:::store_dir_create(out_dir)

  sample_ids <- sprintf("S%04d", seq_len(N_SAMPLES))
  loci <- sprintf("L%02d", seq_len(N_LOCI))
  alleles <- sprintf("A%02d", seq_len(N_ALLELES))

  model <- list(
    within_host = "related_strains",
    observation = "binary",
    num_populations = 1L,
    fixed_labels = FALSE,
    population_coi = FALSE,
    learned_drift_prior = FALSE,
    sampled_ancestor = FALSE,
    clone_sharing = TRUE,
    clone_families = FALSE,
    group_parents = 0L,
    descent_share = FALSE,
    outcross = FALSE,
    parent_sides = FALSE,
    free_origin = FALSE,
    fixed_site_freqs = FALSE,
    site_field = FALSE,
    thin = 1L,
    label_gibbs_interval = NA_integer_
  )
  sampler_args <- list(
    max_coi = 20L,
    parent_mismatch_rate = 0.02,
    pt_chains = 1,
    burnin = 0L,
    samples_per_chain = n_steps,
    thin = 1L,
    clone_formation_fraction = 0,
    record_latent_genotypes = FALSE
  )
  schema <- moire:::store_schema(model, sampler_args)
  started_at <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  sha <- paste(rep("0", 64L), collapse = "")
  analysis_id <- sprintf("namibia-bench-%d", n_steps)

  moire:::write_analysis_metadata(
    output_dir = out_dir,
    analysis_id = analysis_id,
    input_sha256 = sha,
    call_args = list(clone_sharing = TRUE, samples_per_chain = n_steps, thin = 1L),
    model = model,
    sampler_args = sampler_args,
    seed = seed,
    chain_seeds = seed,
    chains = "chain-01",
    resumable = FALSE
  )

  run_dir <- file.path(out_dir, "chain-01")
  moire:::store_dir_create(run_dir)
  moire:::write_run_manifest(
    run_dir = run_dir,
    run_id = paste0(analysis_id, "-chain-01"),
    started_at = started_at,
    input_sha256 = sha,
    chain_number = 1L,
    chain_seed = seed,
    model = model,
    sampler_args = sampler_args,
    window = window,
    resumable = FALSE
  )

  # Structure tables
  struct_dir <- file.path(run_dir, "structure")
  moire:::store_dir_create(struct_dir)
  moire:::write_parquet_atomic(
    file.path(struct_dir, "samples.parquet"),
    data.frame(
      sample_idx = seq_len(N_SAMPLES),
      sample_id = sample_ids,
      site_idx = rep(NA_integer_, N_SAMPLES),
      site = rep(NA_character_, N_SAMPLES),
      observed_coi = rep(2L, N_SAMPLES),
      stringsAsFactors = FALSE
    ),
    schema[["structure/samples"]]
  )
  moire:::write_parquet_atomic(
    file.path(struct_dir, "loci.parquet"),
    data.frame(
      locus_idx = rep(seq_len(N_LOCI), each = N_ALLELES),
      locus = rep(loci, each = N_ALLELES),
      allele_idx = rep(seq_len(N_ALLELES), times = N_LOCI),
      allele = rep(alleles, times = N_LOCI),
      stringsAsFactors = FALSE
    ),
    schema[["structure/loci"]]
  )
  moire:::write_parquet_atomic(
    file.path(struct_dir, "samplers.parquet"),
    moire:::active_samplers_table(model, sampler_args),
    schema[["structure/samplers"]]
  )

  # Predefine 30 disjoint sparse persistent clones (180 carriers out of 2,585)
  # plus small per-step transient noise clones.
  clone_carriers <- lapply(seq_len(N_PERSISTENT_CLONES), function(c) {
    seq.int((c - 1L) * CARRIERS_PER_CLONE + 1L, c * CARRIERS_PER_CLONE)
  })
  clone_founders_true <- lapply(seq_len(N_PERSISTENT_CLONES), function(c) {
    sample.int(N_ALLELES, N_LOCI, replace = TRUE)
  })
  noise_pool <- seq.int(N_PERSISTENT_CLONES * CARRIERS_PER_CLONE + 1L, N_SAMPLES)

  n_windows <- as.integer(ceiling(n_steps / window))
  for (w in seq.int(0L, n_windows - 1L)) {
    first_iter <- w * window + 1L
    last_iter <- min((w + 1L) * window, n_steps)
    iters <- as.numeric(seq.int(first_iter, last_iter))
    n_w <- length(iters)

    rs_df <- data.frame(
      iteration = iters,
      phase = rep("sampling", n_w),
      window = rep(as.numeric(w), n_w),
      likelihood = rep(-1000, n_w),
      prior = rep(-50, n_w),
      posterior = rep(-1050, n_w),
      lam_coi = rep(2.0, n_w),
      mean_coi = rep(2.313035, n_w),
      clone_fill_rate = rep(0.25, n_w),
      clone_concentration = rep(2.0, n_w),
      founder_mismatch_rate = rep(0.02, n_w),
      stringsAsFactors = FALSE
    )

    n_samp_rows <- n_w * N_SAMPLES
    samples_df <- data.frame(
      iteration = rep(iters, each = N_SAMPLES),
      phase = rep("sampling", n_samp_rows),
      window = rep(as.numeric(w), n_samp_rows),
      sample_idx = rep(seq_len(N_SAMPLES), times = n_w),
      coi = rep(2L, n_samp_rows),
      relatedness = rep(0.1, n_samp_rows),
      effective_coi = rep(1.9, n_samp_rows),
      eps_pos = rep(0.01, n_samp_rows),
      eps_neg = rep(0.05, n_samp_rows),
      stringsAsFactors = FALSE
    )

    sc_iter <- vector("list", n_w)
    sc_samp <- vector("list", n_w)
    sc_cid <- vector("list", n_w)
    cl_iter <- vector("list", n_w)
    cl_cid <- vector("list", n_w)
    cf_founders <- vector("list", n_w)

    for (k in seq_len(n_w)) {
      iter <- iters[[k]]
      # 30 persistent clones (each carrier present with prob 0.9) + 10 transient pairs
      n_trans <- 10L
      n_cl <- N_PERSISTENT_CLONES + n_trans
      perm <- sample.int(n_cl)

      step_s <- integer(0)
      step_c <- integer(0)
      step_f <- vector("list", n_cl)

      for (c in seq_len(N_PERSISTENT_CLONES)) {
        cid <- perm[[c]]
        who <- clone_carriers[[c]]
        keep <- who[stats::runif(length(who)) < 0.9]
        if (length(keep) > 0L) {
          step_s <- c(step_s, keep)
          step_c <- c(step_c, rep(cid, length(keep)))
        }
        f_vec <- clone_founders_true[[c]]
        if (stats::runif(1L) < 0.1) {
          mut <- sample.int(N_LOCI, 1L)
          f_vec[[mut]] <- sample.int(N_ALLELES, 1L)
        }
        step_f[[cid]] <- f_vec
      }
      trans_hosts <- sample(noise_pool, 2L * n_trans, replace = FALSE)
      for (j in seq_len(n_trans)) {
        cid <- perm[[N_PERSISTENT_CLONES + j]]
        who <- trans_hosts[c(2L * j - 1L, 2L * j)]
        step_s <- c(step_s, who)
        step_c <- c(step_c, rep(cid, 2L))
        step_f[[cid]] <- sample.int(N_ALLELES, N_LOCI, replace = TRUE)
      }

      sc_iter[[k]] <- rep(iter, length(step_s))
      sc_samp[[k]] <- as.integer(step_s)
      sc_cid[[k]] <- as.integer(step_c)
      cl_iter[[k]] <- rep(iter, n_cl)
      cl_cid[[k]] <- seq_len(n_cl)
      cf_founders[[k]] <- step_f
    }

    sc_it <- unlist(sc_iter, use.names = FALSE)
    sc_df <- data.frame(
      iteration = sc_it,
      phase = rep("sampling", length(sc_it)),
      window = rep(as.numeric(w), length(sc_it)),
      sample_idx = unlist(sc_samp, use.names = FALSE),
      clone_id = unlist(sc_cid, use.names = FALSE),
      stringsAsFactors = FALSE
    )

    cl_it <- unlist(cl_iter, use.names = FALSE)
    cl_id <- unlist(cl_cid, use.names = FALSE)
    cl_df <- data.frame(
      iteration = cl_it,
      phase = rep("sampling", length(cl_it)),
      window = rep(as.numeric(w), length(cl_it)),
      clone_id = cl_id,
      stringsAsFactors = FALSE
    )
    cf_df <- data.frame(
      iteration = cl_it,
      phase = rep("sampling", length(cl_it)),
      window = rep(as.numeric(w), length(cl_it)),
      clone_id = cl_id,
      stringsAsFactors = FALSE
    )
    cf_df$founders <- unlist(cf_founders, recursive = FALSE, use.names = FALSE)

    ev_rows <- list()
    if (w == 0L) {
      ev_rows[[1L]] <- data.frame(
        iteration = 1,
        phase = "sampling",
        window = 0,
        wall_time = started_at,
        type = "burn_in_ended",
        payload = "{\"temperatures\":[1]}",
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
        payload = "{\"status\":\"completed\"}",
        stringsAsFactors = FALSE
      )
    }
    ev_df <- if (length(ev_rows)) {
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
      tables = list(
        run_scalars = rs_df,
        samples = samples_df,
        sample_clones = sc_df,
        clones = cl_df,
        clone_founders = cf_df,
        events = ev_df
      ),
      meta = list(
        first_iteration = first_iter,
        last_iteration = last_iter,
        phase = "sampling",
        recorded_rows = n_w
      ),
      schema = schema
    )
  }

  out_dir
}

measure_window_sizes <- function(store_dir) {
  run_dir <- file.path(store_dir, "chain-01")
  w0_files <- list.files(
    run_dir, pattern = "^window-000000\\.parquet$",
    recursive = TRUE, full.names = TRUE
  )
  disk_bytes <- sum(file.info(w0_files)$size, na.rm = TRUE)

  # In-memory size of one decoded Window's raw tables (samples + clone tables)
  raw_mem <- sum(vapply(w0_files, function(f) {
    as.numeric(utils::object.size(nanoparquet::read_parquet(f)))
  }, numeric(1)))

  store <- open_moire_store(store_dir)
  blk <- moire:::draw_blocks(
    store, c("carried_clones", "clone_founders"), merge_chains = TRUE
  )[[1L]][[1L]]()
  block_mem <- as.numeric(utils::object.size(blk))

  list(disk_bytes = disk_bytes, raw_table_bytes = raw_mem, block_bytes = block_mem)
}

measure_subprocess_rss <- function(store_dir) {
  sysname <- Sys.info()[["sysname"]]
  repo_dir <- normalizePath(getwd(), winslash = "/")
  child_script <- tempfile("moire-rss-child-", fileext = ".R")
  on.exit(unlink(child_script), add = TRUE)
  writeLines(c(
    sprintf("setwd(%s)", deparse(repo_dir)),
    "if (requireNamespace('pkgload', quietly = TRUE) && file.exists('DESCRIPTION')) {",
    "  pkgload::load_all(quiet = TRUE)",
    "} else {",
    "  library(moire)",
    "}",
    sprintf("st <- open_moire_store(%s)", deparse(store_dir)),
    "t0 <- proc.time()[[3]]",
    "res <- summarize_shared_clones(st)",
    "elapsed <- proc.time()[[3]] - t0",
    "cat(sprintf('RESULT clones=%d pairs=%d steps=%d elapsed=%.3f\\n',",
    "            nrow(res$clones), nrow(res$pairs), nrow(res$steps), elapsed))"
  ), child_script)

  if (identical(sysname, "Darwin")) {
    out <- system2("/usr/bin/time", c("-l", "Rscript", child_script),
                   stdout = TRUE, stderr = TRUE)
    rss_line <- grep("maximum resident set size", out, value = TRUE)
    if (!length(rss_line)) {
      stop("Could not parse maximum resident set size from /usr/bin/time -l")
    }
    rss_bytes <- as.numeric(sub("^\\s*([0-9]+)\\s+maximum resident set size.*$", "\\1", rss_line[[1L]]))
  } else {
    out <- system2("/usr/bin/time", c("-v", "Rscript", child_script),
                   stdout = TRUE, stderr = TRUE)
    rss_line <- grep("Maximum resident set size", out, value = TRUE)
    if (!length(rss_line)) {
      stop("Could not parse Maximum resident set size from /usr/bin/time -v")
    }
    rss_kb <- as.numeric(sub("^.*:\\s*([0-9]+)\\s*$", "\\1", rss_line[[1L]]))
    rss_bytes <- rss_kb * 1024
  }

  res_line <- grep("^RESULT ", out, value = TRUE)
  list(rss_bytes = rss_bytes, result = if (length(res_line)) res_line[[1L]] else "")
}

machine_summary <- function() {
  si <- Sys.info()
  cpu <- ""
  if (identical(si[["sysname"]], "Darwin")) {
    cpu <- tryCatch(
      trimws(system2("sysctl", c("-n", "machdep.cpu.brand_string"), stdout = TRUE)[[1L]]),
      error = function(e) ""
    )
  } else if (file.exists("/proc/cpuinfo")) {
    lines <- readLines("/proc/cpuinfo", warn = FALSE)
    m <- grep("^model name", lines, value = TRUE)
    if (length(m)) cpu <- trimws(sub("^[^:]+:", "", m[[1L]]))
  }
  sprintf("%s %s (%s)%s | %s",
          si[["sysname"]], si[["release"]], si[["machine"]],
          if (nzchar(cpu)) paste0(" ", cpu) else "",
          R.version.string)
}

cat("=== MOIRE Streamed Shared-Clones Memory Benchmark (Namibia scale) ===\n")
cat("Machine:", machine_summary(), "\n")
cat(sprintf(
  "Synthetic store: N = %d samples, L = %d loci, window = %d steps, %d persistent clones\n",
  N_SAMPLES, N_LOCI, WINDOW_STEPS, N_PERSISTENT_CLONES
))

base_tmp <- tempfile("moire-stream-bench-")
dir.create(base_tmp, recursive = TRUE)
on.exit(unlink(base_tmp, recursive = TRUE), add = TRUE)

results <- list()
win_sizes <- NULL
for (steps in STEP_COUNTS) {
  sdir <- file.path(base_tmp, sprintf("store-%d", steps))
  t_w <- system.time(write_synthetic_namibia_store(sdir, steps, WINDOW_STEPS))[[3]]
  if (is.null(win_sizes)) {
    win_sizes <- measure_window_sizes(sdir)
  }
  m <- measure_subprocess_rss(sdir)
  results[[as.character(steps)]] <- m
  cat(sprintf(
    "  steps = %3d (%d Windows) | write = %.2fs | peak RSS = %.2f MiB | %s\n",
    steps, as.integer(ceiling(steps / WINDOW_STEPS)), t_w,
    m$rss_bytes / (1024^2), m$result
  ))
}

rss_low <- results[[as.character(STEP_COUNTS[[1L]])]]$rss_bytes
rss_high <- results[[as.character(STEP_COUNTS[[2L]])]]$rss_bytes
delta_bytes <- rss_high - rss_low

cat(sprintf(
  "One Window table size: %.2f MiB on disk | %.2f MiB decoded tables | %.2f MiB draw block\n",
  win_sizes$disk_bytes / (1024^2),
  win_sizes$raw_table_bytes / (1024^2),
  win_sizes$block_bytes / (1024^2)
))
cat(sprintf(
  "Peak RSS change (%d -> %d steps): %+.2f MiB (abs %.2f MiB vs %.2f MiB one Window decoded tables)\n",
  STEP_COUNTS[[1L]], STEP_COUNTS[[2L]],
  delta_bytes / (1024^2), abs(delta_bytes) / (1024^2),
  win_sizes$raw_table_bytes / (1024^2)
))
