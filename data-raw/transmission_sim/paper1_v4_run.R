#!/usr/bin/env Rscript
# Unified v4 CoreHPC production runner for the spatial transmission benchmark.
#
# Runs one cell (scheme, seed, loci, arm) directly into a native resumable
# Windowed Parquet run store (ADR-0020/0021) using the unified v4 model:
#   - Clone-slot raised lineage law (ADR-0014 amended 2026-11-29)
#   - Log-space allele frequencies with no 1e-12 simplex floor (ADR-0028)
#   - Default NUTS samplers for frequencies, site field, and read-count
#     within-host parameters (ADR-0022, ADR-0023, ADR-0024, ADR-0029)
#   - Resumable Parquet store with Slurm SIGINT flush & requeue
#   - Post-hoc within-sample strain phasing (`phase_samples()`, ADR-0026) on
#     read-count arms evaluated against true `sim$strain_weights`
#
# Outputs written under <out_dir>:
#   stores/store_<prefix>_<arm>/      resumable Parquet run store
#   arms/<prefix>_<arm>.rds           production arm summary (for paper1_aggregate.R)
#   rich/rich_<prefix>_<arm>.rds      full rich summaries + NUTS diagnostics
#   phasing/phase_<prefix>_<arm>.rds  post-hoc phase_samples() (read-count arms)
#
# Environment toggles:
#   PAPER1_RICH_UNCHECKED=1   allow data mismatch vs ref_dir truth (local tests)
#   PAPER1_NO_PHASE=1         skip post-hoc phase_samples() on read-count arms
#   PAPER1_PHASE_MAX_COI=6    max_coi passed to phase_samples() (default 6)
#   PAPER1_PHASE_IS=1024      is_samples passed to phase_samples() (default 1024)
#   PAPER1_WINDOW=250         Parquet store Window size in sweeps (default 250)
#   PAPER1_WITHIN_THREADS=1   within_chain_threads per chain (default 1)
#
# Usage (from package root):
#   Rscript data-raw/transmission_sim/paper1_v4_run.R \
#     <lib> <out_dir> <ref_dir> <scheme> <seed> <loci> <arm> \
#     [chains] [burnin] [samples] [cores] [window]

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 7L) {
  stop(paste(
    "Usage: Rscript data-raw/transmission_sim/paper1_v4_run.R",
    "<lib> <out_dir> <ref_dir> <scheme> <seed> <loci> <arm>",
    "[chains] [burnin] [samples] [cores] [window]"
  ))
}
arg <- function(k, d) if (length(args) >= k && nzchar(args[k])) args[k] else d

lib      <- args[1L]
out_dir  <- args[2L]
ref_dir  <- args[3L]
scheme   <- args[4L]
seed     <- as.integer(args[5L])
num_loci <- as.integer(args[6L])
arm      <- args[7L]
chains   <- as.integer(arg(8L, "4"))
burnin   <- as.integer(arg(9L, "2000"))
samples  <- as.integer(arg(10L, "1000"))
cores    <- as.integer(arg(11L, as.character(chains)))
window   <- as.integer(arg(12L, Sys.getenv("PAPER1_WINDOW", "250")))
within_threads <- as.integer(Sys.getenv("PAPER1_WITHIN_THREADS", "1"))
unchecked <- nzchar(Sys.getenv("PAPER1_RICH_UNCHECKED"))
skip_phase <- nzchar(Sys.getenv("PAPER1_NO_PHASE"))
phase_max_coi <- as.integer(Sys.getenv("PAPER1_PHASE_MAX_COI", "6"))
phase_is <- as.integer(Sys.getenv("PAPER1_PHASE_IS", "1024"))

moire_arms <- c("paper_cnt", "paper_bin", "fmodel_cnt", "fmodel_bin", "none_cnt", "none")
if (!arm %in% moire_arms) {
  stop("arm must be one of: ", paste(moire_arms, collapse = ", "))
}
counts <- grepl("_cnt$", arm)

options(width = 160L)
if (nzchar(lib) && lib != "-") {
  suppressMessages(library(moire, lib.loc = lib))
} else {
  suppressMessages(library(moire))
}

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
source(file.path(dirname(script_file), "paper1_data.R"))
paper1_source_simulator()

prefix    <- sprintf("paper1_%s_s%02d_l%03d", scheme, seed, num_loci)
store_out <- file.path(out_dir, "stores", sprintf("store_%s_%s", prefix, arm))
arm_out   <- file.path(out_dir, "arms", sprintf("%s_%s.rds", prefix, arm))
rich_out  <- file.path(out_dir, "rich", sprintf("rich_%s_%s.rds", prefix, arm))
phase_out <- file.path(out_dir, "phasing", sprintf("phase_%s_%s.rds", prefix, arm))

dir.create(dirname(store_out), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(arm_out), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(rich_out), recursive = TRUE, showWarnings = FALSE)
if (counts && !skip_phase) {
  dir.create(dirname(phase_out), recursive = TRUE, showWarnings = FALSE)
}

all_done <- file.exists(arm_out) && file.exists(rich_out) &&
  (!counts || skip_phase || file.exists(phase_out))
if (all_done) {
  cat("Already complete, skipping:", prefix, arm, "\n")
  quit(status = 0L)
}

stamp <- function(...) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), sprintf(...)))
  flush.console()
}

# ---- 1. Rebuild deterministic field & check against production truth ----
d <- paper1_make_data(scheme, seed, num_loci)
sim <- d$sim
truth <- d$truth
sampled <- d$sampled
truth_ref <- file.path(ref_dir, "truth", sprintf("truth_%s_s%02d_l%03d.rds", scheme, seed, num_loci))
bad <- if (file.exists(truth_ref)) paper1_check_data(d, truth_ref) else "no truth file"
if (length(bad)) {
  msg <- sprintf("rebuilt data differ from %s in: %s", truth_ref, paste(bad, collapse = ", "))
  if (!unchecked) stop(msg)
  stamp("UNCHECKED: %s", msg)
} else {
  stamp("data match %s", basename(truth_ref))
}
st <- paper1_sites(d)
sites <- st$sites
site_coordinates <- st$site_coordinates

# ---- 2. Run or resume native Parquet run store ----
store_is_finished <- function(store_dir) {
  if (!file.exists(file.path(store_dir, "analysis.rds"))) return(FALSE)
  an <- readRDS(file.path(store_dir, "analysis.rds"))
  for (cn in as.character(an$chains)) {
    ck_path <- file.path(store_dir, cn, "checkpoint.rds")
    if (!file.exists(ck_path)) return(FALSE)
    ck <- readRDS(ck_path)
    if (is.null(ck$samples_done) || is.null(ck$samples_target) ||
        ck$samples_done < ck$samples_target) {
      return(FALSE)
    }
  }
  TRUE
}

call <- list(
  sim, sim$is_missing,
  count_observation = counts,
  r_alpha = 1, r_beta = 3,
  clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
  num_chains = chains, num_cores = cores,
  within_chain_threads = within_threads,
  burnin = burnin, samples_per_chain = samples,
  output_dir = store_out, window = window,
  verbose = TRUE, seed = 1000L + seed
)
if (counts) call$detection_reads <- 10
if (!arm %in% c("none", "none_cnt")) {
  call <- c(call, list(
    founder_mismatch_beta = 1e5, free_origin = TRUE, population_labels = sites,
    kin_table_moves = TRUE, clone_formation_fraction = 0, descent_share = TRUE
  ))
  if (arm %in% c("paper_bin", "paper_cnt")) {
    call <- c(call, list(site_field = TRUE, site_coordinates = site_coordinates, kin_table_shift = 0))
  } else {
    call$site_field <- FALSE
  }
}

t0 <- Sys.time()
minutes_file <- file.path(store_out, "mcmc_minutes.rds")
prev_minutes <- if (file.exists(minutes_file)) as.numeric(readRDS(minutes_file)) else 0
run_status <- "completed"
ran_mcmc <- FALSE
if (store_is_finished(store_out)) {
  stamp("store already finished at %s; proceeding to summaries", store_out)
} else if (file.exists(file.path(store_out, "analysis.rds"))) {
  stamp("resuming %s %s at %s", prefix, arm, store_out)
  ran_mcmc <- TRUE
  run_status <- tryCatch(
    {
      moire::resume_mcmc(store_out, num_cores = cores, verbose = TRUE)
      "completed"
    },
    moire_interrupted = function(e) {
      stamp("interrupted on resume: %s", conditionMessage(e))
      "interrupted"
    }
  )
} else {
  stamp("fitting %s %s (n=%d, L=%d, %d chains x %d+%d, window=%d, wthreads=%d)",
        prefix, arm, nrow(sampled), num_loci, chains, burnin, samples, window, within_threads)
  ran_mcmc <- TRUE
  run_status <- tryCatch(
    {
      do.call(moire::run_mcmc, call)
      "completed"
    },
    moire_interrupted = function(e) {
      stamp("interrupted: %s", conditionMessage(e))
      "interrupted"
    }
  )
}

elapsed_min <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
if (ran_mcmc && dir.exists(store_out)) {
  saveRDS(prev_minutes + elapsed_min, minutes_file)
}

if (identical(run_status, "interrupted")) {
  job_id <- Sys.getenv("SLURM_ARRAY_JOB_ID", unset = "")
  task_id <- Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "")
  if (nzchar(job_id) && nzchar(task_id)) {
    stamp("requeueing Slurm task %s_%s", job_id, task_id)
    system2("scontrol", c("requeue", paste0(job_id, "_", task_id)))
  } else if (nzchar(Sys.getenv("SLURM_JOB_ID", unset = ""))) {
    stamp("requeueing Slurm job %s", Sys.getenv("SLURM_JOB_ID"))
    system2("scontrol", c("requeue", Sys.getenv("SLURM_JOB_ID")))
  }
  quit(status = 0L)
}

minutes <- if (ran_mcmc) (prev_minutes + elapsed_min) else prev_minutes
stamp("MCMC done in %.2f min; opening store", minutes)
store <- moire::open_moire_store(store_out)

# ---- 3. Extract NUTS diagnostics from each chain's checkpoint.rds ----
extract_store_nuts_diagnostics <- function(store) {
  sum_block <- function(obj) {
    acc <- c(attempts = 0, accepts = 0, accept_stat_sum = 0,
             divergences = 0, burnin_divergences = 0,
             total_leapfrog_steps = 0, max_depth_hits = 0,
             infeasible_starts = 0, n_blocks = 0)
    walk <- function(x) {
      if (!is.list(x)) return(invisible(NULL))
      if (!is.null(x$attempts) && !is.null(x$divergences)) {
        acc["attempts"] <<- acc["attempts"] + as.numeric(x$attempts)
        acc["accepts"] <<- acc["accepts"] + as.numeric(x$accepts)
        acc["accept_stat_sum"] <<- acc["accept_stat_sum"] + as.numeric(x$accept_stat_sum)
        acc["divergences"] <<- acc["divergences"] + as.numeric(x$divergences)
        acc["burnin_divergences"] <<- acc["burnin_divergences"] + as.numeric(x$burnin_divergences)
        acc["total_leapfrog_steps"] <<- acc["total_leapfrog_steps"] + as.numeric(x$total_leapfrog_steps)
        acc["max_depth_hits"] <<- acc["max_depth_hits"] + as.numeric(x$max_depth_hits)
        acc["infeasible_starts"] <<- acc["infeasible_starts"] + as.numeric(x$infeasible_starts)
        acc["n_blocks"] <<- acc["n_blocks"] + 1
      } else {
        for (el in x) walk(el)
      }
    }
    walk(obj)
    acc
  }

  by_key <- list()
  for (rdir in store$run_dirs) {
    ck_path <- file.path(rdir, "checkpoint.rds")
    if (!file.exists(ck_path)) next
    ck <- readRDS(ck_path)
    cold_idx <- if (!is.null(ck$state$swap_indices) && length(ck$state$swap_indices)) {
      as.integer(ck$state$swap_indices[1L]) + 1L
    } else 1L
    ch <- ck$state$chains[[cold_idx]]
    nkeys <- grep("nuts", names(ch), value = TRUE)
    for (k in nkeys) {
      v <- sum_block(ch[[k]])
      by_key[[k]] <- if (is.null(by_key[[k]])) v else (by_key[[k]] + v)
    }
  }
  if (!length(by_key)) {
    return(list(blocks = data.frame(), total_attempts = 0, total_divergences = 0,
                div_pct = 0, total_infeasible = 0, total_max_depth = 0))
  }
  df <- do.call(rbind, lapply(names(by_key), function(k) {
    v <- by_key[[k]]
    data.frame(
      block = k,
      n_blocks = as.integer(v["n_blocks"]),
      attempts = as.numeric(v["attempts"]),
      divergences = as.numeric(v["divergences"]),
      div_pct = if (v["attempts"] > 0) 100 * v["divergences"] / v["attempts"] else 0,
      burnin_divergences = as.numeric(v["burnin_divergences"]),
      max_depth_hits = as.numeric(v["max_depth_hits"]),
      infeasible_starts = as.numeric(v["infeasible_starts"]),
      mean_accept_stat = if (v["attempts"] > 0) v["accept_stat_sum"] / v["attempts"] else NA_real_,
      mean_leapfrog = if (v["attempts"] > 0) v["total_leapfrog_steps"] / v["attempts"] else NA_real_,
      stringsAsFactors = FALSE
    )
  }))
  tot_att <- sum(df$attempts)
  tot_div <- sum(df$divergences)
  list(
    blocks = df,
    total_attempts = tot_att,
    total_divergences = tot_div,
    div_pct = if (tot_att > 0) 100 * tot_div / tot_att else 0,
    total_infeasible = sum(df$infeasible_starts),
    total_max_depth = sum(df$max_depth_hits)
  )
}

nuts_diag <- extract_store_nuts_diagnostics(store)
stamp("NUTS diag: div=%.3f%% (%g/%g), infeas=%g, max_depth=%g",
      nuts_diag$div_pct, nuts_diag$total_divergences, nuts_diag$total_attempts,
      nuts_diag$total_infeasible, nuts_diag$total_max_depth)

# ---- 4. Summaries directly from the Parquet run store ----
soft <- function(expr, what) {
  tryCatch(expr, error = function(e) {
    stamp("summary '%s' failed: %s", what, conditionMessage(e))
    structure(list(error = conditionMessage(e)), class = "paper1_rich_error")
  })
}

model <- getFromNamespace("fit_model", "moire")(store)
shared <- moire::summarize_shared_clones(store)
stamp("shared clones summarized")

key <- function(x, y) paste(pmin(x, y), pmax(x, y))
pair_match <- match(
  key(truth$i, truth$j),
  key(match(shared$pairs$sample_1, sim$sample_ids), match(shared$pairs$sample_2, sim$sample_ids))
)
coi  <- moire::summarize_coi(store)
ecoi <- moire::summarize_effective_coi(store)
rel  <- soft(moire::summarize_relatedness(store), "relatedness")
ep   <- soft(moire::summarize_epsilon_pos(store), "eps_pos")
en   <- soft(moire::summarize_epsilon_neg(store), "eps_neg")

# ---- 5. Production arm file (matching paper1_run.R schema + diagnostics$nuts) ----
if (!file.exists(arm_out)) {
  pairs_df <- data.frame(
    i = truth$i,
    j = truth$j,
    post_related = shared$pairs$post_related[pair_match],
    post_descent = shared$pairs$post_shared_descent[pair_match],
    stringsAsFactors = FALSE
  )

  n_ch <- length(store$run_dirs)
  chain_des_cor_min <- NA_real_
  chain_des_cor_mean <- NA_real_
  chain_kin_rate_sd <- NA_real_
  if (n_ch >= 2L) {
    ch_des <- matrix(NA_real_, nrow = nrow(truth), ncol = n_ch)
    ch_kin <- numeric(n_ch)
    for (c_idx in seq_len(n_ch)) {
      sub_st <- moire::open_moire_store(store$run_dirs[[c_idx]])
      p_c <- moire::summarize_shared_clones(sub_st)$pairs
      ch_des[, c_idx] <- p_c$post_shared_descent[pair_match]
      ch_kin[c_idx] <- mean(p_c$post_related[pair_match] > 0.5)
    }
    cm <- stats::cor(ch_des)
    off <- cm[upper.tri(cm)]
    chain_des_cor_min <- min(off, na.rm = TRUE)
    chain_des_cor_mean <- mean(off, na.rm = TRUE)
    chain_kin_rate_sd <- stats::sd(ch_kin)
  }

  invisible(utils::capture.output(flags <- moire::check_fit(store)))

  split_rhat_fn        <- getFromNamespace("split_rhat", "moire")
  ess_chains_fn        <- getFromNamespace("ess_chains", "moire")
  fit_series_fn        <- getFromNamespace("fit_series", "moire")
  fit_series_fields_fn <- getFromNamespace("fit_series_fields", "moire")
  fit_view_fn          <- getFromNamespace("fit_view", "moire")
  sample_ecoi_fn       <- getFromNamespace("sample_effective_coi", "moire")
  ecoi_fields_fn       <- getFromNamespace("effective_coi_fields", "moire")

  eview <- fit_view_fn(store, ecoi_fields_fn(model))
  n_s <- length(sim$sample_ids)
  ecoi_rhat <- numeric(n_s)
  ecoi_ess <- numeric(n_s)
  for (s in seq_len(n_s)) {
    ch_s <- lapply(eview$chains, function(ch) sample_ecoi_fn(ch, s, model))
    ecoi_rhat[s] <- split_rhat_fn(ch_s)
    ecoi_ess[s] <- ess_chains_fn(ch_s)
  }
  rm(eview)

  pview <- fit_view_fn(store, fit_series_fields_fn(model))
  pseries <- fit_series_fn(pview)
  rm(pview)
  param_diag <- do.call(rbind, lapply(pseries, function(ps) {
    vals <- unlist(ps$chains, use.names = FALSE)
    data.frame(
      parameter = ps$parameter,
      population = ps$population,
      post_mean = mean(vals),
      post_med = stats::median(vals),
      rhat = split_rhat_fn(ps$chains),
      ess = ess_chains_fn(ps$chains),
      stringsAsFactors = FALSE
    )
  }))

  arm_res <- list(
    arm = arm,
    type = "moire",
    meta = list(
      scheme = scheme, seed = seed, loci = num_loci,
      chains = chains, burnin = burnin, samples = samples,
      count_observation = counts, r_beta = 3,
      store_dir = store_out,
      max_shared_clones = store$sampler_args$max_shared_clones,
      freq_sampler = store$sampler_args$freq_sampler,
      site_field_sampler = store$sampler_args$site_field_sampler,
      within_host_sampler = store$sampler_args$within_host_sampler
    ),
    pairs = pairs_df,
    coi = coi,
    effective_coi = ecoi,
    minutes = minutes,
    diagnostics = list(
      n_flags = nrow(flags),
      flags = flags,
      max_ecoi_rhat = max(ecoi_rhat, na.rm = TRUE),
      q95_ecoi_rhat = as.numeric(stats::quantile(ecoi_rhat, 0.95, na.rm = TRUE)),
      min_ecoi_ess = min(ecoi_ess, na.rm = TRUE),
      med_ecoi_ess = stats::median(ecoi_ess, na.rm = TRUE),
      max_param_rhat = max(param_diag$rhat, na.rm = TRUE),
      min_param_ess = min(param_diag$ess, na.rm = TRUE),
      param_diag = param_diag,
      chain_des_cor_min = chain_des_cor_min,
      chain_des_cor_mean = chain_des_cor_mean,
      chain_kin_rate_sd = chain_kin_rate_sd,
      mean_eps_pos = if (!inherits(ep, "paper1_rich_error")) mean(ep$post_eps_pos_mean, na.rm = TRUE) else NA_real_,
      mean_eps_neg = if (!inherits(en, "paper1_rich_error")) mean(en$post_eps_neg_mean, na.rm = TRUE) else NA_real_,
      mean_rel = if (!inherits(rel, "paper1_rich_error")) mean(rel$post_relatedness_mean, na.rm = TRUE) else NA_real_,
      nuts = nuts_diag
    )
  )
  tmp <- sprintf("%s.tmp.%d", arm_out, Sys.getpid())
  saveRDS(arm_res, tmp); file.rename(tmp, arm_out)
  stamp("arm file written to %s", arm_out)
}

# ---- 6. Rich summary file (matching paper1_rich.R schema) ----
if (!file.exists(rich_out)) {
  arm_ref <- file.path(ref_dir, "arms", sprintf("%s_%s.rds", prefix, arm))
  repro <- if (file.exists(arm_ref)) {
    ref <- readRDS(arm_ref)
    list(
      arm_file = arm_ref,
      max_abs_related = max(abs(ref$pairs$post_related - shared$pairs$post_related[pair_match])),
      max_abs_descent = max(abs(ref$pairs$post_descent - shared$pairs$post_shared_descent[pair_match])),
      cor_descent = stats::cor(ref$pairs$post_descent, shared$pairs$post_shared_descent[pair_match]),
      max_abs_coi_mean = max(abs(ref$coi$post_coi_mean - coi$post_coi_mean)),
      ref_minutes = ref$minutes
    )
  } else {
    list(arm_file = NA_character_)
  }

  sample_group_draws_store <- function(store, k_sites) {
    fit_view_fn <- getFromNamespace("fit_view", "moire")
    v <- fit_view_fn(store, c(
      "carried_clones", "clone_family", "clone_origin",
      "clone_outsider_origin", "clone_parent_likeness",
      "clone_partial", "clone_descent_share"
    ))
    n <- length(v$args$data$sample_ids)
    zero <- function() matrix(0, n, max(k_sites, 1L))
    acc <- list(
      steps = 0L, slots = numeric(n), linked_slots = numeric(n), any_linked = numeric(n),
      shared_slots = numeric(n), origin_all = zero(), origin_linked = zero(),
      outsider_all = zero(),
      likeness_sum = numeric(n), likeness_n = numeric(n),
      partial_linked = numeric(n), descent_share_sum = numeric(n)
    )
    for (ch in v$chains) {
      steps <- length(ch$clone_family)
      has_origin   <- !is.null(ch$clone_origin) && length(ch$clone_origin) == steps
      has_outsider <- !is.null(ch$clone_outsider_origin) && length(ch$clone_outsider_origin) == steps
      has_likeness <- !is.null(ch$clone_parent_likeness) && length(ch$clone_parent_likeness) == steps
      has_share    <- !is.null(ch$clone_partial) && length(ch$clone_partial) == steps
      for (s in seq_len(steps)) {
        fam <- ch$clone_family[[s]]
        if (!length(fam)) { acc$steps <- acc$steps + 1L; next }
        carried <- lapply(ch$carried_clones, function(x) x[[s]])
        who <- rep(seq_len(n), lengths(carried))
        clone <- unlist(carried)
        acc$steps <- acc$steps + 1L
        if (!length(clone)) next
        carriers <- tabulate(clone, length(fam))
        fam_size <- tabulate(fam, max(fam))
        shared_clone <- carriers[clone] >= 2L
        linked <- shared_clone | fam_size[fam[clone]] >= 2L
        add <- function(x, w = rep(1, length(who))) {
          out <- numeric(n); t <- tapply(w, who, sum); out[as.integer(names(t))] <- t; x + out
        }
        acc$slots <- add(acc$slots)
        acc$linked_slots <- add(acc$linked_slots, as.numeric(linked))
        acc$shared_slots <- add(acc$shared_slots, as.numeric(shared_clone))
        acc$any_linked[unique(who[linked])] <- acc$any_linked[unique(who[linked])] + 1
        if (has_origin) {
          o <- ch$clone_origin[[s]][clone]
          tab <- table(factor(who, seq_len(n)), factor(o, seq_len(k_sites)))
          acc$origin_all <- acc$origin_all + unclass(tab)
          if (any(linked)) {
            tab <- table(factor(who[linked], seq_len(n)), factor(o[linked], seq_len(k_sites)))
            acc$origin_linked <- acc$origin_linked + unclass(tab)
          }
        }
        if (has_outsider) {
          o <- ch$clone_outsider_origin[[s]][clone]
          tab <- table(factor(who, seq_len(n)), factor(o, seq_len(k_sites)))
          acc$outsider_all <- acc$outsider_all + unclass(tab)
        }
        in_group <- fam_size[fam[clone]] >= 2L
        if (has_likeness && any(in_group)) {
          h <- ch$clone_parent_likeness[[s]][clone]
          acc$likeness_sum <- add(acc$likeness_sum, ifelse(in_group & !is.na(h), h, 0))
          acc$likeness_n <- add(acc$likeness_n, as.numeric(in_group & !is.na(h)))
        }
        if (has_share && any(linked)) {
          acc$partial_linked <- add(acc$partial_linked, as.numeric(linked & ch$clone_partial[[s]][clone] == 1L))
          acc$descent_share_sum <- add(acc$descent_share_sum, ifelse(linked, ch$clone_descent_share[[s]][clone], 0))
        }
      }
    }
    per_sample <- with(acc, data.frame(
      sample_id = v$args$data$sample_ids,
      post_clone_slots = slots / steps,
      post_linked_slots = linked_slots / steps,
      post_shared_slots = shared_slots / steps,
      post_any_linked = any_linked / steps,
      post_parent_likeness = ifelse(likeness_n > 0, likeness_sum / likeness_n, NA_real_),
      post_partial_linked = ifelse(linked_slots > 0, partial_linked / linked_slots, NA_real_),
      post_descent_share_linked = ifelse(linked_slots > 0, descent_share_sum / linked_slots, NA_real_),
      stringsAsFactors = FALSE
    ))
    norm <- function(m) m / pmax(rowSums(m), 1e-300)
    list(per_sample = per_sample,
         origin_all = norm(acc$origin_all), origin_linked = norm(acc$origin_linked),
         outsider_all = norm(acc$outsider_all),
         origin_linked_weight = rowSums(acc$origin_linked) / acc$steps)
  }

  evenness <- if (model$observation == "counts") {
    soft({
      ev <- getFromNamespace("fit_view", "moire")(store, "within_host_evenness")
      data.frame(
        sample_id = sim$sample_ids,
        post_evenness_mean = vapply(seq_along(sim$sample_ids), function(i) {
          mean(unlist(lapply(ev$chains, function(ch) ch$within_host_evenness[[i]])))
        }, numeric(1)),
        stringsAsFactors = FALSE
      )
    }, "evenness")
  } else NULL

  k_sites <- model$num_populations
  sample_xy <- cbind(sampled$reported_x, sampled$reported_y)
  rownames(sample_xy) <- sim$sample_ids
  series <- soft({
    pview <- getFromNamespace("fit_view", "moire")(
      store, getFromNamespace("fit_series_fields", "moire")(model)
    )
    out <- lapply(getFromNamespace("fit_series", "moire")(pview), function(ps) {
      list(parameter = ps$parameter, population = ps$population, chains = ps$chains)
    })
    rm(pview)
    out
  }, "series")

  rich_res <- list(
    meta = list(
      scheme = scheme, seed = seed, loci = num_loci, arm = arm,
      chains = chains, burnin = burnin, samples = samples,
      minutes = minutes, moire_lib = lib, checked = !length(bad),
      store_dir = store_out, model = model,
      max_shared_clones = store$sampler_args$max_shared_clones,
      freq_sampler = store$sampler_args$freq_sampler,
      site_field_sampler = store$sampler_args$site_field_sampler,
      within_host_sampler = store$sampler_args$within_host_sampler
    ),
    repro = repro,
    nuts_diagnostics = nuts_diag,
    sampled = sampled, sample_ids = sim$sample_ids, true_coi = sim$sample_cois,
    observed_loci = d$observed_loci, loci = sim$loci,
    truth = truth,
    extras = paper1_truth_extras(d),
    pair_match = pair_match,
    shared = shared,
    coi = coi,
    effective_coi = ecoi,
    relatedness = rel,
    eps_pos = ep,
    eps_neg = en,
    evenness = evenness,
    allele_freqs = soft(moire::summarize_allele_freqs(store), "allele_freqs"),
    he = soft(moire::summarize_he(store), "he"),
    series = series,
    groups_by_sample = soft(sample_group_draws_store(store, k_sites), "groups_by_sample"),
    kin_rate_sites = soft(moire::summarize_kin_rates(store, sites = sites, site_pairs = TRUE), "kin_rate_sites"),
    kin_rate_distance = soft(moire::summarize_kin_rates(
      store, coordinates = sample_xy, distance_breaks = c(0, 2, 5, 10, 20, 40, Inf)
    ), "kin_rate_distance"),
    called = lapply(seq_along(sim$data), function(l) {
      m <- do.call(rbind, sim$data[[l]])
      m[sim$is_missing[l, ], ] <- NA
      m
    })
  )
  tmp <- sprintf("%s.tmp.%d", rich_out, Sys.getpid())
  saveRDS(rich_res, tmp); file.rename(tmp, rich_out)
  stamp("rich summaries written to %s", rich_out)
}

# ---- 7. Post-hoc phase_samples() on read-count arms ----
if (counts && !skip_phase && !file.exists(phase_out)) {
  stamp("running post-hoc phase_samples() (max_coi=%d, is=%d, threads=%d)",
        phase_max_coi, phase_is, cores)
  tp0 <- Sys.time()
  ph <- soft(
    moire::phase_samples(
      store,
      dropout = TRUE,
      relatedness = TRUE,
      max_coi = phase_max_coi,
      read_dispersion = "free",
      is_samples = phase_is,
      is_max_samples = max(2048L, phase_is * 2L),
      num_draws = 500L,
      num_threads = cores,
      seed = 1000L + seed
    ),
    "phase_samples"
  )
  phase_minutes <- as.numeric(difftime(Sys.time(), tp0, units = "mins"))
  if (!inherits(ph, "paper1_rich_error")) {
    idx <- match(ph$samples$sample_id, sim$sample_ids)
    true_w <- sim$strain_weights[idx]
    true_coi <- as.integer(sim$sample_cois[idx])
    true_minor <- vapply(true_w, function(w) if (length(w)) min(w) else NA_real_, numeric(1))
    true_major <- vapply(true_w, function(w) if (length(w)) max(w) else NA_real_, numeric(1))

    eval_df <- cbind(
      ph$samples,
      true_coi = true_coi,
      true_minor_prop = true_minor,
      true_major_prop = true_major,
      coi_exact = ph$samples$coi_map == true_coi,
      minor_err = ph$samples$minor_prop_mean - true_minor,
      major_err = ph$samples$major_prop_mean - true_major
    )
    poly <- true_coi >= 2L
    metrics <- list(
      n_samples = nrow(eval_df),
      n_polyclonal = sum(poly, na.rm = TRUE),
      coi_map_acc = mean(eval_df$coi_exact, na.rm = TRUE),
      coi_mae = mean(abs(eval_df$post_coi_mean - eval_df$true_coi), na.rm = TRUE),
      minor_mae_poly = mean(abs(eval_df$minor_err[poly]), na.rm = TRUE),
      minor_rmse_poly = sqrt(mean(eval_df$minor_err[poly]^2, na.rm = TRUE)),
      minor_cor_poly = if (sum(poly) >= 3L) stats::cor(eval_df$minor_prop_mean[poly], eval_df$true_minor_prop[poly]) else NA_real_,
      major_mae_poly = mean(abs(eval_df$major_err[poly]), na.rm = TRUE),
      major_rmse_poly = sqrt(mean(eval_df$major_err[poly]^2, na.rm = TRUE)),
      psis_k_gt_07 = mean(eval_df$psis_k_hat > 0.7, na.rm = TRUE),
      median_psis_k = stats::median(eval_df$psis_k_hat, na.rm = TRUE),
      phase_minutes = phase_minutes
    )
    phase_res <- list(
      meta = list(scheme = scheme, seed = seed, loci = num_loci, arm = arm,
                  phase_minutes = phase_minutes),
      settings = ph$settings,
      eval = eval_df,
      by_coi = ph$by_coi,
      metrics = metrics
    )
    tmp <- sprintf("%s.tmp.%d", phase_out, Sys.getpid())
    saveRDS(phase_res, tmp); file.rename(tmp, phase_out)
    stamp("phasing done in %.2f min | COI acc=%.3f | poly minor MAE=%.3f cor=%.3f | PSIS>0.7=%.1f%%",
          phase_minutes, metrics$coi_map_acc, metrics$minor_mae_poly,
          metrics$minor_cor_poly, 100 * metrics$psis_k_gt_07)
  }
}

stamp("COMPLETE %s %s", prefix, arm)
