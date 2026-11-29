# Paper 1 (Option B) CoreHPC production runner for the spatial transmission simulator.
# Runs one task: (scheme, seed, loci, arm) on build 0c395ab.
#
# Usage:
#   Rscript data-raw/transmission_sim/paper1_run.R <lib> <out_dir> <scheme> <seed> <loci> <arm> [chains] [burnin] [samples] [cores]
#
# Arguments:
#   lib      : R library containing moire (e.g. Rlib_0c395ab)
#   out_dir  : output directory (e.g. $MOIRE_DIR/out/paper1_v2)
#   scheme   : "facility" (3x3 = 9 facilities, attend = 0.5) or "reactive" (index = 20, radius = 2)
#   seed     : field seed (integer, e.g. 1..10)
#   loci     : number of observed loci (26, 50, 100, 150) — strictly nested per seed
#   arm      : "paper_cnt" (read counts), "paper_bin" (binary), "none" (K=1 binary),
#              or "dcifer" (dcifer_pooled + dcifer_persite at r_null = 0, 0.25, 0.30)
#   chains   : number of MCMC chains (default 4)
#   burnin   : burn-in sweeps per chain (default 2000)
#   samples  : post-burn-in sweeps per chain (default 1000)
#   cores    : CPU cores (default = chains for MOIRE, 4 for dcifer)
#
# Each MOIRE arm's moire_fit is kept whole in <out_dir>/fits/ beside its
# summary in <out_dir>/arms/: a summary alone means a refit of hours for
# every later question. The field itself is kept by paper1_save_data.R (it
# does not rebuild on another platform).
#
# Field generation (single-oocyst 4-chromatid tetrad meiosis), sampling, and the
# full 166-locus mechanistic read-count observation (persistent host-level strain
# proportions w_i ~ Dir(1), amplification noise, log-normal depth, sporadic locus
# failure & contaminants, >=10 reads & >=1% filter) depend ONLY on (scheme, seed).
# Panels 26 ⊂ 50 ⊂ 100 ⊂ 150 slice that single 166-locus observation so every
# locus has identical read counts and dropouts across panel sizes and arms.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 6L) {
  stop("Usage: Rscript data-raw/transmission_sim/paper1_run.R <lib> <out_dir> <scheme> <seed> <loci> <arm> [chains] [burnin] [samples] [cores]")
}
arg <- function(k, d) if (length(args) >= k && nzchar(args[k])) args[k] else d

lib      <- args[1L]
out_dir  <- args[2L]
scheme   <- args[3L]
seed     <- as.integer(args[4L])
num_loci <- as.integer(args[5L])
arm      <- args[6L]
chains   <- as.integer(arg(7L, "4"))
burnin   <- as.integer(arg(8L, "2000"))
samples  <- as.integer(arg(9L, "1000"))
cores    <- as.integer(arg(10L, as.character(chains)))

if (!scheme %in% c("facility", "reactive")) stop("scheme must be facility or reactive")
if (!arm %in% c("paper_cnt", "paper_bin", "fmodel_cnt", "fmodel_bin", "none_cnt", "none", "dcifer")) {
  stop("arm must be paper_cnt, paper_bin, fmodel_cnt, fmodel_bin, none_cnt, none, or dcifer")
}

options(width = 160L)
suppressMessages({
  library(moire, lib.loc = lib)
  library(pfsim)
  if (arm == "dcifer") library(dcifer)
})
if (arm == "dcifer") source("data-raw/transmission_sim/dcifer_arm.R")

arm_dir <- file.path(out_dir, "arms")
truth_dir <- file.path(out_dir, "truth")
dir.create(arm_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(truth_dir, recursive = TRUE, showWarnings = FALSE)

arm_out <- file.path(arm_dir, sprintf("paper1_%s_s%02d_l%03d_%s.rds", scheme, seed, num_loci, arm))
if (file.exists(arm_out)) {
  cat("Already exists, skipping:", arm_out, "\n")
  quit(status = 0L)
}

# 1. Deterministic field (single-oocyst tetrad meiosis) + sample
panel <- pfsim::mad4hatter_d1
r <- recombination_fractions(panel)
field_loci <- nrow(panel)
if (num_loci > field_loci) stop("num_loci exceeds panel size: ", field_loci)

side <- 6L
spacing <- 10
extent <- (side - 1) * spacing
grid_pts <- seq(extent / 6, extent - extent / 6, length.out = 3L)
facilities <- as.matrix(expand.grid(x = grid_pts, y = grid_pts))
rownames(facilities) <- paste0("F", seq_len(nrow(facilities)))

set.seed(seed)
landscape <- simulate_landscape(
  side = side, size = 100L, num_loci = field_loci,
  num_alleles = sample(4:12, field_loci, replace = TRUE), generations = 600L
)
hosts <- make_hosts(2000L, side, spacing, villages = 16L)
field <- simulate_field(
  hosts, landscape, r,
  dispersal = 2, bite_rate = 0.6, cotransmission = 0.5, single_oocyst = TRUE
)

scheme_offset <- if (scheme == "facility") 10000L else 15000L
set.seed(scheme_offset + seed)
sampled <- if (scheme == "facility") {
  sample_field(field, "facility", n = 300L, facilities = facilities, attend = 0.5)
} else {
  sample_field(field, "reactive", n = 300L, index = 20L, radius = 2)
}

# 2. Mechanistic read-count observation drawn ONCE over all 166 loci per (scheme, seed),
#    then sliced to strictly nested locus subsets 26 ⊂ 50 ⊂ 100 ⊂ 150.
set.seed(20000L + seed)
locus_perm <- sample.int(field_loci)
observed_loci <- sort(locus_perm[seq_len(num_loci)])

set.seed(30000L + (if (scheme == "facility") 0L else 5000L) + seed)
full_sim <- observe_reads(
  field, sampled, landscape, loci = seq_len(field_loci),
  strain_alpha = 1.0, amp_conc = 25,
  depth_median = 300, depth_log_sd = 0.8,
  locus_fail = 0.02, contam_prob = 0.01,
  min_reads = 10L, min_frac = 0.01
)

sim <- list(
  data = full_sim$data[observed_loci],
  read_counts = full_sim$read_counts[observed_loci],
  depth = full_sim$depth[observed_loci, , drop = FALSE],
  detection_floor = full_sim$detection_floor,
  is_missing = full_sim$is_missing[observed_loci, , drop = FALSE],
  sample_ids = full_sim$sample_ids,
  loci = full_sim$loci[observed_loci],
  allele_freqs = full_sim$allele_freqs[observed_loci],
  sample_cois = full_sim$sample_cois,
  hosts = full_sim$hosts,
  strain_ids = full_sim$strain_ids,
  loci_used = observed_loci,
  strain_weights = full_sim$strain_weights,
  obs_stats = full_sim$obs_stats
)
rm(full_sim)
truth <- pair_table(field, sampled)

# Save shared truth/sample metadata once per (scheme, seed, loci) via atomic rename
truth_out <- file.path(truth_dir, sprintf("truth_%s_s%02d_l%03d.rds", scheme, seed, num_loci))
if (!file.exists(truth_out)) {
  tmp_truth <- sprintf("%s.tmp.%d", truth_out, Sys.getpid())
  saveRDS(list(
    meta = list(
      scheme = scheme, seed = seed, loci = num_loci,
      n_hosts = nrow(sampled), field_hosts = 2000L,
      observed_loci = observed_loci,
      obs_mode = "reads", single_oocyst = TRUE, r_beta = 3,
      moire_lib = lib, commit = "0c395ab"
    ),
    facilities = facilities,
    sampled = sampled,
    truth = truth,
    true_coi = sim$sample_cois,
    sample_ids = sim$sample_ids,
    obs_stats = sim$obs_stats
  ), tmp_truth)
  file.rename(tmp_truth, truth_out)
}

site_col <- if (scheme == "facility") "facility" else "village"
n_sites <- length(unique(sampled[[site_col]]))
cat(sprintf(
  "[%s] Paper1-v2 task: scheme=%s seed=%d L=%d arm=%s | n=%d (%d %ss, mean COI %.2f) | drop=%.1f%% (minor15=%.1f%%) miss=%.1f%% fp/loc=%.4f\n",
  format(Sys.time(), "%Y-%m-%d %H:%M:%S"), scheme, seed, num_loci, arm,
  nrow(sampled), n_sites, site_col, mean(sim$sample_cois),
  100 * sim$obs_stats["dropout_all"], 100 * sim$obs_stats["dropout_minor15"],
  100 * sim$obs_stats["missing_loci"], sim$obs_stats["fp_per_locus"]
))
flush.console()

extract_moire_arm <- function(arm_name, fit, sim, truth, minutes) {
  pairs_raw <- moire::summarize_shared_clones(fit)$pairs
  key <- function(x, y) paste(pmin(x, y), pmax(x, y))
  m <- match(
    key(truth$i, truth$j),
    key(match(pairs_raw$sample_1, sim$sample_ids), match(pairs_raw$sample_2, sim$sample_ids))
  )
  pairs_df <- data.frame(
    i = truth$i,
    j = truth$j,
    post_related = pairs_raw$post_related[m],
    post_descent = pairs_raw$post_shared_descent[m],
    stringsAsFactors = FALSE
  )

  # Direct between-chain agreement on the scientific pairwise estimands
  n_ch <- length(fit$chains)
  chain_des_cor_min <- NA_real_
  chain_des_cor_mean <- NA_real_
  chain_kin_rate_sd <- NA_real_
  if (n_ch >= 2L) {
    ch_des <- matrix(NA_real_, nrow = nrow(truth), ncol = n_ch)
    ch_kin <- numeric(n_ch)
    for (c_idx in seq_len(n_ch)) {
      f_sub <- fit
      f_sub$chains <- fit$chains[c_idx]
      p_c <- moire::summarize_shared_clones(f_sub)$pairs
      ch_des[, c_idx] <- p_c$post_shared_descent[m]
      ch_kin[c_idx] <- mean(p_c$post_related[m] > 0.5)
    }
    cm <- stats::cor(ch_des)
    off <- cm[upper.tri(cm)]
    chain_des_cor_min <- min(off, na.rm = TRUE)
    chain_des_cor_mean <- mean(off, na.rm = TRUE)
    chain_kin_rate_sd <- stats::sd(ch_kin)
  }

  coi <- moire::summarize_coi(fit)
  ecoi <- moire::summarize_effective_coi(fit)
  rel <- moire::summarize_relatedness(fit)
  ep <- moire::summarize_epsilon_pos(fit)
  en <- moire::summarize_epsilon_neg(fit)

  utils::capture.output(flags <- moire::check_fit(fit))

  split_rhat_fn <- getFromNamespace("split_rhat", "moire")
  ess_chains_fn <- getFromNamespace("ess_chains", "moire")
  fit_series_fn <- getFromNamespace("fit_series", "moire")
  fit_model_fn <- getFromNamespace("fit_model", "moire")
  sample_ecoi_fn <- getFromNamespace("sample_effective_coi", "moire")

  fmodel <- fit_model_fn(fit)
  n_s <- length(sim$sample_ids)
  ecoi_rhat <- numeric(n_s)
  ecoi_ess <- numeric(n_s)
  for (s in seq_len(n_s)) {
    ch_s <- lapply(fit$chains, function(ch) sample_ecoi_fn(ch, s, fmodel))
    ecoi_rhat[s] <- split_rhat_fn(ch_s)
    ecoi_ess[s] <- ess_chains_fn(ch_s)
  }

  pseries <- fit_series_fn(fit)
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

  diagnostics <- list(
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
    mean_eps_pos = mean(ep$post_eps_pos_mean, na.rm = TRUE),
    mean_eps_neg = mean(en$post_eps_neg_mean, na.rm = TRUE),
    mean_rel = mean(rel$post_relatedness_mean, na.rm = TRUE)
  )

  list(
    arm = arm_name,
    type = "moire",
    meta = list(
      scheme = scheme, seed = seed, loci = num_loci,
      chains = chains, burnin = burnin, samples = samples,
      count_observation = grepl("_cnt$", arm_name), r_beta = 3
    ),
    pairs = pairs_df,
    coi = coi,
    effective_coi = ecoi,
    minutes = minutes,
    diagnostics = diagnostics
  )
}

# The fit, whole, before anything reads it.
keep_fit <- function(fit) {
  fit_out <- file.path(out_dir, "fits", sub("\\.rds$", "", basename(arm_out)))
  fit_out <- paste0(sub("/paper1_", "/fit_paper1_", fit_out), ".rds")
  dir.create(dirname(fit_out), recursive = TRUE, showWarnings = FALSE)
  tmp_fit <- sprintf("%s.tmp.%d", fit_out, Sys.getpid())
  saveRDS(fit, tmp_fit)
  file.rename(tmp_fit, fit_out)
}

t0 <- Sys.time()
if (arm %in% c("none", "none_cnt")) {
  fit <- if (identical(arm, "none_cnt")) {
    moire::run_mcmc(
      sim, sim$is_missing,
      count_observation = TRUE, detection_reads = 10,
      r_alpha = 1, r_beta = 3,
      clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
      num_chains = chains, num_cores = cores,
      burnin = burnin, samples_per_chain = samples,
      verbose = TRUE, seed = 1000L + seed
    )
  } else {
    moire::run_mcmc(
      sim, sim$is_missing,
      count_observation = FALSE,
      r_alpha = 1, r_beta = 3,
      clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
      num_chains = chains, num_cores = cores,
      burnin = burnin, samples_per_chain = samples,
      verbose = TRUE, seed = 1000L + seed
    )
  }
  minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  keep_fit(fit)
  res <- extract_moire_arm(arm, fit, sim, truth, minutes)
  rm(fit); gc(FALSE)
} else if (arm %in% c("fmodel_bin", "fmodel_cnt")) {
  raw_sites <- sampled[[site_col]]
  sites <- match(raw_sites, sort(unique(raw_sites)))
  names(sites) <- sim$sample_ids

  fit <- if (identical(arm, "fmodel_cnt")) {
    moire::run_mcmc(
      sim, sim$is_missing,
      count_observation = TRUE, detection_reads = 10,
      r_alpha = 1, r_beta = 3,
      clone_sharing = TRUE, clone_families = TRUE,
      group_parents = 2L, founder_mismatch_beta = 1e5,
      free_origin = TRUE, population_labels = sites,
      site_field = FALSE,
      kin_table_moves = TRUE,
      clone_formation_fraction = 0, descent_share = TRUE,
      num_chains = chains, num_cores = cores,
      burnin = burnin, samples_per_chain = samples,
      verbose = TRUE, seed = 1000L + seed
    )
  } else {
    moire::run_mcmc(
      sim, sim$is_missing,
      count_observation = FALSE,
      r_alpha = 1, r_beta = 3,
      clone_sharing = TRUE, clone_families = TRUE,
      group_parents = 2L, founder_mismatch_beta = 1e5,
      free_origin = TRUE, population_labels = sites,
      site_field = FALSE,
      kin_table_moves = TRUE,
      clone_formation_fraction = 0, descent_share = TRUE,
      num_chains = chains, num_cores = cores,
      burnin = burnin, samples_per_chain = samples,
      verbose = TRUE, seed = 1000L + seed
    )
  }
  minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  keep_fit(fit)
  res <- extract_moire_arm(arm, fit, sim, truth, minutes)
  rm(fit); gc(FALSE)
} else if (arm %in% c("paper_bin", "paper_cnt")) {
  raw_sites <- sampled[[site_col]]
  sites <- match(raw_sites, sort(unique(raw_sites)))
  names(sites) <- sim$sample_ids
  site_levels <- factor(sites, levels = seq_len(max(sites)))
  site_coordinates <- cbind(
    x = as.numeric(tapply(sampled$reported_x, site_levels, mean)),
    y = as.numeric(tapply(sampled$reported_y, site_levels, mean))
  )
  rownames(site_coordinates) <- as.character(seq_len(nrow(site_coordinates)))

  fit <- if (identical(arm, "paper_cnt")) {
    moire::run_mcmc(
      sim, sim$is_missing,
      count_observation = TRUE, detection_reads = 10,
      r_alpha = 1, r_beta = 3,
      clone_sharing = TRUE, clone_families = TRUE,
      group_parents = 2L, founder_mismatch_beta = 1e5,
      free_origin = TRUE, population_labels = sites,
      site_field = TRUE, site_coordinates = site_coordinates,
      kin_table_moves = TRUE, kin_table_shift = 0,
      clone_formation_fraction = 0, descent_share = TRUE,
      num_chains = chains, num_cores = cores,
      burnin = burnin, samples_per_chain = samples,
      verbose = TRUE, seed = 1000L + seed
    )
  } else {
    moire::run_mcmc(
      sim, sim$is_missing,
      count_observation = FALSE,
      r_alpha = 1, r_beta = 3,
      clone_sharing = TRUE, clone_families = TRUE,
      group_parents = 2L, founder_mismatch_beta = 1e5,
      free_origin = TRUE, population_labels = sites,
      site_field = TRUE, site_coordinates = site_coordinates,
      kin_table_moves = TRUE, kin_table_shift = 0,
      clone_formation_fraction = 0, descent_share = TRUE,
      num_chains = chains, num_cores = cores,
      burnin = burnin, samples_per_chain = samples,
      verbose = TRUE, seed = 1000L + seed
    )
  }
  minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  keep_fit(fit)
  res <- extract_moire_arm(arm, fit, sim, truth, minutes)
  rm(fit); gc(FALSE)
} else {
  res <- run_dcifer_arms(
    sim, sampled, truth,
    nr = 1000L, tol = 1e-5, lrank = 2L, num_cores = cores,
    extra_rnull = c(0.25, 0.30)
  )
  minutes <- res$dcifer_pooled$minutes + res$dcifer_persite$minutes
}

tmp_out <- sprintf("%s.tmp.%d", arm_out, Sys.getpid())
saveRDS(res, tmp_out)
file.rename(tmp_out, arm_out)

if (arm %in% c("none", "none_cnt", "fmodel_bin", "fmodel_cnt", "paper_bin", "paper_cnt")) {
  d <- res$diagnostics
  cat(sprintf(
    "[%s] DONE %s (scheme=%s seed=%d L=%d): %.2f min | flags=%d | ecoi Rhat q95=%.3f max=%.3f medESS=%.0f | param Rhat max=%.3f minESS=%.0f | pairCor min=%.4f kinSD=%.5f\n",
    format(Sys.time(), "%Y-%m-%d %H:%M:%S"), arm, scheme, seed, num_loci,
    minutes, d$n_flags, d$q95_ecoi_rhat, d$max_ecoi_rhat, d$med_ecoi_ess,
    d$max_param_rhat, d$min_param_ess, d$chain_des_cor_min, d$chain_kin_rate_sd
  ))
} else {
  cat(sprintf(
    "[%s] DONE dcifer (scheme=%s seed=%d L=%d): pooled %.2f min, persite %.2f min\n",
    format(Sys.time(), "%Y-%m-%d %H:%M:%S"), scheme, seed, num_loci,
    res$dcifer_pooled$minutes, res$dcifer_persite$minutes
  ))
}
