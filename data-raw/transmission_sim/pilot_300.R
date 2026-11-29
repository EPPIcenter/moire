# 300-host facility pilot on build 0c395ab comparing all 4 Paper 1 arms:
#   - MOIRE `none`  (one population, clone_sharing + clone_families + group_parents = 2)
#   - MOIRE `paper` (known sites = reported facilities, site_field at facility coordinates,
#                    free_origin, founder_mismatch_beta = 1e5, kin_table_moves with
#                    kin_table_shift = 0, clone_formation_fraction = 0, descent_share)
#   - `dcifer_pooled`  (Dcifer own naive COI + pooled calcAfreq)
#   - `dcifer_persite` (Dcifer own naive COI + per-facility calcAfreq; within-site only)
#
# Usage:
#   Rscript data-raw/transmission_sim/pilot_300.R <lib> <out_dir> [seed] [loci] [chains] [burnin] [samples] [dcifer_cores] [mode]
#
# `mode` is "all" (default: runs all 4 arms and writes final bundle), or one of
# "none", "paper", "dcifer" (writes arm RDS to <out_dir>/arms/ so arms can run
# in parallel OS processes without nested mclapply), or "assemble" (combines
# saved arm RDS files into the final bundle and prints the full summary).
#
# Defaults: lib = /tmp/moire_0c395ab, out_dir = data-raw/transmission_sim/pilot_out,
#           seed = 1, loci = 26, chains = 4, burnin = 600, samples = 400, dcifer_cores = 6, mode = "all".

args <- commandArgs(trailingOnly = TRUE)
arg <- function(k, d) if (length(args) >= k && nzchar(args[k])) args[k] else d

lib <- arg(1L, "/tmp/moire_0c395ab")
out_dir <- arg(2L, "data-raw/transmission_sim/pilot_out")
seed <- as.integer(arg(3L, "1"))
num_loci <- as.integer(arg(4L, "26"))
chains <- as.integer(arg(5L, "4"))
burnin <- as.integer(arg(6L, "600"))
samples <- as.integer(arg(7L, "400"))
dcifer_cores <- as.integer(arg(8L, "6"))
mode <- arg(9L, "all")
if (!mode %in% c("all", "none", "paper", "dcifer", "assemble")) {
  stop("mode must be one of: all, none, paper, dcifer, assemble")
}

options(width = 160L)
suppressMessages({
  library(moire, lib.loc = lib)
  library(pfsim)
  library(dcifer)
})
for (f in c("dcifer_arm.R", "harness_summary.R")) {
  source(file.path("data-raw/transmission_sim", f))
}

# Generate 2,000-host field on 6x6 lattice (16 villages, 20 steps), sample 300
# hosts under 3x3 = 9 facility grid, then observe `num_loci` loci.
# Field and sample depend only on `seed`, so 26-locus and 100-locus runs share
# the exact same field, sampled hosts, and truth table.
panel <- pfsim::mad4hatter_d1
r <- recombination_fractions(panel)
field_loci <- nrow(panel)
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
field <- simulate_field(hosts, landscape, r, dispersal = 2, bite_rate = 0.6, cotransmission = 0.5)
set.seed(10000L + seed)
sampled <- sample_field(field, "facility", n = 300L, facilities = facilities, attend = 0.5)
set.seed(20000L + seed * 1000L + num_loci)
observed_loci <- sort(sample.int(field_loci, num_loci))
sim <- observe_sample(field, sampled, landscape, loci = observed_loci, epsilon_pos = 0.01, epsilon_neg = 0.05)
truth <- pair_table(field, sampled)

cat(sprintf(
  "Field seed=%d: %d sampled hosts (facility, %d/9 facilities occupied, mean true COI %.2f), %d loci, %d pairs\n",
  seed, nrow(sampled), length(unique(sampled$facility)), mean(sim$sample_cois), num_loci, nrow(truth)
))

# Extract MOIRE arm outputs + convergence diagnostics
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
    mean_eps_pos = mean(ep$post_eps_pos_mean),
    mean_eps_neg = mean(en$post_eps_neg_mean),
    mean_rel = mean(rel$post_relatedness_mean)
  )

  list(
    arm = arm_name,
    type = "moire",
    pairs = pairs_df,
    coi = coi,
    effective_coi = ecoi,
    minutes = minutes,
    diagnostics = diagnostics
  )
}

arm_dir <- file.path(out_dir, "arms")
dir.create(arm_dir, recursive = TRUE, showWarnings = FALSE)
arm_path <- function(nm) file.path(arm_dir, sprintf("pilot300_s%d_l%d_%s.rds", seed, num_loci, nm))

# 1. MOIRE `none`
if (mode %in% c("all", "none")) {
  cat(sprintf("[%s] Running MOIRE none (seed=%d, L=%d, %d chains x %d+%d)...\n",
              format(Sys.time(), "%H:%M:%S"), seed, num_loci, chains, burnin, samples))
  flush.console()
  t0 <- Sys.time()
  fit_none <- moire::run_mcmc(
    sim, sim$is_missing,
    clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
    num_chains = chains, num_cores = chains,
    burnin = burnin, samples_per_chain = samples,
    verbose = FALSE, seed = 1000L + seed
  )
  min_none <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  arm_none <- extract_moire_arm("none", fit_none, sim, truth, min_none)
  rm(fit_none); gc(FALSE)
  saveRDS(arm_none, arm_path("none"))
  cat(sprintf("[%s] MOIRE none done in %.2f min (flags=%d, max_ecoi_rhat=%.3f, min_ecoi_ess=%.1f, max_param_rhat=%.3f)\n",
              format(Sys.time(), "%H:%M:%S"), min_none, arm_none$diagnostics$n_flags,
              arm_none$diagnostics$max_ecoi_rhat, arm_none$diagnostics$min_ecoi_ess,
              arm_none$diagnostics$max_param_rhat))
  if (mode == "none") quit(status = 0L)
}

# 2. MOIRE `paper` (using reported facility sites and facility coordinates)
if (mode %in% c("all", "paper")) {
  cat(sprintf("[%s] Running MOIRE paper (seed=%d, L=%d, %d chains x %d+%d)...\n",
              format(Sys.time(), "%H:%M:%S"), seed, num_loci, chains, burnin, samples))
  flush.console()
  sites <- match(sampled$facility, sort(unique(sampled$facility)))
  names(sites) <- sim$sample_ids
  site_levels <- factor(sites, levels = seq_len(max(sites)))
  site_coordinates <- cbind(
    x = as.numeric(tapply(sampled$reported_x, site_levels, mean)),
    y = as.numeric(tapply(sampled$reported_y, site_levels, mean))
  )
  rownames(site_coordinates) <- as.character(seq_len(nrow(site_coordinates)))

  t0 <- Sys.time()
  fit_paper <- moire::run_mcmc(
    sim, sim$is_missing,
    clone_sharing = TRUE, clone_families = TRUE,
    group_parents = 2L, founder_mismatch_beta = 1e5,
    free_origin = TRUE, population_labels = sites,
    site_field = TRUE, site_coordinates = site_coordinates,
    kin_table_moves = TRUE, kin_table_shift = 0,
    clone_formation_fraction = 0, descent_share = TRUE,
    num_chains = chains, num_cores = chains,
    burnin = burnin, samples_per_chain = samples,
    verbose = FALSE, seed = 1000L + seed
  )
  min_paper <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  arm_paper <- extract_moire_arm("paper", fit_paper, sim, truth, min_paper)
  rm(fit_paper); gc(FALSE)
  saveRDS(arm_paper, arm_path("paper"))
  cat(sprintf("[%s] MOIRE paper done in %.2f min (flags=%d, max_ecoi_rhat=%.3f, min_ecoi_ess=%.1f, max_param_rhat=%.3f)\n",
              format(Sys.time(), "%H:%M:%S"), min_paper, arm_paper$diagnostics$n_flags,
              arm_paper$diagnostics$max_ecoi_rhat, arm_paper$diagnostics$min_ecoi_ess,
              arm_paper$diagnostics$max_param_rhat))
  if (mode == "paper") quit(status = 0L)
}

# 3 & 4. Dcifer pooled and per-site
if (mode %in% c("all", "dcifer")) {
  cat(sprintf("[%s] Running Dcifer pooled & per-site (seed=%d, L=%d, %d cores)...\n",
              format(Sys.time(), "%H:%M:%S"), seed, num_loci, dcifer_cores))
  flush.console()
  dc <- run_dcifer_arms(sim, sampled, truth, nr = 1000L, tol = 1e-5, lrank = 2L, num_cores = dcifer_cores)
  saveRDS(dc, arm_path("dcifer"))
  cat(sprintf("[%s] Dcifer done: pooled %.2f min, persite %.2f min\n",
              format(Sys.time(), "%H:%M:%S"), dc$dcifer_pooled$minutes, dc$dcifer_persite$minutes))
  if (mode == "dcifer") quit(status = 0L)
}

if (mode == "assemble") {
  arm_none <- readRDS(arm_path("none"))
  arm_paper <- readRDS(arm_path("paper"))
  dc <- readRDS(arm_path("dcifer"))
}

bundle <- list(
  meta = list(
    seed = seed,
    loci = num_loci,
    n_hosts = nrow(sampled),
    field_hosts = 2000L,
    scheme = "facility",
    n_facilities = nrow(facilities),
    chains = chains,
    burnin = burnin,
    samples = samples,
    moire_lib = lib,
    commit = "0c395ab"
  ),
  facilities = facilities,
  sampled = sampled,
  truth = truth,
  true_coi = sim$sample_cois,
  sample_ids = sim$sample_ids,
  arms = list(
    none = arm_none,
    paper = arm_paper,
    dcifer_pooled = dc$dcifer_pooled,
    dcifer_persite = dc$dcifer_persite
  )
)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_path <- file.path(out_dir, sprintf("pilot300_s%d_l%d_facility.rds", seed, num_loci))
saveRDS(bundle, out_path)
cat("Saved bundle:", out_path, "\n")

cat("\n--- CONVERGENCE DIAGNOSTICS ---\n")
for (anm in c("none", "paper")) {
  d <- bundle$arms[[anm]]$diagnostics
  cat(sprintf(
    "\nMOIRE %s: %.2f min | flags=%d | ecoi Rhat max=%.3f (95%%=%.3f), ESS min=%.1f (med=%.1f) | param Rhat max=%.3f, ESS min=%.1f | mean eps_pos=%.4f, eps_neg=%.4f, rel=%.3f\n",
    anm, bundle$arms[[anm]]$minutes, d$n_flags, d$max_ecoi_rhat, d$q95_ecoi_rhat,
    d$min_ecoi_ess, d$med_ecoi_ess, d$max_param_rhat, d$min_param_ess,
    d$mean_eps_pos, d$mean_eps_neg, d$mean_rel
  ))
  pd <- d$param_diag
  pd$post_mean <- round(pd$post_mean, 4)
  pd$post_med <- round(pd$post_med, 4)
  pd$rhat <- round(pd$rhat, 3)
  pd$ess <- round(pd$ess, 1)
  print(pd, row.names = FALSE)
  if (d$n_flags > 0L) {
    cat("check_fit flags (first 15):\n")
    print(utils::head(d$flags, 15L), row.names = FALSE)
  }
}

summary_res <- summarize_bundle(bundle)
print_harness_summary(summary_res)
