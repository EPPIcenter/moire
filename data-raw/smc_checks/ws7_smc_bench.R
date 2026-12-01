# WS7 validation & equal-budget benchmark script (Stages 7A and 7B).
#
# Run against an optimized build installed with `R CMD INSTALL --preclean`:
#   Rscript data-raw/smc_checks/ws7_smc_bench.R <lib_dir> [seeds]
#
# Defaults: 8 independent seeds per benchmark trap.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) {
  stop("usage: Rscript data-raw/smc_checks/ws7_smc_bench.R <lib_dir> [n_seeds]")
}
lib <- args[1]
n_seeds <- if (length(args) >= 2L) as.integer(args[2]) else 8L
suppressMessages(library(moire, lib.loc = lib))
options(width = 160)

source("tests/testthat/helper-probe.R")
source("tests/testthat/helper-slot-probe.R")

# Split-Rhat (Gelman et al. 2013) across chains for a list of numeric vectors.
calc_rhat <- function(chains_vec) {
  m <- length(chains_vec)
  if (m < 2L) return(NA_real_)
  n <- min(lengths(chains_vec))
  if (n < 4L) return(NA_real_)
  half <- floor(n / 2L)
  mat <- do.call(cbind, lapply(chains_vec, function(v) {
    v <- v[seq_len(2L * half)]
    cbind(v[seq_len(half)], v[(half + 1L):(2L * half)])
  }))
  n_s <- nrow(mat)
  m_s <- ncol(mat)
  chain_means <- colMeans(mat)
  chain_vars <- apply(mat, 2, stats::var)
  W <- mean(chain_vars)
  B <- n_s * stats::var(chain_means)
  if (!is.finite(W) || W <= 0) return(if (B == 0) 1.0 else Inf)
  var_hat <- ((n_s - 1) / n_s) * W + (1 / n_s) * B
  sqrt(var_hat / W)
}

# Adjusted Rand Index between two integer clusterings of the same length.
adjusted_rand_index <- function(a, b) {
  tab <- table(a, b)
  comb2 <- function(x) x * (x - 1) / 2
  sum_ij <- sum(comb2(tab))
  sum_i <- sum(comb2(rowSums(tab)))
  sum_j <- sum(comb2(colSums(tab)))
  n <- length(a)
  total <- comb2(n)
  expected <- sum_i * sum_j / total
  denom <- 0.5 * (sum_i + sum_j) - expected
  if (denom == 0) return(1.0)
  (sum_ij - expected) / denom
}

# Modal posterior partition from a chain's population_labels (aligned via
# co-assignment hierarchical clustering, label-invariant).
modal_partition_from_chain <- function(ch, k) {
  z_list <- ch$population_labels
  n_s <- length(z_list)
  n_steps <- length(z_list[[1]])
  # Use last half of recorded draws for posterior partition.
  use <- seq(max(1L, floor(n_steps / 2L)), n_steps)
  z_mat <- do.call(rbind, lapply(z_list, function(v) v[use]))
  co <- matrix(0, n_s, n_s)
  for (t in seq_len(ncol(z_mat))) {
    co <- co + outer(z_mat[, t], z_mat[, t], `==`)
  }
  co <- co / ncol(z_mat)
  hc <- stats::hclust(stats::as.dist(1 - co), method = "average")
  stats::cutree(hc, k = k)
}

cat("=========================================================================\n")
cat("WS7 Stage 7A: Optimized Exact-Enumeration & Scale Validation\n")
cat("=========================================================================\n")
cat(sprintf("OpenMP enabled: %s\n\n", moire:::openmp_enabled()))

# Pull exact reference helpers from test-smc-oracle.R without running tests.
test_exprs <- parse("tests/testthat/test-smc-oracle.R")
eval(test_exprs[1:2])

# 7A.1: slot_probe_data full continuous+discrete K=1
data_k1 <- slot_probe_data()
args_k1 <- probe_args(
  data_k1, allow_relatedness = FALSE, max_coi = 2L,
  mean_coi_shape = 2, mean_coi_scale = 0.5,
  eps_pos_alpha = 1, eps_pos_beta = 19,
  eps_neg_alpha = 2, eps_neg_beta = 18,
  burnin = 0L, seed = 101L
)
ex_k1 <- exact_k1_marginal(data_k1, args_k1)
smc_k1 <- moire:::smc_oracle_probe(
  args_k1, num_particles = 512L, rejuv_sweeps = 5L, ess_fraction = 0.5,
  replicates = 4L
)
cat(sprintf("7A.1 K=1 full (slot_probe_data, %d states): exact=%.5f  smc=%.5f  diff=%+.5f  se=%.5f  stages=%d  time=%.3fs\n",
            ex_k1$num_states, ex_k1$log_z, smc_k1$log_z,
            smc_k1$log_z - ex_k1$log_z, smc_k1$log_z_se,
            smc_k1$n_stages, smc_k1$runtime_seconds))

# 7A.2: K=2 unlabelled full F-model
set.seed(7)
sim_k2 <- moire::simulate_data(
  coi_rate = 1, num_samples = 3,
  locus_freq_alphas = list(c(3, 1), c(1, 3)),
  epsilon_pos = 0.02, epsilon_neg = 0.1
)
args_k2 <- probe_args(
  sim_k2, num_populations = 2L, population_concentration = 1,
  drift_alpha = 2, drift_beta = 5, hierarchical_drift = FALSE,
  sample_ancestral = FALSE, ancestral_offset = 0, allow_relatedness = FALSE,
  max_coi = 2L, mean_coi_shape = 2, mean_coi_scale = 0.5,
  eps_pos_alpha = 1, eps_pos_beta = 19, eps_neg_alpha = 2, eps_neg_beta = 18,
  split_merge_interval = 1L, label_gibbs_interval = 1L, burnin = 0L, seed = 202L
)
ex_k2 <- exact_k2_marginal(sim_k2, args_k2)
smc_k2 <- moire:::smc_oracle_probe(
  args_k2, num_particles = 512L, rejuv_sweeps = 6L, ess_fraction = 0.5,
  replicates = 4L
)
cat(sprintf("7A.2 K=2 unlabelled (3 samples, 2 loci):    exact=%.5f  smc=%.5f  diff=%+.5f  se=%.5f  stages=%d  time=%.3fs\n",
            ex_k2$log_z, smc_k2$log_z, smc_k2$log_z - ex_k2$log_z,
            smc_k2$log_z_se, smc_k2$n_stages, smc_k2$runtime_seconds))

# 7A.3: clone_sharing + clone_families (urn M=0 and parent law M=2)
set.seed(1)
sim_cl <- moire::simulate_data(
  coi_rate = 1.5, num_samples = 2,
  locus_freq_alphas = list(rep(1, 2), rep(1, 2)),
  epsilon_pos = 0.05, epsilon_neg = 0.1
)
held_moves <- c(
  "eps_neg", "eps_pos", "kappa", "p", "drift", "drift_hyper", "p_anc",
  "z", "clone_groups", "pi", "split_merge", "mean_coi", "samples",
  "clone_fill", "clone_concentration", "founder_mismatch", "group_drift",
  "family_joining", "partial_member_rate", "parent_likeness",
  "group_status", "clone_sides", "side_rates", "kin_tables"
)
for (gp in c(0L, 2L)) {
  args_cl <- probe_args(
    sim_cl, allow_relatedness = FALSE, clone_sharing = TRUE,
    clone_families = TRUE, group_parents = gp, descent_share = FALSE,
    parent_sides = FALSE, max_coi = 2L, max_shared_clones = 2L,
    burnin = 0L, seed = 303L + gp
  )
  ex_cl <- moire:::exact_coi_slot_log_z(
    args_cl, z = c(0L, 0L), rho = 0.5, gamma = 1.5, eta = 0.1,
    xi = 0.5, group_drift = 0.5, coi_rate = 1.2
  )
  smc_cl <- moire:::smc_oracle_probe(
    args_cl, num_particles = 512L, rejuv_sweeps = 5L, ess_fraction = 0.5,
    replicates = 4L, skip = held_moves, fixed_scenario = ex_cl$scenario
  )
  cat(sprintf("7A.3 clone_families (gp=%d, %5d states):  exact=%.5f  smc=%.5f  diff=%+.5f  se=%.5f  stages=%d  time=%.3fs\n",
              gp, ex_cl$num_states, ex_cl$log_z, smc_cl$log_z,
              smc_cl$log_z - ex_cl$log_z, smc_cl$log_z_se,
              smc_cl$n_stages, smc_cl$runtime_seconds))
}

# 7A.4: Planted-error detection summary
b_ratio <- moire:::smc_oracle_probe(
  args_k1, num_particles = 512L, rejuv_sweeps = 5L, ess_fraction = 0.5,
  replicates = 4L, rejuv_temp_scale = 0.5
)
b_init <- moire:::smc_oracle_probe(
  args_k1, num_particles = 512L, rejuv_sweeps = 5L, ess_fraction = 0.5,
  replicates = 2L, init_mode = "heuristic"
)
b_skip <- moire:::smc_oracle_probe(
  args_k1, num_particles = 512L, rejuv_sweeps = 5L, ess_fraction = 0.5,
  replicates = 2L, skip = c("latent_genotypes", "m", "samples")
)
cat(sprintf("\nPlanted-error detection (true log_z = %.5f):\n", ex_k1$log_z))
cat(sprintf("  rejuv_temp_scale = 0.5:   smc=%.5f  diff=%+.5f  se=%.5f  (z = %+.1f)\n",
            b_ratio$log_z, b_ratio$log_z - ex_k1$log_z, b_ratio$log_z_se,
            (b_ratio$log_z - ex_k1$log_z) / max(b_ratio$log_z_se, 1e-6)))
cat(sprintf("  heuristic init:           smc=%.5f  diff=%+.5f  se=%.5f  (z = %+.1f)\n",
            b_init$log_z, b_init$log_z - ex_k1$log_z, b_init$log_z_se,
            (b_init$log_z - ex_k1$log_z) / max(b_init$log_z_se, 1e-6)))
cat(sprintf("  skipped latent/m/samples: smc=%.5f  diff=%+.5f  se=%.5f  (z = %+.1f)\n",
            b_skip$log_z, b_skip$log_z - ex_k1$log_z, b_skip$log_z_se,
            (b_skip$log_z - ex_k1$log_z) / max(b_skip$log_z_se, 1e-6)))

# 7A.5: Intractable 20-sample fixtures timing (optimized build, 1 vs 8 threads)
set.seed(1)
sim_med <- moire::simulate_data(
  coi_rate = 2.0, num_samples = 20,
  locus_freq_alphas = replicate(10, rep(1, 5), simplify = FALSE),
  epsilon_pos = 0.01, epsilon_neg = 0.1,
  clone_sharing_fraction = 0.6, clone_concentration = 2,
  clone_families = TRUE, group_drift = 0.6, family_joining_rate = 2 / 3
)
args_med_plain <- probe_args(
  sim_med, allow_relatedness = TRUE, max_coi = 8L, burnin = 0L, seed = 601L
)
smc_med_p1 <- moire:::smc_oracle_probe(
  args_med_plain, num_particles = 256L, rejuv_sweeps = 3L, ess_fraction = 0.5,
  replicates = 1L, num_threads = 1L
)
smc_med_p8 <- moire:::smc_oracle_probe(
  args_med_plain, num_particles = 256L, rejuv_sweeps = 3L, ess_fraction = 0.5,
  replicates = 1L, num_threads = 8L
)
cat(sprintf("\n7A.5a Medium fixture (20 samples, 10 loci, related_strains, P=256, R=3):\n"))
cat(sprintf("  1 thread:  log_z=%.3f (se=%.3f), stages=%d, sweeps=%d, unique=%d/256, time=%.2fs\n",
            smc_med_p1$log_z, smc_med_p1$log_z_se, smc_med_p1$n_stages,
            smc_med_p1$total_sweeps, tail(smc_med_p1$unique_ancestors_trace, 1),
            smc_med_p1$runtime_seconds))
cat(sprintf("  8 threads: log_z=%.3f (se=%.3f), stages=%d, sweeps=%d, unique=%d/256, time=%.2fs (bitwise diff=%.2e)\n",
            smc_med_p8$log_z, smc_med_p8$log_z_se, smc_med_p8$n_stages,
            smc_med_p8$total_sweeps, tail(smc_med_p8$unique_ancestors_trace, 1),
            smc_med_p8$runtime_seconds, abs(smc_med_p1$log_z - smc_med_p8$log_z)))

args_med_fam <- probe_args(
  sim_med, allow_relatedness = TRUE, clone_sharing = TRUE,
  clone_families = TRUE, group_parents = 2L, max_coi = 8L,
  burnin = 0L, seed = 602L
)
smc_med_f8 <- moire:::smc_oracle_probe(
  args_med_fam, num_particles = 256L, rejuv_sweeps = 3L, ess_fraction = 0.5,
  replicates = 1L, num_threads = 8L
)
cat(sprintf("7A.5b Medium fixture (20 samples, 10 loci, clone_families gp=2, P=256, R=3, 8 threads):\n"))
cat(sprintf("  log_z=%.3f (se=%.3f), stages=%d, sweeps=%d, unique=%d/256, time=%.2fs\n\n",
            smc_med_f8$log_z, smc_med_f8$log_z_se, smc_med_f8$n_stages,
            smc_med_f8$total_sweeps, tail(smc_med_f8$unique_ancestors_trace, 1),
            smc_med_f8$runtime_seconds))
flush.console()

cat("=========================================================================\n")
cat("WS7 Stage 7B: Equal-Budget Burn-In Escape Benchmarks\n")
cat("=========================================================================\n\n")

# Helper to time one run_mcmc call (both wall and CPU time).
timed_run <- function(...) {
  pt0 <- proc.time()
  fit <- moire::run_mcmc(...)
  dt <- proc.time() - pt0
  list(fit = fit, wall = unname(dt[["elapsed"]]),
       cpu = unname(dt[["user.self"]] + dt[["sys.self"]] +
                      dt[["user.child"]] + dt[["sys.child"]]))
}

# -------------------------------------------------------------------------
# Trap 1: Unlabelled K = 4 from random starting labels
# -------------------------------------------------------------------------
cat("--- Trap 1: Unlabelled K = 4 from random starting labels ---\n")
set.seed(2026)
k_true <- 4L
n_per_pop <- 12L
n_tot <- k_true * n_per_pop
n_loci_k4 <- 16L
n_alleles_k4 <- 6L
true_z <- rep(seq_len(k_true), each = n_per_pop)
# Generate F-model allele frequencies with F = 0.18 so populations are well
# separated but non-trivial from random starts.
p_anc_k4 <- lapply(seq_len(n_loci_k4), function(l) {
  x <- stats::rgamma(n_alleles_k4, 1)
  x / sum(x)
})
theta_k4 <- (1 - 0.18) / 0.18
pop_freqs_k4 <- lapply(seq_len(k_true), function(k) {
  lapply(seq_len(n_loci_k4), function(l) {
    a <- theta_k4 * p_anc_k4[[l]]
    lg <- log(stats::rgamma(n_alleles_k4, a + 1)) +
      log(stats::runif(n_alleles_k4)) / a
    q <- exp(lg - max(lg))
    q / sum(q)
  })
})
# Simulate each population's samples and combine into one dataset.
sims_k4 <- lapply(seq_len(k_true), function(k) {
  moire::simulate_data(
    coi_rate = 1.8, num_samples = n_per_pop,
    allele_freqs = pop_freqs_k4[[k]],
    epsilon_pos = 0.005, epsilon_neg = 0.05
  )
})
data_k4 <- list(
  data = lapply(seq_len(n_loci_k4), function(l) {
    unlist(lapply(sims_k4, function(s) s$data[[l]]), recursive = FALSE)
  }),
  sample_ids = paste0("S", seq_len(n_tot)),
  loci = paste0("L", seq_len(n_loci_k4)),
  is_missing = matrix(FALSE, nrow = n_loci_k4, ncol = n_tot)
)

seeds_k4 <- 1000L + seq_len(n_seeds) * 17L
samples_k4 <- 250L
smc_p_k4 <- 24L
smc_r_k4 <- 2L
post_burn_k4 <- 50L

n_workers <- min(8L, n_seeds)

# Run SMC warmup across all seeds in parallel (1 thread per seed) to measure
# exact per-seed sweep budget and CPU/wall time cleanly.
res_k4 <- list()
res_k4$smc <- parallel::mclapply(seeds_k4, function(sd) {
  timed_run(
    data_k4, num_populations = 4L, population_concentration = 0.5,
    hierarchical_drift = TRUE, sample_ancestral = TRUE,
    allow_relatedness = TRUE, max_coi = 8L,
    warmup = "smc", smc_particles = smc_p_k4, smc_rejuv_sweeps = smc_r_k4,
    smc_ess_fraction = 0.5, burnin = post_burn_k4, samples_per_chain = samples_k4,
    num_chains = 1L, pt_num_threads = 1L, verbose = FALSE, seed = sd
  )
}, mc.cores = n_workers)

mean_smc_sweeps_k4 <- round(mean(vapply(res_k4$smc, function(r) {
  r$fit$chains[[1]]$smc_warmup$total_sweeps
}, numeric(1))))
burn_mcmc_k4 <- as.integer(mean_smc_sweeps_k4 + post_burn_k4)
# Equal total sweep budget for PT4: (burn_pt + samples) * 4 == burn_mcmc + samples
total_budget_k4 <- burn_mcmc_k4 + samples_k4
burn_pt4_k4 <- max(50L, as.integer(round(total_budget_k4 / 4 - samples_k4)))

res_k4$mcmc <- parallel::mclapply(seeds_k4, function(sd) {
  timed_run(
    data_k4, num_populations = 4L, population_concentration = 0.5,
    hierarchical_drift = TRUE, sample_ancestral = TRUE,
    allow_relatedness = TRUE, max_coi = 8L,
    warmup = "mcmc", burnin = burn_mcmc_k4, samples_per_chain = samples_k4,
    num_chains = 1L, pt_num_threads = 1L, verbose = FALSE, seed = sd
  )
}, mc.cores = n_workers)

res_k4$pt4 <- parallel::mclapply(seeds_k4, function(sd) {
  timed_run(
    data_k4, num_populations = 4L, population_concentration = 0.5,
    hierarchical_drift = TRUE, sample_ancestral = TRUE,
    allow_relatedness = TRUE, max_coi = 8L,
    warmup = "mcmc", pt_chains = 4L, pt_num_threads = 1L,
    burnin = burn_pt4_k4, samples_per_chain = samples_k4,
    num_chains = 1L, verbose = FALSE, seed = sd
  )
}, mc.cores = n_workers)

summarize_k4 <- function(runs, name, sweeps_fn) {
  aris <- vapply(runs, function(r) {
    adjusted_rand_index(modal_partition_from_chain(r$fit$chains[[1]], 4L), true_z)
  }, numeric(1))
  posts <- vapply(runs, function(r) mean(r$fit$chains[[1]]$posterior_sample), numeric(1))
  post_traces <- lapply(runs, function(r) r$fit$chains[[1]]$posterior_sample)
  coi_traces <- lapply(runs, function(r) {
    colMeans(do.call(rbind, r$fit$chains[[1]]$coi))
  })
  rhat_post <- calc_rhat(post_traces)
  rhat_coi <- calc_rhat(coi_traces)
  trapped <- mean(aris < 0.85)
  walls <- vapply(runs, `[[`, numeric(1), "wall")
  cpus <- vapply(runs, `[[`, numeric(1), "cpu")
  sw <- mean(vapply(runs, sweeps_fn, numeric(1)))
  surv <- if (name == "SMC") {
    mean(vapply(runs, function(r) {
      r$fit$chains[[1]]$smc_warmup$unique_ancestors_final / smc_p_k4
    }, numeric(1)))
  } else {
    NA_real_
  }
  cat(sprintf("  %-12s | sweeps=%5.0f | trap(ARI<0.85)=%4.1f%% | mean_ARI=%.3f | mean_post=%8.1f (sd=%5.1f) | Rhat_post=%5.2f | Rhat_coi=%4.2f | surv=%s | wall=%.2fs | cpu=%.2fs\n",
              name, sw, 100 * trapped, mean(aris), mean(posts), stats::sd(posts),
              rhat_post, rhat_coi,
              if (is.na(surv)) "  -- " else sprintf("%4.1f%%", 100 * surv),
              mean(walls), mean(cpus)))
}

cat(sprintf("Fixture: K=4, N=%d, L=%d, A=%d, %d seeds, samples=%d\n",
            n_tot, n_loci_k4, n_alleles_k4, n_seeds, samples_k4))
summarize_k4(res_k4$smc, "SMC", function(r) r$fit$chains[[1]]$smc_warmup$total_sweeps + post_burn_k4 + samples_k4)
summarize_k4(res_k4$mcmc, "MCMC", function(r) burn_mcmc_k4 + samples_k4)
summarize_k4(res_k4$pt4, "PT (4 ch)", function(r) 4 * (burn_pt4_k4 + samples_k4))
cat("\n")
flush.console()

# -------------------------------------------------------------------------
# Trap 2: Mixed-host siblings (data-raw/shared_clone_checks/mixed_host_siblings.R)
# -------------------------------------------------------------------------
cat("--- Trap 2: Mixed-host full siblings (clone_families + descent_share + parent_sides) ---\n")
set.seed(42)
L_sib <- 60L
sibs <- 4L
beside <- 1L
background <- 12L
alleles_sib <- sample(3:10, L_sib, replace = TRUE)
freqs_sib <- lapply(seq_len(L_sib), function(l) {
  x <- stats::rgamma(alleles_sib[l], 1)
  stats::setNames(x / sum(x), paste0("L", l, "_", seq_len(alleles_sib[l])))
})
names(freqs_sib) <- paste0("L", seq_len(L_sib))
draw_strain <- function() {
  vapply(freqs_sib, function(p) sample.int(length(p), 1L, prob = p), integer(1))
}
p1 <- draw_strain()
p2 <- draw_strain()
draw_child <- function() {
  x <- ifelse(stats::runif(L_sib) < 0.5, p2, p1)
  hit <- stats::runif(L_sib) < 0.02
  x[hit] <- vapply(which(hit), function(l) {
    sample.int(length(freqs_sib[[l]]), 1L, prob = freqs_sib[[l]])
  }, integer(1))
  x
}
kids <- replicate(sibs, draw_child())
strains_sib <- c(
  lapply(seq_len(background), function(i) {
    m <- max(1L, stats::rpois(1, 1))
    x <- matrix(replicate(m, draw_strain()), nrow = L_sib)
    storage.mode(x) <- "integer"
    x
  }),
  lapply(seq_len(sibs), function(k) {
    x <- unname(cbind(kids[, k], matrix(replicate(beside, draw_strain()), nrow = L_sib)))
    storage.mode(x) <- "integer"
    x
  })
)
sim_sib <- moire::simulate_data(
  num_samples = length(strains_sib), allele_freqs = freqs_sib,
  strains = strains_sib, epsilon_pos = 0.005, epsilon_neg = 0.05
)
rel_idx <- background + seq_len(sibs)

sib_metrics_from_chain <- function(ch) {
  n_s <- length(ch$clone_family)
  use <- seq(max(1L, floor(n_s / 2L)), n_s)
  pairs <- utils::combn(seq_along(rel_idx), 2)
  per <- t(vapply(use, function(t) {
    fam <- ch$clone_family[[t]]
    F_mat <- ch$clone_founders[[t]]
    part <- ch$clone_partial[[t]]
    held <- lapply(ch$carried_clones[rel_idx], `[[`, t)
    all_f <- fam[unlist(held)]
    if (!length(all_f)) return(c(grouped = 0, member = 0, own = NA_real_))
    top <- as.integer(names(which.max(table(all_f))))
    v <- vapply(seq_along(rel_idx), function(k) {
      S <- strains_sib[[rel_idx[k]]]
      own <- S[, 1]
      fc <- held[[k]][fam[held[[k]]] == top][1]
      if (is.na(fc)) return(c(0, NA_real_, NA_real_))
      amb <- rowSums(S[, -1, drop = FALSE] != own) > 0
      c(1, as.numeric(part[fc] == 0L),
        if (any(amb)) mean(F_mat[amb, fc] == own[amb]) else mean(F_mat[, fc] == own))
    }, numeric(3))
    together <- mean(apply(pairs, 2, function(q) {
      length(intersect(fam[held[[q[1]]]], fam[held[[q[2]]]])) > 0
    }))
    c(grouped = together, member = mean(v[2, ], na.rm = TRUE),
      own = mean(v[3, ], na.rm = TRUE))
  }, numeric(3)))
  colMeans(per, na.rm = TRUE)
}

seeds_sib <- 2000L + seq_len(n_seeds) * 23L
samples_sib <- 200L
smc_p_sib <- 16L
smc_r_sib <- 1L
post_burn_sib <- 50L

res_sib <- list()
res_sib$smc <- parallel::mclapply(seeds_sib, function(sd) {
  timed_run(
    sim_sib, sim_sib$is_missing,
    clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
    warmup = "smc", smc_particles = smc_p_sib, smc_rejuv_sweeps = smc_r_sib,
    smc_ess_fraction = 0.5, burnin = post_burn_sib,
    samples_per_chain = samples_sib, num_chains = 1L, pt_num_threads = 1L,
    verbose = FALSE, seed = sd
  )
}, mc.cores = n_workers)

mean_smc_sweeps_sib <- round(mean(vapply(res_sib$smc, function(r) {
  r$fit$chains[[1]]$smc_warmup$total_sweeps
}, numeric(1))))
burn_mcmc_sib <- as.integer(mean_smc_sweeps_sib + post_burn_sib)
total_budget_sib <- burn_mcmc_sib + samples_sib
burn_pt4_sib <- max(50L, as.integer(round(total_budget_sib / 4 - samples_sib)))

res_sib$mcmc <- parallel::mclapply(seeds_sib, function(sd) {
  timed_run(
    sim_sib, sim_sib$is_missing,
    clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
    warmup = "mcmc", burnin = burn_mcmc_sib,
    samples_per_chain = samples_sib, num_chains = 1L, pt_num_threads = 1L,
    verbose = FALSE, seed = sd
  )
}, mc.cores = n_workers)

res_sib$pt4 <- parallel::mclapply(seeds_sib, function(sd) {
  timed_run(
    sim_sib, sim_sib$is_missing,
    clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
    warmup = "mcmc", pt_chains = 4L, pt_num_threads = 1L,
    burnin = burn_pt4_sib, samples_per_chain = samples_sib,
    num_chains = 1L, verbose = FALSE, seed = sd
  )
}, mc.cores = n_workers)

summarize_sib <- function(runs, name, sweeps_fn) {
  mets <- do.call(rbind, lapply(runs, function(r) sib_metrics_from_chain(r$fit$chains[[1]])))
  posts <- vapply(runs, function(r) mean(r$fit$chains[[1]]$posterior_sample), numeric(1))
  post_traces <- lapply(runs, function(r) r$fit$chains[[1]]$posterior_sample)
  rhat_post <- calc_rhat(post_traces)
  trapped <- mean(mets[, "grouped"] < 0.5)
  walls <- vapply(runs, `[[`, numeric(1), "wall")
  cpus <- vapply(runs, `[[`, numeric(1), "cpu")
  sw <- mean(vapply(runs, sweeps_fn, numeric(1)))
  surv <- if (name == "SMC") {
    mean(vapply(runs, function(r) {
      r$fit$chains[[1]]$smc_warmup$unique_ancestors_final / smc_p_sib
    }, numeric(1)))
  } else {
    NA_real_
  }
  cat(sprintf("  %-12s | sweeps=%5.0f | trap(grp<0.5)=%4.1f%% | grp=%.2f mem=%.2f own=%.2f | mean_post=%8.1f (sd=%5.1f) | Rhat_post=%5.2f | surv=%s | wall=%.2fs | cpu=%.2fs\n",
              name, sw, 100 * trapped,
              mean(mets[, "grouped"], na.rm = TRUE),
              mean(mets[, "member"], na.rm = TRUE),
              mean(mets[, "own"], na.rm = TRUE),
              mean(posts), stats::sd(posts), rhat_post,
              if (is.na(surv)) "  -- " else sprintf("%4.1f%%", 100 * surv),
              mean(walls), mean(cpus)))
}

cat(sprintf("Fixture: %d siblings beside %d strain + %d background, L=%d, %d seeds, samples=%d\n",
            sibs, beside, background, L_sib, n_seeds, samples_sib))
summarize_sib(res_sib$smc, "SMC", function(r) r$fit$chains[[1]]$smc_warmup$total_sweeps + post_burn_sib + samples_sib)
summarize_sib(res_sib$mcmc, "MCMC", function(r) burn_mcmc_sib + samples_sib)
summarize_sib(res_sib$pt4, "PT (4 ch)", function(r) 4 * (burn_pt4_sib + samples_sib))
