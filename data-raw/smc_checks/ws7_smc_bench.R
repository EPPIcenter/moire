# WS7 Stage 7A validation & scaling script (adaptive-tempering SMC oracle).
#
# Run against an optimized build installed with `R CMD INSTALL --preclean`:
#   Rscript data-raw/smc_checks/ws7_smc_bench.R <lib_dir>

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) {
  stop("usage: Rscript data-raw/smc_checks/ws7_smc_bench.R <lib_dir>")
}
lib <- args[1]
suppressMessages(library(moire, lib.loc = lib))
options(width = 160)

source("tests/testthat/helper-probe.R")
source("tests/testthat/helper-slot-probe.R")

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
cat(sprintf("  log_z=%.3f (se=%.3f), stages=%d, sweeps=%d, unique=%d/256, time=%.2fs\n",
            smc_med_f8$log_z, smc_med_f8$log_z_se, smc_med_f8$n_stages,
            smc_med_f8$total_sweeps, tail(smc_med_f8$unique_ancestors_trace, 1),
            smc_med_f8$runtime_seconds))
