# Recovery benchmark for ADR-0030: low-density polyclonal infections with
# pre-PCR template dropout, locus drop-outs (zero-read loci), two sequencing
# batches with distinct calibration offsets, and density-dependent contamination.
#
# Compares:
#   1. Baseline count model (biomass_dropout = FALSE)
#   2. Density-anchored biomass + eps_pos_density (missing loci ignored, default)
#   3. Density-anchored biomass + include_zero_read_loci (locus_failure_rate = 0.02)
#   4. Density-anchored biomass + include_zero_read_loci (pure Poisson, fail_rate = 0)
#
# Includes a realistic 2% background non-biomass locus failure rate across all
# samples (including high-density ones) to test outlier robustness.
#
# Run from the package root:
#   Rscript data-raw/biomass_dropout_checks/low_density_recovery.R

devtools::load_all(quiet = TRUE)

set.seed(2026L)
n_samples <- 40L
n_loci <- 20L
n_alleles <- 8L

# Cohort spanning 5 to 5,000 p/uL across two sequencing batches with distinct
# library efficiencies (batch 1: alpha = -2.2, batch 2: alpha = -1.2).
densities <- exp(seq(log(5), log(5000), length.out = n_samples))
batch <- rep(c("batch_A", "batch_B"), length.out = n_samples)
batch_idx <- ifelse(batch == "batch_A", 1L, 2L)
true_alpha <- c(-2.2, -1.2)
true_resid_sd <- 0.35
true_log_bm <- stats::rnorm(n_samples, true_alpha[batch_idx] + log(densities), true_resid_sd)
true_bm <- exp(true_log_bm)

# Density-dependent contamination: negative slope (-0.35) matching pfaser runs.
log_d_c <- log(densities) - mean(log(densities))
true_ep_mu <- c(-4.0, -3.5)
true_ep_slope <- -0.35
true_eps_pos <- stats::plogis(stats::rnorm(
  n_samples, true_ep_mu[batch_idx] + true_ep_slope * log_d_c, 0.25
))
true_eps_neg <- rep(0.03, n_samples)

# True COIs 1..5 and within-host relatedness, plus strain proportions (kappa = 1.5).
true_coi <- sample(1:5, n_samples, replace = TRUE, prob = c(0.2, 0.25, 0.25, 0.2, 0.1))
true_rel <- ifelse(true_coi > 1L, stats::rbeta(n_samples, 1.5, 3.0), 0.0)
true_ecoi <- 1 + (true_coi - 1) * (1 - true_rel)
true_kappa <- rep(1.5, n_samples)
locus_eff <- exp(stats::rnorm(n_loci, 0, 0.25))
locus_eff <- locus_eff / exp(mean(log(locus_eff)))

allele_freqs <- lapply(seq_len(n_loci), function(l) {
  g <- stats::rgamma(n_alleles, 1.2)
  f <- g / sum(g)
  names(f) <- paste0("L", l, "_", seq_len(n_alleles))
  f
})
names(allele_freqs) <- paste0("L", seq_len(n_loci))

true_g <- lapply(seq_len(n_loci), function(l) {
  moire:::simulate_sample_genotype(true_coi, allele_freqs[[l]], true_rel)
})

# Simulate mechanistic pre-PCR template capture (Poisson(B_i * eta_l * pi)) +
# post-PCR sequencing reads + contamination + reporting floor (tau = 0.01).
obs_data <- vector("list", n_loci)
read_counts <- vector("list", n_loci)
depth_mat <- matrix(0, nrow = n_loci, ncol = n_samples)
is_missing <- matrix(FALSE, nrow = n_loci, ncol = n_samples)
zero_read_loci <- matrix(FALSE, nrow = n_loci, ncol = n_samples)

for (l in seq_len(n_loci)) {
  obs_l <- vector("list", n_samples)
  rc_l <- vector("list", n_samples)
  for (i in seq_len(n_samples)) {
    carried <- true_g[[l]][[i]]
    pres <- which(carried > 0L)
    s <- length(pres)
    # Strain proportions over the true present alleles.
    alpha_p <- true_kappa[i] * carried[pres]
    pi_true <- stats::rgamma(s, alpha_p)
    pi_true <- pi_true / sum(pi_true)
    # Pre-PCR template molecules per present allele: Poisson(B_i * eta_l * pi_a),
    # plus a 2% biomass-independent locus assay/primer failure rate.
    lam_l <- true_bm[i] * locus_eff[l]
    mol <- stats::rpois(s, lam_l * pi_true)
    if (stats::runif(1L) < 0.02 || sum(mol) == 0L) {
      zero_read_loci[l, i] <- TRUE
      is_missing[l, i] <- TRUE
      obs_l[[i]] <- integer(n_alleles)
      rc_l[[i]] <- numeric(n_alleles)
      next
    }
    # Residual false-negative dropout on surviving alleles + false positives.
    kept_pres <- pres[(mol > 0L) & (stats::runif(s) > true_eps_neg[i])]
    abs_idx <- which(carried == 0L)
    fp_idx <- abs_idx[stats::runif(length(abs_idx)) < true_eps_pos[i]]
    called <- sort(c(kept_pres, fp_idx))
    y <- numeric(n_alleles)
    if (length(called) > 0L) {
      w <- numeric(length(called))
      for (k in seq_along(called)) {
        a <- called[k]
        if (a %in% kept_pres) {
          pos <- match(a, pres)
          w[k] <- mol[pos]
        } else {
          w[k] <- max(0.02 * sum(mol), 0.15)
        }
      }
      props <- stats::rgamma(length(called), pmax(w, 0.1))
      props <- props / sum(props)
      d_raw <- round(stats::runif(1L, 300, 1500))
      drawn <- as.vector(stats::rmultinom(1L, d_raw, props))
      drawn[drawn / d_raw < 0.01] <- 0
      y[called] <- drawn
    }
    if (sum(y) == 0) {
      is_missing[l, i] <- TRUE
      zero_read_loci[l, i] <- TRUE
    }
    obs_l[[i]] <- as.integer(y > 0)
    rc_l[[i]] <- y
    depth_mat[l, i] <- sum(y)
  }
  obs_data[[l]] <- obs_l
  read_counts[[l]] <- rc_l
}

sample_ids <- paste0("S", seq_len(n_samples))
dat <- list(
  data = obs_data,
  read_counts = read_counts,
  depth = depth_mat,
  detection_floor = list(min_reads = 1, min_fraction = 0.01, min_depth = 0),
  sample_ids = sample_ids,
  loci = paste0("L", seq_len(n_loci)),
  is_missing = is_missing,
  parasite_density = stats::setNames(densities, sample_ids),
  batch = stats::setNames(batch, sample_ids)
)

cat(sprintf("Zero-read loci: %d / %d (low-density <= 50 p/uL: %d / %d)\n",
            sum(zero_read_loci), length(zero_read_loci),
            sum(zero_read_loci[, densities <= 50]),
            length(zero_read_loci[, densities <= 50])))

dat_no_dens <- dat
dat_no_dens$parasite_density <- NULL
dat_no_dens$batch <- NULL

t0 <- proc.time()[["elapsed"]]
fit_base <- moire::run_mcmc(
  dat_no_dens, is_missing = is_missing,
  biomass_dropout = FALSE,
  burnin = 600, samples_per_chain = 600, pt_chains = 1,
  num_chains = 2, num_cores = 2, seed = 1L, verbose = FALSE
)
t1 <- proc.time()[["elapsed"]]
fit_anch_mar <- moire::run_mcmc(
  dat, is_missing = is_missing,
  biomass_dropout = TRUE, include_zero_read_loci = FALSE,
  locus_efficiency = locus_eff,
  eps_pos_density = TRUE,
  burnin = 600, samples_per_chain = 600, pt_chains = 1,
  num_chains = 2, num_cores = 2, seed = 1L, verbose = FALSE
)
t2 <- proc.time()[["elapsed"]]
fit_anch <- moire::run_mcmc(
  dat, is_missing = is_missing,
  biomass_dropout = TRUE, include_zero_read_loci = TRUE,
  zero_read_loci = zero_read_loci, locus_efficiency = locus_eff,
  locus_failure_rate = 0.02,
  eps_pos_density = TRUE,
  burnin = 600, samples_per_chain = 600, pt_chains = 1,
  num_chains = 2, num_cores = 2, seed = 1L, verbose = FALSE
)
t3 <- proc.time()[["elapsed"]]
fit_anch_pure <- moire::run_mcmc(
  dat, is_missing = is_missing,
  biomass_dropout = TRUE, include_zero_read_loci = TRUE,
  zero_read_loci = zero_read_loci, locus_efficiency = locus_eff,
  locus_failure_rate = 0.0,
  eps_pos_density = TRUE,
  burnin = 600, samples_per_chain = 600, pt_chains = 1,
  num_chains = 2, num_cores = 2, seed = 1L, verbose = FALSE
)
t4 <- proc.time()[["elapsed"]]

score_fit <- function(name, fit, runtime) {
  coi_s <- moire::summarize_coi(fit)
  ecoi_s <- moire::summarize_effective_coi(fit)
  low <- densities <= 50
  high <- densities > 50
  data.frame(
    model = name,
    coi_mae_all = round(mean(abs(coi_s$post_coi_mean - true_coi)), 3),
    coi_mae_low = round(mean(abs(coi_s$post_coi_mean[low] - true_coi[low])), 3),
    coi_mae_high = round(mean(abs(coi_s$post_coi_mean[high] - true_coi[high])), 3),
    ecoi_mae_low = round(mean(abs(ecoi_s$post_effective_coi_mean[low] - true_ecoi[low])), 3),
    ecoi_mae_high = round(mean(abs(ecoi_s$post_effective_coi_mean[high] - true_ecoi[high])), 3),
    seconds = round(runtime, 1),
    stringsAsFactors = FALSE
  )
}

cat("\n=== Recovery comparison ===\n")
print(rbind(
  score_fit("baseline_counts", fit_base, t1 - t0),
  score_fit("anchored_mar", fit_anch_mar, t2 - t1),
  score_fit("anchored_zrl_mix02", fit_anch, t3 - t2),
  score_fit("anchored_zrl_pure0", fit_anch_pure, t4 - t3)
))

sf <- moire::summarize_fit(fit_anch)
cat("\n=== Anchored hyperparameters vs truth ===\n")
cat(sprintf("biomass_calibration[1] (batch_A): true = %.2f | post = %.2f [%.2f, %.2f]\n",
            true_alpha[1],
            sf$parameters$mean[sf$parameters$parameter == "biomass_calibration[1]"],
            sf$parameters$lower[sf$parameters$parameter == "biomass_calibration[1]"],
            sf$parameters$upper[sf$parameters$parameter == "biomass_calibration[1]"]))
cat(sprintf("biomass_calibration[2] (batch_B): true = %.2f | post = %.2f [%.2f, %.2f]\n",
            true_alpha[2],
            sf$parameters$mean[sf$parameters$parameter == "biomass_calibration[2]"],
            sf$parameters$lower[sf$parameters$parameter == "biomass_calibration[2]"],
            sf$parameters$upper[sf$parameters$parameter == "biomass_calibration[2]"]))
cat(sprintf("eps_pos_density_slope:            true = %.2f | post = %.2f [%.2f, %.2f]\n",
            true_ep_slope,
            sf$parameters$mean[sf$parameters$parameter == "eps_pos_density_slope"],
            sf$parameters$lower[sf$parameters$parameter == "eps_pos_density_slope"],
            sf$parameters$upper[sf$parameters$parameter == "eps_pos_density_slope"]))
bm_s <- moire::summarize_template_biomass(fit_anch)
cat(sprintf("log(template_biomass) corr with truth: %.3f (MAE = %.3f)\n",
            stats::cor(log(bm_s$post_template_biomass_geomean), true_log_bm),
            mean(abs(log(bm_s$post_template_biomass_geomean) - true_log_bm))))
