# Calibration checks for ADR-0030 (pre-PCR template biomass dropout,
# informative zero-read loci, parasite-density anchoring with per-batch
# calibration, and density-aware false-positive hierarchy):
#
#   1. Exact Simulation-Based Calibration (SBC) on the binary + biomass +
#      include_zero_read_loci + eps_pos_density + 2-batch + non-uniform
#      locus_efficiency model (under both NUTS and RW). Every prior and
#      likelihood factor matches Chain's exact target distribution.
#   2. Long-chain NUTS vs RW posterior equivalence on the count + biomass +
#      include_zero_read_loci + eps_pos_density + 2-batch model, verifying
#      that the 4D dense-mass NUTS kernel and the componentwise RW kernel
#      converge to the exact same posterior marginals.
#
# Run from the package root:
#   Rscript data-raw/biomass_dropout_checks/geweke_biomass.R

devtools::load_all(quiet = TRUE)

# Exact prior hyperparameters used in both simulator and run_mcmc().
N_SAMPLES <- 20L
N_LOCI <- 10L
N_ALLELES <- 5L
MAX_COI <- 10L
COI_SHAPE <- 2.0
COI_SCALE <- 1.0
R_ALPHA <- 1.0
R_BETA <- 2.0
EPS_NEG_ALPHA <- 2.0
EPS_NEG_BETA <- 18.0
EPS_POS_ALPHA <- 1.5
EPS_POS_BETA <- 48.5
MAX_EPS_POS <- 2.0
MAX_EPS_NEG <- 2.0
BM_CAL_MEAN <- -0.5
BM_CAL_SD <- 1.0
BM_RESID_SD <- 0.7
LOCUS_FAILURE_RATE <- 0.02
EP_SLOPE_SD <- 0.5
EP_SIGMA_SHAPE <- 3.0
EP_SIGMA_SCALE <- 0.5

# Derive exact eps_pos_hier_mu0 / sd0 matching R/options.R.
mean_ep <- EPS_POS_ALPHA / (EPS_POS_ALPHA + EPS_POS_BETA)
var_ep <- (EPS_POS_ALPHA * EPS_POS_BETA) /
  ((EPS_POS_ALPHA + EPS_POS_BETA)^2 * (EPS_POS_ALPHA + EPS_POS_BETA + 1))
EP_MU0 <- log(mean_ep / (1 - mean_ep))
EP_SD0 <- max(0.25, sqrt(var_ep) / max(mean_ep * (1 - mean_ep), 1e-6))

DENSITIES <- exp(seq(log(2), log(2000), length.out = N_SAMPLES))
LOG_D_CENTERED <- log(DENSITIES) - mean(log(DENSITIES))
BATCH <- rep(c("B1", "B2"), length.out = N_SAMPLES)
BATCH_IDX <- ifelse(BATCH == "B1", 1L, 2L)
LOCUS_EFF <- seq(0.6, 1.5, length.out = N_LOCI)

# Draw one exact (parameters, data) pair from the binary + biomass + zero-read
# + eps_pos_density joint prior and likelihood.
draw_exact_binary_biomass <- function(seed) {
  set.seed(seed)
  lam_coi <- stats::rgamma(1L, shape = COI_SHAPE, scale = COI_SCALE)
  # Zero-truncated Poisson up to MAX_COI.
  ks <- seq_len(MAX_COI)
  probs <- stats::dpois(ks, lam_coi)
  probs <- probs / sum(probs)
  coi <- sample(ks, N_SAMPLES, replace = TRUE, prob = probs)
  rel <- stats::rbeta(N_SAMPLES, R_ALPHA, R_BETA)

  allele_freqs <- lapply(seq_len(N_LOCI), function(l) {
    g <- stats::rgamma(N_ALLELES, 1.0)
    f <- g / sum(g)
    names(f) <- paste0("L", l, "_", seq_len(N_ALLELES))
    f
  })
  names(allele_freqs) <- paste0("L", seq_len(N_LOCI))

  # Per-batch biomass calibration & sample biomass.
  bm_cal <- stats::rnorm(2L, mean = BM_CAL_MEAN, sd = BM_CAL_SD)
  log_bm <- stats::rnorm(N_SAMPLES,
                         mean = bm_cal[BATCH_IDX] + log(DENSITIES),
                         sd = BM_RESID_SD)
  bm <- exp(log_bm)

  # Density-aware eps_pos hierarchy.
  ep_mu <- stats::rnorm(2L, mean = EP_MU0, sd = EP_SD0)
  ep_slope <- stats::rnorm(1L, mean = 0.0, sd = EP_SLOPE_SD)
  ep_sigma2 <- 1.0 / stats::rgamma(1L, shape = EP_SIGMA_SHAPE, rate = EP_SIGMA_SCALE)
  ep_sigma <- sqrt(ep_sigma2)
  logit_ep <- stats::rnorm(N_SAMPLES,
                           mean = ep_mu[BATCH_IDX] + ep_slope * LOG_D_CENTERED,
                           sd = ep_sigma)
  eps_pos <- stats::plogis(logit_ep)
  eps_neg <- stats::rbeta(N_SAMPLES, EPS_NEG_ALPHA, EPS_NEG_BETA)

  # Latent genotypes from MOIRE's exact transmission process.
  true_g <- lapply(seq_len(N_LOCI), function(l) {
    moire:::simulate_sample_genotype(coi, allele_freqs[[l]], rel)
  })

  # Exact two-factor observation likelihood (ADR-0030):
  # Factor 1: locus survival Z_{il} ~ Bern((1 - pi_miss) * (1 - exp(-B_i * eta_l))).
  # Factor 2: given Z_{il} = 1, present alleles survive w.p.
  #           (1 - eps_neg_i) * (1 - binary_mech_dropout(B_i * eta_l, s)),
  #           absent alleles appear w.p. eps_pos_i.
  obs_data <- vector("list", N_LOCI)
  is_missing <- matrix(FALSE, nrow = N_LOCI, ncol = N_SAMPLES)
  zero_read_loci <- matrix(FALSE, nrow = N_LOCI, ncol = N_SAMPLES)
  for (l in seq_len(N_LOCI)) {
    loc_list <- vector("list", N_SAMPLES)
    for (i in seq_len(N_SAMPLES)) {
      lam <- bm[i] * LOCUS_EFF[l]
      p_surv <- (1.0 - LOCUS_FAILURE_RATE) * (-expm1(-lam))
      if (stats::runif(1L) > p_surv) {
        zero_read_loci[l, i] <- TRUE
        is_missing[l, i] <- TRUE
        loc_list[[i]] <- integer(N_ALLELES)
      } else {
        g_pres <- true_g[[l]][[i]] > 0L
        s <- sum(g_pres)
        p_mech <- moire:::biomass_dropout_probe(1.0, lam, as.integer(s), 0.0)$binary_val
        q_neg_base <- eps_neg[i] * MAX_EPS_NEG / N_ALLELES
        q_neg <- if (s <= 1L) q_neg_base else (p_mech + (1.0 - p_mech) * q_neg_base)
        p_fp <- eps_pos[i] * MAX_EPS_POS / N_ALLELES
        y <- integer(N_ALLELES)
        for (a in seq_len(N_ALLELES)) {
          if (g_pres[a]) {
            y[a] <- as.integer(stats::runif(1L) < (1.0 - q_neg))
          } else {
            y[a] <- as.integer(stats::runif(1L) < p_fp)
          }
        }
        loc_list[[i]] <- y
      }
    }
    obs_data[[l]] <- loc_list
  }

  dat <- list(
    data = obs_data,
    sample_ids = paste0("S", seq_len(N_SAMPLES)),
    loci = paste0("L", seq_len(N_LOCI)),
    is_missing = is_missing,
    parasite_density = stats::setNames(DENSITIES, paste0("S", seq_len(N_SAMPLES))),
    batch = stats::setNames(BATCH, paste0("S", seq_len(N_SAMPLES)))
  )
  truth <- c(
    bm_cal_1 = bm_cal[1L],
    bm_cal_2 = bm_cal[2L],
    mean_log_bm = mean(log_bm),
    ep_mu_1 = ep_mu[1L],
    ep_mu_2 = ep_mu[2L],
    ep_slope = ep_slope,
    ep_sigma = ep_sigma,
    mean_eps_neg = mean(eps_neg),
    mean_coi = mean(coi)
  )
  list(data = dat, zero_read_loci = zero_read_loci, truth = truth)
}

run_sbc <- function(sampler = "nuts", n_reps = 48L, burnin = 600L, samples = 600L,
                    n_cores = 6L) {
  cat(sprintf("\n=== SBC (%s, %d reps, burnin=%d, samples=%d) ===\n",
              sampler, n_reps, burnin, samples))
  t0 <- proc.time()[["elapsed"]]
  res_list <- parallel::mclapply(seq_len(n_reps), function(rep_i) {
    sim <- draw_exact_binary_biomass(seed = 10000L + rep_i)
    fit <- moire::run_mcmc(
      sim$data,
      is_missing = sim$data$is_missing,
      zero_read_loci = sim$zero_read_loci,
      include_zero_read_loci = TRUE,
      locus_failure_rate = LOCUS_FAILURE_RATE,
      biomass_dropout = TRUE,
      locus_efficiency = LOCUS_EFF,
      biomass_calibration_mean = BM_CAL_MEAN,
      biomass_calibration_sd = BM_CAL_SD,
      biomass_residual_sd = BM_RESID_SD,
      eps_pos_density = TRUE,
      eps_pos_density_slope_sd = EP_SLOPE_SD,
      eps_pos_hier_sigma_shape = EP_SIGMA_SHAPE,
      eps_pos_hier_sigma_scale = EP_SIGMA_SCALE,
      eps_pos_alpha = EPS_POS_ALPHA,
      eps_pos_beta = EPS_POS_BETA,
      eps_neg_alpha = EPS_NEG_ALPHA,
      eps_neg_beta = EPS_NEG_BETA,
      max_eps_pos = MAX_EPS_POS,
      max_eps_neg = MAX_EPS_NEG,
      r_alpha = R_ALPHA,
      r_beta = R_BETA,
      mean_coi_shape = COI_SHAPE,
      mean_coi_scale = COI_SCALE,
      max_coi = MAX_COI,
      within_host_sampler = sampler,
      burnin = burnin,
      samples_per_chain = samples,
      thin = 2L,
      pt_chains = 1L,
      seed = 20000L + rep_i,
      verbose = FALSE
    )
    ch <- fit$chains[[1L]]
    n_d <- length(ch$eps_pos_density_slope)
    bm_mat <- do.call(cbind, lapply(ch$template_biomass, log))
    en_mat <- do.call(cbind, ch$eps_neg)
    coi_mat <- do.call(cbind, ch$coi)
    draws <- list(
      bm_cal_1 = ch$biomass_calibration[[1L]],
      bm_cal_2 = ch$biomass_calibration[[2L]],
      mean_log_bm = rowMeans(bm_mat),
      ep_mu_1 = ch$eps_pos_hier_mu[[1L]],
      ep_mu_2 = ch$eps_pos_hier_mu[[2L]],
      ep_slope = ch$eps_pos_density_slope,
      ep_sigma = ch$eps_pos_hier_sigma,
      mean_eps_neg = rowMeans(en_mat),
      mean_coi = rowMeans(coi_mat)
    )
    u <- vapply(names(sim$truth), function(nm) {
      mean(draws[[nm]] < sim$truth[[nm]]) + 0.5 * mean(draws[[nm]] == sim$truth[[nm]])
    }, numeric(1))
    cov90 <- vapply(names(sim$truth), function(nm) {
      q <- stats::quantile(draws[[nm]], c(0.05, 0.95), names = FALSE)
      as.numeric(sim$truth[[nm]] >= q[1L] && sim$truth[[nm]] <= q[2L])
    }, numeric(1))
    list(u = u, cov90 = cov90)
  }, mc.cores = n_cores)

  u_mat <- do.call(rbind, lapply(res_list, `[[`, "u"))
  cov90_mat <- do.call(rbind, lapply(res_list, `[[`, "cov90"))
  tbl <- data.frame(
    param = colnames(u_mat),
    mean_u = round(colMeans(u_mat), 3),
    cov90 = round(colMeans(cov90_mat), 3),
    ks_p = signif(apply(u_mat, 2L, function(x) stats::ks.test(x, "punif")$p.value), 3),
    row.names = NULL
  )
  print(tbl)
  cat(sprintf("Elapsed: %.1fs | min KS p = %.4f\n",
              proc.time()[["elapsed"]] - t0, min(tbl$ks_p)))
  tbl
}

# 2. Count + biomass NUTS vs RW posterior equivalence check.
run_count_nuts_vs_rw <- function(burnin = 1500L, samples = 3000L) {
  cat(sprintf("\n=== Count+Biomass NUTS vs RW equivalence (burnin=%d, samples=%d) ===\n",
              burnin, samples))
  set.seed(42L)
  sim <- moire::simulate_data(
    coi_rate = 2.5, num_samples = 16L,
    locus_freq_alphas = replicate(10L, rep(1, 6), simplify = FALSE),
    epsilon_pos = 0.04, epsilon_neg = 0.08,
    within_host_evenness = 0.8, read_depth = c(200, 1500),
    detection_floor = 0.01
  )
  sim$parasite_density <- exp(seq(log(2), log(3000), length.out = 16L))
  sim$batch <- rep(c("B1", "B2"), length.out = 16L)
  for (s in 1:4) {
    for (l in 1:2) {
      sim$data[[l]][[s]] <- integer(6L)
      sim$read_counts[[l]][[s]] <- numeric(6L)
      sim$depth[l, s] <- 0
      sim$is_missing[l, s] <- TRUE
    }
  }
  eff <- seq(0.7, 1.4, length.out = 10L)

  fit_nuts <- moire::run_mcmc(
    sim, is_missing = sim$is_missing,
    biomass_dropout = TRUE, include_zero_read_loci = TRUE,
    eps_pos_density = TRUE, locus_efficiency = eff,
    within_host_sampler = "nuts",
    burnin = burnin, samples_per_chain = samples,
    pt_chains = 1L, num_chains = 2L, num_cores = 2L,
    seed = 101L, verbose = FALSE
  )
  fit_rw <- moire::run_mcmc(
    sim, is_missing = sim$is_missing,
    biomass_dropout = TRUE, include_zero_read_loci = TRUE,
    eps_pos_density = TRUE, locus_efficiency = eff,
    within_host_sampler = "rw",
    burnin = burnin, samples_per_chain = samples,
    pt_chains = 1L, num_chains = 2L, num_cores = 2L,
    seed = 201L, verbose = FALSE
  )

  pool_scalar <- function(fit, field) {
    unlist(lapply(fit$chains, `[[`, field), use.names = FALSE)
  }
  pool_idx <- function(fit, field, idx) {
    unlist(lapply(fit$chains, function(ch) ch[[field]][[idx]]), use.names = FALSE)
  }
  rows <- list(
    c("biomass_calibration[1]", mean(pool_idx(fit_nuts, "biomass_calibration", 1L)),
      stats::sd(pool_idx(fit_nuts, "biomass_calibration", 1L)),
      mean(pool_idx(fit_rw, "biomass_calibration", 1L))),
    c("biomass_calibration[2]", mean(pool_idx(fit_nuts, "biomass_calibration", 2L)),
      stats::sd(pool_idx(fit_nuts, "biomass_calibration", 2L)),
      mean(pool_idx(fit_rw, "biomass_calibration", 2L))),
    c("eps_pos_density_slope", mean(pool_scalar(fit_nuts, "eps_pos_density_slope")),
      stats::sd(pool_scalar(fit_nuts, "eps_pos_density_slope")),
      mean(pool_scalar(fit_rw, "eps_pos_density_slope"))),
    c("eps_pos_hier_sigma", mean(pool_scalar(fit_nuts, "eps_pos_hier_sigma")),
      stats::sd(pool_scalar(fit_nuts, "eps_pos_hier_sigma")),
      mean(pool_scalar(fit_rw, "eps_pos_hier_sigma"))),
    c("log_bm[1] (low dens)", mean(log(pool_idx(fit_nuts, "template_biomass", 1L))),
      stats::sd(log(pool_idx(fit_nuts, "template_biomass", 1L))),
      mean(log(pool_idx(fit_rw, "template_biomass", 1L)))),
    c("log_bm[16] (high dens)", mean(log(pool_idx(fit_nuts, "template_biomass", 16L))),
      stats::sd(log(pool_idx(fit_nuts, "template_biomass", 16L))),
      mean(log(pool_idx(fit_rw, "template_biomass", 16L)))),
    c("evenness_log_mean", mean(pool_scalar(fit_nuts, "evenness_log_mean")),
      stats::sd(pool_scalar(fit_nuts, "evenness_log_mean")),
      mean(pool_scalar(fit_rw, "evenness_log_mean"))),
    c("mean_coi", mean(pool_scalar(fit_nuts, "mean_coi")),
      stats::sd(pool_scalar(fit_nuts, "mean_coi")),
      mean(pool_scalar(fit_rw, "mean_coi")))
  )
  df <- data.frame(
    param = vapply(rows, `[`, character(1), 1L),
    nuts_mean = round(as.numeric(vapply(rows, `[`, character(1), 2L)), 4),
    rw_mean = round(as.numeric(vapply(rows, `[`, character(1), 4L)), 4),
    nuts_sd = round(as.numeric(vapply(rows, `[`, character(1), 3L)), 4),
    stringsAsFactors = FALSE
  )
  df$z_diff <- round((df$nuts_mean - df$rw_mean) / pmax(df$nuts_sd, 1e-6), 3)
  print(df)
  df
}

tbl_nuts <- run_sbc("nuts")
tbl_rw <- run_sbc("rw")
if (nzchar(Sys.getenv("RUN_COUNT_EQUIV", "1")) &&
    Sys.getenv("RUN_COUNT_EQUIV", "1") != "0") {
  tbl_cnt <- run_count_nuts_vs_rw(burnin = 1000L, samples = 2000L)
}
