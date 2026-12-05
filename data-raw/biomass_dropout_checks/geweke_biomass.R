# Calibration checks for ADR-0030 (pre-PCR template biomass dropout in the
# read-count observation model, informative zero-read loci with background
# locus_failure_rate, parasite-density anchoring with per-batch calibration,
# and density-aware false-positive hierarchy):
#
#   1. Exact Simulation-Based Calibration (SBC) on the count + biomass +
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
# Uses the count-model regime from geweke_within_host_nuts.R (depth = 2000,
# floor = 0.005, detection_reads = 0, kappa ~ exp(N(0.7, 0.35^2))) where the
# marginal Beta-Binomial truncation factor in CountObservationModel matches
# the joint truncated Dirichlet-Multinomial normalizing constant to < 1e-3.
N_SAMPLES <- 16L
N_LOCI <- 8L
N_ALLELES <- 4L
MAX_COI <- 10L
DEPTH <- 2000
DETECTION_READS <- 0
FLOOR_FRAC <- 0.005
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
KAPPA_MU_MEAN <- 0.7
KAPPA_MU_SD <- 0.35
KAPPA_SIGMA_SHAPE <- 6.0
KAPPA_SIGMA_SCALE <- 0.30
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

# Exact reporting floor matching CountObservationModel::reporting_floor().
TAU_FLOOR <- max(FLOOR_FRAC, (DETECTION_READS - 0.5) / DEPTH)
Y_MIN <- max(1L, as.integer(ceiling(FLOOR_FRAC * DEPTH - 1e-9)))

# Draw discrete read counts from Dirichlet-Multinomial(depth, alphas)
# conditioned on each called allele having >= y_min reads.
draw_trunc_dm <- function(depth, alphas, y_min) {
  k <- length(alphas)
  if (k == 1L) return(as.numeric(depth))
  if (k == 2L) {
    lo <- y_min
    hi <- depth - y_min
    if (hi <= lo) return(c(lo, depth - lo))
    ks <- seq.int(lo, hi)
    a0 <- alphas[1L]
    a1 <- alphas[2L]
    lw <- lchoose(depth, ks) + lbeta(ks + a0, depth - ks + a1) - lbeta(a0, a1)
    w <- exp(lw - max(lw))
    d0 <- sample(ks, 1L, prob = w)
    return(as.numeric(c(d0, depth - d0)))
  }
  for (attempt in seq_len(4000L)) {
    g <- stats::rgamma(k, shape = alphas, rate = 1.0)
    if (sum(g) <= 0) next
    p <- g / sum(g)
    d <- as.vector(stats::rmultinom(1L, depth, p))
    if (all(d >= y_min)) return(as.numeric(d))
  }
  # Fallback (vanishingly rare at depth=400, y_min=2).
  rem <- max(0L, depth - k * y_min)
  p <- alphas / sum(alphas)
  as.numeric(rep(y_min, k) + as.vector(stats::rmultinom(1L, rem, p)))
}

# Draw one exact (parameters, data) pair from the count + biomass + zero-read
# + eps_pos_density joint prior and likelihood.
draw_exact_count_biomass <- function(seed) {
  set.seed(seed)
  lam_coi <- stats::rgamma(1L, shape = COI_SHAPE, scale = COI_SCALE)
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

  # Within-host evenness hierarchy.
  kappa_mu <- stats::rnorm(1L, mean = KAPPA_MU_MEAN, sd = KAPPA_MU_SD)
  kappa_sigma <- sqrt(1.0 / stats::rgamma(1L, shape = KAPPA_SIGMA_SHAPE, rate = KAPPA_SIGMA_SCALE))
  log_kappa <- stats::rnorm(N_SAMPLES, mean = kappa_mu, sd = kappa_sigma)
  kappa <- pmin(pmax(exp(log_kappa), 1e-5), 1e5)

  # Per-batch biomass calibration & sample biomass.
  bm_cal <- stats::rnorm(2L, mean = BM_CAL_MEAN, sd = BM_CAL_SD)
  log_bm <- stats::rnorm(N_SAMPLES,
                         mean = bm_cal[BATCH_IDX] + log(DENSITIES),
                         sd = BM_RESID_SD)
  bm <- exp(log_bm)

  # Density-aware eps_pos hierarchy.
  ep_mu <- stats::rnorm(2L, mean = EP_MU0, sd = EP_SD0)
  ep_slope <- stats::rnorm(1L, mean = 0.0, sd = EP_SLOPE_SD)
  ep_sigma <- sqrt(1.0 / stats::rgamma(1L, shape = EP_SIGMA_SHAPE, rate = EP_SIGMA_SCALE))
  logit_ep <- stats::rnorm(N_SAMPLES,
                           mean = ep_mu[BATCH_IDX] + ep_slope * LOG_D_CENTERED,
                           sd = ep_sigma)
  eps_pos <- stats::plogis(logit_ep)
  eps_neg <- stats::rbeta(N_SAMPLES, EPS_NEG_ALPHA, EPS_NEG_BETA)

  # Latent genotypes from MOIRE's exact transmission process.
  true_g <- lapply(seq_len(N_LOCI), function(l) {
    moire:::simulate_sample_genotype(coi, allele_freqs[[l]], rel)
  })

  # Exact two-factor read-count observation likelihood (ADR-0030).
  obs_data <- vector("list", N_LOCI)
  read_counts <- vector("list", N_LOCI)
  depth_mat <- matrix(0, nrow = N_LOCI, ncol = N_SAMPLES)
  is_missing <- matrix(FALSE, nrow = N_LOCI, ncol = N_SAMPLES)
  zero_read_loci <- matrix(FALSE, nrow = N_LOCI, ncol = N_SAMPLES)

  for (l in seq_len(N_LOCI)) {
    loc_obs <- vector("list", N_SAMPLES)
    loc_rc <- vector("list", N_SAMPLES)
    for (i in seq_len(N_SAMPLES)) {
      lam <- bm[i] * LOCUS_EFF[l]
      p_surv <- (1.0 - LOCUS_FAILURE_RATE) * (-expm1(-lam))
      if (stats::runif(1L) > p_surv) {
        zero_read_loci[l, i] <- TRUE
        is_missing[l, i] <- TRUE
        loc_obs[[i]] <- integer(N_ALLELES)
        loc_rc[[i]] <- numeric(N_ALLELES)
      } else {
        g_pres <- true_g[[l]][[i]] > 0L
        s <- sum(g_pres)
        p_mech <- if (s <= 1L) {
          0.0
        } else {
          moire:::biomass_dropout_probe(kappa[i], lam, as.integer(s), TAU_FLOOR)$count_val
        }
        q_neg_base <- eps_neg[i] * MAX_EPS_NEG / N_ALLELES
        q_neg <- if (s <= 1L) q_neg_base else (p_mech + (1.0 - p_mech) * q_neg_base)
        q_neg <- min(max(q_neg, 1e-7), 1.0 - 1e-7)
        p_fp <- eps_pos[i] * MAX_EPS_POS / N_ALLELES
        y <- integer(N_ALLELES)
        for (a in seq_len(N_ALLELES)) {
          if (g_pres[a]) {
            y[a] <- as.integer(stats::runif(1L) < (1.0 - q_neg))
          } else {
            y[a] <- as.integer(stats::runif(1L) < p_fp)
          }
        }
        rc <- numeric(N_ALLELES)
        called <- which(y == 1L)
        if (length(called) > 0L) {
          rho <- max(1e-6, p_fp)
          alphas <- ifelse(g_pres[called], kappa[i], kappa[i] * rho)
          rc[called] <- draw_trunc_dm(DEPTH, alphas, Y_MIN)
        }
        loc_obs[[i]] <- y
        loc_rc[[i]] <- rc
        depth_mat[l, i] <- DEPTH
      }
    }
    obs_data[[l]] <- loc_obs
    read_counts[[l]] <- loc_rc
  }

  sample_ids <- paste0("S", seq_len(N_SAMPLES))
  dat <- list(
    data = obs_data,
    read_counts = read_counts,
    depth = depth_mat,
    detection_floor = list(min_reads = 0, min_fraction = FLOOR_FRAC, min_depth = 0),
    sample_ids = sample_ids,
    loci = paste0("L", seq_len(N_LOCI)),
    is_missing = is_missing,
    parasite_density = stats::setNames(DENSITIES, sample_ids),
    batch = stats::setNames(BATCH, sample_ids)
  )
  truth <- c(
    bm_cal_1 = bm_cal[1L],
    bm_cal_2 = bm_cal[2L],
    mean_log_bm = mean(log_bm),
    mean_log_kappa = mean(log(kappa)),
    ep_mu_1 = ep_mu[1L],
    ep_mu_2 = ep_mu[2L],
    ep_slope = ep_slope,
    ep_sigma = ep_sigma,
    mean_eps_neg = mean(eps_neg),
    mean_coi = mean(coi)
  )
  list(data = dat, zero_read_loci = zero_read_loci, truth = truth)
}

run_sbc <- function(sampler = "nuts", n_reps = 48L, burnin = 500L, samples = 500L,
                    n_cores = 6L) {
  cat(sprintf("\n=== Count+Biomass SBC (%s, %d reps, burnin=%d, samples=%d) ===\n",
              sampler, n_reps, burnin, samples))
  t0 <- proc.time()[["elapsed"]]
  res_list <- parallel::mclapply(seq_len(n_reps), function(rep_i) {
    sim <- draw_exact_count_biomass(seed = 10000L + rep_i)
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
      detection_reads = DETECTION_READS,
      kappa_mu_mean = KAPPA_MU_MEAN,
      kappa_mu_sd = KAPPA_MU_SD,
      kappa_sigma_shape = KAPPA_SIGMA_SHAPE,
      kappa_sigma_scale = KAPPA_SIGMA_SCALE,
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
    bm_mat <- do.call(cbind, lapply(ch$template_biomass, log))
    kp_mat <- do.call(cbind, lapply(ch$within_host_evenness, log))
    en_mat <- do.call(cbind, ch$eps_neg)
    coi_mat <- do.call(cbind, ch$coi)
    draws <- list(
      bm_cal_1 = ch$biomass_calibration[[1L]],
      bm_cal_2 = ch$biomass_calibration[[2L]],
      mean_log_bm = rowMeans(bm_mat),
      mean_log_kappa = rowMeans(kp_mat),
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
  sim$is_missing <- matrix(FALSE, nrow = 10L, ncol = 16L)
  sim$is_missing[1L, 1:4] <- TRUE
  sim$is_missing[2L, 1:2] <- TRUE
  for (l in 1:2) {
    for (i in which(sim$is_missing[l, ])) {
      sim$data[[l]][[i]] <- integer(6L)
      sim$read_counts[[l]][[i]] <- numeric(6L)
      sim$depth[l, i] <- 0
    }
  }
  sim$parasite_density <- stats::setNames(
    exp(seq(log(5), log(5000), length.out = 16L)), sim$sample_ids
  )
  sim$batch <- stats::setNames(rep(c("A", "B"), length.out = 16L), sim$sample_ids)

  t0 <- proc.time()[["elapsed"]]
  fit_nuts <- moire::run_mcmc(
    sim, is_missing = sim$is_missing,
    biomass_dropout = TRUE, include_zero_read_loci = TRUE,
    locus_failure_rate = LOCUS_FAILURE_RATE,
    eps_pos_density = TRUE, within_host_sampler = "nuts",
    burnin = burnin, samples_per_chain = samples, thin = 2L,
    pt_chains = 1L, num_chains = 2L, num_cores = 2L,
    seed = 701L, verbose = FALSE
  )
  t1 <- proc.time()[["elapsed"]]
  fit_rw <- moire::run_mcmc(
    sim, is_missing = sim$is_missing,
    biomass_dropout = TRUE, include_zero_read_loci = TRUE,
    locus_failure_rate = LOCUS_FAILURE_RATE,
    eps_pos_density = TRUE, within_host_sampler = "rw",
    burnin = burnin, samples_per_chain = samples, thin = 2L,
    pt_chains = 1L, num_chains = 2L, num_cores = 2L,
    seed = 702L, verbose = FALSE
  )
  t2 <- proc.time()[["elapsed"]]

  extract <- function(fit) {
    list(
      bm_cal_1 = unlist(lapply(fit$chains, function(c) c$biomass_calibration[[1L]])),
      bm_cal_2 = unlist(lapply(fit$chains, function(c) c$biomass_calibration[[2L]])),
      mean_log_bm = unlist(lapply(fit$chains, function(c) {
        rowMeans(do.call(cbind, lapply(c$template_biomass, log)))
      })),
      mean_log_kappa = unlist(lapply(fit$chains, function(c) {
        rowMeans(do.call(cbind, lapply(c$within_host_evenness, log)))
      })),
      ep_slope = unlist(lapply(fit$chains, `[[`, "eps_pos_density_slope")),
      ep_sigma = unlist(lapply(fit$chains, `[[`, "eps_pos_hier_sigma")),
      mean_coi = unlist(lapply(fit$chains, function(c) {
        rowMeans(do.call(cbind, c$coi))
      }))
    )
  }
  dn <- extract(fit_nuts)
  dr <- extract(fit_rw)
  rows <- lapply(names(dn), function(nm) {
    mn <- mean(dn[[nm]])
    mr <- mean(dr[[nm]])
    sd_pool <- sqrt(0.5 * (stats::var(dn[[nm]]) + stats::var(dr[[nm]])))
    data.frame(
      param = nm,
      nuts_mean = round(mn, 3),
      rw_mean = round(mr, 3),
      z_diff = round((mn - mr) / max(sd_pool, 1e-9), 3),
      stringsAsFactors = FALSE
    )
  })
  tbl <- do.call(rbind, rows)
  print(tbl)
  cat(sprintf("NUTS: %.1fs | RW: %.1fs | max |z_diff| = %.3f\n",
              t1 - t0, t2 - t1, max(abs(tbl$z_diff))))
  tbl
}

n_reps <- as.integer(Sys.getenv("N_REPS", "48"))
run_sbc("nuts", n_reps = n_reps)
run_sbc("rw", n_reps = n_reps)
if (Sys.getenv("RUN_COUNT_EQUIV", "1") == "1") {
  run_count_nuts_vs_rw()
}
