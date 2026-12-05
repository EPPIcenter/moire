# Ablation study for ADR-0030: separate the contributions of
#   (1) eps_pos_density alone (hierarchical density-dependent contamination),
#   (2) biomass_dropout Factor 2 alone (in-locus quadrature, MAR missing loci),
#   (3) biomass_dropout Factor 1 + 2 (with locus_failure_rate = 0.02), and
#   (4) full biomass_dropout + eps_pos_density
# against baseline_counts across two regimes and multiple simulation seeds:
#   Regime A: moderate skew (kappa = 1.5) + density-dependent contamination
#   Regime B: strong minor-strain skew (kappa = 0.6) + constant low contamination
#
# Run from the package root:
#   Rscript data-raw/biomass_dropout_checks/ablation.R

devtools::load_all(quiet = TRUE)

simulate_cohort <- function(seed, kappa_val, ep_mu, ep_slope,
                            n_samples = 40L, n_loci = 25L, n_alleles = 8L,
                            fail_rate = 0.02) {
  set.seed(seed)
  densities <- exp(seq(log(5), log(5000), length.out = n_samples))
  batch <- rep(c("batch_A", "batch_B"), length.out = n_samples)
  batch_idx <- ifelse(batch == "batch_A", 1L, 2L)
  true_alpha <- c(-2.2, -1.2)
  true_resid_sd <- 0.35
  true_log_bm <- stats::rnorm(n_samples, true_alpha[batch_idx] + log(densities), true_resid_sd)
  true_bm <- exp(true_log_bm)

  log_d_c <- log(densities) - mean(log(densities))
  true_eps_pos <- stats::plogis(stats::rnorm(
    n_samples, ep_mu[batch_idx] + ep_slope * log_d_c, 0.25
  ))
  true_eps_neg <- rep(0.03, n_samples)

  true_coi <- sample(1:5, n_samples, replace = TRUE, prob = c(0.15, 0.25, 0.25, 0.20, 0.15))
  true_rel <- ifelse(true_coi > 1L, stats::rbeta(n_samples, 1.5, 3.0), 0.0)
  true_ecoi <- 1 + (true_coi - 1) * (1 - true_rel)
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
      alpha_p <- kappa_val * carried[pres]
      pi_true <- stats::rgamma(s, alpha_p)
      pi_true <- pi_true / sum(pi_true)
      lam_l <- true_bm[i] * locus_eff[l]
      mol <- stats::rpois(s, lam_l * pi_true)
      if (stats::runif(1L) < fail_rate || sum(mol) == 0L) {
        zero_read_loci[l, i] <- TRUE
        is_missing[l, i] <- TRUE
        obs_l[[i]] <- integer(n_alleles)
        rc_l[[i]] <- numeric(n_alleles)
        next
      }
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
            w[k] <- mol[match(a, pres)]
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
  list(
    dat = dat,
    is_missing = is_missing,
    zero_read_loci = zero_read_loci,
    locus_eff = locus_eff,
    densities = densities,
    true_coi = true_coi,
    true_ecoi = true_ecoi,
    true_log_bm = true_log_bm
  )
}

run_arm <- function(arm, sim, run_seed) {
  dat <- sim$dat
  t0 <- proc.time()[["elapsed"]]
  fit <- switch(
    arm,
    baseline_counts = {
      d0 <- dat
      d0$parasite_density <- NULL
      d0$batch <- NULL
      moire::run_mcmc(
        d0, is_missing = sim$is_missing,
        biomass_dropout = FALSE, eps_pos_density = FALSE,
        burnin = 500, samples_per_chain = 500, pt_chains = 1,
        num_chains = 2, num_cores = 1, seed = run_seed, verbose = FALSE
      )
    },
    eps_pos_only = moire::run_mcmc(
      dat, is_missing = sim$is_missing,
      biomass_dropout = FALSE, eps_pos_density = TRUE,
      burnin = 500, samples_per_chain = 500, pt_chains = 1,
      num_chains = 2, num_cores = 1, seed = run_seed, verbose = FALSE
    ),
    biomass_mar_only = moire::run_mcmc(
      dat, is_missing = sim$is_missing,
      biomass_dropout = TRUE, include_zero_read_loci = FALSE,
      locus_efficiency = sim$locus_eff, eps_pos_density = FALSE,
      burnin = 500, samples_per_chain = 500, pt_chains = 1,
      num_chains = 2, num_cores = 1, seed = run_seed, verbose = FALSE
    ),
    biomass_zrl_only = moire::run_mcmc(
      dat, is_missing = sim$is_missing,
      biomass_dropout = TRUE, include_zero_read_loci = TRUE,
      zero_read_loci = sim$zero_read_loci, locus_efficiency = sim$locus_eff,
      locus_failure_rate = 0.02, eps_pos_density = FALSE,
      burnin = 500, samples_per_chain = 500, pt_chains = 1,
      num_chains = 2, num_cores = 1, seed = run_seed, verbose = FALSE
    ),
    full_zrl_ep = moire::run_mcmc(
      dat, is_missing = sim$is_missing,
      biomass_dropout = TRUE, include_zero_read_loci = TRUE,
      zero_read_loci = sim$zero_read_loci, locus_efficiency = sim$locus_eff,
      locus_failure_rate = 0.02, eps_pos_density = TRUE,
      burnin = 500, samples_per_chain = 500, pt_chains = 1,
      num_chains = 2, num_cores = 1, seed = run_seed, verbose = FALSE
    )
  )
  elapsed <- proc.time()[["elapsed"]] - t0

  coi_s <- moire::summarize_coi(fit)
  ecoi_s <- moire::summarize_effective_coi(fit)
  low <- sim$densities <= 50
  high <- sim$densities > 50

  coi_draws <- do.call(cbind, lapply(fit$chains, function(ch) {
    do.call(rbind, ch$coi)
  }))
  q05 <- apply(coi_draws, 1, stats::quantile, probs = 0.05)
  q95 <- apply(coi_draws, 1, stats::quantile, probs = 0.95)
  cov90_low <- mean(sim$true_coi[low] >= q05[low] & sim$true_coi[low] <= q95[low])
  cov90_high <- mean(sim$true_coi[high] >= q05[high] & sim$true_coi[high] <= q95[high])

  data.frame(
    arm = arm,
    coi_mae_all = mean(abs(coi_s$post_coi_mean - sim$true_coi)),
    coi_mae_low = mean(abs(coi_s$post_coi_mean[low] - sim$true_coi[low])),
    coi_bias_low = mean(coi_s$post_coi_mean[low] - sim$true_coi[low]),
    coi_cov90_low = cov90_low,
    coi_mae_high = mean(abs(coi_s$post_coi_mean[high] - sim$true_coi[high])),
    coi_cov90_high = cov90_high,
    ecoi_mae_all = mean(abs(ecoi_s$post_effective_coi_mean - sim$true_ecoi)),
    ecoi_mae_low = mean(abs(ecoi_s$post_effective_coi_mean[low] - sim$true_ecoi[low])),
    ecoi_bias_low = mean(ecoi_s$post_effective_coi_mean[low] - sim$true_ecoi[low]),
    ecoi_mae_high = mean(abs(ecoi_s$post_effective_coi_mean[high] - sim$true_ecoi[high])),
    seconds = elapsed,
    stringsAsFactors = FALSE
  )
}

all_arms <- c("baseline_counts", "eps_pos_only", "biomass_mar_only",
              "biomass_zrl_only", "full_zrl_ep")
arms_env <- Sys.getenv("ARMS", "")
arms <- if (nzchar(arms_env)) strsplit(arms_env, ",")[[1]] else all_arms

regimes <- list(
  A_mod_skew_dens_contam = list(kappa = 1.5, ep_mu = c(-4.0, -3.5), ep_slope = -0.35),
  B_high_skew_low_contam = list(kappa = 0.6, ep_mu = c(-4.6, -4.6), ep_slope = 0.0)
)
seeds <- c(101L, 202L, 303L)

for (rname in names(regimes)) {
  cfg <- regimes[[rname]]
  cat(sprintf("\n=== Regime %s (kappa=%.1f, ep_slope=%.2f, %d reps x 40 samples) ===\n",
              rname, cfg$kappa, cfg$ep_slope, length(seeds)))
  jobs <- expand.grid(seed_idx = seq_along(seeds), arm = arms, stringsAsFactors = FALSE)
  sims <- lapply(seeds, function(s) {
    simulate_cohort(s, kappa_val = cfg$kappa, ep_mu = cfg$ep_mu, ep_slope = cfg$ep_slope)
  })
  res_list <- parallel::mclapply(seq_len(nrow(jobs)), function(j) {
    si <- jobs$seed_idx[j]
    run_arm(jobs$arm[j], sims[[si]], run_seed = seeds[si])
  }, mc.cores = 5L)
  df <- do.call(rbind, res_list)
  agg <- do.call(rbind, lapply(arms, function(a) {
    sub <- df[df$arm == a, -1, drop = FALSE]
    out <- as.data.frame(as.list(round(colMeans(sub), 3)))
    cbind(data.frame(arm = a, stringsAsFactors = FALSE), out)
  }))
  print(agg, row.names = FALSE)
}
