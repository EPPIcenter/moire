# Geweke (START=exact) and posterior-equivalence checks for WS4
# (within_host_sampler = "nuts"):
#   1. Co-transmission (Block 2): exact-start successive-conditional Geweke
#      check against analytical prior means (K = 1 and K = 2).
#   2. Read-count observation model (Block 1): exact-start prior-only Geweke
#      check (is_missing = TRUE) against analytical prior means, covering both
#      3D+2D and 4D+2D blocks.
#   3. Posterior equivalence ("rw" vs "nuts") on simulated read-count and
#      co-transmission cohorts with real data.
#
# Run from package root with an optimized installed build:
#   Rscript data-raw/co_transmission_checks/geweke_within_host_nuts.R <lib>

args <- commandArgs(trailingOnly = TRUE)
lib <- if (length(args) >= 1L) args[1] else .libPaths()[1]
suppressMessages(library(moire, lib.loc = lib))
source("tests/testthat/helper-probe.R")

num_chains <- as.integer(Sys.getenv("WS4_CHAINS", "8"))
geweke_sweeps <- as.integer(Sys.getenv("WS4_GEWEKE_SWEEPS", "4000"))
geweke_burn <- as.integer(Sys.getenv("WS4_GEWEKE_BURN", "400"))

rztpois_trunc <- function(n, lambda, max_coi) {
  ks <- seq_len(max_coi)
  lw <- dpois(ks, lambda, log = TRUE)
  w <- exp(lw - max(lw))
  sample(ks, n, replace = TRUE, prob = w)
}

rdirichlet1 <- function(k) {
  x <- rgamma(k, 1, 1)
  x / sum(x)
}

# Exact prior draw for co-transmission binary model (K = 1).
draw_cotx_prior <- function(n_samples, n_loci, n_alleles, max_coi,
                            mean_coi_shape, mean_coi_scale,
                            omega_alpha, omega_beta, psi_alpha, psi_beta,
                            ep_a, ep_b, en_a, en_b) {
  lam <- rgamma(1, shape = mean_coi_shape, scale = mean_coi_scale)
  om <- rbeta(1, omega_alpha, omega_beta)
  ps <- rbeta(1, psi_alpha, psi_beta)
  freqs <- replicate(n_loci, rdirichlet1(n_alleles), simplify = FALSE)
  ep <- rbeta(n_samples, ep_a, ep_b)
  en <- rbeta(n_samples, en_a, en_b)

  # Draw (J, B) from the exact joint prior truncated to J + B <= max_coi.
  j_vec <- integer(n_samples)
  b_vec <- integer(n_samples)
  for (i in seq_len(n_samples)) {
    repeat {
      j <- rztpois_trunc(1L, lam, max_coi)
      b <- rbinom(1L, j, om)
      if (j + b <= max_coi) {
        j_vec[i] <- j
        b_vec[i] <- b
        break
      }
    }
  }
  latent <- lapply(seq_len(n_samples), function(i) {
    lapply(seq_len(n_loci), function(l) {
      d <- j_vec[i] + rbinom(1L, b_vec[i], ps)
      sort(unique(sample.int(n_alleles, d, replace = TRUE, prob = freqs[[l]])) - 1L)
    })
  })
  # Initial observed binary barcodes matching the draw.
  obs <- lapply(seq_len(n_loci), function(l) {
    lapply(seq_len(n_samples), function(i) {
      present <- rep(FALSE, n_alleles)
      present[latent[[i]][[l]] + 1L] <- TRUE
      fn <- en[i] * 2 / n_alleles
      fp <- ep[i] * 2 / n_alleles
      as.integer(ifelse(present, runif(n_alleles) >= fn, runif(n_alleles) < fp))
    })
  })
  list(
    data = list(
      data = obs,
      sample_ids = paste0("s", seq_len(n_samples)),
      loci = paste0("l", seq_len(n_loci)),
      is_missing = matrix(FALSE, nrow = n_loci, ncol = n_samples)
    ),
    start = list(
      coi = j_vec, b = b_vec, eps_pos = ep, eps_neg = en,
      latent = latent, freqs = freqs, coi_rate = lam,
      omega = om, psi = ps
    )
  )
}

# Exact prior draw for count-observation model with all loci missing.
draw_count_prior <- function(n_samples, n_loci, n_alleles, max_coi,
                             mean_coi_shape, mean_coi_scale,
                             r_alpha, r_beta, ep_a, ep_b, en_a, en_b,
                             kmu_mean, kmu_sd, ksig_shape, ksig_scale) {
  lam <- rgamma(1, shape = mean_coi_shape, scale = mean_coi_scale)
  kmu <- rnorm(1, kmu_mean, kmu_sd)
  repeat {
    prec <- rgamma(1, shape = ksig_shape, rate = ksig_scale)
    ksig <- sqrt(1 / prec)
    if (ksig > 1e-3 && ksig < 10.0) break
  }
  kap <- exp(rnorm(n_samples, kmu, ksig))
  kap <- pmin(pmax(kap, 1e-5), 1e5)
  ep <- rbeta(n_samples, ep_a, ep_b)
  en <- rbeta(n_samples, en_a, en_b)
  m_vec <- rztpois_trunc(n_samples, lam, max_coi)
  r_vec <- rbeta(n_samples, r_alpha, r_beta)
  freqs <- replicate(n_loci, rdirichlet1(n_alleles), simplify = FALSE)
  latent <- lapply(seq_len(n_samples), function(i) {
    lapply(seq_len(n_loci), function(l) 0L)
  })
  # Valid read-count shell with temp = 0 (prior_only = TRUE) so the entire
  # CountObservationModel gradient path executes while likelihood weight is 0.
  calls <- replicate(n_loci, replicate(n_samples, c(1L, 1L, rep(0L, n_alleles - 2L)), simplify = FALSE), simplify = FALSE)
  reads <- replicate(n_loci, replicate(n_samples, c(350, 150, rep(0, n_alleles - 2L)), simplify = FALSE), simplify = FALSE)
  list(
    data = list(
      data = calls,
      read_counts = reads,
      detection_floor = list(min_fraction = 0.01, min_reads = 10),
      sample_ids = paste0("s", seq_len(n_samples)),
      loci = paste0("l", seq_len(n_loci)),
      is_missing = matrix(FALSE, nrow = n_loci, ncol = n_samples)
    ),
    start = list(
      coi = m_vec, r = r_vec, eps_pos = ep, eps_neg = en,
      latent = latent, freqs = freqs, coi_rate = lam,
      kappa_mu = kmu, kappa_sigma = ksig, kappa = kap
    )
  )
}

summarize_geweke <- function(chains, targets) {
  do.call(rbind, lapply(names(targets), function(nm) {
    cmeans <- vapply(chains, function(ch) mean(ch[[nm]]), numeric(1))
    est <- mean(cmeans)
    se <- sd(cmeans) / sqrt(length(cmeans))
    z <- (est - targets[[nm]]) / se
    data.frame(
      quantity = nm, chain_mean = est, exact_prior = targets[[nm]],
      se = se, z = z, stringsAsFactors = FALSE
    )
  }))
}

cat("=== 1. Co-transmission Geweke (START=exact, within_host_sampler = 'nuts') ===\n")
cotx_chains <- parallel::mclapply(seq_len(num_chains), function(cid) {
  set.seed(1000L + cid)
  init <- draw_cotx_prior(
    n_samples = 12L, n_loci = 4L, n_alleles = 4L, max_coi = 16L,
    mean_coi_shape = 2, mean_coi_scale = 0.5,
    omega_alpha = 2, omega_beta = 3, psi_alpha = 2, psi_beta = 4,
    ep_a = 2, ep_b = 18, en_a = 2, en_b = 18
  )
  pargs <- probe_args(
    init$data, co_transmission = TRUE, within_host_sampler = "nuts",
    max_coi = 16L, mean_coi_shape = 2, mean_coi_scale = 0.5,
    omega_alpha = 2, omega_beta = 3, psi_alpha = 2, psi_beta = 4,
    eps_pos_alpha = 2, eps_pos_beta = 18, eps_neg_alpha = 2, eps_neg_beta = 18,
    burnin = 200L, seed = 2000L + cid
  )
  res <- moire:::within_host_geweke_probe(
    pargs, burn = geweke_burn, sweeps = geweke_sweeps, thin = 2L,
    start = init$start, redraw_obs = TRUE
  )
  list(
    omega = res$omega[, 1],
    psi = res$psi,
    omega_psi = res$omega[, 1] * res$psi,
    mean_coi = res$mean_coi,
    eps_pos = res$mean_eps_pos,
    eps_neg = res$mean_eps_neg,
    divs = res$nuts_divergences,
    attempts = res$nuts_attempts
  )
}, mc.cores = num_chains)

cotx_targets <- c(
  omega = 2 / 5,
  psi = 2 / 6,
  omega_psi = (2 / 5) * (2 / 6),
  mean_coi = 1.0,
  eps_pos = 0.1,
  eps_neg = 0.1
)
cotx_tbl <- summarize_geweke(cotx_chains, cotx_targets)
print(cotx_tbl, digits = 4, row.names = FALSE)
cat(sprintf("Co-transmission Geweke NUTS divergences: %d / %d (%.4f%%)\n\n",
            sum(vapply(cotx_chains, `[[`, numeric(1), "divs")),
            sum(vapply(cotx_chains, `[[`, numeric(1), "attempts")),
            100 * sum(vapply(cotx_chains, `[[`, numeric(1), "divs")) /
              max(1, sum(vapply(cotx_chains, `[[`, numeric(1), "attempts")))))

cat("=== 2. Count-observation Prior-Only Geweke (START=exact, within_host_sampler = 'nuts') ===\n")
exact_sig_mean <- sqrt(0.5) * gamma(4 - 0.5) / gamma(4)
for (mode_4d in c(FALSE, TRUE)) {
  cnt_chains <- parallel::mclapply(seq_len(num_chains), function(cid) {
    set.seed(3000L + cid + 100L * as.integer(mode_4d))
    init <- draw_count_prior(
      n_samples = 10L, n_loci = 4L, n_alleles = 4L, max_coi = 12L,
      mean_coi_shape = 2, mean_coi_scale = 0.5,
      r_alpha = 1, r_beta = 3, ep_a = 2, ep_b = 18, en_a = 2, en_b = 18,
      kmu_mean = -0.5, kmu_sd = 0.5, ksig_shape = 4, ksig_scale = 0.5
    )
    pargs <- probe_args(
      init$data, count_observation = TRUE, within_host_sampler = "nuts",
      max_coi = 12L, mean_coi_shape = 2, mean_coi_scale = 0.5,
      r_alpha = 1, r_beta = 3,
      eps_pos_alpha = 2, eps_pos_beta = 18, eps_neg_alpha = 2, eps_neg_beta = 18,
      kappa_mu_mean = -0.5, kappa_mu_sd = 0.5,
      kappa_sigma_shape = 4, kappa_sigma_scale = 0.5,
      burnin = 200L, seed = 4000L + cid + 100L * as.integer(mode_4d)
    )
    pargs$within_host_nuts_include_ecoi <- mode_4d
    res <- moire:::within_host_geweke_probe(
      pargs, burn = geweke_burn, sweeps = geweke_sweeps, thin = 2L,
      start = init$start, redraw_obs = FALSE, prior_only = TRUE
    )
    list(
      kappa_mu = res$kappa_mu,
      kappa_sigma = res$kappa_sigma,
      mean_log_kappa = res$mean_log_kappa,
      eps_pos = res$mean_eps_pos,
      eps_neg = res$mean_eps_neg,
      mean_coi = res$mean_coi,
      divs = res$nuts_divergences,
      attempts = res$nuts_attempts
    )
  }, mc.cores = num_chains)

  # At temp = 0 with observed loci, the hard support constraint m >= |g| still
  # couples m and mean_coi to the uniform latent genotypes, whereas kappa_mu,
  # kappa_sigma, log(kappa), eps_pos, and eps_neg follow their exact priors.
  cnt_targets <- c(
    kappa_mu = -0.5,
    kappa_sigma = exact_sig_mean,
    mean_log_kappa = -0.5,
    eps_pos = 0.1,
    eps_neg = 0.1
  )
  cat(sprintf("--- Count Geweke (include_ecoi_4d = %s) ---\n", mode_4d))
  print(summarize_geweke(cnt_chains, cnt_targets), digits = 4, row.names = FALSE)
  cat(sprintf("Count Geweke NUTS divergences: %d / %d (%.4f%%)\n\n",
              sum(vapply(cnt_chains, `[[`, numeric(1), "divs")),
              sum(vapply(cnt_chains, `[[`, numeric(1), "attempts")),
              100 * sum(vapply(cnt_chains, `[[`, numeric(1), "divs")) /
                max(1, sum(vapply(cnt_chains, `[[`, numeric(1), "attempts")))))
}

cat("=== 3. Posterior Equivalence ('rw' vs 'nuts') on Simulated Data ===\n")
compare_posteriors <- function(rw_list, nuts_list) {
  nms <- names(rw_list[[1]])
  do.call(rbind, lapply(nms, function(nm) {
    m_rw <- vapply(rw_list, function(x) mean(x[[nm]]), numeric(1))
    m_nu <- vapply(nuts_list, function(x) mean(x[[nm]]), numeric(1))
    se <- sqrt(var(m_rw) / length(m_rw) + var(m_nu) / length(m_nu))
    z <- if (se > 0) (mean(m_nu) - mean(m_rw)) / se else 0
    data.frame(
      param = nm, rw_mean = mean(m_rw), nuts_mean = mean(m_nu),
      diff = mean(m_nu) - mean(m_rw), se = se, z = z,
      stringsAsFactors = FALSE
    )
  }))
}

# 3a. Read-count posterior equivalence
set.seed(101)
sim_cnt <- moire::simulate_data(
  coi_rate = 2.5, num_samples = 30L,
  locus_freq_alphas = replicate(20L, rep(1, 8L), simplify = FALSE),
  epsilon_pos = 0.015, epsilon_neg = 0.08,
  within_host_evenness = 0.8, read_depth = c(300, 2000),
  detection_floor = 0.01
)
eq_chains <- 4L
run_cnt_eq <- function(sampler) {
  parallel::mclapply(seq_len(eq_chains), function(cid) {
    fit <- moire::run_mcmc(
      sim_cnt, is_missing = sim_cnt$is_missing,
      within_host_sampler = sampler,
      burnin = 500, samples_per_chain = 1000, pt_chains = 1,
      seed = 500L + cid, verbose = FALSE
    )
    ch <- fit$chains[[1]]
    ecoi <- vapply(seq_along(ch$coi), function(i) {
      mean(1 + (ch$coi[[i]] - 1) * (1 - ch$relatedness[[i]]))
    }, numeric(1))
    list(
      kappa_mu = ch$evenness_log_mean,
      kappa_sigma = ch$evenness_log_sd,
      mean_log_kappa = rowMeans(do.call(cbind, lapply(ch$within_host_evenness, log))),
      mean_eps_pos = rowMeans(do.call(cbind, ch$eps_pos)),
      mean_eps_neg = rowMeans(do.call(cbind, ch$eps_neg)),
      mean_ecoi = mean(ecoi),
      mean_coi = ch$mean_coi,
      llik = ch$llik_sample
    )
  }, mc.cores = eq_chains)
}
cat("--- Read-count posterior equivalence (4 chains x 1000 draws each) ---\n")
print(compare_posteriors(run_cnt_eq("rw"), run_cnt_eq("nuts")),
      digits = 4, row.names = FALSE)

# 3b. Co-transmission posterior equivalence
set.seed(202)
sim_ct <- moire::simulate_data(
  coi_rate = 3.0, num_samples = 40L,
  locus_freq_alphas = replicate(20L, rep(1, 8L), simplify = FALSE),
  epsilon_pos = 0.01, epsilon_neg = 0.1,
  co_transmission_fraction = 0.45, co_transmission_duplication = 1 / 3
)
run_ct_eq <- function(sampler) {
  parallel::mclapply(seq_len(eq_chains), function(cid) {
    fit <- moire::run_mcmc(
      sim_ct, is_missing = sim_ct$is_missing,
      co_transmission = TRUE, within_host_sampler = sampler,
      burnin = 500, samples_per_chain = 1000, pt_chains = 1,
      seed = 600L + cid, verbose = FALSE
    )
    ch <- fit$chains[[1]]
    om <- ch$co_transmission_fraction[[1]]
    ps <- ch$co_transmission_duplication
    list(
      omega = om,
      psi = ps,
      omega_psi = om * ps,
      mean_coi = ch$mean_coi,
      llik = ch$llik_sample
    )
  }, mc.cores = eq_chains)
}
cat("\n--- Co-transmission posterior equivalence (4 chains x 1000 draws each) ---\n")
print(compare_posteriors(run_ct_eq("rw"), run_ct_eq("nuts")),
      digits = 4, row.names = FALSE)
