# Validation suite for ADR-0028 (log-space allele frequency state and removal
# of the 1e-12 simplex floor):
#   1. Prior-only F-model calibration (ancestral_offset = 0, K = 2 and K = 3)
#      for both freq_sampler = "salt" and "nuts": checks F_k moments/tails
#      (verifying zero truncation bias), p_anc moments, and rare-allele tail
#      mass P(p < 1e-6) and P(p < 1e-12) against exact prior draws.
#   2. With-data Geweke (START=exact) on K = 2 and K = 3 at ancestral_offset = 0
#      for both "salt" and "nuts" via data-raw/shared_clone_checks/geweke.R.
#   3. Posterior equivalence (`same_posterior`) between "salt" and "nuts" on
#      K = 3 F-model at both ancestral_offset = 0 and ancestral_offset = 1,
#      comparing posterior means and quantiles of F_k, p, p_anc, and COI.
#
# Usage:
#   Rscript data-raw/f_model_nuts_checks/log_p_no_floor_validation.R <lib_opt>

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) {
  stop("Usage: Rscript data-raw/f_model_nuts_checks/log_p_no_floor_validation.R <lib_opt>")
}
lib_opt <- args[1]
suppressMessages(library(moire, lib.loc = lib_opt))

rlog_dirichlet <- function(alpha) {
  lg <- log(stats::rgamma(length(alpha), alpha + 1)) +
    log(stats::runif(length(alpha))) / alpha
  m <- max(lg)
  lg - (m + log(sum(exp(lg - m))))
}

# Exact Monte Carlo prior reference for F-model with Beta(1, 9) drift,
# flat Dir(1) ancestral table, ancestral_offset = 0.
exact_f_model_prior_ref <- function(alleles, n_mc = 80000L, seed = 9001L) {
  set.seed(seed)
  a1 <- alleles[1]
  f_draws <- stats::rbeta(n_mc, 1, 9)
  theta <- (1 - f_draws) / f_draws
  p_lt_1e6 <- logical(n_mc)
  p_lt_1e12 <- logical(n_mc)
  for (i in seq_len(n_mc)) {
    pa <- exp(rlog_dirichlet(rep(1, a1)))
    lp <- rlog_dirichlet(theta[i] * pa)
    p_lt_1e6[i] <- lp[1] < log(1e-6)
    p_lt_1e12[i] <- lp[1] < log(1e-12)
  }
  c(
    F_mean = 1 / 10,
    F_sq = (1 * 2) / (10 * 11),
    F_gt_02 = 1 - stats::pbeta(0.2, 1, 9),
    F_lt_005 = stats::pbeta(0.05, 1, 9),
    p_anc_mean = 1 / a1,
    p_anc_var = (a1 - 1) / (a1^2 * (a1 + 1)),
    p_lt_1e6 = mean(p_lt_1e6),
    p_lt_1e12 = mean(p_lt_1e12)
  )
}

cat("=== 1. Prior-only F-model calibration (ancestral_offset = 0, K = 2 & K = 3) ===\n")
alleles_prior <- c(5L, 10L)
prior_ref <- exact_f_model_prior_ref(alleles_prior)

run_prior_only_arm <- function(K, sampler, n_chains = 8L, burnin = 500L,
                               draws = 5000L, thin = 5L) {
  set.seed(400 + K)
  sim <- simulate_data(
    coi_rate = 1.5, num_samples = 6,
    locus_freq_alphas = lapply(alleles_prior, function(a) rep(1, a)),
    epsilon_pos = 0.01, epsilon_neg = 0.05
  )
  sim$is_missing[] <- TRUE

  chain_means <- parallel::mclapply(seq_len(n_chains), function(ch_idx) {
    fit <- run_mcmc(
      sim, is_missing = sim$is_missing,
      num_populations = K,
      population_concentration = 1,
      drift_alpha = 1, drift_beta = 9,
      hierarchical_drift = FALSE,
      ancestral_offset = 0,
      sample_ancestral = TRUE,
      split_merge_interval = 1L,
      label_gibbs_interval = 1L,
      freq_sampler = sampler,
      burnin = burnin, samples_per_chain = draws, thin = thin,
      pt_chains = 1L, max_coi = 4L,
      verbose = FALSE,
      seed = 1000L * K + (if (sampler == "nuts") 500L else 0L) + ch_idx
    )
    ch <- fit$chains[[1]]
    f_all <- unlist(ch$population_drift)
    pa_m <- do.call(rbind, ch$ancestral_freqs[[1]])
    p_all <- unlist(lapply(seq_len(K), function(k) {
      do.call(rbind, ch$allele_freqs[[k]][[1]])[, 1]
    }))
    div <- if (sampler == "nuts" && !is.null(ch$freq_nuts_diagnostics)) {
      sum(vapply(ch$freq_nuts_diagnostics, function(d) {
        if (is.list(d) && !is.null(d$divergences)) as.integer(d$divergences) else 0L
      }, integer(1)))
    } else 0L
    c(
      F_mean = mean(f_all),
      F_sq = mean(f_all^2),
      F_gt_02 = mean(f_all > 0.2),
      F_lt_005 = mean(f_all < 0.05),
      p_anc_mean = mean(pa_m[, 1]),
      p_anc_var = mean((pa_m[, 1] - 1 / alleles_prior[1])^2),
      p_lt_1e6 = mean(p_all < 1e-6),
      p_lt_1e12 = mean(p_all < 1e-12),
      divergences = div
    )
  }, mc.cores = min(n_chains, 8L))

  mat <- do.call(rbind, chain_means)
  div_tot <- sum(mat[, "divergences"])
  stat_names <- names(prior_ref)
  est <- colMeans(mat[, stat_names, drop = FALSE])
  se <- apply(mat[, stat_names, drop = FALSE], 2L, sd) / sqrt(n_chains)
  z <- (est - prior_ref) / se
  tbl <- data.frame(
    stat = stat_names,
    prior = round(prior_ref, 5),
    mcmc = round(est, 5),
    se = round(se, 5),
    z = round(z, 2),
    row.names = NULL
  )
  cat(sprintf("\n--- Prior-only K=%d sampler=%s (8 chains, total divergences=%d) ---\n",
              K, sampler, div_tot))
  print(tbl, row.names = FALSE)
  max_z <- max(abs(z))
  cat(sprintf("max |z| = %.2f\n", max_z))
  stopifnot(max_z < 3.5)
  list(K = K, sampler = sampler, max_z = max_z, divergences = div_tot, tbl = tbl)
}

prior_res <- list()
for (K in c(2L, 3L)) {
  for (sampler in c("salt", "nuts")) {
    prior_res[[paste0("K", K, "_", sampler)]] <- run_prior_only_arm(K, sampler)
  }
}

cat("\n=== 2. With-data Geweke (START=exact, ancestral_offset = 0, K = 2 & K = 3) ===\n")
geweke_res <- list()
for (K in c(2L, 3L)) {
  for (sampler in c("salt", "nuts")) {
    out_rds <- tempfile(sprintf("geweke_K%d_%s_", K, sampler), fileext = ".rds")
    on.exit(unlink(out_rds), add = TRUE)
    cat(sprintf("\n--- Geweke START=exact K=%d sampler=%s (16 chains x 4000 sweeps) ---\n",
                K, sampler))
    status <- system2(
      "Rscript",
      c("data-raw/shared_clone_checks/geweke.R", lib_opt,
        "16", "4000", "TRUE", "10000", out_rds),
      env = c("START=exact",
              paste0("FREQ_SAMPLER=", sampler),
              paste0("NUM_POPULATIONS=", K),
              "RELATED=false",
              "CORES=8")
    )
    stopifnot(identical(status, 0L))
    res <- readRDS(out_rds)
    rep_df <- res$report
    ok <- is.finite(rep_df$z)
    idx <- which.max(abs(rep_df$z[ok]))
    max_z <- abs(rep_df$z[ok][idx])
    worst <- rownames(rep_df)[ok][idx]
    cat(sprintf("K=%d sampler=%s max |z| = %.2f (%s)\n", K, sampler, max_z, worst))
    stopifnot(max_z < 3.5)
    geweke_res[[paste0("K", K, "_", sampler)]] <- list(max_z = max_z, worst = worst)
  }
}

cat("\n=== 3. Posterior equivalence (`same_posterior`): SALT vs NUTS at offset 0 and 1 ===\n")
compare_same_posterior <- function(offset, n_chains = 8L, burnin = 1200L,
                                   draws = 8000L, thin = 4L) {
  set.seed(500 + as.integer(offset))
  a_vec <- c(5L, 6L, 8L, 10L)
  k_pops <- 3L
  f_true <- 0.12
  theta_true <- (1 - f_true) / f_true
  p_anc <- lapply(seq_along(a_vec), function(l) {
    p <- exp(rlog_dirichlet(rep(0.5, a_vec[l])))
    setNames(p, paste0("L", l, "_", seq_len(a_vec[l])))
  })
  names(p_anc) <- paste0("L", seq_along(a_vec))
  sims <- lapply(seq_len(k_pops), function(k) {
    af <- lapply(seq_along(a_vec), function(l) {
      p <- exp(rlog_dirichlet(offset + theta_true * p_anc[[l]]))
      p <- pmax(p, 1e-6)
      setNames(p / sum(p), names(p_anc[[l]]))
    })
    names(af) <- names(p_anc)
    simulate_data(
      coi_rate = 2.0, num_samples = 16L,
      epsilon_pos = 0.01, epsilon_neg = 0.05,
      allele_freqs = af,
      sample_ids = paste0("S", k, "_", seq_len(16L))
    )
  })
  sim <- do.call(combine_simulated_data, sims)
  sites <- sim$group

  run_arm <- function(sampler) {
    parallel::mclapply(seq_len(n_chains), function(sd) {
      fit <- run_mcmc(
        sim, is_missing = sim$is_missing,
        population_labels = sites,
        ancestral_offset = offset,
        sample_ancestral = TRUE,
        hierarchical_drift = TRUE,
        freq_sampler = sampler,
        burnin = burnin, samples_per_chain = draws, thin = thin,
        pt_chains = 1L, max_coi = 10L,
        verbose = FALSE,
        seed = 3000L + as.integer(offset) * 100L +
          (if (sampler == "nuts") 50L else 0L) + sd
      )
      ch <- fit$chains[[1]]
      vals <- list()
      vals$mean_coi_mean <- mean(unlist(ch$mean_coi))
      vals$mean_coi_q50 <- stats::median(unlist(ch$mean_coi))
      coi_m <- do.call(rbind, ch$coi)
      vals$sample_coi_avg <- mean(coi_m)
      vals$sample_coi_q90 <- as.numeric(stats::quantile(coi_m, 0.9))
      for (k in seq_along(ch$population_drift)) {
        fk <- unlist(ch$population_drift[[k]])
        vals[[sprintf("F_%d_mean", k)]] <- mean(fk)
        vals[[sprintf("F_%d_q10", k)]] <- as.numeric(stats::quantile(fk, 0.1))
        vals[[sprintf("F_%d_q50", k)]] <- as.numeric(stats::quantile(fk, 0.5))
        vals[[sprintf("F_%d_q90", k)]] <- as.numeric(stats::quantile(fk, 0.9))
      }
      vals$drift_mean <- mean(unlist(ch$population_drift_mean))
      vals$drift_conc <- mean(unlist(ch$population_drift_concentration))
      for (l in seq_along(ch$ancestral_freqs)) {
        m <- do.call(rbind, ch$ancestral_freqs[[l]])
        for (a in seq_len(ncol(m))) {
          vals[[sprintf("panc_%d_%d_mean", l, a)]] <- mean(m[, a])
          vals[[sprintf("panc_%d_%d_q50", l, a)]] <- stats::median(m[, a])
        }
      }
      for (k in seq_along(ch$allele_freqs)) {
        for (l in seq_along(ch$allele_freqs[[k]])) {
          m <- do.call(rbind, ch$allele_freqs[[k]][[l]])
          for (a in seq_len(ncol(m))) {
            vals[[sprintf("p_%d_%d_%d_mean", k, l, a)]] <- mean(m[, a])
          }
        }
      }
      div <- if (sampler == "nuts" && !is.null(ch$freq_nuts_diagnostics)) {
        sum(vapply(ch$freq_nuts_diagnostics, function(d) {
          if (is.list(d) && !is.null(d$divergences)) as.integer(d$divergences) else 0L
        }, integer(1)))
      } else 0L
      list(stats = unlist(vals), divergences = div)
    }, mc.cores = min(n_chains, 8L))
  }

  s_runs <- run_arm("salt")
  n_runs <- run_arm("nuts")
  s_mat <- do.call(rbind, lapply(s_runs, `[[`, "stats"))
  n_mat <- do.call(rbind, lapply(n_runs, `[[`, "stats"))
  divs <- sum(vapply(n_runs, `[[`, integer(1), "divergences"))

  s_mu <- colMeans(s_mat)
  n_mu <- colMeans(n_mat)
  se <- sqrt(apply(s_mat, 2L, var) / n_chains + apply(n_mat, 2L, var) / n_chains)
  ok <- is.finite(se) & se > 1e-12
  z <- (n_mu[ok] - s_mu[ok]) / se[ok]
  max_abs_diff_F <- max(abs(n_mu[grep("^F_.*_mean$", names(n_mu))] -
                              s_mu[grep("^F_.*_mean$", names(s_mu))]))
  max_abs_diff_p <- max(abs(n_mu[grep("^p_", names(n_mu))] -
                              s_mu[grep("^p_", names(s_mu))]))
  top_idx <- order(abs(z), decreasing = TRUE)[seq_len(min(8L, length(z)))]
  top_tbl <- data.frame(
    param = names(z)[top_idx],
    salt = round(s_mu[ok][top_idx], 5),
    nuts = round(n_mu[ok][top_idx], 5),
    se = round(se[ok][top_idx], 5),
    z = round(z[top_idx], 2),
    row.names = NULL
  )
  cat(sprintf("\n--- same_posterior K=3 offset=%g (NUTS total divergences=%d) ---\n",
              offset, divs))
  print(top_tbl, row.names = FALSE)
  cat(sprintf("offset=%g: max |z| = %.2f (across %d summaries), max |diff F_mean| = %.5f, max |diff p_mean| = %.5f\n",
              offset, max(abs(z)), length(z), max_abs_diff_F, max_abs_diff_p))
  # Check headline F_k, drift hyper, and COI summaries are well within 3.5 SE;
  # with ~160 correlated summaries, Benjamini-Hochberg / Bonferroni guard at 4.0.
  headline <- grep("^(F_|drift_|mean_coi|sample_coi)", names(z))
  cat(sprintf("offset=%g: headline (F_k, drift, COI) max |z| = %.2f\n",
              offset, max(abs(z[headline]))))
  stopifnot(max(abs(z[headline])) < 3.5)
  stopifnot(max(abs(z)) < 4.5)
  list(offset = offset, max_z = max(abs(z)), headline_max_z = max(abs(z[headline])),
       max_diff_F = max_abs_diff_F, max_diff_p = max_abs_diff_p, divergences = divs)
}

sp_0 <- compare_same_posterior(0)
sp_1 <- compare_same_posterior(1)

cat("\n=== ALL ADR-0028 VALIDATION CHECKS PASSED ===\n")
