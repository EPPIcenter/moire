# Validation for exact EGF latent-genotype marginalization (marginalize_latents):
#   1. Geweke (2004) successive-conditional check started from exact prior
#      draws (START=exact, no burn-in) for marginalize_latents = TRUE with
#      clone_sharing = TRUE (both independent strains and related strains),
#      plus plain related strains without clone sharing.
#   2. Exact posterior equivalence (same_posterior) comparing
#      marginalize_latents = TRUE vs FALSE across paired seeds on simulated
#      polyclonal data (plain related strains + clone_sharing = TRUE).
#
# Run from the package root against an R CMD INSTALL --preclean library:
#   Rscript data-raw/profiling/egf_marginal_validation.R <lib>

args <- commandArgs(trailingOnly = TRUE)
geweke_only <- "--geweke-only" %in% args
m1_only <- "--m1-geweke-only" %in% args
pos <- setdiff(args, c("--geweke-only", "--m1-geweke-only"))
lib <- if (length(pos) >= 1L) pos[1L] else .libPaths()[1L]
suppressMessages(library(moire, lib.loc = lib))

cat("=== 1. Geweke check from exact prior draws (START=exact) ===\n")

# Exact prior simulator matching Chain's priors and Z-normalized founder
# transmission law (model review B2).
sim_prior_draw <- function(n_samples, n_loci, n_alleles, max_coi,
                           mean_coi_shape, mean_coi_scale,
                           allow_relatedness, r_alpha, r_beta,
                           eps_pos_alpha, eps_pos_beta, max_eps_pos,
                           eps_neg_alpha, eps_neg_beta, max_eps_neg,
                           clone_sharing = TRUE, max_shared_clones = 3L,
                           clone_fill_alpha = 2, clone_fill_beta = 3,
                           clone_conc_shape = 2, clone_conc_rate = 1,
                           eta_alpha = 2, eta_beta = 18) {
  # Joint rejection draw of (lam, rho, gamma, coi, slots, clones) under the
  # distinct-clones-per-sample restriction of Chain's unnormalized target
  # (ADR-0014): every parameter that enters the restricted product sits inside
  # the rejection loop.
  k_vals <- seq_len(max_coi)
  r <- if (allow_relatedness) rbeta(n_samples, r_alpha, r_beta) else rep(0.0, n_samples)
  eps_pos <- rbeta(n_samples, eps_pos_alpha, eps_pos_beta)
  eps_neg <- rbeta(n_samples, eps_neg_alpha, eps_neg_beta)

  freqs <- lapply(seq_len(n_loci), function(l) {
    g <- rgamma(n_alleles, 1, 1)
    g / sum(g)
  })

  carried <- replicate(n_samples, integer(0), simplify = FALSE)
  founders <- matrix(0L, nrow = n_loci, ncol = 0L)
  family <- integer(0)
  rho <- 0.5; gamma_c <- 1.0; eta <- 0.1
  if (clone_sharing) {
    eta <- rbeta(1, eta_alpha, eta_beta)
    repeat {
      repeat {
        lam <- rgamma(1, shape = mean_coi_shape, scale = mean_coi_scale)
        if (lam > 1e-5 && lam < max_coi) break
      }
      ztp_w <- dpois(k_vals, lam)
      ztp_w <- ztp_w / sum(ztp_w)
      rho <- rbeta(1, clone_fill_alpha, clone_fill_beta)
      gamma_c <- rgamma(1, shape = clone_conc_shape, rate = clone_conc_rate)
      coi <- sample(k_vals, n_samples, replace = TRUE, prob = ztp_w)
      slots <- lapply(seq_len(n_samples), function(i) {
        n_sl <- min(coi[i], max_shared_clones)
        rbinom(n_sl, 1, rho)
      })
      n_filled <- sum(unlist(slots))
      if (n_filled == 0L) {
        carried <- replicate(n_samples, integer(0), simplify = FALSE)
        n_clones <- 0L
        break
      }
      counts <- integer(0)
      seats <- integer(n_filled)
      for (s in seq_len(n_filled)) {
        probs <- c(counts, gamma_c)
        pick <- sample.int(length(probs), 1L, prob = probs)
        if (pick > length(counts)) {
          counts <- c(counts, 1L)
        } else {
          counts[pick] <- counts[pick] + 1L
        }
        seats[s] <- pick - 1L
      }
      ok <- TRUE
      pos <- 1L
      tmp_carried <- vector("list", n_samples)
      for (i in seq_len(n_samples)) {
        k_fill <- sum(slots[[i]])
        if (k_fill == 0L) {
          tmp_carried[[i]] <- integer(0)
        } else {
          cids <- seats[pos:(pos + k_fill - 1L)]
          pos <- pos + k_fill
          if (anyDuplicated(cids)) {
            ok <- FALSE
            break
          }
          tmp_carried[[i]] <- cids
        }
      }
      if (ok) {
        carried <- tmp_carried
        n_clones <- length(counts)
        break
      }
    }
    if (n_clones > 0L) {
      founders <- matrix(0L, nrow = n_loci, ncol = n_clones)
      for (l in seq_len(n_loci)) {
        founders[l, ] <- sample.int(n_alleles, n_clones, replace = TRUE,
                                    prob = freqs[[l]]) - 1L
      }
      family <- rep(-1L, n_clones)
    }
  } else {
    repeat {
      lam <- rgamma(1, shape = mean_coi_shape, scale = mean_coi_scale)
      if (lam > 1e-5 && lam < max_coi) break
    }
    ztp_w <- dpois(k_vals, lam)
    ztp_w <- ztp_w / sum(ztp_w)
    coi <- sample(k_vals, n_samples, replace = TRUE, prob = ztp_w)
  }

  latent_list <- vector("list", n_samples)
  obs_by_locus <- lapply(seq_len(n_loci), function(l) vector("list", n_samples))
  for (i in seq_len(n_samples)) {
    latent_list[[i]] <- vector("list", n_loci)
    for (l in seq_len(n_loci)) {
      f_vec <- if (length(carried[[i]]) > 0L) founders[l, carried[[i]] + 1L] else integer(0)
      nf <- length(f_vec)
      repeat {
        d <- if (allow_relatedness) {
          1L + rbinom(1L, coi[i] - 1L, 1.0 - r[i])
        } else {
          coi[i]
        }
        pres <- if (nf > 0L) runif(nf) >= eta else logical(0)
        if (sum(pres) <= d) break
      }
      g <- unique(c(
        f_vec[pres],
        if (d > sum(pres)) sample.int(n_alleles, d - sum(pres), replace = TRUE, prob = freqs[[l]]) - 1L else integer(0)
      ))
      g <- sort(g)
      latent_list[[i]][[l]] <- as.integer(g)
      present_flag <- rep(FALSE, n_alleles)
      present_flag[g + 1L] <- TRUE
      q_pos <- eps_pos[i] * max_eps_pos / n_alleles
      q_neg <- eps_neg[i] * max_eps_neg / n_alleles
      u <- runif(n_alleles)
      y <- as.integer(ifelse(present_flag, u >= q_neg, u < q_pos))
      obs_by_locus[[l]][[i]] <- y
    }
  }

  data_obj <- list(
    data = obs_by_locus,
    sample_ids = paste0("s", seq_len(n_samples)),
    loci = paste0("l", seq_len(n_loci)),
    is_missing = matrix(FALSE, nrow = n_loci, ncol = n_samples)
  )
  start_state <- list(
    coi = as.integer(coi),
    r = as.numeric(r),
    coi_rate = as.numeric(lam),
    eps_neg = as.numeric(eps_neg),
    eps_pos = as.numeric(eps_pos),
    latent = latent_list,
    carried = carried,
    founders = founders,
    family = as.integer(family),
    freqs = freqs,
    rho = as.numeric(rho),
    gamma = as.numeric(gamma_c),
    eta = as.numeric(eta),
    group_drift = 0.5,
    xi = 0.5
  )
  list(data = data_obj, start = start_state)
}

run_geweke_exact <- function(label, allow_relatedness = TRUE,
                             clone_sharing = TRUE, n_chains = 16L,
                             sweeps = 4000L, thin = 4L) {
  n_samples <- 12L; n_loci <- 5L; n_alleles <- 5L; max_coi <- 6L
  mean_coi_shape <- 2.0; mean_coi_scale <- 1.0
  r_alpha <- 2.0; r_beta <- 3.0
  eps_pos_alpha <- 2.0; eps_pos_beta <- 18.0; max_eps_pos <- 2.0
  eps_neg_alpha <- 2.0; eps_neg_beta <- 18.0; max_eps_neg <- 2.0
  clone_fill_alpha <- 2.0; clone_fill_beta <- 3.0
  clone_conc_shape <- 2.0; clone_conc_rate <- 1.0
  eta_alpha <- 2.0; eta_beta <- 18.0

  set.seed(1000 + as.integer(allow_relatedness) * 10L + as.integer(clone_sharing))
  n_prior <- 20000L
  prior_list <- vector("list", n_prior)
  for (k in seq_len(n_prior)) {
    dr <- sim_prior_draw(
      n_samples, n_loci, n_alleles, max_coi,
      mean_coi_shape, mean_coi_scale,
      allow_relatedness, r_alpha, r_beta,
      eps_pos_alpha, eps_pos_beta, max_eps_pos,
      eps_neg_alpha, eps_neg_beta, max_eps_neg,
      clone_sharing = clone_sharing, max_shared_clones = 3L,
      clone_fill_alpha = clone_fill_alpha, clone_fill_beta = clone_fill_beta,
      clone_conc_shape = clone_conc_shape, clone_conc_rate = clone_conc_rate,
      eta_alpha = eta_alpha, eta_beta = eta_beta
    )$start
    held <- unlist(dr$carried)
    n_filled <- length(held)
    n_cl <- if (n_filled > 0L) length(unique(held)) else 0L
    n_sh <- if (n_filled > 0L) sum(tabulate(held + 1L) >= 2L) else 0L
    prior_list[[k]] <- c(
      coi_rate = dr$coi_rate,
      mean_coi = mean(dr$coi),
      mean_relatedness = mean(dr$r),
      clone_fill_rate = dr$rho,
      clone_concentration = dr$gamma,
      founder_mismatch_rate = dr$eta,
      filled_slots = n_filled,
      clones = n_cl,
      shared_clones = n_sh
    )
  }
  prior_mat <- do.call(rbind, prior_list)

  chain_means <- parallel::mclapply(seq_len(n_chains), function(cid) {
    set.seed(2000L + cid + as.integer(allow_relatedness) * 100L)
    dr <- sim_prior_draw(
      n_samples, n_loci, n_alleles, max_coi,
      mean_coi_shape, mean_coi_scale,
      allow_relatedness, r_alpha, r_beta,
      eps_pos_alpha, eps_pos_beta, max_eps_pos,
      eps_neg_alpha, eps_neg_beta, max_eps_neg,
      clone_sharing = clone_sharing, max_shared_clones = 3L,
      clone_fill_alpha = clone_fill_alpha, clone_fill_beta = clone_fill_beta,
      clone_conc_shape = clone_conc_shape, clone_conc_rate = clone_conc_rate,
      eta_alpha = eta_alpha, eta_beta = eta_beta
    )
    resolved <- moire:::resolve_mcmc_args(
      dr$data,
      allow_relatedness = allow_relatedness,
      marginalize_latents = TRUE,
      max_coi = max_coi,
      mean_coi_shape = mean_coi_shape, mean_coi_scale = mean_coi_scale,
      r_alpha = r_alpha, r_beta = r_beta,
      eps_pos_alpha = eps_pos_alpha, eps_pos_beta = eps_pos_beta,
      max_eps_pos = max_eps_pos,
      eps_neg_alpha = eps_neg_alpha, eps_neg_beta = eps_neg_beta,
      max_eps_neg = max_eps_neg,
      clone_sharing = clone_sharing,
      max_shared_clones = 3L,
      clone_fill_alpha = clone_fill_alpha, clone_fill_beta = clone_fill_beta,
      clone_concentration_shape = clone_conc_shape,
      clone_concentration_rate = clone_conc_rate,
      founder_mismatch_alpha = eta_alpha, founder_mismatch_beta = eta_beta,
      burnin = if (clone_sharing) 0 else 500,
      samples_per_chain = 1, pt_chains = 1,
      seed = 3000L + cid, verbose = FALSE
    )
    cargs <- moire:::chain_args(resolved, 1L)
    res <- moire:::geweke_probe(
      cargs,
      burn = if (clone_sharing) 0L else 500L,
      sweeps = sweeps, thin = thin,
      start = if (clone_sharing) dr$start else NULL
    )
    colMeans(res$summaries)
  }, mc.cores = min(8L, n_chains))

  cm <- do.call(rbind, chain_means)
  cat(sprintf("\n[%s] (%d chains x %d sweeps%s)\n", label, n_chains, sweeps,
              if (clone_sharing) ", START=exact" else ", burn=500"))
  cols <- c("coi_rate", "mean_coi")
  if (allow_relatedness) cols <- c(cols, "mean_relatedness")
  if (clone_sharing) {
    cols <- c(cols, "clone_fill_rate", "clone_concentration",
              "founder_mismatch_rate", "filled_slots", "clones", "shared_clones")
  }
  max_z <- 0.0
  for (col in cols) {
    g_mean <- mean(cm[, col])
    g_se <- sd(cm[, col]) / sqrt(nrow(cm))
    p_mean <- mean(prior_mat[, col])
    p_se <- sd(prior_mat[, col]) / sqrt(nrow(prior_mat))
    z <- (g_mean - p_mean) / sqrt(g_se^2 + p_se^2)
    max_z <- max(max_z, abs(z))
    cat(sprintf("  %-22s prior=%.4f (se=%.4f)  geweke=%.4f (se=%.4f)  z=%+.2f\n",
                col, p_mean, p_se, g_mean, g_se, z))
  }
  cat(sprintf("  max |z| = %.2f\n", max_z))
}

# Multi-population (K = 2) high-A_l (A_l = 24, so 24^2 = 576 > 512) Geweke
# check with clone_sharing = TRUE, exercising the capped fixed-founder Gibbs
# fallback in update_clone_groups under marginalize_latents = TRUE.
sim_prior_draw_k2 <- function(n_samples, n_loci, n_alleles, max_coi,
                              num_populations, pop_conc,
                              drift_alpha, drift_beta, ancestral_offset,
                              mean_coi_shape, mean_coi_scale,
                              allow_relatedness, r_alpha, r_beta,
                              eps_pos_alpha, eps_pos_beta, max_eps_pos,
                              eps_neg_alpha, eps_neg_beta, max_eps_neg,
                              max_shared_clones = 3L,
                              clone_fill_alpha = 3, clone_fill_beta = 2,
                              clone_conc_shape = 2, clone_conc_rate = 1,
                              eta_alpha = 2, eta_beta = 18) {
  rdirichlet <- function(alpha) {
    g <- rgamma(length(alpha), alpha, 1)
    g / sum(g)
  }
  k_vals <- seq_len(max_coi)
  r <- if (allow_relatedness) rbeta(n_samples, r_alpha, r_beta) else rep(0.0, n_samples)
  eps_pos <- rbeta(n_samples, eps_pos_alpha, eps_pos_beta)
  eps_neg <- rbeta(n_samples, eps_neg_alpha, eps_neg_beta)
  eta <- rbeta(1, eta_alpha, eta_beta)

  # Joint rejection draw enforcing distinct clones per sample and a single
  # population per clone (matching Chain's unnormalized K > 1 clone prior).
  repeat {
    repeat {
      lam <- rgamma(1, shape = mean_coi_shape, scale = mean_coi_scale)
      if (lam > 1e-5 && lam < max_coi) break
    }
    ztp_w <- dpois(k_vals, lam)
    ztp_w <- ztp_w / sum(ztp_w)
    rho <- rbeta(1, clone_fill_alpha, clone_fill_beta)
    gamma_c <- rgamma(1, shape = clone_conc_shape, rate = clone_conc_rate)
    coi <- sample(k_vals, n_samples, replace = TRUE, prob = ztp_w)
    filled <- rbinom(n_samples, pmin(coi, max_shared_clones), rho)
    n_filled <- sum(filled)
    pi_w <- rdirichlet(rep(pop_conc, num_populations))
    z <- sample.int(num_populations, n_samples, replace = TRUE, prob = pi_w)
    if (n_filled == 0L) {
      carried <- replicate(n_samples, integer(0), simplify = FALSE)
      n_clones <- 0L
      clone_pop <- integer(0)
      break
    }
    counts <- integer(0)
    seats <- integer(n_filled)
    for (s in seq_len(n_filled)) {
      probs <- c(counts, gamma_c)
      pick <- sample.int(length(probs), 1L, prob = probs)
      if (pick > length(counts)) {
        counts <- c(counts, 1L)
      } else {
        counts[pick] <- counts[pick] + 1L
      }
      seats[s] <- pick - 1L
    }
    ok <- TRUE
    pos <- 1L
    tmp_carried <- vector("list", n_samples)
    clone_pop <- rep(0L, length(counts))
    for (i in seq_len(n_samples)) {
      k_fill <- filled[i]
      if (k_fill == 0L) {
        tmp_carried[[i]] <- integer(0)
      } else {
        cids <- seats[pos:(pos + k_fill - 1L)]
        pos <- pos + k_fill
        if (anyDuplicated(cids)) {
          ok <- FALSE
          break
        }
        for (cid in cids) {
          if (clone_pop[cid + 1L] == 0L) {
            clone_pop[cid + 1L] <- z[i]
          } else if (clone_pop[cid + 1L] != z[i]) {
            ok <- FALSE
            break
          }
        }
        if (!ok) break
        tmp_carried[[i]] <- cids
      }
    }
    if (ok) {
      carried <- tmp_carried
      n_clones <- length(counts)
      break
    }
  }

  p_anc <- lapply(seq_len(n_loci), function(l) rdirichlet(rep(1, n_alleles)))
  drift <- rbeta(num_populations, drift_alpha, drift_beta)
  tables <- lapply(seq_len(num_populations), function(k) {
    fk <- drift[k]
    lapply(seq_len(n_loci), function(l) {
      rdirichlet(ancestral_offset + (1 - fk) / fk * p_anc[[l]])
    })
  })

  founders <- matrix(0L, nrow = n_loci, ncol = n_clones)
  if (n_clones > 0L) {
    for (l in seq_len(n_loci)) {
      for (c in seq_len(n_clones)) {
        founders[l, c] <- sample.int(n_alleles, 1L,
                                     prob = tables[[clone_pop[c]]][[l]]) - 1L
      }
    }
  }
  family <- rep(-1L, n_clones)

  latent_list <- vector("list", n_samples)
  obs_by_locus <- lapply(seq_len(n_loci), function(l) vector("list", n_samples))
  for (i in seq_len(n_samples)) {
    latent_list[[i]] <- vector("list", n_loci)
    for (l in seq_len(n_loci)) {
      f_vec <- if (length(carried[[i]]) > 0L) founders[l, carried[[i]] + 1L] else integer(0)
      nf <- length(f_vec)
      tbl <- tables[[z[i]]][[l]]
      repeat {
        d <- if (allow_relatedness) {
          1L + rbinom(1L, coi[i] - 1L, 1.0 - r[i])
        } else {
          coi[i]
        }
        pres <- if (nf > 0L) runif(nf) >= eta else logical(0)
        if (sum(pres) <= d) break
      }
      g <- unique(c(
        f_vec[pres],
        if (d > sum(pres)) sample.int(n_alleles, d - sum(pres), replace = TRUE, prob = tbl) - 1L else integer(0)
      ))
      g <- sort(g)
      latent_list[[i]][[l]] <- as.integer(g)
      present_flag <- rep(FALSE, n_alleles)
      present_flag[g + 1L] <- TRUE
      q_pos <- eps_pos[i] * max_eps_pos / n_alleles
      q_neg <- eps_neg[i] * max_eps_neg / n_alleles
      u <- runif(n_alleles)
      obs_by_locus[[l]][[i]] <- as.integer(ifelse(present_flag, u >= q_neg, u < q_pos))
    }
  }

  data_obj <- list(
    data = obs_by_locus,
    sample_ids = paste0("s", seq_len(n_samples)),
    loci = paste0("l", seq_len(n_loci)),
    is_missing = matrix(FALSE, nrow = n_loci, ncol = n_samples)
  )
  start_state <- list(
    coi = as.integer(coi),
    r = as.numeric(r),
    coi_rate = as.numeric(lam),
    eps_neg = as.numeric(eps_neg),
    eps_pos = as.numeric(eps_pos),
    latent = latent_list,
    carried = carried,
    founders = founders,
    family = as.integer(family),
    freqs = tables[[1]],
    z = as.integer(z - 1L),
    pi = as.numeric(pi_w),
    drift = as.numeric(drift),
    p_anc = p_anc,
    tables = tables,
    rho = as.numeric(rho),
    gamma = as.numeric(gamma_c),
    eta = as.numeric(eta),
    group_drift = 0.5,
    xi = 0.5
  )
  list(data = data_obj, start = start_state)
}

run_geweke_m1_k2 <- function(n_chains = 32L, sweeps = 3000L, thin = 3L) {
  n_samples <- 8L; n_loci <- 3L; n_alleles <- 24L; max_coi <- 5L
  num_populations <- 2L; pop_conc <- 2.0
  drift_alpha <- 1.0; drift_beta <- 19.0; ancestral_offset <- 0.5
  mean_coi_shape <- 2.0; mean_coi_scale <- 1.0
  r_alpha <- 2.0; r_beta <- 3.0
  eps_pos_alpha <- 2.0; eps_pos_beta <- 18.0; max_eps_pos <- 2.0
  eps_neg_alpha <- 2.0; eps_neg_beta <- 18.0; max_eps_neg <- 2.0
  clone_fill_alpha <- 3.0; clone_fill_beta <- 2.0
  clone_conc_shape <- 2.0; clone_conc_rate <- 1.0
  eta_alpha <- 2.0; eta_beta <- 18.0

  set.seed(4100)
  n_prior <- 15000L
  prior_list <- vector("list", n_prior)
  for (k in seq_len(n_prior)) {
    dr <- sim_prior_draw_k2(
      n_samples, n_loci, n_alleles, max_coi,
      num_populations, pop_conc, drift_alpha, drift_beta, ancestral_offset,
      mean_coi_shape, mean_coi_scale,
      TRUE, r_alpha, r_beta,
      eps_pos_alpha, eps_pos_beta, max_eps_pos,
      eps_neg_alpha, eps_neg_beta, max_eps_neg,
      max_shared_clones = 3L,
      clone_fill_alpha = clone_fill_alpha, clone_fill_beta = clone_fill_beta,
      clone_conc_shape = clone_conc_shape, clone_conc_rate = clone_conc_rate,
      eta_alpha = eta_alpha, eta_beta = eta_beta
    )$start
    held <- unlist(dr$carried)
    n_filled <- length(held)
    n_cl <- if (n_filled > 0L) length(unique(held)) else 0L
    n_sh <- if (n_filled > 0L) sum(tabulate(held + 1L) >= 2L) else 0L
    prior_list[[k]] <- c(
      coi_rate = dr$coi_rate,
      mean_coi = mean(dr$coi),
      mean_relatedness = mean(dr$r),
      clone_fill_rate = dr$rho,
      clone_concentration = dr$gamma,
      founder_mismatch_rate = dr$eta,
      filled_slots = n_filled,
      clones = n_cl,
      shared_clones = n_sh,
      occupied_populations = length(unique(dr$z)),
      largest_population = max(table(dr$z))
    )
  }
  prior_mat <- do.call(rbind, prior_list)

  chain_means <- parallel::mclapply(seq_len(n_chains), function(cid) {
    set.seed(5000L + cid)
    dr <- sim_prior_draw_k2(
      n_samples, n_loci, n_alleles, max_coi,
      num_populations, pop_conc, drift_alpha, drift_beta, ancestral_offset,
      mean_coi_shape, mean_coi_scale,
      TRUE, r_alpha, r_beta,
      eps_pos_alpha, eps_pos_beta, max_eps_pos,
      eps_neg_alpha, eps_neg_beta, max_eps_neg,
      max_shared_clones = 3L,
      clone_fill_alpha = clone_fill_alpha, clone_fill_beta = clone_fill_beta,
      clone_conc_shape = clone_conc_shape, clone_conc_rate = clone_conc_rate,
      eta_alpha = eta_alpha, eta_beta = eta_beta
    )
    resolved <- moire:::resolve_mcmc_args(
      dr$data,
      allow_relatedness = TRUE,
      marginalize_latents = TRUE,
      num_populations = num_populations,
      population_concentration = pop_conc,
      population_coi = FALSE,
      hierarchical_drift = FALSE,
      drift_alpha = drift_alpha, drift_beta = drift_beta,
      ancestral_offset = ancestral_offset,
      sample_ancestral = TRUE,
      max_coi = max_coi,
      mean_coi_shape = mean_coi_shape, mean_coi_scale = mean_coi_scale,
      r_alpha = r_alpha, r_beta = r_beta,
      eps_pos_alpha = eps_pos_alpha, eps_pos_beta = eps_pos_beta,
      max_eps_pos = max_eps_pos,
      eps_neg_alpha = eps_neg_alpha, eps_neg_beta = eps_neg_beta,
      max_eps_neg = max_eps_neg,
      clone_sharing = TRUE,
      max_shared_clones = 3L,
      clone_fill_alpha = clone_fill_alpha, clone_fill_beta = clone_fill_beta,
      clone_concentration_shape = clone_conc_shape,
      clone_concentration_rate = clone_conc_rate,
      founder_mismatch_alpha = eta_alpha, founder_mismatch_beta = eta_beta,
      burnin = 0, samples_per_chain = 1, pt_chains = 1,
      seed = 6000L + cid, verbose = FALSE
    )
    cargs <- moire:::chain_args(resolved, 1L)
    res <- moire:::geweke_probe(
      cargs, burn = 0L, sweeps = sweeps, thin = thin, start = dr$start
    )
    colMeans(res$summaries)
  }, mc.cores = min(8L, n_chains))

  cm <- do.call(rbind, chain_means)
  cat(sprintf("\n[K=2 high-A_l (A=24) related + clone sharing (START=exact)] (%d chains x %d sweeps)\n",
              n_chains, sweeps))
  cols <- c("coi_rate", "mean_coi", "mean_relatedness",
            "clone_fill_rate", "clone_concentration", "founder_mismatch_rate",
            "filled_slots", "clones", "shared_clones",
            "occupied_populations", "largest_population")
  max_z <- 0.0
  for (col in cols) {
    g_mean <- mean(cm[, col])
    g_se <- sd(cm[, col]) / sqrt(nrow(cm))
    p_mean <- mean(prior_mat[, col])
    p_se <- sd(prior_mat[, col]) / sqrt(nrow(prior_mat))
    z <- (g_mean - p_mean) / sqrt(g_se^2 + p_se^2)
    max_z <- max(max_z, abs(z))
    cat(sprintf("  %-22s prior=%.4f (se=%.4f)  geweke=%.4f (se=%.4f)  z=%+.2f\n",
                col, p_mean, p_se, g_mean, g_se, z))
  }
  cat(sprintf("  max |z| = %.2f\n", max_z))
}

if (m1_only) {
  run_geweke_m1_k2(n_chains = 32L, sweeps = 3000L, thin = 3L)
  quit(save = "no")
}

run_geweke_exact("Related strains + clone sharing (START=exact)",
                 allow_relatedness = TRUE, clone_sharing = TRUE,
                 n_chains = 32L, sweeps = 4000L, thin = 4L)
run_geweke_exact("Independent strains + clone sharing (START=exact)",
                 allow_relatedness = FALSE, clone_sharing = TRUE,
                 n_chains = 32L, sweeps = 4000L, thin = 4L)
run_geweke_exact("Plain related strains",
                 allow_relatedness = TRUE, clone_sharing = FALSE,
                 n_chains = 32L, sweeps = 4000L, thin = 4L)
run_geweke_m1_k2(n_chains = 32L, sweeps = 3000L, thin = 3L)

if (geweke_only) quit(save = "no")

cat("\n=== 2. Posterior equivalence (same_posterior: marginalize TRUE vs FALSE) ===\n")

run_same_posterior <- function(label, clone_sharing = FALSE, sweeps = 15000L, seeds = 4L) {
  set.seed(11)
  sim <- simulate_data(
    coi_rate = 2.5, num_samples = 60,
    locus_freq_alphas = replicate(8, rep(1, 6), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.05,
    clone_sharing_fraction = if (clone_sharing) 0.5 else 0,
    clone_concentration = 2
  )
  jobs <- expand.grid(marg = c(FALSE, TRUE), seed = seq_len(seeds))
  res <- parallel::mclapply(seq_len(nrow(jobs)), function(j) {
    fit <- run_mcmc(
      sim, is_missing = sim$is_missing, verbose = FALSE,
      burnin = 2000, samples_per_chain = sweeps, thin = 5,
      pt_chains = 1, max_coi = 12,
      clone_sharing = clone_sharing,
      marginalize_latents = jobs$marg[j],
      seed = jobs$seed[j]
    )
    ch <- fit$chains[[1]]
    freqs <- do.call(cbind, lapply(ch$allele_freqs[[1]], function(l) do.call(rbind, l)))
    colnames(freqs) <- paste0("freq_", seq_len(ncol(freqs)))
    ecoi <- sapply(seq_len(10), function(i) 1 + (ch$coi[[i]] - 1) * (1 - ch$relatedness[[i]]))
    colnames(ecoi) <- paste0("ecoi_", seq_len(10))
    eps_neg_m <- rowMeans(do.call(cbind, ch$eps_neg))
    eps_pos_m <- rowMeans(do.call(cbind, ch$eps_pos))
    mat <- cbind(freqs, ecoi, mean_coi = unlist(ch$mean_coi),
                 mean_eps_neg = eps_neg_m, mean_eps_pos = eps_pos_m)
    if (clone_sharing) {
      mat <- cbind(mat, clone_fill = unlist(ch$clone_fill_rate),
                   founder_mismatch = unlist(ch$founder_mismatch_rate))
    }
    mat
  }, mc.cores = min(8L, nrow(jobs)))

  summarise_arm <- function(marg_flag) {
    series <- res[jobs$marg == marg_flag]
    bm <- do.call(rbind, lapply(series, function(s) {
      b <- cut(seq_len(nrow(s)), 20)
      apply(s, 2, function(col) tapply(col, b, mean))
    }))
    list(mean = colMeans(bm), se = apply(bm, 2, sd) / sqrt(nrow(bm)))
  }
  a <- summarise_arm(FALSE)
  b <- summarise_arm(TRUE)
  z <- (b$mean - a$mean) / sqrt(a$se^2 + b$se^2)
  cat(sprintf("\n[%s] (%d seeds x %d sweeps)\n", label, seeds, sweeps))
  cat(sprintf("  %d quantities; |z|>2: %d, |z|>3: %d; max |z| = %.2f (%s)\n",
              length(z), sum(abs(z) > 2), sum(abs(z) > 3), max(abs(z)),
              names(z)[which.max(abs(z))]))
  for (q in c("mean_coi", "mean_eps_neg", "mean_eps_pos", "ecoi_1", "ecoi_2")) {
    cat(sprintf("  %-18s unmarg=%.4f  marg=%.4f  z=%+.2f\n",
                q, a$mean[[q]], b$mean[[q]], z[[q]]))
  }
  if (clone_sharing) {
    for (q in c("clone_fill", "founder_mismatch")) {
      cat(sprintf("  %-18s unmarg=%.4f  marg=%.4f  z=%+.2f\n",
                  q, a$mean[[q]], b$mean[[q]], z[[q]]))
    }
  }
}

run_same_posterior("Plain related strains (60 samples, 8x6)", clone_sharing = FALSE,
                   sweeps = 15000L, seeds = 4L)
run_same_posterior("Related strains + clone sharing (60 samples, 8x6)", clone_sharing = TRUE,
                   sweeps = 8000L, seeds = 4L)
