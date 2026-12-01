coi_data <- function(num_samples, num_loci, mean_coi = 3, seed = 11,
                     sample_cois = NULL, relatedness = NULL) {
  set.seed(seed)
  moire::simulate_data(
    coi_rate = if (is.null(sample_cois)) mean_coi else NULL,
    sample_cois = sample_cois,
    num_samples = num_samples,
    epsilon_pos = 0.01,
    epsilon_neg = 0.05,
    locus_freq_alphas = lapply(seq_len(num_loci), function(i) rep(1, 5)),
    internal_relatedness_alpha = 2,
    internal_relatedness_beta = 3,
    internal_relatedness = relatedness
  )
}

run_coi <- function(data, ...) {
  args <- list(
    data = data,
    is_missing = data$is_missing,
    verbose = FALSE,
    allow_relatedness = TRUE,
    max_coi = 12,
    seed = 3
  )
  dots <- list(...)
  args[names(dots)] <- dots
  do.call(moire::run_mcmc, args)
}

draws <- function(chain) {
  coi <- do.call(rbind, chain$coi)
  rel <- do.call(rbind, chain$relatedness)
  list(coi = coi, rel = rel, e = 1 + (coi - 1) * (1 - rel))
}

test_that("with no data the COI moves reproduce their prior", {
  # Every locus missing leaves the likelihood constant, so the posterior of
  # (m_i, r_i, lambda) is the prior: m_i ~ ZTPois(lambda) with lambda drawn
  # from its hyperprior, r_i ~ Beta(a, b). Latent genotypes at missing loci
  # are not part of the state, so nothing else enters.
  data <- coi_data(40, 6)
  miss <- data$is_missing
  miss[] <- TRUE
  res <- run_coi(data, is_missing = miss, burnin = 500, samples_per_chain = 3000,
                 max_coi = 10, r_alpha = 2, r_beta = 3,
                 mean_coi_shape = 4, mean_coi_scale = 0.5)
  chain <- res$chains[[1]]
  d <- draws(chain)
  lam <- chain$lam_coi

  # m against the zero-truncated Poisson averaged over the sampled lambda.
  ztp <- function(m, l) dpois(m, l) / (1 - exp(-l))
  expected <- sapply(1:10, function(m) mean(ztp(m, lam)))
  expected <- expected / sum(expected)
  observed <- tabulate(as.vector(d$coi), 10) / length(d$coi)
  expect_lt(max(abs(observed - expected)), 0.02)

  # r against Beta(2, 3), and independent of m.
  q <- c(.1, .25, .5, .75, .9)
  expect_lt(max(abs(quantile(as.vector(d$rel), q) - qbeta(q, 2, 3))), 0.02)
  by_m <- tapply(as.vector(d$rel), as.vector(d$coi), mean)
  expect_lt(max(abs(by_m[c("1", "2", "3", "4")] - 0.4)), 0.03)
})

test_that("the COI prior is renormalised at max_coi, so lambda keeps its hyperprior", {
  # At max_coi = 4 a COI of 5 or more holds a fifth of the Poisson's mass at
  # lambda = 2. Left unnormalised (before the model review's G2), the cut
  # put prod_i P(m_i <= 4 | lambda) on lambda and pulled it down; with no
  # data lambda's posterior is its Gamma(4, scale 0.5) on (0, max_coi).
  data <- coi_data(40, 6)
  miss <- data$is_missing
  miss[] <- TRUE
  res <- run_coi(data, is_missing = miss, burnin = 1000, samples_per_chain = 10000,
                 thin = 4, max_coi = 4, mean_coi_shape = 4, mean_coi_scale = 0.5,
                 seed = 1)
  chain <- res$chains[[1]]
  lam <- chain$lam_coi
  cut <- pgamma(4, 4, scale = 0.5)
  expected <- integrate(function(x) x * dgamma(x, 4, scale = 0.5), 0, 4)$value / cut
  # 1.88; lambda's effective draws here are about 150 (sd 0.85), and the
  # unnormalised cut gave 1.04.
  expect_lt(abs(mean(lam) - expected), 0.25)
  # m against Poisson(lambda) on 1..4, averaged over the sampled lambda.
  d <- draws(chain)
  expected_m <- sapply(1:4, function(m) mean(dpois(m, lam) /
    vapply(lam, function(l) sum(dpois(1:4, l)), numeric(1))))
  observed <- tabulate(as.vector(d$coi), 4) / length(d$coi)
  expect_lt(max(abs(observed - expected_m)), 0.02)
  expect_equal(chain$mean_coi, vapply(lam, function(l) {
    w <- dpois(1:4, l)
    sum(1:4 * w) / sum(w)
  }, numeric(1)))
})

test_that("a monoclonal sample spends most of its time at COI 1", {
  # Truly monoclonal samples among polyclonal ones. The (m, r) posterior at
  # e = 1 splits between the atom m = 1 and m >= 2 with r near one; with the
  # prior on m sharing lambda across samples the atom carries most of it.
  # Reaching it needs the jump in update_eff_coi: a walk in e cannot get
  # there, and a move in m at the sample's current r rarely can.
  cois <- c(rep(1, 8), rep(3, 8), rep(5, 4))
  data <- coi_data(length(cois), 30, sample_cois = cois)
  res <- run_coi(data, burnin = 600, samples_per_chain = 600)
  d <- draws(res$chains[[1]])
  p_mono <- rowMeans(d$coi == 1)
  expect_gt(mean(p_mono[cois == 1]), 0.5)
  expect_lt(mean(p_mono[cois > 1]), 0.05)
  # Effective COI is recovered either way.
  true_e <- 1 + (cois - 1) * (1 - data$sample_relatedness)
  expect_lt(mean(abs(rowMeans(d$e) - true_e)), 0.4)
})

test_that("the effective-COI move is counted and its variance adapts", {
  data <- coi_data(6, 4)
  res <- run_coi(data, burnin = 60, samples_per_chain = 20)
  # One entry per tempering rung; the cold chain is first.
  ar <- res$chains[[1]]$acceptance_rates[[1]]
  expect_true("eff_coi_accept" %in% names(ar))
  expect_length(ar$eff_coi_accept, 6)
  expect_true(any(ar$eff_coi_accept > 0))
  sv <- res$chains[[1]]$sampling_variances[[1]]
  expect_true("eff_coi_var" %in% names(sv))
  expect_false("m_r_var" %in% names(sv))
  # Without relatedness the move is idle and nothing is counted.
  res0 <- run_coi(data, burnin = 20, samples_per_chain = 10,
                  allow_relatedness = FALSE)
  expect_true(all(res0$chains[[1]]$acceptance_rates[[1]]$eff_coi_accept == 0))
})

# Two populations with disjoint favoured alleles and different mean COIs.
two_coi_populations <- function(mean_cois, n_per_pop = 20, n_loci = 15, seed = 5) {
  set.seed(seed)
  make_freqs <- function(v) {
    af <- lapply(seq_len(n_loci), function(l) {
      names(v) <- paste0("L", l, "_", 1:4)
      v
    })
    names(af) <- paste0("L", seq_len(n_loci))
    af
  }
  sim_pop <- function(af, mean_coi, prefix) {
    moire::simulate_data(
      coi_rate = mean_coi, num_samples = n_per_pop,
      epsilon_pos = 0.01, epsilon_neg = 0.05, allele_freqs = af,
      internal_relatedness_alpha = 2, internal_relatedness_beta = 3,
      missingness = 0,
      sample_ids = paste0(prefix, seq_len(n_per_pop))
    )
  }
  a <- sim_pop(make_freqs(c(.45, .45, .05, .05)), mean_cois[1], "A")
  b <- sim_pop(make_freqs(c(.05, .05, .45, .45)), mean_cois[2], "B")
  combined <- moire::combine_simulated_data(a, b)
  list(data = combined, truth = combined$group, cois = combined$sample_cois)
}

test_that("with no data the per-population COI means reproduce their prior", {
  # Every locus missing: each lambda_k is Gamma(4, scale 0.5) whether its
  # population is occupied (updated over its members) or empty (redrawn),
  # and the split-merge move, which proposes the split-off population's
  # mean from its members' COIs and the emptied one's from the prior, keeps
  # it so.
  data <- coi_data(12, 4)
  miss <- data$is_missing
  miss[] <- TRUE
  # Use population_concentration = 0.5 so all three populations stay well
  # occupied over 6,000 sweeps (the sparse 0.01 default is seed-fragile here).
  res <- run_coi(data, is_missing = miss, burnin = 1000, samples_per_chain = 6000,
                 thin = 2, num_populations = 3, population_concentration = 0.5,
                 population_coi = TRUE,
                 split_merge_interval = 1, mean_coi_shape = 4, mean_coi_scale = 0.5,
                 max_coi = 25, seed = 4)
  chain <- res$chains[[1]]
  expect_type(chain$lam_coi, "list")
  expect_length(chain$lam_coi, 3)
  expect_length(chain$mean_coi, 3)
  for (k in 1:3) {
    lam <- chain$lam_coi[[k]]
    expect_lt(abs(mean(lam) - 2), 0.15)
    expect_lt(abs(sd(lam) - 1), 0.15)
    prior_mean <- vapply(lam, function(l) {
      w <- dpois(1:25, l)
      sum(1:25 * w) / sum(w)
    }, numeric(1))
    expect_equal(chain$mean_coi[[k]], prior_mean)
  }
  m <- unlist(chain$coi)
  expect_lt(abs(mean(m == 1) - 0.363), 0.03)
})

test_that("population_coi recovers different mean COIs per population", {
  sim <- two_coi_populations(c(1.2, 5))
  res <- run_coi(sim$data, num_populations = 3, population_coi = TRUE,
                 burnin = 600, samples_per_chain = 400, max_coi = 15)
  chain <- res$chains[[1]]
  labels <- do.call(rbind, chain$population_labels)
  modal <- apply(labels, 1, function(z) as.integer(names(which.max(table(z)))))
  # The two simulated populations are found.
  expect_equal(length(unique(modal)), 2)
  expect_equal(length(unique(modal[sim$truth == 1])), 1)
  expect_equal(length(unique(modal[sim$truth == 2])), 1)
  # Each has its own mean COI, ordered like the truth and well apart.
  lam <- sapply(chain$lam_coi, mean)
  k_low <- modal[sim$truth == 1][1]
  k_high <- modal[sim$truth == 2][1]
  expect_lt(lam[k_low], 2.5)
  expect_gt(lam[k_high], 3.5)
  # The empty population's mean sits at its prior (Gamma(.1, 10), mean 1).
  k_empty <- setdiff(1:3, c(k_low, k_high))
  expect_lt(mean(chain$lam_coi[[k_empty]]), 2)
  expect_length(chain$acceptance_rates[[1]]$mean_coi_accept, 3)
  # The population COI summary reflects the split.
  coi <- moire::summarize_population_coi(res)
  expect_lt(coi$post_population_coi_med[coi$population == k_low],
            coi$post_population_coi_med[coi$population == k_high])
})
