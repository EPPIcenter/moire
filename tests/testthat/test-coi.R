coi_data <- function(num_samples, num_loci, mean_coi = 3, seed = 11,
                     sample_cois = NULL, relatedness = NULL) {
  set.seed(seed)
  moire::simulate_data(
    mean_coi = if (is.null(sample_cois)) mean_coi else NULL,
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
