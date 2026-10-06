test_that("the field at a knot equals the knot value", {
  knots <- cbind(seq(0, 50, by = 10), rep(0, 6))
  u <- seq(-1.2, 1.2, length.out = nrow(knots))
  f <- moire::spatial_interpolate(knots, knots, u, ell = 25)
  expect_equal(f, u, tolerance = 1e-4)
})

test_that("a point between knots falls between their values", {
  knots <- cbind(c(0, 20), c(0, 0))
  mid <- cbind(10, 0)
  f <- moire::spatial_interpolate(mid, knots, c(-1, 1), ell = 30)
  expect_gt(f, -1)
  expect_lt(f, 1)
  expect_equal(f, 0, tolerance = 0.05)
})

test_that("spatial = TRUE rejects a latent population model", {
  data <- moire::simulate_data(
    coi_rate = 1.5, num_samples = 6, epsilon_pos = 0.01, epsilon_neg = 0.05,
    locus_freq_alphas = list(rep(1, 3), rep(1, 3))
  )
  coordinates <- cbind(seq_len(6), 0)
  expect_error(
    moire::run_mcmc(
      data, data$is_missing, verbose = FALSE, burnin = 1, samples_per_chain = 1,
      spatial = TRUE, coordinates = coordinates, num_populations = 2,
      adapt_temp = FALSE, max_coi = 4
    ),
    "num_populations"
  )
})

test_that("a cline and a resistance patch are recovered", {
  knots <- cbind(seq(0, 100, by = 20), rep(0, 6))
  n_per <- 8L
  coordinates <- cbind(rep(knots[, 1], each = n_per), 0)
  knot_field <- as.numeric(scale(knots[, 1]))
  baseline <- c(-0.2, 0.4, 0.1, -0.3)
  loading <- c(1.4, 0.4, -0.4, -1.4)
  baselines <- rep(list(baseline), 4)
  loadings <- rep(list(loading), 4)
  # High in the middle of the line, low at the ends: not the neutral cline.
  resistance <- list(
    alpha = -0.2,
    knot_field = c(-1.2, -1.2, 1.3, 1.3, -1.2, -1.2),
    ell = 25,
    allele = 2L
  )
  set.seed(11)
  sim <- moire::simulate_spatial_data(
    coordinates, knots, ell = 60, knot_field = knot_field,
    baselines = baselines, loadings = loadings, resistance = resistance,
    mean_coi = NULL, sample_cois = rep(2L, nrow(coordinates)),
    epsilon_pos = 0.01, epsilon_neg = 0.05, internal_relatedness = rep(0, nrow(coordinates)),
    missingness = 0
  )
  fit <- moire::run_mcmc(
    sim, sim$is_missing, verbose = FALSE, allow_relatedness = FALSE,
    burnin = 600, samples_per_chain = 200, thin = 1, max_coi = 5,
    seed = 7L, adapt_temp = FALSE, pt_chains = 1,
    spatial = TRUE, coordinates = sim$coordinates, knots = sim$knots,
    resistance_loci = sim$resistance$locus, resistance_allele = 2L,
    spatial_length_range = c(10, 150)
  )
  field <- moire::summarize_spatial_field(fit)
  expect_gt(stats::cor(field$field_mean, knot_field), 0.8)
  resist <- moire::summarize_resistance_frequency(fit)[[1]]
  truth <- stats::plogis(resistance$alpha + resistance$knot_field)
  expect_gt(stats::cor(resist$frequency_mean, truth), 0.8)
  expect_lt(
    abs(resist$neutral_correlation_mean),
    stats::cor(resist$frequency_mean, truth)
  )
})

test_that("a spatial complexity-of-infection surface is recovered", {
  knots <- cbind(seq(0, 100, by = 20), rep(0, 6))
  n_per <- 10L
  coordinates <- cbind(rep(knots[, 1], each = n_per), 0)
  lam <- exp(seq(log(1.2), log(4), length.out = nrow(knots)))
  sample_cois <- rep(pmax(1L, as.integer(round(lam))), each = n_per)
  set.seed(3)
  sim <- moire::simulate_spatial_data(
    coordinates, knots, ell = 40, knot_field = rep(0, nrow(knots)),
    baselines = rep(list(c(0, 0, 0, 0)), 4),
    loadings = rep(list(c(0, 0, 0, 0)), 4),
    mean_coi = NULL, sample_cois = sample_cois,
    epsilon_pos = 0.01, epsilon_neg = 0.05,
    internal_relatedness = rep(0, nrow(coordinates)),
    missingness = 0
  )
  fit <- moire::run_mcmc(
    sim, sim$is_missing, verbose = FALSE, allow_relatedness = FALSE,
    burnin = 400, samples_per_chain = 100, thin = 1, max_coi = 8,
    seed = 3L, adapt_temp = FALSE, pt_chains = 1,
    spatial = TRUE, coordinates = sim$coordinates, knots = sim$knots,
    spatial_length_range = c(10, 150)
  )
  coi <- moire::summarize_spatial_coi(fit)
  expect_gt(stats::cor(coi$lambda_mean, lam), 0.8)
})

test_that("with relatedness the spatial surface tracks effective complexity", {
  knots <- cbind(seq(0, 100, by = 20), rep(0, 6))
  n_per <- 12L
  coordinates <- cbind(rep(knots[, 1], each = n_per), 0)
  # The complexity count is 4 everywhere. Relatedness rises along the line,
  # so the effective count falls.
  relatedness <- seq(0.15, 0.7, length.out = nrow(knots))
  ecoi <- 1 + 3 * (1 - relatedness)
  set.seed(5)
  sim <- moire::simulate_spatial_data(
    coordinates, knots, ell = 40, knot_field = rep(0, nrow(knots)),
    baselines = rep(list(c(0, 0, 0, 0)), 8),
    loadings = rep(list(c(0, 0, 0, 0)), 8),
    mean_coi = NULL, sample_cois = rep(4L, nrow(coordinates)),
    epsilon_pos = 0.01, epsilon_neg = 0.01,
    internal_relatedness = rep(relatedness, each = n_per),
    missingness = 0
  )
  fit <- moire::run_mcmc(
    sim, sim$is_missing, verbose = FALSE, allow_relatedness = TRUE,
    burnin = 600, samples_per_chain = 150, thin = 1, max_coi = 8,
    seed = 5L, adapt_temp = FALSE, pt_chains = 1,
    spatial = TRUE, coordinates = sim$coordinates, knots = sim$knots,
    spatial_length_range = c(10, 150)
  )
  coi <- moire::summarize_spatial_coi(fit)
  expect_gt(stats::cor(coi$lambda_mean, ecoi), 0.8)
})

test_that("length transport preserves knot values and the log determinant", {
  knots <- cbind(c(0, 10, 30), c(0, 0, 5))
  w <- c(0.2, -0.4, 0.8)
  ell <- 15
  ell2 <- 40
  cov_exp <- function(knots, ell) {
    d <- as.matrix(stats::dist(knots))
    exp(-d / ell) + diag(1e-6, nrow(knots))
  }
  u_of <- function(knots, w, ell) {
    lower <- t(chol(cov_exp(knots, ell)))
    as.numeric(lower %*% w)
  }
  logdet <- function(knots, ell) sum(log(diag(chol(cov_exp(knots, ell)))))
  moved <- moire:::spatial_transport_rcpp(knots, w, ell, ell2)
  expect_equal(u_of(knots, moved$w, ell2), u_of(knots, w, ell), tolerance = 1e-8)
  expect_equal(
    moved$log_jacobian,
    logdet(knots, ell) - logdet(knots, ell2),
    tolerance = 1e-8
  )
  back <- moire:::spatial_transport_rcpp(knots, moved$w, ell2, ell)
  expect_equal(back$w, w, tolerance = 1e-8)
})

test_that("with a flat likelihood the spatial prior is unchanged and the length moves", {
  knots <- cbind(c(0, 40, 80, 120), 0)
  coordinates <- cbind(rep(knots[, 1], each = 2), 0)
  set.seed(1)
  data <- moire::simulate_data(
    coi_rate = 1.5, num_samples = nrow(coordinates),
    epsilon_pos = 0.01, epsilon_neg = 0.05,
    locus_freq_alphas = list(c(1, 1))
  )
  miss <- data$is_missing
  miss[] <- TRUE
  fit <- moire::run_mcmc(
    data, miss, verbose = FALSE, allow_relatedness = FALSE,
    burnin = 200, samples_per_chain = 400, thin = 1, max_coi = 3,
    seed = 11L, adapt_temp = FALSE, pt_chains = 1,
    spatial = TRUE, coordinates = coordinates, knots = knots,
    spatial_length_range = c(10, 200)
  )
  chain <- fit$chains[[1]]
  ell <- chain$spatial_length
  center <- log(sqrt(10 * 200))
  log_ell <- log(ell)
  # The length is redrawn from its conditional each sweep, so the marginal
  # of a flat likelihood should fill the log-uniform prior.
  expect_gt(mean(log_ell < center), 0.35)
  expect_lt(mean(log_ell < center), 0.65)
  expect_gt(max(ell) / min(ell), 4)

  u <- do.call(rbind, chain$spatial_field)
  expect_gt(mean(u^2), 0.7)
  expect_lt(mean(u^2), 1.4)

  load1 <- vapply(chain$spatial_loading[[1]], function(x) x[1], numeric(1))
  expect_gt(mean(load1^2), 0.35)
  expect_lt(mean(load1^2), 2.2)

  accept <- chain$acceptance_rates[[1]]$spatial_accept
  expect_gt(accept[1] / accept[2], 0.9)
  expect_gt(accept[3] / accept[4], 0.8)
  n <- length(log_ell)
  rho <- stats::cor(log_ell[-1], log_ell[-n])
  ess <- n * (1 - rho) / (1 + rho)
  expect_gt(ess, 80)
})
