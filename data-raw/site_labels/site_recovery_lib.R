# Recovery of known sites (`population_labels`, ADR-0017 "Next" step 3).
#
# Sites of very uneven size, each with its own table drifted from one
# ancestral table (the F-model the fit assumes), are fitted with their
# labels fixed. The questions: does each site's drift come back, and is
# the ancestral table a mean over sites, so that the large site counts
# once rather than once per sample?
#
# The ancestral table's error is half the L1 distance to the true one,
# averaged over loci, for
#   fit         the posterior mean of `ancestral_freqs`
#   pooled      the true site tables averaged with sample weights, the best
#               a per-sample mean (a K = 1 fit) can aim at
#   large_site  the large site's true table
#   k1          with `compare_k1 = TRUE`, a K = 1 fit's table
# Sourced by tests/testthat/test-site-labels.R and site_recovery.R.

simulate_sites <- function(seed, sizes, drift, num_loci, num_alleles,
                           coi_rate = 1.5) {
  set.seed(seed)
  # The ancestral table from the fit's own prior, flat Dirichlet.
  ancestral <- lapply(seq_len(num_loci), function(l) {
    x <- stats::rgamma(num_alleles, 1)
    stats::setNames(x / sum(x), paste0("L", l, "_", seq_len(num_alleles)))
  })
  names(ancestral) <- paste0("L", seq_len(num_loci))
  tables <- lapply(drift, function(f) {
    moire::simulate_f_model_freqs(drift = f, ancestral = ancestral)
  })
  sims <- lapply(seq_along(sizes), function(k) {
    moire::simulate_data(
      coi_rate = coi_rate, num_samples = sizes[k],
      epsilon_pos = 0.005, epsilon_neg = 0.05, allele_freqs = tables[[k]],
      missingness = 0, sample_ids = paste0("site", k, "_", seq_len(sizes[k]))
    )
  })
  list(
    data = do.call(moire::combine_simulated_data, sims),
    site = rep(paste0("site", seq_along(sizes)), sizes),
    ancestral = ancestral,
    tables = tables
  )
}

# Mean over loci of half the L1 distance between two tables (lists over
# loci of numeric over alleles).
table_error <- function(a, b) {
  mean(mapply(function(x, y) sum(abs(x - y)) / 2, a, b))
}

posterior_mean_table <- function(fit, field = c("ancestral", "population")) {
  field <- match.arg(field)
  per_chain <- lapply(fit$chains, function(chain) {
    loci <- if (field == "ancestral") chain$ancestral_freqs else chain$allele_freqs[[1]]
    lapply(loci, function(steps) colMeans(do.call(rbind, steps)))
  })
  Reduce(function(x, y) mapply(`+`, x, y, SIMPLIFY = FALSE), per_chain) |>
    lapply(function(x) x / length(per_chain))
}

site_recovery <- function(seed = 1, sizes = c(100, 10, 10, 10),
                          drift = c(0.25, 0.05, 0.1, 0.05),
                          num_loci = 24, num_alleles = 6,
                          burnin = 1500, samples = 1000, thin = 2,
                          num_chains = 2, compare_k1 = FALSE) {
  sim <- simulate_sites(seed, sizes, drift, num_loci, num_alleles)
  run <- function(...) {
    moire::run_mcmc(
      sim$data, verbose = FALSE, burnin = burnin, samples_per_chain = samples,
      thin = thin, num_chains = num_chains, num_cores = num_chains,
      max_coi = 10, seed = seed, ...
    )
  }
  started <- Sys.time()
  fit <- run(population_labels = sim$site)
  minutes <- as.numeric(difftime(Sys.time(), started, units = "mins"))
  k <- match(fit$sampler_args$sites, paste0("site", seq_along(sizes)))
  draws <- lapply(seq_along(sizes), function(j) {
    unlist(lapply(fit$chains, function(chain) chain$population_drift[[j]]))
  })
  drift_table <- data.frame(
    site = fit$sampler_args$sites,
    samples = sizes[k],
    truth = drift[k],
    mean = vapply(draws, mean, numeric(1)),
    lower = vapply(draws, stats::quantile, numeric(1), 0.025),
    upper = vapply(draws, stats::quantile, numeric(1), 0.975)
  )
  pooled <- lapply(seq_len(num_loci), function(l) {
    Reduce(`+`, Map(function(t, n) t[[l]] * n, sim$tables, sizes)) / sum(sizes)
  })
  errors <- c(
    fit = table_error(posterior_mean_table(fit), sim$ancestral),
    pooled = table_error(pooled, sim$ancestral),
    large_site = table_error(sim$tables[[which.max(sizes)]], sim$ancestral)
  )
  if (compare_k1) {
    k1 <- run()
    errors[["k1"]] <- table_error(posterior_mean_table(k1, "population"), sim$ancestral)
  }
  list(seed = seed, drift = drift_table, ancestral_error = errors,
       minutes = minutes)
}
