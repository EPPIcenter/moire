# Statistical validation battery for WS1 v2 within-chain parallelism (ADR-0027):
#   1. Exact-prior Geweke checks (`START = exact`, `within_chain_threads = 4`,
#      32 chains x 4,000 sweeps) across:
#        - K = 1 (related strains + clone sharing)
#        - K = 3 unlabelled F-model
#        - clone_families (group_parents = 2, parent_sides = TRUE, descent_share = TRUE)
#      Asserts max |z| < 3.5 across all reported summaries.
#   2. Fixed-data posterior equivalence (`same_posterior`, paired seeds) comparing
#      serial (`within_chain_threads = 1L`) vs parallel (`within_chain_threads = 4L`)
#      across plain K = 1, K = 3 F-model, read-count NUTS, and site-field NUTS.
#
# Run from the package root against an optimized installed build
# (`R CMD INSTALL --preclean -l <lib> .`):
#   Rscript data-raw/profiling/threadpool_validation.R <lib>

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) {
  stop("Usage: Rscript data-raw/profiling/threadpool_validation.R <lib>")
}
lib <- args[1]
suppressMessages(library(moire, lib.loc = lib))

geweke_chains <- as.integer(Sys.getenv("GEWEKE_CHAINS", "32"))
geweke_sweeps <- as.integer(Sys.getenv("GEWEKE_SWEEPS", "4000"))
geweke_cores <- as.integer(Sys.getenv("GEWEKE_CORES", "3"))
geweke_prior_draws <- as.integer(Sys.getenv("GEWEKE_PRIOR_DRAWS", "10000"))

cat("=== 1. Exact-prior Geweke checks (within_chain_threads = 4, START = exact) ===\n")

run_geweke <- function(label, env_vars, families = FALSE) {
  cat(sprintf("\n--- %s (%d chains x %d sweeps, 4 threads/chain) ---\n",
              label, geweke_chains, geweke_sweeps))
  out <- system2(
    "Rscript",
    c("data-raw/shared_clone_checks/geweke.R", lib,
      as.character(geweke_chains), as.character(geweke_sweeps),
      if (families) "TRUE" else "FALSE", as.character(geweke_prior_draws)),
    env = c(
      "START=exact",
      "WITHIN_CHAIN_THREADS=4",
      sprintf("CORES=%d", geweke_cores),
      env_vars
    ),
    stdout = TRUE,
    stderr = TRUE
  )
  cat(paste(out, collapse = "\n"), "\n")
  status <- attr(out, "status")
  if (!is.null(status) && !identical(status, 0L)) {
    stop("Geweke script failed for ", label, " with status ", status)
  }
  # Parse the table's z column (last numeric token on each summary line).
  z_vals <- numeric(0)
  in_table <- FALSE
  for (ln in out) {
    if (grepl("^\\s*prior\\s+prior_se\\s+geweke\\s+geweke_se\\s+z\\s*$", ln)) {
      in_table <- TRUE
      next
    }
    if (in_table) {
      if (!nzchar(trimws(ln))) {
        break
      }
      toks <- strsplit(trimws(ln), "\\s+")[[1]]
      if (length(toks) >= 6L) {
        zv <- suppressWarnings(as.numeric(toks[length(toks)]))
        if (is.finite(zv)) {
          z_vals <- c(z_vals, stats::setNames(zv, toks[1]))
        }
      }
    }
  }
  if (!length(z_vals)) {
    stop("Could not parse Geweke z-scores for ", label)
  }
  max_z <- max(abs(z_vals))
  worst <- names(z_vals)[which.max(abs(z_vals))]
  cat(sprintf("SUMMARY [%s]: %d stats, max |z| = %.2f (%s)\n",
              label, length(z_vals), max_z, worst))
  if (max_z >= 3.5) {
    stop(sprintf("Geweke FAILED for %s: max |z| = %.2f (%s) >= 3.5",
                 label, max_z, worst))
  }
  invisible(list(max_z = max_z, worst = worst, z = z_vals))
}

g_plain <- run_geweke(
  "K=1 (related strains + clone sharing)",
  c("RELATED=true", "NUM_POPULATIONS=1"),
  families = FALSE
)
g_fam <- run_geweke(
  "clone_families (gp=2, parent_sides=TRUE, descent_share=TRUE)",
  c("RELATED=false", "NUM_POPULATIONS=1", "GROUP_PARENTS=2",
    "SIDES=true", "DESCENT_SHARE=true"),
  families = TRUE
)

cat("\n--- K=3 unlabelled F-model (clone_sharing = FALSE, 32 chains x 4000 sweeps, 4 threads/chain) ---\n")
run_k3_fmodel_geweke <- function(chains = geweke_chains, sweeps = geweke_sweeps,
                                 prior_draws = geweke_prior_draws) {
  num_samples <- 24L
  num_loci <- 6L
  num_alleles <- 4L
  max_coi <- 12L
  K <- 3L

  # Prior simulator for K = 3 unlabelled F-model (plain, clone_sharing = FALSE,
  # fixed drift prior Beta(1, 9), shared mean_coi Gamma(2, 1), pi ~ Dir(1, 1, 1)).
  rdirichlet1 <- function(alpha) {
    g <- stats::rgamma(length(alpha), shape = alpha, rate = 1)
    g / sum(g)
  }
  rztpois1 <- function(lam, cap) {
    ks <- seq_len(cap)
    w <- stats::dpois(ks, lam)
    sample(ks, 1L, prob = w)
  }
  draw_prior_summary <- function() {
    lam <- stats::rgamma(1L, shape = 2, scale = 1)
    while (lam < 1e-2 || lam > max_coi) {
      lam <- stats::rgamma(1L, shape = 2, scale = 1)
    }
    coi <- replicate(num_samples, rztpois1(lam, max_coi))
    pi_w <- rdirichlet1(rep(1, K))
    z <- sample.int(K, num_samples, replace = TRUE, prob = pi_w)
    tab <- tabulate(z, nbins = K)
    c(
      coi_rate = lam,
      mean_coi = mean(coi),
      occupied_populations = sum(tab > 0L),
      largest_population = max(tab)
    )
  }
  set.seed(701)
  pmat <- t(replicate(prior_draws, draw_prior_summary()))
  p_mean <- colMeans(pmat)
  p_se <- apply(pmat, 2, stats::sd) / sqrt(prior_draws)

  set.seed(702)
  sim0 <- simulate_data(
    coi_rate = 2.0, num_samples = num_samples,
    locus_freq_alphas = replicate(num_loci, rep(1, num_alleles), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.05
  )
  base_opts <- list(
    sim0, is_missing = sim0$is_missing,
    allow_relatedness = FALSE, clone_sharing = FALSE,
    num_populations = K, population_concentration = 1.0,
    hierarchical_drift = FALSE, drift_alpha = 1, drift_beta = 9,
    sample_ancestral = TRUE, split_merge_interval = 1L,
    label_gibbs_interval = 1L,
    mean_coi_shape = 2, mean_coi_scale = 1, max_coi = max_coi,
    eps_pos_alpha = 1, eps_pos_beta = 399,
    eps_neg_alpha = 10, eps_neg_beta = 190,
    within_chain_threads = 4L,
    burnin = 0, samples_per_chain = sweeps, thin = 10L,
    pt_chains = 1, verbose = FALSE
  )
  cargs <- moire:::chain_args(do.call(moire:::resolve_mcmc_args, base_opts), 1L)
  t0 <- proc.time()
  runs <- parallel::mclapply(seq_len(chains), function(cid) {
    a <- cargs
    a$seed <- 700L + cid
    out <- moire:::geweke_probe(a, burn = 200L, sweeps = sweeps, thin = 10L)$summaries
    colMeans(out[, c("coi_rate", "mean_coi", "occupied_populations", "largest_population"), drop = FALSE])
  }, mc.cores = geweke_cores)
  dt <- (proc.time() - t0)[["elapsed"]] / 60
  gmat <- do.call(rbind, runs)
  g_mean <- colMeans(gmat)
  g_se <- apply(gmat, 2, stats::sd) / sqrt(chains)
  z <- (g_mean - p_mean) / sqrt(p_se^2 + g_se^2)
  tbl <- data.frame(
    prior = round(p_mean, 4), prior_se = round(p_se, 5),
    geweke = round(g_mean, 4), geweke_se = round(g_se, 5),
    z = round(z, 3)
  )
  cat(sprintf("%d chains x %d sweeps (K = 3 unlabelled F-model, 4 threads/chain), %.2f minutes\n",
              chains, sweeps, dt))
  print(tbl)
  max_z <- max(abs(z))
  worst <- names(z)[which.max(abs(z))]
  cat(sprintf("SUMMARY [K=3 unlabelled F-model]: %d stats, max |z| = %.2f (%s)\n",
              length(z), max_z, worst))
  if (max_z >= 3.5) {
    stop(sprintf("Geweke FAILED for K=3 unlabelled F-model: max |z| = %.2f (%s) >= 3.5",
                 max_z, worst))
  }
  invisible(list(max_z = max_z, worst = worst, z = z))
}
g_k3 <- run_k3_fmodel_geweke()

cat("\n=== 2. Fixed-data posterior equivalence (within_chain_threads = 1 vs 4) ===\n")

compare_same_posterior <- function(label, sim, extra_args, extract_fn,
                                   seeds = 1:8, burnin = 1000L, sweeps = 4000L,
                                   thin = 4L) {
  run_one <- function(nt, seed) {
    a <- c(
      list(
        data = sim, is_missing = sim$is_missing, verbose = FALSE,
        burnin = burnin, samples_per_chain = sweeps, thin = thin,
        pt_chains = 1, max_coi = 12, seed = seed,
        within_chain_threads = nt
      ),
      extra_args
    )
    fit <- do.call(run_mcmc, a)
    colMeans(extract_fn(fit$chains[[1]]))
  }
  # Run serial chains with mclapply, parallel chains sequentially (avoid oversubscription).
  res_serial <- do.call(rbind, parallel::mclapply(
    seeds, function(s) run_one(1L, 100L + s), mc.cores = min(8L, length(seeds))
  ))
  res_par <- do.call(rbind, lapply(seeds, function(s) run_one(4L, 100L + s)))

  se_a <- apply(res_serial, 2, stats::sd) / sqrt(nrow(res_serial))
  se_b <- apply(res_par, 2, stats::sd) / sqrt(nrow(res_par))
  keep <- is.finite(se_a) & is.finite(se_b) & (se_a > 0 | se_b > 0)
  z <- (colMeans(res_par)[keep] - colMeans(res_serial)[keep]) /
    sqrt(se_a[keep]^2 + se_b[keep]^2)
  max_z <- max(abs(z))
  worst <- names(z)[which.max(abs(z))]
  cat(sprintf(
    "%s (%d indep chains/arm): %d quantities; |z| > 2: %d, > 3: %d; max |z| = %.2f (%s); mean_coi: %.3f vs %.3f (z=%.2f)\n",
    label, length(seeds), length(z), sum(abs(z) > 2), sum(abs(z) > 3),
    max_z, worst,
    mean(res_serial[, "mean_coi"]), mean(res_par[, "mean_coi"]),
    if ("mean_coi" %in% names(z)) z[["mean_coi"]] else NA_real_
  ))
  invisible(list(max_z = max_z, worst = worst, n_gt3 = sum(abs(z) > 3)))
}

extract_common <- function(ch) {
  cols <- list(
    mean_coi = unlist(ch$mean_coi),
    llik = ch$llik_sample,
    coi_mean_all = rowMeans(do.call(cbind, ch$coi)),
    eps_neg_mean = rowMeans(do.call(cbind, ch$eps_neg)),
    eps_pos_mean = rowMeans(do.call(cbind, ch$eps_pos))
  )
  for (k in seq_along(ch$allele_freqs)) {
    for (l in seq_along(ch$allele_freqs[[k]])) {
      m <- do.call(rbind, ch$allele_freqs[[k]][[l]])
      cols[[sprintf("p_%d_%d_1", k, l)]] <- m[, 1]
    }
  }
  if (length(ch$population_drift) > 0) {
    for (k in seq_along(ch$population_drift)) {
      cols[[sprintf("drift_%d", k)]] <- ch$population_drift[[k]]
    }
  }
  if (length(ch$population_drift_mean) > 0) {
    cols$drift_mean <- ch$population_drift_mean
    cols$drift_conc <- ch$population_drift_concentration
  }
  if (length(ch$within_host_evenness) > 0) {
    cols$evenness_log_mean <- ch$evenness_log_mean
    cols$evenness_log_sd <- ch$evenness_log_sd
    cols$kappa_mean <- rowMeans(do.call(cbind, ch$within_host_evenness))
  }
  if (length(ch$site_field_variance) > 0) {
    cols$sf_var <- unlist(ch$site_field_variance)
    cols$sf_len <- unlist(ch$site_field_length)
    cols$sf_nug <- unlist(ch$site_field_nugget)
  }
  do.call(cbind, cols)
}

set.seed(11)
sim_plain <- simulate_data(
  coi_rate = 2.5, num_samples = 40,
  locus_freq_alphas = replicate(8, rep(1, 6), simplify = FALSE),
  epsilon_pos = 0.01, epsilon_neg = 0.05
)
sp_plain <- compare_same_posterior(
  "Plain K=1", sim_plain, list(), extract_common
)

set.seed(22)
sim_a <- simulate_data(
  coi_rate = 2.0, num_samples = 20, epsilon_pos = 0.01, epsilon_neg = 0.05,
  allele_freqs = lapply(1:6, function(l) setNames(c(0.40, 0.25, 0.15, 0.10, 0.05, 0.05), paste0("L", l, "_", 1:6))),
  sample_ids = paste0("A", 1:20)
)
sim_b <- simulate_data(
  coi_rate = 2.0, num_samples = 20, epsilon_pos = 0.01, epsilon_neg = 0.05,
  allele_freqs = lapply(1:6, function(l) setNames(c(0.10, 0.35, 0.25, 0.15, 0.10, 0.05), paste0("L", l, "_", 1:6))),
  sample_ids = paste0("B", 1:20)
)
sim_c <- simulate_data(
  coi_rate = 2.0, num_samples = 20, epsilon_pos = 0.01, epsilon_neg = 0.05,
  allele_freqs = lapply(1:6, function(l) setNames(c(0.05, 0.10, 0.20, 0.35, 0.20, 0.10), paste0("L", l, "_", 1:6))),
  sample_ids = paste0("C", 1:20)
)
sim_f <- combine_simulated_data(sim_a, sim_b, sim_c)
sp_f <- compare_same_posterior(
  "K=3 F-model (freq_sampler=nuts)",
  sim_f,
  list(population_labels = sim_f$group, hierarchical_drift = TRUE,
       sample_ancestral = TRUE, freq_sampler = "nuts"),
  extract_common,
  burnin = 800L, sweeps = 3000L, thin = 3L
)

set.seed(33)
sim_counts <- simulate_data(
  coi_rate = 2.5, num_samples = 30,
  locus_freq_alphas = replicate(10, rep(1, 6), simplify = FALSE),
  epsilon_pos = 0.01, epsilon_neg = 0.05,
  read_depth = 300, within_host_evenness = 1.0
)
sp_counts <- compare_same_posterior(
  "Read-count NUTS (within_host_sampler=nuts)",
  sim_counts,
  list(count_observation = TRUE, within_host_sampler = "nuts"),
  extract_common,
  burnin = 600L, sweeps = 2400L, thin = 3L
)

site_coords <- matrix(c(0, 0, 15, 0, 7.5, 13), ncol = 2, byrow = TRUE,
                      dimnames = list(c("1", "2", "3"), c("x", "y")))
sp_sf <- compare_same_posterior(
  "Site-field NUTS (site_field_sampler=nuts)",
  sim_f,
  list(population_labels = sim_f$group, site_field = TRUE,
       site_coordinates = site_coords, site_field_sampler = "nuts"),
  extract_common,
  burnin = 600L, sweeps = 2000L, thin = 2L
)

cat("\n=== ALL VALIDATION CHECKS COMPLETE ===\n")
