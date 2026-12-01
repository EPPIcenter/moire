# Validation battery for `freq_sampler = "nuts"`:
#   1. 100% bit-identity of default `freq_sampler = "salt"` against the
#      unmodified base build (`lib_base`).
#   2. Prior-only Dirichlet check (`A_l = 2, 5, 12, 30`) under `"nuts"`.
#   3. Exact-prior Geweke checks (`START = exact`, 16 chains) for K = 1
#      (clone_sharing + related strains) and K = 2 F-model (clone_sharing +
#      clone_families).
#   4. Posterior equivalence (`same_posterior`) between `"salt"` and `"nuts"`
#      for K = 1 (matching `same_posterior.R`) and K = 3 F-model (4 chains).
#
# Run from the package root with an optimized build installed via
# `R CMD INSTALL --preclean`:
#   Rscript data-raw/profiling/f_model_nuts_validation.R <lib_new> [<lib_base>]

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) {
  stop("Usage: Rscript data-raw/profiling/f_model_nuts_validation.R <lib_new> [<lib_base>]")
}
lib_new <- args[1]
lib_base <- if (length(args) >= 2L) args[2] else NA_character_

batch_se <- function(x, batches = 20L) {
  b <- split(x, cut(seq_along(x), batches))
  sd(vapply(b, mean, numeric(1))) / sqrt(batches)
}

# Helper to run a snippet inside a fresh Rscript bound to `lib`.
run_with_lib <- function(lib, expr_code, out_file) {
  tf <- tempfile(fileext = ".R")
  on.exit(unlink(tf), add = TRUE)
  writeLines(c(
    sprintf('suppressMessages(library(moire, lib.loc = %s))', deparse(lib)),
    sprintf('OUT_FILE <- %s', deparse(out_file)),
    expr_code
  ), tf)
  status <- system2("Rscript", tf)
  if (!identical(status, 0L)) {
    stop("Subprocess failed with status ", status)
  }
  readRDS(out_file)
}

cat("=== 1. Bit-identity check: default SALT vs unmodified base ===\n")
if (!is.na(lib_base) && nzchar(lib_base)) {
  bit_code <- '
    set.seed(11)
    sim1 <- simulate_data(coi_rate = 2.0, num_samples = 24,
                          locus_freq_alphas = replicate(4, rep(1, 6), simplify = FALSE),
                          epsilon_pos = 0.01, epsilon_neg = 0.05)
    f1 <- run_mcmc(sim1, is_missing = sim1$is_missing, burnin = 100,
                   samples_per_chain = 100, pt_chains = 1, max_coi = 8,
                   seed = 17L, verbose = FALSE)
    f2 <- run_mcmc(sim1, is_missing = sim1$is_missing, num_populations = 3,
                   population_concentration = 1, burnin = 100,
                   samples_per_chain = 100, pt_chains = 1, max_coi = 8,
                   seed = 19L, verbose = FALSE)
    saveRDS(list(
      k1 = list(llik = f1$chains[[1]]$llik_sample,
                prior = f1$chains[[1]]$prior_sample,
                freqs = f1$chains[[1]]$allele_freqs,
                coi = f1$chains[[1]]$coi),
      k3 = list(llik = f2$chains[[1]]$llik_sample,
                prior = f2$chains[[1]]$prior_sample,
                freqs = f2$chains[[1]]$allele_freqs,
                drift = f2$chains[[1]]$population_drift,
                anc = f2$chains[[1]]$ancestral_freqs,
                z = f2$chains[[1]]$population_labels)
    ), OUT_FILE)
  '
  base_out <- run_with_lib(lib_base, bit_code, tempfile(fileext = ".rds"))
  new_out <- run_with_lib(lib_new, bit_code, tempfile(fileext = ".rds"))
  cat(sprintf("K=1 SALT identical to base: %s\n", identical(base_out$k1, new_out$k1)))
  cat(sprintf("K=3 SALT identical to base: %s\n", identical(base_out$k3, new_out$k3)))
  stopifnot(identical(base_out$k1, new_out$k1), identical(base_out$k3, new_out$k3))
} else {
  cat("(skipped: no lib_base supplied)\n")
}

suppressMessages(library(moire, lib.loc = lib_new))

cat("\n=== 2. Prior-only Dirichlet check (A_l = 2, 5, 12, 30; 20,000 sweeps) ===\n")
alleles <- c(2L, 5L, 12L, 30L)
set.seed(3)
sim_p <- simulate_data(
  coi_rate = 1, num_samples = 5,
  locus_freq_alphas = lapply(alleles, function(a) rep(1, a)),
  epsilon_pos = 0.01, epsilon_neg = 0.05
)
sim_p$is_missing[] <- TRUE
fit_p <- run_mcmc(
  sim_p, is_missing = sim_p$is_missing, verbose = FALSE,
  burnin = 1000, samples_per_chain = 20000, thin = 5,
  pt_chains = 1, max_coi = 6, seed = 5L, freq_sampler = "nuts"
)
draws_p <- fit_p$chains[[1]]$allele_freqs[[1]]
rows <- list()
for (l in seq_along(alleles)) {
  a <- alleles[l]
  m <- do.call(rbind, draws_p[[l]])
  qs <- qbeta(c(0.01, 0.1, 0.5, 0.9, 0.99), 1, a - 1)
  x <- m[, 1]
  stats <- c(
    mean = mean(x) - 1 / a,
    var = mean((x - 1 / a)^2) - (a - 1) / (a^2 * (a + 1)),
    setNames(vapply(qs, function(q) mean(x < q), numeric(1)) -
               c(0.01, 0.1, 0.5, 0.9, 0.99),
             paste0("below_q", c(1, 10, 50, 90, 99)))
  )
  ses <- c(batch_se(x), batch_se((x - 1 / a)^2),
           vapply(qs, function(q) batch_se(as.numeric(x < q)), numeric(1)))
  rows[[l]] <- data.frame(alleles = a, stat = names(stats),
                          diff = signif(stats, 3),
                          z = round(stats / ses, 2))
}
prior_tbl <- do.call(rbind, rows)
print(prior_tbl, row.names = FALSE)
cat(sprintf("Prior-only max |z|: %.2f; NUTS divergences: %d\n",
            max(abs(prior_tbl$z)),
            fit_p$chains[[1]]$freq_nuts_diagnostics$p$divergences))

cat("\n=== 3. Geweke check from exact prior draws (START = exact) ===\n")
run_geweke_script <- function(label, env_vars, chains = 16L, sweeps = 4000L,
                              families = FALSE, prior_draws = 10000L) {
  cat(sprintf("--- %s ---\n", label))
  status <- system2(
    "Rscript",
    c("data-raw/shared_clone_checks/geweke.R", lib_new,
      as.character(chains), as.character(sweeps),
      if (families) "TRUE" else "FALSE", as.character(prior_draws)),
    env = c("START=exact", "FREQ_SAMPLER=nuts", "CORES=8", env_vars)
  )
  if (!identical(status, 0L)) {
    stop("Geweke check failed for ", label, " (status ", status, ")")
  }
}

run_geweke_script("Geweke K=1 (clone_sharing + related strains, START=exact)",
                  c("RELATED=true", "NUM_POPULATIONS=1"),
                  chains = 16L, sweeps = 4000L, families = FALSE)
run_geweke_script("Geweke K=2 F-model (clone_sharing + families, START=exact)",
                  c("RELATED=false", "NUM_POPULATIONS=2"),
                  chains = 16L, sweeps = 4000L, families = TRUE)

cat("\n=== 4. Posterior equivalence (`same_posterior`): SALT vs NUTS ===\n")
compare_same_posterior <- function(label, sim, extra_args, seeds = 1:4,
                                   burnin = 1500L, sweeps = 12000L, thin = 5L) {
  run_one <- function(sampler, seed) {
    a <- c(list(data = sim, is_missing = sim$is_missing, verbose = FALSE,
                burnin = burnin, samples_per_chain = sweeps, thin = thin,
                pt_chains = 1, max_coi = 12, seed = seed,
                freq_sampler = sampler), extra_args)
    fit <- do.call(run_mcmc, a)
    ch <- fit$chains[[1]]
    cols <- list(mean_coi = unlist(ch$mean_coi))
    for (k in seq_along(ch$allele_freqs)) {
      for (l in seq_along(ch$allele_freqs[[k]])) {
        m <- do.call(rbind, ch$allele_freqs[[k]][[l]])
        for (al in seq_len(ncol(m))) {
          cols[[sprintf("p_%d_%d_%d", k, l, al)]] <- m[, al]
        }
      }
    }
    if (length(ch$population_drift) > 0) {
      for (k in seq_along(ch$population_drift)) {
        cols[[sprintf("drift_%d", k)]] <- ch$population_drift[[k]]
      }
    }
    if (length(ch$ancestral_freqs) > 0) {
      for (l in seq_along(ch$ancestral_freqs)) {
        m <- do.call(rbind, ch$ancestral_freqs[[l]])
        for (al in seq_len(ncol(m))) {
          cols[[sprintf("anc_%d_%d", l, al)]] <- m[, al]
        }
      }
    }
    if (length(ch$population_drift_mean) > 0) {
      cols$drift_mean <- ch$population_drift_mean
      cols$drift_conc <- ch$population_drift_concentration
    }
    do.call(cbind, cols)
  }
  jobs <- expand.grid(sampler = c("salt", "nuts"), seed = seeds,
                      stringsAsFactors = FALSE)
  res <- parallel::mclapply(seq_len(nrow(jobs)), function(i) {
    run_one(jobs$sampler[i], jobs$seed[i])
  }, mc.cores = min(8L, nrow(jobs)))
  summarise_s <- function(s) {
    r <- res[jobs$sampler == s]
    bm <- do.call(rbind, lapply(r, function(mat) {
      b <- cut(seq_len(nrow(mat)), 20)
      apply(mat, 2, function(col) tapply(col, b, mean))
    }))
    list(mean = colMeans(bm), se = apply(bm, 2, sd) / sqrt(nrow(bm)))
  }
  a <- summarise_s("salt")
  b <- summarise_s("nuts")
  z <- (b$mean - a$mean) / sqrt(a$se^2 + b$se^2)
  cat(sprintf(
    "%s: %d quantities; |z| > 2: %d, > 3: %d; max |z| = %.2f (%s); mean_coi: %.3f vs %.3f (z=%.2f)\n",
    label, length(z), sum(abs(z) > 2), sum(abs(z) > 3),
    max(abs(z)), names(z)[which.max(abs(z))],
    a$mean[["mean_coi"]], b$mean[["mean_coi"]], z[["mean_coi"]]
  ))
  if ("drift_1" %in% names(z)) {
    d_idx <- grep("^drift_", names(z))
    cat("  drift params: ",
        paste(sprintf("%s: %.4f vs %.4f (z=%.2f)",
                      names(z)[d_idx], a$mean[d_idx], b$mean[d_idx], z[d_idx]),
              collapse = "; "), "\n")
  }
}

set.seed(11)
sim_sp1 <- simulate_data(
  coi_rate = 2.5, num_samples = 60,
  locus_freq_alphas = replicate(8, rep(1, 6), simplify = FALSE),
  epsilon_pos = 0.01, epsilon_neg = 0.05
)
compare_same_posterior("K=1 (same_posterior.R fixture)", sim_sp1, list())

set.seed(22)
sim_a <- simulate_data(
  coi_rate = 2.0, num_samples = 25, epsilon_pos = 0.01, epsilon_neg = 0.05,
  allele_freqs = lapply(1:6, function(l) setNames(c(0.40, 0.25, 0.15, 0.10, 0.05, 0.05), paste0("L", l, "_", 1:6))),
  sample_ids = paste0("A", 1:25)
)
sim_b <- simulate_data(
  coi_rate = 2.0, num_samples = 25, epsilon_pos = 0.01, epsilon_neg = 0.05,
  allele_freqs = lapply(1:6, function(l) setNames(c(0.10, 0.35, 0.25, 0.15, 0.10, 0.05), paste0("L", l, "_", 1:6))),
  sample_ids = paste0("B", 1:25)
)
sim_c <- simulate_data(
  coi_rate = 2.0, num_samples = 25, epsilon_pos = 0.01, epsilon_neg = 0.05,
  allele_freqs = lapply(1:6, function(l) setNames(c(0.05, 0.10, 0.20, 0.35, 0.20, 0.10), paste0("L", l, "_", 1:6))),
  sample_ids = paste0("C", 1:25)
)
sim_sp3 <- combine_simulated_data(sim_a, sim_b, sim_c)
compare_same_posterior(
  "K=3 known-site F-model (hierarchical_drift=TRUE)",
  sim_sp3,
  list(population_labels = sim_sp3$group, hierarchical_drift = TRUE,
       sample_ancestral = TRUE),
  sweeps = 10000L
)
