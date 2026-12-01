# Multi-chain ESS / CPU-second benchmark for WS4 (within_host_sampler = "nuts")
# comparing "rw" (MOIRE baseline) vs "nuts" (Block 1 read-count 3D/4D + 2D
# hyper; Block 2 co-transmission (K+1)-D dense-mass NUTS vs ridge move).
#
# Always run against an optimized installed build (`R CMD INSTALL --preclean`):
#   Rscript data-raw/profiling/ws4_within_host_nuts_bench.R <lib>

args <- commandArgs(trailingOnly = TRUE)
lib <- if (length(args) >= 1L) args[1] else .libPaths()[1]
suppressMessages(library(moire, lib.loc = lib))
source("tests/testthat/helper-probe.R")

n_chains <- as.integer(Sys.getenv("WS4_BENCH_CHAINS", "4"))
burnin <- as.integer(Sys.getenv("WS4_BENCH_BURNIN", "600"))
draws <- as.integer(Sys.getenv("WS4_BENCH_DRAWS", "1200"))

safe_ess <- function(x) {
  x <- as.numeric(x)
  if (length(x) < 10L || !all(is.finite(x)) || stats::var(x) == 0) {
    return(NA_real_)
  }
  as.numeric(coda::effectiveSize(x))
}

run_count_arm <- function(sim, mode, extra_opts = list(), seed_base = 100L) {
  parallel::mclapply(seq_len(n_chains), function(cid) {
    opts <- c(
      list(
        data = sim, is_missing = sim$is_missing,
        burnin = burnin, samples_per_chain = draws, thin = 1L,
        pt_chains = 1L, seed = seed_base + cid, verbose = FALSE,
        within_host_sampler = if (mode == "rw") "rw" else "nuts"
      ),
      extra_opts
    )
    if (mode == "nuts_4d") {
      # Route through resolve_mcmc_args + run_mcmc_rcpp to enable the
      # experimental 4D (eps_pos, eps_neg, kappa, e_i) NUTS toggle.
      resolved <- do.call(moire:::resolve_mcmc_args, opts)
      cargs <- moire:::chain_args(resolved, 1L)
      cargs$within_host_nuts_include_ecoi <- TRUE
      tm <- system.time(ch <- moire:::run_mcmc_rcpp(cargs))
    } else {
      tm <- system.time(fit <- do.call(moire::run_mcmc, opts))
      ch <- fit$chains[[1]]
    }
    cpu_s <- as.numeric(tm[["user.self"]])
    ms_per_sweep <- 1000 * cpu_s / (burnin + draws)
    kap_ess <- vapply(ch$within_host_evenness, safe_ess, numeric(1))
    en_ess <- vapply(ch$eps_neg, safe_ess, numeric(1))
    ep_ess <- vapply(ch$eps_pos, safe_ess, numeric(1))
    ecoi_ess <- vapply(seq_along(ch$coi), function(i) {
      e <- 1 + (ch$coi[[i]] - 1) * (1 - ch$relatedness[[i]])
      safe_ess(e)
    }, numeric(1))
    diag <- ch$within_host_nuts_diagnostics
    div_rate <- NA_real_
    mean_lf <- NA_real_
    if (!is.null(diag)) {
      if (!is.null(diag$count_sample_4d)) {
        tot_d <- diag$count_sample$divergences + diag$count_sample_4d$divergences +
          diag$count_hyper$divergences
        tot_a <- diag$count_sample$attempts + diag$count_sample_4d$attempts +
          diag$count_hyper$attempts
        div_rate <- tot_d / max(1, tot_a)
        mean_lf <- diag$count_sample_4d$mean_leapfrog_steps
      } else {
        tot_d <- diag$count_sample$divergences + diag$count_hyper$divergences
        tot_a <- diag$count_sample$attempts + diag$count_hyper$attempts
        div_rate <- tot_d / max(1, tot_a)
        mean_lf <- diag$count_sample$mean_leapfrog_steps
      }
    }
    list(
      cpu_s = cpu_s,
      ms_per_sweep = ms_per_sweep,
      div_rate = div_rate,
      mean_lf = mean_lf,
      kappa = median(kap_ess, na.rm = TRUE),
      kappa_mu = safe_ess(ch$evenness_log_mean),
      kappa_sigma = safe_ess(ch$evenness_log_sd),
      eps_neg = median(en_ess, na.rm = TRUE),
      eps_pos = median(ep_ess, na.rm = TRUE),
      e_i = median(ecoi_ess, na.rm = TRUE),
      llik = safe_ess(ch$llik_sample)
    )
  }, mc.cores = n_chains)
}

summarize_count_table <- function(arms) {
  metrics <- c("kappa", "kappa_mu", "kappa_sigma", "eps_neg", "eps_pos", "e_i", "llik")
  rows <- lapply(names(arms), function(nm) {
    res <- arms[[nm]]
    cpu <- mean(vapply(res, `[[`, numeric(1), "cpu_s"))
    ms <- mean(vapply(res, `[[`, numeric(1), "ms_per_sweep"))
    div <- mean(vapply(res, `[[`, numeric(1), "div_rate"))
    lf <- mean(vapply(res, `[[`, numeric(1), "mean_lf"))
    ess_per_s <- vapply(metrics, function(m) {
      mean(vapply(res, `[[`, numeric(1), m), na.rm = TRUE) / cpu
    }, numeric(1))
    raw_ess <- vapply(metrics, function(m) {
      mean(vapply(res, `[[`, numeric(1), m), na.rm = TRUE)
    }, numeric(1))
    list(
      summary = data.frame(
        mode = nm, cpu_s = cpu, ms_sweep = ms, div_pct = 100 * div,
        mean_lf = lf, t(as.data.frame(ess_per_s)),
        row.names = NULL, check.names = FALSE
      ),
      raw = data.frame(
        mode = nm, t(as.data.frame(raw_ess)),
        row.names = NULL, check.names = FALSE
      )
    )
  })
  list(
    ess_per_s = do.call(rbind, lapply(rows, `[[`, "summary")),
    raw_ess = do.call(rbind, lapply(rows, `[[`, "raw"))
  )
}

run_cotx_arm <- function(sim, sampler, extra_opts = list(), seed_base = 300L) {
  parallel::mclapply(seq_len(n_chains), function(cid) {
    opts <- c(
      list(
        data = sim, is_missing = sim$is_missing,
        co_transmission = TRUE, within_host_sampler = sampler,
        burnin = burnin, samples_per_chain = draws, thin = 1L,
        pt_chains = 1L, seed = seed_base + cid, verbose = FALSE
      ),
      extra_opts
    )
    tm <- system.time(fit <- do.call(moire::run_mcmc, opts))
    ch <- fit$chains[[1]]
    cpu_s <- as.numeric(tm[["user.self"]])
    ms_per_sweep <- 1000 * cpu_s / (burnin + draws)
    k_om <- length(ch$co_transmission_fraction)
    om_ess <- vapply(seq_len(k_om), function(k) {
      safe_ess(ch$co_transmission_fraction[[k]])
    }, numeric(1))
    ps <- ch$co_transmission_duplication
    psi_ess <- safe_ess(ps)
    op_ess <- vapply(seq_len(k_om), function(k) {
      safe_ess(ch$co_transmission_fraction[[k]] * ps)
    }, numeric(1))
    mc <- if (is.list(ch$mean_coi)) unlist(ch$mean_coi[[1]]) else ch$mean_coi
    diag <- ch$within_host_nuts_diagnostics
    div_rate <- if (!is.null(diag) && !is.null(diag$co_transmission)) {
      diag$co_transmission$divergence_rate
    } else {
      NA_real_
    }
    mean_lf <- if (!is.null(diag) && !is.null(diag$co_transmission)) {
      diag$co_transmission$mean_leapfrog_steps
    } else {
      NA_real_
    }
    list(
      cpu_s = cpu_s,
      ms_per_sweep = ms_per_sweep,
      div_rate = div_rate,
      mean_lf = mean_lf,
      omega_min = min(om_ess, na.rm = TRUE),
      omega_med = median(om_ess, na.rm = TRUE),
      psi = psi_ess,
      omega_psi = median(op_ess, na.rm = TRUE),
      mean_coi = safe_ess(mc),
      llik = safe_ess(ch$llik_sample)
    )
  }, mc.cores = n_chains)
}

summarize_cotx_table <- function(arms) {
  metrics <- c("omega_min", "omega_med", "psi", "omega_psi", "mean_coi", "llik")
  rows <- lapply(names(arms), function(nm) {
    res <- arms[[nm]]
    cpu <- mean(vapply(res, `[[`, numeric(1), "cpu_s"))
    ms <- mean(vapply(res, `[[`, numeric(1), "ms_per_sweep"))
    div <- mean(vapply(res, `[[`, numeric(1), "div_rate"))
    lf <- mean(vapply(res, `[[`, numeric(1), "mean_lf"))
    ess_per_s <- vapply(metrics, function(m) {
      v <- vapply(res, `[[`, numeric(1), m)
      if (all(is.na(v))) NA_real_ else mean(v, na.rm = TRUE) / cpu
    }, numeric(1))
    raw_ess <- vapply(metrics, function(m) {
      v <- vapply(res, `[[`, numeric(1), m)
      if (all(is.na(v))) NA_real_ else mean(v, na.rm = TRUE)
    }, numeric(1))
    list(
      summary = data.frame(
        mode = nm, cpu_s = cpu, ms_sweep = ms, div_pct = 100 * div,
        mean_lf = lf, t(as.data.frame(ess_per_s)),
        row.names = NULL, check.names = FALSE
      ),
      raw = data.frame(
        mode = nm, t(as.data.frame(raw_ess)),
        row.names = NULL, check.names = FALSE
      )
    )
  })
  list(
    ess_per_s = do.call(rbind, lapply(rows, `[[`, "summary")),
    raw_ess = do.call(rbind, lapply(rows, `[[`, "raw"))
  )
}

cat(sprintf("WS4 Benchmark: %d chains, burnin=%d, draws=%d\n\n",
            n_chains, burnin, draws))

cat("======================================================================\n")
cat("BLOCK 1A: Read-Count Cohort (default priors, N=60, L=40, A=8, kappa=0.5)\n")
cat("======================================================================\n")
set.seed(11)
sim_1a <- moire::simulate_data(
  coi_rate = 2.5, num_samples = 60L,
  locus_freq_alphas = replicate(40L, rep(1, 8L), simplify = FALSE),
  epsilon_pos = 0.01, epsilon_neg = 0.05,
  within_host_evenness = 0.5, read_depth = c(300, 2500),
  detection_floor = 0.01
)
b1a <- summarize_count_table(list(
  rw = run_count_arm(sim_1a, "rw", seed_base = 100L),
  nuts_3d = run_count_arm(sim_1a, "nuts", seed_base = 100L),
  nuts_4d = run_count_arm(sim_1a, "nuts_4d", seed_base = 100L)
))
cat("ESS / CPU-second:\n")
print(b1a$ess_per_s, digits = 3, row.names = FALSE)
cat("Raw ESS (mean across chains):\n")
print(b1a$raw_ess, digits = 3, row.names = FALSE)

cat("\n======================================================================\n")
cat("BLOCK 1B: Read-Count Cohort (weak error priors, low depth, kappa=0.3)\n")
cat("======================================================================\n")
set.seed(12)
sim_1b <- moire::simulate_data(
  coi_rate = 3.0, num_samples = 60L,
  locus_freq_alphas = replicate(40L, rep(1, 8L), simplify = FALSE),
  epsilon_pos = 0.02, epsilon_neg = 0.08,
  within_host_evenness = 0.3, read_depth = c(100, 500),
  detection_floor = 0.01
)
weak_err <- list(
  eps_pos_alpha = 1, eps_pos_beta = 1,
  eps_neg_alpha = 1, eps_neg_beta = 1
)
b1b <- summarize_count_table(list(
  rw = run_count_arm(sim_1b, "rw", extra_opts = weak_err, seed_base = 200L),
  nuts_3d = run_count_arm(sim_1b, "nuts", extra_opts = weak_err, seed_base = 200L),
  nuts_4d = run_count_arm(sim_1b, "nuts_4d", extra_opts = weak_err, seed_base = 200L)
))
cat("ESS / CPU-second:\n")
print(b1b$ess_per_s, digits = 3, row.names = FALSE)
cat("Raw ESS (mean across chains):\n")
print(b1b$raw_ess, digits = 3, row.names = FALSE)

cat("\n======================================================================\n")
cat("BLOCK 2A: Co-Transmission K=1 (N=80, L=40, A=8, omega=0.5, psi=1/3)\n")
cat("======================================================================\n")
set.seed(21)
sim_2a <- moire::simulate_data(
  coi_rate = 3.0, num_samples = 80L,
  locus_freq_alphas = replicate(40L, rep(1, 8L), simplify = FALSE),
  epsilon_pos = 0.01, epsilon_neg = 0.1,
  co_transmission_fraction = 0.5, co_transmission_duplication = 1 / 3
)
b2a <- summarize_cotx_table(list(
  rw = run_cotx_arm(sim_2a, "rw", seed_base = 300L),
  nuts = run_cotx_arm(sim_2a, "nuts", seed_base = 300L)
))
cat("ESS / CPU-second:\n")
print(b2a$ess_per_s, digits = 3, row.names = FALSE)
cat("Raw ESS (mean across chains):\n")
print(b2a$raw_ess, digits = 3, row.names = FALSE)

cat("\n======================================================================\n")
cat("BLOCK 2B: Co-Transmission K=3 Known Sites (N=120, L=40, A=8, omega=0.2/0.5/0.75)\n")
cat("======================================================================\n")
set.seed(22)
freqs_3 <- moire::simulate_f_model_freqs(
  num_loci = 40L, num_alleles = 8L, drift = 0.05, num_populations = 3L
)
s1 <- moire::simulate_data(
  coi_rate = 3.0, num_samples = 40L, allele_freqs = freqs_3[[1]],
  epsilon_pos = 0.01, epsilon_neg = 0.1,
  co_transmission_fraction = 0.2, co_transmission_duplication = 1 / 3,
  sample_ids = paste0("a", 1:40)
)
s2 <- moire::simulate_data(
  coi_rate = 3.0, num_samples = 40L, allele_freqs = freqs_3[[2]],
  epsilon_pos = 0.01, epsilon_neg = 0.1,
  co_transmission_fraction = 0.5, co_transmission_duplication = 1 / 3,
  sample_ids = paste0("b", 1:40)
)
s3 <- moire::simulate_data(
  coi_rate = 3.0, num_samples = 40L, allele_freqs = freqs_3[[3]],
  epsilon_pos = 0.01, epsilon_neg = 0.1,
  co_transmission_fraction = 0.75, co_transmission_duplication = 1 / 3,
  sample_ids = paste0("c", 1:40)
)
sim_2b <- moire::combine_simulated_data(moire::combine_simulated_data(s1, s2), s3)
site_labels <- rep(c("s1", "s2", "s3"), each = 40L)
b2b <- summarize_cotx_table(list(
  rw = run_cotx_arm(sim_2b, "rw",
                    extra_opts = list(population_labels = site_labels),
                    seed_base = 400L),
  nuts = run_cotx_arm(sim_2b, "nuts",
                      extra_opts = list(population_labels = site_labels),
                      seed_base = 400L)
))
cat("ESS / CPU-second:\n")
print(b2b$ess_per_s, digits = 3, row.names = FALSE)
cat("Raw ESS (mean across chains):\n")
print(b2b$raw_ess, digits = 3, row.names = FALSE)

cat("\n======================================================================\n")
cat("BLOCK 2C: Co-Transmission K=1, fixed_psi = TRUE\n")
cat("======================================================================\n")
b2c <- summarize_cotx_table(list(
  rw = run_cotx_arm(sim_2a, "rw", extra_opts = list(fixed_psi = TRUE), seed_base = 500L),
  nuts = run_cotx_arm(sim_2a, "nuts", extra_opts = list(fixed_psi = TRUE), seed_base = 500L)
))
cat("ESS / CPU-second:\n")
print(b2c$ess_per_s, digits = 3, row.names = FALSE)
cat("Raw ESS (mean across chains):\n")
print(b2c$raw_ess, digits = 3, row.names = FALSE)
