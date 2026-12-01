# Multi-chain ESS/CPU-second benchmark for read-count within-host NUTS
# (within_host_sampler = "nuts" vs "rw", ADR-0024).
#
# Run against an optimized build (`R CMD INSTALL --preclean -l <lib> .`):
#   Rscript data-raw/profiling/within_host_nuts_bench.R <lib>
#
# Reports per-sample min / p10 / median ESS/CPU-s for within-host evenness
# (kappa), false-negative rate (eps_neg), false-positive rate (eps_pos), and
# COI (over samples with positive posterior COI variance), plus cohort-level
# kappa_mu, kappa_sigma, llik, mean_coi, update_samples acceptance rate
# (full_sample_accept), and adapted eps_pos_var / eps_neg_var medians across:
#   1. Default priors (N=60, L=40, A=8, kappa=0.5, depth 300..2500) x 3 replicates
#   2. Weak error priors & low depth (Beta(1,1), kappa=0.3, depth 100..500) x 3 replicates
#   3. Parallel tempering (pt_chains = 4, N=60, L=40, A=8, kappa=0.5)
#   4. 150-locus panel (N=60, L=150, A=8, kappa=0.5, depth 300..2500)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) {
  stop("usage: Rscript data-raw/profiling/within_host_nuts_bench.R <lib>")
}
lib <- args[1]
suppressMessages(library(moire, lib.loc = lib))

n_chains <- as.integer(Sys.getenv("BENCH_CHAINS", "4"))
burnin <- as.integer(Sys.getenv("BENCH_BURNIN", "600"))
draws <- as.integer(Sys.getenv("BENCH_DRAWS", "1200"))

# Geyer initial positive sequence ESS on a single chain trace.
chain_ess <- function(x) {
  x <- as.numeric(x)
  n <- length(x)
  if (n < 4L || !all(is.finite(x)) || stats::var(x) == 0) {
    return(0)
  }
  max_lag <- min(n - 2L, 400L)
  ac <- stats::acf(x, lag.max = max_lag, plot = FALSE)$acf[-1]
  tau <- 1.0
  k <- 1L
  while (k + 1L <= length(ac)) {
    pair <- ac[k] + ac[k + 1L]
    if (!is.finite(pair) || pair <= 0) break
    tau <- tau + 2.0 * pair
    k <- k + 2L
  }
  n / max(1.0, tau)
}

pooled_ess <- function(chain_traces) {
  sum(vapply(chain_traces, chain_ess, numeric(1)))
}

sample_ess_vec <- function(chains, field) {
  n_samp <- length(chains[[1]][[field]])
  vapply(seq_len(n_samp), function(s) {
    pooled_ess(lapply(chains, function(ch) ch[[field]][[s]]))
  }, numeric(1))
}

run_one_arm <- function(sim, sampler_mode, extra_args = list(), seed = 100L) {
  is_pt <- !is.null(extra_args$pt_chains) && extra_args$pt_chains > 1L
  workers <- if (is_pt) min(2L, n_chains) else min(4L, n_chains)
  one_chain <- function(cidx) {
    call_list <- c(
      list(
        data = sim,
        is_missing = sim$is_missing,
        count_observation = TRUE,
        within_host_sampler = sampler_mode,
        burnin = burnin,
        samples_per_chain = draws,
        pt_chains = 1,
        pt_num_threads = 1,
        seed = seed + cidx * 17L,
        verbose = FALSE
      ),
      extra_args
    )
    call_list <- call_list[!duplicated(names(call_list), fromLast = TRUE)]
    t0 <- proc.time()
    fit <- do.call(moire::run_mcmc, call_list)
    t1 <- proc.time()
    cpu_s <- (t1 - t0)[["user.self"]] + (t1 - t0)[["sys.self"]]
    list(chain = fit$chains[[1]], cpu_s = cpu_s)
  }
  res_list <- parallel::mclapply(seq_len(n_chains), one_chain, mc.cores = workers)
  chains <- lapply(res_list, `[[`, "chain")
  cpu_total <- sum(vapply(res_list, `[[`, numeric(1), "cpu_s"))
  sweeps_total <- n_chains * (burnin + draws)
  ms_per_sweep <- 1000 * cpu_total / sweeps_total

  ess_kappa <- sample_ess_vec(chains, "within_host_evenness")
  ess_en <- sample_ess_vec(chains, "eps_neg")
  ess_ep <- sample_ess_vec(chains, "eps_pos")
  ess_coi_all <- sample_ess_vec(chains, "coi")
  # Exclude degenerate monoclonal samples with constant posterior COI across
  # every chain (zero variance, undefined ESS) so min/p10 reflect mixing.
  coi_var <- vapply(seq_along(ess_coi_all), function(s) {
    any(vapply(chains, function(ch) stats::var(as.numeric(ch$coi[[s]])) > 0, logical(1)))
  }, logical(1))
  ess_coi <- if (any(coi_var)) ess_coi_all[coi_var] else ess_coi_all

  ess_kmu <- pooled_ess(lapply(chains, `[[`, "evenness_log_mean"))
  ess_ksd <- pooled_ess(lapply(chains, `[[`, "evenness_log_sd"))
  ess_llik <- pooled_ess(lapply(chains, `[[`, "llik_sample"))
  ess_mcoi <- pooled_ess(lapply(chains, `[[`, "mean_coi"))

  # Cold-chain update_samples acceptance rate and adapted error-rate proposal SDs.
  full_acc_vec <- unlist(lapply(chains, function(ch) {
    ch$acceptance_rates[[1]]$full_sample_accept / (burnin + draws)
  }))
  ep_var_med <- stats::median(unlist(lapply(chains, function(ch) {
    ch$sampling_variances[[1]]$eps_pos_var
  })))
  en_var_med <- stats::median(unlist(lapply(chains, function(ch) {
    ch$sampling_variances[[1]]$eps_neg_var
  })))

  div_rate <- NA_real_
  mean_lf <- NA_real_
  max_depth <- NA_real_
  infeas <- NA_real_
  if (sampler_mode == "nuts") {
    att <- sum(vapply(chains, function(ch) ch$within_host_nuts_diagnostics$count_sample$attempts, numeric(1)))
    divs <- sum(vapply(chains, function(ch) ch$within_host_nuts_diagnostics$count_sample$divergences, numeric(1)))
    lf <- sum(vapply(chains, function(ch) {
      d <- ch$within_host_nuts_diagnostics$count_sample
      d$mean_leapfrog_steps * d$attempts
    }, numeric(1)))
    max_depth <- sum(vapply(chains, function(ch) ch$within_host_nuts_diagnostics$count_sample$max_depth_hits, numeric(1)))
    infeas <- sum(vapply(chains, function(ch) ch$within_host_nuts_diagnostics$count_sample$infeasible_starts, numeric(1)))
    div_rate <- if (att > 0) 100 * divs / att else 0
    mean_lf <- if (att > 0) lf / att else 0
  }

  q_rate <- function(v) {
    c(min = min(v), p10 = unname(stats::quantile(v, 0.10)), med = stats::median(v)) / cpu_total
  }

  list(
    sampler = sampler_mode,
    cpu_s = cpu_total,
    ms_per_sweep = ms_per_sweep,
    div_pct = div_rate,
    mean_lf = mean_lf,
    max_depth_hits = max_depth,
    infeasible = infeas,
    kappa = q_rate(ess_kappa),
    eps_neg = q_rate(ess_en),
    eps_pos = q_rate(ess_ep),
    coi = q_rate(ess_coi),
    coi_n_var = sum(coi_var),
    coi_n_tot = length(coi_var),
    full_sample_accept_mean = mean(full_acc_vec),
    full_sample_accept_med = stats::median(full_acc_vec),
    eps_pos_var_med = ep_var_med,
    eps_neg_var_med = en_var_med,
    kappa_mu = ess_kmu / cpu_total,
    kappa_sigma = ess_ksd / cpu_total,
    llik = ess_llik / cpu_total,
    mean_coi = ess_mcoi / cpu_total
  )
}

format_row <- function(r) {
  sprintf(
    "%-4s | %5.1fs (%5.2f ms/sw) | div=%6.4f%% lf=%4.2f md=%4.0f inf=%1.0f | k=%5.2f/%5.2f/%5.2f | en=%5.2f/%5.2f/%5.2f | ep=%5.2f/%5.2f/%5.2f | coi(%2d/%2d)=%5.2f/%5.2f/%5.2f | us_acc=%.4f(epv=%.2f,env=%.2f) | kmu=%5.2f ksd=%5.2f llik=%5.2f mcoi=%5.2f",
    r$sampler, r$cpu_s, r$ms_per_sweep,
    ifelse(is.na(r$div_pct), 0, r$div_pct),
    ifelse(is.na(r$mean_lf), 0, r$mean_lf),
    ifelse(is.na(r$max_depth_hits), 0, r$max_depth_hits),
    ifelse(is.na(r$infeasible), 0, r$infeasible),
    r$kappa["min"], r$kappa["p10"], r$kappa["med"],
    r$eps_neg["min"], r$eps_neg["p10"], r$eps_neg["med"],
    r$eps_pos["min"], r$eps_pos["p10"], r$eps_pos["med"],
    r$coi_n_var, r$coi_n_tot, r$coi["min"], r$coi["p10"], r$coi["med"],
    r$full_sample_accept_mean, r$eps_pos_var_med, r$eps_neg_var_med,
    r$kappa_mu, r$kappa_sigma, r$llik, r$mean_coi
  )
}

summarize_replicates <- function(title, rw_list, nuts_list) {
  cat(sprintf("\n=== %s (%d replicates, %d chains x %d burn + %d draws) ===\n",
              title, length(rw_list), n_chains, burnin, draws))
  for (i in seq_along(rw_list)) {
    cat(sprintf("  rep %d: %s\n", i, format_row(rw_list[[i]])))
    cat(sprintf("  rep %d: %s\n", i, format_row(nuts_list[[i]])))
  }
  ratio_tbl <- function(extract_fn, name) {
    rv <- vapply(rw_list, extract_fn, numeric(1))
    nv <- vapply(nuts_list, extract_fn, numeric(1))
    rat <- nv / pmax(rv, 1e-12)
    data.frame(
      metric = name,
      rw_mean = mean(rv),
      nuts_mean = mean(nv),
      speedup_mean = mean(rat),
      speedup_min = min(rat),
      speedup_max = max(rat),
      stringsAsFactors = FALSE
    )
  }
  tbl <- rbind(
    ratio_tbl(function(r) r$kappa["min"], "kappa_min"),
    ratio_tbl(function(r) r$kappa["p10"], "kappa_p10"),
    ratio_tbl(function(r) r$kappa["med"], "kappa_med"),
    ratio_tbl(function(r) r$eps_neg["min"], "eps_neg_min"),
    ratio_tbl(function(r) r$eps_neg["p10"], "eps_neg_p10"),
    ratio_tbl(function(r) r$eps_neg["med"], "eps_neg_med"),
    ratio_tbl(function(r) r$eps_pos["min"], "eps_pos_min"),
    ratio_tbl(function(r) r$eps_pos["p10"], "eps_pos_p10"),
    ratio_tbl(function(r) r$eps_pos["med"], "eps_pos_med"),
    ratio_tbl(function(r) r$coi["min"], "coi_min"),
    ratio_tbl(function(r) r$coi["p10"], "coi_p10"),
    ratio_tbl(function(r) r$coi["med"], "coi_med"),
    ratio_tbl(function(r) r$full_sample_accept_mean, "update_samples_acc"),
    ratio_tbl(function(r) r$kappa_mu, "kappa_mu"),
    ratio_tbl(function(r) r$kappa_sigma, "kappa_sigma"),
    ratio_tbl(function(r) r$llik, "llik"),
    ratio_tbl(function(r) r$mean_coi, "mean_coi")
  )
  cat("\n  Summary ESS/CPU-s (and update_samples_acc) & ratio (NUTS / RW):\n")
  print(tbl, digits = 3, row.names = FALSE)
  flush.console()
}

make_sim <- function(seed, n = 60L, loci = 40L, alleles = 8L,
                     kappa = 0.5, depth = c(300, 2500)) {
  set.seed(seed)
  moire::simulate_data(
    coi_rate = 3.0, num_samples = n,
    locus_freq_alphas = replicate(loci, rep(1, alleles), simplify = FALSE),
    epsilon_pos = 0.015, epsilon_neg = 0.08,
    within_host_evenness = kappa, read_depth = depth,
    detection_floor = 0.01
  )
}

suite <- Sys.getenv("BENCH_SUITE", "all")
run_suite <- function(id) suite == "all" || suite == id

# 1. Default priors x 3 replicates
if (run_suite("1a")) {
  rw_1a <- nuts_1a <- vector("list", 3L)
  for (rep_i in 1:3) {
    sim <- make_sim(1000L + rep_i)
    rw_1a[[rep_i]] <- run_one_arm(sim, "rw", seed = 100L * rep_i)
    nuts_1a[[rep_i]] <- run_one_arm(sim, "nuts", seed = 100L * rep_i)
  }
  summarize_replicates("Suite 1A: Default priors (N=60, L=40, kappa=0.5, depth 300..2500)", rw_1a, nuts_1a)
}

# 2. Weak Beta(1,1) error priors & low depth x 3 replicates
if (run_suite("1b")) {
  weak_opts <- list(eps_pos_alpha = 1, eps_pos_beta = 1,
                    eps_neg_alpha = 1, eps_neg_beta = 1)
  rw_1b <- nuts_1b <- vector("list", 3L)
  for (rep_i in 1:3) {
    sim <- make_sim(2000L + rep_i, kappa = 0.3, depth = c(100, 500))
    rw_1b[[rep_i]] <- run_one_arm(sim, "rw", extra_args = weak_opts, seed = 200L * rep_i)
    nuts_1b[[rep_i]] <- run_one_arm(sim, "nuts", extra_args = weak_opts, seed = 200L * rep_i)
  }
  summarize_replicates("Suite 1B: Weak Beta(1,1) priors, low depth (N=60, L=40, kappa=0.3, depth 100..500)", rw_1b, nuts_1b)
}

# 3. Parallel tempering (pt_chains = 4)
if (run_suite("1c")) {
  sim_pt <- make_sim(3001L)
  rw_pt <- run_one_arm(sim_pt, "rw", extra_args = list(pt_chains = 4L), seed = 301L)
  nuts_pt <- run_one_arm(sim_pt, "nuts", extra_args = list(pt_chains = 4L), seed = 301L)
  summarize_replicates("Suite 1C: Parallel tempering (pt_chains=4, N=60, L=40, kappa=0.5)", list(rw_pt), list(nuts_pt))
}

# 4. 150-locus panel
if (run_suite("1d")) {
  sim_150 <- make_sim(4001L, n = 60L, loci = 150L, alleles = 8L, kappa = 0.5, depth = c(300, 2500))
  rw_150 <- run_one_arm(sim_150, "rw", seed = 401L)
  nuts_150 <- run_one_arm(sim_150, "nuts", seed = 401L)
  summarize_replicates("Suite 1D: 150-locus panel (N=60, L=150, kappa=0.5, depth 300..2500)", list(rw_150), list(nuts_150))
}
