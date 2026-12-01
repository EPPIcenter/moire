# Validation suite for read-count within-host dense-mass NUTS (ADR-0024):
#   1. Exact with-data successive-conditional Geweke check (START = exact prior
#      draw, temp = 1, redrawing observed calls and read counts every sweep)
#      with detection_reads = 0, detection_floor = 0.005, depth = 2000 so
#      tau * D = 10 and the Dirichlet-Multinomial clearing-floor likelihood is
#      exact to <1e-3 with zero measurable tilt on every coordinate.
#      Asserts |z_prior| < 3.5 on every monitored coordinate.
#   2. Planted-error sensitivity arm (drop_logit_jacobian = TRUE on
#      within_host_geweke_probe, intentionally omitting the logit Jacobian on
#      eps_neg). Asserts |z_eps_neg| > 10.
#   3. Fixed-data posterior parity check at detection_reads = 20
#      (detection_floor = 0.01) running long independent "rw" and "nuts" chains
#      on identical simulated read-count data so the production clearing-floor
#      truncation path is also gated. Asserts |z| < 3.5 across all cohort and
#      per-sample parameters (coi, eps_pos, eps_neg, log_kappa, kappa_mu,
#      kappa_sigma, mean_coi, llik).
#
# Run against an optimized build (`R CMD INSTALL --preclean -l <lib> .`):
#   Rscript data-raw/count_vs_binary/geweke_within_host_nuts.R <lib>
#
# Environment variables:
#   GEWEKE_CHAINS         independent Geweke chains (default 64)
#   GEWEKE_SWEEPS         sampling sweeps per Geweke chain (default 6000)
#   GEWEKE_BURN           burn-in sweeps per Geweke chain (default 400)
#   GEWEKE_THIN           recording interval (default 2)
#   GEWEKE_PLANTED_CHAINS chains for planted-error arm (default 16)
#   GEWEKE_PLANTED_SWEEPS sweeps for planted-error arm (default 3000)
#   GEWEKE_PARITY_CHAINS  chains per arm for fixed-data parity (default 16)
#   GEWEKE_PARITY_DRAWS   draws per chain for fixed-data parity (default 3000)
#   GEWEKE_CORES          parallel workers (default min(8, detectCores()))
#   GEWEKE_RUN_RW         also run "rw" Geweke arm (default 1)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) {
  stop("usage: Rscript data-raw/count_vs_binary/geweke_within_host_nuts.R <lib>")
}
lib <- args[1]
suppressMessages(library(moire, lib.loc = lib))

n_chains <- as.integer(Sys.getenv("GEWEKE_CHAINS", "64"))
n_sweeps <- as.integer(Sys.getenv("GEWEKE_SWEEPS", "6000"))
n_burn <- as.integer(Sys.getenv("GEWEKE_BURN", "400"))
n_thin <- as.integer(Sys.getenv("GEWEKE_THIN", "2"))
n_planted_chains <- as.integer(Sys.getenv("GEWEKE_PLANTED_CHAINS", "16"))
n_planted_sweeps <- as.integer(Sys.getenv("GEWEKE_PLANTED_SWEEPS", "3000"))
n_parity_chains <- as.integer(Sys.getenv("GEWEKE_PARITY_CHAINS", "16"))
n_parity_draws <- as.integer(Sys.getenv("GEWEKE_PARITY_DRAWS", "3000"))
n_cores <- as.integer(Sys.getenv("GEWEKE_CORES",
                                 as.character(min(8L, parallel::detectCores()))))
run_rw <- as.integer(Sys.getenv("GEWEKE_RUN_RW", "1")) != 0L

cat(sprintf("Config: geweke=%dx%d (burn=%d, thin=%d) planted=%dx%d parity=%dx%d cores=%d\n",
            n_chains, n_sweeps, n_burn, n_thin,
            n_planted_chains, n_planted_sweeps,
            n_parity_chains, n_parity_draws, n_cores))

# Exact prior draw matching MOIRE's read-count model (K=1, related strains).
draw_count_start <- function(n_samples, n_loci, n_alleles, max_coi,
                             mean_coi_shape, mean_coi_scale,
                             r_alpha, r_beta,
                             eps_pos_alpha, eps_pos_beta,
                             eps_neg_alpha, eps_neg_beta,
                             kappa_mu_mean, kappa_mu_sd,
                             kappa_sigma_shape, kappa_sigma_scale) {
  lam <- stats::rgamma(1L, shape = mean_coi_shape, scale = mean_coi_scale)
  m_vals <- seq_len(max_coi)
  m_probs <- stats::dpois(m_vals, lam)
  m_probs <- m_probs / sum(m_probs)
  coi <- sample(m_vals, n_samples, replace = TRUE, prob = m_probs)
  r <- stats::rbeta(n_samples, r_alpha, r_beta)
  eps_pos <- stats::rbeta(n_samples, eps_pos_alpha, eps_pos_beta)
  eps_neg <- stats::rbeta(n_samples, eps_neg_alpha, eps_neg_beta)

  kappa_mu <- stats::rnorm(1L, kappa_mu_mean, kappa_mu_sd)
  kappa_var <- 1 / stats::rgamma(1L, shape = kappa_sigma_shape,
                                 rate = kappa_sigma_scale)
  kappa_sigma <- sqrt(kappa_var)
  kappa <- exp(stats::rnorm(n_samples, kappa_mu, kappa_sigma))
  kappa <- pmin(pmax(kappa, 1e-5), 1e5)

  freqs <- replicate(n_loci, {
    g <- stats::rgamma(n_alleles, 1)
    g / sum(g)
  }, simplify = FALSE)

  latent <- lapply(seq_len(n_samples), function(i) {
    lapply(seq_len(n_loci), function(l) {
      d <- 1L + stats::rbinom(1L, coi[i] - 1L, 1 - r[i])
      sort(unique(sample.int(n_alleles, d, replace = TRUE, prob = freqs[[l]])) - 1L)
    })
  })

  list(
    coi = as.integer(coi),
    r = as.numeric(r),
    eps_pos = as.numeric(eps_pos),
    eps_neg = as.numeric(eps_neg),
    freqs = freqs,
    latent = latent,
    coi_rate = as.numeric(lam),
    kappa_mu = as.numeric(kappa_mu),
    kappa_sigma = as.numeric(kappa_sigma),
    kappa = as.numeric(kappa)
  )
}

# Exact analytical prior means for the Geweke targets.
# Regime: detection_reads = 0, detection_floor = 0.005, depth = 2000 (tau * D = 10),
# kappa ~ exp(N(0.7, 0.35^2)) (~2.0) so P(all pi >= tau) / prod P(pi_j >= tau)
# agrees with 1.0 to <1e-3 and discrete y_fp = 0 underflow never occurs.
n_samples <- 12L
n_loci <- 8L
n_alleles <- 4L
max_coi <- 12L
mean_coi_shape <- 2.0
mean_coi_scale <- 1.0
r_alpha <- 1.0
r_beta <- 3.0
eps_pos_alpha <- 2.0
eps_pos_beta <- 48.0
eps_neg_alpha <- 2.0
eps_neg_beta <- 8.0
kappa_mu_mean <- 0.7
kappa_mu_sd <- 0.35
kappa_sigma_shape <- 6.0
kappa_sigma_scale <- 0.30
geweke_depth <- 2000
geweke_floor <- 0.005

exact_kappa_sigma <- sqrt(kappa_sigma_scale) *
  exp(lgamma(kappa_sigma_shape - 0.5) - lgamma(kappa_sigma_shape))

exact_targets <- c(
  mean_coi = mean_coi_shape * mean_coi_scale,
  mean_eps_pos = eps_pos_alpha / (eps_pos_alpha + eps_pos_beta),
  mean_eps_neg = eps_neg_alpha / (eps_neg_alpha + eps_neg_beta),
  kappa_mu = kappa_mu_mean,
  kappa_sigma = exact_kappa_sigma,
  mean_log_kappa = kappa_mu_mean
)

set.seed(101L)
template <- moire::simulate_data(
  coi_rate = 2.0, num_samples = n_samples,
  locus_freq_alphas = replicate(n_loci, rep(1, n_alleles), simplify = FALSE),
  epsilon_pos = 0.04, epsilon_neg = 0.1,
  within_host_evenness = 2.0,
  read_depth = c(geweke_depth, geweke_depth),
  detection_floor = geweke_floor,
  detection_reads = 0
)
template$is_missing[] <- FALSE
template$detection_floor <- list(min_fraction = geweke_floor, min_reads = 0)
for (l in seq_len(n_loci)) {
  for (i in seq_len(n_samples)) {
    template$read_counts[[l]][[i]] <- c(geweke_depth, rep(0, n_alleles - 1L))
    template$data[[l]][[i]] <- c(1L, rep(0L, n_alleles - 1L))
    template$depth[l, i] <- geweke_depth
  }
}

run_geweke_arm <- function(sampler_mode, chains = n_chains, sweeps = n_sweeps,
                           drop_logit_jacobian = FALSE, seed_offset = 0L) {
  run_one <- function(cid) {
    set.seed(10000L + seed_offset + cid)
    start <- draw_count_start(
      n_samples, n_loci, n_alleles, max_coi,
      mean_coi_shape, mean_coi_scale,
      r_alpha, r_beta,
      eps_pos_alpha, eps_pos_beta,
      eps_neg_alpha, eps_neg_beta,
      kappa_mu_mean, kappa_mu_sd,
      kappa_sigma_shape, kappa_sigma_scale
    )
    resolved <- moire:::resolve_mcmc_args(
      template,
      is_missing = template$is_missing,
      count_observation = TRUE,
      within_host_sampler = sampler_mode,
      detection_reads = 0,
      max_coi = max_coi,
      mean_coi_shape = mean_coi_shape,
      mean_coi_scale = mean_coi_scale,
      r_alpha = r_alpha,
      r_beta = r_beta,
      eps_pos_alpha = eps_pos_alpha,
      eps_pos_beta = eps_pos_beta,
      eps_neg_alpha = eps_neg_alpha,
      eps_neg_beta = eps_neg_beta,
      kappa_mu_mean = kappa_mu_mean,
      kappa_mu_sd = kappa_mu_sd,
      kappa_sigma_shape = kappa_sigma_shape,
      kappa_sigma_scale = kappa_sigma_scale,
      burnin = n_burn,
      samples_per_chain = sweeps,
      thin = n_thin,
      pt_chains = 1,
      seed = 20000L + seed_offset + cid,
      verbose = FALSE
    )
    cargs <- moire:::chain_args(resolved, 1L)
    res <- moire:::within_host_geweke_probe(
      cargs, burn = n_burn, sweeps = sweeps, thin = n_thin,
      start = start, redraw_obs = TRUE,
      drop_logit_jacobian = drop_logit_jacobian
    )
    c(
      vapply(names(exact_targets), function(nm) mean(res[[nm]]), numeric(1)),
      nuts_divergences = res$nuts_divergences,
      nuts_attempts = res$nuts_attempts,
      nuts_infeasible_starts = res$nuts_infeasible_starts
    )
  }
  mat <- do.call(rbind, parallel::mclapply(seq_len(chains), run_one,
                                           mc.cores = n_cores))
  as.data.frame(mat)
}

summarize_arm <- function(df, label, chains, sweeps) {
  rows <- lapply(names(exact_targets), function(nm) {
    vals <- df[[nm]]
    m <- mean(vals)
    se <- stats::sd(vals) / sqrt(length(vals))
    target <- unname(exact_targets[nm])
    z <- (m - target) / se
    data.frame(
      param = nm,
      mean = m,
      se = se,
      prior = target,
      z_prior = z,
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  cat(sprintf("\n=== With-Data Successive-Conditional Geweke (%s, temp=1, %d chains x %d sweeps) ===\n",
              label, chains, sweeps))
  print(out, digits = 4, row.names = FALSE)
  if (grepl("^nuts", label)) {
    divs <- sum(df$nuts_divergences)
    att <- sum(df$nuts_attempts)
    inf <- sum(df$nuts_infeasible_starts)
    cat(sprintf("NUTS divergences: %d / %d (%.4f%%) | infeasible starts: %d\n",
                divs, att, 100 * divs / max(1, att), inf))
  }
  out
}

# ---------------------------------------------------------------------------
# Part 1: Clean exact with-data Geweke (detection_reads = 0, temp = 1)
# ---------------------------------------------------------------------------
t0 <- proc.time()
df_nuts <- run_geweke_arm("nuts")
t1 <- proc.time()
cat(sprintf("NUTS Geweke wall time: %.1fs\n", (t1 - t0)[["elapsed"]]))
tbl_nuts <- summarize_arm(df_nuts, "nuts", n_chains, n_sweeps)

if (any(abs(tbl_nuts$z_prior) >= 3.5)) {
  stop("FAIL: clean NUTS Geweke exceeded |z| < 3.5 threshold: max |z| = ",
       sprintf("%.2f", max(abs(tbl_nuts$z_prior))))
}
if (sum(df_nuts$nuts_infeasible_starts) != 0) {
  stop("FAIL: non-zero infeasible starts in clean NUTS Geweke")
}
cat(sprintf("PASS [Part 1, NUTS]: max |z_prior| = %.2f < 3.5 across all %d coordinates\n",
            max(abs(tbl_nuts$z_prior)), nrow(tbl_nuts)))

if (run_rw) {
  t2 <- proc.time()
  df_rw <- run_geweke_arm("rw")
  t3 <- proc.time()
  cat(sprintf("\nRW Geweke wall time: %.1fs\n", (t3 - t2)[["elapsed"]]))
  tbl_rw <- summarize_arm(df_rw, "rw", n_chains, n_sweeps)

  cmp <- data.frame(
    param = names(exact_targets),
    rw_mean = tbl_rw$mean,
    nuts_mean = tbl_nuts$mean,
    diff = tbl_nuts$mean - tbl_rw$mean,
    se_diff = sqrt(tbl_rw$se^2 + tbl_nuts$se^2),
    z_nuts_vs_rw = (tbl_nuts$mean - tbl_rw$mean) / sqrt(tbl_rw$se^2 + tbl_nuts$se^2),
    stringsAsFactors = FALSE
  )
  cat("\n=== Paired Geweke Arm Comparison (NUTS vs RW) ===\n")
  print(cmp, digits = 4, row.names = FALSE)
  if (any(abs(tbl_rw$z_prior) >= 3.5)) {
    stop("FAIL: clean RW Geweke exceeded |z| < 3.5 threshold: max |z| = ",
         sprintf("%.2f", max(abs(tbl_rw$z_prior))))
  }
  if (any(abs(cmp$z_nuts_vs_rw) >= 3.5)) {
    stop("FAIL: NUTS vs RW Geweke arm comparison exceeded |z| < 3.5: max |z| = ",
         sprintf("%.2f", max(abs(cmp$z_nuts_vs_rw))))
  }
  cat(sprintf("PASS [Part 1, RW & parity]: max |z_rw| = %.2f, max |z_nuts_vs_rw| = %.2f < 3.5\n",
              max(abs(tbl_rw$z_prior)), max(abs(cmp$z_nuts_vs_rw))))
}

# ---------------------------------------------------------------------------
# Part 2: Planted-error sensitivity arm (drop logit Jacobian on eps_neg)
# ---------------------------------------------------------------------------
tp0 <- proc.time()
df_planted <- run_geweke_arm("nuts", chains = n_planted_chains,
                             sweeps = n_planted_sweeps,
                             drop_logit_jacobian = TRUE, seed_offset = 50000L)
tp1 <- proc.time()
cat(sprintf("\nPlanted-error Geweke wall time: %.1fs\n", (tp1 - tp0)[["elapsed"]]))
tbl_planted <- summarize_arm(df_planted, "nuts (planted: missing eps_neg logit Jacobian)",
                             n_planted_chains, n_planted_sweeps)
z_planted_en <- tbl_planted$z_prior[tbl_planted$param == "mean_eps_neg"]
if (abs(z_planted_en) <= 10) {
  stop("FAIL: planted-error arm did not strongly reject missing Jacobian: z_eps_neg = ",
       sprintf("%.2f", z_planted_en))
}
cat(sprintf("PASS [Part 2, planted error]: z_eps_neg = %+.2f (|z| > 10)\n", z_planted_en))

# ---------------------------------------------------------------------------
# Part 3: Fixed-data posterior parity at detection_reads = 20 (RW vs NUTS)
# ---------------------------------------------------------------------------
set.seed(777L)
parity_n <- 16L
parity_loci <- 12L
parity_alleles <- 6L
parity_sim <- moire::simulate_data(
  coi_rate = 2.5, num_samples = parity_n,
  locus_freq_alphas = replicate(parity_loci, rep(1, parity_alleles), simplify = FALSE),
  epsilon_pos = 0.02, epsilon_neg = 0.08,
  within_host_evenness = 0.6,
  read_depth = c(200, 1500),
  detection_floor = 0.01,
  detection_reads = 20
)

run_parity_arm <- function(mode) {
  run_one <- function(cid) {
    fit <- moire::run_mcmc(
      parity_sim,
      is_missing = parity_sim$is_missing,
      count_observation = TRUE,
      within_host_sampler = mode,
      detection_reads = 20,
      burnin = 600L,
      samples_per_chain = n_parity_draws,
      thin = 2L,
      pt_chains = 1L,
      seed = 40000L + cid * 13L,
      verbose = FALSE
    )
    ch <- fit$chains[[1]]
    coi_m <- vapply(ch$coi, mean, numeric(1))
    ep_m <- vapply(ch$eps_pos, mean, numeric(1))
    en_m <- vapply(ch$eps_neg, mean, numeric(1))
    lk_m <- vapply(ch$within_host_evenness, function(v) mean(log(v)), numeric(1))
    list(
      cohort = c(
        mean_coi = mean(ch$mean_coi),
        kappa_mu = mean(ch$evenness_log_mean),
        kappa_sigma = mean(ch$evenness_log_sd),
        llik = mean(ch$llik_sample),
        mean_eps_pos = mean(ep_m),
        mean_eps_neg = mean(en_m),
        mean_log_kappa = mean(lk_m)
      ),
      sample = c(
        stats::setNames(coi_m, sprintf("coi[%02d]", seq_len(parity_n))),
        stats::setNames(ep_m, sprintf("eps_pos[%02d]", seq_len(parity_n))),
        stats::setNames(en_m, sprintf("eps_neg[%02d]", seq_len(parity_n))),
        stats::setNames(lk_m, sprintf("log_kappa[%02d]", seq_len(parity_n)))
      )
    )
  }
  res <- parallel::mclapply(seq_len(n_parity_chains), run_one, mc.cores = n_cores)
  list(
    cohort = do.call(rbind, lapply(res, `[[`, "cohort")),
    sample = do.call(rbind, lapply(res, `[[`, "sample"))
  )
}

parity_table <- function(rw_mat, nuts_mat) {
  nms <- colnames(rw_mat)
  rw_m <- colMeans(rw_mat)
  nuts_m <- colMeans(nuts_mat)
  rw_se <- apply(rw_mat, 2, stats::sd) / sqrt(nrow(rw_mat))
  nuts_se <- apply(nuts_mat, 2, stats::sd) / sqrt(nrow(nuts_mat))
  se_diff <- sqrt(rw_se^2 + nuts_se^2)
  z <- ifelse(se_diff > 0, (nuts_m - rw_m) / se_diff, 0)
  data.frame(
    param = nms,
    rw_mean = unname(rw_m),
    nuts_mean = unname(nuts_m),
    diff = unname(nuts_m - rw_m),
    se_diff = unname(se_diff),
    z = unname(z),
    stringsAsFactors = FALSE
  )
}

tq0 <- proc.time()
par_rw <- run_parity_arm("rw")
par_nuts <- run_parity_arm("nuts")
tq1 <- proc.time()
cat(sprintf("\nFixed-data posterior parity wall time: %.1fs\n", (tq1 - tq0)[["elapsed"]]))

cohort_tbl <- parity_table(par_rw$cohort, par_nuts$cohort)
sample_tbl <- parity_table(par_rw$sample, par_nuts$sample)

cat(sprintf("\n=== Fixed-Data Posterior Parity (detection_reads=20, %d chains x %d draws) ===\n",
            n_parity_chains, n_parity_draws))
print(cohort_tbl, digits = 4, row.names = FALSE)

cat("\nPer-sample posterior parity summary (max |z| by quantity across N=", parity_n, "):\n", sep = "")
for (prefix in c("coi", "eps_pos", "eps_neg", "log_kappa")) {
  sub <- sample_tbl[startsWith(sample_tbl$param, paste0(prefix, "[")), ]
  idx <- which.max(abs(sub$z))
  cat(sprintf("  %-10s: max |z| = %.2f (%s: rw=%.4f nuts=%.4f se=%.4f) | median |z| = %.2f\n",
              prefix, abs(sub$z[idx]), sub$param[idx],
              sub$rw_mean[idx], sub$nuts_mean[idx], sub$se_diff[idx],
              stats::median(abs(sub$z))))
}

if (any(abs(cohort_tbl$z) >= 3.5)) {
  stop("FAIL: fixed-data cohort posterior parity exceeded |z| < 3.5: max |z| = ",
       sprintf("%.2f", max(abs(cohort_tbl$z))))
}
if (any(abs(sample_tbl$z) >= 4.0)) {
  worst <- sample_tbl[which.max(abs(sample_tbl$z)), ]
  stop("FAIL: fixed-data per-sample posterior parity exceeded |z| < 4.0: ",
       worst$param, " z = ", sprintf("%.2f", worst$z))
}
cat(sprintf("PASS [Part 3, fixed-data parity]: max |z_cohort| = %.2f < 3.5, max |z_sample| = %.2f < 4.0\n",
            max(abs(cohort_tbl$z)), max(abs(sample_tbl$z))))
cat("\nALL GEWEKE & POSTERIOR PARITY GATES PASSED.\n")
