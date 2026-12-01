# With-data successive-conditional Geweke check (START=exact, temp=1,
# redrawing observed calls and read counts every sweep) for
# within_host_sampler = "nuts" vs "rw" under the read-count observation model
# (ADR-0024).
#
# Note: CountObservationModel's Dirichlet-Multinomial normalizer (ADR-0010,
# A1/A2) uses a product-of-marginals Beta clearing probability rather than the
# intractable joint truncated-DirMult normalizing constant, which introduces a
# small positive tilt in log(kappa) under temp=1 redrawing for BOTH "rw" and
# "nuts". Running both arms side-by-side verifies exact target parity between
# NUTS and RW alongside exact prior checks on the normalized coordinates.
#
# Run against an optimized build (`R CMD INSTALL --preclean -l <lib> .`):
#   Rscript data-raw/count_vs_binary/geweke_within_host_nuts.R <lib>
#
# Environment variables:
#   GEWEKE_CHAINS  number of independent Geweke chains (default 32)
#   GEWEKE_SWEEPS  sampling sweeps per chain (default 4000)
#   GEWEKE_BURN    burn-in sweeps per chain (default 400)
#   GEWEKE_THIN    recording interval (default 2)
#   GEWEKE_CORES   parallel workers (default min(8, detectCores()))
#   GEWEKE_RUN_RW  also run "rw" arm for side-by-side comparison (default 1)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) {
  stop("usage: Rscript data-raw/count_vs_binary/geweke_within_host_nuts.R <lib>")
}
lib <- args[1]
suppressMessages(library(moire, lib.loc = lib))

n_chains <- as.integer(Sys.getenv("GEWEKE_CHAINS", "32"))
n_sweeps <- as.integer(Sys.getenv("GEWEKE_SWEEPS", "4000"))
n_burn <- as.integer(Sys.getenv("GEWEKE_BURN", "400"))
n_thin <- as.integer(Sys.getenv("GEWEKE_THIN", "2"))
n_cores <- as.integer(Sys.getenv("GEWEKE_CORES",
                                 as.character(min(8L, parallel::detectCores()))))
run_rw <- as.integer(Sys.getenv("GEWEKE_RUN_RW", "1")) != 0L

cat(sprintf("Config: chains=%d burn=%d sweeps=%d thin=%d cores=%d\n",
            n_chains, n_burn, n_sweeps, n_thin, n_cores))

# Exact prior draw matching MOIRE's read-count model (K=1, related strains).
draw_count_start <- function(n_samples, n_loci, n_alleles, max_coi,
                             mean_coi_shape, mean_coi_scale,
                             r_alpha, r_beta,
                             eps_pos_alpha, eps_pos_beta,
                             eps_neg_alpha, eps_neg_beta,
                             kappa_mu_mean, kappa_mu_sd,
                             kappa_sigma_shape, kappa_sigma_scale) {
  # ZTP rate lambda ~ Gamma(shape, scale = scale)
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
n_samples <- 12L
n_loci <- 8L
n_alleles <- 4L
max_coi <- 12L
mean_coi_shape <- 2.0
mean_coi_scale <- 1.0
r_alpha <- 1.0
r_beta <- 3.0
eps_pos_alpha <- 2.0
eps_pos_beta <- 18.0
eps_neg_alpha <- 2.0
eps_neg_beta <- 8.0
kappa_mu_mean <- 0.2
kappa_mu_sd <- 0.5
kappa_sigma_shape <- 4.0
kappa_sigma_scale <- 0.6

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

# Template dataset with fixed uniform read depth (single depth bucket, tau = 0.01)
# so redraw_count_observations() keeps depth and bucket_depths invariant.
set.seed(101L)
template <- moire::simulate_data(
  coi_rate = 2.0, num_samples = n_samples,
  locus_freq_alphas = replicate(n_loci, rep(1, n_alleles), simplify = FALSE),
  epsilon_pos = 0.05, epsilon_neg = 0.1,
  within_host_evenness = 1.0,
  read_depth = c(1000, 1000),
  detection_floor = 0.01,
  detection_reads = 0
)
template$is_missing[] <- FALSE
for (l in seq_len(n_loci)) {
  for (i in seq_len(n_samples)) {
    if (sum(template$read_counts[[l]][[i]]) == 0) {
      template$read_counts[[l]][[i]][1] <- 1000
      template$data[[l]][[i]][1] <- 1L
    } else {
      rc <- template$read_counts[[l]][[i]]
      template$read_counts[[l]][[i]] <- round(1000 * rc / sum(rc))
      template$data[[l]][[i]] <- as.integer(template$read_counts[[l]][[i]] > 0)
    }
    template$depth[l, i] <- sum(template$read_counts[[l]][[i]])
  }
}

run_arm <- function(sampler_mode) {
  run_one <- function(cid) {
    set.seed(10000L + cid)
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
      samples_per_chain = n_sweeps,
      thin = n_thin,
      pt_chains = 1,
      seed = 20000L + cid,
      verbose = FALSE
    )
    cargs <- moire:::chain_args(resolved, 1L)
    res <- moire:::within_host_geweke_probe(
      cargs, burn = n_burn, sweeps = n_sweeps, thin = n_thin,
      start = start, redraw_obs = TRUE
    )
    c(
      vapply(names(exact_targets), function(nm) mean(res[[nm]]), numeric(1)),
      nuts_divergences = res$nuts_divergences,
      nuts_attempts = res$nuts_attempts,
      nuts_infeasible_starts = res$nuts_infeasible_starts
    )
  }
  mat <- do.call(rbind, parallel::mclapply(seq_len(n_chains), run_one,
                                           mc.cores = n_cores))
  as.data.frame(mat)
}

summarize_arm <- function(df, label) {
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
              label, n_chains, n_sweeps))
  print(out, digits = 4, row.names = FALSE)
  if (label == "nuts") {
    divs <- sum(df$nuts_divergences)
    att <- sum(df$nuts_attempts)
    inf <- sum(df$nuts_infeasible_starts)
    cat(sprintf("NUTS divergences: %d / %d (%.4f%%) | infeasible starts: %d\n",
                divs, att, 100 * divs / max(1, att), inf))
  }
  out
}

t0 <- proc.time()
df_nuts <- run_arm("nuts")
t1 <- proc.time()
cat(sprintf("NUTS Geweke wall time: %.1fs\n", (t1 - t0)[["elapsed"]]))
tbl_nuts <- summarize_arm(df_nuts, "nuts")

if (run_rw) {
  t2 <- proc.time()
  df_rw <- run_arm("rw")
  t3 <- proc.time()
  cat(sprintf("\nRW Geweke wall time: %.1fs\n", (t3 - t2)[["elapsed"]]))
  tbl_rw <- summarize_arm(df_rw, "rw")

  cmp <- data.frame(
    param = names(exact_targets),
    rw_mean = tbl_rw$mean,
    nuts_mean = tbl_nuts$mean,
    diff = tbl_nuts$mean - tbl_rw$mean,
    se_diff = sqrt(tbl_rw$se^2 + tbl_nuts$se^2),
    z_nuts_vs_rw = (tbl_nuts$mean - tbl_rw$mean) / sqrt(tbl_rw$se^2 + tbl_nuts$se^2),
    stringsAsFactors = FALSE
  )
  cat("\n=== Paired Arm Comparison (NUTS vs RW under identical CountObservationModel) ===\n")
  print(cmp, digits = 4, row.names = FALSE)
}
