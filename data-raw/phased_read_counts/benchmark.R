# WS6 Calibration, Comparative Benchmark (Stage 6A) & In-MCMC Latency Probe (Stage 6B)
#
# Run against an optimized install:
#   TMP_LIB=$(mktemp -d)
#   R CMD INSTALL --preclean -l "$TMP_LIB" .
#   R_LIBS_USER="$TMP_LIB" Rscript data-raw/phased_read_counts/benchmark.R

suppressPackageStartupMessages({
  library(moire)
})

cat("======================================================================\n")
cat("WS6 Phased Read-Count Benchmark (Stage 6A + Stage 6B Feasibility)\n")
cat("======================================================================\n\n")

# ----------------------------------------------------------------------------
# Helper: simulate a phased read-count cohort across 2 structured populations
# and 4 within-sample biological regimes:
#   1. Monoclonal & Unbalanced Polyclonal (m = 1..5, minor down to 5%)
#   2. Equal-p Ties (m = 3, 4)
#   3. High-IBD Siblings (m = 2..4, r = 0.50..0.75, high biomass)
#   4. Low-Biomass Dropout (m = 2..4, B = 10..25, unbalanced & siblings)
# ----------------------------------------------------------------------------
simulate_phased_cohort <- function(seed = 20261130L, n_loci = 30L, n_alleles = 8L,
                                   drift = 0.15, kappa_dm = 120.0, eps_true = 0.005,
                                   min_reads_filter = 5L, min_frac_filter = 0.005) {
  set.seed(seed)
  pop_freqs <- simulate_f_model_freqs(
    num_loci = n_loci, num_alleles = n_alleles, drift = drift, num_populations = 2L
  )

  # Define 64 samples across 2 populations (32 each) and 4 regimes (16 each)
  specs <- list()
  add_spec <- function(regime, pop, p_true, r_ibd = 0.0, biomass = Inf) {
    specs[[length(specs) + 1L]] <<- list(
      regime = regime, pop = pop, p_true = sort(p_true / sum(p_true)),
      coi = length(p_true), r_ibd = r_ibd, biomass = biomass
    )
  }

  # Regime 1: Monoclonal & Unbalanced (16 samples)
  unbal_templates <- list(
    c(1.0), c(1.0), c(1.0), c(1.0),
    c(0.06, 0.94), c(0.10, 0.90), c(0.18, 0.82), c(0.25, 0.75),
    c(0.06, 0.24, 0.70), c(0.08, 0.27, 0.65), c(0.12, 0.30, 0.58), c(0.15, 0.35, 0.50),
    c(0.05, 0.15, 0.30, 0.50), c(0.08, 0.17, 0.28, 0.47),
    c(0.06, 0.11, 0.18, 0.27, 0.38), c(0.07, 0.12, 0.19, 0.26, 0.36)
  )
  for (i in seq_along(unbal_templates)) {
    add_spec("unbalanced", ((i - 1L) %% 2L) + 1L, unbal_templates[[i]], r_ibd = 0.0, biomass = Inf)
  }

  # Regime 2: Equal-p ties (16 samples: 8 at m=3, 8 at m=4)
  for (i in 1:8) {
    add_spec("equal_tie", ((i - 1L) %% 2L) + 1L, rep(1 / 3, 3L), r_ibd = 0.0, biomass = Inf)
  }
  for (i in 1:8) {
    add_spec("equal_tie", ((i - 1L) %% 2L) + 1L, rep(1 / 4, 4L), r_ibd = 0.0, biomass = Inf)
  }

  # Regime 3: High-IBD siblings, high biomass (16 samples)
  sib_templates <- list(
    list(p = c(0.25, 0.75), r = 0.50), list(p = c(0.35, 0.65), r = 0.50),
    list(p = c(0.20, 0.80), r = 0.65), list(p = c(0.30, 0.70), r = 0.75),
    list(p = c(0.15, 0.35, 0.50), r = 0.50), list(p = c(0.20, 0.30, 0.50), r = 0.50),
    list(p = c(0.12, 0.33, 0.55), r = 0.65), list(p = c(0.25, 0.35, 0.40), r = 0.70),
    list(p = c(0.10, 0.20, 0.30, 0.40), r = 0.50), list(p = c(0.15, 0.20, 0.25, 0.40), r = 0.55),
    list(p = c(0.12, 0.22, 0.28, 0.38), r = 0.65), list(p = c(0.20, 0.25, 0.25, 0.30), r = 0.70),
    list(p = c(0.18, 0.82), r = 0.60), list(p = c(0.10, 0.28, 0.62), r = 0.60),
    list(p = c(0.08, 0.22, 0.30, 0.40), r = 0.50), list(p = c(0.15, 0.25, 0.60), r = 0.75)
  )
  for (i in seq_along(sib_templates)) {
    st <- sib_templates[[i]]
    add_spec("high_ibd", ((i - 1L) %% 2L) + 1L, st$p, r_ibd = st$r, biomass = Inf)
  }

  # Regime 4: Low-biomass dropout (16 samples, mix of unrelated & siblings)
  drop_templates <- list(
    list(p = c(0.10, 0.90), r = 0.00, B = 15), list(p = c(0.15, 0.85), r = 0.00, B = 12),
    list(p = c(0.08, 0.28, 0.64), r = 0.00, B = 20), list(p = c(0.12, 0.30, 0.58), r = 0.00, B = 15),
    list(p = c(0.10, 0.20, 0.30, 0.40), r = 0.00, B = 22), list(p = c(0.08, 0.18, 0.29, 0.45), r = 0.00, B = 25),
    list(p = c(0.15, 0.85), r = 0.50, B = 15), list(p = c(0.20, 0.80), r = 0.60, B = 12),
    list(p = c(0.10, 0.30, 0.60), r = 0.50, B = 18), list(p = c(0.12, 0.28, 0.60), r = 0.60, B = 20),
    list(p = c(0.10, 0.20, 0.30, 0.40), r = 0.50, B = 25), list(p = c(0.15, 0.25, 0.60), r = 0.55, B = 14),
    list(p = c(0.12, 0.88), r = 0.00, B = 10), list(p = c(0.18, 0.82), r = 0.40, B = 10),
    list(p = c(0.10, 0.25, 0.65), r = 0.35, B = 16), list(p = c(0.08, 0.22, 0.70), r = 0.00, B = 18)
  )
  for (i in seq_along(drop_templates)) {
    dt <- drop_templates[[i]]
    add_spec("low_biomass", ((i - 1L) %% 2L) + 1L, dt$p, r_ibd = dt$r, biomass = dt$B)
  }

  n_samples <- length(specs)
  sample_ids <- sprintf("S%03d", seq_len(n_samples))
  loci <- sprintf("L%02d", seq_len(n_loci))

  data_list <- lapply(seq_len(n_loci), function(...) vector("list", n_samples))
  reads_list <- lapply(seq_len(n_loci), function(...) vector("list", n_samples))
  is_missing <- matrix(FALSE, nrow = n_loci, ncol = n_samples)
  depth_mat <- matrix(0, nrow = n_loci, ncol = n_samples)

  for (i in seq_len(n_samples)) {
    sp <- specs[[i]]
    af_pop <- pop_freqs[[sp$pop]]
    for (l in seq_len(n_loci)) {
      af <- af_pop[[l]]
      af <- af / sum(af)
      a_l <- length(af)
      depth <- as.integer(round(stats::runif(1L, 400, 1200)))

      # Draw strain alleles from Balding-Nichols Polya urn
      alleles <- integer(sp$coi)
      urn_cnt <- integer(a_l)
      for (k in seq_len(sp$coi)) {
        if (k == 1L || sp$r_ibd <= 0.0) {
          probs <- af
        } else {
          probs <- ((1 - sp$r_ibd) * af + sp$r_ibd * urn_cnt) /
            (1 - sp$r_ibd + (k - 1L) * sp$r_ibd)
        }
        a_draw <- sample.int(a_l, 1L, prob = probs)
        alleles[k] <- a_draw
        urn_cnt[a_draw] <- urn_cnt[a_draw] + 1L
      }

      if (is.finite(sp$biomass)) {
        n_mol <- stats::rpois(sp$coi, sp$biomass * sp$p_true)
        if (sum(n_mol) == 0L) {
          is_missing[l, i] <- TRUE
          data_list[[l]][[i]] <- integer(a_l)
          reads_list[[l]][[i]] <- numeric(a_l)
          depth_mat[l, i] <- 0
          next
        }
        y <- numeric(a_l)
        for (k in seq_len(sp$coi)) {
          if (n_mol[k] > 0L) y[alleles[k]] <- y[alleles[k]] + n_mol[k]
        }
        y <- y / sum(y)
        w_tot <- sum(n_mol)
        keff <- (kappa_dm * w_tot) / (kappa_dm + w_tot + 1.0)
      } else {
        y <- numeric(a_l)
        for (k in seq_len(sp$coi)) y[alleles[k]] <- y[alleles[k]] + sp$p_true[k]
        keff <- kappa_dm
      }

      alpha <- keff * ((1 - eps_true) * y + eps_true / a_l) + 1e-12
      q_draw <- stats::rgamma(a_l, shape = alpha, rate = 1.0)
      q_draw <- q_draw / sum(q_draw)
      raw_counts <- as.integer(stats::rmultinom(1L, depth, q_draw))

      # Upstream amplicon filter (matched to MOIRE detection_reads / floor)
      keep <- (raw_counts >= min_reads_filter) & ((raw_counts / max(1L, sum(raw_counts))) >= min_frac_filter)
      filt_counts <- ifelse(keep, raw_counts, 0L)
      if (sum(filt_counts) == 0L) {
        is_missing[l, i] <- TRUE
        data_list[[l]][[i]] <- integer(a_l)
        reads_list[[l]][[i]] <- numeric(a_l)
        depth_mat[l, i] <- 0
      } else {
        data_list[[l]][[i]] <- as.integer(filt_counts > 0L)
        reads_list[[l]][[i]] <- as.numeric(filt_counts)
        depth_mat[l, i] <- sum(filt_counts)
      }
    }
  }

  truth <- data.frame(
    sample_id = sample_ids,
    regime = vapply(specs, `[[`, character(1), "regime"),
    pop = vapply(specs, `[[`, integer(1), "pop"),
    true_coi = vapply(specs, `[[`, integer(1), "coi"),
    true_minor = vapply(specs, function(s) s$p_true[[1L]], numeric(1)),
    true_major = vapply(specs, function(s) s$p_true[[length(s$p_true)]], numeric(1)),
    true_r_ibd = vapply(specs, `[[`, numeric(1), "r_ibd"),
    true_biomass = vapply(specs, `[[`, numeric(1), "biomass"),
    true_ecoi = vapply(specs, function(s) 1 + (s$coi - 1) * (1 - s$r_ibd), numeric(1)),
    stringsAsFactors = FALSE
  )

  list(
    data = list(
      sample_ids = sample_ids,
      loci = loci,
      data = data_list,
      read_counts = reads_list,
      depth = depth_mat,
      is_missing = is_missing,
      detection_floor = list(
        min_reads = min_reads_filter,
        min_fraction = min_frac_filter,
        min_depth = 0
      )
    ),
    truth = truth,
    specs = specs,
    pop_freqs = pop_freqs,
    meta = list(
      n_loci = n_loci, n_alleles = n_alleles, kappa_dm = kappa_dm,
      eps_true = eps_true, min_reads_filter = min_reads_filter,
      min_frac_filter = min_frac_filter
    )
  )
}

# ----------------------------------------------------------------------------
# PART 1: Simulate Cohort & Fit Unphased MOIRE CountObservationModel
# ----------------------------------------------------------------------------
cat("[1/4] Simulating 64-sample 2-population phased read-count cohort (30 loci x 8 alleles)...\n")
coh <- simulate_phased_cohort()
dat <- coh$data
truth <- coh$truth

# Compute empirical pooled allele frequencies (naive baseline without MOIRE)
empirical_afs <- lapply(seq_along(dat$loci), function(l) {
  acc <- Reduce(`+`, dat$data[[l]]) + 0.5
  acc / sum(acc)
})
names(empirical_afs) <- dat$loci

cat("[2/4] Fitting MOIRE unphased CountObservationModel (2 populations, burnin=500, samples=500)...\n")
t_moire0 <- proc.time()[["elapsed"]]
fit_unphased <- run_mcmc(
  dat,
  is_missing = dat$is_missing,
  num_populations = 2L,
  population_labels = truth$pop,
  allow_relatedness = TRUE,
  count_observation = TRUE,
  detection_reads = coh$meta$min_reads_filter,
  burnin = 500L,
  samples_per_chain = 500L,
  thin = 1L,
  pt_chains = 1L,
  verbose = FALSE,
  seed = 1001L
)
t_moire_s <- proc.time()[["elapsed"]] - t_moire0
cat(sprintf("      MOIRE unphased CountObservationModel finished in %.2f s (%.2f ms/sweep)\n",
            t_moire_s, 1000 * t_moire_s / 1000))

sum_unphased <- summarize_fit(fit_unphased)$samples
eps_pos_unp <- summarize_epsilon_pos(fit_unphased)
eps_neg_unp <- summarize_epsilon_neg(fit_unphased)

# ----------------------------------------------------------------------------
# PART 2: Stage 6A Phased Deconvolution (Empirical AFs vs MOIRE Posterior AFs)
# ----------------------------------------------------------------------------
cat("[3/4] Running Stage 6A phase_samples() (4 threads)...\n")

# (a) Classical (no dropout/relatedness) across max_coi = 5 for fast baseline timing
ph_classic <- phase_samples(
  fit = fit_unphased,
  data = dat,
  max_coi = 5L,
  af_mode = "mean",
  dropout = FALSE,
  relatedness = FALSE,
  is_samples = 1024L,
  is_max_samples = 2048L,
  num_draws = 300L,
  num_threads = 4L,
  seed = 2026L
)
cat(sprintf("      Stage 6A (classical, m<=5, 4t):          %.1f ms total (%.2f ms/sample)\n",
            ph_classic$settings$total_runtime_ms,
            ph_classic$settings$total_runtime_ms / nrow(truth)))

# (b) Relatedness only (no dropout) across max_coi = 5
ph_rel <- phase_samples(
  fit = fit_unphased,
  data = dat,
  max_coi = 5L,
  af_mode = "mean",
  dropout = FALSE,
  relatedness = TRUE,
  is_samples = 1024L,
  is_max_samples = 2048L,
  num_draws = 300L,
  num_threads = 4L,
  seed = 2026L
)
cat(sprintf("      Stage 6A (relatedness, m<=5, 4t):        %.1f ms total (%.2f ms/sample)\n",
            ph_rel$settings$total_runtime_ms,
            ph_rel$settings$total_runtime_ms / nrow(truth)))

# (c) Standalone with naive empirical AFs (dropout + relatedness, m <= 5)
ph_emp <- phase_samples(
  fit = NULL,
  data = dat,
  allele_freqs = empirical_afs,
  coi_rate = mean(truth$true_coi),
  max_coi = 5L,
  dropout = TRUE,
  relatedness = TRUE,
  include_zero_read_loci = TRUE,
  is_samples = 1024L,
  is_max_samples = 2048L,
  num_draws = 300L,
  num_threads = 4L,
  seed = 2026L
)
cat(sprintf("      Stage 6A (empirical AF, drop+rel, 4t):   %.1f ms total (%.2f ms/sample)\n",
            ph_emp$settings$total_runtime_ms,
            ph_emp$settings$total_runtime_ms / nrow(truth)))

# (d) Coupled with MOIRE posterior mean AFs (dropout + relatedness, m <= 5)
ph_moire_mean <- phase_samples(
  fit = fit_unphased,
  data = dat,
  max_coi = 5L,
  af_mode = "mean",
  dropout = TRUE,
  relatedness = TRUE,
  include_zero_read_loci = TRUE,
  is_samples = 1024L,
  is_max_samples = 2048L,
  num_draws = 300L,
  num_threads = 4L,
  seed = 2026L
)
cat(sprintf("      Stage 6A (MOIRE AF mean, drop+rel, 4t):  %.1f ms total (%.2f ms/sample)\n",
            ph_moire_mean$settings$total_runtime_ms,
            ph_moire_mean$settings$total_runtime_ms / nrow(truth)))

# (e) Coupled with MOIRE posterior mean AFs (dropout + relatedness + panel-calibrated kappa)
ph_moire_panelk <- phase_samples(
  fit = fit_unphased,
  data = dat,
  max_coi = 5L,
  af_mode = "mean",
  kappa = coh$meta$kappa_dm,
  dropout = TRUE,
  relatedness = TRUE,
  include_zero_read_loci = TRUE,
  is_samples = 1024L,
  is_max_samples = 2048L,
  num_draws = 300L,
  num_threads = 4L,
  seed = 2026L
)
cat(sprintf("      Stage 6A (MOIRE AF, drop+rel, panel k): %.1f ms total (%.2f ms/sample)\n",
            ph_moire_panelk$settings$total_runtime_ms,
            ph_moire_panelk$settings$total_runtime_ms / nrow(truth)))

# (f) Coupled with MOIRE posterior AF draws (log-mean-exp over 8 draws, spot-check 8 samples)
spot_idx <- seq(1L, nrow(truth), by = 8L)
ph_moire_draws <- phase_samples(
  fit = fit_unphased,
  data = dat,
  samples = spot_idx,
  max_coi = 5L,
  af_mode = "draws",
  n_af_draws = 8L,
  dropout = TRUE,
  relatedness = TRUE,
  include_zero_read_loci = TRUE,
  is_samples = 1024L,
  is_max_samples = 2048L,
  num_draws = 200L,
  num_threads = 4L,
  seed = 2026L
)
af_lme_delta <- mean(abs(ph_moire_draws$samples$log_z_map - ph_moire_mean$samples$log_z_map[spot_idx]))
cat(sprintf("      Stage 6A (MOIRE AF 8 draws spot check):  mean |Delta log Z| = %.3f nats (%.1f ms/sample)\n\n",
            af_lme_delta, ph_moire_draws$settings$total_runtime_ms / length(spot_idx)))

# ----------------------------------------------------------------------------
# Metrics: Recovery by regime + overall + Across-locus allele-count dispersion PPC
# ----------------------------------------------------------------------------
compute_obs_dispersion <- function(dat) {
  n_loci <- length(dat$loci)
  n_s <- length(dat$sample_ids)
  vars <- numeric(n_s)
  means <- numeric(n_s)
  for (i in seq_len(n_s)) {
    k_l <- vapply(seq_len(n_loci), function(l) {
      if (isTRUE(dat$is_missing[l, i])) NA_real_ else sum(dat$data[[l]][[i]] > 0L)
    }, numeric(1))
    k_l <- k_l[is.finite(k_l)]
    vars[i] <- stats::var(k_l)
    means[i] <- mean(k_l)
  }
  list(var = vars, mean = means)
}

# Posterior predictive across-locus variance under unphased MOIRE CountObservationModel
ppc_unphased <- function(fit, dat, n_rep = 20L, seed = 7001L) {
  set.seed(seed)
  ch <- fit$chains[[1L]]
  n_steps <- length(ch$coi[[1L]])
  draw_idx <- as.integer(round(seq(1, n_steps, length.out = n_rep)))
  n_loci <- length(dat$loci)
  n_s <- length(dat$sample_ids)
  min_r <- dat$detection_floor$min_reads
  min_f <- dat$detection_floor$min_fraction

  var_mat <- matrix(NA_real_, nrow = n_s, ncol = n_rep)
  for (r in seq_along(draw_idx)) {
    t <- draw_idx[[r]]
    for (i in seq_len(n_s)) {
      z_i <- ch$population_labels[[i]][[t]]
      m_i <- ch$coi[[i]][[t]]
      r_i <- ch$relatedness[[i]][[t]]
      kap_i <- ch$within_host_evenness[[i]][[t]]
      ep_i <- ch$eps_pos[[i]][[t]]
      en_i <- ch$eps_neg[[i]][[t]]
      k_sim <- numeric(n_loci)
      for (l in seq_len(n_loci)) {
        if (isTRUE(dat$is_missing[l, i])) {
          k_sim[l] <- NA_real_
          next
        }
        af <- ch$allele_freqs[[z_i]][[l]][[t]]
        a_l <- length(af)
        d_l <- 1L + stats::rbinom(1L, max(0L, m_i - 1L), 1 - r_i)
        g <- unique(sample.int(a_l, d_l, replace = TRUE, prob = af))
        # Assay false-negatives + false-positives + unphased Dirichlet(kap_i) reads
        q_neg <- min(0.5, en_i / a_l)
        q_pos <- min(0.5, ep_i / a_l)
        surv_g <- g[stats::runif(length(g)) >= q_neg]
        absent <- setdiff(seq_len(a_l), g)
        fp_g <- absent[stats::runif(length(absent)) < q_pos]
        present <- sort(unique(c(surv_g, fp_g)))
        if (length(present) == 0L) {
          k_sim[l] <- 0
          next
        }
        depth <- max(20L, as.integer(round(dat$depth[l, i])))
        alpha <- ifelse(present %in% surv_g, kap_i, kap_i * max(1e-6, q_pos))
        w <- stats::rgamma(length(present), shape = alpha, rate = 1.0)
        w <- w / sum(w)
        cnts <- as.integer(stats::rmultinom(1L, depth, w))
        kept <- (cnts >= min_r) & ((cnts / depth) >= min_f)
        k_sim[l] <- sum(kept)
      }
      k_sim <- k_sim[is.finite(k_sim)]
      var_mat[i, r] <- stats::var(k_sim)
    }
  }
  rowMeans(var_mat, na.rm = TRUE)
}

# Posterior predictive across-locus variance under Stage 6A phased model
ppc_phased <- function(ph, fit, dat, n_rep = 20L, seed = 7002L) {
  set.seed(seed)
  ch <- fit$chains[[1L]]
  n_loci <- length(dat$loci)
  n_s <- length(dat$sample_ids)
  min_r <- dat$detection_floor$min_reads
  min_f <- dat$detection_floor$min_fraction

  # Posterior mean AF per pop & locus
  k_pop <- length(ch$allele_freqs)
  af_mean <- lapply(seq_len(k_pop), function(k) {
    lapply(seq_len(n_loci), function(l) {
      v <- Reduce(`+`, ch$allele_freqs[[k]][[l]]) / length(ch$allele_freqs[[k]][[l]])
      v / sum(v)
    })
  })
  z_hat <- vapply(seq_len(n_s), function(i) {
    as.integer(names(which.max(table(ch$population_labels[[i]]))))
  }, integer(1))

  var_mat <- matrix(NA_real_, nrow = n_s, ncol = n_rep)
  for (i in seq_len(n_s)) {
    det <- ph$details[[i]]
    n_draws <- nrow(det$proportions_draws)
    draw_idx <- as.integer(round(seq(1, n_draws, length.out = n_rep)))
    af_pop <- af_mean[[z_hat[i]]]
    for (r in seq_along(draw_idx)) {
      d <- draw_idx[[r]]
      m_i <- det$coi_map
      p_i <- det$proportions_draws[d, ]
      eps_i <- det$eps_draws[d]
      kap_i <- if (is.finite(det$kappa_draws[d])) det$kappa_draws[d] else coh$meta$kappa_dm
      bio_i <- det$biomass_draws[d]
      r_i <- if (is.finite(det$r_ibd_draws[d])) det$r_ibd_draws[d] else 0.0
      k_sim <- numeric(n_loci)
      for (l in seq_len(n_loci)) {
        if (isTRUE(dat$is_missing[l, i])) {
          k_sim[l] <- NA_real_
          next
        }
        af <- af_pop[[l]]
        a_l <- length(af)
        depth <- max(20L, as.integer(round(dat$depth[l, i])))
        alleles <- integer(m_i)
        urn_cnt <- integer(a_l)
        for (k in seq_len(m_i)) {
          if (k == 1L || r_i <= 0.0) {
            probs <- af
          } else {
            probs <- ((1 - r_i) * af + r_i * urn_cnt) / (1 - r_i + (k - 1L) * r_i)
          }
          ad <- sample.int(a_l, 1L, prob = probs)
          alleles[k] <- ad
          urn_cnt[ad] <- urn_cnt[ad] + 1L
        }
        if (is.finite(bio_i) && bio_i < 1e6) {
          n_mol <- stats::rpois(m_i, bio_i * p_i)
          if (sum(n_mol) == 0L) {
            k_sim[l] <- 0
            next
          }
          y <- numeric(a_l)
          for (k in seq_len(m_i)) if (n_mol[k] > 0L) y[alleles[k]] <- y[alleles[k]] + n_mol[k]
          y <- y / sum(y)
          w_tot <- sum(n_mol)
          keff <- (kap_i * w_tot) / (kap_i + w_tot + 1.0)
        } else {
          y <- numeric(a_l)
          for (k in seq_len(m_i)) y[alleles[k]] <- y[alleles[k]] + p_i[k]
          keff <- kap_i
        }
        alpha <- keff * ((1 - eps_i) * y + eps_i / a_l) + 1e-12
        q_draw <- stats::rgamma(a_l, shape = alpha, rate = 1.0)
        q_draw <- q_draw / sum(q_draw)
        cnts <- as.integer(stats::rmultinom(1L, depth, q_draw))
        kept <- (cnts >= min_r) & ((cnts / depth) >= min_f)
        k_sim[l] <- sum(kept)
      }
      k_sim <- k_sim[is.finite(k_sim)]
      var_mat[i, r] <- stats::var(k_sim)
    }
  }
  rowMeans(var_mat, na.rm = TRUE)
}

obs_disp <- compute_obs_dispersion(dat)
ppc_var_unp <- ppc_unphased(fit_unphased, dat)
ppc_var_rel <- ppc_phased(ph_rel, fit_unphased, dat)
ppc_var_ph <- ppc_phased(ph_moire_mean, fit_unphased, dat)
ppc_var_panelk <- ppc_phased(ph_moire_panelk, fit_unphased, dat)

# Ablation table across Stage 6A model configurations
ablation_row <- function(name, ph_obj, ppc_v = NULL) {
  s <- ph_obj$samples
  poly <- truth$true_coi >= 2L
  data.frame(
    config = name,
    ms_per_sample = ph_obj$settings$total_runtime_ms / nrow(truth),
    coi_acc = mean(s$coi_map == truth$true_coi),
    coi_mae = mean(abs(s$coi_mean - truth$true_coi)),
    minor_rmse = sqrt(mean((s$minor_prop_mean[poly] - truth$true_minor[poly])^2)),
    r_mae = if (all(is.na(s$r_ibd_mean[poly]))) NA_real_ else mean(abs(s$r_ibd_mean[poly] - truth$true_r_ibd[poly]), na.rm = TRUE),
    psis_lt07 = mean(s$psis_k_hat < 0.70, na.rm = TRUE),
    psis_med = stats::median(s$psis_k_hat, na.rm = TRUE),
    psis_max = max(s$psis_k_hat, na.rm = TRUE),
    ppc_var = if (is.null(ppc_v)) NA_real_ else mean(ppc_v[poly]),
    stringsAsFactors = FALSE
  )
}
ablation_tab <- rbind(
  ablation_row("6A classical (MOIRE AF, free k)", ph_classic, NULL),
  ablation_row("6A relatedness (MOIRE AF, free k)", ph_rel, ppc_var_rel),
  ablation_row("6A drop+rel (empirical AF, free k)", ph_emp, NULL),
  ablation_row("6A drop+rel (MOIRE AF, free k)", ph_moire_mean, ppc_var_ph),
  ablation_row("6A drop+rel (MOIRE AF, panel k=120)", ph_moire_panelk, ppc_var_panelk)
)
cat("=== Stage 6A Configuration Ablation (64 samples, m <= 5, 4 threads) ===\n")
print(ablation_tab, digits = 3, row.names = FALSE)
cat(sprintf("  Observed mean polyclonal across-locus variance = %.3f | Unphased MOIRE PPC = %.3f\n\n",
            mean(obs_disp$var[truth$true_coi >= 2L]),
            mean(ppc_var_unp[truth$true_coi >= 2L])))

# Build per-sample comparison table
eval_df <- data.frame(
  sample_id = truth$sample_id,
  regime = truth$regime,
  true_coi = truth$true_coi,
  true_minor = truth$true_minor,
  true_r_ibd = truth$true_r_ibd,
  unp_coi_mean = sum_unphased$post_coi_mean,
  unp_coi_round = round(sum_unphased$post_coi_mean),
  unp_r_mean = sum_unphased$post_relatedness_mean,
  unp_eps_pos = eps_pos_unp$post_eps_pos_mean,
  unp_eps_neg = eps_neg_unp$post_eps_neg_mean,
  emp_coi_map = ph_emp$samples$coi_map,
  emp_coi_mean = ph_emp$samples$coi_mean,
  emp_minor = ph_emp$samples$minor_prop_mean,
  emp_r_mean = ph_emp$samples$r_ibd_mean,
  emp_eps = ph_emp$samples$eps_mean,
  emp_khat = ph_emp$samples$psis_k_hat,
  moire_coi_map = ph_moire_mean$samples$coi_map,
  moire_coi_mean = ph_moire_mean$samples$coi_mean,
  moire_minor = ph_moire_mean$samples$minor_prop_mean,
  moire_r_mean = ph_moire_mean$samples$r_ibd_mean,
  moire_eps = ph_moire_mean$samples$eps_mean,
  moire_khat = ph_moire_mean$samples$psis_k_hat,
  obs_var = obs_disp$var,
  ppc_var_unp = ppc_var_unp,
  ppc_var_ph = ppc_var_ph,
  stringsAsFactors = FALSE
)

summarize_block <- function(df, label) {
  poly <- df$true_coi >= 2L
  data.frame(
    subset = label,
    n = nrow(df),
    unp_coi_acc = mean(df$unp_coi_round == df$true_coi),
    unp_coi_mae = mean(abs(df$unp_coi_mean - df$true_coi)),
    emp_coi_acc = mean(df$emp_coi_map == df$true_coi),
    emp_coi_mae = mean(abs(df$emp_coi_mean - df$true_coi)),
    moire_coi_acc = mean(df$moire_coi_map == df$true_coi),
    moire_coi_mae = mean(abs(df$moire_coi_mean - df$true_coi)),
    emp_minor_rmse = sqrt(mean((df$emp_minor[poly] - df$true_minor[poly])^2)),
    moire_minor_rmse = sqrt(mean((df$moire_minor[poly] - df$true_minor[poly])^2)),
    unp_r_mae = mean(abs(df$unp_r_mean[poly] - df$true_r_ibd[poly]), na.rm = TRUE),
    moire_r_mae = mean(abs(df$moire_r_mean[poly] - df$true_r_ibd[poly]), na.rm = TRUE),
    moire_max_khat = max(df$moire_khat, na.rm = TRUE),
    obs_var = mean(df$obs_var[poly]),
    ppc_var_unp = mean(df$ppc_var_unp[poly]),
    ppc_var_ph = mean(df$ppc_var_ph[poly]),
    stringsAsFactors = FALSE
  )
}

summary_tab <- do.call(rbind, c(
  lapply(c("unbalanced", "equal_tie", "high_ibd", "low_biomass"), function(rg) {
    summarize_block(eval_df[eval_df$regime == rg, ], rg)
  }),
  list(summarize_block(eval_df, "ALL"))
))

cat("=== Stage 6A Comparative Recovery & Across-Locus Dispersion PPC ===\n")
print(summary_tab, digits = 3, row.names = FALSE)
cat(sprintf(
  "\nError/contamination means (true eps = %.4f): unphased eps_pos = %.4f, eps_neg = %.4f | Stage 6A eps = %.4f\n",
  coh$meta$eps_true, mean(eval_df$unp_eps_pos), mean(eval_df$unp_eps_neg), mean(eval_df$moire_eps)
))
cat(sprintf(
  "PSIS k_hat < 0.70 rate (Stage 6A MOIRE AF): %.1f%% (median = %.3f, 95th = %.3f, max = %.3f)\n\n",
  100 * mean(eval_df$moire_khat < 0.70),
  stats::median(eval_df$moire_khat),
  stats::quantile(eval_df$moire_khat, 0.95, names = FALSE),
  max(eval_df$moire_khat)
))

# ----------------------------------------------------------------------------
# PART 3: Stage 6B In-MCMC Phased Read-Count Microsecond Latency Probe
# ----------------------------------------------------------------------------
cat("[4/4] Running Stage 6B In-MCMC DP microsecond latency benchmark (L = 25, 50; m = 1..6)...\n")

bench_rows <- list()
for (n_loci_b in c(25L, 50L)) {
  set.seed(8000L + n_loci_b)
  af_b <- matrix(0.0, nrow = n_loci_b, ncol = 8L)
  for (l in seq_len(n_loci_b)) {
    v <- stats::rgamma(8L, 2.0, 1.0)
    af_b[l, ] <- v / sum(v)
  }
  lens_b <- rep(8L, n_loci_b)

  for (coi_b in 1:6) {
    p_b <- seq(1, coi_b)
    p_b <- p_b / sum(p_b)
    # Simulate a typical read-count matrix for this COI
    cnt_b <- matrix(0L, nrow = n_loci_b, ncol = 8L)
    for (l in seq_len(n_loci_b)) {
      asgn <- sample.int(8L, coi_b, replace = TRUE, prob = af_b[l, ])
      y <- numeric(8L)
      for (k in seq_len(coi_b)) y[asgn[k]] <- y[asgn[k]] + p_b[k]
      alpha <- 120 * (0.995 * y + 0.005 / 8) + 1e-12
      q <- stats::rgamma(8L, alpha, 1.0); q <- q / sum(q)
      cnt_b[l, ] <- as.integer(stats::rmultinom(1L, 500L, q))
    }

    n_reps_b <- if (coi_b <= 4L) 200L else if (coi_b == 5L) 50L else 20L
    modes <- list(
      list(name = "classical", drop = FALSE, rel = FALSE),
      list(name = "dropout", drop = TRUE, rel = FALSE),
      list(name = "relatedness", drop = FALSE, rel = TRUE),
      list(name = "drop+rel", drop = TRUE, rel = TRUE)
    )
    for (md in modes) {
      b_fwd <- moire:::phased_dp_bench_cpp(
        cnt_b, lens_b, p_b, kappa = 120.0, eps = 0.005, allele_freqs = af_b,
        dropout_enabled = md$drop, biomass = 20.0,
        relatedness_enabled = md$rel, r_ibd = 0.3,
        want_grad = FALSE, n_reps = n_reps_b
      )
      b_vg <- moire:::phased_dp_bench_cpp(
        cnt_b, lens_b, p_b, kappa = 120.0, eps = 0.005, allele_freqs = af_b,
        dropout_enabled = md$drop, biomass = 20.0,
        relatedness_enabled = md$rel, r_ibd = 0.3,
        want_grad = TRUE, n_reps = n_reps_b
      )
      bench_rows[[length(bench_rows) + 1L]] <- data.frame(
        loci = n_loci_b,
        coi = coi_b,
        mode = md$name,
        us_fwd = b_fwd$us_per_eval,
        us_val_grad = b_vg$us_per_eval,
        # Projected ms/sweep for N=200 cohort assuming 4 leapfrog steps/sample (1 thread / 4 threads)
        proj_ms_sweep_N200_1t = (200.0 * 4.0 * b_vg$us_per_eval) / 1000.0,
        proj_ms_sweep_N200_4t = (200.0 * 4.0 * b_vg$us_per_eval) / 4000.0,
        stringsAsFactors = FALSE
      )
    }
  }
}
bench_df <- do.call(rbind, bench_rows)

cat("=== Stage 6B Single-Sample Exact DP Microsecond Latency ===\n")
print(bench_df[bench_df$loci == 25L, ], digits = 2, row.names = FALSE)
cat("\n--- L = 50 loci ---\n")
print(bench_df[bench_df$loci == 50L, ], digits = 2, row.names = FALSE)

# Also compute cohort-weighted average latency for a realistic COI ~ ZTPoisson(2.5) cohort
ztp_w <- stats::dpois(1:6, 2.5) / sum(stats::dpois(1:6, 2.5))
cat("\n=== Projected In-MCMC Cohort Sweep Time (COI ~ ZTPoisson(2.5), 4 HMC leapfrogs/sample) ===\n")
for (n_loci_b in c(25L, 50L)) {
  for (md_name in c("classical", "relatedness", "dropout", "drop+rel")) {
    sub <- bench_df[bench_df$loci == n_loci_b & bench_df$mode == md_name, ]
    sub <- sub[order(sub$coi), ]
    avg_us <- sum(ztp_w * sub$us_val_grad)
    cat(sprintf(
      "  L=%2d, %-11s: avg %.0f us/eval | N=100: %.1f ms/sw (1t) / %.1f ms (4t) | N=500: %.1f ms/sw (1t) / %.1f ms (4t)\n",
      n_loci_b, md_name, avg_us,
      100 * 4 * avg_us / 1000, 100 * 4 * avg_us / 4000,
      500 * 4 * avg_us / 1000, 500 * 4 * avg_us / 4000
    ))
  }
}

out_path <- "data-raw/phased_read_counts/benchmark_results.rds"
saveRDS(list(
  summary = summary_tab,
  ablation = ablation_tab,
  eval_df = eval_df,
  bench_df = bench_df,
  timings = list(
    moire_unphased_s = t_moire_s,
    stage6a_classic_ms = ph_classic$settings$total_runtime_ms,
    stage6a_rel_ms = ph_rel$settings$total_runtime_ms,
    stage6a_emp_ms = ph_emp$settings$total_runtime_ms,
    stage6a_moire_mean_ms = ph_moire_mean$settings$total_runtime_ms,
    stage6a_moire_panelk_ms = ph_moire_panelk$settings$total_runtime_ms,
    af_lme_delta_nats = af_lme_delta
  )
), out_path)
cat(sprintf("\nSaved benchmark results to %s\n", out_path))
