# Fair 2x2 Cross-Simulator Benchmark & Proportion-Prior Sensitivity Check
#
# Run against an optimized (-O2) install:
#   TMP_LIB=$(mktemp -d)
#   R CMD INSTALL --preclean -l "$TMP_LIB" .
#   R_LIBS="$TMP_LIB" Rscript data-raw/phased_read_counts/benchmark.R

suppressPackageStartupMessages({
  library(moire)
})

cat("==========================================================================\n")
cat("Post-hoc Phasing: Fair 2x2 Cross-Simulator Benchmark (3 Replicates)\n")
cat("==========================================================================\n\n")

# ----------------------------------------------------------------------------
# Helper: extract posterior mode (MAP) and posterior mean COI from a moire_fit
# ----------------------------------------------------------------------------
summarize_unphased_coi <- function(fit) {
  ch <- fit$chains[[1L]]
  n_s <- length(ch$coi)
  coi_map <- integer(n_s)
  coi_mean <- numeric(n_s)
  for (i in seq_len(n_s)) {
    draws <- as.integer(ch$coi[[i]])
    coi_mean[[i]] <- mean(draws)
    tab <- table(draws)
    coi_map[[i]] <- as.integer(names(tab)[[which.max(tab)]])
  }
  list(coi_map = coi_map, post_coi_mean = coi_mean)
}

# ----------------------------------------------------------------------------
# Simulator A: Phased read-count cohort (constant strain proportions across loci)
# 48 samples x 30 loci x 8 alleles across 2 populations and 4 regimes:
#   1. Monoclonal & unbalanced polyclonal (m = 1..5, minor down to 6%)
#   2. Equal-p ties (m = 3, 4)
#   3. Related polyclonal samples under Polya-urn law (urn_r in [0.50, 0.75])
#   4. Low-template dropout (template_scale in [10, 25], unrelated & related)
# ----------------------------------------------------------------------------
simulate_phased_cohort <- function(seed, n_loci = 30L, n_alleles = 8L,
                                   drift = 0.15, read_disp = 120.0, eps_true = 0.005,
                                   min_reads_filter = 5L, min_frac_filter = 0.005) {
  set.seed(seed)
  pop_freqs <- simulate_f_model_freqs(
    num_loci = n_loci, num_alleles = n_alleles, drift = drift, num_populations = 2L
  )

  specs <- list()
  add_spec <- function(regime, pop, p_true, urn_r = 0.0, template_scale = Inf) {
    specs[[length(specs) + 1L]] <<- list(
      regime = regime, pop = pop, p_true = sort(p_true / sum(p_true)),
      coi = length(p_true), urn_r = urn_r, template_scale = template_scale
    )
  }

  # Regime 1: Monoclonal & Unbalanced (12 samples)
  unbal_templates <- list(
    c(1.0), c(1.0), c(1.0),
    c(0.06, 0.94), c(0.12, 0.88), c(0.22, 0.78),
    c(0.06, 0.24, 0.70), c(0.10, 0.30, 0.60), c(0.15, 0.35, 0.50),
    c(0.06, 0.16, 0.28, 0.50), c(0.08, 0.18, 0.29, 0.45),
    c(0.06, 0.12, 0.19, 0.27, 0.36)
  )
  for (i in seq_along(unbal_templates)) {
    add_spec("unbalanced", ((i - 1L) %% 2L) + 1L, unbal_templates[[i]], urn_r = 0.0, template_scale = Inf)
  }

  # Regime 2: Equal-p ties (12 samples: 6 at m=3, 6 at m=4)
  for (i in 1:6) add_spec("equal_tie", ((i - 1L) %% 2L) + 1L, rep(1 / 3, 3L))
  for (i in 1:6) add_spec("equal_tie", ((i - 1L) %% 2L) + 1L, rep(1 / 4, 4L))

  # Regime 3: Related siblings under Polya-urn law (12 samples, high template scale)
  rel_templates <- list(
    list(p = c(0.25, 0.75), r = 0.50), list(p = c(0.35, 0.65), r = 0.60),
    list(p = c(0.20, 0.80), r = 0.70), list(p = c(0.30, 0.70), r = 0.75),
    list(p = c(0.15, 0.35, 0.50), r = 0.50), list(p = c(0.20, 0.30, 0.50), r = 0.60),
    list(p = c(0.12, 0.33, 0.55), r = 0.65), list(p = c(0.25, 0.35, 0.40), r = 0.70),
    list(p = c(0.10, 0.20, 0.30, 0.40), r = 0.50), list(p = c(0.15, 0.20, 0.25, 0.40), r = 0.55),
    list(p = c(0.12, 0.22, 0.28, 0.38), r = 0.65), list(p = c(0.18, 0.24, 0.28, 0.30), r = 0.70)
  )
  for (i in seq_along(rel_templates)) {
    rt <- rel_templates[[i]]
    add_spec("related_urn", ((i - 1L) %% 2L) + 1L, rt$p, urn_r = rt$r, template_scale = Inf)
  }

  # Regime 4: Low-template dropout (12 samples, mix of unrelated & related)
  drop_templates <- list(
    list(p = c(0.10, 0.90), r = 0.00, B = 15), list(p = c(0.15, 0.85), r = 0.00, B = 12),
    list(p = c(0.08, 0.28, 0.64), r = 0.00, B = 20), list(p = c(0.12, 0.30, 0.58), r = 0.00, B = 15),
    list(p = c(0.10, 0.20, 0.30, 0.40), r = 0.00, B = 22), list(p = c(0.12, 0.88), r = 0.00, B = 10),
    list(p = c(0.15, 0.85), r = 0.50, B = 15), list(p = c(0.20, 0.80), r = 0.60, B = 12),
    list(p = c(0.10, 0.30, 0.60), r = 0.50, B = 18), list(p = c(0.12, 0.28, 0.60), r = 0.60, B = 20),
    list(p = c(0.10, 0.20, 0.30, 0.40), r = 0.50, B = 25), list(p = c(0.15, 0.25, 0.60), r = 0.55, B = 14)
  )
  for (i in seq_along(drop_templates)) {
    dt <- drop_templates[[i]]
    add_spec("low_template", ((i - 1L) %% 2L) + 1L, dt$p, urn_r = dt$r, template_scale = dt$B)
  }

  n_samples <- length(specs)
  sample_ids <- sprintf("P%03d", seq_len(n_samples))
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

      alleles <- integer(sp$coi)
      urn_cnt <- integer(a_l)
      for (k in seq_len(sp$coi)) {
        if (k == 1L || sp$urn_r <= 0.0) {
          probs <- af
        } else {
          probs <- ((1 - sp$urn_r) * af + sp$urn_r * urn_cnt) /
            (1 - sp$urn_r + (k - 1L) * sp$urn_r)
        }
        a_draw <- sample.int(a_l, 1L, prob = probs)
        alleles[k] <- a_draw
        urn_cnt[a_draw] <- urn_cnt[a_draw] + 1L
      }

      if (is.finite(sp$template_scale)) {
        n_mol <- stats::rpois(sp$coi, sp$template_scale * sp$p_true)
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
        keff <- (read_disp * w_tot) / (read_disp + w_tot + 1.0)
      } else {
        y <- numeric(a_l)
        for (k in seq_len(sp$coi)) y[alleles[k]] <- y[alleles[k]] + sp$p_true[k]
        keff <- read_disp
      }

      alpha <- keff * ((1 - eps_true) * y + eps_true / a_l) + 1e-12
      q_draw <- stats::rgamma(a_l, shape = alpha, rate = 1.0)
      q_draw <- q_draw / sum(q_draw)
      raw_counts <- as.integer(stats::rmultinom(1L, depth, q_draw))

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
    true_urn_r = vapply(specs, `[[`, numeric(1), "urn_r"),
    true_template_scale = vapply(specs, `[[`, numeric(1), "template_scale"),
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
    meta = list(read_disp = read_disp, min_reads_filter = min_reads_filter)
  )
}

# ----------------------------------------------------------------------------
# Simulator B: MOIRE unphased simulator (independent per-locus proportions)
# 48 samples x 30 loci x 8 alleles across 2 populations, COI in 1..5
# ----------------------------------------------------------------------------
simulate_unphased_cohort <- function(seed, n_loci = 30L, n_alleles = 8L,
                                     drift = 0.15, n_per_pop = 24L) {
  set.seed(seed)
  pop_freqs <- simulate_f_model_freqs(
    num_loci = n_loci, num_alleles = n_alleles, drift = drift, num_populations = 2L
  )
  # Draw COIs from ZTPoisson(2.0) truncated to 1..5 (matching Sim A support)
  draw_cois <- function(n) {
    probs <- stats::dpois(1:5, lambda = 2.0)
    probs <- probs / sum(probs)
    sample.int(5L, n, replace = TRUE, prob = probs)
  }
  c1 <- draw_cois(n_per_pop)
  c2 <- draw_cois(n_per_pop)
  s1 <- simulate_data(
    sample_cois = c1, num_samples = n_per_pop, allele_freqs = pop_freqs[[1L]],
    epsilon_pos = 0.005, epsilon_neg = 0.05,
    internal_relatedness_alpha = 1.0, internal_relatedness_beta = 3.0,
    within_host_evenness = 1.0, read_depth = c(400, 1200),
    detection_floor = 0.005, sample_ids = sprintf("U1_%02d", seq_len(n_per_pop))
  )
  s2 <- simulate_data(
    sample_cois = c2, num_samples = n_per_pop, allele_freqs = pop_freqs[[2L]],
    epsilon_pos = 0.005, epsilon_neg = 0.05,
    internal_relatedness_alpha = 1.0, internal_relatedness_beta = 3.0,
    within_host_evenness = 1.0, read_depth = c(400, 1200),
    detection_floor = 0.005, sample_ids = sprintf("U2_%02d", seq_len(n_per_pop))
  )
  comb <- combine_simulated_data(s1, s2)
  truth <- data.frame(
    sample_id = comb$sample_ids,
    pop = c(rep(1L, n_per_pop), rep(2L, n_per_pop)),
    true_coi = as.integer(comb$sample_cois),
    true_r = as.numeric(comb$sample_relatedness),
    stringsAsFactors = FALSE
  )
  list(data = comb, truth = truth)
}

# Helper to format mean [min, max] across replicates
fmt_mm <- function(x, digits = 3L) {
  if (all(is.na(x))) return("NA")
  sprintf(paste0("%.", digits, "f [%.", digits, "f, %.", digits, "f]"),
          mean(x, na.rm = TRUE), min(x, na.rm = TRUE), max(x, na.rm = TRUE))
}

# ----------------------------------------------------------------------------
# Run 3 Replicates of the 2x2 Cross-Simulator Evaluation
# ----------------------------------------------------------------------------
n_reps <- 3L
rep_seeds <- c(20261201L, 20261202L, 20261203L)
rows_2x2 <- list()
simA_rep1_cache <- NULL

for (rep_i in seq_len(n_reps)) {
  cat(sprintf("[Replicate %d/%d] Running Sim A (Phased) & Sim B (Unphased MOIRE)...\n", rep_i, n_reps))

  # --- Simulator A (Phased) ---
  cohA <- simulate_phased_cohort(seed = rep_seeds[[rep_i]])
  datA <- cohA$data
  trA <- cohA$truth
  polyA <- trA$true_coi >= 2L

  t0 <- proc.time()[["elapsed"]]
  fitA_m5 <- run_mcmc(
    datA, is_missing = datA$is_missing,
    num_populations = 2L, population_labels = trA$pop,
    max_coi = 5L, allow_relatedness = TRUE, count_observation = TRUE,
    detection_reads = cohA$meta$min_reads_filter,
    burnin = 400L, samples_per_chain = 400L, thin = 1L,
    pt_chains = 1L, verbose = FALSE, seed = 1000L + rep_i
  )
  ms_A_m5 <- (proc.time()[["elapsed"]] - t0) * 1000 / nrow(trA)

  t0 <- proc.time()[["elapsed"]]
  fitA_m20 <- run_mcmc(
    datA, is_missing = datA$is_missing,
    num_populations = 2L, population_labels = trA$pop,
    max_coi = 20L, allow_relatedness = TRUE, count_observation = TRUE,
    detection_reads = cohA$meta$min_reads_filter,
    burnin = 400L, samples_per_chain = 400L, thin = 1L,
    pt_chains = 1L, verbose = FALSE, seed = 2000L + rep_i
  )
  ms_A_m20 <- (proc.time()[["elapsed"]] - t0) * 1000 / nrow(trA)

  sA_m5 <- summarize_unphased_coi(fitA_m5)
  sA_m20 <- summarize_unphased_coi(fitA_m20)

  # Stage 6A non-oracle models using MOIRE's fitted AFs & ZTPoisson rate
  phA_free <- phase_samples(
    fit = fitA_m5, data = datA, max_coi = 5L, af_mode = "mean",
    dropout = TRUE, relatedness = TRUE, read_dispersion = "free",
    include_zero_read_loci = TRUE,
    is_samples = 1024L, is_max_samples = 2048L, num_draws = 300L,
    num_threads = 4L, seed = 3000L + rep_i
  )
  phA_auto <- phase_samples(
    fit = fitA_m5, data = datA, max_coi = 5L, af_mode = "mean",
    dropout = TRUE, relatedness = TRUE, read_dispersion = "auto",
    include_zero_read_loci = TRUE,
    is_samples = 1024L, is_max_samples = 2048L, num_draws = 300L,
    num_threads = 4L, seed = 3000L + rep_i
  )
  phA_rel <- phase_samples(
    fit = fitA_m5, data = datA, max_coi = 5L, af_mode = "mean",
    dropout = FALSE, relatedness = TRUE, read_dispersion = "free",
    is_samples = 1024L, is_max_samples = 2048L, num_draws = 300L,
    num_threads = 4L, seed = 3000L + rep_i
  )

  if (rep_i == 1L) {
    simA_rep1_cache <- list(fit = fitA_m5, dat = datA, truth = trA)
  }

  add_row <- function(sim_name, model_name, map_vec, mean_vec, tr_coi,
                      minor_hat = NULL, tr_minor = NULL, urn_r_hat = NULL, tr_urn_r = NULL,
                      k_hat = NULL, ms_per_s = NA_real_, est_disp = NA_real_) {
    poly <- tr_coi >= 2L
    rows_2x2[[length(rows_2x2) + 1L]] <<- data.frame(
      rep = rep_i,
      simulator = sim_name,
      model = model_name,
      coi_map_acc = mean(map_vec == tr_coi),
      coi_mean_rmse = sqrt(mean((mean_vec - tr_coi)^2)),
      coi_mean_mae = mean(abs(mean_vec - tr_coi)),
      minor_rmse = if (is.null(minor_hat)) NA_real_ else sqrt(mean((minor_hat[poly] - tr_minor[poly])^2)),
      urn_r_mae = if (is.null(urn_r_hat)) NA_real_ else mean(abs(urn_r_hat[poly] - tr_urn_r[poly]), na.rm = TRUE),
      psis_lt07 = if (is.null(k_hat)) NA_real_ else mean(k_hat < 0.70, na.rm = TRUE),
      psis_med = if (is.null(k_hat)) NA_real_ else stats::median(k_hat, na.rm = TRUE),
      ms_per_sample = ms_per_s,
      est_disp = est_disp,
      stringsAsFactors = FALSE
    )
  }

  add_row("SimA_Phased", "MOIRE_unphased (max_coi=5)", sA_m5$coi_map, sA_m5$post_coi_mean, trA$true_coi,
          ms_per_s = ms_A_m5)
  add_row("SimA_Phased", "MOIRE_unphased (max_coi=20)", sA_m20$coi_map, sA_m20$post_coi_mean, trA$true_coi,
          ms_per_s = ms_A_m20)
  add_row("SimA_Phased", "Stage6A rel-only (free disp)", phA_rel$samples$coi_map, phA_rel$samples$post_coi_mean,
          trA$true_coi, phA_rel$samples$minor_prop_mean, trA$true_minor,
          phA_rel$samples$urn_r_mean, trA$true_urn_r, phA_rel$samples$psis_k_hat,
          phA_rel$settings$total_runtime_ms / nrow(trA))
  add_row("SimA_Phased", "Stage6A drop+rel (free disp)", phA_free$samples$coi_map, phA_free$samples$post_coi_mean,
          trA$true_coi, phA_free$samples$minor_prop_mean, trA$true_minor,
          phA_free$samples$urn_r_mean, trA$true_urn_r, phA_free$samples$psis_k_hat,
          phA_free$settings$total_runtime_ms / nrow(trA))
  add_row("SimA_Phased", "Stage6A drop+rel (auto/est disp)", phA_auto$samples$coi_map, phA_auto$samples$post_coi_mean,
          trA$true_coi, phA_auto$samples$minor_prop_mean, trA$true_minor,
          phA_auto$samples$urn_r_mean, trA$true_urn_r, phA_auto$samples$psis_k_hat,
          phA_auto$settings$total_runtime_ms / nrow(trA),
          est_disp = phA_auto$settings$estimated_read_dispersion)

  # --- Simulator B (Unphased MOIRE) ---
  cohB <- simulate_unphased_cohort(seed = rep_seeds[[rep_i]] + 100L)
  datB <- cohB$data
  trB <- cohB$truth

  t0 <- proc.time()[["elapsed"]]
  fitB_m5 <- run_mcmc(
    datB, is_missing = datB$is_missing,
    num_populations = 2L, population_labels = trB$pop,
    max_coi = 5L, allow_relatedness = TRUE, count_observation = TRUE,
    burnin = 400L, samples_per_chain = 400L, thin = 1L,
    pt_chains = 1L, verbose = FALSE, seed = 4000L + rep_i
  )
  ms_B_m5 <- (proc.time()[["elapsed"]] - t0) * 1000 / nrow(trB)

  t0 <- proc.time()[["elapsed"]]
  fitB_m20 <- run_mcmc(
    datB, is_missing = datB$is_missing,
    num_populations = 2L, population_labels = trB$pop,
    max_coi = 20L, allow_relatedness = TRUE, count_observation = TRUE,
    burnin = 400L, samples_per_chain = 400L, thin = 1L,
    pt_chains = 1L, verbose = FALSE, seed = 5000L + rep_i
  )
  ms_B_m20 <- (proc.time()[["elapsed"]] - t0) * 1000 / nrow(trB)

  sB_m5 <- summarize_unphased_coi(fitB_m5)
  sB_m20 <- summarize_unphased_coi(fitB_m20)

  phB_rel <- phase_samples(
    fit = fitB_m5, data = datB, max_coi = 5L, af_mode = "mean",
    dropout = FALSE, relatedness = TRUE, read_dispersion = "free",
    is_samples = 1024L, is_max_samples = 2048L, num_draws = 300L,
    num_threads = 4L, seed = 6000L + rep_i
  )
  phB_drop_free <- phase_samples(
    fit = fitB_m5, data = datB, max_coi = 5L, af_mode = "mean",
    dropout = TRUE, relatedness = TRUE, read_dispersion = "free",
    include_zero_read_loci = TRUE,
    is_samples = 1024L, is_max_samples = 2048L, num_draws = 300L,
    num_threads = 4L, seed = 6000L + rep_i
  )
  phB_auto <- phase_samples(
    fit = fitB_m5, data = datB, max_coi = 5L, af_mode = "mean",
    dropout = TRUE, relatedness = TRUE, read_dispersion = "auto",
    include_zero_read_loci = TRUE,
    is_samples = 1024L, is_max_samples = 2048L, num_draws = 300L,
    num_threads = 4L, seed = 6000L + rep_i
  )

  add_row("SimB_Unphased", "MOIRE_unphased (max_coi=5)", sB_m5$coi_map, sB_m5$post_coi_mean, trB$true_coi,
          ms_per_s = ms_B_m5)
  add_row("SimB_Unphased", "MOIRE_unphased (max_coi=20)", sB_m20$coi_map, sB_m20$post_coi_mean, trB$true_coi,
          ms_per_s = ms_B_m20)
  add_row("SimB_Unphased", "Stage6A rel-only (free disp)", phB_rel$samples$coi_map, phB_rel$samples$post_coi_mean,
          trB$true_coi, k_hat = phB_rel$samples$psis_k_hat,
          ms_per_s = phB_rel$settings$total_runtime_ms / nrow(trB))
  add_row("SimB_Unphased", "Stage6A drop+rel (free disp)", phB_drop_free$samples$coi_map, phB_drop_free$samples$post_coi_mean,
          trB$true_coi, k_hat = phB_drop_free$samples$psis_k_hat,
          ms_per_s = phB_drop_free$settings$total_runtime_ms / nrow(trB))
  add_row("SimB_Unphased", "Stage6A drop+rel (auto/est disp)", phB_auto$samples$coi_map, phB_auto$samples$post_coi_mean,
          trB$true_coi, k_hat = phB_auto$samples$psis_k_hat,
          ms_per_s = phB_auto$settings$total_runtime_ms / nrow(trB),
          est_disp = phB_auto$settings$estimated_read_dispersion)
}

raw_2x2 <- do.call(rbind, rows_2x2)

# Aggregate mean [min, max] across the 3 replicates
agg_keys <- unique(raw_2x2[, c("simulator", "model")])
summary_2x2 <- do.call(rbind, lapply(seq_len(nrow(agg_keys)), function(k) {
  sub <- raw_2x2[raw_2x2$simulator == agg_keys$simulator[k] & raw_2x2$model == agg_keys$model[k], ]
  data.frame(
    simulator = agg_keys$simulator[k],
    model = agg_keys$model[k],
    coi_map_acc = fmt_mm(sub$coi_map_acc, 3L),
    coi_mean_rmse = fmt_mm(sub$coi_mean_rmse, 3L),
    minor_rmse = fmt_mm(sub$minor_rmse, 4L),
    urn_r_mae = fmt_mm(sub$urn_r_mae, 3L),
    psis_lt07 = fmt_mm(100 * sub$psis_lt07, 1L),
    psis_med = fmt_mm(sub$psis_med, 3L),
    ms_per_sample = fmt_mm(sub$ms_per_sample, 1L),
    est_disp = fmt_mm(sub$est_disp, 1L),
    stringsAsFactors = FALSE
  )
}))

cat("\n=== 2x2 Cross-Simulator Summary (3 Replicates, mean [min, max], NO Oracle Inputs) ===\n")
print(summary_2x2, row.names = FALSE, right = FALSE)

# ----------------------------------------------------------------------------
# Proportion-Prior Sensitivity Check (Sim A Replicate 1, non-oracle auto disp)
# ----------------------------------------------------------------------------
cat("\n[Prior Sensitivity] Running Logistic-Normal & Dirichlet prior sweep on Sim A Rep 1...\n")
prior_grid <- list(
  list(kind = "logistic_normal", param = 0.75),
  list(kind = "logistic_normal", param = 1.25),
  list(kind = "logistic_normal", param = 2.00),
  list(kind = "dirichlet", param = 0.50),
  list(kind = "dirichlet", param = 1.00),
  list(kind = "dirichlet", param = 2.00)
)
tr1 <- simA_rep1_cache$truth
poly1 <- tr1$true_coi >= 2L
prior_rows <- lapply(prior_grid, function(pg) {
  ph <- phase_samples(
    fit = simA_rep1_cache$fit, data = simA_rep1_cache$dat,
    max_coi = 5L, af_mode = "mean",
    dropout = TRUE, relatedness = TRUE, read_dispersion = "auto",
    include_zero_read_loci = TRUE,
    proportion_prior = pg$kind, proportion_prior_param = pg$param,
    is_samples = 1024L, is_max_samples = 2048L, num_draws = 300L,
    num_threads = 4L, seed = 7001L
  )
  s <- ph$samples
  data.frame(
    prior = pg$kind,
    param = pg$param,
    coi_map_acc = mean(s$coi_map == tr1$true_coi),
    coi_mean_rmse = sqrt(mean((s$post_coi_mean - tr1$true_coi)^2)),
    minor_rmse = sqrt(mean((s$minor_prop_mean[poly1] - tr1$true_minor[poly1])^2)),
    urn_r_mae = mean(abs(s$urn_r_mean[poly1] - tr1$true_urn_r[poly1]), na.rm = TRUE),
    psis_lt07_pct = 100 * mean(s$psis_k_hat < 0.70, na.rm = TRUE),
    psis_med = stats::median(s$psis_k_hat, na.rm = TRUE),
    est_disp = ph$settings$estimated_read_dispersion,
    stringsAsFactors = FALSE
  )
})
prior_tab <- do.call(rbind, prior_rows)
cat("\n=== Proportion-Prior Sensitivity Check (Sim A Rep 1, drop+rel, auto/est disp) ===\n")
print(prior_tab, digits = 3, row.names = FALSE)

out_path <- "data-raw/phased_read_counts/benchmark_results.rds"
saveRDS(list(
  raw_2x2 = raw_2x2,
  summary_2x2 = summary_2x2,
  prior_sensitivity = prior_tab
), out_path)
cat(sprintf("\nSaved benchmark results to %s\n", out_path))
