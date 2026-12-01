# Head-to-head ESS / CPU-second benchmark for `freq_sampler = "nuts"` vs
# polynomial-cached `"salt"`, always run on an optimized install
# (`R CMD INSTALL --preclean -l <tmpdir> .`).
#
# Measures ESS across ALL alleles at ALL loci (including rare alleles and true
# global p_min; zero-variance traces score 0 rather than being silently dropped)
# across >= 4 independent single-threaded child processes, reporting mean and
# per-seed [min, max] spread for paired NUTS / SALT ratios. On unlabelled K > 1,
# reports label-invariant quantities (p_anc, drift hypers, sorted F_k, llik,
# occupied-population count) plus ECR-aligned allele frequencies on active
# populations.
#
# Scenarios:
#   1. Zambezi K = 1 (N = 457, 26 loci, 7-35 alleles)
#   2a. Namibia K = 4 known-site F-model (4 HealthDistricts, stratified N = 600)
#   2b. Zambezi K = 4 unlabelled F-model (N = 457; label-invariant + ECR)
#   3. Namibia K = 8 known-site F-model (8 largest HealthFacilities, N = 600)
#   4. Simulated microhaplotype A_l-crossover panel: A_l = 5, 15, 25, 40
#      (K = 1 and K = 3 known-site F-model)
#   5. Low-drift (F ~ 0.01) F-model funnel stress test (K = 4 sites, L = 20,
#      A_l = 10)
#
# Usage:
#   Rscript data-raw/profiling/f_model_nuts_bench.R <lib_opt> [--seeds=4]

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) {
  stop("Usage: Rscript data-raw/profiling/f_model_nuts_bench.R <lib_opt> [--seeds=4]")
}
lib_opt <- args[1]
seeds_arg <- grep("^--seeds=", args, value = TRUE)
n_seeds <- if (length(seeds_arg)) as.integer(sub(".*=", "", seeds_arg)) else 4L
seeds <- seq_len(n_seeds)

suppressMessages(library(moire, lib.loc = lib_opt))

# Never silently drop frozen / zero-variance traces: score them as 0.
strict_ess <- function(x) {
  if (length(x) < 10L) return(0)
  v <- var(x)
  if (!is.finite(v) || v <= 0) return(0)
  e <- as.numeric(coda::effectiveSize(x))
  if (!is.finite(e) || e < 0) 0 else e
}

bench_arm <- function(label, data, extra_args, sampler, burnin, draws,
                      opt_joint = NULL, opt_nc = NULL, unlabelled = FALSE,
                      seeds_vec = seeds) {
  res <- parallel::mclapply(seeds_vec, function(sd) {
    old_j <- getOption("moire.freq_nuts_joint")
    old_nc <- getOption("moire.freq_nuts_noncentered")
    on.exit(options(moire.freq_nuts_joint = old_j,
                    moire.freq_nuts_noncentered = old_nc), add = TRUE)
    options(moire.freq_nuts_joint = opt_joint,
            moire.freq_nuts_noncentered = opt_nc)

    a <- c(list(data = data, is_missing = data$is_missing,
                burnin = burnin, samples_per_chain = draws, thin = 1L,
                pt_chains = 1, verbose = FALSE, seed = 100L + sd,
                freq_sampler = sampler), extra_args)
    t0 <- proc.time()
    fit <- do.call(run_mcmc, a)
    dt <- (proc.time() - t0)[["user.self"]]
    ch <- fit$chains[[1]]

    # On unlabelled K > 1, align populations via ECR and summarize active
    # populations (mean weight >= 0.05) + strictly label-invariant quantities.
    if (unlabelled) {
      fit_rel <- relabel_populations(fit)
      ch_rel <- fit_rel$chains[[1]]
      w_mat <- do.call(rbind, ch_rel$population_weights)
      active_pops <- which(colMeans(w_mat) >= 0.05)
      if (!length(active_pops)) active_pops <- which.max(colMeans(w_mat))
      freq_source <- ch_rel$allele_freqs[active_pops]
      # Label-invariant sorted drifts across K populations at each step.
      f_mat <- do.call(cbind, ch$population_drift)
      f_sorted <- t(apply(f_mat, 1L, sort))
      drift_ess <- vapply(seq_len(ncol(f_sorted)),
                          function(j) strict_ess(f_sorted[, j]), numeric(1))
      z_mat <- do.call(rbind, ch$population_labels)
      occ_trace <- apply(z_mat, 2L, function(col) length(unique(col)))
      occ_ess <- strict_ess(occ_trace)
    } else {
      freq_source <- ch$allele_freqs
      drift_ess <- if (length(ch$population_drift) > 0L) {
        vapply(ch$population_drift, strict_ess, numeric(1))
      } else numeric(0)
      occ_ess <- NA_real_
    }

    # ALL alleles across ALL loci (no locus cap, no common-allele subset).
    freq_ess <- numeric(0)
    zero_var <- 0L
    for (k in seq_along(freq_source)) {
      for (l in seq_along(freq_source[[k]])) {
        m <- do.call(rbind, freq_source[[k]][[l]])
        es <- vapply(seq_len(ncol(m)), function(j) strict_ess(m[, j]), numeric(1))
        zero_var <- zero_var + sum(es == 0)
        freq_ess <- c(freq_ess, es)
      }
    }

    anc_ess <- numeric(0)
    if (length(ch$ancestral_freqs) > 0L) {
      for (l in seq_along(ch$ancestral_freqs)) {
        m <- do.call(rbind, ch$ancestral_freqs[[l]])
        anc_ess <- c(anc_ess, vapply(seq_len(ncol(m)),
                                     function(j) strict_ess(m[, j]), numeric(1)))
      }
    }

    dmean_ess <- if (length(ch$population_drift_mean) > 0L) {
      strict_ess(ch$population_drift_mean)
    } else NA_real_
    dconc_ess <- if (length(ch$population_drift_concentration) > 0L) {
      strict_ess(ch$population_drift_concentration)
    } else NA_real_

    div_rate <- NA_real_
    infeas_total <- 0L
    if (!is.null(ch$freq_nuts_diagnostics)) {
      dg <- ch$freq_nuts_diagnostics
      div_total <- 0L
      att_total <- 0L
      for (nm in names(dg)) {
        item <- dg[[nm]]
        if (!is.null(item$infeasible_starts)) {
          infeas_total <- infeas_total + as.integer(item$infeasible_starts)
        }
        if (!is.null(item$attempts) && item$attempts > 0L) {
          div_total <- div_total + as.integer(item$divergences)
          att_total <- att_total + as.integer(item$attempts)
        }
      }
      if (att_total > 0L) div_rate <- div_total / att_total
    }

    list(
      seed = sd,
      secs = dt,
      ms_per_sweep = 1000 * dt / (burnin + draws),
      llik_s = strict_ess(ch$llik_sample) / dt,
      p_med_s = median(freq_ess) / dt,
      p_q10_s = as.numeric(quantile(freq_ess, 0.10)) / dt,
      p_min_s = min(freq_ess) / dt,
      p_med = median(freq_ess),
      zero_var = zero_var,
      anc_med_s = if (length(anc_ess)) median(anc_ess) / dt else NA_real_,
      anc_min_s = if (length(anc_ess)) min(anc_ess) / dt else NA_real_,
      F_med_s = if (length(drift_ess)) median(drift_ess) / dt else NA_real_,
      F_min_s = if (length(drift_ess)) min(drift_ess) / dt else NA_real_,
      F_med = if (length(drift_ess)) median(drift_ess) else NA_real_,
      Fmu_s = if (is.finite(dmean_ess)) dmean_ess / dt else NA_real_,
      Fk_s = if (is.finite(dconc_ess)) dconc_ess / dt else NA_real_,
      occ_s = if (is.finite(occ_ess)) occ_ess / dt else NA_real_,
      div_pct = if (is.finite(div_rate)) 100 * div_rate else NA_real_,
      infeas = infeas_total
    )
  }, mc.cores = min(4L, length(seeds_vec)))

  vec <- function(f) vapply(res, `[[`, numeric(1), f)
  mn <- function(f) {
    v <- vec(f)
    if (all(is.na(v))) NA_real_ else mean(v)
  }
  row <- data.frame(
    arm = label,
    cpu_s = round(mn("secs"), 2),
    ms_swp = round(mn("ms_per_sweep"), 2),
    p_med_s = round(mn("p_med_s"), 2),
    p_q10_s = round(mn("p_q10_s"), 2),
    p_min_s = round(mn("p_min_s"), 2),
    anc_med_s = round(mn("anc_med_s"), 2),
    F_med_s = round(mn("F_med_s"), 2),
    F_min_s = round(mn("F_min_s"), 2),
    Fmu_s = round(mn("Fmu_s"), 2),
    Fk_s = round(mn("Fk_s"), 2),
    llik_s = round(mn("llik_s"), 2),
    zero_v = as.integer(sum(vec("zero_var"))),
    infeas = as.integer(sum(vec("infeas"))),
    div_pct = round(mn("div_pct"), 2),
    stringsAsFactors = FALSE
  )
  list(row = row, per_seed = res)
}

fmt_ratio <- function(num_res, den_res, field) {
  a <- vapply(num_res$per_seed, `[[`, numeric(1), field)
  b <- vapply(den_res$per_seed, `[[`, numeric(1), field)
  if (all(is.na(a)) || all(is.na(b))) return("—")
  if (any(b <= 0)) {
    return(sprintf("%.2fx (raw mean; min-den=0)", mean(a) / max(mean(b), 1e-12)))
  }
  r <- a / b
  sprintf("%.2fx [%.2f-%.2f]", mean(r), min(r), max(r))
}

run_scenario <- function(title, arms) {
  cat("\n======================================================================\n")
  cat(title, "\n")
  cat("======================================================================\n")
  df <- do.call(rbind, lapply(arms, `[[`, "row"))
  print(df, row.names = FALSE)
  base_arm <- arms[[1]]
  if (length(arms) >= 2L) {
    cat("\nPaired per-seed speedup vs ", base_arm$row$arm, " (mean [min-max]):\n", sep = "")
    for (i in 2:length(arms)) {
      a <- arms[[i]]
      cat(sprintf(
        "  %-18s | p_med: %-18s | p_q10: %-18s | p_min: %-18s | anc: %-18s | F_med: %-18s | F_min: %-18s\n",
        a$row$arm,
        fmt_ratio(a, base_arm, "p_med_s"),
        fmt_ratio(a, base_arm, "p_q10_s"),
        fmt_ratio(a, base_arm, "p_min_s"),
        fmt_ratio(a, base_arm, "anc_med_s"),
        fmt_ratio(a, base_arm, "F_med_s"),
        fmt_ratio(a, base_arm, "F_min_s")
      ))
    }
  }
  flush.console()
  invisible(arms)
}

# ---------------------------------------------------------------------------
# 1. Zambezi K = 1 (N = 457, 26 loci, 7-35 alleles) & Namibia K = 4, K = 8
# ---------------------------------------------------------------------------
long <- as.data.frame(moire::namibia_data)
zamb_long <- long[long$Region == "Zambezi", ]
zamb_data <- load_long_form_data(zamb_long[, c("sample_id", "locus", "allele")])

run_scenario("1. Zambezi K = 1 (N = 457, 26 loci, ALL alleles; 500 burn + 1000 draws)", list(
  bench_arm("salt", zamb_data, list(), "salt", 500L, 1000L),
  bench_arm("nuts", zamb_data, list(), "nuts", 500L, 1000L)
))

# Stratified 150 samples per HealthDistrict (K = 4, N = 600)
u_all <- long[!duplicated(long$sample_id), ]
set.seed(10)
k4_ids <- unlist(lapply(split(u_all$sample_id, u_all$HealthDistrict), function(v) {
  sample(v, min(150L, length(v)))
}))
k4_long <- long[long$sample_id %in% k4_ids, ]
k4_data <- load_long_form_data(k4_long[, c("sample_id", "locus", "allele")])
k4_meta <- u_all[match(k4_data$sample_ids, as.character(u_all$sample_id)), ]
k4_sites <- k4_meta$HealthDistrict

run_scenario("2a. Namibia K = 4 known sites F-model (4 HealthDistricts, N = 600, ALL alleles; 500+1000)", list(
  bench_arm("salt", k4_data, list(population_labels = k4_sites), "salt", 500L, 1000L),
  bench_arm("nuts_default", k4_data, list(population_labels = k4_sites), "nuts", 500L, 1000L)
))

# Zambezi K = 4 unlabelled mixture (N = 457): label-invariant + ECR aligned
run_scenario("2b. Zambezi K = 4 unlabelled F-model (N = 457, label-invariant + ECR; 500+1000)", list(
  bench_arm("salt", zamb_data, list(num_populations = 4L), "salt", 500L, 1000L, unlabelled = TRUE),
  bench_arm("nuts_default", zamb_data, list(num_populations = 4L), "nuts", 500L, 1000L, unlabelled = TRUE)
))

# Namibia K = 8 known sites (8 largest HealthFacilities, up to 75 samples/site)
fac_counts <- sort(table(u_all$HealthFacility), decreasing = TRUE)
top8_fac <- names(fac_counts)[seq_len(8L)]
set.seed(11)
k8_ids <- unlist(lapply(top8_fac, function(fac) {
  v <- u_all$sample_id[u_all$HealthFacility == fac]
  sample(v, min(75L, length(v)))
}))
k8_long <- long[long$sample_id %in% k8_ids, ]
k8_data <- load_long_form_data(k8_long[, c("sample_id", "locus", "allele")])
k8_meta <- u_all[match(k8_data$sample_ids, as.character(u_all$sample_id)), ]
k8_sites <- k8_meta$HealthFacility

run_scenario("3. Namibia K = 8 known sites F-model (8 HealthFacilities, N = 600, ALL alleles; 500+1000)", list(
  bench_arm("salt", k8_data, list(population_labels = k8_sites), "salt", 500L, 1000L),
  bench_arm("nuts_default", k8_data, list(population_labels = k8_sites), "nuts", 500L, 1000L)
))

# ---------------------------------------------------------------------------
# 4. Simulated microhaplotype A_l-crossover panel: A_l = 5, 15, 25, 40
# ---------------------------------------------------------------------------
sim_panel_k1 <- function(a_l, n = 150L, n_loci = 10L) {
  set.seed(1000L + a_l)
  simulate_data(
    coi_rate = 2.5, num_samples = n,
    locus_freq_alphas = replicate(n_loci, rep(1, a_l), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.08
  )
}

sim_panel_fmodel <- function(a_l, k_pops = 3L, n_per_pop = 50L, n_loci = 10L,
                             f_true = 0.08, seed = 2000L + a_l) {
  set.seed(seed)
  theta <- (1 - f_true) / f_true
  p_anc <- lapply(seq_len(n_loci), function(l) {
    g <- rgamma(a_l, 1, 1)
    setNames(g / sum(g), paste0("L", l, "_", seq_len(a_l)))
  })
  names(p_anc) <- paste0("L", seq_len(n_loci))
  sims <- lapply(seq_len(k_pops), function(k) {
    af <- lapply(seq_len(n_loci), function(l) {
      g <- rgamma(a_l, pmax(theta * p_anc[[l]], 0.05), 1)
      p <- pmax(g / sum(g), 1e-4)
      setNames(p / sum(p), names(p_anc[[l]]))
    })
    names(af) <- names(p_anc)
    simulate_data(
      coi_rate = 2.5, num_samples = n_per_pop,
      epsilon_pos = 0.01, epsilon_neg = 0.08,
      allele_freqs = af,
      sample_ids = paste0("P", k, "_", seq_len(n_per_pop))
    )
  })
  do.call(combine_simulated_data, sims)
}

for (a_l in c(5L, 15L, 25L, 40L)) {
  sim <- sim_panel_k1(a_l)
  run_scenario(sprintf("4a. Simulated K = 1, A_l = %02d (N = 150, L = 10, ALL alleles; 400+1000)", a_l), list(
    bench_arm("salt", sim, list(max_coi = 10), "salt", 400L, 1000L),
    bench_arm("nuts", sim, list(max_coi = 10), "nuts", 400L, 1000L)
  ))
}

for (a_l in c(5L, 15L, 25L, 40L)) {
  sim <- sim_panel_fmodel(a_l, k_pops = 3L, n_per_pop = 50L, n_loci = 10L, f_true = 0.08)
  ea <- list(population_labels = sim$group, max_coi = 10)
  run_scenario(sprintf("4b. Simulated K = 3 known-site F-model, A_l = %02d (F = 0.08, N = 150, L = 10, ALL alleles)", a_l), list(
    bench_arm("salt", sim, ea, "salt", 400L, 1000L),
    bench_arm("nuts_default", sim, ea, "nuts", 400L, 1000L)
  ))
}

# ---------------------------------------------------------------------------
# 5. Low-drift (F ~ 0.01) F-model funnel stress test
# ---------------------------------------------------------------------------
sim_funnel <- sim_panel_fmodel(
  a_l = 10L, k_pops = 4L, n_per_pop = 40L, n_loci = 20L,
  f_true = 0.01, seed = 9001L
)
ea_funnel <- list(population_labels = sim_funnel$group, max_coi = 10,
                  hierarchical_drift = TRUE, sample_ancestral = TRUE)
run_scenario("5. Low-drift Funnel Stress Test (F_true = 0.01, K = 4 sites, N = 160, L = 20, A_l = 10, ALL alleles; 500+1500)", list(
  bench_arm("salt", sim_funnel, ea_funnel, "salt", 500L, 1500L),
  bench_arm("nuts_cent_only", sim_funnel, ea_funnel, "nuts", 500L, 1500L, TRUE, FALSE),
  bench_arm("nuts_default", sim_funnel, ea_funnel, "nuts", 500L, 1500L)
))
