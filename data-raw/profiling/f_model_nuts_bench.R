# Head-to-head ESS / CPU-second benchmark for `freq_sampler = "nuts"` vs
# polynomial-cached `"salt"`, always run on an optimized install
# (`R CMD INSTALL --preclean -l <tmpdir> .`).
#
# Scenarios (each >= 4 independent chains across seeds, timed by CPU user time):
#   1. Namibia / Zambezi K = 1 (Zambezi N = 457, 26 loci, 7-35 alleles)
#   2. Namibia K = 4 known-site F-model (4 HealthDistricts, stratified N = 600)
#      & K = 4 unlabelled F-model (Zambezi N = 457)
#   3. Namibia K = 8 known-site F-model (8 largest HealthFacilities, N = 600)
#   4. Simulated microhaplotype A_l-crossover panel: A_l = 5, 15, 25, 40
#      (K = 1 and K = 3 known-site F-model, pinpointing exact crossover)
#   5. Low-drift (F ~ 0.01) F-model funnel stress test (K = 4 sites, L = 20,
#      A_l = 10): SALT vs NUTS (centered drift only) vs NUTS (centered + NC)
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

safe_ess <- function(x) {
  if (length(x) < 10 || !is.finite(var(x)) || var(x) <= 0) return(NA_real_)
  as.numeric(coda::effectiveSize(x))
}

# Run one chain in a dedicated child process via mclapply so user.self CPU time
# is isolated per chain without cross-chain contention.
bench_arm <- function(label, data, extra_args, sampler, burnin, draws,
                      opt_joint = NULL, opt_nc = NULL, seeds_vec = seeds) {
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

    # Allele frequency ESS across all loci (commonest + mid + rare allele per locus)
    freq_ess <- numeric(0)
    for (k in seq_along(ch$allele_freqs)) {
      n_loc <- length(ch$allele_freqs[[k]])
      loc_idx <- seq_len(min(n_loc, 12L))
      for (l in loc_idx) {
        m <- do.call(rbind, ch$allele_freqs[[k]][[l]])
        o <- order(colMeans(m))
        picks <- unique(c(o[length(o)], o[max(1L, ceiling(length(o) / 2))],
                          o[max(1L, length(o) - 3L)]))
        freq_ess <- c(freq_ess, vapply(picks, function(j) safe_ess(m[, j]), numeric(1)))
      }
    }

    anc_ess <- numeric(0)
    if (length(ch$ancestral_freqs) > 0) {
      n_loc <- length(ch$ancestral_freqs)
      for (l in seq_len(min(n_loc, 12L))) {
        m <- do.call(rbind, ch$ancestral_freqs[[l]])
        o <- order(colMeans(m))
        picks <- unique(c(o[length(o)], o[max(1L, ceiling(length(o) / 2))]))
        anc_ess <- c(anc_ess, vapply(picks, function(j) safe_ess(m[, j]), numeric(1)))
      }
    }

    drift_ess <- if (length(ch$population_drift) > 0) {
      vapply(ch$population_drift, safe_ess, numeric(1))
    } else numeric(0)

    dmean_ess <- if (length(ch$population_drift_mean) > 0) {
      safe_ess(ch$population_drift_mean)
    } else NA_real_

    dconc_ess <- if (length(ch$population_drift_concentration) > 0) {
      safe_ess(ch$population_drift_concentration)
    } else NA_real_

    div_rate <- NA_real_
    div_total <- 0L
    att_total <- 0L
    if (!is.null(ch$freq_nuts_diagnostics)) {
      dg <- ch$freq_nuts_diagnostics
      for (nm in names(dg)) {
        item <- dg[[nm]]
        if (!is.null(item$attempts) && item$attempts > 0) {
          div_total <- div_total + item$divergences
          att_total <- att_total + item$attempts
        }
      }
      if (att_total > 0) div_rate <- div_total / att_total
    }

    list(
      secs = dt,
      ms_per_sweep = 1000 * dt / (burnin + draws),
      llik_ess = safe_ess(ch$llik_sample),
      mcoi_ess = safe_ess(unlist(ch$mean_coi)),
      freq_med = median(freq_ess, na.rm = TRUE),
      freq_min = min(freq_ess, na.rm = TRUE),
      anc_med = if (length(anc_ess)) median(anc_ess, na.rm = TRUE) else NA_real_,
      drift_med = if (length(drift_ess)) median(drift_ess, na.rm = TRUE) else NA_real_,
      drift_min = if (length(drift_ess)) min(drift_ess, na.rm = TRUE) else NA_real_,
      dmean_ess = dmean_ess,
      dconc_ess = dconc_ess,
      div_rate = div_rate,
      div_total = div_total,
      att_total = att_total
    )
  }, mc.cores = min(4L, length(seeds_vec)))

  med <- function(f) median(vapply(res, `[[`, numeric(1), f), na.rm = TRUE)
  secs <- mean(vapply(res, `[[`, numeric(1), "secs"))
  data.frame(
    arm = label,
    cpu_s = round(secs, 2),
    ms_swp = round(med("ms_per_sweep"), 2),
    p_ess_s = round(med("freq_med") / secs, 2),
    p_min_s = round(med("freq_min") / secs, 2),
    anc_ess_s = round(med("anc_med") / secs, 2),
    F_ess_s = round(med("drift_med") / secs, 2),
    F_min_s = round(med("drift_min") / secs, 2),
    Fmu_ess_s = round(med("dmean_ess") / secs, 2),
    Fk_ess_s = round(med("dconc_ess") / secs, 2),
    llik_ess_s = round(med("llik_ess") / secs, 2),
    p_ess = round(med("freq_med"), 1),
    F_ess = round(med("drift_med"), 1),
    div_pct = round(100 * med("div_rate"), 2),
    stringsAsFactors = FALSE
  )
}

run_scenario <- function(title, rows) {
  cat("\n======================================================================\n")
  cat(title, "\n")
  cat("======================================================================\n")
  df <- do.call(rbind, rows)
  print(df, row.names = FALSE)
  flush.console()
  invisible(df)
}

# ---------------------------------------------------------------------------
# 1. Zambezi K = 1 (N = 457, 26 loci, 7-35 alleles) & Namibia K = 4, K = 8
# ---------------------------------------------------------------------------
long <- as.data.frame(moire::namibia_data)
zamb_long <- long[long$Region == "Zambezi", ]
zamb_data <- load_long_form_data(zamb_long[, c("sample_id", "locus", "allele")])

run_scenario("1. Zambezi K = 1 (N = 457, 26 loci, 7-35 alleles; 500 burn + 1000 draws)", list(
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

run_scenario("2a. Namibia K = 4 known sites F-model (4 HealthDistricts, N = 600; 500 burn + 1000 draws)", list(
  bench_arm("salt", k4_data, list(population_labels = k4_sites), "salt", 500L, 1000L),
  bench_arm("nuts_joint_nc", k4_data, list(population_labels = k4_sites), "nuts", 500L, 1000L, TRUE, TRUE),
  bench_arm("nuts_blocked_nc", k4_data, list(population_labels = k4_sites), "nuts", 500L, 1000L, FALSE, TRUE),
  bench_arm("nuts_joint_cent", k4_data, list(population_labels = k4_sites), "nuts", 500L, 1000L, TRUE, FALSE)
))

# Zambezi K = 4 unlabelled mixture (N = 457)
run_scenario("2b. Zambezi K = 4 unlabelled F-model (N = 457; 500 burn + 1000 draws)", list(
  bench_arm("salt", zamb_data, list(num_populations = 4L), "salt", 500L, 1000L),
  bench_arm("nuts_nc", zamb_data, list(num_populations = 4L), "nuts", 500L, 1000L, TRUE, TRUE),
  bench_arm("nuts_cent", zamb_data, list(num_populations = 4L), "nuts", 500L, 1000L, TRUE, FALSE)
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

run_scenario("3. Namibia K = 8 known sites F-model (8 HealthFacilities, N = 600; 500 burn + 1000 draws)", list(
  bench_arm("salt", k8_data, list(population_labels = k8_sites), "salt", 500L, 1000L),
  bench_arm("nuts_joint_nc", k8_data, list(population_labels = k8_sites), "nuts", 500L, 1000L, TRUE, TRUE),
  bench_arm("nuts_blocked_nc", k8_data, list(population_labels = k8_sites), "nuts", 500L, 1000L, FALSE, TRUE),
  bench_arm("nuts_joint_cent", k8_data, list(population_labels = k8_sites), "nuts", 500L, 1000L, TRUE, FALSE)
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

cat("\n======================================================================\n")
cat("4a. Simulated A_l Crossover Panel: K = 1 (N = 150, L = 10; 400 burn + 1000 draws)\n")
cat("======================================================================\n")
k1_cross <- list()
for (a_l in c(5L, 15L, 25L, 40L)) {
  sim <- sim_panel_k1(a_l)
  r_salt <- bench_arm(sprintf("A=%02d_salt", a_l), sim, list(max_coi = 10), "salt", 400L, 1000L)
  r_nuts <- bench_arm(sprintf("A=%02d_nuts", a_l), sim, list(max_coi = 10), "nuts", 400L, 1000L)
  k1_cross <- c(k1_cross, list(r_salt, r_nuts))
}
print(do.call(rbind, k1_cross), row.names = FALSE)
flush.console()

cat("\n======================================================================\n")
cat("4b. Simulated A_l Crossover Panel: K = 3 known-site F-model (F = 0.08, N = 150, L = 10)\n")
cat("======================================================================\n")
k3_cross <- list()
for (a_l in c(5L, 15L, 25L, 40L)) {
  sim <- sim_panel_fmodel(a_l, k_pops = 3L, n_per_pop = 50L, n_loci = 10L, f_true = 0.08)
  ea <- list(population_labels = sim$group, max_coi = 10)
  r_salt <- bench_arm(sprintf("A=%02d_salt", a_l), sim, ea, "salt", 400L, 1000L)
  r_nuts <- bench_arm(sprintf("A=%02d_nuts", a_l), sim, ea, "nuts", 400L, 1000L, TRUE, TRUE)
  r_blk  <- bench_arm(sprintf("A=%02d_blk",  a_l), sim, ea, "nuts", 400L, 1000L, FALSE, TRUE)
  k3_cross <- c(k3_cross, list(r_salt, r_nuts, r_blk))
}
print(do.call(rbind, k3_cross), row.names = FALSE)
flush.console()

# ---------------------------------------------------------------------------
# 5. Low-drift (F ~ 0.01) F-model funnel stress test
# ---------------------------------------------------------------------------
sim_funnel <- sim_panel_fmodel(
  a_l = 10L, k_pops = 4L, n_per_pop = 40L, n_loci = 20L,
  f_true = 0.01, seed = 9001L
)
ea_funnel <- list(population_labels = sim_funnel$group, max_coi = 10,
                  hierarchical_drift = TRUE, sample_ancestral = TRUE)
run_scenario("5. Low-drift Funnel Stress Test (F_true = 0.01, K = 4 sites, N = 160, L = 20, A_l = 10; 500 burn + 1500 draws)", list(
  bench_arm("salt", sim_funnel, ea_funnel, "salt", 500L, 1500L),
  bench_arm("nuts_joint_cent", sim_funnel, ea_funnel, "nuts", 500L, 1500L, TRUE, FALSE),
  bench_arm("nuts_joint_nc", sim_funnel, ea_funnel, "nuts", 500L, 1500L, TRUE, TRUE),
  bench_arm("nuts_blocked_nc", sim_funnel, ea_funnel, "nuts", 500L, 1500L, FALSE, TRUE)
))
