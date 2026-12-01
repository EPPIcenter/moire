# Benchmark: Exact EGF latent-genotype marginalization (marginalize_latents = TRUE)
# vs unmarginalized baseline (marginalize_latents = FALSE).
#
# Measures ESS/CPU-second for:
#   e_i (effective COI), m_i (COI), eps_neg, eps_pos, p (allele frequencies),
#   z (population membership / log-likelihood), mean_coi, and ill-conditioned
#   start counts.
#
# Panels:
#   1. Simulated panels with A_l in {5, 15, 30} (K = 1 related strains,
#      and K = 3 multi-population related strains).
#   2. Real data: Zambezi (namibia_data, Region == "Zambezi") under:
#      (a) K = 1 related strains,
#      (b) K = 3 unlabelled populations + related strains,
#      (c) Paper config (known sites + site_field + clone_sharing + clone_families + 2 parents).
#
# Run from the package root against an R CMD INSTALL --preclean library:
#   Rscript data-raw/profiling/egf_marginal_bench.R <lib> [--seeds=2]

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) as.integer(sub(".*=", "", hit)) else default
}
pos <- grep("^--", args, value = TRUE, invert = TRUE)
lib <- if (length(pos) >= 1L) pos[1L] else .libPaths()[1L]
seeds <- opt("seeds", 2L)

suppressMessages(library(moire, lib.loc = lib))

safe_ess <- function(x) {
  x <- as.matrix(x)
  apply(x, 2, function(v) {
    if (all(is.finite(v)) && stats::var(v) > 0) coda::effectiveSize(v) else NA_real_
  })
}

# Measure ill-conditioned start count using max_initialization_tries = 0 across
# random seeds (succeeds iff initial start is finite).
count_ill_starts <- function(data, opts, n_trials = 20L) {
  ill <- 0L
  for (s in seq_len(n_trials)) {
    o <- opts
    o$burnin <- 0L; o$samples_per_chain <- 1L; o$pt_chains <- 1L
    o$max_initialization_tries <- 0L; o$seed <- 5000L + s; o$verbose <- FALSE
    res <- tryCatch(
      {
        do.call(run_mcmc, c(list(data), o))
        FALSE
      },
      error = function(e) TRUE
    )
    if (res) ill <- ill + 1L
  }
  ill
}

extract_metrics <- function(fit, cpu_sec, num_populations = 1L) {
  ch <- fit$chains[[1]]
  n_samp <- length(ch$coi)
  set.seed(2)
  picked <- sample(n_samp, min(30L, n_samp))
  ecoi_mat <- sapply(picked, function(i) 1 + (ch$coi[[i]] - 1) * (1 - ch$relatedness[[i]]))
  m_mat <- sapply(picked, function(i) ch$coi[[i]])
  eneg_mat <- sapply(picked, function(i) ch$eps_neg[[i]])
  epos_mat <- sapply(picked, function(i) ch$eps_pos[[i]])

  freqs <- ch$allele_freqs[[1]]
  set.seed(3)
  loci_pick <- sample(seq_along(freqs), min(12L, length(freqs)))
  p_mat <- do.call(cbind, lapply(loci_pick, function(l) {
    m <- do.call(rbind, freqs[[l]])
    o <- order(colMeans(m))
    m[, unique(c(o[length(o)], o[max(1L, length(o) - 2L)])), drop = FALSE]
  }))

  z_ess <- NA_real_
  if (num_populations > 1L && !is.null(ch$population_weights)) {
    pw <- do.call(rbind, ch$population_weights)
    # Sort weights per step (label-invariant summary of population sizes)
    pw_sorted <- t(apply(pw, 1, sort))
    z_ess <- median(safe_ess(pw_sorted[, -ncol(pw_sorted), drop = FALSE]), na.rm = TRUE)
  }

  ess_e <- median(safe_ess(ecoi_mat), na.rm = TRUE)
  ess_m <- median(safe_ess(m_mat), na.rm = TRUE)
  ess_eneg <- median(safe_ess(eneg_mat), na.rm = TRUE)
  ess_epos <- median(safe_ess(epos_mat), na.rm = TRUE)
  ess_p <- median(safe_ess(p_mat), na.rm = TRUE)
  ess_lam <- median(safe_ess(unlist(ch$mean_coi)), na.rm = TRUE)
  ess_ll <- safe_ess(ch$llik_sample)[1]

  c(
    cpu_sec = cpu_sec,
    ess_e = ess_e, ess_m = ess_m, ess_eneg = ess_eneg, ess_epos = ess_epos,
    ess_p = ess_p, ess_z = z_ess, ess_lam = ess_lam, ess_ll = ess_ll,
    rate_e = ess_e / cpu_sec, rate_m = ess_m / cpu_sec,
    rate_eneg = ess_eneg / cpu_sec, rate_epos = ess_epos / cpu_sec,
    rate_p = ess_p / cpu_sec, rate_z = z_ess / cpu_sec,
    rate_lam = ess_lam / cpu_sec
  )
}

bench_scenario <- function(label, data, opts, burnin, draws, seeds = 2L) {
  num_pop <- if (!is.null(opts$num_populations)) opts$num_populations else 1L
  results <- list()
  for (marg in c(FALSE, TRUE)) {
    o <- opts
    o$marginalize_latents <- marg
    o$burnin <- burnin
    o$samples_per_chain <- draws
    o$pt_chains <- 1L
    o$verbose <- FALSE
    # Run seeds sequentially in dedicated child Rscript processes or directly
    # with user.self timing (single-threaded per chain).
    rows <- lapply(seq_len(seeds), function(s) {
      o$seed <- 100L + s
      t <- system.time(fit <- do.call(run_mcmc, c(list(data), o)))
      extract_metrics(fit, t[["user.self"]], num_populations = num_pop)
    })
    mat <- do.call(rbind, rows)
    avg <- colMeans(mat, na.rm = TRUE)
    ill <- count_ill_starts(data, o, n_trials = 10L)
    results[[if (marg) "marg" else "base"]] <- c(avg, ill_of_10 = ill)
  }
  b <- results$base
  m <- results$marg
  cat(sprintf("\n=== %s (burnin=%d, draws=%d, %d seeds) ===\n",
              label, burnin, draws, seeds))
  cat(sprintf("  CPU sec:   base=%.2fs (%.2f ms/sw)   marg=%.2fs (%.2f ms/sw)   speed=%.2fx\n",
              b["cpu_sec"], 1000 * b["cpu_sec"] / (burnin + draws),
              m["cpu_sec"], 1000 * m["cpu_sec"] / (burnin + draws),
              b["cpu_sec"] / m["cpu_sec"]))
  cat(sprintf("  ill/10:    base=%.0f   marg=%.0f\n", b["ill_of_10"], m["ill_of_10"]))
  cat("  Metric     base_ESS  marg_ESS   base_ESS/s  marg_ESS/s   Ratio(M/B)\n")
  metrics <- list(
    c("e_i",     "ess_e",    "rate_e"),
    c("m_i",     "ess_m",    "rate_m"),
    c("eps_neg", "ess_eneg", "rate_eneg"),
    c("eps_pos", "ess_epos", "rate_epos"),
    c("p",       "ess_p",    "rate_p"),
    c("mean_coi","ess_lam",  "rate_lam")
  )
  if (num_pop > 1L) {
    metrics[[length(metrics) + 1L]] <- c("z(pi)", "ess_z", "rate_z")
  }
  for (mt in metrics) {
    nm <- mt[1]; ek <- mt[2]; rk <- mt[3]
    ratio <- m[rk] / b[rk]
    cat(sprintf("  %-9s  %8.1f  %8.1f   %10.2f  %10.2f   %8.2fx\n",
                nm, b[ek], m[ek], b[rk], m[rk], ratio))
  }
  invisible(list(label = label, base = b, marg = m))
}

# 1. Simulated panels: A_l in {5, 15, 30}, K = 1 related strains
for (A in c(5L, 15L, 30L)) {
  set.seed(10 + A)
  sim <- simulate_data(
    coi_rate = 3.0, num_samples = 80,
    locus_freq_alphas = replicate(12, rep(1, A), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.08
  )
  bench_scenario(
    sprintf("Sim K=1 related, N=80, L=12, A=%d", A),
    sim, list(allow_relatedness = TRUE, max_coi = 15L),
    burnin = 400L, draws = 1000L, seeds = seeds
  )
}

# Helper: simulate K differentiated populations via Balding-Nichols drift around
# a shared ancestral frequency table and combine with combine_simulated_data().
simulate_k_pops <- function(K, n_per_pop, n_loci, A, coi_rate = 2.5,
                            drift = 0.15, eps_pos = 0.01, eps_neg = 0.08) {
  rdir <- function(alpha) {
    g <- stats::rgamma(length(alpha), alpha, 1)
    g / sum(g)
  }
  p_anc <- lapply(seq_len(n_loci), function(l) rdir(rep(1, A)))
  theta <- (1 - drift) / drift
  pops <- lapply(seq_len(K), function(k) {
    af <- lapply(seq_len(n_loci), function(l) {
      v <- rdir(pmax(1e-3, theta * p_anc[[l]]))
      names(v) <- paste0("L", l, "_", seq_len(A))
      v
    })
    names(af) <- paste0("L", seq_len(n_loci))
    simulate_data(
      coi_rate = coi_rate, num_samples = n_per_pop,
      epsilon_pos = eps_pos, epsilon_neg = eps_neg,
      allele_freqs = af, sample_ids = paste0("P", k, "_S", seq_len(n_per_pop))
    )
  })
  do.call(combine_simulated_data, pops)
}

# 2. Simulated panels: A_l in {5, 15, 30}, K = 3 multi-population related strains
for (A in c(5L, 15L, 30L)) {
  set.seed(100 + A)
  sim3 <- simulate_k_pops(
    K = 3L, n_per_pop = 30L, n_loci = 10L, A = A,
    coi_rate = 2.5, drift = 0.15, eps_pos = 0.01, eps_neg = 0.08
  )
  bench_scenario(
    sprintf("Sim K=3 related, N=90, L=10, A=%d", A),
    sim3, list(allow_relatedness = TRUE, num_populations = 3L,
               population_concentration = 1, max_coi = 12L),
    burnin = 400L, draws = 1000L, seeds = seeds
  )
}

# 3. Hard-start ill-conditioned check (high COI, tight max_coi = 6)
set.seed(77)
sim_hard <- simulate_data(
  coi_rate = 4.5, num_samples = 50,
  locus_freq_alphas = replicate(15, rep(1, 15), simplify = FALSE),
  epsilon_pos = 0.03, epsilon_neg = 0.05
)
ill_base <- count_ill_starts(sim_hard, list(allow_relatedness = TRUE, max_coi = 6L,
                                            marginalize_latents = FALSE), 20L)
ill_marg <- count_ill_starts(sim_hard, list(allow_relatedness = TRUE, max_coi = 6L,
                                            marginalize_latents = TRUE), 20L)
cat(sprintf("\n=== Hard-start ill-conditioned test (coi_rate=4.5, max_coi=6, 20 seeds) ===\n"))
cat(sprintf("  ill_conditioned starts: base = %d/20,  marg = %d/20\n", ill_base, ill_marg))

# 4. Real data: Zambezi (namibia_data, Region == "Zambezi")
long <- as.data.frame(moire::namibia_data)
long <- long[long$Region == "Zambezi", ]
zamb <- load_long_form_data(long[, c("sample_id", "locus", "allele")],
                            warn_uninformative = FALSE)
a_counts <- vapply(zamb$data, function(loc) length(loc[[1]]), integer(1))
cat(sprintf("\nZambezi dataset: N=%d samples, L=%d loci, A_l median=%d (min=%d, max=%d)\n",
            length(zamb$sample_ids), length(zamb$loci),
            as.integer(median(a_counts)), min(a_counts), max(a_counts)))

bench_scenario(
  "Zambezi K=1 related",
  zamb, list(allow_relatedness = TRUE, max_coi = 15L),
  burnin = 300L, draws = 800L, seeds = seeds
)

bench_scenario(
  "Zambezi K=3 unlabelled related",
  zamb, list(allow_relatedness = TRUE, num_populations = 3L,
             population_concentration = 1, max_coi = 15L),
  burnin = 300L, draws = 800L, seeds = seeds
)

# Zambezi paper config (known sites + site_field + clone_sharing + clone_families)
facility <- long$HealthFacility[match(zamb$sample_ids, long$sample_id)]
facilities <- utils::read.csv("data-raw/spatial_namibia/facilities.csv",
                              stringsAsFactors = FALSE)
sites <- sort(unique(facility))
labels <- stats::setNames(match(facility, sites), zamb$sample_ids)
coordinates <- as.matrix(facilities[match(sites, facilities$HealthFacility),
                                    c("east_km", "north_km")])
rownames(coordinates) <- seq_along(sites)
bench_scenario(
  "Zambezi paper config (site_field + clone_families + 2 parents)",
  zamb, list(
    population_labels = labels, site_field = TRUE,
    site_coordinates = coordinates, free_origin = TRUE,
    clone_sharing = TRUE, clone_families = TRUE,
    group_parents = 2L, descent_share = TRUE, max_coi = 15L
  ),
  burnin = 200L, draws = 400L, seeds = 1L
)
