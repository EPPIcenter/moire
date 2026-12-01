# Unified-model verification and paired ESS/s benchmark for ADR-0029
# (default NUTS samplers: freq_sampler = "nuts", site_field_sampler = "nuts",
# within_host_sampler = "nuts").
#
# Usage (from package root):
#   Rscript data-raw/profiling/nuts_defaults_check.R [lib_opt] [--seeds=4]
#
# When `lib_opt` is omitted, the package is installed into a temporary library
# with `R CMD INSTALL --no-multiarch` so all timings run on an -O2 build.

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) sub(".*=", "", hit) else default
}
pos <- grep("^--", args, value = TRUE, invert = TRUE)

tmp_lib <- NULL
if (length(pos) >= 1L) {
  lib_opt <- normalizePath(pos[1L], mustWork = TRUE)
} else {
  tmp_lib <- tempfile("moire_opt_lib_")
  dir.create(tmp_lib, recursive = TRUE)
  on.exit(unlink(tmp_lib, recursive = TRUE), add = TRUE)
  cat("Installing moire (-O2) into temporary library:", tmp_lib, "\n")
  st <- system2(
    file.path(R.home("bin"), "R"),
    c("CMD", "INSTALL", "--no-multiarch", "--no-help", "--no-byte-compile",
      "-l", tmp_lib, "."),
    stdout = FALSE, stderr = FALSE
  )
  if (!identical(st, 0L)) {
    stop("R CMD INSTALL failed with status ", st)
  }
  lib_opt <- tmp_lib
}

n_seeds <- as.integer(opt("seeds", "4"))
seeds <- seq_len(n_seeds)

suppressMessages(library(moire, lib.loc = lib_opt))

resolve_chain <- function(data, ...) {
  res <- moire:::resolve_mcmc_args(data, ...)
  moire:::chain_args(res, 1L)
}

check_sweep_state <- function(cargs, sweeps = 24L, label = "") {
  sp <- moire:::sweep_state_probe(cargs, sweeps = as.integer(sweeps))
  bad <- sp[sp$fresh > 1e-3 | sp$saved > 0 | sp$total > 1e-3, , drop = FALSE]
  max_fresh <- max(sp$fresh, na.rm = TRUE)
  max_saved <- max(sp$saved, na.rm = TRUE)
  max_total <- max(sp$total, na.rm = TRUE)
  cat(sprintf("  [sweep_state_probe] %-28s rows=%3d bad=%d max_fresh=%.2e max_saved=%.2e max_total=%.2e\n",
              label, nrow(sp), nrow(bad), max_fresh, max_saved, max_total))
  if (nrow(bad) > 0L) {
    print(head(bad, 10L))
    stop("sweep_state_probe failed for ", label)
  }
  invisible(sp)
}

check_f_model_grad <- function(cargs, label = "", tol = 1e-7) {
  res <- moire:::f_model_nuts_grad_probe(cargs, warmup_sweeps = 10L, eps = 1e-5)
  worst <- 0
  for (nm in names(res)) {
    rel <- res[[nm]]$max_rel
    if (!is.finite(rel) || rel >= tol) {
      stop(sprintf("f_model_nuts_grad_probe failed for %s/%s: max_rel=%.3e",
                   label, nm, rel))
    }
    worst <- max(worst, rel)
  }
  cat(sprintf("  [f_model_grad]      %-28s blocks=%d max_rel=%.2e\n",
              label, length(res), worst))
  invisible(res)
}

check_site_field_grad <- function(cargs, label = "", tol = 1e-6) {
  res <- moire:::site_field_grad_probe(cargs, sweeps_before = 8L, eps = 1e-6)
  rels <- c(
    joint = res$joint$max_rel_err,
    anc_held = res$anc_held_max_rel_err,
    hyper_centered = res$hyper_centered$max_rel_err
  )
  worst <- max(rels)
  cat(sprintf("  [site_field_grad]   %-28s joint=%.2e anc=%.2e hyper=%.2e\n",
              label, rels[["joint"]], rels[["anc_held"]], rels[["hyper_centered"]]))
  if (any(!is.finite(rels)) || worst >= tol) {
    stop(sprintf("site_field_grad_probe failed for %s: max_rel=%.3e", label, worst))
  }
  invisible(res)
}

check_within_host_grad <- function(cargs, samples = 1:4, label = "", tol = 1e-7) {
  worst <- 0
  for (s in samples) {
    g <- moire:::within_host_nuts_gradient_probe(
      cargs, sample_1based = as.integer(s), eps_fd = 1e-4, warmup_sweeps = 5L
    )
    rel <- g$count_sample$max_rel_err
    if (!is.finite(rel) || rel >= tol) {
      stop(sprintf("within_host_nuts_gradient_probe failed for %s sample %d: max_rel=%.3e",
                   label, s, rel))
    }
    worst <- max(worst, rel)
  }
  cat(sprintf("  [within_host_grad]  %-28s samples=%d max_rel=%.2e\n",
              label, length(samples), worst))
  invisible(worst)
}

check_label_kernel <- function(cargs, sweeps = 12L, sm = 8L, label = "", tol = 1e-3) {
  lk <- moire:::label_kernel_probe(
    cargs, sweeps = as.integer(sweeps), split_merge_attempts = as.integer(sm)
  )
  errs <- c(
    start_drift = lk$start_drift,
    mh_ratio = lk$mh_ratio,
    gibbs_membership = lk$gibbs_membership,
    after_gibbs = lk$after_gibbs,
    after_mh = lk$after_mh,
    after_split_merge = lk$after_split_merge
  )
  max_err <- max(abs(errs), na.rm = TRUE)
  cat(sprintf("  [label_kernel]      %-28s max_err=%.2e\n", label, max_err))
  if (any(!is.finite(errs)) || max_err >= tol) {
    print(errs)
    stop(sprintf("label_kernel_probe failed for %s: max_err=%.3e", label, max_err))
  }
  invisible(lk)
}

# ==============================================================================
# Part 1: State & gradient probes across all combined unified-model regimes
# ==============================================================================
cat("=== Part 1: Combined Unified-Model Probes under Default NUTS ===\n")

set.seed(2029L)
sim_counts <- moire::simulate_data(
  coi_rate = 2.2, num_samples = 24L,
  locus_freq_alphas = replicate(6L, rep(1, 6L), simplify = FALSE),
  epsilon_pos = 0.02, epsilon_neg = 0.08,
  within_host_evenness = 0.8, read_depth = c(300, 1500),
  detection_floor = 0.01,
  clone_sharing_fraction = 0.5, clone_concentration = 2,
  clone_families = TRUE, group_drift = 0.6, family_joining_rate = 0.6
)
sites_4 <- rep(c("S1", "S2", "S3", "S4"), each = 6L)
coords_4 <- matrix(
  c(0, 0, 10, 0, 0, 10, 10, 10),
  ncol = 2, byrow = TRUE,
  dimnames = list(c("S1", "S2", "S3", "S4"), c("x", "y"))
)

# Regime A: site_field + clone_families + read counts (default NUTS)
cat("\nRegime A: Known sites + site_field + clone_families + read counts\n")
cargs_a <- resolve_chain(
  sim_counts,
  population_labels = sites_4,
  site_coordinates = coords_4,
  clone_families = TRUE,
  max_coi = 6L, burnin = 15L, samples_per_chain = 15L, pt_chains = 1L,
  verbose = FALSE, seed = 101L
)
stopifnot(
  isTRUE(cargs_a$site_field),
  isTRUE(cargs_a$site_field_use_nuts),
  isTRUE(cargs_a$within_host_use_nuts),
  isFALSE(cargs_a$freq_use_nuts),
  isTRUE(cargs_a$free_origin)
)
check_sweep_state(cargs_a, sweeps = 24L, label = "Regime_A_site_field_fam_cnt")
check_site_field_grad(cargs_a, label = "Regime_A_site_field_fam_cnt")
check_within_host_grad(cargs_a, samples = 1:4, label = "Regime_A_site_field_fam_cnt")

# Regime B: Known sites (F-model, no site_field) + clone_families + free_origin + read counts
cat("\nRegime B: Known sites (F-model) + clone_families + free_origin + read counts\n")
cargs_b <- resolve_chain(
  sim_counts,
  population_labels = sites_4,
  clone_families = TRUE,
  max_coi = 6L, burnin = 15L, samples_per_chain = 15L, pt_chains = 1L,
  verbose = FALSE, seed = 102L
)
stopifnot(
  isFALSE(cargs_b$site_field),
  isTRUE(cargs_b$freq_use_nuts),
  isTRUE(cargs_b$within_host_use_nuts),
  isFALSE(cargs_b$site_field_use_nuts),
  isTRUE(cargs_b$free_origin)
)
check_sweep_state(cargs_b, sweeps = 24L, label = "Regime_B_fmodel_fam_cnt")
check_f_model_grad(cargs_b, label = "Regime_B_fmodel_fam_cnt")
check_within_host_grad(cargs_b, samples = 1:4, label = "Regime_B_fmodel_fam_cnt")

# Regime C: Single-population clone_families + outcross
cat("\nRegime C: Single-population clone_families + outcross\n")
set.seed(2030L)
sim_out <- moire::simulate_data(
  coi_rate = 2.0, num_samples = 24L,
  locus_freq_alphas = replicate(6L, rep(1, 6L), simplify = FALSE),
  epsilon_pos = 0.01, epsilon_neg = 0.08,
  clone_sharing_fraction = 0.5, clone_concentration = 2,
  clone_families = TRUE, group_drift = 0.6, family_joining_rate = 0.7
)
cargs_c <- resolve_chain(
  sim_out,
  clone_families = TRUE,
  outcross = TRUE,
  max_coi = 6L, burnin = 15L, samples_per_chain = 15L, pt_chains = 1L,
  verbose = FALSE, seed = 103L
)
stopifnot(
  isTRUE(cargs_c$freq_use_nuts),
  isTRUE(cargs_c$outcross)
)
check_sweep_state(cargs_c, sweeps = 24L, label = "Regime_C_fam_outcross")
check_f_model_grad(cargs_c, label = "Regime_C_fam_outcross")

# Regime D: co_transmission + read counts (K = 1 and unlabelled K = 2)
cat("\nRegime D: co_transmission + read counts (K = 1 and unlabelled K = 2)\n")
set.seed(2031L)
sim_cotx <- moire::simulate_data(
  coi_rate = 2.2, num_samples = 24L,
  locus_freq_alphas = replicate(6L, rep(1, 6L), simplify = FALSE),
  epsilon_pos = 0.02, epsilon_neg = 0.08,
  co_transmission_fraction = 0.4, co_transmission_duplication = 1 / 3,
  within_host_evenness = 0.9, read_depth = c(300, 1500),
  detection_floor = 0.01
)
cargs_d1 <- resolve_chain(
  sim_cotx,
  co_transmission = TRUE,
  max_coi = 6L, burnin = 15L, samples_per_chain = 15L, pt_chains = 1L,
  verbose = FALSE, seed = 104L
)
stopifnot(isTRUE(cargs_d1$freq_use_nuts), isTRUE(cargs_d1$within_host_use_nuts))
check_sweep_state(cargs_d1, sweeps = 24L, label = "Regime_D1_cotx_cnt_K1")
check_f_model_grad(cargs_d1, label = "Regime_D1_cotx_cnt_K1")
check_within_host_grad(cargs_d1, samples = 1:4, label = "Regime_D1_cotx_cnt_K1")

cargs_d2 <- resolve_chain(
  sim_cotx,
  num_populations = 2L,
  population_concentration = 1,
  co_transmission = TRUE,
  max_coi = 6L, burnin = 15L, samples_per_chain = 15L, pt_chains = 1L,
  verbose = FALSE, seed = 105L
)
stopifnot(isTRUE(cargs_d2$freq_use_nuts), isTRUE(cargs_d2$within_host_use_nuts))
check_sweep_state(cargs_d2, sweeps = 24L, label = "Regime_D2_cotx_cnt_K2")
check_f_model_grad(cargs_d2, label = "Regime_D2_cotx_cnt_K2")
check_within_host_grad(cargs_d2, samples = 1:4, label = "Regime_D2_cotx_cnt_K2")
check_label_kernel(cargs_d2, sweeps = 12L, sm = 8L, label = "Regime_D2_cotx_cnt_K2")

# Regime E: marginalize_latents = TRUE (plain K = 2 and site_field = TRUE)
cat("\nRegime E: marginalize_latents = TRUE (silent fallback to salt / rw)\n")
warns <- character(0)
withCallingHandlers(
  {
    cargs_e1 <- resolve_chain(
      sim_out,
      num_populations = 2L,
      population_concentration = 1,
      marginalize_latents = TRUE,
      max_coi = 6L, burnin = 15L, samples_per_chain = 15L, pt_chains = 1L,
      verbose = FALSE, seed = 106L
    )
    cargs_e2 <- resolve_chain(
      sim_out,
      population_labels = sites_4,
      site_coordinates = coords_4,
      marginalize_latents = TRUE,
      max_coi = 6L, burnin = 15L, samples_per_chain = 15L, pt_chains = 1L,
      verbose = FALSE, seed = 107L
    )
  },
  warning = function(w) {
    warns <<- c(warns, conditionMessage(w))
    invokeRestart("muffleWarning")
  }
)
stopifnot(
  length(warns) == 0L,
  identical(cargs_e1$freq_sampler, "salt"),
  isFALSE(cargs_e1$freq_use_nuts),
  identical(cargs_e2$freq_sampler, "salt"),
  isFALSE(cargs_e2$freq_use_nuts),
  identical(cargs_e2$site_field_sampler, "rw"),
  isFALSE(cargs_e2$site_field_use_nuts)
)
check_sweep_state(cargs_e1, sweeps = 24L, label = "Regime_E1_marg_K2")
check_label_kernel(cargs_e1, sweeps = 12L, sm = 8L, label = "Regime_E1_marg_K2")
check_sweep_state(cargs_e2, sweeps = 24L, label = "Regime_E2_marg_sf")

# ==============================================================================
# Part 2: Paired ESS/s, wall-clock, & divergence benchmark (4 seeds per arm)
# ==============================================================================
cat("\n=== Part 2: Paired ESS/s Benchmark (NUTS Defaults vs SALT/RW, ",
    n_seeds, " seeds/arm) ===\n", sep = "")

strict_ess <- function(x) {
  if (length(x) < 10L) return(0)
  v <- stats::var(x)
  if (!is.finite(v) || v <= 0) return(0)
  e <- as.numeric(coda::effectiveSize(x))
  if (!is.finite(e) || e < 0) 0 else e
}

# Build a 4-site structured dataset (N = 48, L = 12, A_l = 8) with read counts
# and planted shared clones / families across sites.
make_unified_bench_data <- function(seed = 404L) {
  set.seed(seed)
  n_per_site <- 12L
  n_sites <- 4L
  n_loci <- 12L
  n_alleles <- 8L

  # Simulate 4 moderately differentiated sites from an ancestral Dirichlet table
  # with F = 0.08 so both site_field and F-model see real spatial/site signal.
  anc <- replicate(n_loci, {
    x <- stats::rgamma(n_alleles, shape = 1.2)
    x / sum(x)
  }, simplify = FALSE)
  coords <- matrix(
    c(0, 0, 15, 0, 0, 15, 15, 15),
    ncol = 2, byrow = TRUE,
    dimnames = list(paste0("S", seq_len(n_sites)), c("x", "y"))
  )
  dist_mat <- as.matrix(stats::dist(coords))
  cov_mat <- 1.2 * (0.65 * exp(-dist_mat / 20) + 0.35 * diag(n_sites))
  chol_c <- t(chol(cov_mat))

  site_tables <- vector("list", n_sites)
  for (k in seq_len(n_sites)) {
    site_tables[[k]] <- vector("list", n_loci)
    names(site_tables[[k]]) <- paste0("L", seq_len(n_loci))
  }
  for (l in seq_len(n_loci)) {
    log_anc <- log(anc[[l]])
    g <- chol_c %*% matrix(stats::rnorm(n_sites * n_alleles), nrow = n_sites)
    for (k in seq_len(n_sites)) {
      lp <- log_anc + g[k, ]
      lp <- lp - max(lp)
      p <- exp(lp)
      p <- p / sum(p)
      names(p) <- paste0("L", l, "_", seq_len(n_alleles))
      site_tables[[k]][[l]] <- p
    }
  }

  # Simulate each site with read counts + shared clones/families, then combine.
  parts <- lapply(seq_len(n_sites), function(k) {
    moire::simulate_data(
      coi_rate = 2.4,
      num_samples = n_per_site,
      allele_freqs = site_tables[[k]],
      epsilon_pos = 0.015,
      epsilon_neg = 0.08,
      within_host_evenness = 0.8,
      read_depth = c(300, 1800),
      detection_floor = 0.01,
      clone_sharing_fraction = 0.65,
      clone_concentration = 2.0,
      clone_families = TRUE,
      group_drift = 0.6,
      family_joining_rate = 0.6,
      family_clones_carried_once = TRUE
    )
  })

  sample_ids <- unlist(lapply(seq_len(n_sites), function(k) {
    paste0("S", k, "_", parts[[k]]$sample_ids)
  }))
  labels <- rep(paste0("S", seq_len(n_sites)), each = n_per_site)
  names(labels) <- sample_ids
  loci <- parts[[1L]]$loci

  combined_data <- lapply(seq_len(n_loci), function(l) {
    unlist(lapply(parts, function(pt) pt$data[[l]]), recursive = FALSE)
  })
  combined_reads <- lapply(seq_len(n_loci), function(l) {
    unlist(lapply(parts, function(pt) pt$read_counts[[l]]), recursive = FALSE)
  })
  combined_missing <- do.call(cbind, lapply(parts, `[[`, "is_missing"))

  list(
    data = list(
      data = combined_data,
      read_counts = combined_reads,
      is_missing = combined_missing,
      sample_ids = sample_ids,
      loci = loci,
      detection_floor = parts[[1L]]$detection_floor
    ),
    labels = labels,
    coords = coords
  )
}

collect_nuts_diag <- function(ch) {
  div_total <- 0L
  att_total <- 0L
  infeas_total <- 0L
  for (field in c("freq_nuts_diagnostics", "site_field_nuts_diagnostics",
                  "within_host_nuts_diagnostics")) {
    dg <- ch[[field]]
    if (is.null(dg)) next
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
  }
  list(
    div_pct = if (att_total > 0L) 100 * div_total / att_total else 0,
    infeas = infeas_total
  )
}

run_bench_scenario <- function(name, bdata, extra_args, legacy_args,
                               burnin = 500L, draws = 1000L) {
  run_arm <- function(arm_args) {
    parallel::mclapply(seeds, function(sd) {
      call_list <- c(
        list(
          data = bdata$data,
          is_missing = bdata$data$is_missing,
          burnin = burnin,
          samples_per_chain = draws,
          thin = 1L,
          pt_chains = 1L,
          max_coi = 10L,
          verbose = FALSE,
          seed = 500L + sd
        ),
        extra_args,
        arm_args
      )
      t0 <- proc.time()
      fit <- do.call(run_mcmc, call_list)
      elapsed <- proc.time() - t0
      wall_s <- as.numeric(elapsed[["elapsed"]])
      cpu_s <- as.numeric(elapsed[["user.self"]] + elapsed[["sys.self"]])
      ch <- fit$chains[[1L]]

      p_ess <- unlist(lapply(ch$allele_freqs, function(site_l) {
        lapply(site_l, function(loc_draws) {
          m <- do.call(rbind, loc_draws)
          vapply(seq_len(ncol(m)), function(j) strict_ess(m[, j]), numeric(1))
        })
      }))
      anc_ess <- unlist(lapply(ch$ancestral_freqs, function(loc_draws) {
        m <- do.call(rbind, loc_draws)
        vapply(seq_len(ncol(m)), function(j) strict_ess(m[, j]), numeric(1))
      }))
      sf_hyper_ess <- if (length(ch$site_field_variance)) {
        c(
          strict_ess(unlist(ch$site_field_variance)),
          strict_ess(unlist(ch$site_field_length)),
          strict_ess(unlist(ch$site_field_nugget))
        )
      } else {
        numeric(0)
      }
      f_ess <- if (length(ch$population_drift)) {
        vapply(ch$population_drift, strict_ess, numeric(1))
      } else {
        numeric(0)
      }
      eps_neg_ess <- vapply(ch$eps_neg, strict_ess, numeric(1))
      kappa_ess <- vapply(ch$within_host_evenness, strict_ess, numeric(1))
      coi_ess <- vapply(ch$coi, strict_ess, numeric(1))
      nd <- collect_nuts_diag(ch)

      list(
        wall_s = wall_s,
        cpu_s = cpu_s,
        div_pct = nd$div_pct,
        infeas = nd$infeas,
        p_s = stats::median(p_ess) / wall_s,
        anc_s = stats::median(anc_ess) / wall_s,
        sf_s = if (length(sf_hyper_ess)) stats::median(sf_hyper_ess) / wall_s else NA_real_,
        F_s = if (length(f_ess)) stats::median(f_ess) / wall_s else NA_real_,
        eps_neg_s = stats::median(eps_neg_ess) / wall_s,
        kappa_s = stats::median(kappa_ess) / wall_s,
        coi_s = stats::median(coi_ess) / wall_s
      )
    }, mc.cores = min(4L, length(seeds)))
  }

  nuts_res <- run_arm(list())
  leg_res <- run_arm(legacy_args)

  summarize_arm <- function(arm_name, res) {
    gv <- function(k) vapply(res, `[[`, numeric(1), k)
    mn <- function(k) {
      v <- gv(k)
      if (all(is.na(v))) NA_real_ else mean(v)
    }
    data.frame(
      scenario = name,
      arm = arm_name,
      wall_s = round(mn("wall_s"), 2),
      cpu_s = round(mn("cpu_s"), 2),
      div_pct = round(mn("div_pct"), 3),
      infeas = as.integer(sum(gv("infeas"))),
      p_ess_s = round(mn("p_s"), 2),
      anc_ess_s = round(mn("anc_s"), 2),
      sf_ess_s = round(mn("sf_s"), 2),
      F_ess_s = round(mn("F_s"), 2),
      eps_neg_ess_s = round(mn("eps_neg_s"), 2),
      kappa_ess_s = round(mn("kappa_s"), 2),
      coi_ess_s = round(mn("coi_s"), 2),
      stringsAsFactors = FALSE
    )
  }

  df <- rbind(
    summarize_arm("default_nuts", nuts_res),
    summarize_arm("legacy_salt_rw", leg_res)
  )

  # Paired NUTS / legacy ratios
  ratio_row <- function(k) {
    vn <- vapply(nuts_res, `[[`, numeric(1), k)
    vl <- vapply(leg_res, `[[`, numeric(1), k)
    if (all(is.na(vn)) || all(is.na(vl))) return(NA_real_)
    mean(vn / pmax(vl, 1e-9))
  }
  ratios <- c(
    p = ratio_row("p_s"),
    p_anc = ratio_row("anc_s"),
    sf_hyper = ratio_row("sf_s"),
    F_k = ratio_row("F_s"),
    eps_neg = ratio_row("eps_neg_s"),
    kappa = ratio_row("kappa_s"),
    coi = ratio_row("coi_s")
  )

  cat("\n--- ", name, " ---\n", sep = "")
  print(df, row.names = FALSE)
  cat("Paired mean ESS/s ratios (NUTS / legacy):\n")
  cat(" ", paste(sprintf("%s=%.2fx", names(ratios[!is.na(ratios)]),
                         ratios[!is.na(ratios)]), collapse = "  "), "\n")
  if (df$infeas[1] != 0L) {
    stop("Non-zero infeasible_starts in ", name)
  }
  invisible(list(table = df, ratios = ratios))
}

bdata <- make_unified_bench_data(seed = 404L)

res_sf <- run_bench_scenario(
  name = "Unified_SiteField_Families_Counts",
  bdata = bdata,
  extra_args = list(
    population_labels = bdata$labels,
    site_coordinates = bdata$coords,
    clone_families = TRUE
  ),
  legacy_args = list(
    site_field_sampler = "rw",
    within_host_sampler = "rw"
  ),
  burnin = 500L,
  draws = 1000L
)

res_fm <- run_bench_scenario(
  name = "Unified_FModel_Families_Counts",
  bdata = bdata,
  extra_args = list(
    population_labels = bdata$labels,
    clone_families = TRUE
  ),
  legacy_args = list(
    freq_sampler = "salt",
    within_host_sampler = "rw"
  ),
  burnin = 500L,
  draws = 1000L
)

cat("\nALL UNIFIED-MODEL PROBES AND BENCHMARKS PASSED.\n")
