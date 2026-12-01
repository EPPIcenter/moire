# Benchmark & posterior-equivalence script comparing
# site_field_sampler = "rw" vs "nuts" on an optimized installed build
# (R CMD INSTALL --preclean -l <lib> .).
#
# Usage (from package root):
#   Rscript data-raw/profiling/ws2_site_field_nuts_bench.R <lib> bench \
#     [--burnin=1000] [--draws=2000] [--rw-burnin=<n>] [--rw-draws=<n>] \
#     [--seeds=4] [--plain=false] [--out=<rds>]
#   Rscript data-raw/profiling/ws2_site_field_nuts_bench.R <lib> equiv \
#     [--burnin=600] [--draws=2000] [--seeds=4] [--out=<rds>]
#   Rscript data-raw/profiling/ws2_site_field_nuts_bench.R <lib> moves \
#     [--burnin=300] [--draws=100]

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) sub(".*=", "", hit) else default
}
pos <- grep("^--", args, value = TRUE, invert = TRUE)
lib <- pos[1]
mode <- if (length(pos) >= 2) pos[2] else "bench"

load_zambezi <- function() {
  long <- as.data.frame(moire::namibia_data)
  long <- long[long$Region == "Zambezi", ]
  data <- moire::load_long_form_data(
    long[, c("sample_id", "locus", "allele")],
    warn_uninformative = FALSE
  )
  facility <- long$HealthFacility[match(data$sample_ids, long$sample_id)]
  facilities <- utils::read.csv(
    "data-raw/spatial_namibia/facilities.csv",
    stringsAsFactors = FALSE
  )
  sites <- sort(unique(facility))
  labels <- stats::setNames(match(facility, sites), data$sample_ids)
  coordinates <- as.matrix(
    facilities[match(sites, facilities$HealthFacility), c("east_km", "north_km")]
  )
  rownames(coordinates) <- seq_along(sites)
  list(data = data, labels = labels, coordinates = coordinates)
}

safe_ess <- function(v) {
  if (length(v) >= 10 && all(is.finite(v)) && stats::var(v) > 0) {
    as.numeric(coda::effectiveSize(v))
  } else {
    NA_real_
  }
}

# Split Gelman-Rubin R-hat across chains for one scalar trace list.
split_rhat <- function(chains_vec) {
  if (length(chains_vec) < 2L) return(NA_real_)
  halves <- unlist(lapply(chains_vec, function(v) {
    n <- length(v)
    h <- floor(n / 2)
    if (h < 10L) return(list())
    list(v[seq_len(h)], v[seq_len(h) + h])
  }), recursive = FALSE)
  if (length(halves) < 4L) return(NA_real_)
  m <- length(halves)
  n <- length(halves[[1]])
  means <- vapply(halves, mean, numeric(1))
  vars <- vapply(halves, stats::var, numeric(1))
  w <- mean(vars)
  if (!is.finite(w) || w <= 0) return(NA_real_)
  b <- n * stats::var(means)
  var_hat <- ((n - 1) / n) * w + b / n
  sqrt(var_hat / w)
}

if (mode == "run_bench") {
  suppressMessages(library(moire, lib.loc = lib))
  sampler <- pos[3]
  seed <- as.integer(pos[4])
  out_file <- pos[5]
  burnin <- as.integer(opt("burnin", "1000"))
  draws <- as.integer(opt("draws", "2000"))
  plain_only <- identical(opt("plain", "false"), "true")

  z <- load_zambezi()
  opts <- list(
    z$data,
    population_labels = z$labels,
    site_field = TRUE,
    site_coordinates = z$coordinates,
    site_field_sampler = sampler,
    verbose = FALSE,
    burnin = burnin,
    samples_per_chain = draws,
    pt_chains = 1,
    seed = seed
  )
  if (!plain_only) {
    opts <- c(opts, list(
      free_origin = TRUE,
      clone_sharing = TRUE,
      clone_families = TRUE,
      group_parents = 2L,
      descent_share = TRUE
    ))
  }

  t0 <- proc.time()
  fit <- do.call(run_mcmc, opts)
  t1 <- proc.time() - t0
  ch <- fit$chains[[1]]
  steps <- length(ch$llik_sample)

  scalars <- data.frame(
    variance = unlist(ch$site_field_variance),
    length = unlist(ch$site_field_length),
    nugget = unlist(ch$site_field_nugget),
    llik = ch$llik_sample,
    mean_coi = unlist(ch$mean_coi)
  )
  if (!plain_only) {
    per_step <- t(vapply(seq_len(steps), function(s) {
      held <- unlist(lapply(ch$carried_clones, `[[`, s))
      carriers <- tabulate(held, nbins = max(c(held, 1L)))
      family <- ch$clone_family[[s]]
      alive <- which(carriers > 0)
      sizes <- table(family[alive])
      c(
        shared_clones = sum(carriers >= 2),
        shared_carriers = sum(carriers[carriers >= 2]),
        groups = sum(sizes >= 2),
        grouped_clones = sum(sizes[sizes >= 2])
      )
    }, numeric(4)))
    scalars <- cbind(
      scalars,
      as.data.frame(per_step),
      clone_fill = unlist(ch$clone_fill_rate),
      partial_member = unlist(ch$partial_member_rate),
      member_side = if (length(ch$member_side_rate)) unlist(ch$member_side_rate) else NA_real_
    )
  }

  # Track ESS across ALL ancestral frequencies (every locus x every allele)
  # and ALL site frequencies (every site x every locus x every allele).
  n_loci <- length(ch$ancestral_freqs)
  anc_ess <- unlist(lapply(seq_len(n_loci), function(l) {
    m <- do.call(rbind, ch$ancestral_freqs[[l]])
    vapply(seq_len(ncol(m)), function(a) safe_ess(m[, a]), numeric(1))
  }))
  n_sites <- length(ch$allele_freqs)
  site_freq_ess <- unlist(lapply(seq_len(n_sites), function(d) {
    lapply(seq_len(n_loci), function(l) {
      m <- do.call(rbind, ch$allele_freqs[[d]][[l]])
      vapply(seq_len(ncol(m)), function(a) safe_ess(m[, a]), numeric(1))
    })
  }))

  scalar_ess <- vapply(scalars, safe_ess, numeric(1))
  saveRDS(list(
    sampler = sampler,
    seed = seed,
    burnin = burnin,
    draws = draws,
    cpu_sec = as.numeric(t1[["user.self"]] + t1[["sys.self"]]),
    wall_sec = as.numeric(t1[["elapsed"]]),
    ms_per_sweep = 1000 * as.numeric(t1[["user.self"]] + t1[["sys.self"]]) / (burnin + draws),
    scalar_ess = scalar_ess,
    scalar_means = colMeans(scalars, na.rm = TRUE),
    scalar_traces = scalars,
    anc_ess = anc_ess,
    site_freq_ess = site_freq_ess,
    nuts_diag = ch$site_field_nuts_diagnostics
  ), out_file)
  quit(save = "no")
}

if (mode == "run_equiv") {
  suppressMessages(library(moire, lib.loc = lib))
  sampler <- pos[3]
  seed <- as.integer(pos[4])
  out_file <- pos[5]
  burnin <- as.integer(opt("burnin", "600"))
  draws <- as.integer(opt("draws", "2000"))

  set.seed(42)
  sim <- moire::simulate_data(
    coi_rate = 2.0, num_samples = 60,
    locus_freq_alphas = replicate(6, rep(1, 5), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.1,
    clone_sharing_fraction = 0.4, clone_concentration = 2
  )
  sites <- stats::setNames(rep(1:4, length.out = length(sim$sample_ids)), sim$sample_ids)
  coords <- cbind(c(0, 10, 20, 10), c(0, 0, 5, 15))
  rownames(coords) <- as.character(1:4)

  t0 <- proc.time()
  fit <- run_mcmc(
    sim, is_missing = sim$is_missing, verbose = FALSE,
    clone_sharing = TRUE, clone_families = TRUE, group_drift_min = 0.4,
    group_parents = 2L, founder_mismatch_beta = 1e5, family_join_beta = 1,
    population_labels = sites, free_origin = TRUE, descent_share = TRUE,
    site_field = TRUE, site_coordinates = coords,
    site_field_sampler = sampler,
    burnin = burnin, samples_per_chain = draws,
    thin = 1, pt_chains = 1, seed = seed
  )
  t1 <- proc.time() - t0
  ch <- fit$chains[[1]]
  draws_df <- data.frame(
    field_variance = unlist(ch$site_field_variance),
    field_length = unlist(ch$site_field_length),
    field_nugget = unlist(ch$site_field_nugget),
    mean_coi = unlist(ch$mean_coi),
    llik = unlist(ch$llik_sample)
  )
  for (d in 1:3) {
    for (l in 1:2) {
      steps <- do.call(rbind, ch$allele_freqs[[d]][[l]])
      for (a in seq_len(min(3L, ncol(steps)))) {
        draws_df[[sprintf("site%d_locus%d_allele%d", d, l, a)]] <- steps[, a]
      }
    }
  }
  for (l in 1:2) {
    steps <- do.call(rbind, ch$ancestral_freqs[[l]])
    for (a in seq_len(min(3L, ncol(steps)))) {
      draws_df[[sprintf("anc_locus%d_allele%d", l, a)]] <- steps[, a]
    }
  }
  saveRDS(list(
    sampler = sampler,
    seed = seed,
    cpu_sec = as.numeric(t1[["user.self"]] + t1[["sys.self"]]),
    means = colMeans(draws_df),
    ess = vapply(draws_df, safe_ess, numeric(1)),
    nuts_diag = ch$site_field_nuts_diagnostics
  ), out_file)
  quit(save = "no")
}

if (mode == "moves") {
  suppressMessages(library(moire, lib.loc = lib))
  burnin <- as.integer(opt("burnin", "300"))
  draws <- as.integer(opt("draws", "100"))
  z <- load_zambezi()
  for (sampler in c("rw", "nuts")) {
    opts <- list(
      population_labels = z$labels, site_field = TRUE,
      site_coordinates = z$coordinates, site_field_sampler = sampler,
      free_origin = TRUE, clone_sharing = TRUE, clone_families = TRUE,
      group_parents = 2L, descent_share = TRUE,
      verbose = FALSE, burnin = burnin, samples_per_chain = draws,
      pt_chains = 1, seed = 2026L
    )
    run_args <- moire:::chain_args(
      do.call(moire:::resolve_mcmc_args, c(list(z$data), opts)), 1
    )
    res <- moire:::sweep_timing_probe(run_args, burnin, draws)
    res$ms_per_sweep <- 1000 * res$seconds / draws
    res <- res[order(-res$ms_per_sweep), ]
    cat(sprintf("\n=== Zambezi move timing (%s): total %.2f ms/sweep ===\n",
                sampler, sum(res$ms_per_sweep)))
    print(res[, c("move", "ms_per_sweep")], row.names = FALSE, digits = 3)
  }
  quit(save = "no")
}

script <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))

if (mode == "bench") {
  burnin <- as.integer(opt("burnin", "1000"))
  draws <- as.integer(opt("draws", "2000"))
  rw_burnin <- as.integer(opt("rw-burnin", as.character(burnin)))
  rw_draws <- as.integer(opt("rw-draws", as.character(draws)))
  seeds <- as.integer(opt("seeds", "4"))
  plain_flag <- opt("plain", "false")
  jobs <- expand.grid(
    sampler = c("rw", "nuts"), seed = seq_len(seeds), stringsAsFactors = FALSE
  )
  jobs$file <- vapply(seq_len(nrow(jobs)), function(i) tempfile(fileext = ".rds"), "")
  for (i in seq_len(nrow(jobs))) {
    b_i <- if (jobs$sampler[i] == "rw") rw_burnin else burnin
    d_i <- if (jobs$sampler[i] == "rw") rw_draws else draws
    system2("Rscript", c(
      script, lib, "run_bench", jobs$sampler[i], jobs$seed[i], jobs$file[i],
      paste0("--burnin=", b_i), paste0("--draws=", d_i),
      paste0("--plain=", plain_flag)
    ), wait = FALSE)
  }
  while (!all(file.exists(jobs$file))) Sys.sleep(2)
  Sys.sleep(1)
  res <- lapply(jobs$file, readRDS)
  unlink(jobs$file)

  summarize_sampler <- function(smp) {
    sub <- res[jobs$sampler == smp]
    cpu <- mean(vapply(sub, `[[`, numeric(1), "cpu_sec"))
    ms <- mean(vapply(sub, `[[`, numeric(1), "ms_per_sweep"))
    sc_ess <- colMeans(do.call(rbind, lapply(sub, `[[`, "scalar_ess")), na.rm = TRUE)
    sc_means <- colMeans(do.call(rbind, lapply(sub, `[[`, "scalar_means")), na.rm = TRUE)
    sc_names <- names(sub[[1]]$scalar_traces)
    sc_rhat <- vapply(sc_names, function(nm) {
      split_rhat(lapply(sub, function(x) x$scalar_traces[[nm]]))
    }, numeric(1))
    anc_med <- mean(vapply(sub, function(x) stats::median(x$anc_ess, na.rm = TRUE), numeric(1)))
    anc_min <- mean(vapply(sub, function(x) min(x$anc_ess, na.rm = TRUE), numeric(1)))
    sf_med <- mean(vapply(sub, function(x) stats::median(x$site_freq_ess, na.rm = TRUE), numeric(1)))
    sf_p05 <- mean(vapply(sub, function(x) as.numeric(stats::quantile(x$site_freq_ess, 0.05, na.rm = TRUE)), numeric(1)))
    sf_min <- mean(vapply(sub, function(x) min(x$site_freq_ess, na.rm = TRUE), numeric(1)))
    hyper_min <- min(sc_ess[c("variance", "length", "nugget")])
    ess_all <- c(
      sc_ess,
      hyper_min = hyper_min,
      anc_median = anc_med,
      anc_min = anc_min,
      site_freq_median = sf_med,
      site_freq_p05 = sf_p05,
      site_freq_min = sf_min
    )
    list(cpu = cpu, ms = ms, ess = ess_all, ess_per_sec = ess_all / cpu,
         means = sc_means, rhat = sc_rhat,
         n_anc = length(sub[[1]]$anc_ess),
         n_site_freq = length(sub[[1]]$site_freq_ess),
         sub = sub)
  }

  rw <- summarize_sampler("rw")
  nu <- summarize_sampler("nuts")
  tbl <- data.frame(
    quantity = names(rw$ess),
    rw_ess = round(rw$ess, 1),
    nuts_ess = round(nu$ess, 1),
    rw_ess_s = signif(rw$ess_per_sec, 3),
    nuts_ess_s = signif(nu$ess_per_sec, 3),
    speedup = round(nu$ess_per_sec / rw$ess_per_sec, 2),
    row.names = NULL
  )
  cat(sprintf(
    "\nZambezi site_field benchmark (RW=%d+%d, NUTS=%d+%d, seeds=%d, plain=%s, anc=%d, site_freq=%d)\n",
    rw_burnin, rw_draws, burnin, draws, seeds, plain_flag, rw$n_anc, rw$n_site_freq
  ))
  cat(sprintf("  RW  : %.1f CPU s (%.2f ms/sweep)\n", rw$cpu, rw$ms))
  cat(sprintf("  NUTS: %.1f CPU s (%.2f ms/sweep)\n\n", nu$cpu, nu$ms))
  print(tbl, row.names = FALSE)
  cat("\nPosterior means and split R-hat (RW vs NUTS):\n")
  print(data.frame(
    quantity = names(rw$means),
    rw_mean = signif(rw$means, 4),
    nuts_mean = signif(nu$means, 4),
    rw_rhat = round(rw$rhat, 3),
    nuts_rhat = round(nu$rhat, 3),
    row.names = NULL
  ), row.names = FALSE)
  cat("\nNUTS diagnostics (averaged over seeds):\n")
  for (blk in names(nu$sub[[1]]$nuts_diag)) {
    at <- sum(vapply(nu$sub, function(x) x$nuts_diag[[blk]]$attempts, numeric(1)))
    if (at <= 0) next
    dr <- mean(vapply(nu$sub, function(x) x$nuts_diag[[blk]]$divergence_rate, numeric(1)))
    dv <- sum(vapply(nu$sub, function(x) x$nuts_diag[[blk]]$divergences, numeric(1)))
    ac <- mean(vapply(nu$sub, function(x) x$nuts_diag[[blk]]$mean_accept_stat, numeric(1)))
    st <- mean(vapply(nu$sub, function(x) x$nuts_diag[[blk]]$mean_leapfrog_steps, numeric(1)))
    mh <- sum(vapply(nu$sub, function(x) x$nuts_diag[[blk]]$max_depth_hits, numeric(1)))
    cat(sprintf(
      "  %-18s div=%.3f%% (%g/%g) accept=%.3f steps=%.2f max_depth_hits=%g\n",
      blk, 100 * dr, dv, at, ac, st, mh
    ))
  }
  out_rds <- opt("out", "")
  if (nzchar(out_rds)) saveRDS(list(table = tbl, rw = rw, nuts = nu), out_rds)
}

if (mode == "equiv") {
  burnin <- as.integer(opt("burnin", "600"))
  draws <- as.integer(opt("draws", "2000"))
  seeds <- as.integer(opt("seeds", "4"))
  jobs <- expand.grid(
    sampler = c("rw", "nuts"), seed = seq_len(seeds), stringsAsFactors = FALSE
  )
  jobs$file <- vapply(seq_len(nrow(jobs)), function(i) tempfile(fileext = ".rds"), "")
  for (i in seq_len(nrow(jobs))) {
    system2("Rscript", c(
      script, lib, "run_equiv", jobs$sampler[i], jobs$seed[i], jobs$file[i],
      paste0("--burnin=", burnin), paste0("--draws=", draws)
    ), wait = FALSE)
  }
  while (!all(file.exists(jobs$file))) Sys.sleep(2)
  Sys.sleep(1)
  res <- lapply(jobs$file, readRDS)
  unlink(jobs$file)

  mat_of <- function(smp) do.call(rbind, lapply(res[jobs$sampler == smp], `[[`, "means"))
  a <- mat_of("rw")
  b <- mat_of("nuts")
  se <- sqrt(apply(a, 2, stats::var) / nrow(a) + apply(b, 2, stats::var) / nrow(b))
  z <- (colMeans(b) - colMeans(a)) / se
  out <- data.frame(
    quantity = names(z),
    rw = signif(colMeans(a), 5),
    nuts = signif(colMeans(b), 5),
    z = round(z, 2),
    row.names = NULL
  )
  print(out, row.names = FALSE)
  cat(sprintf(
    "\n%d quantities; |z| > 2: %d, > 3: %d; largest |z| %.2f (%s)\n",
    length(z), sum(abs(z) > 2), sum(abs(z) > 3), max(abs(z)),
    names(z)[which.max(abs(z))]
  ))
  out_rds <- opt("out", "")
  if (nzchar(out_rds)) saveRDS(list(table = out, results = res), out_rds)
}
