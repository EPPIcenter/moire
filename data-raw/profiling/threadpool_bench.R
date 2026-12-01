# Honest wall-clock AND ESS/CPU-second benchmark for within-chain parallelism
# (ADR-0027), comparing within_chain_threads = 1, 2, 4, 8 across 3 seeds/arm on
# an installed -O2 --preclean build:
#   1. Zambezi (namibia_data) K = 1 plain (freq_sampler = "salt")
#   2. Zambezi K = 1 freq_sampler = "nuts"
#   3. Zambezi K = 3 unlabelled F-model
#   4. Zambezi site_field ("rw" and "nuts")
#   5. Zambezi paper config (site_field = "nuts" + clone_families gp = 2)
#   6. 150-locus read-count panel (N = 60, L = 150, A = 8, within_host_sampler = "nuts")
#
# Run from the package root:
#   Rscript data-raw/profiling/threadpool_bench.R <lib>

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) {
  stop("Usage: Rscript data-raw/profiling/threadpool_bench.R <lib>")
}
lib <- args[1]
suppressMessages(library(moire, lib.loc = lib))

n_seeds <- as.integer(Sys.getenv("BENCH_SEEDS", "3"))
seeds <- 100L + seq_len(n_seeds) * 17L
thread_grid <- c(1L, 2L, 4L, 8L)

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

# Geyer initial positive sequence ESS on a single chain trace.
chain_ess <- function(x) {
  x <- as.numeric(x)
  n <- length(x)
  if (n < 6L || !all(is.finite(x)) || stats::var(x) == 0) {
    return(NA_real_)
  }
  max_lag <- min(n - 2L, 200L)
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

run_benchmark <- function(name, data, extra_args, burnin, draws,
                          ess_extractor) {
  cat(sprintf("\n=== %s (burnin=%d, draws=%d, %d seeds/arm) ===\n",
              name, burnin, draws, length(seeds)))
  total_sweeps <- burnin + draws
  rows <- list()
  base_wall <- NA_real_
  base_cpu <- NA_real_

  for (nt in thread_grid) {
    walls <- numeric(length(seeds))
    cpus <- numeric(length(seeds))
    esses <- numeric(length(seeds))

    for (idx in seq_along(seeds)) {
      s <- seeds[idx]
      call_args <- c(
        list(
          data = data,
          is_missing = data$is_missing,
          burnin = burnin,
          samples_per_chain = draws,
          pt_chains = 1,
          within_chain_threads = nt,
          seed = s,
          verbose = FALSE
        ),
        extra_args
      )
      t0 <- proc.time()
      fit <- do.call(run_mcmc, call_args)
      dt <- proc.time() - t0
      walls[idx] <- unname(dt[["elapsed"]])
      cpus[idx] <- unname(dt[["user.self"]] + dt[["sys.self"]])
      esses[idx] <- ess_extractor(fit$chains[[1]])
    }

    mean_wall <- mean(walls)
    mean_cpu <- mean(cpus)
    mean_ess <- mean(esses, na.rm = TRUE)
    if (nt == 1L) {
      base_wall <- mean_wall
      base_cpu <- mean_cpu
    }
    wall_speedup <- base_wall / mean_wall
    ms_per_sweep <- 1000 * mean_wall / total_sweeps
    cpu_ratio <- mean_cpu / base_cpu
    ess_per_wall <- mean_ess / mean_wall
    ess_per_cpu <- mean_ess / mean_cpu

    rows[[length(rows) + 1L]] <- data.frame(
      threads = nt,
      wall_s = round(mean_wall, 3),
      ms_sweep = round(ms_per_sweep, 2),
      speedup = round(wall_speedup, 2),
      cpu_s = round(mean_cpu, 3),
      cpu_x = round(cpu_ratio, 2),
      ess = round(mean_ess, 1),
      ess_per_wall_s = round(ess_per_wall, 2),
      ess_per_cpu_s = round(ess_per_cpu, 2),
      stringsAsFactors = FALSE
    )
  }
  tbl <- do.call(rbind, rows)
  print(tbl, row.names = FALSE)
  invisible(tbl)
}

z <- load_zambezi()
cat(sprintf("Zambezi dataset: N = %d samples, L = %d loci, %d sites\n",
            length(z$data$sample_ids), length(z$data$loci),
            length(unique(z$labels))))
cat(sprintf("Hardware concurrency: %d threads\n", moire:::hardware_concurrency_rcpp()))

ess_llik_coi <- function(ch) {
  vals <- c(chain_ess(ch$llik_sample), chain_ess(unlist(ch$mean_coi)))
  stats::median(vals, na.rm = TRUE)
}
ess_sf <- function(ch) {
  vals <- c(
    chain_ess(unlist(ch$site_field_variance)),
    chain_ess(unlist(ch$site_field_length)),
    chain_ess(unlist(ch$site_field_nugget)),
    chain_ess(ch$llik_sample)
  )
  stats::median(vals, na.rm = TRUE)
}
ess_counts <- function(ch) {
  vals <- c(
    chain_ess(ch$evenness_log_mean),
    chain_ess(ch$evenness_log_sd),
    chain_ess(ch$llik_sample),
    chain_ess(unlist(ch$mean_coi))
  )
  stats::median(vals, na.rm = TRUE)
}

results <- list()

results$zambezi_k1_salt <- run_benchmark(
  "1. Zambezi K=1 plain (SALT)",
  z$data, list(), burnin = 150L, draws = 250L, ess_extractor = ess_llik_coi
)

results$zambezi_k1_nuts <- run_benchmark(
  "2. Zambezi K=1 freq_sampler='nuts'",
  z$data, list(freq_sampler = "nuts"), burnin = 150L, draws = 250L,
  ess_extractor = ess_llik_coi
)

results$zambezi_k3_fmodel <- run_benchmark(
  "3. Zambezi K=3 unlabelled F-model",
  z$data, list(num_populations = 3L), burnin = 150L, draws = 250L,
  ess_extractor = ess_llik_coi
)

results$zambezi_sf_rw <- run_benchmark(
  "4a. Zambezi site_field (rw)",
  z$data,
  list(population_labels = z$labels, site_field = TRUE,
       site_coordinates = z$coordinates, site_field_sampler = "rw"),
  burnin = 100L, draws = 150L, ess_extractor = ess_sf
)

results$zambezi_sf_nuts <- run_benchmark(
  "4b. Zambezi site_field (nuts)",
  z$data,
  list(population_labels = z$labels, site_field = TRUE,
       site_coordinates = z$coordinates, site_field_sampler = "nuts"),
  burnin = 100L, draws = 150L, ess_extractor = ess_sf
)

results$zambezi_paper <- run_benchmark(
  "5. Zambezi paper config (site_field='nuts' + clone_families gp=2)",
  z$data,
  list(population_labels = z$labels, site_field = TRUE,
       site_coordinates = z$coordinates, site_field_sampler = "nuts",
       free_origin = TRUE, clone_sharing = TRUE, clone_families = TRUE,
       group_parents = 2L, descent_share = TRUE),
  burnin = 100L, draws = 120L, ess_extractor = ess_sf
)

set.seed(501)
sim_rc150 <- simulate_data(
  coi_rate = 2.5, num_samples = 60,
  locus_freq_alphas = replicate(150, rep(1, 8), simplify = FALSE),
  epsilon_pos = 0.01, epsilon_neg = 0.05,
  read_depth = 1000, within_host_evenness = 0.5
)
results$readcount_150_nuts <- run_benchmark(
  "6. 150-locus read-count panel (N=60, L=150, A=8, within_host_sampler='nuts')",
  sim_rc150,
  list(count_observation = TRUE, within_host_sampler = "nuts"),
  burnin = 100L, draws = 150L, ess_extractor = ess_counts
)

cat("\n=== BENCHMARK COMPLETE ===\n")
