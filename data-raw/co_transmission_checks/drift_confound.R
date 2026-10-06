# Drift confound on the co-transmission fraction (ADR-0009, postscript 1).
#
# Two populations of 100 share one co-transmission fraction, omega = 0.4,
# and differ by drift F at 60 eight-allele loci. Each data set is fitted
# ignoring the structure (num_populations = 1) and modelling it
# (num_populations = 2). A single population of 200 at the same omega is the
# no-structure control. With the structure modelled, both populations'
# fractions should read the shared truth.
#
#   Rscript data-raw/co_transmission_checks/drift_confound.R <lib> <out.rds> [cells]
#
# <lib> is the library holding the moire build to test, so the same cells
# can be run against two builds. [cells] is a comma-separated subset of the
# cell names below; all by default. MOIRE_CHECK_SWEEPS sets burn-in and
# samples per chain (shorten it for a smoke test); MOIRE_CHECK_CORES the
# number of cells run at once.

args <- commandArgs(trailingOnly = TRUE)
lib <- args[1]
out <- args[2]
library(moire, lib.loc = lib)

omega <- 0.4
n_per_pop <- 100
num_loci <- 60
num_alleles <- 8
sweeps <- as.integer(Sys.getenv("MOIRE_CHECK_SWEEPS", "2000"))

cells <- expand.grid(
  drift = c(0.05, 0.15), k = c(1L, 2L), seed = c(1L, 2L),
  stringsAsFactors = FALSE
)
cells <- rbind(cells, data.frame(drift = NA, k = 1L, seed = c(1L, 2L)))
cells$name <- ifelse(
  is.na(cells$drift),
  sprintf("control_s%d", cells$seed),
  sprintf("F%.2f_K%d_s%d", cells$drift, cells$k, cells$seed)
)
if (length(args) > 2) {
  cells <- cells[cells$name %in% strsplit(args[3], ",")[[1]], ]
}

simulate_population <- function(freqs, n, prefix) {
  moire::simulate_data(
    mean_coi = 3, num_samples = n, allele_freqs = freqs,
    epsilon_pos = 0.01, epsilon_neg = 0.1,
    co_transmission_fraction = omega, co_transmission_duplication = 1 / 3,
    sample_ids = paste0(prefix, seq_len(n))
  )
}

simulate_cell <- function(drift, seed) {
  set.seed(seed)
  if (is.na(drift)) {
    freqs <- moire::simulate_f_model_freqs(
      num_loci = num_loci, num_alleles = num_alleles, drift = 0.05
    )
    sim <- simulate_population(freqs, 2 * n_per_pop, "s")
    sim$group <- rep(1L, 2 * n_per_pop)
    return(sim)
  }
  freqs <- moire::simulate_f_model_freqs(
    num_loci = num_loci, num_alleles = num_alleles, drift = drift,
    num_populations = 2
  )
  a <- simulate_population(freqs[[1]], n_per_pop, "a")
  b <- simulate_population(freqs[[2]], n_per_pop, "b")
  sim <- moire::combine_simulated_data(a, b)
  sim$group <- rep(1:2, each = n_per_pop)
  sim
}

# Share of samples whose modal population matches the simulated one, under
# the better of the two matchings.
purity <- function(fit, truth) {
  assign <- moire::summarize_population_assignments(fit)
  assign <- assign[assign$modal, ]
  modal <- assign$population[match(fit$args$data$sample_ids, assign$sample_id)]
  max(mean(modal == truth), mean((3L - modal) == truth))
}

run_cell <- function(cell) {
  sim <- simulate_cell(cell$drift, cell$seed)
  started <- Sys.time()
  fit <- moire::run_mcmc(
    sim, is_missing = sim$is_missing,
    co_transmission = TRUE, num_populations = cell$k,
    burnin = sweeps, samples_per_chain = sweeps, num_chains = 2,
    pt_chains = 1, seed = 100L + cell$seed, verbose = FALSE
  )
  minutes <- as.numeric(difftime(Sys.time(), started, units = "mins"))
  res <- list(
    cell = cell, minutes = minutes,
    co_transmission = moire::summarize_co_transmission(fit)
  )
  if (cell$k > 1) {
    res$purity <- purity(fit, sim$group)
    res$weights <- moire::summarize_population_weights(fit)
  }
  res
}

results <- parallel::mclapply(
  split(cells, seq_len(nrow(cells))), run_cell,
  mc.cores = as.integer(Sys.getenv("MOIRE_CHECK_CORES", nrow(cells)))
)
names(results) <- cells$name
results$build <- list(
  lib = lib, version = as.character(utils::packageVersion("moire", lib.loc = lib)),
  sweeps = sweeps
)
saveRDS(results, out)
