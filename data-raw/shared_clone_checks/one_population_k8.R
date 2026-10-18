# ADR-0014, check 4: on one-population data with Zambezi-like clone
# sharing, a K = 8 fit with clone sharing should end with one occupied
# population in every chain; without it, the spare populations take the
# clones. Run from the package root:
#
#   Rscript data-raw/shared_clone_checks/one_population_k8.R [lib] [chains] [burnin] [samples] [families]
#
# `lib` is a library holding the moire build to check (default: the
# installed one). With `families` TRUE (ADR-0015, ticket 04) the shared
# clones form clone families (phi = 0.6); without, they do not. Either way
# the fits are with clone families and with clone sharing alone, and
# without real families also without clone sharing. The report gives each
# chain's mean log posterior over its draws and how often the group-label
# move's class cap left a group in place.
#
# In the environment: DATA_SEED (default 21) and FIT_SEED (default 5) set
# the seeds; FAMILY_LAW=urn fits the clone families under ADR-0016's urn
# founder law; RUNS (e.g. "clone_families") keeps only the runs named;
# CORES (default the chains) caps the cores.

args <- commandArgs(trailingOnly = TRUE)
lib <- if (length(args) >= 1 && nzchar(args[1])) args[1] else NULL
num_chains <- if (length(args) >= 2) as.integer(args[2]) else 4L
burnin <- if (length(args) >= 3) as.integer(args[3]) else 500L
samples <- if (length(args) >= 4) as.integer(args[4]) else 300L
families <- length(args) >= 5 && as.logical(args[5])
data_seed <- as.integer(Sys.getenv("DATA_SEED", "21"))
fit_seed <- as.integer(Sys.getenv("FIT_SEED", "5"))
family_law <- Sys.getenv("FAMILY_LAW", "star")
keep_runs <- strsplit(Sys.getenv("RUNS", ""), ",")[[1]]
cores <- as.integer(Sys.getenv("CORES", num_chains))
library(moire, lib.loc = lib)

set.seed(data_seed)
sim <- simulate_data(
  coi_rate = 1.5, num_samples = 120,
  locus_freq_alphas = replicate(30, rep(1, 8), simplify = FALSE),
  epsilon_pos = 0.005, epsilon_neg = 0.1,
  clone_sharing_fraction = 0.6, clone_concentration = 8,
  clone_families = families, family_copying_rate = 0.6
)
cat(sprintf("%d samples, %d carriers of %d shared clones\n",
            length(sim$sample_ids), sum(!is.na(sim$sample_clone)),
            ncol(sim$clone_founders)))
if (families) {
  cat(sprintf("%d clone families, %d of two or more clones\n",
              length(unique(sim$clone_family)),
              sum(table(sim$clone_family) >= 2)))
}

occupancy <- function(fit) {
  t(vapply(fit$chains, function(chain) {
    labels <- moire:::label_matrix(chain)
    occupied <- apply(labels, 1, function(z) length(unique(z)))
    c(last = occupied[length(occupied)], mean = mean(occupied),
      one = mean(occupied == 1), max = max(occupied),
      posterior = mean(chain$posterior_sample))
  }, numeric(5)))
}

# Groups the group-label move visited and those it left in place (cold
# chain), summed over chains.
group_cap <- function(fit) {
  rates <- lapply(fit$chains, function(chain) chain$acceptance_rates[[1]])
  attempts <- sum(vapply(rates, function(r) as.numeric(r$clone_group_attempt), 1))
  capped <- sum(vapply(rates, function(r) as.numeric(r$clone_group_capped), 1))
  sprintf("group cap: %d of %d group visits left in place (%.2f%%)",
          capped, attempts, 100 * capped / max(attempts, 1))
}

runs <- list(clone_families = list(clone_sharing = TRUE, clone_families = TRUE,
                                    family_founder_law = family_law),
             clone_sharing = list(clone_sharing = TRUE))
if (!families) {
  runs$none <- list(clone_sharing = FALSE)
}
if (length(keep_runs)) runs <- runs[intersect(names(runs), keep_runs)]
cat(sprintf("data seed %d, fit seed %d, family founder law %s\n",
            data_seed, fit_seed, family_law))
for (name in names(runs)) {
  started <- Sys.time()
  fit <- do.call(run_mcmc, c(list(
    sim, num_populations = 8,
    num_chains = num_chains, num_cores = cores,
    burnin = burnin, samples_per_chain = samples, verbose = FALSE, seed = fit_seed
  ), runs[[name]]))
  cat(sprintf("\n%s (%.1f min)\n", name,
              as.numeric(difftime(Sys.time(), started, units = "mins"))))
  print(round(occupancy(fit), 3))
  if (isTRUE(runs[[name]]$clone_sharing)) cat(group_cap(fit), "\n")
}
