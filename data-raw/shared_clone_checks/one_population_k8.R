# ADR-0014, check 4: on one-population data with Zambezi-like clone
# sharing, a K = 8 fit with clone sharing should end with one occupied
# population in every chain; without it, the spare populations take the
# clones. Run from the package root:
#
#   Rscript data-raw/shared_clone_checks/one_population_k8.R [lib] [chains] [burnin] [samples]
#
# `lib` is a library holding the moire build to check (default: the
# installed one).

args <- commandArgs(trailingOnly = TRUE)
lib <- if (length(args) >= 1 && nzchar(args[1])) args[1] else NULL
num_chains <- if (length(args) >= 2) as.integer(args[2]) else 4L
burnin <- if (length(args) >= 3) as.integer(args[3]) else 500L
samples <- if (length(args) >= 4) as.integer(args[4]) else 300L
library(moire, lib.loc = lib)

set.seed(21)
sim <- simulate_data(
  coi_rate = 1.5, num_samples = 120,
  locus_freq_alphas = replicate(30, rep(1, 8), simplify = FALSE),
  epsilon_pos = 0.005, epsilon_neg = 0.1,
  clone_sharing_fraction = 0.6, clone_concentration = 8
)
cat(sprintf("%d samples, %d carriers of %d shared clones\n",
            length(sim$sample_ids), sum(!is.na(sim$sample_clone)),
            ncol(sim$clone_founders)))

occupancy <- function(fit) {
  t(vapply(fit$chains, function(chain) {
    labels <- moire:::label_matrix(chain)
    occupied <- apply(labels, 1, function(z) length(unique(z)))
    c(last = occupied[length(occupied)], mean = mean(occupied),
      one = mean(occupied == 1), max = max(occupied))
  }, numeric(4)))
}

for (clone_sharing in c(TRUE, FALSE)) {
  started <- Sys.time()
  fit <- run_mcmc(
    sim, num_populations = 8, clone_sharing = clone_sharing,
    num_chains = num_chains, num_cores = num_chains,
    burnin = burnin, samples_per_chain = samples, verbose = FALSE, seed = 5L
  )
  cat(sprintf("\nclone_sharing = %s (%.1f min)\n", clone_sharing,
              as.numeric(difftime(Sys.time(), started, units = "mins"))))
  print(round(occupancy(fit), 3))
}
