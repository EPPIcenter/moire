# Two real populations, each with shared clones: are the populations still
# found with clone sharing on? Reports the adjusted Rand index of each
# chain's modal labels against the true populations, over every sample and
# separately over clone carriers and the rest. Run from the package root:
#
#   Rscript data-raw/shared_clone_checks/two_populations.R [lib] [K] [burnin] [samples]
#
# `lib` is a library holding the moire build to check (default: the
# installed one).

args <- commandArgs(trailingOnly = TRUE)
lib <- if (length(args) >= 1 && nzchar(args[1])) args[1] else NULL
num_populations <- if (length(args) >= 2) as.integer(args[2]) else 2L
burnin <- if (length(args) >= 3) as.integer(args[3]) else 300L
samples <- if (length(args) >= 4) as.integer(args[4]) else 200L
library(moire, lib.loc = lib)

set.seed(31)
freqs <- simulate_f_model_freqs(
  num_loci = 20, num_alleles = 6, drift = 0.1, num_populations = 2
)
population <- function(allele_freqs, prefix) {
  simulate_data(
    coi_rate = 1.5, num_samples = 60, allele_freqs = allele_freqs,
    epsilon_pos = 0.005, epsilon_neg = 0.1,
    clone_sharing_fraction = 0.6, clone_concentration = 4,
    sample_ids = paste0(prefix, 1:60)
  )
}
sim <- combine_simulated_data(population(freqs[[1]], "A"),
                              population(freqs[[2]], "B"))
carrier <- !is.na(sim$sample_clone)
cat(sprintf("%d samples, %d carriers of %d shared clones\n",
            length(sim$sample_ids), sum(carrier), ncol(sim$clone_founders)))

adjusted_rand <- function(a, b) {
  tab <- table(a, b)
  pairs <- function(x) sum(choose(x, 2))
  expected <- pairs(rowSums(tab)) * pairs(colSums(tab)) / choose(length(a), 2)
  maximum <- (pairs(rowSums(tab)) + pairs(colSums(tab))) / 2
  (pairs(tab) - expected) / (maximum - expected)
}

for (clone_sharing in c(TRUE, FALSE)) {
  fit <- run_mcmc(
    sim, num_populations = num_populations, clone_sharing = clone_sharing,
    num_chains = 2, num_cores = 2, burnin = burnin,
    samples_per_chain = samples, verbose = FALSE, seed = 3L
  )
  res <- t(vapply(fit$chains, function(chain) {
    labels <- moire:::label_matrix(chain)
    modal <- apply(labels, 2, function(x) as.integer(names(which.max(table(x)))))
    c(all = adjusted_rand(sim$group, modal),
      carriers = adjusted_rand(sim$group[carrier], modal[carrier]),
      others = adjusted_rand(sim$group[!carrier], modal[!carrier]),
      occupied = length(unique(labels[nrow(labels), ])))
  }, numeric(4)))
  cat(sprintf("\nclone_sharing = %s\n", clone_sharing))
  print(round(res, 3))
}
