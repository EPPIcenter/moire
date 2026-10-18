# Two real populations, each with shared clones: are the populations still
# found with clone sharing on? Reports the adjusted Rand index of each
# chain's modal labels against the true populations, over every sample and
# separately over clone carriers and the rest. Run from the package root:
#
#   Rscript data-raw/shared_clone_checks/two_populations.R [lib] [K] [burnin] [samples] [families]
#
# `lib` is a library holding the moire build to check (default: the
# installed one). With `families` TRUE (ADR-0015, ticket 04) each
# population's shared clones form clone families (phi = 0.6); without, they
# do not. Either way the fits are with clone families and with clone
# sharing alone, and without real families also without clone sharing. The
# report gives each chain's mean log posterior over its draws, how often
# the group-label move's class cap left a group in place, and the posterior
# families of two or more clones with their populations.
#
# In the environment: DATA_SEED (default 31) and FIT_SEED (default 3) set
# the seeds; FAMILY_LAW=urn fits the clone families under ADR-0016's urn
# founder law; RUNS (e.g. "clone_families") keeps only the runs named.

args <- commandArgs(trailingOnly = TRUE)
lib <- if (length(args) >= 1 && nzchar(args[1])) args[1] else NULL
num_populations <- if (length(args) >= 2) as.integer(args[2]) else 2L
burnin <- if (length(args) >= 3) as.integer(args[3]) else 300L
samples <- if (length(args) >= 4) as.integer(args[4]) else 200L
families <- length(args) >= 5 && as.logical(args[5])
data_seed <- as.integer(Sys.getenv("DATA_SEED", "31"))
fit_seed <- as.integer(Sys.getenv("FIT_SEED", "3"))
family_law <- Sys.getenv("FAMILY_LAW", "star")
keep_runs <- strsplit(Sys.getenv("RUNS", ""), ",")[[1]]
library(moire, lib.loc = lib)

set.seed(data_seed)
freqs <- simulate_f_model_freqs(
  num_loci = 20, num_alleles = 6, drift = 0.1, num_populations = 2
)
population <- function(allele_freqs, prefix) {
  simulate_data(
    coi_rate = 1.5, num_samples = 60, allele_freqs = allele_freqs,
    epsilon_pos = 0.005, epsilon_neg = 0.1,
    clone_sharing_fraction = 0.6, clone_concentration = 4,
    clone_families = families, family_copying_rate = 0.6,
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
  fit <- do.call(run_mcmc, c(list(
    sim, num_populations = num_populations,
    num_chains = 2, num_cores = 2, burnin = burnin,
    samples_per_chain = samples, verbose = FALSE, seed = fit_seed
  ), runs[[name]]))
  res <- t(vapply(fit$chains, function(chain) {
    labels <- moire:::label_matrix(chain)
    modal <- apply(labels, 2, function(x) as.integer(names(which.max(table(x)))))
    c(all = adjusted_rand(sim$group, modal),
      carriers = adjusted_rand(sim$group[carrier], modal[carrier]),
      others = adjusted_rand(sim$group[!carrier], modal[!carrier]),
      occupied = length(unique(labels[nrow(labels), ])),
      posterior = mean(chain$posterior_sample))
  }, numeric(5)))
  cat(sprintf("\n%s\n", name))
  print(round(res, 3))
  if (isTRUE(runs[[name]]$clone_sharing)) cat(group_cap(fit), "\n")
  if (isTRUE(runs[[name]]$clone_families)) {
    fams <- summarize_shared_clones(fit)$families
    cat(sprintf("posterior families: %d, %d of two or more clones\n",
                nrow(fams), sum(fams$clones >= 2)))
    print(head(fams[fams$clones >= 2, ], 10))
  }
}
