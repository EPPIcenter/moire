# ADR-0015, check 3: simulated clone families at a given family copying
# rate should be recovered with family ARI >= 0.9 in every chain, phi
# inside its 90% interval and the clones as well recovered as without
# families. The data are test-clone-sharing.R's family recovery data (15
# shared clones in 5 families, 120 samples, 30 loci), with phi as given.
# Run from the package root:
#
#   Rscript data-raw/shared_clone_checks/family_recovery.R [lib] [phi] [chains] [burnin] [samples] ["<extra run_mcmc args>"]
#
# `lib` is a library holding the moire build to check (default: the
# installed one). The report gives, per chain, the family and clone ARI of
# the co-family and co-carriage partitions (pairs above one half), phi's
# mean and 90% interval, the number of families of two or more clones and
# the clone split-merge's acceptances.

args <- commandArgs(trailingOnly = TRUE)
lib <- if (length(args) >= 1 && nzchar(args[1])) args[1] else NULL
phi <- if (length(args) >= 2) as.numeric(args[2]) else 0.6
num_chains <- if (length(args) >= 3) as.integer(args[3]) else 4L
burnin <- if (length(args) >= 4) as.integer(args[4]) else 300L
samples <- if (length(args) >= 5) as.integer(args[5]) else 300L
extra <- eval(parse(text = paste0("list(", if (length(args) >= 6) args[6] else "", ")")))
library(moire, lib.loc = lib)

set.seed(24)
sim <- simulate_data(
  coi_rate = 1.5, num_samples = 120,
  locus_freq_alphas = replicate(30, rep(1, 8), simplify = FALSE),
  epsilon_pos = 0.005, epsilon_neg = 0.1,
  clone_sharing_fraction = 0.6, clone_concentration = 8, founder_tilt = 1,
  # Concentration 1 at its 15 shared clones, as these families were drawn.
  clone_families = TRUE, family_joining_rate = 14 / 15, family_copying_rate = phi
)
n <- length(sim$sample_ids)
alone <- seq_len(n) + 1000L
true_clone <- ifelse(is.na(sim$sample_clone), alone, sim$sample_clone)
true_family <- ifelse(is.na(sim$sample_clone), alone,
                      sim$clone_family[sim$sample_clone])
cat(sprintf("phi = %.2f: %d carriers of %d shared clones in %d families (%d of two or more)\n",
            phi, sum(!is.na(sim$sample_clone)), length(unique(na.omit(sim$sample_clone))),
            length(unique(sim$clone_family)), sum(table(sim$clone_family) >= 2)))

adjusted_rand <- function(a, b) {
  tab <- table(a, b)
  pairs <- function(x) sum(choose(x, 2))
  expected <- pairs(rowSums(tab)) * pairs(colSums(tab)) / choose(length(a), 2)
  maximum <- (pairs(rowSums(tab)) + pairs(colSums(tab))) / 2
  (pairs(tab) - expected) / (maximum - expected)
}
# Samples joined when a pair's probability is above one half.
partition <- function(prob) {
  label <- seq_len(n)
  root <- function(x) {
    while (label[x] != x) x <- label[x]
    x
  }
  linked <- which(prob > 0.5 & upper.tri(prob), arr.ind = TRUE)
  for (k in seq_len(nrow(linked))) {
    a <- root(linked[k, 1])
    b <- root(linked[k, 2])
    label[max(a, b)] <- min(a, b)
  }
  vapply(seq_len(n), root, integer(1))
}

started <- Sys.time()
fit <- do.call(run_mcmc, c(list(
  sim, clone_sharing = TRUE, clone_families = TRUE,
  num_chains = num_chains, num_cores = min(num_chains, 2L),
  burnin = burnin, samples_per_chain = samples, verbose = FALSE, seed = 11L
), extra))
cat(sprintf("%.1f min\n", as.numeric(difftime(Sys.time(), started, units = "mins"))))
res <- t(vapply(seq_along(fit$chains), function(k) {
  chain <- fit$chains[k]
  rates <- chain[[1]]$acceptance_rates[[1]]
  draws <- chain[[1]]$family_copying_rate
  families <- vapply(seq_along(draws), function(t) {
    carried <- lapply(chain[[1]]$carried_clones, `[[`, t)
    held <- table(unlist(carried))
    shared <- as.integer(names(held)[held >= 2])
    sum(table(chain[[1]]$clone_family[[t]][shared]) >= 2)
  }, numeric(1))
  c(family_ari = adjusted_rand(true_family, partition(
      moire:::co_carriage_matrix(chain, n, by_family = TRUE))),
    clone_ari = adjusted_rand(true_clone, partition(moire:::co_carriage_matrix(chain, n))),
    phi = mean(draws), phi_lo = unname(quantile(draws, 0.05)),
    phi_hi = unname(quantile(draws, 0.95)), families_2 = stats::median(families),
    split = rates$clone_split_accept / max(rates$clone_split_attempt, 1),
    merge = rates$clone_merge_accept / max(rates$clone_merge_attempt, 1),
    posterior = mean(chain[[1]]$posterior_sample))
}, numeric(9)))
print(round(res, 3))
