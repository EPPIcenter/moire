# ADR-0015, check 3, with ADR-0016's related groups: simulated groups at a
# given group drift F, recovered over several data sets. Each data set is
# test-clone-sharing.R's recovery setting (120 samples, 30 loci of 8
# alleles, 60% of samples carrying one of about 15 shared clones) at a
# family joining rate of 0.6, so that groups of two clones, the hardest to
# tell from chance on 30 loci, are common. One fit per data set; the check
# is on rates over data sets and chains (ADR-0015, 2026-10-14), since one
# data set has passed or failed by luck. Run from the package root:
#
#   [ONCE=1] [BURNIN_FACTOR=3] Rscript data-raw/shared_clone_checks/family_recovery.R [lib] [drift] [chains] [burnin] [samples] ["<extra run_mcmc args>"] [data_seeds]
#
# `lib` is a library holding the moire build to check (default: the
# installed one); [drift] the simulated F (default 0.36; run 0.36 and 0.72,
# where two clones of one group match at a locus as often as two of a star
# family at ADR-0015's phi = 0.6 and 0.85: F + (1 - F) sum p^2 against
# phi^2 + (1 - phi^2) sum p^2); [data_seeds] an R expression such as 24:28
# (default 24). Fits run BURNIN_FACTOR (default 3) times [burnin], since
# fresh fits settle about three times slower (ADR-0016, ticket 04). ONCE=1
# in the environment simulates with `family_clones_carried_once = TRUE`:
# samples alone at their clone carry a clone of their own, in the groups.
# The report gives, per data set and chain, the family and clone ARI of the
# co-family and co-carriage partitions (pairs above one half), F's mean and
# 90% interval, the number of groups of two or more shared clones and the
# clone split-merge's acceptances; then over all chains the share with
# family ARI >= 0.9 and with F inside its 90% interval, and the median
# family and clone ARI.

args <- commandArgs(trailingOnly = TRUE)
lib <- if (length(args) >= 1 && nzchar(args[1])) args[1] else NULL
drift <- if (length(args) >= 2) as.numeric(args[2]) else 0.36
num_chains <- if (length(args) >= 3) as.integer(args[3]) else 4L
burnin <- if (length(args) >= 4) as.integer(args[4]) else 300L
samples <- if (length(args) >= 5) as.integer(args[5]) else 300L
extra <- eval(parse(text = paste0("list(", if (length(args) >= 6) args[6] else "", ")")))
data_seeds <- if (length(args) >= 7) eval(parse(text = args[7])) else 24L
fit_burnin <- as.integer(round(burnin * as.numeric(Sys.getenv("BURNIN_FACTOR", "3"))))
once <- Sys.getenv("ONCE", "0") == "1"
library(moire, lib.loc = lib)

adjusted_rand <- function(a, b) {
  tab <- table(a, b)
  pairs <- function(x) sum(choose(x, 2))
  expected <- pairs(rowSums(tab)) * pairs(colSums(tab)) / choose(length(a), 2)
  maximum <- (pairs(rowSums(tab)) + pairs(colSums(tab))) / 2
  (pairs(tab) - expected) / (maximum - expected)
}
# Samples joined when a pair's probability is above one half.
partition <- function(prob, n = nrow(prob)) {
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

check_one <- function(seed) {
  set.seed(seed)
  sim <- simulate_data(
    coi_rate = 1.5, num_samples = 120,
    locus_freq_alphas = replicate(30, rep(1, 8), simplify = FALSE),
    epsilon_pos = 0.005, epsilon_neg = 0.1,
    clone_sharing_fraction = 0.6, clone_concentration = 8, founder_tilt = 1,
    clone_families = TRUE, family_joining_rate = 0.6, group_drift = drift,
    family_clones_carried_once = once
  )
  n <- length(sim$sample_ids)
  alone <- seq_len(n) + 1000L
  true_clone <- ifelse(is.na(sim$sample_clone), alone, sim$sample_clone)
  true_family <- ifelse(is.na(sim$sample_clone), alone,
                        sim$clone_family[sim$sample_clone])
  sizes <- sort(tabulate(sim$clone_family), decreasing = TRUE)
  shared <- tabulate(sim$sample_clone, length(sim$clone_family)) >= 2
  cat(sprintf("\n== data seed %d, F = %.2f: %d carriers of %d clones (%d shared), groups of %s\n",
              seed, drift, sum(!is.na(sim$sample_clone)), length(sim$clone_family),
              sum(shared), paste(sizes, collapse = ", ")))
  started <- Sys.time()
  fit <- do.call(run_mcmc, c(list(
    sim, clone_sharing = TRUE, clone_families = TRUE,
    num_chains = num_chains, num_cores = min(num_chains, 2L),
    burnin = fit_burnin, samples_per_chain = samples, verbose = FALSE, seed = 11L
  ), extra))
  cat(sprintf("%.1f min\n", as.numeric(difftime(Sys.time(), started, units = "mins"))))
  res <- t(vapply(seq_along(fit$chains), function(k) {
    chain <- fit$chains[k]
    rates <- chain[[1]]$acceptance_rates[[1]]
    draws <- chain[[1]]$group_drift
    families <- vapply(seq_along(draws), function(t) {
      carried <- lapply(chain[[1]]$carried_clones, `[[`, t)
      held <- table(unlist(carried))
      shared <- as.integer(names(held)[held >= 2])
      sum(table(chain[[1]]$clone_family[[t]][shared]) >= 2)
    }, numeric(1))
    c(family_ari = adjusted_rand(true_family, partition(
        moire:::co_carriage_matrix(chain, n, by_family = TRUE))),
      clone_ari = adjusted_rand(true_clone, partition(moire:::co_carriage_matrix(chain, n))),
      drift = mean(draws), drift_lo = unname(quantile(draws, 0.05)),
      drift_hi = unname(quantile(draws, 0.95)), families_2 = stats::median(families),
      true_families_2 = sum(tabulate(sim$clone_family[shared]) >= 2),
      xi = mean(chain[[1]]$family_joining_rate),
      split = rates$clone_split_accept / max(rates$clone_split_attempt, 1),
      merge = rates$clone_merge_accept / max(rates$clone_merge_attempt, 1),
      posterior = mean(chain[[1]]$posterior_sample))
  }, numeric(11)))
  print(round(res, 3))
  res
}

all <- do.call(rbind, lapply(data_seeds, check_one))
cat(sprintf(paste0("\nOver %d chains of %d data sets at F = %.2f: family ARI >= 0.9 in %.0f%%, ",
                   "median family ARI %.3f, median clone ARI %.3f, F inside its 90%% interval in %.0f%%\n"),
            nrow(all), length(data_seeds), drift, 100 * mean(all[, "family_ari"] >= 0.9),
            stats::median(all[, "family_ari"]), stats::median(all[, "clone_ari"]),
            100 * mean(all[, "drift_lo"] <= drift & drift <= all[, "drift_hi"])))
