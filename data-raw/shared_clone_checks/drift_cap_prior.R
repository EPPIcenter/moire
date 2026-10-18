# Ticket 10: with the drift prior truncated to [1e-6, max_population_drift] and learned
# (hierarchical_drift = TRUE), a run with every observation missing
# reproduces the prior: mu ~ Uniform(0.001, 0.999), kappa ~ Gamma(2, scale
# 10), F_k ~ Beta(mu kappa, (1 - mu) kappa) truncated. The reference is a
# direct Monte Carlo draw from that prior. Leaving the truncated normaliser
# out of the mu and kappa updates pulls mu below the cap; the check should
# show that when the normaliser is removed from Chain::log_drift_density.
# Run from the package root:
#
#   Rscript data-raw/shared_clone_checks/drift_cap_prior.R <lib> [caps]
#
# <lib> holds the moire build to check; caps defaults to 0.15,0.25,0.35.

args <- commandArgs(trailingOnly = TRUE)
suppressMessages(library(moire, lib.loc = args[1]))
caps <- if (length(args) > 1) as.numeric(strsplit(args[2], ",")[[1]]) else c(0.15, 0.25, 0.35)

set.seed(11)
af <- lapply(1:2, function(l) setNames(rep(0.25, 4), paste0("L", l, "_", 1:4)))
names(af) <- c("L1", "L2")
data <- simulate_data(coi_rate = 1.5, num_samples = 8, epsilon_pos = 0.01,
                      epsilon_neg = 0.05, allele_freqs = af, missingness = 0)
missing <- matrix(TRUE, nrow = 2, ncol = 8)

reference <- function(cap, n = 2e5) {
  mu <- runif(n, 1e-3, 1 - 1e-3)
  kappa <- rgamma(n, 2, scale = 10)
  a <- mu * kappa
  b <- (1 - mu) * kappa
  lo <- pbeta(1e-6, a, b)
  hi <- pbeta(cap, a, b)
  f <- qbeta(lo + runif(n) * (hi - lo), a, b)
  list(mu = mu, kappa = kappa, f = pmin(pmax(f, 1e-6), cap))
}

compare <- function(name, sampled, ref, probs = c(0.1, 0.25, 0.5, 0.75, 0.9)) {
  q <- rbind(sampled = quantile(sampled, probs), prior = quantile(ref, probs))
  ks <- suppressWarnings(ks.test(sampled, ref)$statistic)
  cat(sprintf("  %-6s mean %.3f (prior %.3f)  KS D %.3f\n", name,
              mean(sampled), mean(ref), ks))
  print(round(q, 3))
}

for (cap in caps) {
  res <- run_mcmc(data, is_missing = missing, verbose = FALSE,
                  num_populations = 2, burnin = 500, samples_per_chain = 40000,
                  max_coi = 6, seed = 5L, hierarchical_drift = TRUE,
                  split_merge_interval = 0, max_population_drift = cap)
  chain <- res$chains[[1]]
  ref <- reference(cap)
  cat(sprintf("max_population_drift = %.2f\n", cap))
  compare("mu", chain$population_drift_mean, ref$mu)
  compare("kappa", chain$population_drift_concentration, ref$kappa)
  compare("F", unlist(chain$population_drift), ref$f)
}
