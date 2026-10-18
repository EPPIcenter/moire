# Ticket 10 (related groups): the population checks against the drift cap.
# The data are one_population_k8.R's (120 samples, one population) and
# two_populations.R's (two populations of 60 drifted F = 0.1 apart), both
# with shared clones in clone families (phi = 0.6), over several data seeds.
# Each is fitted from random labels without clone sharing and with clone
# families, at each `max_population_drift` (`off` is 0.99, the uncapped prior). Rates
# per chain:
#   one population, K = 8: share of steps with one occupied population;
#     a chain passes at >= 0.89 (ADR-0015, 2026-10-15)
#   two populations, K = 2: adjusted Rand index of the modal labels
#     against the truth; a chain passes at >= 0.9
# Run from the package root:
#
#   Rscript data-raw/shared_clone_checks/drift_cap_populations.R <lib> <one|two> [caps] [data_seeds] [chains] [cores] [burnin] [samples]
#
# caps default off,0.15,0.25,0.35; data_seeds 21,22,23 (one) or 31,32,33
# (two); chains 4 (one) or 2 (two), run on `cores` (default 2); burnin and
# samples 500 and 300 (one) or 300 and 200 (two), as in the original scripts.

a <- commandArgs(trailingOnly = TRUE)
lib <- a[1]
check <- match.arg(a[2], c("one", "two"))
one <- check == "one"
arg <- function(i, default) if (length(a) >= i && nzchar(a[i])) a[i] else default
caps <- strsplit(arg(3, "off,0.15,0.25,0.35"), ",")[[1]]
seeds <- as.integer(strsplit(arg(4, if (one) "21,22,23" else "31,32,33"), ",")[[1]])
chains <- as.integer(arg(5, if (one) 4 else 2))
cores <- as.integer(arg(6, 2))
burnin <- as.integer(arg(7, if (one) 500 else 300))
samples <- as.integer(arg(8, if (one) 300 else 200))
suppressMessages(library(moire, lib.loc = lib))

simulate_one <- function(seed) {
  set.seed(seed)
  simulate_data(
    coi_rate = 1.5, num_samples = 120,
    locus_freq_alphas = replicate(30, rep(1, 8), simplify = FALSE),
    epsilon_pos = 0.005, epsilon_neg = 0.1,
    clone_sharing_fraction = 0.6, clone_concentration = 8,
    clone_families = TRUE, family_copying_rate = 0.6
  )
}

simulate_two <- function(seed) {
  set.seed(seed)
  freqs <- simulate_f_model_freqs(
    num_loci = 20, num_alleles = 6, drift = 0.1, num_populations = 2
  )
  population <- function(allele_freqs, prefix) {
    simulate_data(
      coi_rate = 1.5, num_samples = 60, allele_freqs = allele_freqs,
      epsilon_pos = 0.005, epsilon_neg = 0.1,
      clone_sharing_fraction = 0.6, clone_concentration = 4,
      clone_families = TRUE, family_copying_rate = 0.6,
      sample_ids = paste0(prefix, 1:60)
    )
  }
  combine_simulated_data(population(freqs[[1]], "A"), population(freqs[[2]], "B"))
}

adjusted_rand <- function(a, b) {
  tab <- table(a, b)
  pairs <- function(x) sum(choose(x, 2))
  expected <- pairs(rowSums(tab)) * pairs(colSums(tab)) / choose(length(a), 2)
  maximum <- (pairs(rowSums(tab)) + pairs(colSums(tab))) / 2
  if (maximum == expected) return(0)
  (pairs(tab) - expected) / (maximum - expected)
}

chain_rate <- function(chain, sim) {
  labels <- moire:::label_matrix(chain)
  occupied <- apply(labels, 1, function(z) length(unique(z)))
  modal <- apply(labels, 2, function(x) as.integer(names(which.max(table(x)))))
  drift <- unlist(chain$population_drift)
  c(rate = if (one) mean(occupied == 1) else adjusted_rand(sim$group, modal),
    mean_occupied = mean(occupied), max_drift_seen = max(drift),
    posterior = mean(chain$posterior_sample))
}

fits <- list(none = list(clone_sharing = FALSE),
             clone_families = list(clone_sharing = TRUE, clone_families = TRUE))
pass_at <- if (one) 0.89 else 0.9
rows <- list()
for (seed in seeds) {
  sim <- if (one) simulate_one(seed) else simulate_two(seed)
  for (fit_name in names(fits)) {
    for (cap in caps) {
      started <- Sys.time()
      fit <- do.call(run_mcmc, c(list(
        sim, num_populations = if (one) 8L else 2L,
        num_chains = chains, num_cores = cores, burnin = burnin,
        samples_per_chain = samples, verbose = FALSE, seed = if (one) 5L else 3L,
        max_population_drift = if (cap == "off") 0.99 else as.numeric(cap)
      ), fits[[fit_name]]))
      r <- t(vapply(fit$chains, chain_rate, numeric(4), sim = sim))
      minutes <- as.numeric(difftime(Sys.time(), started, units = "mins"))
      cat(sprintf("seed %d, %s, max_population_drift %s (%.1f min)\n", seed, fit_name, cap, minutes))
      print(round(r, 3))
      rows[[length(rows) + 1]] <- data.frame(
        seed = seed, fit = fit_name, cap = cap, chain = seq_len(nrow(r)), r
      )
    }
  }
}
all <- do.call(rbind, rows)
cat(sprintf("\nchains passing (rate >= %.2f), over data seeds %s\n", pass_at,
            paste(seeds, collapse = ", ")))
summary <- aggregate(rate ~ fit + cap, all, function(x) sprintf("%d of %d", sum(x >= pass_at), length(x)))
summary$mean_rate <- aggregate(rate ~ fit + cap, all, mean)$rate
print(summary, row.names = FALSE)
