# ADR-0016, ticket 14: the tempered samples' log likelihood l_S at fixed
# temperatures, one chain each, on kin_group.R's KIN=population data (11
# samples at drift 0.35 sharing clones), S the 11. Its mean against beta
# is what a swap between rungs pays. Rscript data-raw/targeted_tempering/energy.R
# (edit the library path).
suppressMessages(library(moire, lib.loc = "/tmp/rg-14-lib"))
set.seed(1)
freqs <- lapply(seq_len(26), function(l) { p <- as.numeric(rdirichlet(1, rep(1, 8))); stats::setNames(p, paste0("L", l, "_", seq_len(8))) })
names(freqs) <- paste0("L", seq_len(26))
theta <- (1 - 0.35) / 0.35
kin_freqs <- lapply(freqs, function(p) stats::setNames(as.numeric(rdirichlet(1, pmax(theta * p, 1e-3))), names(p)))
main <- simulate_data(coi_rate = 1.5, num_samples = 189, allele_freqs = freqs, epsilon_pos = 0.005, epsilon_neg = 0.1, clone_sharing_fraction = 0.3, clone_concentration = 10)
small <- simulate_data(coi_rate = 1.5, num_samples = 11, allele_freqs = kin_freqs, epsilon_pos = 0.005, epsilon_neg = 0.1, clone_sharing_fraction = 0.6, clone_concentration = 3)
sim <- main; sim$data <- Map(function(a, b) c(a, b), main$data, small$data)
sim$sample_ids <- paste0("S", 1:200); sim$is_missing <- cbind(main$is_missing, small$is_missing)
S <- 190:200
res <- parallel::mclapply(c(1, 0.95, 0.9, 0.8), function(b) {
  fit <- run_mcmc(sim, num_populations = 8, clone_sharing = TRUE, clone_families = TRUE, family_founder_law = "urn",
    burnin = 1000, samples_per_chain = 1000, thin = 2, pt_chains = c(b, b), adapt_temp = FALSE,
    tempered_samples = sim$sample_ids[S], seed = 11L, verbose = FALSE)
  L <- do.call(cbind, fit$chains[[1]]$data_llik)
  lS <- rowSums(L[, S])
  c(beta = b, mean = mean(lS), sd = sd(lS))
}, mc.cores = 4)
print(do.call(rbind, res))
