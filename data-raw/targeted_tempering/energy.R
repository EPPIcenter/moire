# ADR-0016, tickets 14 and 15: the tempered samples' energy at fixed
# temperatures, one chain each, on kin_group.R's KIN=population data (11
# samples at drift 0.35 sharing clones), S the 11. Its mean against beta is
# what a swap between rungs pays. With <terms> "likelihood" (ticket 14) the
# energy is l_S, the 11 samples' whole likelihood; with "transmission"
# (ticket 15) it is l_T,S, their transmission terms alone (the fit's
# data_tx_llik), and l_S is printed alongside.
#
#   Rscript data-raw/targeted_tempering/energy.R <lib> <terms> [betas, comma-separated] [cores]
suppressMessages(library(moire, lib.loc = commandArgs(trailingOnly = TRUE)[1]))
a <- commandArgs(trailingOnly = TRUE)
terms <- a[2]
betas <- if (length(a) >= 3) as.numeric(strsplit(a[3], ",")[[1]]) else c(1, 0.95, 0.9, 0.8)
cores <- if (length(a) >= 4) as.integer(a[4]) else 4L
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
res <- parallel::mclapply(betas, function(b) {
  fit <- run_mcmc(sim, num_populations = 8, clone_sharing = TRUE, clone_families = TRUE,
    burnin = 1000, samples_per_chain = 1000, thin = 2, pt_chains = c(b, b), adapt_temp = FALSE,
    tempered_samples = sim$sample_ids[S], tempering_terms = terms, seed = 11L, verbose = FALSE)
  L <- do.call(cbind, fit$chains[[1]]$data_llik)
  lS <- rowSums(L[, S])
  chain <- fit$chains[[1]]
  # Where the heat goes: S's mean COI, the share of S in its modal
  # population, and the share of S carrying a clone, averaged over steps.
  coi <- mean(do.call(cbind, chain$coi)[, S])
  z <- moire:::label_matrix(chain)[, S, drop = FALSE]
  together <- mean(apply(z, 1, function(x) max(tabulate(x)) / length(x)))
  carriers <- mean(vapply(seq_along(chain$carried_clones[[1]]), function(t) {
    mean(vapply(S, function(i) length(chain$carried_clones[[i]][[t]]) > 0, logical(1)))
  }, numeric(1)))
  out <- c(beta = b, l_S = mean(lS), sd_S = sd(lS), coi_S = coi,
           together = together, carriers = carriers)
  if (terms == "transmission") {
    T <- do.call(cbind, fit$chains[[1]]$data_tx_llik)
    lT <- rowSums(T[, S])
    out <- c(out, l_TS = mean(lT), sd_TS = sd(lT))
  }
  out
}, mc.cores = cores)
res <- do.call(rbind, res)
print(cbind(beta = res[, 1], round(res[, -1, drop = FALSE], 2)))
