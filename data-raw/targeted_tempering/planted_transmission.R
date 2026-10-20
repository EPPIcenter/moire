# Ticket 15's planted errors against the transmission-tempering probes.
# Build a copy of src/ with the plants guarded by the environment variable
# MOIRE_PLANT ("latent": the latent move heats the whole term; "swap": the
# swap reads the tempered samples' whole likelihood; "total": the running
# totals heat the observation terms too) into a library, then
#   MOIRE_PLANT=<plant> Rscript planted_transmission.R <lib> [plant]
# Prints each probe's p-values and errors. With no plant every probe should
# be clean.
argv <- commandArgs(trailingOnly = TRUE)
library(moire, lib.loc = argv[[1]])
plant <- Sys.getenv("MOIRE_PLANT", "none")
probe_args <- function(data, ...) {
  opts <- list(verbose = FALSE, burnin = 1, samples_per_chain = 1,
               pt_chains = 1, seed = 5L)
  extra <- list(...)
  opts[names(extra)] <- extra
  moire:::chain_args(do.call(moire:::resolve_mcmc_args, c(list(data), opts)), 1)
}
p_value <- function(count, prob) {
  expected <- prob * sum(count)
  big <- expected >= 5
  obs <- c(count[big], sum(count[!big]))
  ex <- c(expected[big], sum(expected[!big]))
  stats::pchisq(sum((obs - ex)^2 / ex), length(obs) - 1, lower.tail = FALSE)
}
set.seed(1)
data <- moire::simulate_data(
  coi_rate = 1.5, num_samples = 2, locus_freq_alphas = list(rep(1, 2)),
  epsilon_pos = 0.05, epsilon_neg = 0.1
)
args <- probe_args(data, tempered_samples = data$sample_ids[1],
  tempering_terms = "transmission", clone_sharing = TRUE,
  clone_families = TRUE, max_shared_clones = 2L, max_coi = 3L)
args$pt_chains <- 0.3
for (moves in c("latent", "m")) {
  res <- moire:::coi_slot_probe(args, z = c(0L, 0L), rho = 0.6, gamma = 1.5,
    eta = 0.1, draws = 100000L, moves = moves, xi = 0.6, group_drift = 0.4,
    coi_rate = 2)
  cat(sprintf("%s coi_slot_probe %s: p %.3g, drift %.3g, spread %.3g\n",
              plant, moves, p_value(res$count, res$prob), res$drift,
              res$joint_spread))
}
args$pt_chains <- c(1, 0.3)
res <- moire:::coi_swap_probe(args, z = c(0L, 0L), rho = 0.6, gamma = 1.5,
  eta = 0.1, draws = 40000L, xi = 0.6, group_drift = 0.4, coi_rate = 2)
cat(sprintf("%s coi_swap_probe: cold p %.3g, hot p %.3g, accepted %d\n", plant,
            p_value(res$count_cold, res$prob_cold),
            p_value(res$count_hot, res$prob_hot), res$accepted))
set.seed(1)
data <- moire::simulate_data(
  coi_rate = 2, num_samples = 6,
  locus_freq_alphas = replicate(3, rep(1, 4), simplify = FALSE),
  epsilon_pos = 0.01, epsilon_neg = 0.1)
args <- probe_args(data, tempered_samples = data$sample_ids[1:3],
  tempering_terms = "transmission", burnin = 20, max_coi = 6)
args$pt_chains <- 0.3
res <- moire:::tempered_target_probe(args, sweeps = 10)
cat(sprintf("%s tempered_target_probe: drift %.3g, eff COI %.3g / %.3g\n",
            plant, res$drift, res$eff_coi_conditional, res$eff_coi_marginal))
