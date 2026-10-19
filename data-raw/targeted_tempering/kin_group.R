# ADR-0016, ticket 14: a planted kin group that the model can hold as a
# population or as a related group, at K = 8, untempered against targeted
# tempering. Data, NUM_SAMPLES (default 200) samples on 26 loci of 8
# alleles, COI rate 1.5: with KIN=cross (simulate_meiotic_data) one cross
# of OFFSPRING offspring (default 11), each a clone carried by two hosts,
# in one population; with KIN=population a small population at drift
# KIN_DRIFT (see below). A cross of 11, 20 or 30 was a group in every
# untempered chain, so KIN=population is the check. Fits: urn families, clone sharing, K = 8, as zambezi_groups_fit.R
# fits Zambezi. Run from the package root:
#
#   Rscript data-raw/targeted_tempering/kin_group.R <lib> <out.rds> <mode> [chains] [burnin] [samples] [rungs] [seed] [data_seed] [cores] [min_temp]
#
# <mode> is "untempered" or "targeted" (pt_chains = [rungs] from 1 to
# [min_temp], geometric, adapted; targeted_tempering at its defaults).
# Defaults: 4 chains, 2,000 + 1,000 sweeps thinned by 5, 6 rungs, seed
# 7100, data seed 1, 4 cores, min_temp 0.3. Prints, per chain, the share of
# recorded steps the cross's carriers spend in each state (see
# kin_group_state) and, tempered, the tempered samples and the swap
# acceptance per rung; saves the fit and the summary to <out.rds>.

a <- commandArgs(trailingOnly = TRUE)
lib <- a[1]
out <- a[2]
mode <- a[3]
stopifnot(mode %in% c("untempered", "targeted"))
num_chains <- if (length(a) >= 4) as.integer(a[4]) else 4L
burnin <- if (length(a) >= 5) as.integer(a[5]) else 2000L
samples <- if (length(a) >= 6) as.integer(a[6]) else 1000L
rungs <- if (length(a) >= 7) as.integer(a[7]) else 6L
seed <- if (length(a) >= 8) as.integer(a[8]) else 7100L
data_seed <- if (length(a) >= 9) as.integer(a[9]) else 1L
cores <- if (length(a) >= 10) as.integer(a[10]) else 4L
min_temp <- if (length(a) >= 11) as.numeric(a[11]) else 0.3
offspring <- as.integer(Sys.getenv("OFFSPRING", "11"))
num_samples <- as.integer(Sys.getenv("NUM_SAMPLES", "200"))
suppressMessages(library(moire, lib.loc = lib))

set.seed(data_seed)
freqs <- lapply(seq_len(26), function(l) {
  p <- as.numeric(rdirichlet(1, rep(1, 8)))
  stats::setNames(p, paste0("L", l, "_", seq_len(8)))
})
names(freqs) <- paste0("L", seq_len(26))
kind <- Sys.getenv("KIN", "cross")
if (kind == "cross") {
  sim <- simulate_meiotic_data(
    num_samples = num_samples, allele_freqs = freqs, coi_rate = 1.5,
    num_crosses = 1, offspring_per_cross = offspring, unrelated_clones = 0,
    clone_carriers = c(2, 2), epsilon_pos = 0.005, epsilon_neg = 0.1
  )
  # The cross's carriers: every sample carrying one of its clones.
  kin <- which(!is.na(sim$sample_clone))
} else {
  # A small population: KIN_SIZE (default 22) samples whose strains are
  # drawn from a table at drift KIN_DRIFT (default 0.25) about the main
  # population's, after the main population's samples, which share clones
  # (fraction 0.3, concentration 10); with KIN_CLONES its samples share
  # clones too (that fraction, concentration 3).
  kin_size <- as.integer(Sys.getenv("KIN_SIZE", "22"))
  kin_drift <- as.numeric(Sys.getenv("KIN_DRIFT", "0.25"))
  theta <- (1 - kin_drift) / kin_drift
  kin_freqs <- lapply(freqs, function(p) {
    q <- as.numeric(rdirichlet(1, pmax(theta * p, 1e-3)))
    stats::setNames(q, names(p))
  })
  main <- simulate_data(
    coi_rate = 1.5, num_samples = num_samples - kin_size, allele_freqs = freqs,
    epsilon_pos = 0.005, epsilon_neg = 0.1,
    clone_sharing_fraction = 0.3, clone_concentration = 10
  )
  small <- simulate_data(
    coi_rate = 1.5, num_samples = kin_size, allele_freqs = kin_freqs,
    epsilon_pos = 0.005, epsilon_neg = 0.1,
    clone_sharing_fraction = as.numeric(Sys.getenv("KIN_CLONES", "0")),
    clone_concentration = 3
  )
  sim <- main
  sim$data <- Map(function(a, b) c(a, b), main$data, small$data)
  sim$sample_ids <- paste0("S", seq_len(num_samples))
  sim$is_missing <- cbind(main$is_missing, small$is_missing)
  kin <- (num_samples - kin_size + 1):num_samples
  offspring <- kin_size
}

tempering <- if (mode == "targeted") {
  list(pt_chains = exp(seq(0, log(min_temp), length.out = rungs)),
       targeted_tempering = TRUE)
} else {
  list()
}
start <- Sys.time()
fit <- do.call(run_mcmc, c(list(
  sim, num_populations = 8, clone_sharing = TRUE, clone_families = TRUE,
  family_founder_law = "urn",
  num_chains = num_chains, num_cores = cores,
  burnin = burnin, samples_per_chain = samples, thin = 5,
  seed = seed, verbose = TRUE
), tempering))
minutes <- as.numeric(Sys.time() - start, units = "mins")

# The kin group's state at one recorded step: "group" when one family holds
# clones carried by at least half the carriers and they are in the main
# population (the one with most samples); "group in a population" when
# such a family is in another; "population" when at least half the
# carriers share another population and no family holds half of them;
# else "other".
kin_group_state <- function(chain, t) {
  z <- vapply(chain$population_labels, function(v) v[t], 1L)
  main <- as.integer(names(which.max(table(z))))
  family <- chain$clone_family[[t]]
  held <- lapply(kin, function(i) {
    f <- family[chain$carried_clones[[i]][[t]] + 1]
    unique(f[!is.na(f) & f >= 0])
  })
  counts <- table(unlist(held))
  top_family <- if (length(counts)) max(counts) else 0
  k <- as.integer(names(which.max(table(z[kin]))))
  if (top_family >= length(kin) / 2) {
    if (k == main) "group" else "group in a population"
  } else if (k != main && sum(z[kin] == k) >= length(kin) / 2) {
    "population"
  } else {
    "other"
  }
}
states <- c("group", "group in a population", "population", "other")
by_chain <- t(vapply(fit$chains, function(chain) {
  steps <- length(chain$population_labels[[1]])
  s <- vapply(seq_len(steps), function(t) kin_group_state(chain, t), "")
  table(factor(s, states)) / steps
}, numeric(length(states))))
colnames(by_chain) <- states
# Switches between the three named states over the recorded steps, "other"
# steps dropped.
switches <- vapply(fit$chains, function(chain) {
  steps <- length(chain$population_labels[[1]])
  s <- vapply(seq_len(steps), function(t) kin_group_state(chain, t), "")
  s <- s[s != "other"]
  sum(s[-1] != s[-length(s)])
}, numeric(1))

cat(sprintf("\nKin group (%s of %d): %d samples of %d; %s, %d chains, %d + %d sweeps, %.1f minutes\n",
            kind, offspring, length(kin), num_samples, mode, num_chains, burnin, samples, minutes))
print(round(by_chain, 2))
cat("Switches between states per chain:", switches, "\n")
swaps <- NULL
if (mode == "targeted") {
  swaps <- t(vapply(fit$chains, function(chain) {
    chain$swap_acceptances / samples
  }, numeric(rungs - 1)))
  cat("Final ladders:\n")
  print(round(t(vapply(fit$chains, function(chain) chain$temp_gradient, numeric(rungs))), 3))
  cat("Swap acceptance per rung pair (sampling):\n")
  print(round(swaps, 3))
  cat("Tempered samples per chain, of them carriers of the cross:\n")
  print(vapply(fit$chains, function(chain) {
    s <- match(chain$tempered_samples, sim$sample_ids)
    sprintf("%d (%d)", length(s), sum(s %in% kin))
  }, ""))
}
saveRDS(list(fit = fit, kin = kin, by_chain = by_chain, switches = switches, swaps = swaps,
             minutes = minutes), out)
