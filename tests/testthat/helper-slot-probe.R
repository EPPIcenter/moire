# Shared by test-clone-slot-conditional.R and its -groups file
# (src/chain_probe.cpp, clone_slot_probe).

slot_probe_data <- function() {
  set.seed(1)
  sim <- moire::simulate_data(
    coi_rate = 1, num_samples = 3,
    locus_freq_alphas = list(rep(1, 2), rep(1, 3)),
    epsilon_pos = 0.01, epsilon_neg = 0.1
  )
  # A missing locus tells the founders nothing.
  sim$is_missing[2, 3] <- TRUE
  sim
}

# Pearson's statistic against the enumerated probabilities, the states
# expected fewer than 5 times pooled.
slot_probe_p_value <- function(res) {
  expected <- res$prob * sum(res$count)
  big <- expected >= 5
  obs <- c(res$count[big], sum(res$count[!big]))
  ex <- c(expected[big], sum(expected[!big]))
  stat <- sum((obs - ex)^2 / ex)
  stats::pchisq(stat, length(obs) - 1, lower.tail = FALSE)
}
