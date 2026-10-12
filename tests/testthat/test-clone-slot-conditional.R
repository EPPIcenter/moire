# The shared-clone moves against the exact posterior over the clone state
# with observed data (src/chain_probe.cpp, clone_slot_probe). On three
# samples and two loci, with COI, labels, latent genotypes, tables, rho,
# gamma and eta fixed, the probe enumerates every clone state (each slot
# empty or in a block of the Chinese restaurant partition, founders per
# block) with its founder-aware transmission terms, puts exact draws in the
# chain, runs the move once, and counts the states it leaves. A move that
# keeps the posterior leaves exact draws, so the counts are multinomial.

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

slot_scenarios <- list(
  one_population = list(
    num_populations = 1L, coi = c(2L, 2L, 1L), z = c(0L, 0L, 0L),
    latent = list(list(0L, c(0L, 1L)), list(0L, 1L), list(1L, 2L)),
    rho = 0.5, gamma = 1, eta = 0.1
  ),
  # Clones stay within a population, and sample 1's three strains have
  # two slots.
  two_populations = list(
    num_populations = 2L, coi = c(3L, 2L, 2L), z = c(0L, 1L, 1L),
    latent = list(list(c(0L, 1L), c(0L, 1L, 2L)), list(1L, 2L), list(1L, c(0L, 2L))),
    rho = 0.3, gamma = 2, eta = 0.05
  )
)

for (name in names(slot_scenarios)) {
  for (move in c("slots", "founders", "both")) {
    test_that(sprintf("the %s move keeps the clone posterior: %s", move, name), {
      sc <- slot_scenarios[[name]]
      args <- probe_args(slot_probe_data(),
        clone_sharing = TRUE, max_shared_clones = 2L,
        num_populations = sc$num_populations
      )
      res <- moire:::clone_slot_probe(args,
        coi = sc$coi, z = sc$z, latent = sc$latent,
        rho = sc$rho, gamma = sc$gamma, eta = sc$eta,
        draws = 40000L, move = move
      )
      # The sampler's joint is the enumerated posterior up to a constant.
      expect_lt(res$joint_spread, 1e-3)
      expect_lt(res$drift, 1e-3)
      expect_identical(res$outside, 0L)
      expect_gt(slot_probe_p_value(res), 1e-4)
    })
  }
}
