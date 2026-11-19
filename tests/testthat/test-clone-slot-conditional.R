# The shared-clone moves against the exact posterior over the clone state
# with observed data (src/chain_probe.cpp, clone_slot_probe). On three
# samples and two loci, with COI, labels, latent genotypes, tables, rho,
# gamma and eta fixed, the probe enumerates every clone state (each slot
# empty or in a block of the Chinese restaurant partition, founders per
# block) with its founder-aware transmission terms, puts exact draws in the
# chain, runs the move once, and counts the states it leaves. A move that
# keeps the posterior leaves exact draws, so the counts are multinomial.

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

# With clone families the enumeration also runs over every partition of the
# clones into families, each family's founders scored by the
# Dirichlet-multinomial (the group tables summed out), and the family moves
# join the slot and founder moves; the group drift F and the family joining
# rate xi fixed. The family concentration is (n - 1)(1 - xi) / xi at n
# clones, so states with one, two and three clones score the partition at
# different concentrations, and a move that adds or removes a clone must
# carry the whole partition's prior. Four slots keep the
# enumeration to seconds. A high fill rate, clone concentration and joining
# rate put weight on states of three or four clones and on families of
# several clones, without which a family
# move missing its Ewens term, or a predictive 10% off, still passed. The
# probe goes red on each of these, on the slot move offering a new clone a
# new family only, and on the founder move ignoring the family. The clone
# split-merge runs alone, from exact draws, and within "all".
test_that("the clone moves keep the clone posterior with clone families", {
  for (move in c("slots", "founders", "families", "split_merge", "all")) {
    args <- probe_args(slot_probe_data(),
      clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 2L
    )
    res <- moire:::clone_slot_probe(args,
      coi = c(2L, 1L, 1L), z = c(0L, 0L, 0L),
      latent = list(list(0L, c(0L, 1L)), list(0L, 1L), list(1L, 2L)),
      rho = 0.9, gamma = 3, eta = 0.1, draws = 40000L, move = move,
      xi = 0.6
    )
    # Some states differ only in how their clones form families.
    expect_gt(length(res$key), length(unique(sub("\\|.*", "", res$key))))
    expect_lt(res$joint_spread, 1e-3)
    expect_lt(res$drift, 1e-3)
    expect_identical(res$outside, 0L)
    expect_gt(slot_probe_p_value(res), 1e-4)
  }
})

# With two parents (group_parents = 2) each group's parent likeness h
# enters every move that weighs a group's clones (parent law, second
# version, (c)). Here h's prior is two points, 0.15 and 0.8 at 0.3 and 0.7,
# which the probe enumerates for each group of two or more clones (a group
# of one does not read it, so its prior sums out): the moves meet groups
# of either h, the family step, the slot move's new clone and the clone
# split-merge make groups whose h is drawn from that prior, and the
# likeness move draws each group's h from its conditional over the
# points. data-raw/shared_clone_checks/parent_likeness_exact.R records the
# planted errors this catches.
test_that("the clone moves keep the clone posterior with a group's parent likeness", {
  args <- probe_args(slot_probe_data(),
    clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 2L,
    group_parents = 2L, descent_share = FALSE
  )
  moves <- c("slots", "founders", "families", "split_merge", "likeness", "all")
  res <- moire:::clone_slot_probe(args,
    coi = c(2L, 1L, 1L), z = c(0L, 0L, 0L),
    latent = list(list(0L, c(0L, 1L)), list(0L, 1L), list(1L, 2L)),
    rho = 0.9, gamma = 3, eta = 0.1, draws = 40000L, move = moves,
    xi = 0.6, likeness = c(0.15, 0.8), likeness_prior = c(0.3, 0.7)
  )
  # States differing only in a group's h, and weight on both points.
  expect_gt(length(res$key), length(unique(gsub("h[0-9]", "", res$key))))
  at_high <- grepl("h1", res$key)
  expect_gt(sum(res$prob[at_high]), 0.1)
  expect_gt(sum(res$prob[grepl("h0", res$key)]), 0.05)
  expect_lt(res$joint_spread, 1e-3)
  for (move in moves) {
    one <- list(prob = res$prob, count = res$count[[move]])
    expect_lt(res$drift[[move]], 1e-3, label = move)
    expect_identical(res$outside[[move]], 0L, label = move)
    expect_gt(slot_probe_p_value(one), 1e-4, label = move)
    # Pooled by whether a group has h at the high point.
    high <- sum(res$prob[at_high])
    z <- (sum(one$count[at_high]) - high * sum(one$count)) /
      sqrt(high * (1 - high) * sum(one$count))
    expect_lt(abs(z), 4, label = move)
  }
})

# The chain does not keep clone ids exchangeable: a new clone takes the
# lowest free id. So each move must keep the posterior from exact draws
# whose ids follow the state's own order, not only from random ids. The
# founder move scanned clones in id order and failed here (p about 1e-31),
# which biased the family calibration toward more clones; it now visits
# them in random order.
test_that("the clone moves keep the clone posterior whatever the clone ids", {
  for (move in c("slots", "founders", "families", "split_merge", "all")) {
    args <- probe_args(slot_probe_data(),
      clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 2L
    )
    res <- moire:::clone_slot_probe(args,
      coi = c(2L, 1L, 1L), z = c(0L, 0L, 0L),
      latent = list(list(0L, c(0L, 1L)), list(0L, 1L), list(1L, 2L)),
      rho = 0.9, gamma = 3, eta = 0.1, draws = 40000L, move = move,
      xi = 0.6, shuffle_ids = FALSE
    )
    expect_lt(res$joint_spread, 1e-3)
    expect_identical(res$outside, 0L)
    expect_gt(slot_probe_p_value(res), 1e-4)
  }
})

# With two populations a group's clones share one too. Four samples of one
# strain, two in each population (8,281 states): a new clone may not join
# the other population's group, nor may the family step move a clone there.
# Goes red on the slot move offering a group of the other population (p
# 2e-5, and 10,437 draws outside the support; "all" 8e-46) and on the
# family step doing so (p 9e-142). "all" includes the clone split-merge,
# which may merge only clones of one population. With MOIRE_SLOW_TESTS=true
# (data-raw/slow_checks/run.R), the
# first two samples hold two slots each, so that two shared clones there
# can form one group or two (756,028 states, about four minutes to
# enumerate, for the same planted errors red at p 1e-5 and 2e-122).
test_that("the clone moves keep the clone posterior with clone families in two populations", {
  set.seed(1)
  data <- moire::simulate_data(
    coi_rate = 1, num_samples = 4,
    locus_freq_alphas = list(rep(1, 2), rep(1, 3)),
    epsilon_pos = 0.01, epsilon_neg = 0.1
  )
  data$is_missing[2, 4] <- TRUE
  args <- probe_args(data,
    clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 2L,
    num_populations = 2L
  )
  scenarios <- list(list(
    coi = c(1L, 1L, 1L, 1L),
    latent = list(list(0L, 1L), list(0L, 1L), list(1L, 2L), list(1L, 2L))
  ))
  if (identical(Sys.getenv("MOIRE_SLOW_TESTS"), "true")) {
    scenarios <- c(scenarios, list(list(
      coi = c(2L, 2L, 1L, 1L),
      latent = list(
        list(0L, c(0L, 1L)), list(c(0L, 1L), 1L), list(1L, 2L), list(1L, 2L)
      )
    )))
  }
  for (sc in scenarios) for (move in c("slots", "families", "all")) {
    res <- moire:::clone_slot_probe(args,
      coi = sc$coi, z = c(0L, 0L, 1L, 1L), latent = sc$latent,
      rho = 0.9, gamma = 3, eta = 0.1, draws = 40000L, move = move,
      xi = 0.6
    )
    expect_gt(length(res$key), length(unique(sub("\\|.*", "", res$key))))
    expect_lt(res$joint_spread, 1e-3)
    expect_lt(res$drift, 1e-3)
    expect_identical(res$outside, 0L)
    expect_gt(slot_probe_p_value(res), 1e-4)
  }
})
