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

# With clone families the enumeration also runs over every partition of the
# clones into families, the family founders summed out by enumerating them,
# and the family moves join the slot and founder moves; phi and the family
# joining rate xi fixed. The family concentration is (n - 1)(1 - xi) / xi at
# n shared clones, so states with one, two and three shared clones score the
# partition at different concentrations, and a move that adds or removes a
# shared clone must carry the whole partition's prior. Four slots keep the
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
      phi = 0.7, xi = 0.6
    )
    # Some states differ only in how their clones form families.
    expect_gt(length(res$key), length(unique(sub("\\|.*", "", res$key))))
    expect_lt(res$joint_spread, 1e-3)
    expect_lt(res$drift, 1e-3)
    expect_identical(res$outside, 0L)
    expect_gt(slot_probe_p_value(res), 1e-4)
  }
})

# The family concentration grows with the shared clones, (n - 1)(1 - xi) /
# xi, so the partition's prior is not the Chinese restaurant process's
# sequential one: a clone entering the family process changes the weight of
# the partition already there. One and two shared clones cannot tell the
# two apart (with one clone in the process, a fixed delta(n + 1) gives the
# same entry weights), so here three samples of two strains each share a
# different clone pairwise, putting about 8% of the posterior on three
# shared clones. Goes red (p about 1e-22) on the slot move weighting a
# clone's entry by the predictive at a fixed delta(n + 1), and on the family
# step using delta(n + 1) for delta(n).
test_that("the clone moves keep the clone posterior as shared clones enter the family process", {
  set.seed(1)
  data <- moire::simulate_data(
    coi_rate = 1, num_samples = 3, locus_freq_alphas = list(rep(1, 3)),
    epsilon_pos = 0.01, epsilon_neg = 0.1
  )
  args <- probe_args(data,
    clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 2L
  )
  # The slot move's error is in the few transitions into three shared
  # clones, so it takes more draws to see.
  draws <- c(slots = 120000L, families = 40000L, split_merge = 40000L, all = 40000L)
  for (move in names(draws)) {
    res <- moire:::clone_slot_probe(args,
      coi = c(2L, 2L, 2L), z = c(0L, 0L, 0L),
      latent = list(list(c(0L, 1L)), list(c(0L, 2L)), list(c(1L, 2L))),
      rho = 0.95, gamma = 2, eta = 0.05, draws = draws[[move]], move = move,
      phi = 0.7, xi = 0.6
    )
    families <- sub(".*\\|", "", res$key)
    shared <- lengths(regmatches(families, gregexpr("\\+", families)))
    expect_gt(sum(res$prob[shared == 3L]), 0.05)
    expect_lt(res$joint_spread, 1e-3)
    expect_identical(res$outside, 0L)
    expect_gt(slot_probe_p_value(res), 1e-4)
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
      phi = 0.7, xi = 0.6, shuffle_ids = FALSE
    )
    expect_lt(res$joint_spread, 1e-3)
    expect_identical(res$outside, 0L)
    expect_gt(slot_probe_p_value(res), 1e-4)
  }
})

# With two populations a family's clones share one too. Four samples: the
# first two in one population with two slots each, so that two shared
# clones there can form one family or two, and the last two in the other,
# whose shared clone forms a family there. A clone entering the family
# process may not join the other population's family. Goes red on the slot
# or family move offering a family of the other population. "all" includes
# the clone split-merge, which may merge only clones of one population.
test_that("the clone moves keep the clone posterior with clone families in two populations", {
  set.seed(1)
  data <- moire::simulate_data(
    coi_rate = 1, num_samples = 4,
    locus_freq_alphas = list(rep(1, 2), rep(1, 3)),
    epsilon_pos = 0.01, epsilon_neg = 0.1
  )
  data$is_missing[2, 4] <- TRUE
  for (move in c("slots", "families", "all")) {
    args <- probe_args(data,
      clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 2L,
      num_populations = 2L
    )
    res <- moire:::clone_slot_probe(args,
      coi = c(2L, 2L, 1L, 1L), z = c(0L, 0L, 1L, 1L),
      latent = list(
        list(0L, c(0L, 1L)), list(c(0L, 1L), 1L), list(1L, 2L), list(1L, 2L)
      ),
      rho = 0.9, gamma = 3, eta = 0.1, draws = 40000L, move = move,
      phi = 0.7, xi = 0.6
    )
    expect_gt(length(res$key), length(unique(sub("\\|.*", "", res$key))))
    expect_lt(res$joint_spread, 1e-3)
    expect_lt(res$drift, 1e-3)
    expect_identical(res$outside, 0L)
    expect_gt(slot_probe_p_value(res), 1e-4)
  }
})

# The clone split-merge where its proposals matter: samples of one strain
# each, so that clones of three or more carriers, whose splits allocate
# carriers, hold much of the mass (five alike samples, one apart), and two
# alike pairs one locus apart, so that two clones of two carriers in one
# family, whose merge's reverse places one piece given the other, do. The
# probe goes red on the split leaving out its allocation's probability, on
# the merge leaving out the anchors' probability after it, and on the
# merge's reverse placing the second piece without the first in its family.
test_that("the clone split-merge keeps the clone posterior", {
  scenarios <- list(
    alike = list(
      draws = 40000L,
      latent = c(rep(list(list(0L, 1L)), 4), list(list(1L, 1L)))
    ),
    pairs = list(
      draws = 200000L,
      latent = list(list(0L, 1L), list(0L, 1L), list(0L, 2L), list(0L, 2L))
    )
  )
  for (sc in scenarios) {
    n <- length(sc$latent)
    set.seed(1)
    data <- moire::simulate_data(
      coi_rate = 1, num_samples = n,
      locus_freq_alphas = list(rep(1, 2), rep(1, 3)),
      epsilon_pos = 0.01, epsilon_neg = 0.1
    )
    args <- probe_args(data,
      clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 2L
    )
    res <- moire:::clone_slot_probe(args,
      coi = rep(1L, n), z = rep(0L, n), latent = sc$latent,
      rho = 0.9, gamma = 3, eta = 0.1, draws = sc$draws, move = "split_merge",
      phi = 0.7, xi = 0.6
    )
    expect_gt(res$moved, sc$draws / 4)
    expect_lt(res$joint_spread, 1e-3)
    expect_lt(res$drift, 1e-3)
    expect_identical(res$outside, 0L)
    expect_gt(slot_probe_p_value(res), 1e-4)
  }
})

# Under the urn founder law (ADR-0016) a family's founders are draws from
# its group table, Dirichlet(theta p) with theta = (1 - F) / F. The clone
# moves sum the group tables out, so the enumeration scores each family's
# founders by the Dirichlet-multinomial and a family of one's by the table.
# F = 0.6 puts theta near 0.7, far from both the star's posterior and
# independent founders. The split-merge's pairs, two alike pairs one locus
# apart, put 15% of the posterior on families of two clones, where the
# group table matters; the moves go red there (p below 1e-12) on the
# predictive leaving out the family's founders. Then two populations.
#
# Under the urn every clone is in the family process, so a group can hold
# clones carried once, relatives that share no clone: here 64% of the
# posterior, and 32% on groups of clones carried once only. The slot move's
# new clone then draws its family; the slot move goes red (p about 0) on
# its join weight leaving out the Ewens ratio, on its predictive leaving
# out the family's founders, and on drawing its founders from the table,
# and the split-merge (34% of draws outside the support) on placing a piece
# carried once in no family.
test_that("the clone moves keep the clone posterior under the urn founder law", {
  set.seed(1)
  data <- moire::simulate_data(
    coi_rate = 1, num_samples = 4,
    locus_freq_alphas = list(rep(1, 2), rep(1, 3)),
    epsilon_pos = 0.01, epsilon_neg = 0.1
  )
  args <- probe_args(data,
    clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 2L,
    family_founder_law = "urn"
  )
  draws <- c(
    slots = 40000L, founders = 40000L, families = 40000L,
    split_merge = 200000L, all = 40000L
  )
  for (move in names(draws)) {
    res <- moire:::clone_slot_probe(args,
      coi = rep(1L, 4), z = rep(0L, 4),
      latent = list(list(0L, 1L), list(0L, 1L), list(0L, 2L), list(0L, 2L)),
      rho = 0.9, gamma = 3, eta = 0.1, draws = draws[[move]], move = move,
      xi = 0.6, family_drift = 0.6, shuffle_ids = move != "founders"
    )
    families <- sub(".*\\|", "", res$key)
    expect_gt(sum(res$prob[grepl("\\+[^)]*\\+", families)]), 0.1)
    # A family of two or more holding a clone of one carrier, "{i}:".
    once <- grepl("\\([^)]*\\{[0-9]+\\}:[^)]*\\+[^)]*\\+", families) |
      grepl("\\([^)]*\\+[^)]*\\{[0-9]+\\}:[^)]*\\+", families)
    expect_gt(sum(res$prob[once]), 0.3)
    expect_gt(res$moved, draws[[move]] / 10)
    expect_lt(res$joint_spread, 1e-3)
    expect_lt(res$drift, 1e-3)
    expect_identical(res$outside, 0L)
    expect_gt(slot_probe_p_value(res), 1e-4)
  }

  set.seed(1)
  data <- moire::simulate_data(
    coi_rate = 1, num_samples = 4,
    locus_freq_alphas = list(rep(1, 2), rep(1, 3)),
    epsilon_pos = 0.01, epsilon_neg = 0.1
  )
  data$is_missing[2, 4] <- TRUE
  args <- probe_args(data,
    clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 2L,
    num_populations = 2L, family_founder_law = "urn"
  )
  res <- moire:::clone_slot_probe(args,
    coi = c(2L, 2L, 1L, 1L), z = c(0L, 0L, 1L, 1L),
    latent = list(
      list(0L, c(0L, 1L)), list(c(0L, 1L), 1L), list(1L, 2L), list(1L, 2L)
    ),
    rho = 0.9, gamma = 3, eta = 0.1, draws = 40000L, move = "all",
    xi = 0.6, family_drift = 0.6
  )
  expect_lt(res$joint_spread, 1e-3)
  expect_identical(res$outside, 0L)
  expect_gt(slot_probe_p_value(res), 1e-4)
})

# Through clone formation families are held: every clone is in no family,
# so the clone moves must keep clone sharing alone's posterior, which the
# enumeration then scores (no family partitions, founders from the table).
# The slot move must not seat a clone that a second sample takes in a
# family, and the clone split-merge, which runs during formation with one
# population, must place the clones it makes in none.
test_that("with families held, the clone moves keep clone sharing alone's posterior", {
  for (move in c("slots", "founders", "families", "split_merge", "all")) {
    args <- probe_args(slot_probe_data(),
      clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 2L
    )
    res <- moire:::clone_slot_probe(args,
      coi = c(2L, 1L, 1L), z = c(0L, 0L, 0L),
      latent = list(list(0L, c(0L, 1L)), list(0L, 1L), list(1L, 2L)),
      rho = 0.9, gamma = 3, eta = 0.1, draws = 40000L, move = move,
      phi = 0.7, xi = 0.6, hold_families = TRUE
    )
    expect_false(any(grepl("|", res$key, fixed = TRUE)))
    expect_lt(res$joint_spread, 1e-3)
    expect_lt(res$drift, 1e-3)
    expect_identical(res$outside, 0L)
    expect_gt(slot_probe_p_value(res), 1e-4)
  }
  # Where the split-merge's proposals matter: clones of several carriers.
  set.seed(1)
  data <- moire::simulate_data(
    coi_rate = 1, num_samples = 5,
    locus_freq_alphas = list(rep(1, 2), rep(1, 3)),
    epsilon_pos = 0.01, epsilon_neg = 0.1
  )
  args <- probe_args(data,
    clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 2L
  )
  res <- moire:::clone_slot_probe(args,
    coi = rep(1L, 5), z = rep(0L, 5),
    latent = c(rep(list(list(0L, 1L)), 4), list(list(1L, 1L))),
    rho = 0.9, gamma = 3, eta = 0.1, draws = 40000L, move = "split_merge",
    phi = 0.7, xi = 0.6, hold_families = TRUE
  )
  expect_gt(res$moved, 10000L)
  expect_lt(res$joint_spread, 1e-3)
  expect_identical(res$outside, 0L)
  expect_gt(slot_probe_p_value(res), 1e-4)
})

# With COI and latent genotypes free (coi_slot_probe): COI from 1 to 3 and
# every latent genotype it admits are enumerated with the clone state, so
# the joint carries the COI prior, the slots COI makes (one at COI 1, two
# above), the founder-aware transmission terms and the observation terms.
# The COI move and the latent-genotype move run alone, and with the clone
# moves under make test-slow. Goes red (p below 1e-16 on the COI move alone,
# 1e-10 with all moves) on the COI move leaving the slot term at the old
# COI, and (p below 1e-250) on the latent move dropping its proposal ratio.
test_that("the COI and latent-genotype moves keep the joint with the clone state", {
  set.seed(1)
  data <- moire::simulate_data(
    coi_rate = 1.5, num_samples = 2, locus_freq_alphas = list(rep(1, 2)),
    epsilon_pos = 0.05, epsilon_neg = 0.1
  )
  all_moves <- c("latent", "m", "slots", "families", "split_merge", "founders")
  for (law in c("none", "star", "urn")) {
    families <- law != "none"
    args <- probe_args(data,
      clone_sharing = TRUE, clone_families = families,
      family_founder_law = if (families) law else "star",
      max_shared_clones = 2L, max_coi = 3L
    )
    move_sets <- list("m", "latent")
    if (identical(Sys.getenv("MOIRE_SLOW_TESTS"), "true")) {
      move_sets <- c(move_sets,
                     list(if (families) all_moves else all_moves[c(1:3, 6)]))
    }
    for (moves in move_sets) {
      res <- moire:::coi_slot_probe(args,
        z = c(0L, 0L), rho = 0.6, gamma = 1.5, eta = 0.1,
        draws = if (length(moves) > 1) 200000L else 100000L, moves = moves,
        xi = 0.6, family_drift = 0.4, coi_rate = 2
      )
      coi <- vapply(strsplit(res$key, " "), function(k) {
        sum(as.integer(sub("^m(\\d).*", "\\1", k[1:2])))
      }, numeric(1))
      # Every pair of COIs is reachable, and most of the mass has one above 1.
      expect_true(all(2:6 %in% coi))
      expect_gt(sum(res$prob[coi > 2]), 0.4)
      expect_lt(res$joint_spread, 1e-3)
      expect_lt(res$drift, 1e-3)
      expect_identical(res$outside, 0L)
      expect_gt(res$moved, 5000L)
      expect_gt(slot_probe_p_value(res), 1e-4)
    }
  }
})
