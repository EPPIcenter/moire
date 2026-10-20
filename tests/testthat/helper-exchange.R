# Scenarios for the population-group exchange's exact probe
# (src/chain_probe.cpp, exchange_probe), shared by test-group-exchange.R and
# data-raw/exchange_move/planted.R. Anchors (the samples not in `movable`,
# 0-based) stay in population `home` carrying no clone; movables move
# between `home`, where each carries at most one clone, and the other
# populations. Movables share alleles that `home_table` makes rare, so that
# both homes hold mass: a population of their own, or a group of `home`.
# A scenario with some fields replaced whole (modifyList would merge the
# unnamed latent genotypes element by element).
replace_fields <- function(x, fields) {
  x[names(fields)] <- fields
  x
}

exchange_scenarios <- function() {
  two <- list(
    num_populations = 2L, home = 1L, movable = c(4L, 5L, 6L),
    coi = rep(1L, 7), z = rep(1L, 7),
    latent = list(list(0L, 0L), list(0L, 0L), list(0L, 1L), list(0L, 0L),
                  list(1L, 1L), list(1L, 1L), list(1L, 0L)),
    home_table = list(c(0.85, 0.15), c(0.85, 0.15)),
    rho = 0.5, gamma = 2, eta = 0.1, group_drift = 0.5, xi = 0.5,
    options = list()
  )
  list(
    # Absorbs of up to three samples, which may share clones or each take
    # one carried once.
    two_populations = two,
    # Two populations besides `home`: absorbs choose among pairs and
    # releases among empty populations.
    three_populations = replace_fields(two, list(
      num_populations = 3L, movable = c(3L, 4L), coi = rep(1L, 5),
      z = rep(1L, 5),
      latent = list(list(0L, 0L), list(0L, 0L), list(0L, 1L),
                    list(1L, 1L), list(1L, 1L))
    )),
    # The drift prior truncated: a released population's drift is drawn
    # under it.
    drift_cap = replace_fields(two, list(options = list(max_population_drift = 0.05))),
    # Two strains and one slot each, so that the slot cap binds.
    slot_cap = replace_fields(two, list(
      coi = c(1L, 1L, 1L, 1L, 2L, 2L, 2L),
      latent = list(list(0L, 0L), list(0L, 0L), list(0L, 1L), list(0L, 0L),
                    list(1L, c(0L, 1L)), list(1L, 1L), list(c(0L, 1L), 1L)),
      options = list(allow_relatedness = FALSE)
    )),
    # Four samples: a release of both movables would leave `home` no
    # larger than the released population, so it is no absorb's reverse.
    boundary = replace_fields(two, list(
      movable = c(2L, 3L), coi = rep(1L, 4), z = rep(1L, 4),
      latent = list(list(0L, 0L), list(0L, 1L), list(1L, 1L), list(1L, 1L))
    ))
  )
}

exchange_probe_data <- function(num_samples) {
  set.seed(1)
  moire::simulate_data(
    coi_rate = 1, num_samples = num_samples,
    locus_freq_alphas = list(rep(1, 2), rep(1, 2)),
    epsilon_pos = 0.01, epsilon_neg = 0.1
  )
}

# `args_fun` builds the sampler arguments (probe_args in the tests).
run_exchange_scenario <- function(sc, draws, args_fun, repeats = 3L) {
  args <- do.call(args_fun, c(
    list(exchange_probe_data(length(sc$coi)),
      clone_sharing = TRUE, clone_families = TRUE, group_exchange = TRUE,
      num_populations = sc$num_populations, hierarchical_drift = FALSE,
      max_shared_clones = 1L, population_concentration = 1
    ),
    sc$options
  ))
  moire:::exchange_probe(args,
    coi = sc$coi, z = sc$z, latent = sc$latent, movable = sc$movable,
    home = sc$home, rho = sc$rho, gamma = sc$gamma, eta = sc$eta,
    group_drift = sc$group_drift, xi = sc$xi, draws = draws,
    repeats = repeats, home_table = sc$home_table
  )
}

# Pearson's statistic against the enumerated probabilities, the states
# expected fewer than 5 times pooled.
exchange_probe_p_value <- function(res) {
  expected <- res$prob * sum(res$count)
  big <- expected >= 5
  obs <- c(res$count[big], sum(res$count[!big]))
  ex <- c(expected[big], sum(expected[!big]))
  stats::pchisq(sum((obs - ex)^2 / ex), length(obs) - 1, lower.tail = FALSE)
}

# The round-trip probe's data and arguments: three populations, polyclonal
# samples carrying several clones, groups with clones carried once.
exchange_round_trip <- function(seed, args_fun, ...) {
  set.seed(seed)
  data <- moire::simulate_data(
    coi_rate = 1.5, num_samples = 16,
    locus_freq_alphas = replicate(4, rep(1, 4), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.05, clone_sharing_fraction = 0.8,
    clone_concentration = 2, clone_families = TRUE, group_drift = 0.7,
    family_clones_carried_once = TRUE
  )
  args <- args_fun(data,
    clone_sharing = TRUE, clone_families = TRUE, group_exchange = TRUE,
    num_populations = 3, population_concentration = 1, max_coi = 8,
    burnin = 40, seed = seed, ...
  )
  moire:::exchange_round_trip_probe(args, sweeps = 40, trials = 400, between = 1)
}
