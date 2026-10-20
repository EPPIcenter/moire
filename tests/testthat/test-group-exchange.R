# The population-group exchange (src/population_family_exchange.cpp)
# against the exact target over the discrete state it moves
# (exchange_probe; scenarios in helper-exchange.R). Each draw puts an exact
# draw of the state in the chain, with the weights and the other
# populations' drifts and tables from their conditional given it, runs the
# move, and counts the discrete state it leaves: a move that keeps the
# target leaves exact draws, so the counts are multinomial. Planted errors
# (data-raw/exchange_move/planted.R) turn these red: a proposal term left
# out of one direction, a clone carried once whose founders go unscored,
# the larger population's table redrawn without its density, and a
# released population's drift drawn past the cap.

scenarios <- exchange_scenarios()
for (name in names(scenarios)) {
  test_that(sprintf("the group exchange keeps the exact target: %s", name), {
    res <- run_exchange_scenario(scenarios[[name]], draws = 40000L,
                                 args_fun = probe_args)
    expect_identical(res$outside, 0L)
    expect_lt(res$drift, 1e-3)
    # The larger population keeps its table.
    expect_identical(res$table_change, 0)
    expect_identical(res$bound_misses, 0L)
    # Both directions accepted, so that the check is not vacuous.
    expect_gt(res$absorb_accept, 100L)
    expect_gt(res$release_accept, 100L)
    expect_gt(exchange_probe_p_value(res), 1e-4)
  })
}

test_that("the group exchange is its own reverse", {
  # Each round trip forces an absorb or a release to be accepted, then the
  # move that undoes it with the first state's tables, drift, weights and
  # population parameters. The two log ratios sum to zero and the first
  # state comes back when both directions score every proposal density
  # alike; the states hold samples carrying several clones, which the
  # exact probe's do not, and population_coi's mean COI.
  for (population_coi in c(FALSE, TRUE)) {
    absorbs <- 0
    releases <- 0
    for (seed in 1:2) {
      res <- exchange_round_trip(seed, probe_args, population_coi = population_coi)
      expect_lt(res$ratio_sum, 1e-3)
      expect_lt(res$state, 1e-3)
      expect_lt(res$fresh, 1e-3)
      absorbs <- absorbs + res$absorb_first
      releases <- releases + res$release_first
    }
    expect_gt(absorbs, 50)
    expect_gt(releases, 50)
  }
})

test_that("group_exchange is off without populations or groups", {
  data <- exchange_probe_data(7)
  args <- probe_args(data, clone_sharing = TRUE, clone_families = TRUE,
                     group_exchange = TRUE)
  expect_false(args$group_exchange)
  expect_warning(
    probe_args(data, clone_sharing = TRUE, group_exchange = TRUE,
               num_populations = 2),
    "group_exchange"
  )
})
