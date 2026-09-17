# A within-host model reaches the likelihood only as the law of the per-locus
# lineage count d, and every model MOIRE has or plans is a shifted binomial
# d = base + Binom(trials, rate). These check the family, and that each named
# model really is the instance it claims to be.

law <- function(model, ...) moire:::lineage_law(model, c(...))

test_that("each instance's weights are the shifted binomial it claims", {
  cases <- list(
    list(model = "independent_strains", par = list(4),
         base = 4, trials = 0, rate = 0),
    list(model = "related_strains", par = list(6, 0.4),
         base = 1, trials = 5, rate = 0.6),
    list(model = "related_strains", par = list(1, 0.9),
         base = 1, trials = 0, rate = 0.1),
    list(model = "co_transmission", par = list(3, 2, 0.5),
         base = 3, trials = 2, rate = 0.5),
    list(model = "co_transmission", par = list(1, 1, 1 / 3),
         base = 1, trials = 1, rate = 1 / 3)
  )
  for (case in cases) {
    got <- do.call(law, c(case$model, case$par))
    expect_equal(got$base, case$base)
    expect_equal(got$trials, case$trials)
    expect_equal(got$rate, case$rate, tolerance = 1e-12)
    d <- seq.int(1, case$base + case$trials)
    want <- ifelse(d < case$base, 0,
                   dbinom(d - case$base, case$trials, case$rate))
    expect_equal(got$weights, want, tolerance = 1e-12, info = case$model)
    expect_equal(sum(got$weights), 1, tolerance = 1e-12)
    expect_length(got$weights, got$max_lineages)
  }
})

test_that("the family is the shifted binomial across its coordinates", {
  # co_transmission exposes all three coordinates, so it sweeps the family.
  grid <- expand.grid(
    base = c(1L, 2L, 5L),
    trials = c(0L, 1L, 4L, 11L, 20L),
    rate = c(0.01, 0.1, 1 / 3, 0.5, 0.75, 0.999)
  )
  grid <- grid[grid$base + grid$trials <= 25L, ]
  for (i in seq_len(nrow(grid))) {
    g <- grid[i, ]
    got <- law("co_transmission", g$base, g$trials, g$rate)
    expect_length(got$weights, g$base + g$trials)
    d <- seq.int(1, g$base + g$trials)
    want <- ifelse(d < g$base, 0, dbinom(d - g$base, g$trials, g$rate))
    expect_equal(got$weights, want, tolerance = 1e-12,
                 info = sprintf("base=%d trials=%d rate=%g",
                                g$base, g$trials, g$rate))
    expect_equal(sum(got$weights), 1, tolerance = 1e-12)
  }
})

test_that("MOIRE without relatedness is the degenerate instance", {
  # Every locus sees exactly m lineages: a point mass at m, which is what
  # the no-relatedness branch of the transmission process evaluates.
  for (m in c(1L, 2L, 7L, 25L)) {
    got <- law("independent_strains", m)
    expect_equal(got$weights, c(rep(0, m - 1), 1))
    expect_equal(got$effective_coi, m)
    expect_equal(got$dispersion, 0)
    expect_equal(got$max_lineages, m)
  }
})

test_that("the instances nest where they should", {
  # Relatedness at r = 0 is the no-relatedness model...
  for (m in c(2L, 9L)) {
    expect_equal(law("related_strains", m, 0)$weights,
                 law("independent_strains", m)$weights)
  }
  # Fully related strains contribute one lineage however many there are,
  # which is why that regime is indistinguishable from a low COI.
  expect_equal(law("related_strains", 8, 1)$weights, c(1, rep(0, 7)))
})

test_that("effective COI is the law's mean under every instance", {
  expect_equal(law("independent_strains", 5)$effective_coi, 5)
  for (m in c(2L, 6L, 11L)) {
    for (r in c(0, 0.1, 1 / 3, 0.75, 1)) {
      expect_equal(law("related_strains", m, r)$effective_coi,
                   1 + (m - 1) * (1 - r), tolerance = 1e-10)
    }
  }
  for (psi in c(0.25, 0.5, 1)) {
    expect_equal(law("co_transmission", 3, 2, psi)$effective_coi,
                 3 + 2 * psi, tolerance = 1e-10)
  }
  # And it really is the mean of the weights.
  got <- law("co_transmission", 2, 3, 0.4)
  expect_equal(sum(seq_along(got$weights) * got$weights), got$effective_coi,
               tolerance = 1e-10)
})

test_that("effective COI does not determine the law", {
  # What separates instances at equal mean is the variance of the lineage
  # count, which is the only thing the data have to go on when telling
  # co-transmission from superinfection (design doc slice 9).
  a <- law("related_strains", 5, 0.5)   # e = 3, spread over d
  b <- law("independent_strains", 3)    # e = 3, no spread
  c_ <- law("co_transmission", 2, 2, 0.5)
  expect_equal(a$effective_coi, 3)
  expect_equal(b$effective_coi, 3)
  expect_equal(c_$effective_coi, 3)
  expect_gt(a$dispersion, 0.9)
  expect_equal(b$dispersion, 0)
  expect_false(isTRUE(all.equal(a$weights[1:3], b$weights[1:3])))
  # The three differ in how much the lineage count varies, and a
  # co-transmission instance at the same mean differs again: its support
  # starts at J, so it cannot produce a monoclonal-looking locus at all.
  expect_equal(c_$dispersion, 0.5, tolerance = 1e-10)
  expect_equal(c_$weights[1], 0)
  expect_gt(a$weights[1], 0)
})

test_that("the co-transmission model contains both older models", {
  # It is a generalisation rather than an alternative: one inoculation
  # carrying B co-transmitting sub-events is exactly the relatedness model
  # with m = B + 1 and r = 1 - psi...
  for (m in c(2L, 5L, 12L)) {
    for (r in c(0, 0.2, 2 / 3, 1)) {
      expect_equal(law("co_transmission", 1, m - 1, 1 - r)$weights,
                   law("related_strains", m, r)$weights,
                   tolerance = 1e-12)
    }
  }
  # ...and no co-transmitting inoculation at all is the model without
  # relatedness, with the inoculation count as the COI.
  for (j in c(1L, 4L, 9L)) {
    expect_equal(law("co_transmission", j, 0, 0.5)$weights,
                 law("independent_strains", j)$weights)
  }
})

test_that("a degenerate rate gives exact point masses, not NaN", {
  # The reason the law is evaluated in linear space: a log form would take
  # log(0) here and carry NaN into the acceptance ratio.
  expect_equal(law("related_strains", 8, 0)$weights, c(rep(0, 7), 1))
  expect_equal(law("related_strains", 8, 1)$weights, c(1, rep(0, 7)))
  expect_equal(law("co_transmission", 3, 4, 0)$weights, c(0, 0, 1, 0, 0, 0, 0))
  expect_equal(law("co_transmission", 3, 4, 1)$weights, c(0, 0, 0, 0, 0, 0, 1))
  for (rate in c(0, 1)) {
    expect_false(any(is.na(law("co_transmission", 2, 20, rate)$weights)))
  }
})

test_that("the family covers the COI bound without overflow", {
  # 25 strains is max_coi; C(24, 12) must still be exact.
  got <- law("related_strains", 25L, 0.5)
  expect_length(got$weights, 25)
  expect_equal(sum(got$weights), 1, tolerance = 1e-12)
  expect_equal(got$weights,
               dbinom(seq.int(0, 24), 24, 0.5), tolerance = 1e-12)
})

test_that("an unknown model or an empty support is rejected", {
  expect_error(law("hierarchical_widgets", 1), "unknown within-host model")
  expect_error(law("independent_strains", 0), "at least one lineage")
  expect_error(law("related_strains", 0, 0.5), "at least one lineage")
})
