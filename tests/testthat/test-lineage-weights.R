test_that("the lineage-count law is a shifted binomial", {
  # d = base + Binom(n, q), the shape both within-host models take: COI and
  # relatedness give (1, m - 1, 1 - r), co-transmission gives (J, B, psi).
  grid <- expand.grid(
    base = c(1L, 2L, 5L),
    n = c(0L, 1L, 4L, 11L, 24L),
    q = c(0.01, 0.1, 1 / 3, 0.5, 0.75, 0.999)
  )
  for (i in seq_len(nrow(grid))) {
    g <- grid[i, ]
    got <- moire:::lineage_weights(g$base, g$n, g$q)
    expect_length(got, g$base + g$n)
    d <- seq.int(1, g$base + g$n)
    want <- ifelse(d < g$base, 0, dbinom(d - g$base, g$n, g$q))
    expect_equal(got, want, tolerance = 1e-12,
                 info = sprintf("base=%d n=%d q=%g", g$base, g$n, g$q))
    expect_equal(sum(got), 1, tolerance = 1e-12)
  }
})

test_that("a degenerate rate gives exact point masses, not NaN", {
  # The reason the law is evaluated in linear space: a log form would take
  # log(0) here and the sum over states would carry NaN into the ratio.
  expect_equal(moire:::lineage_weights(1, 7, 0), c(1, rep(0, 7)))
  expect_equal(moire:::lineage_weights(1, 7, 1), c(rep(0, 7), 1))
  expect_equal(moire:::lineage_weights(3, 4, 0), c(0, 0, 1, 0, 0, 0, 0))
  expect_equal(moire:::lineage_weights(3, 0, 0.4), c(0, 0, 1))
  expect_false(any(is.na(unlist(
    lapply(c(0, 1), function(q) moire:::lineage_weights(2, 20, q))))))
})

test_that("relatedness enters the law as the duplication rate", {
  # A sample with COI m and relatedness r sees 1 + Binom(m - 1, 1 - r)
  # lineages at a locus, so r = 0 pins d at m and r near 1 pins it at 1.
  m <- 6L
  expect_equal(which.max(moire:::lineage_weights(1, m - 1, 1)), m)
  expect_equal(which.max(moire:::lineage_weights(1, m - 1, 0)), 1)
  # Effective COI is the law's mean.
  for (r in c(0.1, 0.4, 0.9)) {
    w <- moire:::lineage_weights(1, m - 1, 1 - r)
    expect_equal(sum(seq_along(w) * w), 1 + (m - 1) * (1 - r),
                 tolerance = 1e-10)
  }
})
