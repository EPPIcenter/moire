# The sums over a clone's origin (src/origin_tables.h): each site's
# sum over loci of log sum_a p_a exp(row_a), against the sum taken directly.

# The tables are held in single precision.
as_single <- function(x) {
  readBin(writeBin(x, raw(), size = 4), "numeric", n = length(x), size = 4)
}

direct_origin_mass <- function(tables, rows) {
  vapply(tables, function(site) {
    sum(vapply(seq_along(rows), function(l) {
      p <- as_single(site[[l]])
      peak <- max(rows[[l]])
      if (peak == -Inf) -Inf else peak + log(sum(p * exp(rows[[l]] - peak)))
    }, 0))
  }, 0)
}

origin_setting <- function(sites, loci, alleles, seed = 1) {
  set.seed(seed)
  tables <- replicate(sites, lapply(alleles, function(k) {
    f <- stats::rgamma(k, 0.3)
    f / sum(f)
  }), simplify = FALSE)
  # A carrier's row: most alleles share the weight of a founder outside
  # its latent genotype, a few are above it.
  rows <- lapply(alleles, function(k) {
    row <- rep(stats::runif(1, -40, -5), k)
    held <- sample.int(k, sample.int(min(3, k), 1))
    row[held] <- row[held] + stats::runif(length(held), 0, 15)
    row
  })
  list(tables = tables, rows = rows)
}

test_that("a sum over origins is each site's mass against the rows", {
  s <- origin_setting(7, 12, rep(c(2, 5, 9, 14), 3))
  expect_equal(moire:::origin_log_mass_probe(s$tables, s$rows),
               direct_origin_mass(s$tables, s$rows), tolerance = 1e-13)
})

test_that("a sum over origins holds for rows of any shape", {
  s <- origin_setting(4, 6, rep(6, 6), seed = 2)
  # No allele shares a weight; every allele does (a missing locus); an
  # allele below the rest; a weight of zero.
  s$rows[[1]] <- stats::rnorm(6, -10, 4)
  s$rows[[2]] <- rep(0, 6)
  s$rows[[3]] <- c(-3, -3, -60, -3, -3, -3)
  s$rows[[4]] <- c(-2, -Inf, -2, -7, -Inf, -2)
  expect_equal(moire:::origin_log_mass_probe(s$tables, s$rows),
               direct_origin_mass(s$tables, s$rows), tolerance = 1e-13)
  s$rows[[5]] <- rep(-Inf, 6)
  expect_identical(moire:::origin_log_mass_probe(s$tables, s$rows), rep(-Inf, 4))
})

test_that("a sum over origins keeps its precision where the product underflows", {
  # 400 loci whose masses are each about 1e-9, so that their product is
  # far below the smallest double; at every 50th the allele the row
  # favours has frequency zero, and the mass alone is about 1e-304.
  loci <- 400
  set.seed(3)
  tables <- replicate(3, lapply(seq_len(loci), function(l) {
    f <- c(if (l %% 50 == 0) 0 else 1e-9 * stats::runif(1, 0.5, 2), 1)
    f / sum(f)
  }), simplify = FALSE)
  rows <- lapply(seq_len(loci), function(l) c(-1, -700))
  res <- moire:::origin_log_mass_probe(tables, rows)
  expect_true(all(res < -13000))
  expect_equal(res, direct_origin_mass(tables, rows), tolerance = 1e-13)
})

test_that("a refilled site takes its new tables", {
  s <- origin_setting(5, 8, rep(4, 8), seed = 4)
  expect_identical(moire:::origin_log_mass_probe(s$tables, s$rows, refill = 2),
                   moire:::origin_log_mass_probe(s$tables, s$rows))
})

test_that("the log of a product is the sum of the logs at any size", {
  set.seed(5)
  for (factors in list(stats::runif(40), 10^stats::runif(300, -60, 0),
                       10^stats::runif(300, 0, 60), 10^stats::runif(300, -200, 200),
                       c(1e-300, 1e-300, 1e300, 1e300, 3), 1e-320, numeric(0))) {
    expect_equal(moire:::log_product_probe(factors), sum(log(factors)), tolerance = 1e-13)
  }
  expect_identical(moire:::log_product_probe(c(0.5, 0, 2)), -Inf)
})
