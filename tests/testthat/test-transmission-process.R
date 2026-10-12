# The transmission process at one locus (src/transmission_process.h),
# reached through transmission_probe() and checked against the draws it
# describes: d lineages each draw an allele from the frequencies, and the
# latent genotype is the set they drew.

probe <- function(latent, freqs, law, max_coi = 6, shortcut = FALSE) {
  moire:::transmission_probe(latent, freqs, law$base, law$trials, law$rate,
                             max_coi, shortcut)
}

# P(d draws give exactly `latent`), enumerating every sequence of draws.
draws_give <- function(latent, freqs, d) {
  seqs <- as.matrix(expand.grid(rep(list(seq_along(freqs)), d)))
  hits <- apply(seqs, 1, function(s) setequal(unique(s), latent))
  sum(apply(seqs[hits, , drop = FALSE], 1, function(s) prod(freqs[s])))
}

# The law's weight on d: base plus Binom(trials, rate).
law_weight <- function(law, d) {
  dbinom(d - law$base, law$trials, law$rate)
}

freqs <- c(0.4, 0.3, 0.2, 0.1)
laws <- list(
  independent = list(base = 3, trials = 0, rate = 0),
  related = list(base = 1, trials = 4, rate = 0.6),
  co_transmission = list(base = 2, trials = 2, rate = 0.3)
)

test_that("the likelihood is the law's average of what the draws give", {
  for (law in laws) {
    for (latent in list(1L, c(1L, 3L), c(2L, 3L, 4L))) {
      d <- law$base:(law$base + law$trials)
      expected <- sum(law_weight(law, d) *
                        vapply(d, function(x) draws_give(latent, freqs, x), numeric(1)))
      got <- probe(latent, freqs, law)$log_likelihood
      expect_equal(got, log(expected), tolerance = 1e-5)
      if (law$trials == 0) {
        expect_equal(probe(latent, freqs, law, shortcut = TRUE)$log_likelihood,
                     log(expected), tolerance = 1e-5)
      }
    }
  }
})

test_that("the per-lineage-count factors are what d draws give", {
  for (latent in list(2L, c(1L, 4L), c(1L, 2L, 3L))) {
    res <- probe(latent, freqs, laws$related, max_coi = 5)
    f <- exp(res$offset) * res$factors
    expected <- vapply(1:5, function(d) draws_give(latent, freqs, d), numeric(1))
    expect_equal(f, expected, tolerance = 1e-5)
    expect_equal(max(res$factors), 1)
    if (length(latent) == 1) {
      expect_equal(res$log_one_lineage, log(expected[1]), tolerance = 1e-6)
    } else {
      expect_identical(res$log_one_lineage, -Inf)
    }
    # Weighted by a law, the factors give its likelihood.
    for (law in laws) {
      d <- law$base:(law$base + law$trials)
      expect_equal(log(sum(law_weight(law, d) * f[d])),
                   probe(latent, freqs, law, max_coi = 5)$log_likelihood,
                   tolerance = 1e-5)
    }
  }
})

test_that("more latent alleles than lineages cannot happen", {
  law <- list(base = 1, trials = 1, rate = 0.5)
  expect_identical(probe(c(1L, 2L, 3L), freqs, law)$log_likelihood, -Inf)
})

test_that("an underflowing sum is taken in log space", {
  # Two latent alleles of frequency 1e-9 each: (2e-9)^d leaves the double
  # range, so the linear sum falls back to logs. Exactly, d draws give
  # both alleles with probability t^d (1 - 2 (1/2)^d), t = 2e-9.
  rare <- c(1e-9, 1e-9, 1 - 2e-9)
  for (law in list(list(base = 35, trials = 0, rate = 0),
                   list(base = 1, trials = 39, rate = 0.9))) {
    d <- law$base:(law$base + law$trials)
    log_terms <- dbinom(d - law$base, law$trials, law$rate, log = TRUE) +
      d * log(2e-9) + log1p(-2 * 0.5^d)
    expected <- max(log_terms) + log(sum(exp(log_terms - max(log_terms))))
    res <- probe(c(1L, 2L), rare, law, max_coi = 40)
    expect_equal(res$log_likelihood, expected, tolerance = 1e-5)
    # The factors are scaled by the largest; where f(d) falls more than the
    # double range below it, it is held as exactly zero.
    kept <- d[res$factors[d] > 0]
    expect_equal(res$offset + log(res$factors[kept]),
                 kept * log(2e-9) + log1p(-2 * 0.5^kept), tolerance = 1e-5)
  }
})

test_that("large latent genotypes keep their precision", {
  # Twelve latent alleles of equal frequency (the generating-function path
  # of prob_any_missing): d draws within them cover all twelve with
  # probability sum_j (-1)^j C(12, j) (1 - j / 12)^d.
  k <- 12
  freqs <- rep(1 / 15, 15)
  cover <- function(d) sum((-1)^(0:k) * choose(k, 0:k) * (1 - (0:k) / k)^d)
  res <- probe(seq_len(k), freqs, list(base = 20, trials = 0, rate = 0), max_coi = 20)
  expected <- vapply(k:20, function(d) cover(d) * (k / 15)^d, numeric(1))
  expect_equal(exp(res$offset) * res$factors[k:20], expected, tolerance = 1e-4)
  expect_equal(res$log_likelihood, log(expected[length(expected)]), tolerance = 1e-4)
})
