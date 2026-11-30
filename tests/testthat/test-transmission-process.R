# The transmission process at one locus (src/transmission_process.h),
# reached through transmission_probe() and checked against the draws it
# describes: d lineages each draw an allele from the frequencies, and the
# latent genotype is the set they drew.

probe <- function(latent, freqs, law, max_coi = 6, shortcut = FALSE,
                  founders = integer(), mismatch = 0) {
  moire:::transmission_probe(latent, freqs, law$base, law$trials, law$rate,
                             max_coi, shortcut, founders, mismatch)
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
  # Twelve latent alleles of equal frequency (the power-series path of
  # src/spanning_series.h): d lineages among them carry all twelve with
  # probability sum_j (-1)^j C(12, j) (1 - j / 12)^d.
  k <- 12
  freqs <- rep(1 / 15, 15)
  cover <- function(d) sum((-1)^(0:k) * choose(k, 0:k) * (1 - (0:k) / k)^d)
  res <- probe(seq_len(k), freqs, list(base = 20, trials = 0, rate = 0), max_coi = 20)
  expected <- vapply(k:20, function(d) cover(d) * (k / 15)^d, numeric(1))
  expect_equal(exp(res$offset) * res$factors[k:20], expected, tolerance = 1e-4)
  expect_equal(res$log_likelihood, log(expected[length(expected)]), tolerance = 1e-4)
})

# The spanning probability of `q` at lineage count d (each lineage carries
# one allele at frequency q, and together they carry every one), by
# dynamic programming over the set of alleles carried so far: every term
# is positive, so it keeps its precision where inclusion-exclusion
# cancels.
span_by_sets <- function(q, d) {
  k <- length(q)
  state <- c(1, numeric(2^k - 1))
  for (lineage in seq_len(d)) {
    nxt <- numeric(2^k)
    for (a in seq_len(k)) {
      to <- bitwOr(0:(2^k - 1), 2^(a - 1)) + 1
      nxt <- nxt + tabulate_weighted(to, state * q[a], 2^k)
    }
    state <- nxt
  }
  state[2^k]
}
tabulate_weighted <- function(index, weight, n) {
  out <- numeric(n)
  sums <- rowsum(weight, index)
  out[as.integer(rownames(sums))] <- sums
  out
}

test_that("uneven latent genotypes of five to ten alleles keep their precision", {
  # The spanning probability of a latent genotype with rare alleles is far
  # below float resolution (about 1e-9 at d = k for the eight rarest here),
  # where inclusion-exclusion's alternating sum loses it.
  freqs <- c(0.4, 0.2, 0.12, 0.08, 0.06, 0.05, 0.04, 0.025, 0.015, 0.01)
  for (latent in list(6:10, 4:10, 3:10, 1:10)) {
    k <- length(latent)
    total <- sum(freqs[latent])
    q <- freqs[latent] / total
    d <- k:(k + 6)
    expected <- vapply(d, function(x) span_by_sets(q, x), numeric(1)) * total^d
    res <- probe(latent, freqs, list(base = 1, trials = 19, rate = 0.5),
                 max_coi = 20)
    expect_equal(res$offset + log(res$factors[d]), log(expected),
                 tolerance = 1e-6)
    law <- list(base = 1, trials = k + 5, rate = 0.5)
    dd <- k:(k + 6)
    expect_equal(probe(latent, freqs, law, max_coi = 20)$log_likelihood,
                 log(sum(law_weight(law, dd) *
                           vapply(dd, function(x) span_by_sets(q, x), numeric(1)) *
                           total^dd)),
                 tolerance = 1e-6)
  }
  # Two and three alleles against forty lineage counts, one of them rare:
  # the recurrence over subsets of the latent alleles.
  for (latent in list(c(1L, 10L), c(2L, 9L, 10L))) {
    k <- length(latent)
    q <- freqs[latent] / sum(freqs[latent])
    res <- probe(latent, freqs, list(base = 1, trials = 39, rate = 0.5),
                 max_coi = 40)
    d <- k:40
    expected <- vapply(d, function(x) span_by_sets(q, x), numeric(1)) *
      sum(freqs[latent])^d
    expect_equal(res$offset + log(res$factors[d]), log(expected),
                 tolerance = 1e-6)
  }
  # Alleles near the frequency floor: the spanning probability at d = 5 is
  # about 4e-13.
  rare <- c(0.5, 0.3, 0.2 - 1.1e-6, 1e-6, 1e-7)
  res <- probe(1:5, rare, list(base = 1, trials = 9, rate = 0.5), max_coi = 10)
  expected <- vapply(5:10, function(x) span_by_sets(rare / sum(rare), x),
                     numeric(1)) * sum(rare)^(5:10)
  expect_equal(res$offset + log(res$factors[5:10]), log(expected),
               tolerance = 1e-6)
})

# With founders: each clone's strain is a lineage of its own, carrying its
# founder with probability 1 - eta and otherwise a fresh draw; the other
# lineages draw from the frequencies. Enumerates every presence pattern and
# every sequence of the remaining draws.
founder_draws_give <- function(latent, freqs, d, founders, eta) {
  patterns <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), length(founders))))
  total <- 0
  for (row in seq_len(nrow(patterns))) {
    present <- patterns[row, ]
    n_present <- sum(present)
    if (n_present > d) next
    weight <- (1 - eta)^n_present * eta^(length(founders) - n_present)
    fixed <- founders[present]
    fresh <- d - n_present
    if (fresh == 0) {
      total <- total + weight * setequal(unique(fixed), latent)
      next
    }
    seqs <- as.matrix(expand.grid(rep(list(seq_along(freqs)), fresh)))
    hits <- apply(seqs, 1, function(s) setequal(unique(c(fixed, s)), latent))
    total <- total + weight *
      sum(apply(seqs[hits, , drop = FALSE], 1, function(s) prod(freqs[s])))
  }
  total
}

# Founder sets: one in the latent genotype, two, one absent from it, and a
# duplicate (two clones with the same founder allele).
founder_cases <- list(
  list(latent = c(1L, 3L), founders = 3L),
  list(latent = c(1L, 2L, 3L), founders = c(1L, 2L)),
  list(latent = c(2L, 3L), founders = 4L),
  list(latent = c(2L, 4L), founders = c(4L, 4L)),
  list(latent = 1L, founders = c(1L, 2L))
)
eta <- 0.15

# The law with n clones among the strains: each clone's strain is a lineage
# of its own, so the base rises to n and the other strains are the trials
# (ADR-0014, amended 2026-11-29).
clone_law <- function(law, n) {
  if (n <= law$base) return(law)
  list(base = n, trials = law$base + law$trials - n, rate = law$rate)
}

test_that("with founders, the likelihood is the raised law's average of what the draws give", {
  for (law in laws) {
    for (case in founder_cases) {
      raised <- clone_law(law, length(case$founders))
      d <- raised$base:(raised$base + raised$trials)
      expected <- sum(law_weight(raised, d) * vapply(d, function(x) {
        founder_draws_give(case$latent, freqs, x, case$founders, eta)
      }, numeric(1)))
      got <- probe(case$latent, freqs, law, founders = case$founders,
                   mismatch = eta)$log_likelihood
      expect_equal(got, log(expected), tolerance = 1e-5)
    }
  }
})

test_that("relatedness reaches only the strains that are not clones", {
  # COI 2 carrying two clones: both lineages are the clones', so the term
  # is the same at every relatedness. COI 3 carrying two: the third strain
  # adds a lineage with probability 1 - r.
  case <- list(latent = c(1L, 2L), founders = c(1L, 2L))
  at <- function(m, r) {
    probe(case$latent, freqs, list(base = 1, trials = m - 1, rate = 1 - r),
          founders = case$founders, mismatch = eta)$log_likelihood
  }
  expect_equal(at(2, 0.1), at(2, 0.8), tolerance = 1e-6)
  for (r in c(0.1, 0.8)) {
    expected <- r * founder_draws_give(case$latent, freqs, 2, case$founders, eta) +
      (1 - r) * founder_draws_give(case$latent, freqs, 3, case$founders, eta)
    expect_equal(at(3, r), log(expected), tolerance = 1e-5)
  }
})

test_that("with founders, the transmission term is a distribution over the latent genotype", {
  # Every non-empty set of the four alleles. Founder lists of one, two and
  # three, a duplicate among them, against laws whose fewest lineages hold
  # them all and laws whose do not.
  sets <- unlist(lapply(1:4, function(k) combn(4, k, simplify = FALSE)),
                 recursive = FALSE)
  founder_lists <- list(3L, c(1L, 2L), c(4L, 4L), c(1L, 2L, 3L))
  for (law in c(laws, list(list(base = 1, trials = 2, rate = 0.1)))) {
    for (founders in founder_lists) {
      if (length(founders) > law$base + law$trials) next
      for (mismatch in c(0, 0.05, 0.5)) {
        total <- sum(vapply(sets, function(g) {
          exp(probe(g, freqs, law, founders = founders,
                    mismatch = mismatch)$log_likelihood)
        }, numeric(1)))
        expect_equal(total, 1, tolerance = 1e-5,
                     label = sprintf("base %d, trials %d, %d founders, eta %g",
                                     law$base, law$trials, length(founders),
                                     mismatch))
      }
    }
  }
})

test_that("founders the fewest lineages hold leave the law as it is", {
  # Independent strains at m = 3 hold three founders at every locus.
  law <- laws$independent
  case <- list(latent = c(1L, 2L, 3L), founders = c(1L, 2L, 4L))
  expected <- sum(vapply(3, function(x) {
    founder_draws_give(case$latent, freqs, x, case$founders, eta)
  }, numeric(1)))
  got <- probe(case$latent, freqs, law, founders = case$founders,
               mismatch = eta)$log_likelihood
  expect_equal(got, log(expected), tolerance = 1e-6)
})

test_that("with founders, the factors are what d lineages give, and weighted by the raised law give its likelihood", {
  for (case in founder_cases) {
    res <- probe(case$latent, freqs, laws$related, max_coi = 5,
                 founders = case$founders, mismatch = eta)
    f <- exp(res$offset) * res$factors
    expected <- vapply(1:5, function(d) {
      founder_draws_give(case$latent, freqs, d, case$founders, eta)
    }, numeric(1))
    expect_equal(f, expected, tolerance = 1e-5)
    expect_equal(max(res$factors), 1)
    expect_equal(res$log_one_lineage, log(expected[1]), tolerance = 1e-6)
    for (law in laws) {
      raised <- clone_law(law, length(case$founders))
      d <- raised$base:(raised$base + raised$trials)
      expect_equal(log(sum(law_weight(raised, d) * f[d])),
                   probe(case$latent, freqs, law, max_coi = 5,
                         founders = case$founders, mismatch = eta)$log_likelihood,
                   tolerance = 1e-5)
    }
  }
})

test_that("founders that are never present leave the raised law's founder-free results", {
  # At eta = 1 no founder is present, so every lineage is a fresh draw; the
  # clones' strains still hold their lineages.
  for (law in laws) {
    for (case in founder_cases) {
      without <- probe(case$latent, freqs, clone_law(law, length(case$founders)),
                       max_coi = 6)
      with <- probe(case$latent, freqs, law, max_coi = 6,
                    founders = case$founders, mismatch = 1)
      expect_equal(with$log_likelihood, without$log_likelihood, tolerance = 1e-5)
      expect_equal(with$factors, without$factors, tolerance = 1e-5)
      expect_equal(with$offset, without$offset, tolerance = 1e-5)
    }
  }
})

test_that("with founders, an underflowing sum is taken in log space", {
  # Latent alleles of frequency 1e-9 each, t = 2e-9 their mass, the first a
  # founder. Present, it takes a lineage and d - 1 fresh draws cover the
  # second: t^(d-1) (1 - (1/2)^(d-1)); absent, d draws cover both:
  # t^d (1 - 2 (1/2)^d).
  rare <- c(1e-9, 1e-9, 1 - 2e-9)
  t <- 2e-9
  log_f <- function(d) {
    present <- log(1 - eta) + (d - 1) * log(t) + log1p(-0.5^(d - 1))
    absent <- log(eta) + d * log(t) + log1p(-2 * 0.5^d)
    top <- pmax(present, absent)
    ifelse(is.finite(top), top + log1p(exp(-abs(present - absent))), -Inf)
  }
  for (law in list(list(base = 35, trials = 0, rate = 0),
                   list(base = 1, trials = 39, rate = 0.9))) {
    d <- law$base:(law$base + law$trials)
    log_terms <- dbinom(d - law$base, law$trials, law$rate, log = TRUE) + log_f(d)
    expected <- max(log_terms) + log(sum(exp(log_terms - max(log_terms))))
    res <- probe(c(1L, 2L), rare, law, max_coi = 40, founders = 1L, mismatch = eta)
    expect_equal(res$log_likelihood, expected, tolerance = 1e-5)
    kept <- d[res$factors[d] > 0]
    expect_equal(res$offset + log(res$factors[kept]), log_f(kept), tolerance = 1e-5)
  }
})
