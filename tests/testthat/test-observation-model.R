# The observation models outside the sampler (src/observation_model_probe.cpp):
# each latent genotype proposal is a distribution that its draws follow, the
# presence/absence likelihood is one over what the assay can report, and the
# count model's dropout is the Beta tail under tau.

log_sum_exp <- function(x) {
  m <- max(x)
  m + log(sum(exp(x - m)))
}

observations <- list(
  mixed = list(calls = c(1L, 1L, 0L, 1L, 0L), reads = c(400, 30, 0, 8, 0)),
  monoallelic = list(calls = c(0L, 1L, 0L, 0L), reads = c(0, 250, 0, 0)),
  even = list(calls = c(1L, 1L, 1L), reads = c(90, 110, 100)),
  unreported = list(calls = c(0L, 0L, 0L, 0L), reads = c(0, 0, 0, 0)),
  sparse = list(
    calls = c(1L, 0L, 0L, 0L, 1L, 0L, 0L, 0L, 0L, 0L),
    reads = c(320, 0, 0, 0, 45, 0, 0, 0, 0, 0)
  )
)

for (counts in c(FALSE, TRUE)) {
  for (name in names(observations)) {
    for (bound in c(1L, 2L, 4L)) {
      test_that(sprintf("the latent proposal is the draws' distribution: %s, %s, bound %d",
                        if (counts) "counts" else "presence/absence", name, bound), {
        obs <- observations[[name]]
        n <- 20000
        res <- moire:::observation_model_probe(
          counts, obs$calls, obs$reads, max_lineages = bound,
          eps_neg = 0.1, eps_pos = 0.05, kappa = 0.6, max_latent = 5,
          draws = n, seed = 3L
        )
        expect_equal(log_sum_exp(res$log_density), 0, tolerance = 1e-5)
        expect_true(all(res$draw > 0))
        expect_equal(res$draw_log_density, res$log_density[res$draw], tolerance = 1e-5)
        p <- exp(res$log_density)
        freq <- tabulate(res$draw, length(p)) / n
        expect_true(all(abs(freq - p) < 5 * sqrt(p * (1 - p) / n) + 1e-3))
      })
    }
  }
}

# A carrier's proposal keeps each founder it carries with probability
# 1 - eta, adding it to the observation model's draw, so a kept founder can
# take the genotype past the bound; the probe then enumerates every
# genotype. Founders are 1-based and may repeat (two clones, one allele).
founder_cases <- list(
  observed = list(founders = 1L),
  unobserved = list(founders = 3L),
  two = list(founders = c(2L, 3L)),
  repeated = list(founders = c(5L, 5L))
)

for (counts in c(FALSE, TRUE)) {
  for (name in names(founder_cases)) {
    for (bound in c(1L, 2L)) {
      test_that(sprintf("the founder-aware latent proposal is the draws' distribution: %s, %s founders, bound %d",
                        if (counts) "counts" else "presence/absence", name, bound), {
        obs <- observations$mixed
        n <- 20000
        res <- moire:::observation_model_probe(
          counts, obs$calls, obs$reads, max_lineages = bound,
          eps_neg = 0.1, eps_pos = 0.05, kappa = 0.6, max_latent = 5,
          draws = n, seed = 3L,
          founders = founder_cases[[name]]$founders, mismatch_rate = 0.2
        )
        expect_equal(log_sum_exp(res$log_density), 0, tolerance = 1e-5)
        expect_true(all(res$draw > 0))
        expect_equal(res$draw_log_density, res$log_density[res$draw], tolerance = 1e-5)
        p <- exp(res$log_density)
        freq <- tabulate(res$draw, length(p)) / n
        expect_true(all(abs(freq - p) < 5 * sqrt(p * (1 - p) / n) + 1e-3))
        # Each distinct founder is kept unless every copy of it is dropped.
        for (a in unique(founder_cases[[name]]$founders)) {
          copies <- sum(founder_cases[[name]]$founders == a)
          has <- vapply(res$genotypes, function(g) a %in% g, logical(1))
          expect_gte(sum(p[has]), 1 - 0.2^copies - 1e-6)
        }
      })
    }
  }
}

test_that("without founders the founder-aware proposal is the plain one", {
  obs <- observations$mixed
  probe <- function(...) {
    moire:::observation_model_probe(
      FALSE, obs$calls, obs$reads, max_lineages = 2, eps_neg = 0.1,
      eps_pos = 0.05, kappa = 0.6, max_latent = 5, draws = 200, seed = 3L, ...
    )
  }
  expect_identical(probe(founders = integer(0), mismatch_rate = 0.3), probe())
})

test_that("the presence/absence likelihood sums to one over the calls", {
  n_alleles <- 4
  calls <- as.matrix(expand.grid(rep(list(0:1), n_alleles)))
  lik <- sapply(seq_len(nrow(calls)), function(r) {
    moire:::observation_model_probe(
      FALSE, as.integer(calls[r, ]), numeric(n_alleles), max_lineages = 3,
      eps_neg = 0.3, eps_pos = 0.2, kappa = 1, max_latent = 3, draws = 0, seed = 1L
    )$log_likelihood
  })
  # Rows are latent genotypes, columns the possible calls.
  expect_equal(rowSums(exp(lik)), rep(1, nrow(lik)), tolerance = 1e-5)
})

test_that("count dropout is the Beta tail under the reporting floor", {
  for (depth in c(150, 8000)) {
    tau <- moire:::count_reporting_floor(depth, 0.01, 0, 20)
    expect_equal(tau, max(0.01, 19.5 / depth), tolerance = 1e-6)
    for (size in 2:4) {
      p <- stats::pbeta(tau, 0.6, 0.6 * (size - 1))
      expect_equal(
        moire:::count_dropout_probability(0.6, size, depth, 0.02, 0.01, 0, 20),
        p + (1 - p) * 0.02,
        tolerance = 1e-5
      )
    }
  }
  # A lone allele takes every read, so only the assay can lose it.
  expect_equal(moire:::count_dropout_probability(0.6, 1, 150, 0.02, 0.01, 0, 20),
               0.02, tolerance = 1e-6)
  # tau stays inside (0, 1/2] whatever the depth.
  expect_equal(moire:::count_reporting_floor(c(10, 0, NA), 0.01, 0, 20),
               c(0.5, 0.01, 0.01), tolerance = 1e-6)
})

# Exact log P(Y >= y_min | Y ~ BetaBinomial(depth, a, b)) by direct log-sum-exp.
log_bb_upper_tail <- function(depth, y_min, a, b) {
  if (y_min <= 0L) return(0)
  k <- seq.int(y_min, depth)
  lp <- lchoose(depth, k) + lbeta(k + a, depth - k + b) - lbeta(a, b)
  m <- max(lp)
  m + log(sum(exp(lp - m)))
}

# The count term, recomputed here from its definition (design/specs/model.tex,
# eq:obs-count, after the model review's A1 and A2 and the discrete
# Beta-Binomial normalizer fix): each reported true allele pays 1 - delta at
# the latent genotype's size, each unreported one delta, each absent allele
# 1 - e+ or e+; with two or more reported, the discrete Dirichlet-multinomial
# of their reads divided by each reported allele's discrete Beta-Binomial
# probability of clearing the hard pipeline floor y_min (from floor_reads and
# floor_fraction, bounded above by min(y)).
count_term <- function(latent, calls, reads, kappa, eps_neg, eps_pos,
                       max_latent, max_eps = 2, floor_fraction = 0.01,
                       floor_reads = 0, detection_reads = 20) {
  n <- length(calls)
  depth <- sum(reads)
  tau <- moire:::count_reporting_floor(depth, floor_fraction, floor_reads,
                                       detection_reads)
  q_pos <- eps_pos * max_eps / n
  q_neg <- min(0.5, eps_neg * max_eps / n)
  s <- min(length(latent), max_latent)
  delta <- if (s == 1) q_neg else {
    i <- stats::pbeta(tau, kappa, kappa * (s - 1))
    i + (1 - i) * q_neg
  }
  delta <- min(1 - 1e-7, max(1e-7, delta))
  in_latent <- seq_len(n) %in% latent
  reported <- calls == 1
  tp <- sum(reported & in_latent)
  fn <- sum(!reported & in_latent)
  fp <- sum(reported & !in_latent)
  tn <- sum(!reported & !in_latent)
  res <- tp * log1p(-delta) + fn * log(delta) + tn * log1p(-q_pos) + fp * log(q_pos)
  if (sum(reported) >= 2) {
    rho <- max(1e-6, q_pos)
    alpha <- ifelse(in_latent, kappa, kappa * rho)[reported]
    y <- reads[reported]
    a0 <- sum(alpha)
    depth_i <- max(sum(reported), as.integer(round(depth)))
    min_y <- as.integer(floor(min(y)))
    y_min <- if (min_y <= 0L) 0L else {
      ym <- max(1L,
                if (floor_reads > 0) as.integer(ceiling(floor_reads - 1e-9)) else 1L,
                if (floor_fraction > 0) as.integer(ceiling(floor_fraction * depth_i - 1e-9)) else 1L)
      min(ym, min_y, depth_i)
    }
    norm_tail <- vapply(alpha, function(a) {
      log_bb_upper_tail(depth_i, y_min, a, a0 - a)
    }, numeric(1))
    res <- res + lgamma(depth + 1) - sum(lgamma(y + 1)) + lgamma(a0) -
      lgamma(depth + a0) + sum(lgamma(y + alpha) - lgamma(alpha)) -
      sum(norm_tail)
  }
  res
}

test_that("the count term is the reporting factor times the reads conditioned on clearing the floor", {
  cases <- list(
    observations$mixed, observations$even,
    # A low-fraction call beside two major ones, at depth 1000.
    list(calls = c(1L, 1L, 1L, 0L), reads = c(600, 370, 30, 0))
  )
  for (obs in cases) {
    for (kappa in c(0.3, 2)) {
      res <- moire:::observation_model_probe(
        TRUE, obs$calls, obs$reads, max_lineages = 4L,
        eps_neg = 0.1, eps_pos = 0.05, kappa = kappa, max_latent = 5,
        draws = 1L, seed = 1L
      )
      expected <- vapply(res$genotypes, count_term, numeric(1),
                         calls = obs$calls, reads = obs$reads, kappa = kappa,
                         eps_neg = 0.1, eps_pos = 0.05, max_latent = 5)
      expect_equal(res$log_likelihood, expected, tolerance = 1e-4)
    }
  }
})

test_that("a locus's assay rate is its own, whatever locus the sample observed first", {
  # The dropout table is per sample; before the review's A5 it scaled the
  # assay rate by the first observed locus's allele count at every locus.
  obs <- list(calls = c(1L, 1L, 0L, 0L), reads = c(700, 300, 0, 0))
  for (first in c(0L, 2L, 12L)) {
    res <- moire:::observation_model_probe(
      TRUE, obs$calls, obs$reads, max_lineages = 4L,
      eps_neg = 0.1, eps_pos = 0.05, kappa = 0.6, max_latent = 5,
      draws = 1L, seed = 1L, first_locus_alleles = first
    )
    expected <- vapply(res$genotypes, count_term, numeric(1),
                       calls = obs$calls, reads = obs$reads, kappa = 0.6,
                       eps_neg = 0.1, eps_pos = 0.05, max_latent = 5)
    expect_equal(res$log_likelihood, expected, tolerance = 1e-4,
                 label = sprintf("first locus of %d alleles", first))
  }
})

test_that("a spurious call pays the false-positive rate once", {
  # Two major alleles and a 3% call. Read as spurious, the call costs about
  # e+ against a latent allele's 1 - delta and its share's density; before
  # the review's A2 it paid e+ again through its reads (about kappa e+).
  obs <- list(calls = c(1L, 1L, 1L, 0L), reads = c(600, 370, 30, 0))
  res <- moire:::observation_model_probe(
    TRUE, obs$calls, obs$reads, max_lineages = 4L,
    eps_neg = 0.1, eps_pos = 0.02, kappa = 1, max_latent = 5,
    draws = 1L, seed = 1L
  )
  key <- vapply(res$genotypes, paste, character(1), collapse = ",")
  spurious <- res$log_likelihood[key == "1,2"]
  latent <- res$log_likelihood[key == "1,2,3"]
  # e+ per allele here is 0.01: the odds against the third allele being
  # spurious are within a factor of 30 of 1 / 0.01, not of 1 / 0.01^2.
  expect_lt(latent - spurious, log(100) + log(30))
  expect_gt(latent - spurious, log(100) - log(30))
})

test_that("discrete count normalizer stays bounded <= 0 at large kappa across pathology regimes", {
  # Regression tests for the continuous-Beta vs discrete-DirMult singularity
  # and detection_reads > floor_reads conditioning mismatch.
  pathology_cases <- list(
    # Spurious call at depth 1246, kappa = 1e5 (previously +1243)
    list(calls = c(1L, 1L, 0L, 0L), reads = c(1206, 40, 0, 0),
         latent_key = "1", floor_fraction = 0.01, floor_reads = 10,
         detection_reads = 20),
    # Spurious call below detection_reads = 20 (previously +21296)
    list(calls = c(1L, 1L, 0L, 0L), reads = c(88, 12, 0, 0),
         latent_key = "1", floor_fraction = 0.01, floor_reads = 10,
         detection_reads = 20),
    # Zero FPs at low depth where tau(detection_reads) > 1/tp (previously +18815)
    list(calls = c(1L, 1L, 1L, 0L), reads = c(15, 15, 15, 0),
         latent_key = "1,2,3", floor_fraction = 0.01, floor_reads = 10,
         detection_reads = 20)
  )
  for (case in pathology_cases) {
    res <- moire:::observation_model_probe(
      TRUE, case$calls, case$reads, max_lineages = 4L,
      eps_neg = 0.05, eps_pos = 0.001, kappa = 1e5, max_latent = 20L,
      draws = 1L, seed = 1L,
      floor_fraction = case$floor_fraction,
      floor_reads = case$floor_reads,
      detection_reads = case$detection_reads
    )
    key <- vapply(res$genotypes, paste, character(1), collapse = ",")
    idx <- which(key == case$latent_key)
    expect_length(idx, 1L)
    expect_true(is.finite(res$log_likelihood[idx]))
    expect_lte(res$log_likelihood[idx], 0)
    expected <- count_term(
      res$genotypes[[idx]], case$calls, case$reads,
      kappa = 1e5, eps_neg = 0.05, eps_pos = 0.001, max_latent = 20L,
      floor_fraction = case$floor_fraction,
      floor_reads = case$floor_reads,
      detection_reads = case$detection_reads
    )
    expect_equal(res$log_likelihood[idx], expected, tolerance = 1e-3)
  }
})
