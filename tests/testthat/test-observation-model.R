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
  even = list(calls = c(1L, 1L, 1L), reads = c(90, 110, 100))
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
