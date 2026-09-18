test_that("F-model frequencies are simplexes named for simulate_data", {
  set.seed(4)
  one <- moire::simulate_f_model_freqs(num_loci = 5, num_alleles = 3, drift = 0.08)
  expect_length(one, 5)
  expect_equal(names(one), paste0("L", 1:5))
  expect_equal(names(one[[1]]), paste0("L1_", 1:3))
  expect_equal(unname(sapply(one, sum)), rep(1, 5), tolerance = 1e-12)

  two <- moire::simulate_f_model_freqs(
    num_loci = 5, num_alleles = 3, drift = 0.08, num_populations = 2
  )
  expect_length(two, 2)
  expect_equal(names(two[[2]][[1]]), paste0("L1_", 1:3))
})

test_that("F-model frequencies drift away from the ancestor", {
  set.seed(6)
  ancestral <- lapply(1:8, function(l) {
    v <- c(0.7, 0.2, 0.1)
    names(v) <- paste0("L", l, "_", 1:3)
    v
  })
  names(ancestral) <- paste0("L", 1:8)
  close <- moire::simulate_f_model_freqs(drift = 0.02, ancestral = ancestral)
  far <- moire::simulate_f_model_freqs(drift = 0.4, ancestral = ancestral)
  dist_close <- mean(mapply(function(p, q) sum((p - q)^2), close, ancestral))
  dist_far <- mean(mapply(function(p, q) sum((p - q)^2), far, ancestral))
  expect_lt(dist_close, dist_far)
})

test_that("F-model frequencies reject a drift of 0 or 1", {
  expect_error(moire::simulate_f_model_freqs(2, 3, drift = 0), "\\(0, 1\\)")
  expect_error(moire::simulate_f_model_freqs(2, 3, drift = 1), "\\(0, 1\\)")
})

test_that("simulate_data rejects duplicate or short sample ids", {
  af <- moire::simulate_f_model_freqs(num_loci = 2, num_alleles = 3, drift = 0.1)
  expect_error(
    moire::simulate_data(
      mean_coi = 2, num_samples = 3,
      epsilon_pos = 0.01, epsilon_neg = 0.1,
      allele_freqs = af, sample_ids = c("A", "A", "B")
    ),
    "unique"
  )
  expect_error(
    moire::simulate_data(
      mean_coi = 2, num_samples = 3,
      epsilon_pos = 0.01, epsilon_neg = 0.1,
      allele_freqs = af, sample_ids = c("A", "B")
    ),
    "unique"
  )
})

test_that("combine_simulated_data stacks samples and keeps loci aligned", {
  set.seed(8)
  freqs <- moire::simulate_f_model_freqs(
    num_loci = 3, num_alleles = 4, drift = 0.1, num_populations = 2
  )
  a <- moire::simulate_data(
    mean_coi = 1.5, num_samples = 4,
    epsilon_pos = 0.01, epsilon_neg = 0.1,
    allele_freqs = freqs[[1]],
    sample_ids = paste0("A", 1:4)
  )
  b <- moire::simulate_data(
    mean_coi = 3, num_samples = 5,
    epsilon_pos = 0.01, epsilon_neg = 0.1,
    allele_freqs = freqs[[2]],
    sample_ids = paste0("B", 1:5)
  )
  ab <- moire::combine_simulated_data(a, b)

  expect_equal(ab$sample_ids, c(a$sample_ids, b$sample_ids))
  expect_equal(ab$group, c(rep(1L, 4), rep(2L, 5)))
  expect_equal(ab$loci, a$loci)
  expect_equal(ncol(ab$is_missing), 9)
  expect_equal(ab$data[[1]][1:4], a$data[[1]])
  expect_equal(ab$data[[1]][5:9], b$data[[1]])
  expect_equal(ab$allele_freqs[[2]], b$allele_freqs)
  expect_null(ab$read_counts)
})

test_that("combine_simulated_data stacks counts and pipeline", {
  set.seed(9)
  freqs <- moire::simulate_f_model_freqs(
    num_loci = 2, num_alleles = 3, drift = 0.12, num_populations = 2
  )
  sim_pop <- function(af, n, kappa, prefix) {
    moire::simulate_data(
      mean_coi = 2, num_samples = n,
      epsilon_pos = 0.01, epsilon_neg = 0.05,
      allele_freqs = af,
      within_host_evenness = kappa, read_depth = c(200, 400),
      sample_ids = paste0(prefix, seq_len(n))
    )
  }
  a <- sim_pop(freqs[[1]], 3, 1.0, "A")
  b <- sim_pop(freqs[[2]], 3, 0.4, "B")
  ab <- moire::combine_simulated_data(a, b)

  expect_equal(dim(ab$depth), c(2, 6))
  expect_equal(ab$sample_evenness, c(rep(1, 3), rep(0.4, 3)))
  expect_true(all(ab$pipeline$group %in% 1:2))
  expect_equal(nrow(ab$pipeline), nrow(a$pipeline) + nrow(b$pipeline))
  kept <- ab$pipeline[ab$pipeline$kept, ]
  for (r in seq_len(nrow(kept))) {
    loc <- match(kept$locus[r], ab$loci)
    samp <- match(kept$sample_id[r], ab$sample_ids)
    expect_equal(ab$data[[loc]][[samp]][kept$allele[r]], 1L)
  }
})

test_that("combine_simulated_data rejects mixed counts and duplicate ids", {
  set.seed(10)
  af <- moire::simulate_f_model_freqs(num_loci = 2, num_alleles = 3, drift = 0.1)
  plain <- moire::simulate_data(
    mean_coi = 2, num_samples = 3,
    epsilon_pos = 0.01, epsilon_neg = 0.05, allele_freqs = af
  )
  counted <- moire::simulate_data(
    mean_coi = 2, num_samples = 3,
    epsilon_pos = 0.01, epsilon_neg = 0.05, allele_freqs = af,
    within_host_evenness = 1,
    sample_ids = paste0("C", 1:3)
  )
  expect_error(moire::combine_simulated_data(plain, counted), "read counts")
  expect_error(moire::combine_simulated_data(plain, plain), "unique")
})

test_that("pipeline rows match the rebuilt presence/absence calls", {
  set.seed(11)
  sim <- moire::simulate_data(
    mean_coi = 2.5, num_samples = 20,
    locus_freq_alphas = replicate(8, rep(1, 6), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.05,
    within_host_evenness = 0.5, read_depth = c(500, 3000)
  )
  expect_true(nrow(sim$pipeline) > 0)
  expect_equal(
    as.integer(sim$pipeline$kept),
    as.integer(sim$pipeline$pre_frac >= sim$pipeline$tau)
  )
  dropped_true <- sim$pipeline$copies > 0 & !sim$pipeline$kept
  expect_gt(sum(dropped_true), 0)
})
