shared_clone_freqs <- function() {
  list(
    L1 = c(L1_1 = 0.5, L1_2 = 0.3, L1_3 = 0.2),
    L2 = c(L2_1 = 0.6, L2_2 = 0.4),
    L3 = c(L3_1 = 0.25, L3_2 = 0.25, L3_3 = 0.25, L3_4 = 0.25)
  )
}

test_that("with clone sharing off, simulate_data draws what it drew before", {
  # Literals recorded from simulate_data() before shared clones existed.
  set.seed(17)
  sim <- moire::simulate_data(
    coi_rate = 2, num_samples = 12, epsilon_pos = 0.05, epsilon_neg = 0.1,
    allele_freqs = shared_clone_freqs(),
    internal_relatedness_alpha = 1, internal_relatedness_beta = 2,
    clone_concentration = 5, founder_tilt = 0
  )
  expect_equal(sim$sample_cois, c(1, 5, 2, 3, 2, 2, 1, 1, 3, 1, 2, 1))
  expect_equal(
    unname(vapply(sim$true_genotypes[[3]], paste, character(1), collapse = "")),
    c("0100", "3010", "2000", "0111", "0110", "2000", "1000", "0100",
      "0002", "1000", "0011", "1000")
  )
  expect_equal(runif(1), 0.0435951764229685, tolerance = 1e-12)
  expect_true(all(is.na(sim$sample_clone)))
  expect_equal(ncol(sim$clone_founders), 0L)
})

test_that("every carrier of a shared clone carries its founder at every locus", {
  set.seed(3)
  sim <- moire::simulate_data(
    coi_rate = 3, num_samples = 60, epsilon_pos = 0.01, epsilon_neg = 0.1,
    allele_freqs = shared_clone_freqs(),
    clone_sharing_fraction = 0.7, clone_concentration = 3
  )
  carriers <- which(!is.na(sim$sample_clone))
  expect_gt(length(carriers), 0L)
  expect_equal(dim(sim$clone_founders), c(3L, max(sim$sample_clone, na.rm = TRUE)))
  expect_equal(rownames(sim$clone_founders), sim$loci)
  for (l in seq_along(sim$loci)) {
    for (i in carriers) {
      founder <- sim$clone_founders[l, sim$sample_clone[i]]
      expect_gte(sim$true_genotypes[[l]][[i]][founder], 1)
    }
  }
})

test_that("shared clones have the sizes a Chinese restaurant process gives", {
  # Every sample in clone sharing, n of them, concentration gamma: the
  # Ewens formula gives sum_i gamma / (gamma + i) tables, of which
  # gamma n / (gamma + n - 1) are expected to seat one sample, and a lone
  # sample carries no shared clone.
  n <- 30
  gamma <- 4
  expected_tables <- sum(gamma / (gamma + 0:(n - 1)))
  expected_alone <- gamma * n / (gamma + n - 1)
  set.seed(11)
  draws <- replicate(400, {
    sim <- moire::simulate_data(
      coi_rate = 1, num_samples = n, epsilon_pos = 0.01, epsilon_neg = 0.1,
      allele_freqs = shared_clone_freqs()[1],
      clone_sharing_fraction = 1, clone_concentration = gamma
    )
    sizes <- tabulate(sim$sample_clone)
    c(clones = length(sizes), carriers = sum(sizes), smallest = min(sizes))
  })
  expect_true(all(draws["smallest", ] >= 2))
  expect_equal(mean(draws["clones", ]), expected_tables - expected_alone,
               tolerance = 0.05)
  expect_equal(mean(draws["carriers", ]), n - expected_alone, tolerance = 0.05)
})

test_that("clone_sharing_fraction sets the share of samples in clone sharing", {
  set.seed(12)
  sim <- moire::simulate_data(
    coi_rate = 1, num_samples = 2000, epsilon_pos = 0.01, epsilon_neg = 0.1,
    allele_freqs = shared_clone_freqs()[1],
    clone_sharing_fraction = 0.3, clone_concentration = 1e-8
  )
  expect_equal(ncol(sim$clone_founders), 1L)
  expect_equal(mean(!is.na(sim$sample_clone)), 0.3, tolerance = 0.1)
})

test_that("founder_tilt moves founders from common alleles to rare ones", {
  # One shared clone over 400 loci where allele 1 has frequency 0.9 and
  # allele 4 frequency 0: the share of founders on allele 1 is
  # 0.9^t / (0.9^t + 2 * 0.05^t).
  freqs <- lapply(1:400, function(l) {
    stats::setNames(c(0.9, 0.05, 0.05, 0), paste0("L", l, "_", 1:4))
  })
  names(freqs) <- paste0("L", 1:400)
  common_share <- function(tilt) {
    sim <- moire::simulate_data(
      coi_rate = 1, num_samples = 5, epsilon_pos = 0.01, epsilon_neg = 0.1,
      allele_freqs = freqs,
      clone_sharing_fraction = 1, clone_concentration = 1e-8,
      founder_tilt = tilt
    )
    expect_false(any(sim$clone_founders == 4))
    mean(sim$clone_founders == 1)
  }
  set.seed(13)
  # 400 founders: binomial standard errors below 0.025.
  expect_lt(abs(common_share(1) - 0.9), 0.06)
  expect_lt(abs(common_share(0) - 1 / 3), 0.1)
  expect_lt(common_share(-1), 0.06)
})

test_that("data with shared clones fits and round-trips through long form", {
  set.seed(14)
  sim <- moire::simulate_data(
    coi_rate = 2, num_samples = 12, epsilon_pos = 0.01, epsilon_neg = 0.05,
    allele_freqs = shared_clone_freqs(),
    clone_sharing_fraction = 0.6, clone_concentration = 1,
    founder_tilt = 0, missingness = 0.05
  )
  expect_gt(sum(!is.na(sim$sample_clone)), 0L)

  long <- moire::as_long_form_data(sim)
  loaded <- moire::load_long_form_data(long, warn_uninformative = FALSE)
  back <- moire::as_long_form_data(loaded)
  key <- c("sample_id", "locus", "allele")
  expect_equal(
    unname(as.matrix(long[order(long$sample_id, long$locus, long$allele), key])),
    unname(as.matrix(back[order(back$sample_id, back$locus, back$allele), key]))
  )

  fit <- moire::run_mcmc(
    sim, is_missing = sim$is_missing, verbose = FALSE,
    burnin = 20, samples_per_chain = 10, pt_chains = 1, seed = 2L
  )
  expect_length(fit$chains, 1L)
})

test_that("carriers carry their founders under co-transmission too", {
  set.seed(15)
  sim <- moire::simulate_data(
    coi_rate = 2, num_samples = 40, epsilon_pos = 0.01, epsilon_neg = 0.1,
    allele_freqs = shared_clone_freqs(), co_transmission_fraction = 0.5,
    clone_sharing_fraction = 1, clone_concentration = 2
  )
  carriers <- which(!is.na(sim$sample_clone))
  for (l in seq_along(sim$loci)) {
    founders <- sim$clone_founders[l, sim$sample_clone[carriers]]
    carried <- mapply(function(g, a) g[a], sim$true_genotypes[[l]][carriers],
                      founders)
    expect_true(all(carried >= 1))
  }
})

test_that("founder_mismatch_rate is the chance a carrier lacks its founder", {
  # One-strain carriers, and founders on an allele of frequency 1e-4, so a
  # fresh lineage almost never lands on the founder: a carrier lacks it at
  # a locus with probability eta (1 - 1e-4).
  freqs <- lapply(1:50, function(l) {
    stats::setNames(c(0.6, 0.4 - 1e-4, 1e-4), paste0("L", l, "_", 1:3))
  })
  names(freqs) <- paste0("L", 1:50)
  set.seed(16)
  sim <- moire::simulate_data(
    sample_cois = rep(1, 200), num_samples = 200,
    epsilon_pos = 0.01, epsilon_neg = 0.1, allele_freqs = freqs,
    clone_sharing_fraction = 1, clone_concentration = 1,
    founder_tilt = -10, founder_mismatch_rate = 0.3
  )
  carriers <- which(!is.na(sim$sample_clone))
  lacks <- unlist(lapply(seq_along(sim$loci), function(l) {
    founders <- sim$clone_founders[l, sim$sample_clone[carriers]]
    mapply(function(g, a) g[a] == 0, sim$true_genotypes[[l]][carriers],
           founders)
  }))
  # Over 10,000 (carrier, locus) pairs the standard error is about 0.005.
  expect_gt(length(lacks), 5000)
  expect_equal(mean(lacks), 0.3, tolerance = 0.02 / 0.3)
})

test_that("a founder mismatch rate of 0 leaves the draws for a seed as they were", {
  draw <- function(...) {
    set.seed(18)
    moire::simulate_data(
      coi_rate = 2, num_samples = 30, epsilon_pos = 0.01, epsilon_neg = 0.1,
      allele_freqs = shared_clone_freqs(),
      clone_sharing_fraction = 0.7, clone_concentration = 2, ...
    )$true_genotypes
  }
  expect_identical(draw(founder_mismatch_rate = 0), draw())
})

test_that("a carrier that joins a second clone carries both clones' founders", {
  set.seed(8)
  sim <- moire::simulate_data(
    coi_rate = 3, num_samples = 80, epsilon_pos = 0.01, epsilon_neg = 0.1,
    allele_freqs = shared_clone_freqs(),
    clone_sharing_fraction = 0.8, clone_concentration = 2,
    second_clone_fraction = 0.5
  )
  two <- which(!is.na(sim$sample_second_clone))
  expect_gt(length(two), 0L)
  # Only carriers join a second clone, a different one, and only with room
  # for two strains.
  expect_true(all(!is.na(sim$sample_clone[two])))
  expect_true(all(sim$sample_second_clone[two] != sim$sample_clone[two]))
  expect_true(all(sim$sample_cois[two] >= 2))
  expect_lte(max(sim$sample_second_clone, na.rm = TRUE), ncol(sim$clone_founders))
  for (l in seq_along(sim$loci)) {
    for (i in two) {
      first <- sim$clone_founders[l, sim$sample_clone[i]]
      second <- sim$clone_founders[l, sim$sample_second_clone[i]]
      g <- sim$true_genotypes[[l]][[i]]
      expect_gte(g[first], 1)
      expect_gte(g[second], 1 + (first == second))
    }
  }
})

test_that("second_clone_fraction is the share of eligible carriers with a second clone", {
  set.seed(9)
  sim <- moire::simulate_data(
    coi_rate = 3, num_samples = 3000, epsilon_pos = 0.01, epsilon_neg = 0.1,
    allele_freqs = shared_clone_freqs()[1],
    clone_sharing_fraction = 1, clone_concentration = 20,
    second_clone_fraction = 0.25
  )
  eligible <- !is.na(sim$sample_clone) & sim$sample_cois >= 2
  expect_equal(mean(!is.na(sim$sample_second_clone[eligible])), 0.25,
               tolerance = 0.1)
  expect_true(all(is.na(sim$sample_second_clone[!eligible])))
})

test_that("by default no sample carries a second clone", {
  set.seed(3)
  sim <- moire::simulate_data(
    coi_rate = 3, num_samples = 30, epsilon_pos = 0.01, epsilon_neg = 0.1,
    allele_freqs = shared_clone_freqs(),
    clone_sharing_fraction = 0.7, clone_concentration = 3
  )
  expect_identical(sim$sample_second_clone, rep(NA_integer_, 30))
})

test_that("clone sharing rejects a spatial frequency surface and bad arguments", {
  freqs <- lapply(shared_clone_freqs(), function(p) {
    matrix(p, nrow = 4, ncol = length(p), byrow = TRUE)
  })
  expect_error(
    moire::simulate_data(
      coi_rate = 1, num_samples = 4, epsilon_pos = 0.01, epsilon_neg = 0.1,
      allele_freqs = freqs, clone_sharing_fraction = 0.5
    ),
    "one allele frequency vector per locus"
  )
  expect_error(
    moire::simulate_data(
      coi_rate = 1, num_samples = 4, epsilon_pos = 0.01, epsilon_neg = 0.1,
      allele_freqs = shared_clone_freqs(), clone_sharing_fraction = 1.5
    ),
    "clone_sharing_fraction"
  )
  expect_error(
    moire::simulate_data(
      coi_rate = 1, num_samples = 4, epsilon_pos = 0.01, epsilon_neg = 0.1,
      allele_freqs = shared_clone_freqs(), clone_concentration = 0
    ),
    "clone_concentration"
  )
  expect_error(
    moire::simulate_data(
      coi_rate = 1, num_samples = 4, epsilon_pos = 0.01, epsilon_neg = 0.1,
      allele_freqs = shared_clone_freqs(), clone_sharing_fraction = 0.5,
      founder_mismatch_rate = 1.2
    ),
    "founder_mismatch_rate"
  )
  expect_error(
    moire::simulate_data(
      coi_rate = 1, num_samples = 4, epsilon_pos = 0.01, epsilon_neg = 0.1,
      allele_freqs = shared_clone_freqs(), clone_sharing_fraction = 0.5,
      second_clone_fraction = -0.1
    ),
    "second_clone_fraction"
  )
})

test_that("combine_simulated_data keeps the shared clones, numbered across datasets", {
  set.seed(5)
  sim <- function(n, prefix, fraction) {
    moire::simulate_data(
      coi_rate = 2, num_samples = n, epsilon_pos = 0.01, epsilon_neg = 0.1,
      allele_freqs = shared_clone_freqs(), sample_ids = paste0(prefix, seq_len(n)),
      clone_sharing_fraction = fraction, clone_concentration = 2,
      second_clone_fraction = 0.5
    )
  }
  a <- sim(20, "A", 0.8)
  none <- sim(5, "N", 0)
  b <- sim(20, "B", 0.8)
  clones_a <- ncol(a$clone_founders)
  expect_gt(clones_a, 0L)
  expect_gt(ncol(b$clone_founders), 0L)

  ab <- moire::combine_simulated_data(a, none, b)
  expect_identical(
    ab$sample_clone,
    c(a$sample_clone, none$sample_clone, b$sample_clone + clones_a)
  )
  expect_identical(
    ab$sample_second_clone,
    c(a$sample_second_clone, none$sample_second_clone,
      b$sample_second_clone + clones_a)
  )
  expect_identical(
    unname(ab$clone_founders),
    unname(cbind(a$clone_founders, b$clone_founders))
  )
  expect_identical(rownames(ab$clone_founders), ab$loci)
  # A carrier in either dataset still finds its founder in its genotype.
  for (i in which(!is.na(ab$sample_clone))) {
    for (l in seq_along(ab$loci)) {
      founder <- ab$clone_founders[l, ab$sample_clone[i]]
      expect_gte(ab$true_genotypes[[l]][[i]][founder], 1)
    }
  }
})
