uniform_freqs <- function(num_loci, num_alleles) {
  freqs <- lapply(seq_len(num_loci), function(l) {
    stats::setNames(rep(1 / num_alleles, num_alleles),
                    paste0("L", l, "_", seq_len(num_alleles)))
  })
  names(freqs) <- paste0("L", seq_len(num_loci))
  freqs
}

test_that("a cross's siblings share half their loci beyond chance", {
  # With four equally common alleles two unrelated strains match at a locus
  # with probability 1/4; siblings take the same parent's allele at half
  # the loci, and match by chance at a quarter of the rest: 5/8.
  set.seed(41)
  sim <- moire::simulate_meiotic_data(
    num_samples = 60, allele_freqs = uniform_freqs(2000, 4), coi_rate = 1,
    num_crosses = 3, offspring_per_cross = 3, unrelated_clones = 3,
    clone_carriers = c(2, 3), epsilon_pos = 0, epsilon_neg = 0
  )
  strains <- sim$clone_founders
  family <- sim$clone_family
  pairs <- utils::combn(ncol(strains), 2)
  identity <- apply(pairs, 2, function(p) mean(strains[, p[1]] == strains[, p[2]]))
  siblings <- family[pairs[1, ]] == family[pairs[2, ]]
  expect_equal(sum(siblings), 9L)
  expect_true(all(abs(identity[siblings] - 5 / 8) < 0.05))
  expect_true(all(abs(identity[!siblings] - 1 / 4) < 0.05))
  # Each offspring takes every locus from one of its two parents.
  for (k in which(family <= 3)) {
    parents <- sim$cross_parents[[family[k]]]
    expect_true(all(strains[, k] == parents[, 1] | strains[, k] == parents[, 2]))
  }
})

test_that("crosses can have different numbers of offspring", {
  set.seed(45)
  sim <- moire::simulate_meiotic_data(
    num_samples = 120, allele_freqs = uniform_freqs(50, 4), coi_rate = 1,
    num_crosses = 3, offspring_per_cross = c(2, 5, 9), unrelated_clones = 2,
    epsilon_pos = 0, epsilon_neg = 0
  )
  expect_equal(sim$clone_family, c(rep(1:3, c(2, 5, 9)), 4, 5))
  expect_identical(ncol(sim$clone_founders), 18L)
  for (k in which(sim$clone_family <= 3)) {
    parents <- sim$cross_parents[[sim$clone_family[k]]]
    expect_true(all(sim$clone_founders[, k] == parents[, 1] |
                      sim$clone_founders[, k] == parents[, 2]))
  }
  expect_error(
    moire::simulate_meiotic_data(
      num_samples = 60, allele_freqs = uniform_freqs(5, 4), coi_rate = 1,
      num_crosses = 3, offspring_per_cross = c(2, 3),
      epsilon_pos = 0, epsilon_neg = 0
    ),
    "offspring_per_cross"
  )

  # One number for every cross draws as before.
  draw <- function(offspring) {
    set.seed(46)
    moire::simulate_meiotic_data(
      num_samples = 60, allele_freqs = uniform_freqs(10, 4), coi_rate = 1.5,
      num_crosses = 2, offspring_per_cross = offspring, unrelated_clones = 2,
      epsilon_pos = 0.01, epsilon_neg = 0.1
    )
  }
  expect_identical(draw(3), draw(c(3, 3)))
})

test_that("a clone's carriers carry its strain exactly, and their other strains are unrelated", {
  set.seed(42)
  sim <- moire::simulate_meiotic_data(
    num_samples = 100, allele_freqs = uniform_freqs(300, 4), coi_rate = 2,
    epsilon_pos = 0, epsilon_neg = 0
  )
  carriers <- which(!is.na(sim$sample_clone))
  expect_gt(length(carriers), 20)
  for (i in carriers) {
    expect_identical(unname(sim$sample_strains[[i]][, 1]),
                     unname(sim$clone_founders[, sim$sample_clone[i]]))
  }
  # Every clone has between two and five carriers, by default.
  expect_true(all(tabulate(sim$sample_clone) >= 2L))
  expect_true(all(tabulate(sim$sample_clone) <= 5L))
  expect_identical(vapply(sim$sample_strains, ncol, integer(1)), sim$sample_cois)
  # A host's other strains match its clone, and each other, at chance (1/4).
  others <- unlist(lapply(seq_along(sim$sample_strains), function(i) {
    s <- sim$sample_strains[[i]]
    if (ncol(s) < 2L) return(NULL)
    pairs <- utils::combn(ncol(s), 2)
    apply(pairs, 2, function(p) mean(s[, p[1]] == s[, p[2]]))
  }))
  expect_gt(length(others), 30)
  expect_equal(mean(others), 1 / 4, tolerance = 0.03)
})

test_that("the strains are observed through simulate_data's observation path", {
  set.seed(43)
  freqs <- uniform_freqs(20, 5)
  sim <- moire::simulate_meiotic_data(
    num_samples = 40, allele_freqs = freqs, coi_rate = 2,
    num_crosses = 1, offspring_per_cross = 2, unrelated_clones = 1,
    epsilon_pos = 0, epsilon_neg = 0
  )
  for (l in seq_along(freqs)) {
    for (i in seq_along(sim$sample_ids)) {
      counts <- tabulate(sim$sample_strains[[i]][l, ], 5L)
      expect_equal(as.vector(sim$true_genotypes[[l]][[i]]), counts)
      expect_equal(unname(sim$data[[l]][[i]]), as.numeric(counts > 0))
    }
  }
  expect_true(all(sim$sample_relatedness == 0))
  # Strain frequencies count each clone once: the hosts' strains, less a
  # clone's in all but its first carrier.
  repeats <- sum(duplicated(sim$sample_clone[!is.na(sim$sample_clone)]))
  counted <- sum(vapply(sim$sample_strains, ncol, integer(1))) - repeats
  observed <- tabulate(unlist(lapply(sim$sample_strains, function(s) s[1, ])), 5L) -
    tabulate(sim$clone_founders[1, sim$sample_clone[duplicated(sim$sample_clone) &
                                                     !is.na(sim$sample_clone)]], 5L)
  expect_equal(unname(sim$strain_freqs[[1]]), observed / counted)

  # Read counts and missingness go through the same path.
  set.seed(44)
  counted_sim <- moire::simulate_meiotic_data(
    num_samples = 80, allele_freqs = freqs, coi_rate = 2,
    epsilon_pos = 0.01, epsilon_neg = 0.1, missingness = 0.2,
    within_host_evenness = 2
  )
  expect_false(is.null(counted_sim$read_counts))
  expect_gt(mean(counted_sim$is_missing), 0.1)
})

test_that("strains cannot be combined with drawn clones or COI", {
  freqs <- uniform_freqs(2, 3)
  strains <- list(matrix(1L, 2, 1), matrix(c(1L, 2L, 3L, 1L), 2, 2))
  expect_error(
    moire::simulate_data(num_samples = 2, epsilon_pos = 0, epsilon_neg = 0,
                         allele_freqs = freqs, strains = strains,
                         clone_sharing_fraction = 0.5),
    "clone sharing"
  )
  expect_error(
    moire::simulate_data(num_samples = 2, epsilon_pos = 0, epsilon_neg = 0,
                         allele_freqs = freqs, strains = strains,
                         sample_cois = c(1, 2)),
    "not both"
  )
  expect_error(
    moire::simulate_data(num_samples = 2, epsilon_pos = 0, epsilon_neg = 0,
                         allele_freqs = freqs,
                         strains = list(matrix(4L, 2, 1), matrix(1L, 2, 1))),
    "allele indices"
  )
  sim <- moire::simulate_data(num_samples = 2, epsilon_pos = 0, epsilon_neg = 0,
                              allele_freqs = freqs, strains = strains)
  expect_identical(sim$sample_cois, c(1L, 2L))
})
