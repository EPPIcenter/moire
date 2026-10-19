family_freqs <- function() {
  list(
    L1 = c(L1_1 = 0.5, L1_2 = 0.3, L1_3 = 0.2),
    L2 = c(L2_1 = 0.6, L2_2 = 0.4),
    L3 = c(L3_1 = 0.25, L3_2 = 0.25, L3_3 = 0.25, L3_4 = 0.25)
  )
}

test_that("with clone families off, simulate_data draws what it drew before", {
  # Literals recorded from simulate_data() before clone families existed.
  set.seed(21)
  sim <- moire::simulate_data(
    coi_rate = 2, num_samples = 20, epsilon_pos = 0.01, epsilon_neg = 0.1,
    allele_freqs = family_freqs(),
    clone_sharing_fraction = 0.8, clone_concentration = 2,
    founder_mismatch_rate = 0.1, second_clone_fraction = 0.3,
    clone_families = FALSE, family_joining_rate = 0.3,
    family_copying_rate = 0.5
  )
  expect_equal(
    sim$sample_clone,
    c(1L, 1L, 1L, NA, 1L, 1L, 1L, 1L, 1L, 1L, NA, NA, 2L, NA, NA,
      1L, 1L, NA, 1L, 2L)
  )
  expect_equal(unname(sim$clone_founders),
               matrix(c(1L, 1L, 2L, 2L, 1L, 1L), nrow = 3))
  expect_equal(
    unname(vapply(sim$true_genotypes[[3]], paste, character(1), collapse = "")),
    c("1101", "0100", "0210", "0010", "1400", "1201", "0100", "0100",
      "1401", "0211", "0111", "1210", "1000", "0011", "1000", "0100",
      "0101", "0001", "0101", "1011")
  )
  expect_equal(runif(1), 0.355480108642951, tolerance = 1e-12)
  # No families: every clone's family is NA, and there are no family founders.
  expect_identical(sim$clone_family, rep(NA_integer_, 2))
  expect_equal(dim(sim$family_founders), c(3L, 0L))
  expect_identical(rownames(sim$family_founders), sim$loci)
})

test_that("at a joining rate of 1 every clone is in one family", {
  # The concentration (C - 1)(1 - xi) / xi is 0 at xi = 1: the first clone
  # opens the only family and every other joins it.
  expect_identical(moire:::seat_chinese_restaurant(4L, 0), rep(1L, 4))
  for (law in c("star", "urn")) {
    set.seed(41)
    sim <- moire::simulate_data(
      coi_rate = 1, num_samples = 40, epsilon_pos = 0.01, epsilon_neg = 0.1,
      allele_freqs = family_freqs(),
      clone_sharing_fraction = 1, clone_concentration = 4,
      clone_families = TRUE, family_joining_rate = 1,
      family_founder_law = law
    )
    expect_gt(length(sim$clone_family), 1L)
    expect_true(all(sim$clone_family == 1L))
  }
})

test_that("clone families seat a clone with another's family at the joining rate", {
  # At C clones the concentration is delta = (C - 1)(1 - xi) / xi. The Ewens
  # formula gives sum_i delta / (delta + i) families, i = 0, ..., C - 1,
  # and a clone is alone with probability delta / (delta + C - 1) = 1 - xi
  # whatever C. C varies between draws, so each draw is compared with the
  # expectation for its own C.
  xi <- 0.3
  set.seed(31)
  draws <- replicate(300, {
    sim <- moire::simulate_data(
      coi_rate = 1, num_samples = 60, epsilon_pos = 0.01, epsilon_neg = 0.1,
      allele_freqs = family_freqs()[1],
      clone_sharing_fraction = 1, clone_concentration = 8,
      clone_families = TRUE, family_joining_rate = xi
    )
    num_clones <- ncol(sim$clone_founders)
    sizes <- tabulate(sim$clone_family)
    expect_length(sim$clone_family, num_clones)
    expect_true(all(sizes >= 1L))
    expect_equal(ncol(sim$family_founders), length(sizes))
    delta <- (num_clones - 1) * (1 - xi) / xi
    c(clones = num_clones,
      families = length(sizes),
      expected_families = if (num_clones == 1) 1 else
        sum(delta / (delta + 0:(num_clones - 1))),
      alone = sum(sizes == 1L),
      expected_alone = if (num_clones == 1) 1 else num_clones * (1 - xi))
  })
  expect_gt(mean(draws["clones", ]), 6)
  expect_gt(mean(draws["expected_families", ]), 4)
  expect_equal(mean(draws["families", ]), mean(draws["expected_families", ]),
               tolerance = 0.05)
  expect_equal(mean(draws["alone", ]), mean(draws["expected_alone", ]),
               tolerance = 0.05)
})

test_that("clone founders copy their family founder at the family copying rate", {
  # Twenty equally common alleles: a clone's founder matches its family
  # founder when it copies it (rate phi) or when a fresh draw lands on it
  # (1 in 20), so at phi + (1 - phi) / 20.
  freqs <- lapply(1:200, function(l) {
    stats::setNames(rep(1 / 20, 20), paste0("L", l, "_", 1:20))
  })
  names(freqs) <- paste0("L", 1:200)
  match_rate <- function(phi) {
    sim <- moire::simulate_data(
      coi_rate = 1, num_samples = 40, epsilon_pos = 0.01, epsilon_neg = 0.1,
      allele_freqs = freqs,
      clone_sharing_fraction = 1, clone_concentration = 4,
      clone_families = TRUE, family_joining_rate = 0.5,
      family_copying_rate = phi
    )
    expect_equal(dim(sim$family_founders), c(200L, max(sim$clone_family)))
    expect_identical(rownames(sim$family_founders), sim$loci)
    mean(sim$clone_founders == sim$family_founders[, sim$clone_family])
  }
  set.seed(32)
  expect_identical(match_rate(1), 1)
  # 200 loci times several clones: standard error below 0.02.
  expect_equal(match_rate(0.6), 0.6 + 0.4 / 20, tolerance = 0.06 / 0.62)
  expect_lt(match_rate(0), 0.12)
})

test_that("urn founders share alleles at the family drift", {
  # Twenty equally common alleles, w_a = 1 / 20. Founders drawn from
  # q ~ Dir(theta w), theta = (1 - F) / F: two of one family agree with
  # probability sum_a w_a (theta w_a + 1) / (theta + 1) = F + (1 - F) / 20,
  # three with sum_a w_a (theta w_a + 1)(theta w_a + 2) / ((theta + 1)(theta + 2)).
  freqs <- lapply(1:200, function(l) {
    stats::setNames(rep(1 / 20, 20), paste0("L", l, "_", 1:20))
  })
  names(freqs) <- paste0("L", 1:200)
  agreement <- function(drift) {
    sim <- moire::simulate_data(
      coi_rate = 1, num_samples = 150, epsilon_pos = 0.01, epsilon_neg = 0.1,
      allele_freqs = freqs,
      clone_sharing_fraction = 1, clone_concentration = 10,
      clone_families = TRUE, family_founder_law = "urn",
      family_drift = drift, family_sizes = c(3, 3, 3, 3)
    )
    expect_null(sim$family_founders)
    expect_length(sim$family_tables, 200)
    expect_equal(dim(sim$family_tables[[1]]), c(20L, max(sim$clone_family)))
    expect_equal(unname(colSums(sim$family_tables[[7]])),
                 rep(1, max(sim$clone_family)))
    trios <- lapply(1:4, function(g) sim$clone_founders[, sim$clone_family == g])
    c(pair = mean(unlist(lapply(trios, function(f) {
        c(f[, 1] == f[, 2], f[, 1] == f[, 3], f[, 2] == f[, 3])
      }))),
      trio = mean(unlist(lapply(trios, function(f) f[, 1] == f[, 2] & f[, 2] == f[, 3]))))
  }
  set.seed(34)
  at_04 <- agreement(0.4)
  theta <- 1.5
  expect_equal(at_04[["pair"]], 0.4 + 0.6 / 20, tolerance = 0.04 / 0.43)
  expect_equal(at_04[["trio"]],
               (theta / 20 + 1) * (theta / 20 + 2) / ((theta + 1) * (theta + 2)),
               tolerance = 0.05 / 0.255)
  expect_lt(agreement(0)[["pair"]], 0.1)
  expect_identical(agreement(1)[["trio"]], 1)
})

test_that("family sizes fix the families in order of the clones' first carrier", {
  for (law in c("star", "urn")) {
    set.seed(35)
    sim <- moire::simulate_data(
      coi_rate = 1, num_samples = 60, epsilon_pos = 0.01, epsilon_neg = 0.1,
      allele_freqs = family_freqs(),
      clone_sharing_fraction = 1, clone_concentration = 6,
      clone_families = TRUE, family_founder_law = law, family_sizes = c(2, 4)
    )
    num_clones <- ncol(sim$clone_founders)
    expect_gt(num_clones, 6L)
    expect_identical(sim$clone_family,
                     c(1L, 1L, 2L, 2L, 2L, 2L, 2L + seq_len(num_clones - 6L)))
  }
})

test_that("under the urn, clones carried once can join families", {
  sim <- function(once) {
    set.seed(36)
    moire::simulate_data(
      coi_rate = 1, num_samples = 60, epsilon_pos = 0.01, epsilon_neg = 0.1,
      allele_freqs = family_freqs(),
      clone_sharing_fraction = 0.8, clone_concentration = 6,
      clone_families = TRUE, family_founder_law = "urn",
      family_joining_rate = 0.99, family_clones_carried_once = once
    )
  }
  off <- sim(FALSE)
  on <- sim(TRUE)
  # The same seating: every sample in clone sharing now carries a clone,
  # and the shared clones have the same carriers.
  carriers <- function(s) unname(split(seq_along(s$sample_clone), s$sample_clone))
  sizes <- tabulate(on$sample_clone)
  expect_gt(sum(sizes == 1L), 0L)
  expect_identical(Filter(function(x) length(x) >= 2L, carriers(on)), carriers(off))
  expect_identical(which(!is.na(on$sample_clone)),
                   which(!is.na(off$sample_clone) | !is.na(on$sample_clone)))
  expect_length(on$clone_family, length(sizes))
  expect_identical(ncol(on$clone_founders), length(sizes))
  # Near joining rate 1 clones carried once share families with others.
  family_sizes <- tabulate(on$clone_family)
  expect_true(any(sizes == 1L & family_sizes[on$clone_family] >= 2L))

  expect_error(
    moire::simulate_data(
      coi_rate = 1, num_samples = 4, epsilon_pos = 0.01, epsilon_neg = 0.1,
      allele_freqs = family_freqs(), clone_sharing_fraction = 1,
      clone_families = TRUE, family_clones_carried_once = TRUE
    ),
    "urn"
  )
})

test_that("combine_simulated_data keeps clone families, numbered across datasets", {
  set.seed(33)
  sim <- function(n, prefix, families) {
    moire::simulate_data(
      coi_rate = 2, num_samples = n, epsilon_pos = 0.01, epsilon_neg = 0.1,
      allele_freqs = family_freqs(), sample_ids = paste0(prefix, seq_len(n)),
      clone_sharing_fraction = 0.9, clone_concentration = 6,
      clone_families = families, family_joining_rate = 0.5
    )
  }
  a <- sim(30, "A", TRUE)
  off <- sim(30, "N", FALSE)
  b <- sim(30, "B", TRUE)
  families_a <- ncol(a$family_founders)
  expect_gt(families_a, 0L)
  expect_gt(ncol(b$family_founders), 0L)
  expect_gt(ncol(off$clone_founders), 0L)

  ab <- moire::combine_simulated_data(a, off, b)
  expect_identical(
    ab$clone_family,
    c(a$clone_family, off$clone_family, b$clone_family + families_a)
  )
  expect_identical(
    unname(ab$family_founders),
    unname(cbind(a$family_founders, b$family_founders))
  )
  expect_identical(rownames(ab$family_founders), ab$loci)
  # A clone of the last dataset still points at its own family's founders.
  in_a <- seq_along(a$clone_family)
  in_b <- length(a$clone_family) + length(off$clone_family) +
    seq_along(b$clone_family)
  expect_identical(unname(ab$clone_founders[, in_a]),
                   unname(a$clone_founders))
  expect_identical(unname(ab$family_founders[, ab$clone_family[in_b]]),
                   unname(b$family_founders[, b$clone_family]))
})

test_that("clone families reject bad arguments and need clone sharing", {
  simulate <- function(...) {
    moire::simulate_data(
      coi_rate = 1, num_samples = 4, epsilon_pos = 0.01, epsilon_neg = 0.1,
      allele_freqs = family_freqs(), ...
    )
  }
  expect_error(simulate(clone_families = TRUE), "clone_sharing_fraction")
  expect_error(simulate(clone_sharing_fraction = 0.5, clone_families = NA),
               "clone_families")
  expect_error(
    simulate(clone_sharing_fraction = 0.5, clone_families = TRUE,
             family_joining_rate = 0),
    "family_joining_rate"
  )
  expect_error(
    simulate(clone_sharing_fraction = 0.5, clone_families = TRUE,
             family_copying_rate = 1.1),
    "family_copying_rate"
  )
  on <- function(...) {
    simulate(clone_sharing_fraction = 1, clone_families = TRUE, ...)
  }
  expect_error(on(family_founder_law = "tree"), "family_founder_law")
  expect_error(on(family_founder_law = "urn", family_drift = -0.1),
               "family_drift")
  expect_error(on(family_sizes = c(2, 0)), "family_sizes")
  expect_error(on(family_sizes = 50), "shared clones")
})
