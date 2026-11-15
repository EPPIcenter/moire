# The kin moves' partner lists (src/kin_neighbours.cpp, ADR-0017 step 4):
# each sample's likeliest kin by the data alone. Checked against the score
# written out here from its definition, and the lists against the score.

kin_data <- function(seed = 3) {
  set.seed(seed)
  moire::simulate_data(
    num_samples = 30, epsilon_pos = 0.01, epsilon_neg = 0.05,
    coi_rate = 2, locus_freq_alphas = rep(list(rep(1, 6)), 8),
    internal_relatedness_alpha = 1, internal_relatedness_beta = 4,
    missingness = 0.1
  )
}

reference_scores <- function(data) {
  n <- length(data$sample_ids)
  score <- matrix(0, n, n)
  for (l in seq_along(data$data)) {
    X <- t(vapply(data$data[[l]], function(v) as.numeric(v > 0),
                  numeric(length(data$data[[l]][[1]]))))
    seen <- !data$is_missing[l, ] & rowSums(X) > 0
    f <- colSums(X[!data$is_missing[l, ], , drop = FALSE]) + 0.5
    f <- f / sum(f)
    term <- matrix(0, n, n)
    for (i in which(seen)) for (j in which(seen)) {
      if (i == j) next
      if (any(X[i, ] > 0 & X[j, ] > 0)) {
        chance <- 1 - prod((1 - f[X[i, ] > 0])^sum(X[j, ]))
        term[i, j] <- -log(max(chance, 1e-12))
      } else {
        term[i, j] <- log(1 / 20)
      }
    }
    score <- score + (term + t(term)) / 2
  }
  score
}

test_that("the pair score is the shared-allele score written out", {
  data <- kin_data()
  args <- probe_args(data, clone_sharing = TRUE)
  res <- moire:::kin_neighbours_probe(args, 5L)
  ref <- reference_scores(data)
  off <- row(ref) != col(ref)
  expect_equal(res$score[off], ref[off], tolerance = 1e-10)
  expect_equal(res$score, t(res$score), tolerance = 1e-12)
})

test_that("each list holds the highest-scoring others, lower index first on ties, sorted", {
  data <- kin_data(4)
  args <- probe_args(data, clone_sharing = TRUE)
  for (k in c(1L, 5L, 29L, 40L)) {
    res <- moire:::kin_neighbours_probe(args, k)
    n <- nrow(res$score)
    for (i in seq_len(n)) {
      others <- setdiff(seq_len(n), i)
      ranked <- others[order(-res$score[i, others], others)]
      expect_identical(res$neighbours[[i]], sort(ranked[seq_len(min(k, n - 1))]))
    }
  }
})

test_that("clones rank above unrelated samples", {
  data <- kin_data(5)
  # Sample 2 carries sample 1's strains at every locus, with one allele
  # of its own at half the loci.
  for (l in seq_along(data$data)) {
    if (!data$is_missing[l, 1]) {
      data$data[[l]][[2]] <- data$data[[l]][[1]]
      if (l %% 2 == 0) data$data[[l]][[2]][1] <- 1L
      data$is_missing[l, 2] <- FALSE
    }
  }
  args <- probe_args(data, clone_sharing = TRUE)
  res <- moire:::kin_neighbours_probe(args, 3L)
  expect_true(2L %in% res$neighbours[[1]])
  expect_true(1L %in% res$neighbours[[2]])
})
