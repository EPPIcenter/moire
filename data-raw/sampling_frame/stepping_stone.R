# A forward Wright-Fisher stepping-stone landscape: demes on a square
# lattice, each of `size` haploid parasites, exchanging a fraction
# `migration` with their lattice neighbours every generation, with
# K-allele mutation at rate `mutation`. Isolation by distance and no
# discrete populations. Sourced by sampling_frame.R.

# Neighbour-averaging matrix for a `side` x `side` lattice with reflecting
# edges: row d holds (1 - migration) at d and migration shared equally
# among d's neighbours.
migration_matrix <- function(side, migration) {
  n <- side * side
  m <- matrix(0, n, n)
  for (d in seq_len(n)) {
    r <- (d - 1) %/% side
    c <- (d - 1) %% side
    nb <- c()
    if (r > 0) nb <- c(nb, d - side)
    if (r < side - 1) nb <- c(nb, d + side)
    if (c > 0) nb <- c(nb, d - 1)
    if (c < side - 1) nb <- c(nb, d + 1)
    m[d, d] <- 1 - migration
    m[d, nb] <- migration / length(nb)
  }
  m
}

# One multinomial draw of `size` per row of `p`, by sequential binomials
# vectorised over rows.
rmultinom_rows <- function(p, size) {
  out <- matrix(0, nrow(p), ncol(p))
  left <- rep(size, nrow(p))
  mass <- rep(1, nrow(p))
  for (a in seq_len(ncol(p) - 1L)) {
    prob <- pmin(1, pmax(0, p[, a] / mass))
    prob[mass <= 0] <- 0
    out[, a] <- stats::rbinom(nrow(p), left, prob)
    left <- left - out[, a]
    mass <- mass - p[, a]
  }
  out[, ncol(p)] <- left
  out
}

# Allele frequencies per locus: a demes x alleles matrix each.
simulate_landscape <- function(side = 10L, size = 100L, migration = 0.05,
                               mutation = 1e-3, num_loci = 26L,
                               num_alleles = 10L, generations = 4000L) {
  mig <- migration_matrix(side, migration)
  n <- side * side
  # `num_alleles` may be one count a locus.
  counts <- rep_len(num_alleles, num_loci)
  lapply(seq_len(num_loci), function(l) {
    num_alleles <- counts[l]
    start <- stats::rgamma(num_alleles, 1); start <- start / sum(start)
    p <- matrix(start, n, num_alleles, byrow = TRUE)
    for (g in seq_len(generations)) {
      p <- mig %*% p
      p <- p * (1 - mutation) + mutation / num_alleles
      p <- rmultinom_rows(p, size) / size
    }
    p
  })
}

deme_coordinates <- function(side, spacing) {
  cbind(x = ((seq_len(side * side) - 1) %% side) * spacing,
        y = ((seq_len(side * side) - 1) %/% side) * spacing)
}

# Pairwise F_ST between demes from the landscape, averaged over loci:
# (H_T - H_S) / H_T for each pair.
pairwise_fst <- function(landscape) {
  n <- nrow(landscape[[1]])
  acc <- matrix(0, n, n)
  for (p in landscape) {
    hs <- 1 - rowSums(p^2)
    for (a in seq_len(n)) {
      pbar <- sweep(p, 2, p[a, ], "+") / 2
      ht <- 1 - rowSums(pbar^2)
      acc[a, ] <- acc[a, ] + (ht - (hs[a] + hs) / 2) / ht
    }
  }
  acc / length(landscape)
}
