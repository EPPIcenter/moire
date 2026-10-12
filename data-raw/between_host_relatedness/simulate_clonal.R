# Simulated infections that share clones between hosts, for testing how
# MOIRE's model fares when hosts are related. Not part of the package API:
# an experiment, sourced by experiment.R.
#
# A share `clonal` of hosts take part in clonal transmission. Those hosts
# join clusters by a Chinese restaurant process with concentration `alpha`;
# each cluster has a founder strain, one allele per locus drawn from the
# population frequencies, which every member carries. The rest of a host's
# lineages are drawn as simulate_data() draws them: COI m from a zero-
# truncated Poisson, d = 1 + Binom(m - 1, 1 - r) lineages per locus, alleles
# from the population frequencies. A member's founder is one of its m
# strains, so it adds one draw at most and the others number d - 1. Hosts
# outside clonal transmission, and clusters of one, are ordinary infections.
# Observation follows simulate_observed_genotype().

crp_labels <- function(n, alpha) {
  z <- integer(n)
  k <- 0L
  for (i in seq_len(n)) {
    sizes <- tabulate(z[seq_len(i - 1)], k)
    j <- sample.int(k + 1L, 1L, prob = c(sizes, alpha))
    if (j > k) k <- k + 1L
    z[i] <- j
  }
  z
}

simulate_clonal_data <- function(allele_freqs, num_samples, coi_rate,
                                 epsilon_pos, epsilon_neg,
                                 relatedness_alpha = 0.1, relatedness_beta = 1,
                                 clonal = 0.62, alpha = 30, missingness = 0) {
  coi <- moire::simulate_sample_coi(num_samples, coi_rate)
  r <- stats::rbeta(num_samples, relatedness_alpha, relatedness_beta)
  in_clonal <- stats::runif(num_samples) < clonal
  cluster <- seq_len(num_samples) + num_samples
  if (any(in_clonal)) {
    cluster[in_clonal] <- crp_labels(sum(in_clonal), alpha)
  }
  cluster <- match(cluster, unique(cluster))
  sizes <- tabulate(cluster)
  shares_clone <- sizes[cluster] > 1

  founders <- lapply(allele_freqs, function(p) {
    sample.int(length(p), max(cluster), replace = TRUE, prob = p)
  })
  true_genotypes <- lapply(seq_along(allele_freqs), function(l) {
    p <- allele_freqs[[l]]
    lapply(seq_len(num_samples), function(i) {
      d <- 1L + stats::rbinom(1, coi[i] - 1L, 1 - r[i])
      counts <- integer(length(p))
      if (shares_clone[i]) {
        counts[founders[[l]][cluster[i]]] <- 1L
        d <- d - 1L
      }
      if (d > 0) {
        counts <- counts + as.vector(stats::rmultinom(1, d, p))
      }
      counts
    })
  })
  observed <- lapply(true_genotypes, function(locus) {
    moire::simulate_observed_genotype(locus, epsilon_pos, epsilon_neg, missingness)
  })
  is_missing <- !t(sapply(observed, function(locus) sapply(locus, any)))
  list(
    data = observed,
    sample_ids = paste0("S", seq_len(num_samples)),
    loci = names(allele_freqs),
    is_missing = is_missing,
    allele_freqs = allele_freqs,
    sample_cois = coi,
    sample_relatedness = r,
    cluster = cluster,
    shares_clone = shares_clone,
    true_genotypes = true_genotypes
  )
}
