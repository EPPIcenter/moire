# The parent founder law proposed in ADR-0017 (kin as a few parents): a
# related group has M parent genomes, each drawn from the population
# table p; each clone of the group takes, at each locus, the allele of one
# parent chosen uniformly, and a founder mismatch (rate eta) replaces it
# with a fresh draw from p. The parents are summed out exactly; only the
# alleles the group's founders show, and one "other" class, need
# enumerating. Sourced by separation.R.

# log P(founders | M) at one locus: `x` the founders' allele indices, `p`
# the table.
parent_locus_loglik <- function(x, p, M, eta) {
  obs <- sort(unique(x))
  n <- tabulate(match(x, obs), length(obs))
  k <- length(obs)
  # Parent allele classes: the observed alleles, then "other".
  w <- c(p[obs], max(0, 1 - sum(p[obs])))
  tuples <- as.matrix(expand.grid(rep(list(seq_len(k + 1L)), M)))
  # copies[t, j]: how many of tuple t's parents carry observed allele j.
  copies <- matrix(0, nrow(tuples), k)
  for (m in seq_len(M)) {
    hit <- tuples[, m] <= k
    copies[cbind(which(hit), tuples[hit, m])] <- copies[cbind(which(hit), tuples[hit, m])] + 1
  }
  prior <- rowSums(matrix(log(w[tuples]), nrow(tuples)))
  inherit <- log((1 - eta) * copies / M + eta * rep(p[obs], each = nrow(tuples)))
  log_terms <- prior + as.vector(inherit %*% n)
  m <- max(log_terms)
  m + log(sum(exp(log_terms - m)))
}

# log P(founders | M) for a group: `founders` loci x members, `tables` a
# list of per-locus allele frequency vectors.
parent_loglik <- function(founders, tables, M, eta) {
  sum(vapply(seq_len(nrow(founders)), function(l) {
    parent_locus_loglik(founders[l, ], tables[[l]], M, eta)
  }, numeric(1)))
}

# log P(founders) with the members unrelated: independent draws from p.
unrelated_loglik <- function(founders, tables) {
  sum(vapply(seq_len(nrow(founders)), function(l) {
    sum(log(tables[[l]][founders[l, ]]))
  }, numeric(1)))
}

# log P(founders) under the current urn (ADR-0016): a Dirichlet(theta p)
# group table summed out, theta = (1 - F) / F, the founders drawn in turn
# from the Polya urn.
urn_loglik <- function(founders, tables, F) {
  theta <- (1 - F) / F
  sum(vapply(seq_len(nrow(founders)), function(l) {
    x <- founders[l, ]
    p <- tables[[l]]
    seen <- integer(length(p))
    s <- 0
    for (i in seq_along(x)) {
      s <- s + log((theta * p[x[i]] + seen[x[i]]) / (theta + i - 1))
      seen[x[i]] <- seen[x[i]] + 1L
    }
    s
  }, numeric(1)))
}
