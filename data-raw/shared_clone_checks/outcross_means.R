# The prior means of the outcrosses (ADR-0017, step 8) and of their clones
# given n clones with carriers, for the Geweke checks
# (shared_clone_checks/geweke.R, site_field/geweke.R). Given n, the
# related groups are a Chinese restaurant process at delta = (n - 1)(1 -
# xi) / xi with xi ~ Beta(join_alpha, join_beta), each clone is a partial
# member with chance omega ~ Beta(share_alpha, share_beta), and each
# group's k partial members are in blocks by a Chinese restaurant process
# at theta. None of these reads the slots, the founders or the sites, so
# the means are exact: a chain's or simulator's count less its mean at
# the draw's own n has prior mean 0, with no simulator error.
#
# A group of m clones has BetaBinomial(m, share_alpha, share_beta) partial
# members; k of them make sum_(i < k) theta / (theta + i) blocks, of which
# theta k / (theta + k - 1) hold one clone; and a partition of n clones
# holds (delta / m) n! / (n - m)! Gamma(delta + n - m) / Gamma(delta + n)
# groups of m in expectation.
outcross_exact_means <- function(n, theta, share_alpha, share_beta,
                                 join_alpha, join_beta) {
  if (n < 2) return(c(outcrosses = 0, outcross_clones = 0))
  by_partial <- vapply(0:n, function(k) {
    if (k < 2) return(c(0, 0))
    singles <- theta * k / (theta + k - 1)
    c(sum(theta / (theta + seq_len(k) - 1)) - singles, k - singles)
  }, numeric(2))
  by_size <- vapply(seq_len(n), function(m) {
    k <- 0:m
    w <- exp(lchoose(m, k) + lbeta(k + share_alpha, m - k + share_beta) -
               lbeta(share_alpha, share_beta))
    by_partial[, k + 1, drop = FALSE] %*% w
  }, numeric(2))
  groups_of <- function(m) {
    stats::integrate(function(xi) {
      delta <- (n - 1) * (1 - xi) / xi
      delta / m * exp(lfactorial(n) - lfactorial(n - m) + lgamma(delta + n - m) -
                        lgamma(delta + n)) *
        stats::dbeta(xi, join_alpha, join_beta)
    }, 0, 1, rel.tol = 1e-10)$value
  }
  sizes <- vapply(seq_len(n), groups_of, numeric(1))
  stats::setNames(as.vector(by_size %*% sizes), c("outcrosses", "outcross_clones"))
}

# Each row's outcrosses and outcross clones less their exact means at its
# clone count; `summaries` has the columns geweke_probe records.
outcross_given_clones <- function(summaries, theta, share_alpha, share_beta,
                                  join_alpha, join_beta) {
  counts <- summaries[, "clones"]
  means <- vapply(sort(unique(counts)), outcross_exact_means, numeric(2), theta = theta,
                  share_alpha = share_alpha, share_beta = share_beta,
                  join_alpha = join_alpha, join_beta = join_beta)
  at <- match(counts, sort(unique(counts)))
  cbind(outcrosses_given_clones = summaries[, "outcrosses"] - means[1, at],
        outcross_clones_given_clones = summaries[, "outcross_clones"] - means[2, at])
}
