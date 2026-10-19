# The log prior of recorded steps of a K > 1 clone-sharing fit, split into
# its terms, to see which ones separate two fits' states (for example a fit
# that settles on one population from one that carves clone groups into
# populations). Recomputed in R from the recorded state, following
# Chain::calc_new_prior; the per-sample terms (COI, error rates,
# relatedness, the clone slot term) and the mean COI hyperprior are not
# recomputed and are left in `rest`, the recorded prior less the others.
# Under the urn founder law (ADR-0016) the founders are scored with the group
# table summed out and every clone with a carrier is in the family
# partition. Run from the package root:
#
#   Rscript data-raw/shared_clone_checks/prior_decomposition.R <lib> <steps> <fit.rds> [<fit.rds> ...]
#
# [steps] how many of each chain's last recorded steps to average. A file
# may hold the fit or a list with the fit in `fit`.

a <- commandArgs(trailingOnly = TRUE)
lib <- a[1]
steps <- as.integer(a[2])
files <- a[-(1:2)]
suppressMessages(library(moire, lib.loc = lib))

ldirichlet <- function(x, alpha) {
  sum((alpha - 1) * log(x) - lgamma(alpha)) + lgamma(sum(alpha))
}
lbeta_density <- function(x, a, b) stats::dbeta(x, a, b, log = TRUE)
# Chain::min_drift; the upper bound is the fit's max_population_drift.
min_drift <- 1e-6

# Under the urn, the founders of one family's clones at a locus with the
# group table summed out: the Dirichlet-multinomial at theta = (1 - F) / F.
urn_mass <- function(table, founders, drift) {
  theta <- (1 - drift) / drift
  counts <- tabulate(founders, length(table))
  alpha <- theta * table
  lgamma(theta) - lgamma(theta + length(founders)) +
    sum(lgamma(alpha + counts) - lgamma(alpha))
}

# Chain::family_locus_log_mass: the founders of one family's clones at a
# locus, with the family founder summed out.
family_mass <- function(table, founders, phi) {
  if (length(founders) == 1) return(log(table[founders]))
  counts <- tabulate(founders, length(table))
  held <- which(counts > 0)
  w <- log(table[held]) + counts[held] * log1p(phi / ((1 - phi) * table[held]))
  rest <- sum(table[counts == 0])
  if (rest > 0) w <- c(log(rest), w)
  sum(log1p(-phi) + log(table[founders])) + max(w) + log(sum(exp(w - max(w))))
}

one_step <- function(ch, args, s) {
  # Recorded step s is sampling sweep (s - 1) * thin, 0-based; the prior and
  # likelihood traces are unthinned.
  sweep <- (s - 1) * args$thin + 1
  K <- length(ch$allele_freqs)
  L <- length(ch$allele_freqs[[1]])
  z <- vapply(ch$population_labels, function(v) v[s], 1L)
  sizes <- tabulate(z, K)
  pi <- ch$population_weights[[s]]
  drift <- vapply(ch$population_drift, function(v) v[s], 1)
  mu <- ch$population_drift_mean[s]
  kappa <- ch$population_drift_concentration[s]
  da <- mu * kappa
  db <- (1 - mu) * kappa
  table_by_pop <- numeric(K)
  for (k in seq_len(K)) {
    theta <- (1 - drift[k]) / drift[k]
    for (l in seq_len(L)) {
      anc <- ch$ancestral_freqs[[l]][[s]]
      table_by_pop[k] <- table_by_pop[k] +
        ldirichlet(ch$allele_freqs[[k]][[l]][[s]], args$ancestral_offset + theta * anc)
    }
  }
  mass <- stats::pbeta(if (is.null(args$max_population_drift)) 0.99 else args$max_population_drift, da, db) - stats::pbeta(min_drift, da, db)
  drift_term <- lbeta_density(drift, da, db) - log(max(mass, 1e-30))
  occupied <- sizes > 0

  # Clones: carriers and population from carried_clones and z.
  founders <- ch$clone_founders[[s]]
  C <- ncol(founders)
  carriers <- integer(C)
  pop <- integer(C)
  for (i in seq_along(ch$carried_clones)) {
    for (c in ch$carried_clones[[i]][[s]]) {
      carriers[c] <- carriers[c] + 1L
      pop[c] <- z[i]
    }
  }
  family <- ch$clone_family[[s]]
  urn <- identical(args$family_founder_law, "urn")
  phi <- if (urn) ch$family_drift[s] else ch$family_copying_rate[s]
  xi <- ch$family_joining_rate[s]
  founder_term <- 0
  for (g in unique(family)) {
    members <- which(family == g)
    for (l in seq_len(L)) {
      table <- ch$allele_freqs[[pop[members[1]]]][[l]][[s]]
      founder_term <- founder_term + if (urn) {
        urn_mass(table, founders[l, members], phi)
      } else {
        family_mass(table, founders[l, members], phi)
      }
    }
  }
  gamma <- ch$clone_concentration[s]
  rho <- ch$clone_fill_rate[s]
  eta <- ch$founder_mismatch_rate[s]
  ewens <- sum(lgamma(carriers)) + C * log(gamma) + lgamma(gamma) - lgamma(gamma + sum(carriers))
  shared <- family[carriers >= if (urn) 1 else 2]
  n <- length(shared)
  fam_sizes <- tabulate(shared)
  fam_sizes <- fam_sizes[fam_sizes > 0]
  delta <- (n - 1) * (1 - xi) / xi
  partition <- if (n <= 1) 0 else
    sum(lgamma(fam_sizes)) + length(fam_sizes) * log(delta) + lgamma(delta) - lgamma(delta + n)
  hyper <- lbeta_density(rho, args$clone_fill_alpha, args$clone_fill_beta) +
    stats::dgamma(gamma, args$clone_concentration_shape, args$clone_concentration_rate, log = TRUE) +
    lbeta_density(eta, args$founder_mismatch_alpha, args$founder_mismatch_beta) +
    if (urn) {
      lbeta_density(phi / args$family_drift_max, args$family_drift_alpha, args$family_drift_beta) -
        log(args$family_drift_max)
    } else {
      lbeta_density(phi / args$family_copy_max, args$family_copy_alpha, args$family_copy_beta) -
        log(args$family_copy_max)
    } +
    lbeta_density(xi, args$family_join_alpha, args$family_join_beta)
  terms <- c(
    tables_occupied = sum(table_by_pop[occupied]),
    tables_empty = sum(table_by_pop[!occupied]),
    drift = sum(drift_term),
    drift_hyper = stats::dgamma(kappa, 2, scale = 10, log = TRUE),
    weights = ldirichlet(pi, args$population_concentration) + sum(sizes * log(pi)),
    founders = founder_term,
    clone_partition = ewens,
    family_partition = partition,
    clone_hyper = hyper
  )
  recorded <- ch$prior_sample[sweep]
  c(terms, rest = recorded - sum(terms), prior = recorded,
    llik = ch$llik_sample[sweep], populations = sum(occupied),
    clones = C, shared = n)
}

for (f in files) {
  x <- readRDS(f)
  fit <- if (is.null(x$chains)) x$fit else x
  cat(f, "\n")
  res <- sapply(fit$chains, function(ch) {
    last <- length(ch$clone_founders)
    rowMeans(sapply(seq(last - steps + 1, last), function(s) one_step(ch, fit$sampler_args, s)))
  })
  colnames(res) <- paste0("chain", seq_len(ncol(res)))
  print(round(res, 1))
}
