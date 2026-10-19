#' Dirichlet distribution
#'
#' @details Implementation of random sampling from a Dirichlet distribution
#'
#' @importFrom stats rgamma
#' @export
#'
#' @param n total number of draws
#' @param alpha vector controlling the concentration of simplex
#'
#' @return Numeric matrix with `n` rows and `length(alpha)` columns; each row
#'  is a draw from the simplex.
#'
#' @examples
#' rdirichlet(3, alpha = c(1, 1, 1))
rdirichlet <- function(n, alpha) {
  len_alpha <- length(alpha)
  d <- matrix(rgamma(len_alpha * n, alpha), ncol = len_alpha, byrow = TRUE)
  m <- d %*% rep(1, len_alpha)
  d / as.vector(m)
}


#' Simulate allele frequencies
#'
#' @details Simulate allele frequency vectors as a draw from a Dirichlet
#'  distribution
#'
#' @export
#'
#' @param alpha vector parameter controlling the Dirichlet distribution
#' @param num_loci total number of loci to draw
#'
#' @return Numeric matrix with `length(alpha)` rows and `num_loci` columns;
#'  each column is an allele frequency vector for one locus.
#'
#' @examples
#' simulate_allele_frequencies(alpha = c(1, 1, 1, 1), num_loci = 3)
simulate_allele_frequencies <- function(alpha, num_loci) {
  dists <- rdirichlet(num_loci, alpha)
  sapply(seq_len(num_loci), function(x) {
    dists[x, ]
  })
}

#' Simulate allele frequencies under Falush's F-model
#'
#' @details Draws an ancestral frequency table, then one table per
#'  population from a Dirichlet centred on it with concentration
#'  \eqn{(1 - F) / F}. That is the generative model
#'  [run_mcmc()] fits when `num_populations > 1`.
#'
#' @export
#'
#' @param num_loci Number of loci. Ignored when `ancestral` is given.
#' @param num_alleles Alleles per locus. Ignored when `ancestral` is given.
#' @param drift Population drift \eqn{F} in \eqn{(0, 1)}.
#' @param num_populations Number of populations to draw.
#' @param ancestral_alpha Dirichlet concentration used to draw the ancestral
#'  table when `ancestral` is `NULL`. Recycled to one value per allele.
#' @param ancestral Optional ancestral frequencies. A named list of numeric
#'  vectors, one per locus, in the same shape [simulate_data()] uses for
#'  `allele_freqs`.
#'
#' @return When `num_populations` is 1, a named list of named frequency
#'  vectors ready for [simulate_data()]'s `allele_freqs`. When it is
#'  greater than 1, a list of that many such tables.
#'
#' @examples
#' freqs <- simulate_f_model_freqs(num_loci = 3, num_alleles = 4, drift = 0.1)
#' sim <- simulate_data(
#'   coi_rate = 2, num_samples = 5,
#'   epsilon_pos = 0.01, epsilon_neg = 0.1,
#'   allele_freqs = freqs
#' )
simulate_f_model_freqs <- function(num_loci = NULL, num_alleles = NULL,
                                   drift, num_populations = 1,
                                   ancestral_alpha = 1, ancestral = NULL) {
  if (length(drift) != 1L || is.na(drift) || drift <= 0 || drift >= 1) {
    stop("`drift` must be a single number in (0, 1)")
  }
  if (length(num_populations) != 1L || is.na(num_populations) ||
      num_populations < 1L) {
    stop("`num_populations` must be a single integer of at least 1")
  }
  num_populations <- as.integer(num_populations)

  if (!is.null(ancestral)) {
    if (!is.list(ancestral) || length(ancestral) < 1L) {
      stop("`ancestral` must be a non-empty list of frequency vectors")
    }
    num_loci <- length(ancestral)
    num_alleles <- length(ancestral[[1]])
    if (any(vapply(ancestral, length, integer(1)) != num_alleles)) {
      stop("every locus in `ancestral` must have the same number of alleles")
    }
  } else {
    if (is.null(num_loci) || is.null(num_alleles) ||
        num_loci < 1L || num_alleles < 1L) {
      stop("`num_loci` and `num_alleles` must be positive when `ancestral` is NULL")
    }
    num_loci <- as.integer(num_loci)
    num_alleles <- as.integer(num_alleles)
    alpha <- rep_len(as.numeric(ancestral_alpha), num_alleles)
    ancestral <- lapply(seq_len(num_loci), function(l) {
      as.numeric(rdirichlet(1, alpha))
    })
  }

  loci <- names(ancestral)
  if (is.null(loci) || any(loci == "")) {
    loci <- paste0("L", seq_len(num_loci))
  }
  theta <- (1 - drift) / drift
  pops <- lapply(seq_len(num_populations), function(k) {
    af <- lapply(seq_len(num_loci), function(l) {
      p <- as.numeric(rdirichlet(1, pmax(theta * ancestral[[l]], 1e-12)))
      names(p) <- paste0(loci[l], "_", seq_len(num_alleles))
      p
    })
    names(af) <- loci
    af
  })
  if (num_populations == 1L) pops[[1]] else pops
}

#' Simulate sample COI
#'
#' @details Simulate sample COIs from a zero-truncated Poisson distribution
#'
#' @importFrom stats qpois runif dpois
#'
#' @export
#'
#' @param num_samples the total number of biological samples to simulate
#' @param coi_rate Rate of the zero-truncated Poisson for COI; its mean is
#'  `coi_rate / (1 - exp(-coi_rate))`.
#' @param mean_coi Deprecated name for `coi_rate`, which it always was.
#'
#' @return Integer vector of length `num_samples` with a COI of at least 1
#'  for each sample.
#'
#' @examples
#' simulate_sample_coi(num_samples = 10, coi_rate = 2)
simulate_sample_coi <- function(num_samples, coi_rate, mean_coi = NULL) {
  coi_rate <- deprecated_coi_rate(coi_rate, mean_coi)
  qpois(runif(num_samples, dpois(0, coi_rate), 1), coi_rate)
}

# `mean_coi` named the zero-truncated Poisson's rate, not its mean.
deprecated_coi_rate <- function(coi_rate, mean_coi) {
  if (is.null(mean_coi)) {
    return(coi_rate)
  }
  warning("`mean_coi` is deprecated; use `coi_rate`, the zero-truncated ",
          "Poisson rate it has always been.", call. = FALSE)
  mean_coi
}

#' Simulate sample genotype
#' @details Simulates sampling the genetics at a single locus given an allele
#'   frequency distribution and a vector of sample COIs
#'
#' @importFrom stats rmultinom rbinom quantile
#'
#' @export
#'
#' @param sample_cois Numeric vector indicating the multiplicity of infection
#'   for each biological sample
#' @param locus_allele_dist Allele frequencies -- simplex parameter of a
#'   multinomial distribution
#' @param co_transmitting Numeric vector of co-transmitting inoculations
#'  \eqn{B} per sample, or `NULL` (default) to draw lineage counts under
#'  relatedness instead. When given, `sample_cois` is the inoculation count
#'  \eqn{J} and a locus sees \eqn{J + \mathrm{Binom}(B, \psi)} lineages.
#' @param duplication Probability \eqn{\psi} that a co-transmitting
#'  inoculation shows a second lineage at a locus. Only used with
#'  `co_transmitting`.
#' @param internal_relatedness numeric 0-1 indicating the probability for a
#'   strain's allele to come from an existing lineage within host
#' @param founder_alleles The founder alleles each sample carries at this
#'  locus: a vector with one allele index per sample, or a list with one
#'  vector per sample for samples carrying two shared clones. `NA` marks no
#'  founder, and `NULL` (default) means no sample carries one. Each founder
#'  takes one of the sample's lineages, raising the lineage count to the
#'  number of founders if it is below it, and the rest are drawn from
#'  `locus_allele_dist`.
#'
#' @return List with one element per sample, each a 1-row integer matrix
#'  counting the number of distinct strains carrying each allele.
#'
#' @examples
#' simulate_sample_genotype(
#'   sample_cois = c(1, 2, 3),
#'   locus_allele_dist = c(0.5, 0.3, 0.2),
#'   internal_relatedness = c(0, 0, 0.5)
#' )
simulate_sample_genotype <- function(sample_cois, locus_allele_dist,
                                     internal_relatedness,
                                     co_transmitting = NULL,
                                     duplication = NULL,
                                     founder_alleles = NULL) {
  # A locus sees d lineages, drawn from the sample's lineage law, and those
  # d draws are what the multinomial spreads over alleles. Relatedness gives
  # d = 1 + Binom(m - 1, 1 - r); co-transmission gives d = J + Binom(B, psi),
  # with `sample_cois` holding J. One line apart, as the models are.
  # A matrix distribution has one row per sample: the spatial model, where
  # each sample has its own frequency table. A vector is shared, and the
  # draws are the same ones the vector path has always made.
  dist_for <- function(i) {
    if (is.matrix(locus_allele_dist)) {
      locus_allele_dist[i, ]
    } else {
      locus_allele_dist
    }
  }
  purrr::map(seq_along(sample_cois), function(i) {
    if (is.null(co_transmitting)) {
      coi <- sample_cois[[i]]
      lineages <- coi - rbinom(1, coi - 1, internal_relatedness[[i]])
    } else {
      lineages <- sample_cois[[i]] + rbinom(1, co_transmitting[[i]], duplication)
    }
    founders <- if (is.null(founder_alleles)) integer(0) else founder_alleles[[i]]
    founders <- founders[!is.na(founders)]
    if (!length(founders)) {
      return(t(rmultinom(1, lineages, dist_for(i))))
    }
    lineages <- max(lineages, length(founders))
    counts <- t(rmultinom(1, lineages - length(founders), dist_for(i)))
    for (founder in founders) {
      counts[1, founder] <- counts[1, founder] + 1L
    }
    counts
  })
}

#' Simulates the observation process
#'
#' @details Takes a numeric value representing
#'  the number of strains contributing an allele and returns a binary vector
#'  indicating the presence or absence of the allele.
#'
#' @importFrom stats rbinom
#' @export
#'
#' @param alleles A numeric vector representing the number of strains
#'  contributing each allele
#' @param epsilon_pos expected number of false positives
#' @param epsilon_neg expected number of false negatives
#' @param missingness probability that the data is missing
#'
#' @return Binary numeric vector the same length as `alleles` indicating
#'  which alleles were observed. All zeros if the observation is missing.
#'
#' @examples
#' simulate_observed_allele(
#'   alleles = c(2, 0, 1),
#'   epsilon_pos = 0.01, epsilon_neg = 0.1, missingness = 0
#' )
simulate_observed_allele <- function(alleles, epsilon_pos, epsilon_neg, missingness) {
  # scale eps to the number of alleles so that given a fixed COI, there is a fixed
  # number of expected false positives or negatives across loci of varying
  # diversity.
  eps_pos_prob <- epsilon_pos / length(alleles)
  eps_neg_prob <- epsilon_neg / length(alleles)

  if (runif(1) < missingness) {
    obs_alleles <- rep(0, length(alleles))
  } else {
    obs_alleles <- sapply(alleles, function(allele) {
      if (allele > 0) {
        rbinom(1, 1, prob = 1 - eps_neg_prob)
      } else {
        rbinom(1, 1, prob = eps_pos_prob)
      }
    })
  }

  names(obs_alleles) <- colnames(alleles)

  return(obs_alleles)
}

#' Simulate observed genotypes
#'
#' @details Simulate the observation process across a list of observation
#'  vectors
#'
#' @export
#'
#' @param true_genotypes a list of numeric vectors that are input to
#'  [simulate_observed_allele()]
#' @param epsilon_pos expected number of false positives
#' @param epsilon_neg expected number of false negatives
#' @param missingness probability of data being missing
#'
#' @return List the same length as `true_genotypes`, each element a binary
#'  vector of observed alleles as returned by [simulate_observed_allele()].
#'
#' @examples
#' true_genotypes <- list(c(1, 0, 1), c(0, 2, 0))
#' simulate_observed_genotype(
#'   true_genotypes,
#'   epsilon_pos = 0.01, epsilon_neg = 0.1, missingness = 0
#' )
simulate_observed_genotype <- function(true_genotypes,
                                       epsilon_pos,
                                       epsilon_neg,
                                       missingness) {
  lapply(true_genotypes, function(x) {
    simulate_observed_allele(x, epsilon_pos, epsilon_neg, missingness)
  })
}

#' Simulate data generated according to the assumed model
#'
#' @export
#'
#' @importFrom stats rbeta
#'
#' @param coi_rate Rate of the zero-truncated Poisson for COI; its mean is
#'  `coi_rate / (1 - exp(-coi_rate))`. Ignored when `sample_cois` is given.
#' @param locus_freq_alphas List of alpha vectors to be used to simulate
#'  from a Dirichlet distribution to generate allele frequencies.
#' @param num_samples Total number of biological samples to simulate
#' @param epsilon_pos False positive rate, expected number of false positives
#' @param epsilon_neg False negative rate, expected number of false negatives
#' @param sample_cois List of sample COIs to be used instead of simulating
#' @param allele_freqs List of allele frequencies to be used instead of
#'  simulating allele frequencies
#' @param internal_relatedness_alpha alpha parameter of beta distribution controlling
#'  the random relatedness draws for each sample
#' @param internal_relatedness_beta beta parameter of beta distribution controlling
#'  the random relatedness draws for each sample
#' @param internal_relatedness List of internal relatedness values to be used
#'  instead of simulating
#' @param co_transmission_fraction Simulate under the co-transmission model
#'  rather than under relatedness: `sample_cois` is then the number of
#'  inoculations \eqn{J}, and \eqn{B \sim \mathrm{Binom}(J,
#'  \omega)} of them carried co-transmitted siblings at this fraction
#'  \eqn{\omega}. `sample_relatedness` is returned as the relatedness those
#'  draws imply, so it stays comparable. `NULL` (default) simulates under
#'  relatedness.
#' @param co_transmission_duplication Probability \eqn{\psi} that a
#'  co-transmitting inoculation shows a second lineage at a locus. Only used
#'  when simulating co-transmission; the default 1/3 is what meiotic
#'  siblings imply.
#' @param co_transmitting Per-sample \eqn{B} to use instead of drawing it
#'  from `co_transmission_fraction`.
#' @param missingness probability of data being missing
#' @param within_host_evenness Simulate per-allele read counts as well as
#'  presence/absence, with the host\'s strain proportions drawn from a
#'  Dirichlet at this concentration (one number, or one per sample).
#'  `NULL`, the default, simulates presence/absence only and spends no
#'  random draws on counts.
#' @param read_depth Reads per sample and locus when `within_host_evenness`
#'  is given: one number, or a pair bounding a uniform draw.
#' @param detection_floor Fraction of a locus\'s reads below which an
#'  allele is dropped, standing for the filter upstream of a real dataset
#'  (false-positive control, not the assay).
#' @param detection_reads Assay detection threshold in expected reads.
#'  An allele with fewer than this many expected reads is dropped, stacked
#'  with `detection_floor`. `0` leaves only the fraction filter.
#' @param sample_ids Sample names. `NULL`, the default, uses `S1`, `S2`,
#'  \ldots. Must be unique and of length `num_samples`.
#' @param clone_sharing_fraction Share of samples that take part in clone
#'  sharing. Each such sample joins a shared clone by a Chinese restaurant
#'  process with concentration `clone_concentration` and carries that
#'  clone's founders as one of its strains; its other lineages are drawn as
#'  usual. A sample alone at its clone carries no shared clone. The default
#'  0 turns clone sharing off and spends no random draws on it.
#' @param clone_concentration Clone concentration: how readily a sample in
#'  clone sharing starts a new shared clone rather than joining one. Near 0
#'  puts every such sample on one clone; large values make clone sharing
#'  rare.
#' @param founder_tilt How founders are drawn: allele \eqn{a} with
#'  probability proportional to \eqn{p_a^t}, where \eqn{p} is the locus's
#'  allele frequencies. The default 1 draws founders from the frequencies, 0
#'  uniformly over the alleles, and a negative value favours rare alleles.
#'  Alleles of frequency 0 are never founders.
#' @param founder_mismatch_rate Founder mismatch rate: the chance that a
#'  carrier's strain lacks its clone's founder allele at a locus, drawing a
#'  fresh lineage there instead. The default 0 gives every carrier its
#'  founders at every locus.
#' @param second_clone_fraction Share of carriers with a COI of at least 2
#'  that also carry a second shared clone, joined in proportion to the
#'  other clones' carriers. The second clone's founders take a second
#'  lineage. The default 0 gives every carrier one shared clone and spends
#'  no random draws on second clones.
#' @param clone_families Whether shared clones form clone families. When
#'  `TRUE`, which needs `clone_sharing_fraction` above 0, the \eqn{n} shared
#'  clones join families by a Chinese restaurant process with concentration
#'  \eqn{(n - 1)(1 - \xi) / \xi}, \eqn{\xi} the `family_joining_rate`, in
#'  order of their first carrier, as [run_mcmc()]'s prior has them, or by
#'  `family_sizes`. How a family's founders are drawn is
#'  `family_founder_law`'s. The default `FALSE` spends no random draws on
#'  families.
#' @param family_founder_law `"star"` (default) or `"urn"`, as in
#'  [run_mcmc()]. Under the star each family has a family founder per
#'  locus, drawn as `founder_tilt` says clone founders are, and a clone's
#'  founder copies it with probability `family_copying_rate` and is
#'  otherwise a fresh draw. Under the urn each family has a group table per
#'  locus, \eqn{q \sim \mathrm{Dir}(\theta w)} with \eqn{\theta = (1 - F) /
#'  F}, \eqn{F} the `family_drift` and \eqn{w} the frequencies `founder_tilt`
#'  draws founders from, and its clones' founders are draws from \eqn{q}.
#' @param family_drift Family drift \eqn{F} in \eqn{[0, 1]} under the urn:
#'  two clones of one family share their founder at a locus with
#'  probability \eqn{F + (1 - F) \sum_a w_a^2}. 0 makes the founders
#'  independent draws from \eqn{w}; 1 gives every clone of a family its
#'  founders. The default 0.5 is the mean of [run_mcmc()]'s prior.
#' @param family_sizes Sizes of the families, in place of drawing them by
#'  the joining rate: the shared clones, in order of their first carrier,
#'  fill families of these sizes in turn, and every clone after them is
#'  alone in a family of its own. A draw with fewer shared clones than
#'  `sum(family_sizes)` is an error. The default `NULL` draws the families.
#' @param family_clones_carried_once Under the urn only: whether a sample
#'  alone at its clone carries a clone of its own, which joins the families
#'  with the shared clones (in order of first carrier, as `family_sizes`
#'  counts them), as [run_mcmc()]'s urn puts every clone in a family. Its
#'  founders are drawn from its family's tables like any clone's, so its
#'  carrier is a relative that shares no clone. The default `FALSE` leaves
#'  such samples without a clone, as the star has them.
#' @param family_joining_rate Family joining rate \eqn{\xi} in \eqn{(0, 1]}:
#'  the probability that a shared clone belongs to the family of another,
#'  whatever the number of shared clones. The default 0.5 is the mean of
#'  [run_mcmc()]'s Beta(1, 1) prior.
#' @param family_copying_rate Family copying rate \eqn{\phi}: the
#'  probability that a clone's founder copies its family founder at a
#'  locus. The default 0.75 is about what the prototype estimated on real
#'  data; 0 gives families with no shared alleles.
#' @param strains The hosts' strains, to observe instead of drawing them:
#'  a list with one integer matrix per sample, one row per locus and one
#'  column per strain, holding allele indices into `allele_freqs`. The COI
#'  is then each matrix's number of columns, relatedness is 0, and only the
#'  observation (errors, missingness, read counts) is drawn. Needs
#'  `allele_freqs`, and no clone sharing or co-transmission, which draw
#'  strains. [simulate_meiotic_data()] uses it. The default `NULL` draws the
#'  strains as above and spends no random draws on this argument.
#' @param mean_coi Deprecated name for `coi_rate`, which it always was.
#' @return List structured for [run_mcmc()], with elements `data`,
#'  `sample_ids`, `loci`, and `is_missing`, along with the simulated truth
#'  (`allele_freqs`, `sample_cois`, `sample_relatedness`, `true_genotypes`)
#'  and the `input` arguments. The truth includes `sample_clone`, the shared
#'  clone each sample carries (`NA` for none; with
#'  `family_clones_carried_once`, also clones carried once), `sample_second_clone`, the
#'  second shared clone a sample carries (`NA` for none), and
#'  `clone_founders`, an
#'  integer matrix with one row per locus and one column per shared clone
#'  holding the index of the clone's founder allele, `clone_family`, each
#'  shared clone's clone family (all `NA` with `clone_families = FALSE`),
#'  and `family_founders`, an integer
#'  matrix with one row per locus and one column per family holding the
#'  family founder's allele index (`NULL` under the urn). Under the urn,
#'  `family_tables` holds the group tables: one matrix per locus with one
#'  row per allele and one column per family. When `within_host_evenness` is set, also
#'  `read_counts`, `depth`, `detection_floor`, `sample_evenness`, and
#'  `pipeline`, a table of every called allele's pre-filter fraction.
#'
#' @examples
#' sim <- simulate_data(
#'   coi_rate = 2,
#'   num_samples = 10,
#'   epsilon_pos = 0.01,
#'   epsilon_neg = 0.1,
#'   locus_freq_alphas = list(rep(1, 4), rep(1, 4), rep(1, 4))
#' )
#' sim$sample_cois
#' str(sim$data, max.level = 1)
simulate_data <- function(coi_rate = NULL,
                          num_samples,
                          epsilon_pos,
                          epsilon_neg,
                          sample_cois = NULL,
                          locus_freq_alphas = NULL,
                          allele_freqs = NULL,
                          internal_relatedness_alpha = 0,
                          internal_relatedness_beta = 1,
                          internal_relatedness = NULL,
                          co_transmission_fraction = NULL,
                          co_transmission_duplication = 1 / 3,
                          co_transmitting = NULL,
                          missingness = 0,
                          within_host_evenness = NULL,
                          read_depth = c(300, 3000),
                          detection_floor = 0.01,
                          detection_reads = 20,
                          sample_ids = NULL,
                          clone_sharing_fraction = 0,
                          clone_concentration = 1,
                          founder_tilt = 1,
                          founder_mismatch_rate = 0,
                          second_clone_fraction = 0,
                          clone_families = FALSE,
                          family_joining_rate = 0.5,
                          family_copying_rate = 0.75,
                          family_founder_law = "star",
                          family_drift = 0.5,
                          family_sizes = NULL,
                          family_clones_carried_once = FALSE,
                          strains = NULL,
                          mean_coi = NULL) {
  coi_rate <- deprecated_coi_rate(coi_rate, mean_coi)
  if (!is.null(strains)) {
    check_strains(strains, num_samples, allele_freqs, sample_cois,
                  clone_sharing_fraction, co_transmission_fraction,
                  co_transmitting)
    # The strains fix COI, and a host's strains are as related as they
    # are: no lineage is lost to within-host relatedness.
    sample_cois <- vapply(strains, ncol, integer(1))
    if (is.null(internal_relatedness)) {
      internal_relatedness <- rep(0, num_samples)
    }
  }
  check_shared_clone_args(clone_sharing_fraction, clone_concentration,
                          founder_tilt, founder_mismatch_rate,
                          second_clone_fraction)
  check_clone_family_args(clone_families, family_joining_rate,
                          family_copying_rate, clone_sharing_fraction,
                          family_founder_law, family_drift, family_sizes,
                          family_clones_carried_once)
  if (is.null(allele_freqs)) {
    allele_freqs <- list()
    allele_freq_names <- paste0("L", 1:length(locus_freq_alphas))
    for (i in 1:length(locus_freq_alphas)) {
      total_alleles <- length(locus_freq_alphas[[i]])
      allele_names <- 1:total_alleles
      allele_freqs[[allele_freq_names[i]]] <- simulate_allele_frequencies(locus_freq_alphas[[i]], 1)[, 1]
      names(allele_freqs[[i]]) <- paste(allele_freq_names[i], allele_names, sep = "_")
    }
    names(allele_freqs) <- allele_freq_names
  }

  if (is.null(sample_cois)) {
    sample_cois <- simulate_sample_coi(num_samples, coi_rate)
  }

  if (is.null(internal_relatedness)) {
    internal_relatedness <- rbeta(num_samples, internal_relatedness_alpha, internal_relatedness_beta)
  }

  # Under co-transmission `sample_cois` is J, the number of inoculations,
  # and B of them carried siblings. Relatedness is then a consequence
  # rather than a parameter: report the r a COI of J + B would need to
  # reach the same effective COI, which is what the fitted model reports.
  if (!is.null(co_transmission_fraction) || !is.null(co_transmitting)) {
    if (is.null(co_transmitting)) {
      co_transmitting <- rbinom(num_samples, sample_cois,
                                co_transmission_fraction)
    }
    strain_count <- sample_cois + co_transmitting
    effective <- sample_cois + co_transmitting * co_transmission_duplication
    internal_relatedness <- ifelse(
      strain_count > 1, 1 - (effective - 1) / (strain_count - 1), 0
    )
  }

  # Drawn after everything above, and only when on, so that with clone
  # sharing off a seed gives the draws it gives without the clone-sharing
  # arguments.
  clones <- simulate_shared_clones(
    num_samples, allele_freqs, clone_sharing_fraction, clone_concentration,
    founder_tilt,
    families = if (clone_families) {
      list(joining_rate = family_joining_rate,
           copying_rate = family_copying_rate,
           founder_law = family_founder_law, drift = family_drift,
           sizes = family_sizes, carried_once = family_clones_carried_once)
    }
  )
  clones$sample_second_clone <- simulate_second_clones(
    clones$sample_clone, sample_cois, second_clone_fraction
  )
  two_clones <- any(!is.na(clones$sample_second_clone))

  true_sample_genotypes <- lapply(seq_along(allele_freqs), function(l) {
    if (!is.null(strains)) {
      return(strain_genotypes(strains, l, allele_freqs[[l]]))
    }
    founder_alleles <- if (ncol(clones$founders) > 0L) {
      carried_founders(clones$founders[l, clones$sample_clone],
                       founder_mismatch_rate)
    }
    if (two_clones) {
      second <- carried_founders(clones$founders[l, clones$sample_second_clone],
                                 founder_mismatch_rate)
      founder_alleles <- Map(c, founder_alleles, second)
    }
    simulate_sample_genotype(sample_cois, allele_freqs[[l]],
                             internal_relatedness, co_transmitting,
                             co_transmission_duplication, founder_alleles)
  })
  names(true_sample_genotypes) <- names(allele_freqs)

  observed_sample_genotypes <- lapply(
    true_sample_genotypes, function(locus_genotypes) {
      simulate_observed_genotype(locus_genotypes, epsilon_pos, epsilon_neg, missingness)
    }
  )

  suppressWarnings({
    is_missing <- !t(sapply(observed_sample_genotypes, function(loc) {
      sapply(loc, any)
    }))
  })

  if (is.null(sample_ids)) {
    sample_ids <- paste0("S", seq.int(1, num_samples))
  } else {
    sample_ids <- as.character(sample_ids)
    if (length(sample_ids) != num_samples || anyDuplicated(sample_ids)) {
      stop("`sample_ids` must be unique and of length `num_samples`")
    }
  }

  res <- list(
    data = observed_sample_genotypes,
    sample_ids = sample_ids,
    loci = paste0("L", seq.int(1, length(allele_freqs))),
    is_missing = is_missing,
    allele_freqs = allele_freqs,
    sample_cois = sample_cois,
    sample_relatedness = internal_relatedness,
    sample_co_transmitting = co_transmitting,
    sample_clone = clones$sample_clone,
    sample_second_clone = clones$sample_second_clone,
    clone_founders = clones$founders,
    clone_family = clones$clone_family,
    family_founders = clones$family_founders,
    family_tables = clones$family_tables,
    true_genotypes = true_sample_genotypes,
    input = as.list(environment())
  )

  if (!is.null(within_host_evenness)) {
    res <- simulate_read_counts(
      res, within_host_evenness, read_depth, detection_floor,
      detection_reads, epsilon_pos
    )
  }
  res
}

check_strains <- function(strains, num_samples, allele_freqs, sample_cois,
                          clone_sharing_fraction, co_transmission_fraction,
                          co_transmitting) {
  if (is.null(allele_freqs)) {
    stop("`strains` needs `allele_freqs`, which their alleles index")
  }
  if (!is.list(strains) || length(strains) != num_samples) {
    stop("`strains` must be a list with one matrix per sample")
  }
  num_alleles <- lengths(allele_freqs)
  for (s in strains) {
    if (!is.matrix(s) || nrow(s) != length(allele_freqs) || ncol(s) < 1L ||
        anyNA(s) || any(s < 1L | s > num_alleles)) {
      stop("each of `strains` must be a matrix of allele indices with one ",
           "row per locus and at least one strain")
    }
  }
  if (!is.null(sample_cois)) {
    stop("give `strains` or `sample_cois`, not both: the strains fix COI")
  }
  if (clone_sharing_fraction > 0 || !is.null(co_transmission_fraction) ||
      !is.null(co_transmitting)) {
    stop("`strains` cannot be combined with clone sharing or ",
         "co-transmission, which draw the strains")
  }
}

# One locus's genotypes from given strains, as `simulate_sample_genotype()`
# returns them: per sample a one-row matrix counting the strains carrying
# each allele, so the observation path cannot tell them from drawn ones.
strain_genotypes <- function(strains, locus, locus_allele_dist) {
  lapply(strains, function(s) {
    counts <- tabulate(s[locus, ], length(locus_allele_dist))
    matrix(counts, nrow = 1L, dimnames = list(NULL, names(locus_allele_dist)))
  })
}

check_shared_clone_args <- function(clone_sharing_fraction,
                                    clone_concentration, founder_tilt,
                                    founder_mismatch_rate,
                                    second_clone_fraction) {
  if (length(clone_sharing_fraction) != 1L || is.na(clone_sharing_fraction) ||
      clone_sharing_fraction < 0 || clone_sharing_fraction > 1) {
    stop("`clone_sharing_fraction` must be a single number in [0, 1]")
  }
  if (length(clone_concentration) != 1L || is.na(clone_concentration) ||
      clone_concentration <= 0) {
    stop("`clone_concentration` must be a single positive number")
  }
  if (length(founder_tilt) != 1L || !is.finite(founder_tilt)) {
    stop("`founder_tilt` must be a single finite number")
  }
  if (length(founder_mismatch_rate) != 1L || is.na(founder_mismatch_rate) ||
      founder_mismatch_rate < 0 || founder_mismatch_rate > 1) {
    stop("`founder_mismatch_rate` must be a single number in [0, 1]")
  }
  if (length(second_clone_fraction) != 1L || is.na(second_clone_fraction) ||
      second_clone_fraction < 0 || second_clone_fraction > 1) {
    stop("`second_clone_fraction` must be a single number in [0, 1]")
  }
}

check_clone_family_args <- function(clone_families, family_joining_rate,
                                    family_copying_rate,
                                    clone_sharing_fraction,
                                    family_founder_law = "star",
                                    family_drift = 0.5, family_sizes = NULL,
                                    family_clones_carried_once = FALSE) {
  if (!isTRUE(clone_families) && !isFALSE(clone_families)) {
    stop("`clone_families` must be TRUE or FALSE")
  }
  if (!isTRUE(family_clones_carried_once) && !isFALSE(family_clones_carried_once)) {
    stop("`family_clones_carried_once` must be TRUE or FALSE")
  }
  if (family_clones_carried_once &&
      !(clone_families && identical(family_founder_law, "urn"))) {
    stop("`family_clones_carried_once` needs clone families under the urn ",
         "founder law")
  }
  if (length(family_joining_rate) != 1L || is.na(family_joining_rate) ||
      family_joining_rate <= 0 || family_joining_rate > 1) {
    stop("`family_joining_rate` must be a single number in (0, 1]")
  }
  if (length(family_copying_rate) != 1L || is.na(family_copying_rate) ||
      family_copying_rate < 0 || family_copying_rate > 1) {
    stop("`family_copying_rate` must be a single number in [0, 1]")
  }
  if (!is.character(family_founder_law) || length(family_founder_law) != 1L ||
      !family_founder_law %in% c("star", "urn")) {
    stop("`family_founder_law` must be \"star\" or \"urn\"")
  }
  if (length(family_drift) != 1L || is.na(family_drift) ||
      family_drift < 0 || family_drift > 1) {
    stop("`family_drift` must be a single number in [0, 1]")
  }
  if (!is.null(family_sizes) &&
      (!is.numeric(family_sizes) || !length(family_sizes) ||
         anyNA(family_sizes) || any(family_sizes < 1) ||
         any(family_sizes != round(family_sizes)))) {
    stop("`family_sizes` must be whole numbers of at least 1")
  }
  if (clone_families && clone_sharing_fraction == 0) {
    stop("`clone_families` needs clone sharing: set `clone_sharing_fraction`")
  }
}

# The second shared clone each carrier carries (NA for none): a carrier with
# a COI of at least 2 joins one with probability `second_clone_fraction`,
# choosing among the other clones in proportion to their carriers, as the
# Chinese restaurant process joins an existing clone. Draws nothing at 0.
simulate_second_clones <- function(sample_clone, sample_cois,
                                   second_clone_fraction) {
  second <- rep(NA_integer_, length(sample_clone))
  num_clones <- max(c(0L, sample_clone), na.rm = TRUE)
  if (second_clone_fraction == 0 || num_clones < 2L) {
    return(second)
  }
  sizes <- tabulate(sample_clone, num_clones)
  eligible <- which(!is.na(sample_clone) & sample_cois >= 2)
  joins <- eligible[stats::runif(length(eligible)) < second_clone_fraction]
  for (i in joins) {
    weight <- sizes
    weight[sample_clone[i]] <- 0
    second[i] <- sample.int(num_clones, 1L, prob = weight)
  }
  second
}

# The founders the carriers show at one locus: each is lost (NA) with the
# founder mismatch rate. Draws nothing at rate 0, so that the rate's default
# spends no random draws.
carried_founders <- function(founders, founder_mismatch_rate) {
  if (founder_mismatch_rate == 0) {
    return(founders)
  }
  carriers <- which(!is.na(founders))
  lost <- carriers[stats::runif(length(carriers)) < founder_mismatch_rate]
  founders[lost] <- NA_integer_
  founders
}

# Which shared clone each sample carries, and each clone's founders. Samples
# in clone sharing are seated by a Chinese restaurant process; a sample
# alone at its table shares its strain with no one, so carries no shared
# clone, unless `families$carried_once`, when it carries a clone of its own
# that joins the families with the shared clones. Clones are numbered in
# order of their first carrier.
simulate_shared_clones <- function(num_samples, allele_freqs,
                                   clone_sharing_fraction,
                                   clone_concentration, founder_tilt,
                                   families = NULL) {
  no_founders <- matrix(integer(), nrow = length(allele_freqs), ncol = 0,
                        dimnames = list(names(allele_freqs), NULL))
  none <- list(
    sample_clone = rep(NA_integer_, num_samples),
    founders = no_founders,
    clone_family = integer(0),
    family_founders = no_founders
  )
  if (clone_sharing_fraction == 0) {
    return(none)
  }
  if (any(vapply(allele_freqs, is.matrix, logical(1)))) {
    stop("clone sharing needs one allele frequency vector per locus")
  }
  in_sharing <- which(runif(num_samples) < clone_sharing_fraction)
  table <- seat_chinese_restaurant(length(in_sharing), clone_concentration)
  shared <- tabulate(table, max(c(0L, table))) > (if (isTRUE(families$carried_once)) 0L else 1L)
  if (sum(families$sizes) > sum(shared)) {
    stop(sprintf("`family_sizes` needs %d shared clones; this draw has %d",
                 sum(families$sizes), sum(shared)))
  }
  if (!any(shared)) {
    return(none)
  }
  clone_of_table <- cumsum(shared)
  clone_of_table[!shared] <- NA_integer_
  sample_clone <- none$sample_clone
  sample_clone[in_sharing] <- clone_of_table[table]
  num_clones <- sum(shared)

  if (is.null(families)) {
    return(list(
      sample_clone = sample_clone,
      founders = draw_founders(allele_freqs, num_clones, founder_tilt),
      clone_family = rep(NA_integer_, num_clones),
      family_founders = no_founders
    ))
  }
  # The concentration at n shared clones, (n - 1)(1 - xi) / xi, seats each
  # clone with another's family with probability xi; one clone is alone.
  clone_family <- if (!is.null(families$sizes)) {
    grouped <- rep(seq_along(families$sizes), families$sizes)
    c(grouped, length(families$sizes) + seq_len(num_clones - length(grouped)))
  } else if (num_clones == 1L) {
    1L
  } else {
    xi <- families$joining_rate
    seat_chinese_restaurant(num_clones, (num_clones - 1) * (1 - xi) / xi)
  }
  if (families$founder_law == "urn") {
    tables <- draw_family_tables(allele_freqs, max(clone_family),
                                 founder_tilt, families$drift)
    founders <- t(vapply(tables, function(q) {
      vapply(clone_family, function(g) {
        sample.int(nrow(q), 1L, prob = q[, g])
      }, integer(1))
    }, integer(num_clones)))
    dimnames(founders) <- list(names(allele_freqs), NULL)
    return(list(sample_clone = sample_clone, founders = founders,
                clone_family = clone_family, family_founders = NULL,
                family_tables = tables))
  }
  family_founders <- draw_founders(allele_freqs, max(clone_family),
                                   founder_tilt)
  # Each clone's founder copies its family founder with the family copying
  # rate, and is otherwise a fresh draw.
  founders <- draw_founders(allele_freqs, num_clones, founder_tilt)
  copies <- matrix(runif(length(founders)) < families$copying_rate,
                   nrow = nrow(founders))
  founders[copies] <- family_founders[, clone_family, drop = FALSE][copies]
  list(sample_clone = sample_clone, founders = founders,
       clone_family = clone_family, family_founders = family_founders)
}

# Each of `n` families' group table at each locus, q ~ Dir(theta w) with
# theta = (1 - F) / F and w_a proportional to p_a^tilt (0 where p_a is 0):
# one alleles x families matrix per locus. At F = 0 every table is w; at
# F = 1 each is one allele, drawn from w. In between, the Gamma draws are
# taken on the log scale, log G(a) = log G(a + 1) + log(U) / a, since at
# high F the shapes theta w_a are small enough for G(a) to underflow.
draw_family_tables <- function(allele_freqs, n, founder_tilt, drift) {
  lapply(allele_freqs, function(p) {
    w <- ifelse(p > 0, p^founder_tilt, 0)
    w <- w / sum(w)
    q <- vapply(seq_len(n), function(g) {
      if (drift == 0) return(w)
      if (drift == 1) return(as.numeric(seq_along(w) == sample.int(length(w), 1L, prob = w)))
      shape <- (1 - drift) / drift * w[w > 0]
      log_gamma <- log(stats::rgamma(length(shape), shape + 1)) +
        log(stats::runif(length(shape))) / shape
      out <- numeric(length(w))
      out[w > 0] <- exp(log_gamma - max(log_gamma))
      out / sum(out)
    }, numeric(length(w)))
    matrix(q, nrow = length(w), dimnames = list(names(p), NULL))
  })
}

# The table each of `n` customers takes when seated in turn by a Chinese
# restaurant process with this concentration, tables numbered in order of
# their first customer. At concentration 0 the first customer opens the only
# table without a draw, so draws at positive concentrations are unchanged.
seat_chinese_restaurant <- function(n, concentration) {
  table <- integer(n)
  num_tables <- 0L
  for (j in seq_len(n)) {
    sizes <- tabulate(table[seq_len(j - 1L)], num_tables)
    seat <- if (num_tables == 0L && concentration == 0) {
      1L
    } else {
      sample.int(num_tables + 1L, 1L, prob = c(sizes, concentration))
    }
    num_tables <- max(num_tables, seat)
    table[j] <- seat
  }
  table
}

# `n` founders at each locus, one row per locus: allele a with probability
# proportional to p_a^tilt, and never an allele of frequency 0.
draw_founders <- function(allele_freqs, n, founder_tilt) {
  founders <- vapply(allele_freqs, function(p) {
    weight <- ifelse(p > 0, p^founder_tilt, 0)
    sample.int(length(p), n, replace = TRUE, prob = weight)
  }, integer(n))
  founders <- t(matrix(founders, nrow = n))
  dimnames(founders) <- list(names(allele_freqs), NULL)
  founders
}

#' Simulate shared clones related by meiosis
#'
#' @details Simulates relatedness by a process [run_mcmc()]'s model does not
#'  assume, to check what it recovers from data it did not generate:
#'
#'  - An unrelated strain draws each locus from `allele_freqs`.
#'  - A cross takes two unrelated parent strains; each of its offspring
#'    takes each locus from either parent with probability 1/2, loci
#'    unlinked. Two siblings then match at a locus with probability 1/2
#'    beyond chance.
#'  - A clone is one strain carried exactly, with no mutation, by
#'    several hosts: each offspring of a cross is a clone, and
#'    `unrelated_clones` more are unrelated strains.
#'  - A host draws its COI from a zero-truncated Poisson. A carrier holds
#'    one clone; every other strain of every host is a fresh unrelated
#'    strain, so no host carries siblings.
#'
#'  The strains are then observed by [simulate_data()] through its
#'  `strains` argument, so errors, missingness and read counts are drawn
#'  as they are for its own strains.
#'
#' @export
#'
#' @param num_samples Number of samples (hosts).
#' @param allele_freqs Population allele frequencies: a named list with one
#'  named frequency vector per locus, as [simulate_data()] takes them.
#' @param coi_rate Rate of the zero-truncated Poisson for COI.
#' @param num_crosses Number of crosses. 0 gives clones of unrelated strains
#'  only.
#' @param offspring_per_cross Offspring of each cross, each a clone: one
#'  number for every cross, or one per cross.
#' @param unrelated_clones Number of clones whose strain is unrelated to
#'  every other strain.
#' @param clone_carriers The number of hosts carrying each clone, drawn
#'  uniformly between these two bounds (inclusive). A clone has at least
#'  two carriers, since a strain carried once is shared with no one.
#' @param ... Passed to [simulate_data()]: the observation arguments
#'  (`epsilon_pos`, `epsilon_neg`, `missingness`, `within_host_evenness`,
#'  and so on) and `sample_ids`.
#'
#' @return The [simulate_data()] list for the observed strains, with the
#'  truth: `sample_cois`; `sample_strains`, the strains each host carries
#'  (the clone first in a carrier); `sample_clone`, the clone each host
#'  carries (`NA` for none); `clone_founders`, an integer matrix with one
#'  row per locus and one column per clone holding the clone's strain;
#'  `clone_family`, each clone's cross, the clones of no cross numbered
#'  after the crosses, one family each; `cross_parents`, a list with each
#'  cross's two parent strains as a two-column matrix; and `strain_freqs`,
#'  the allele frequencies among the hosts' distinct strains, each clone
#'  counted once.
#'
#' @examples
#' freqs <- lapply(1:5, function(l) setNames(rep(0.25, 4), paste0("L", l, "_", 1:4)))
#' names(freqs) <- paste0("L", 1:5)
#' sim <- simulate_meiotic_data(
#'   num_samples = 30, allele_freqs = freqs, coi_rate = 1.5,
#'   num_crosses = 2, offspring_per_cross = 2, unrelated_clones = 1,
#'   epsilon_pos = 0.01, epsilon_neg = 0.1
#' )
#' table(sim$clone_family)
simulate_meiotic_data <- function(num_samples, allele_freqs, coi_rate,
                                  num_crosses = 4, offspring_per_cross = 3,
                                  unrelated_clones = 3,
                                  clone_carriers = c(2, 5), ...) {
  if (length(clone_carriers) != 2L || anyNA(clone_carriers) ||
      clone_carriers[[1]] < 2L || clone_carriers[[2]] < clone_carriers[[1]]) {
    stop("`clone_carriers` must be two bounds, the lower at least 2")
  }
  if (!length(offspring_per_cross) %in% c(1L, num_crosses)) {
    stop("`offspring_per_cross` must be one number or one per cross")
  }
  if (num_crosses < 0 || any(offspring_per_cross < 1) || unrelated_clones < 0) {
    stop("`num_crosses` and `unrelated_clones` must be at least 0 and ",
         "`offspring_per_cross` at least 1")
  }
  offspring_per_cross <- rep_len(offspring_per_cross, num_crosses)
  num_loci <- length(allele_freqs)
  sample_cois <- simulate_sample_coi(num_samples, coi_rate)

  cross_parents <- lapply(seq_len(num_crosses), function(c) {
    draw_founders(allele_freqs, 2L, founder_tilt = 1)
  })
  # Meiosis with unlinked loci: each locus from either parent, evenly.
  offspring <- Map(function(parents, size) {
    from_second <- matrix(runif(num_loci * size) < 0.5, nrow = num_loci)
    ifelse(from_second, parents[, 2], parents[, 1])
  }, cross_parents, offspring_per_cross)
  clone_strains <- do.call(cbind, c(
    offspring,
    if (unrelated_clones > 0) {
      list(draw_founders(allele_freqs, unrelated_clones, founder_tilt = 1))
    }
  ))
  num_clones <- sum(offspring_per_cross) + unrelated_clones
  if (num_clones > 0) {
    storage.mode(clone_strains) <- "integer"
    dimnames(clone_strains) <- list(names(allele_freqs), NULL)
  } else {
    clone_strains <- matrix(integer(), nrow = num_loci, ncol = 0,
                            dimnames = list(names(allele_freqs), NULL))
  }
  clone_family <- c(rep(seq_len(num_crosses), offspring_per_cross),
                    num_crosses + seq_len(unrelated_clones))

  carriers_per_clone <- clone_carriers[[1]] - 1L +
    sample.int(clone_carriers[[2]] - clone_carriers[[1]] + 1L, num_clones,
               replace = TRUE)
  if (sum(carriers_per_clone) > num_samples) {
    stop("the clones need more carriers than there are samples")
  }
  sample_clone <- rep(NA_integer_, num_samples)
  sample_clone[sample.int(num_samples, sum(carriers_per_clone))] <-
    rep(seq_len(num_clones), carriers_per_clone)

  sample_strains <- lapply(seq_len(num_samples), function(i) {
    held <- clone_strains[, sample_clone[i][!is.na(sample_clone[i])],
                          drop = FALSE]
    fresh <- sample_cois[[i]] - ncol(held)
    if (fresh == 0L) {
      return(unname(held))
    }
    unname(cbind(held, draw_founders(allele_freqs, fresh, founder_tilt = 1)))
  })

  # The distinct strains: every host's strains, a clone's only in its
  # first carrier.
  first_carrier <- !is.na(sample_clone) & !duplicated(sample_clone)
  distinct <- do.call(cbind, lapply(seq_len(num_samples), function(i) {
    s <- sample_strains[[i]]
    if (is.na(sample_clone[i]) || first_carrier[i]) s else s[, -1L, drop = FALSE]
  }))
  strain_freqs <- lapply(seq_len(num_loci), function(l) {
    counts <- tabulate(distinct[l, ], length(allele_freqs[[l]]))
    stats::setNames(counts / sum(counts), names(allele_freqs[[l]]))
  })
  names(strain_freqs) <- names(allele_freqs)

  sim <- simulate_data(num_samples = num_samples, allele_freqs = allele_freqs,
                       strains = sample_strains, ...)
  sim$sample_strains <- sample_strains
  sim$sample_clone <- sample_clone
  sim$clone_founders <- clone_strains
  sim$clone_family <- clone_family
  sim$family_founders <- NULL
  sim$cross_parents <- cross_parents
  sim$strain_freqs <- strain_freqs
  sim
}

#' Combine independently simulated sample groups
#'
#' @details Stacks two or more [simulate_data()] results into one list
#'  [run_mcmc()] accepts. Loci must match. Sample IDs must be unique.
#'  Use this to give populations different evenness, COI, or frequency
#'  tables, then fit them together. `group` records which argument each
#'  sample came from, as an integer in argument order, and is also
#'  attached to `pipeline` when counts were simulated. Shared clones are
#'  kept: `sample_clone`, `sample_second_clone` and the columns of
#'  `clone_founders` are renumbered
#'  so that each dataset's clones follow the previous datasets' clones.
#'  Clone families are kept the same way, renumbering `clone_family` and
#'  the columns of `family_founders`.
#'
#' @export
#'
#' @param ... One or more results of [simulate_data()]. Names are ignored
#'  for grouping; the first argument is group 1.
#'
#' @return A [simulate_data()] list with the samples concatenated. Per-group
#'  `allele_freqs` are stored as a list with one table per argument.
#'
#' @examples
#' freqs <- simulate_f_model_freqs(
#'   num_loci = 3, num_alleles = 4, drift = 0.1, num_populations = 2
#' )
#' a <- simulate_data(
#'   coi_rate = 1.5, num_samples = 4,
#'   epsilon_pos = 0.01, epsilon_neg = 0.1,
#'   allele_freqs = freqs[[1]],
#'   sample_ids = paste0("A", 1:4)
#' )
#' b <- simulate_data(
#'   coi_rate = 3, num_samples = 4,
#'   epsilon_pos = 0.01, epsilon_neg = 0.1,
#'   allele_freqs = freqs[[2]],
#'   sample_ids = paste0("B", 1:4)
#' )
#' ab <- combine_simulated_data(a, b)
#' length(ab$sample_ids)
combine_simulated_data <- function(...) {
  sims <- list(...)
  if (length(sims) < 2L) {
    stop("`combine_simulated_data()` needs at least two simulated datasets")
  }
  if (any(vapply(sims, function(s) is.null(s$data) || is.null(s$sample_ids),
                 logical(1)))) {
    stop("every argument must be a result of `simulate_data()`")
  }

  loci <- sims[[1]]$loci
  if (any(vapply(sims, function(s) !identical(s$loci, loci), logical(1)))) {
    stop("every dataset must have the same loci in the same order")
  }

  ids <- unlist(lapply(sims, `[[`, "sample_ids"), use.names = FALSE)
  if (anyDuplicated(ids)) {
    stop("sample IDs must be unique across the datasets being combined")
  }

  has_counts <- vapply(sims, function(s) !is.null(s$read_counts), logical(1))
  if (any(has_counts) && !all(has_counts)) {
    stop("either every dataset has read counts, or none does")
  }

  concat_locus <- function(field) {
    if (any(vapply(sims, function(s) is.null(s[[field]]), logical(1)))) {
      return(NULL)
    }
    out <- lapply(seq_along(loci), function(l) {
      do.call(c, lapply(sims, function(s) s[[field]][[l]]))
    })
    names(out) <- loci
    out
  }
  cbind_field <- function(field) {
    if (any(vapply(sims, function(s) is.null(s[[field]]), logical(1)))) {
      return(NULL)
    }
    do.call(cbind, lapply(sims, `[[`, field))
  }
  concat_vec <- function(field) {
    if (any(vapply(sims, function(s) is.null(s[[field]]), logical(1)))) {
      return(NULL)
    }
    unlist(lapply(sims, `[[`, field), use.names = FALSE)
  }

  group <- unlist(lapply(seq_along(sims), function(k) {
    rep(k, length(sims[[k]]$sample_ids))
  }), use.names = FALSE)

  pipeline <- NULL
  if (all(vapply(sims, function(s) !is.null(s$pipeline), logical(1)))) {
    pipeline <- do.call(rbind, lapply(seq_along(sims), function(k) {
      p <- sims[[k]]$pipeline
      p$group <- rep(k, nrow(p))
      p
    }))
    rownames(pipeline) <- NULL
  }

  res <- list(
    data = concat_locus("data"),
    sample_ids = ids,
    loci = loci,
    is_missing = cbind_field("is_missing"),
    allele_freqs = lapply(sims, `[[`, "allele_freqs"),
    sample_cois = concat_vec("sample_cois"),
    sample_relatedness = concat_vec("sample_relatedness"),
    sample_co_transmitting = concat_vec("sample_co_transmitting"),
    true_genotypes = concat_locus("true_genotypes"),
    group = group
  )
  # Each dataset numbers its shared clones from 1, so offset them by the
  # clones of the datasets before it.
  if (all(vapply(sims, function(s) !is.null(s$clone_founders), logical(1)))) {
    offsets <- cumsum(c(0L, vapply(sims, function(s) ncol(s$clone_founders),
                                   integer(1))))
    renumber <- function(field) {
      unlist(lapply(seq_along(sims), function(k) {
        sims[[k]][[field]] + offsets[k]
      }), use.names = FALSE)
    }
    res$sample_clone <- renumber("sample_clone")
    res$sample_second_clone <- renumber("sample_second_clone")
    res$clone_founders <- do.call(cbind, lapply(sims, `[[`, "clone_founders"))
    dimnames(res$clone_founders) <- list(loci, NULL)
  }
  # Clone families likewise, offset by the families before them.
  if (all(vapply(sims, function(s) !is.null(s$family_founders), logical(1)))) {
    family_offsets <- cumsum(c(0L, vapply(sims, function(s) {
      ncol(s$family_founders)
    }, integer(1))))
    res$clone_family <- unlist(lapply(seq_along(sims), function(k) {
      sims[[k]]$clone_family + family_offsets[k]
    }), use.names = FALSE)
    res$family_founders <- do.call(cbind, lapply(sims, `[[`, "family_founders"))
    dimnames(res$family_founders) <- list(loci, NULL)
  }
  if (all(has_counts)) {
    floors <- lapply(sims, `[[`, "detection_floor")
    if (length(unique(lapply(floors, function(f) f$min_fraction))) > 1L) {
      stop("`detection_floor` must be the same on every dataset")
    }
    res$read_counts <- concat_locus("read_counts")
    res$depth <- cbind_field("depth")
    res$detection_floor <- floors[[1]]
    res$sample_evenness <- concat_vec("sample_evenness")
  }
  res$pipeline <- pipeline
  res
}

#' Add read counts to simulated data
#'
#' @details Runs the assay forward from the genotypes `simulate_data()`
#'  already produced: a host\'s strains sit in the sample at proportions
#'  Dirichlet(kappa_i), spurious alleles at a small fraction of that,
#'  reads are drawn multinomially at the locus\'s depth, and any allele
#'  under `detection_floor` of the locus\'s reads, or under
#'  `detection_reads` expected reads, is dropped. The fraction cut is the
#'  upstream false-positive filter; the read cut is the assay. The
#'  presence/absence `data` is rebuilt from what survives, so it agrees
#'  with the counts.
#'
#'  The order matters and is the assay\'s: the false negatives and
#'  positives of `simulate_data()` happen first, in the sample, and the
#'  floor happens last, in the analysis. An allele lost to the floor is
#'  therefore one the host really carried, which is the thing a read-count
#'  model can recognise and a presence/absence model cannot.
#'
#' @param sim Output of [simulate_data()]
#' @param within_host_evenness Dirichlet concentration on the within-host
#'  strain proportions: one number, or one per sample. Small is an uneven
#'  host whose minor strains fall under the floor.
#' @param read_depth Depth per sample and locus: one number, or a pair
#'  giving the bounds of a uniform draw.
#' @param detection_floor Fraction of a locus\'s reads below which an
#'  allele is dropped (pipeline false-positive filter).
#' @param detection_reads Assay detection threshold in expected reads.
#'  Stacked with `detection_floor`; `0` leaves only the fraction filter.
#' @param epsilon_pos The false-positive rate the genotypes were drawn
#'  with, which sets how small a spurious allele\'s read fraction is.
#'
#' @return `sim` with `read_counts`, `depth`, `detection_floor`,
#'  `sample_evenness`, and `pipeline` added, and `data` and `is_missing`
#'  rebuilt. `pipeline` has one row per called allele before the filter,
#'  with `copies`, `pre_frac`, `pre_reads`, `depth_pre`, `tau`, and `kept`.
#'
#' @importFrom stats rgamma rmultinom runif
#' @noRd
simulate_read_counts <- function(sim, within_host_evenness, read_depth,
                                 detection_floor, detection_reads,
                                 epsilon_pos) {
  num_samples <- length(sim$sample_ids)
  num_loci <- length(sim$loci)
  kappa <- rep_len(as.numeric(within_host_evenness), num_samples)
  depth_range <- rep_len(as.numeric(read_depth), 2)

  read_counts <- vector("list", num_loci)
  depth <- matrix(0, nrow = num_loci, ncol = num_samples)
  records <- vector("list", num_loci * num_samples)
  nrec <- 0L
  for (l in seq_len(num_loci)) {
    n_alleles <- length(sim$data[[l]][[1]])
    # Spurious alleles get a small share of the same concentration, which
    # is what makes a low-fraction call ambiguous rather than impossible.
    rho <- max(epsilon_pos / n_alleles, 1e-4)
    locus <- vector("list", num_samples)
    for (i in seq_len(num_samples)) {
      called <- sim$data[[l]][[i]] == 1
      y <- numeric(n_alleles)
      if (any(called)) {
        # `true_genotypes` counts how many of the host's strains carry
        # each allele. Strain proportions are Dirichlet(kappa) over the
        # strains, so by Dirichlet aggregation an allele carried by c of
        # them has concentration kappa * c: two strains sharing an allele
        # make it twice the size, which is what the reads show. A called
        # allele no strain carries is spurious and gets a sliver.
        carried <- sim$true_genotypes[[l]][[i]]
        alpha <- ifelse(carried > 0, kappa[i] * carried, kappa[i] * rho)[called]
        props <- rgamma(length(alpha), alpha)
        props <- if (sum(props) > 0) {
          props / sum(props)
        } else {
          rep(1, length(alpha)) / length(alpha)
        }
        d <- round(runif(1, depth_range[1], depth_range[2]))
        drawn <- as.vector(stats::rmultinom(1, d, props))
        # Two floors, the pipeline's fraction (false-positive control)
        # and the assay's expected-read threshold. A locus that loses
        # everything is a locus the assay failed at.
        tau <- detection_floor
        if (d > 0 && detection_reads > 0) {
          tau <- max(tau, (detection_reads - 0.5) / d)
        }
        idx <- which(called)
        nrec <- nrec + 1L
        records[[nrec]] <- data.frame(
          sample_id = rep(sim$sample_ids[i], length(idx)),
          locus = rep(sim$loci[l], length(idx)),
          allele = idx,
          copies = carried[idx],
          pre_frac = drawn / d,
          pre_reads = drawn,
          depth_pre = d,
          tau = tau,
          kept = drawn / d >= tau,
          stringsAsFactors = FALSE
        )
        drawn[drawn / d < tau] <- 0
        y[called] <- drawn
      }
      locus[[i]] <- y
      depth[l, i] <- sum(y)
      sim$data[[l]][[i]] <- as.integer(y > 0)
    }
    read_counts[[l]] <- locus
  }

  sim$read_counts <- read_counts
  sim$depth <- depth
  sim$sample_evenness <- kappa
  sim$detection_floor <- list(
    min_reads = 1, min_fraction = detection_floor, min_depth = 0
  )
  sim$is_missing <- sim$is_missing | (depth == 0)
  sim$pipeline <- if (nrec > 0) {
    do.call(rbind, records[seq_len(nrec)])
  } else {
    data.frame(
      sample_id = character(),
      locus = character(),
      allele = integer(),
      copies = numeric(),
      pre_frac = numeric(),
      pre_reads = numeric(),
      depth_pre = numeric(),
      tau = numeric(),
      kept = logical(),
      stringsAsFactors = FALSE
    )
  }
  rownames(sim$pipeline) <- NULL
  sim
}
