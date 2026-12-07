#' Calculate the medoid of the posterior distribution of allele frequencies
#'
#' @details Returns the recorded draw with the smallest summed Euclidean
#' distance to all other draws: a geometric median restricted to the draws.
#'
#' @import purrr
#' @importFrom stats dist
#'
#' @export
#'
#' @param mcmc_results Result of calling run_mcmc()
#'
#' @param merge_chains boolean indicating that all chain results should be merged
#'
#' @return If `merge_chains` is `TRUE`, a named list with one numeric vector of
#'  allele frequencies per locus. Otherwise a list with one such list per chain.
#'  When the run has more than one population, a list with one such result per
#'  population.
#'
#' @examples
#' med_freqs <- calculate_med_allele_freqs(mcmc_results)
#' med_freqs[[1]]
calculate_med_allele_freqs <- function(mcmc_results, merge_chains = TRUE) {
  by_population(mcmc_results, function(sub) {
    calculate_med_allele_freqs_impl(sub, merge_chains = merge_chains)
  })
}

# Apply `fn` to `mcmc_results` once per population, with each chain's
# `allele_freqs` replaced by that population's list[locus][step]. With one
# population the result is returned as is. With several, data frames are
# row-bound with a `population` column; anything else comes back as a list
# with one entry per population.
by_population <- function(mcmc_results, fn) {
  mcmc_results <- ensure_relabeled(mcmc_results)
  mcmc_results <- fit_view(mcmc_results, "allele_freqs")
  pops <- lapply(mcmc_results$chains, `[[`, "allele_freqs")
  num_populations <- length(pops[[1]])
  res <- lapply(seq_len(num_populations), function(k) {
    sub <- mcmc_results
    sub$chains <- lapply(seq_along(mcmc_results$chains), function(i) {
      chain <- mcmc_results$chains[[i]]
      chain$allele_freqs <- pops[[i]][[k]]
      chain
    })
    out <- fn(sub)
    if (num_populations > 1 && is.data.frame(out)) {
      out$population <- k
    }
    out
  })
  if (num_populations == 1) {
    return(res[[1]])
  }
  if (all(vapply(res, is.data.frame, logical(1)))) {
    return(do.call(rbind, res))
  }
  res
}

# The draw with the smallest summed distance to the others, one draw per
# row of the distance matrix.
medoid_draw <- function(draws) {
  d <- as.matrix(dist(do.call(rbind, draws)))
  draws[[which.min(rowSums(d))]]
}

calculate_med_allele_freqs_impl <- function(mcmc_results, merge_chains = TRUE) {
  if (merge_chains) {
    chains <- mcmc_results$chains
    post_af <- purrr::transpose(purrr::map(chains, ~ .x$allele_freqs))
    medians <- purrr::map(post_af, function(loc) medoid_draw(purrr::flatten(loc)))
    names(medians) <- mcmc_results$args$data$loci
  } else {
    chains <- mcmc_results$chains
    medians <- lapply(chains, function(chain) {
      post_af <- chain$allele_freqs
      res <- purrr::map(post_af, medoid_draw)
      names(res) <- mcmc_results$args$data$loci
      return(res)
    })
  }
  return(medians)
}


#' Calculate naive COI offset
#'
#' @details Naive COI with an offset: the `offset`-th highest number of
#'  alleles called at any locus, at least 1. A data summary, not an estimate.
#'
#' @export
#'
#' @param data List of lists of numeric vectors, where each list
#' element is a collection of observations across samples at a
#' single genetic locus.
#' @param offset Numeric offset -- n'th highest number of observed alleles
#'
#' @return Numeric vector with one naive COI per sample.
#'
#' @examples
#' calculate_naive_coi_offset(simulated_data$data, offset = 2)
calculate_naive_coi_offset <- function(data, offset) {
  num_alleles_by_locus <- lapply(data, function(locus) {
    lapply(locus, sum)
  })
  num_alleles_by_sample <- list()
  for (i in 1:length(num_alleles_by_locus)) {
    for (j in 1:length(num_alleles_by_locus[[i]])) {
      if (i == 1) {
        num_alleles_by_sample[[j]] <- list()
      }
      num_alleles_by_sample[[j]][[i]] <- num_alleles_by_locus[[i]][[j]]
    }
  }
  sapply(num_alleles_by_sample, function(sample) {
    max(1, sort(unlist(sample), decreasing = T)[offset])
  })
}

#' Calculate naive COI
#'
#' @details Naive COI: the highest number of alleles called at any locus. A
#' data summary, not an estimate.
#'
#' @export
#'
#' @param data List of lists of numeric vectors, where each list
#' element is a collection of observations across samples at a
#' single genetic locus.
#'
#' @return Numeric vector with one naive COI per sample.
#'
#' @examples
#' calculate_naive_coi(simulated_data$data)
calculate_naive_coi <- function(data) {
  num_alleles_by_locus <- lapply(data, function(locus) {
    lapply(locus, sum)
  })
  num_alleles_by_sample <- list()
  for (i in 1:length(num_alleles_by_locus)) {
    for (j in 1:length(num_alleles_by_locus[[i]])) {
      if (i == 1) {
        num_alleles_by_sample[[j]] <- list()
      }
      num_alleles_by_sample[[j]][[i]] <- num_alleles_by_locus[[i]][[j]]
    }
  }
  sapply(num_alleles_by_sample, function(sample) {
    max(unlist(sample))
  })
}

#' Calculate naive allele frequencies
#'
#' @details Estimate naive allele frequencies from the empirical distribution
#'  of alleles
#'
#' @import purrr
#'
#' @export
#'
#' @param data List of lists of numeric vectors, where each list element
#' is a collection of observations across samples at a single genetic locus
#'
#' @return List with one numeric vector of allele frequencies per locus.
#'
#' @examples
#' naive_freqs <- calculate_naive_allele_frequencies(simulated_data$data)
#' naive_freqs[[1]]
calculate_naive_allele_frequencies <- function(data) {
  allele_freqs <- lapply(data, function(locus) {
    allele_counts <- purrr::reduce(locus, function(f1, f2) f1 + f2)
    return(allele_counts / sum(allele_counts))
  })
}

#' Calculate the expected heterozygosity from allele frequencies
#'
#' @export
#'
#' @param allele_freqs Simplex of allele frequencies
#'
#' @return Numeric scalar, the expected heterozygosity `1 - sum(p^2)`.
#'
#' @examples
#' calculate_he(c(0.5, 0.3, 0.2))
calculate_he <- function(allele_freqs) {
  if (any(is.na(allele_freqs))) {
    allele_freqs <- replace(allele_freqs, which(is.na(allele_freqs)), 0)
    warning("NA values detected in allele frequency vector.This may indicate a problem with the MCMC chain or there are loci with no diversity. NA values will be replaced with 0.")
  }
  return(1 - sum(allele_freqs**2))
}

#' Summarize COI
#'
#' @details Summarize complexity of infection results from MCMC. Returns
#'  a dataframe that contains summaries of the posterior
#'  distribution of COI for each biological sample, as well as naive
#'  estimates of COI.
#'
#' @importFrom stats quantile
#'
#' @export
#'
#' @param mcmc_results Result of calling run_mcmc
#' @param lower_quantile The lower quantile of the posterior
#'  distribution to return
#' @param upper_quantile The upper quantile of the posterior
#'  distribution to return
#' @param naive_offset Offset used in calculate_naive_coi_offset
#' @param merge_chains boolean indicating that all chain results should be merged
#'
#' @return Data frame with one row per sample (per chain if `merge_chains` is
#'  `FALSE`) giving posterior quantiles and mean of COI, and naive estimates.
#'  Under co-transmission, `post_coi_*` summarise the inoculation count \eqn{J},
#'  not the strain count \eqn{J+B}; [summarize_fit()] labels it `inoculations`.
#'
#' @examples
#' coi_summary <- summarize_coi(mcmc_results)
#' head(coi_summary)
summarize_coi <- function(mcmc_results, lower_quantile = .025,
                          upper_quantile = .975, naive_offset = 2, merge_chains = TRUE) {
  fit_model(mcmc_results)
  if (use_store_sql(mcmc_results)) {
    return(sql_summarize_coi(mcmc_results, lower_quantile, upper_quantile,
                             naive_offset, merge_chains))
  }
  mcmc_results <- fit_view(mcmc_results, "coi")
  naive_coi <- calculate_naive_coi(mcmc_results$args$data$data)
  offset_naive_coi <- calculate_naive_coi_offset(
    mcmc_results$args$data$data, naive_offset
  )
  out <- summarize_sample_draws(mcmc_results, "coi", function(chain, s) chain$coi[[s]],
                                lower_quantile, upper_quantile, merge_chains)
  out$naive_coi <- rep(naive_coi, length.out = nrow(out))
  out$offset_naive_coi <- rep(offset_naive_coi, length.out = nrow(out))
  if (!merge_chains) {
    out <- out[c(setdiff(names(out), "chain"), "chain")]
  }
  out
}

#' Summarize the false-negative rate
#'
#' @details Summarize epsilon negative results from MCMC. Returns
#'  a dataframe that contains summaries of the posterior
#'  distribution of epsilon negative for each biological sample.
#'
#' @importFrom stats quantile
#'
#' @export
#'
#' @param mcmc_results Result of calling run_mcmc()
#' @param lower_quantile The lower quantile of the posterior
#'  distribution to return
#' @param upper_quantile The upper quantile of the posterior
#'  distribution to return
#' @param merge_chains boolean indicating that all chain results should be merged
#'
#' @return Data frame with one row per sample (per chain if `merge_chains` is
#'  `FALSE`) giving posterior quantiles and mean of the false negative rate.
#'
#' @examples
#' eps_neg_summary <- summarize_epsilon_neg(mcmc_results)
#' head(eps_neg_summary)
summarize_epsilon_neg <- function(mcmc_results, lower_quantile = .025, upper_quantile = .975, merge_chains = TRUE) {
  fit_model(mcmc_results)
  if (use_store_sql(mcmc_results)) {
    return(sql_summarize_epsilon_neg(mcmc_results, lower_quantile,
                                     upper_quantile, merge_chains))
  }
  mcmc_results <- fit_view(mcmc_results, "eps_neg")
  summarize_sample_draws(mcmc_results, "eps_neg", function(chain, s) chain$eps_neg[[s]],
                         lower_quantile, upper_quantile, merge_chains)
}

#' Summarize the false-positive rate
#'
#' @details Summarize epsilon positive results from MCMC. Returns
#'  a dataframe that contains summaries of the posterior
#'  distribution of epsilon positive for each biological sample.
#'
#' @importFrom stats quantile
#' @export
#'
#' @param mcmc_results Result of calling run_mcmc()
#' @param lower_quantile The lower quantile of the posterior
#'  distribution to return
#' @param upper_quantile The upper quantile of the posterior
#'  distribution to return
#' @param merge_chains boolean indicating that all chain results should be merged
#'
#' @return Data frame with one row per sample (per chain if `merge_chains` is
#'  `FALSE`) giving posterior quantiles and mean of the false positive rate.
#'
#' @examples
#' eps_pos_summary <- summarize_epsilon_pos(mcmc_results)
#' head(eps_pos_summary)
summarize_epsilon_pos <- function(mcmc_results, lower_quantile = .025, upper_quantile = .975, merge_chains = TRUE) {
  fit_model(mcmc_results)
  if (use_store_sql(mcmc_results)) {
    return(sql_summarize_epsilon_pos(mcmc_results, lower_quantile,
                                     upper_quantile, merge_chains))
  }
  mcmc_results <- fit_view(mcmc_results, "eps_pos")
  summarize_sample_draws(mcmc_results, "eps_pos", function(chain, s) chain$eps_pos[[s]],
                         lower_quantile, upper_quantile, merge_chains)
}

#' Summarize Function of Allele Frequencies
#'
#' @details General function to summarize the posterior distribution of
#' functions of the sampled allele frequencies
#'
#' @importFrom stats quantile
#'
#' @export
#'
#' @param mcmc_results Result of calling run_mcmc()
#' @param fn Function that takes as input a simplex to apply to each
#'  allele frequency vector
#' @param lower_quantile The lower quantile of the posterior distribution
#'  to return
#' @param upper_quantile The upper quantile of the posterior distribution
#'  to return
#' @param merge_chains boolean indicating that all chain results should be merged
#'
#' @return Data frame with one row per locus (per chain if `merge_chains` is
#'  `FALSE`) giving posterior quantiles and mean of `fn` applied to the sampled
#'  allele frequencies. Runs with more than one population add a `population`
#'  column and one block of rows per population.
#'
#' @examples
#' # Posterior summary of the major allele frequency at each locus
#' major_allele <- summarize_allele_freq_fn(mcmc_results, fn = max)
#' head(major_allele)
summarize_allele_freq_fn <- function(mcmc_results, fn,
                                     lower_quantile = .025,
                                     upper_quantile = .975, merge_chains = TRUE) {
  by_population(mcmc_results, function(sub) {
    summarize_allele_freq_fn_impl(
      sub, fn,
      lower_quantile = lower_quantile,
      upper_quantile = upper_quantile,
      merge_chains = merge_chains
    )
  })
}

summarize_allele_freq_fn_impl <- function(mcmc_results, fn,
                                          lower_quantile = .025,
                                          upper_quantile = .975, merge_chains = TRUE) {
  summarize_locus_draws(
    mcmc_results, "stat",
    function(chain, l) vapply(chain$allele_freqs[[l]], fn, numeric(1)),
    lower_quantile, upper_quantile, merge_chains
  )
}

#' Summarize locus heterozygosity
#'
#' @details Summarize locus heterozygosity from the posterior distribution
#'  of sampled allele frequencies.
#'
#' @export
#'
#' @param mcmc_results Result of calling run_mcmc()
#' @param lower_quantile The lower quantile of the posterior distribution
#'  to return
#' @param upper_quantile The upper quantile of the posterior distribution
#' to return
#' @param merge_chains Merge the results of multiple chains into a single
#' summary
#'
#' @return Data frame with one row per locus (per chain if `merge_chains` is
#'  `FALSE`) giving posterior quantiles and mean of expected heterozygosity.
#'
#' @examples
#' he_summary <- summarize_he(mcmc_results)
#' head(he_summary)
summarize_he <- function(mcmc_results,
                         lower_quantile = .025,
                         upper_quantile = .975, merge_chains = TRUE) {
  fit_model(mcmc_results)
  if (use_store_sql(mcmc_results)) {
    return(sql_summarize_he(mcmc_results, lower_quantile, upper_quantile,
                            merge_chains))
  }
  res <- summarize_allele_freq_fn(
    mcmc_results,
    fn = calculate_he,
    lower_quantile = lower_quantile,
    upper_quantile = upper_quantile,
    merge_chains = merge_chains
  )
  return(res)
}

names_or_idxs <- function(vec) {
  if (is.null(names(vec))) {
    return(sapply(seq(1, length(vec)), as.character))
  } else {
    return(names(vec))
  }
}


#' Summarize allele frequencies
#'
#' @details Summarize individual allele frequencies from the posterior
#'  distribution of sampled allele frequencies
#'
#' @importFrom stats quantile
#' @import purrr
#'
#' @export
#'
#' @param mcmc_results Result of calling run_mcmc()
#' @param lower_quantile The lower quantile of the posterior distribution
#'  to return
#' @param upper_quantile The upper quantile of the posterior distribution
#' to return
#' @param merge_chains boolean indicating that all chain results should be merged
#'
#' @return Data frame with one row per allele (per chain if `merge_chains` is
#'  `FALSE`) giving posterior quantiles and mean of its frequency, along with
#'  `locus` and `allele` identifiers. Runs with more than one population add a
#'  `population` column and one block of rows per population.
#'
#' @examples
#' allele_freq_summary <- summarize_allele_freqs(mcmc_results)
#' head(allele_freq_summary)
summarize_allele_freqs <- function(mcmc_results,
                                   lower_quantile = .025,
                                   upper_quantile = .975,
                                   merge_chains = TRUE) {
  fit_model(mcmc_results)
  if (use_store_sql(mcmc_results)) {
    return(sql_summarize_allele_freqs(mcmc_results, lower_quantile,
                                      upper_quantile, merge_chains))
  }
  by_population(mcmc_results, function(sub) {
    summarize_allele_freqs_impl(
      sub,
      lower_quantile = lower_quantile,
      upper_quantile = upper_quantile,
      merge_chains = merge_chains
    )
  })
}

summarize_allele_freqs_impl <- function(mcmc_results,
                                        lower_quantile = .025,
                                        upper_quantile = .975,
                                        merge_chains = TRUE) {
  data <- mcmc_results$args$data
  locus_alleles <- do.call(rbind, lapply(seq_along(data$data), function(l) {
    data.frame(locus = data$loci[l], allele = names_or_idxs(data$data[[l]][[1]]))
  }))
  if (anyNA(unlist(lapply(mcmc_results$chains, `[[`, "allele_freqs")))) {
    warning("NA values detected in allele frequency matrix. This may indicate a ",
            "problem with the MCMC chain or there are loci with no diversity. ",
            "NA values will be replaced with 0.")
  }
  per_chain(mcmc_results, function(chains) {
    draws <- unlist(lapply(seq_along(data$loci), function(l) {
      # [allele x step] for one locus, steps of every chain side by side.
      freqs <- do.call(cbind, lapply(chains, function(chain) {
        matrix(unlist(chain$allele_freqs[[l]]), ncol = length(chain$allele_freqs[[l]]))
      }))
      freqs[is.na(freqs)] <- 0
      lapply(seq_len(nrow(freqs)), function(a) freqs[a, ])
    }), recursive = FALSE)
    cbind(summarize_draws(draws, "allele_freqs", lower_quantile, upper_quantile),
          locus_alleles)
  }, merge_chains)
}



#' Summarize relatedness
#'
#' @details Summarize relatedness results from MCMC. Returns
#'  a dataframe that contains summaries of the posterior
#'  distribution of relatedness for each biological sample.
#'
#' @importFrom stats quantile
#' @export
#'
#' @param mcmc_results Result of calling run_mcmc()
#' @param lower_quantile The lower quantile of the posterior
#'  distribution to return
#' @param upper_quantile The upper quantile of the posterior
#'  distribution to return
#' @param merge_chains boolean indicating that all chain results should be merged
#'
#' @return Data frame with one row per sample (per chain if `merge_chains` is
#'  `FALSE`) giving posterior quantiles and mean of within-host relatedness,
#'  computed over draws where COI is greater than 1.
#'
#' @examples
#' relatedness_summary <- summarize_relatedness(mcmc_results)
#' head(relatedness_summary)
summarize_relatedness <- function(mcmc_results, lower_quantile = .025, upper_quantile = .975, merge_chains = TRUE) {
  model <- fit_model(mcmc_results)
  if (use_store_sql(mcmc_results)) {
    return(sql_summarize_relatedness(mcmc_results, model, lower_quantile,
                                     upper_quantile, merge_chains))
  }
  mcmc_results <- fit_view(mcmc_results, relatedness_fields(model))
  summarize_sample_draws(
    mcmc_results, "relatedness",
    function(chain, s) multi_strain_relatedness(chain, s, model),
    lower_quantile, upper_quantile, merge_chains
  )
}

# Chain fields read by multi_strain_relatedness().
relatedness_fields <- function(model) {
  c("coi", "relatedness",
    if (model$within_host == "co_transmission") "co_transmitting",
    if (isTRUE(model$clone_sharing)) "carried_clones")
}

# Chain fields read by sample_effective_coi(), and COI. A run store holds each
# sweep's effective COI, written when the Window committed, so a view of one
# reads that column (the store-only field `effective_coi`) rather than the
# draws it came from: under clone sharing those include the carried clones,
# which check_fit() streams instead of loading.
effective_coi_fields <- function(model, x = NULL) {
  if (inherits(x, "moire_store")) {
    return(c("coi", "effective_coi"))
  }
  if (model$within_host == "co_transmission") {
    c("coi", "co_transmitting", "co_transmission_duplication")
  } else {
    c("coi", "relatedness", if (isTRUE(model$clone_sharing)) "carried_clones")
  }
}

# The fewest lineages each draw of a sample has at a locus: one, or one per
# shared clone it carries, each clone's strain being a lineage of its own
# (ADR-0014, amended 2026-11-29). One where the fit has no clone sharing. A
# clone-sharing chain must hold its carried clones (load them with
# effective_coi_fields()): without them the base would read as one and the
# summary would be wrong without notice.
lineage_base <- function(chain, sample, model) {
  m <- chain$coi[[sample]]
  if (!isTRUE(model$clone_sharing)) {
    return(rep(1, length(m)))
  }
  if (is.null(chain$carried_clones)) {
    stop("a clone-sharing chain needs `carried_clones` to place each ",
         "sample's lineage base", call. = FALSE)
  }
  pmax(1, lengths(chain$carried_clones[[sample]]))
}

# A sample's relatedness draws, NA where it had one strain and relatedness is
# undefined. With clone sharing, the chain's relatedness is the chance that
# a strain other than a clone adds no lineage; a sample's relatedness is the
# same quantity over all its strains, 1 - (e - 1) / (m - 1), which a clone's
# strain (always a lineage of its own) pulls down. The two agree for a
# sample carrying at most one clone.
multi_strain_relatedness <- function(chain, sample, model) {
  rel <- chain$relatedness[[sample]]
  if (model$within_host == "related_strains" && isTRUE(model$clone_sharing)) {
    m <- chain$coi[[sample]]
    base <- lineage_base(chain, sample, model)
    several <- m > 1
    rel[several] <- (m[several] - base[several]) * rel[several] / (m[several] - 1)
  }
  rel[strain_count(chain, sample, model) <= 1] <- NA
  rel
}


# Effective COI draws for one sample. Under co-transmission, coi holds J and
# relatedness is the implied value for the strain count J + B, so the
# relatedness formula would use the wrong count. The lineage-count mean is
# J + B * psi.
sample_effective_coi <- function(chain, sample, model) {
  if (!is.null(chain$effective_coi)) {
    return(chain$effective_coi[[sample]])
  }
  m <- chain$coi[[sample]]
  if (model$within_host != "co_transmission") {
    base <- lineage_base(chain, sample, model)
    return(base + (m - base) * (1 - chain$relatedness[[sample]]))
  }
  m + chain$co_transmitting[[sample]] * chain$co_transmission_duplication
}

#' Summarize effective COI
#'
#' @details Summarize effective COI from MCMC. Returns
#'  a dataframe that contains summaries of the posterior
#'  distribution of effective COI for each biological sample.
#'
#' @importFrom stats quantile
#' @import purrr
#'
#' @export
#'
#' @param mcmc_results Result of calling run_mcmc()
#' @param lower_quantile The lower quantile of the posterior
#'  distribution to return
#' @param upper_quantile The upper quantile of the posterior
#'  distribution to return
#' @param merge_chains boolean indicating that all chain results should be merged
#'
#' @return Data frame with one row per sample (per chain if `merge_chains` is
#'  `FALSE`) giving posterior quantiles and mean of effective COI. With
#'  relatedness this is `(1 - relatedness) * (COI - 1) + 1`. Under
#'  co-transmission it is \eqn{J + B\psi}, the mean of the lineage-count law.
#'
#' @examples
#' effective_coi_summary <- summarize_effective_coi(mcmc_results)
#' head(effective_coi_summary)
summarize_effective_coi <- function(mcmc_results, lower_quantile = .025, upper_quantile = .975, merge_chains = TRUE) {
  model <- fit_model(mcmc_results)
  if (use_store_sql(mcmc_results)) {
    return(sql_summarize_effective_coi(mcmc_results, lower_quantile,
                                       upper_quantile, merge_chains))
  }
  mcmc_results <- fit_view(mcmc_results, effective_coi_fields(model, mcmc_results))
  summarize_sample_draws(
    mcmc_results, "effective_coi",
    function(chain, s) sample_effective_coi(chain, s, model),
    lower_quantile, upper_quantile, merge_chains
  )
}


#' Summarize recovered mass and detected richness
#'
#' @details Total COI is not identified: further lineages can sit under the
#'  reporting floor. These two posterior functionals are. At each recorded
#'  step they treat the sample's lineages as
#'  \eqn{\mathrm{Dirichlet}(\kappa_i)} components and average over observed
#'  loci, where \eqn{\tau} is the more demanding of the pipeline fraction
#'  and \eqn{(T - 0.5)/D} at that locus's depth.
#'
#'  **Recovered mass** is the expected fraction of that simplex above
#'  \eqn{\tau}, \eqn{1 - I_\tau(\kappa_i+1,\;\kappa_i(n-1))}. **Detected
#'  richness** is the expected number of lineages above \eqn{\tau},
#'  \eqn{n\,(1 - I_\tau(\kappa_i,\;\kappa_i(n-1)))}. A monoclonal sample
#'  contributes 1 and 1. Under `co_transmission = TRUE`, \eqn{n} is the
#'  strain count \eqn{J + B}, not the inoculation count `coi`.
#'
#'  Only defined for the count observation model. This is a derived
#'  summary of \eqn{(\kappa_i, n, D)}, not a new sampling coordinate, and it
#'  uses lineage proportions rather than the unphased allelic simplex the
#'  likelihood uses at a locus.
#'
#' @inheritParams summarize_effective_coi
#'
#' @return Data frame with one row per sample (per chain if `merge_chains`
#'  is `FALSE`) giving posterior quantiles and mean of recovered mass and
#'  of detected richness.
#'
#' @examples
#' \dontrun{
#' rec <- summarize_recovered_mass(fit)
#' head(rec)
#' }
#' @export
#' @importFrom stats pbeta quantile
summarize_recovered_mass <- function(mcmc_results, lower_quantile = .025,
                                     upper_quantile = .975,
                                     merge_chains = TRUE) {
  model <- fit_model(mcmc_results)
  if (model$observation != "counts") {
    stop("these results were not fit with the count observation model")
  }
  fields <- c("within_host_evenness", "coi",
              if (model$within_host == "co_transmission") "co_transmitting")
  mcmc_results <- fit_view(mcmc_results, fields)
  data <- mcmc_results$args$data
  depth <- data$depth
  if (is.null(depth)) {
    stop("`summarize_recovered_mass()` needs a depth matrix on the data")
  }
  sampler <- mcmc_results$sampler_args
  # The sampler's own floor (CountObservationModel::reporting_floor).
  tau <- count_reporting_floor(depth, sampler$floor_fraction, sampler$floor_reads,
                               sampler$detection_reads)
  tau[sampler$is_missing | !is.finite(depth) | depth <= 0] <- NA_real_
  sample_ids <- data$sample_ids

  per_chain(mcmc_results, function(chains) {
    draws_mass <- vector("list", length(sample_ids))
    draws_rich <- vector("list", length(sample_ids))
    for (s in seq_along(sample_ids)) {
      kappa <- unlist(lapply(chains, function(ch) ch$within_host_evenness[[s]]),
                      use.names = FALSE)
      n_strains <- unlist(lapply(chains, strain_count, sample = s, model = model),
                          use.names = FALSE)
      rec <- recovered_mass_draws(tau[, s], kappa, n_strains)
      draws_mass[[s]] <- rec$mass
      draws_rich[[s]] <- rec$richness
    }
    cbind(
      data.frame(sample_id = sample_ids, stringsAsFactors = FALSE),
      summarize_draws(draws_mass, "recovered_mass",
                      lower_quantile, upper_quantile),
      summarize_draws(draws_rich, "detected_richness",
                      lower_quantile, upper_quantile)
    )
  }, merge_chains)
}

# Mean recovered mass and detected richness over loci, one value per draw.
recovered_mass_draws <- function(tau, kappa, n_strains) {
  tau <- tau[is.finite(tau)]
  n_draw <- length(kappa)
  if (!length(tau)) {
    return(list(mass = rep(NA_real_, n_draw),
                richness = rep(NA_real_, n_draw)))
  }
  mass <- numeric(n_draw)
  richness <- numeric(n_draw)
  for (t in seq_len(n_draw)) {
    rec <- dirichlet_recovered(kappa[t], n_strains[t], tau)
    mass[t] <- rec$mass
    richness[t] <- rec$richness
  }
  list(mass = mass, richness = richness)
}

# Expected simplex mass and component count above tau under Dirichlet(kappa).
dirichlet_recovered <- function(kappa, n, tau) {
  if (!is.finite(kappa) || kappa <= 0 || n <= 1) {
    return(list(mass = 1, richness = 1))
  }
  tau <- tau[is.finite(tau)]
  if (!length(tau)) {
    return(list(mass = 1, richness = 1))
  }
  list(
    mass = mean(1 - stats::pbeta(tau, kappa + 1, kappa * (n - 1))),
    richness = mean(n * (1 - stats::pbeta(tau, kappa, kappa * (n - 1))))
  )
}

#' Summarize posterior template biomass
#'
#' @details Reports posterior quantiles, mean, and geometric mean of per-sample
#'  pre-PCR template biomass \eqn{B_i} for fits run with
#'  `biomass_dropout = TRUE` (ADR-0030).
#'
#' @inheritParams summarize_effective_coi
#'
#' @return Data frame with one row per sample (per chain if `merge_chains` is
#'  `FALSE`) giving `post_template_biomass_lower`, `post_template_biomass_med`,
#'  `post_template_biomass_upper`, `post_template_biomass_mean`, and
#'  `post_template_biomass_geomean`.
#'
#' @export
summarize_template_biomass <- function(mcmc_results, lower_quantile = .025,
                                       upper_quantile = .975,
                                       merge_chains = TRUE) {
  model <- fit_model(mcmc_results)
  if (!isTRUE(model$biomass_dropout)) {
    stop("these results were not fit with `biomass_dropout = TRUE`",
         call. = FALSE)
  }
  mcmc_results <- fit_view(mcmc_results, "template_biomass")
  sample_ids <- mcmc_results$args$data$sample_ids
  per_chain(mcmc_results, function(chains) {
    draws_list <- lapply(seq_along(sample_ids), function(s) {
      unlist(lapply(chains, function(ch) ch$template_biomass[[s]]),
             use.names = FALSE)
    })
    out <- cbind(
      data.frame(sample_id = sample_ids, stringsAsFactors = FALSE),
      summarize_draws(draws_list, "template_biomass",
                      lower_quantile, upper_quantile)
    )
    out$post_template_biomass_geomean <- vapply(draws_list, function(x) {
      x <- x[is.finite(x) & x > 0]
      if (length(x)) exp(mean(log(x))) else NA_real_
    }, numeric(1))
    out
  }, merge_chains)
}
