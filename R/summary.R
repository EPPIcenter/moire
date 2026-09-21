#' Calculate the geometric median of the posterior distribution of allele
#' frequencies
#'
#' @details Returns the geometric median of the posterior distribution, defined
#' as the point minimizing the L2 distance from each sampled point.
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

# Allele-frequency store of one chain as list[population][locus][step].
# Results saved before population structure existed store list[locus][step];
# those are wrapped as a single population.
chain_allele_freqs_by_population <- function(chain) {
  af <- chain$allele_freqs
  legacy <- length(af) > 0 && length(af[[1]]) > 0 && is.numeric(af[[1]][[1]])
  if (legacy) list(af) else af
}

# Apply `fn` to `mcmc_results` once per population, with each chain's
# `allele_freqs` replaced by that population's list[locus][step]. With one
# population the result is returned as is. With several, data frames are
# row-bound with a `population` column; anything else comes back as a list
# with one entry per population.
by_population <- function(mcmc_results, fn) {
  mcmc_results <- ensure_relabeled(mcmc_results)
  pops <- lapply(mcmc_results$chains, chain_allele_freqs_by_population)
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

calculate_med_allele_freqs_impl <- function(mcmc_results, merge_chains = TRUE) {
  if (merge_chains) {
    chains <- mcmc_results$chains
    post_af <- purrr::transpose(purrr::map(chains, ~ .x$allele_freqs))
    medians <- purrr::map(post_af, function(loc) {
      samples <- purrr::flatten(loc)
      mat <- matrix(unlist(samples), ncol = length(samples[[1]]))
      d <- dist(t(mat))
      samples[[which.min(rowSums(as.matrix(d)))]]
    })
    names(medians) <- mcmc_results$args$data$loci
  } else {
    chains <- mcmc_results$chains
    medians <- lapply(chains, function(chain) {
      post_af <- chain$allele_freqs
      res <- purrr::map(post_af, function(samples) {
        mat <- matrix(unlist(samples), ncol = length(samples[[1]]))
        d <- dist(t(mat))
        samples[[which.min(rowSums(as.matrix(d)))]]
      })
      names(res) <- mcmc_results$args$data$loci
      return(res)
    })
  }
  return(medians)
}


#' Calculate naive COI offset
#'
#' @details Estimates the complexity of infection using a naive approach
#'  that chooses the n'th highest number of observed alleles.
#'
#' @export
#'
#' @param data List of lists of numeric vectors, where each list
#' element is a collection of observations across samples at a
#' single genetic locus.
#' @param offset Numeric offset -- n'th highest number of observed alleles
#'
#' @return Numeric vector with one naive COI estimate per sample.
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
#' @details Estimates the complexity of infection using a naive approach
#' that chooses the highest number of observed alleles.
#'
#' @export
#'
#' @param data List of lists of numeric vectors, where each list
#' element is a collection of observations across samples at a
#' single genetic locus.
#'
#' @return Numeric vector with one naive COI estimate per sample.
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
#'  `FALSE`) giving posterior quantiles and mean of COI, naive estimates, and
#'  the posterior probability that the sample is polyclonal.
#'
#' @examples
#' coi_summary <- summarize_coi(mcmc_results)
#' head(coi_summary)
summarize_coi <- function(mcmc_results, lower_quantile = .025,
                          upper_quantile = .975, naive_offset = 2, merge_chains = TRUE) {
  naive_coi <- calculate_naive_coi(mcmc_results$args$data$data)
  offset_naive_coi <- calculate_naive_coi_offset(mcmc_results$args$data$data, 2)

  if (merge_chains) {
    cois <- lapply(1:length(mcmc_results$args$data$sample_ids), function(x) c())
    for (idx in 1:length(mcmc_results$chains)) {
      chain <- mcmc_results$chains[[idx]]
      for (s in 1:length(chain$coi)) {
        cois[[s]] <- c(cois[[s]], chain$coi[[s]])
      }
      post_coi_lower <- sapply(cois, function(x) {
        quantile(x, lower_quantile)
      })
      post_coi_med <- sapply(cois, function(x) {
        quantile(x, .5)
      })
      post_coi_upper <- sapply(cois, function(x) {
        quantile(x, upper_quantile)
      })
      post_coi_mean <- sapply(cois, mean)
      prob_polyclonal <- sapply(cois, function(x) {
        mean(x > 1)
      })
      return(data.frame(
        sample_id = mcmc_results$args$data$sample_ids,
        post_coi_lower, post_coi_med, post_coi_upper, post_coi_mean,
        naive_coi, offset_naive_coi, prob_polyclonal
      ))
    }
  } else {
    chain_cois <- lapply(1:length(mcmc_results$chains), function(idx) {
      chain <- mcmc_results$chains[[idx]]
      cois <- chain$coi
      post_coi_lower <- sapply(cois, function(x) {
        quantile(x, lower_quantile)
      })
      post_coi_med <- sapply(cois, function(x) {
        quantile(x, .5)
      })
      post_coi_upper <- sapply(cois, function(x) {
        quantile(x, upper_quantile)
      })
      post_coi_mean <- sapply(cois, mean)
      prob_polyclonal <- sapply(cois, function(x) {
        mean(x > 1)
      })
      return(data.frame(
        sample_id = mcmc_results$args$data$sample_ids,
        post_coi_lower, post_coi_med, post_coi_upper, post_coi_mean, chain = idx,
        naive_coi, offset_naive_coi, prob_polyclonal
      ))
    })
    coi_data <- do.call(rbind, chain_cois)
    return(coi_data)
  }
}

#' Summarize epsilon_neg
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
  if (merge_chains) {
    epsilon_neg <- lapply(1:length(mcmc_results$args$data$sample_ids), function(x) c())
    for (idx in 1:length(mcmc_results$chains)) {
      chain <- mcmc_results$chains[[idx]]
      for (s in 1:length(chain$eps_neg)) {
        epsilon_neg[[s]] <- c(epsilon_neg[[s]], chain$eps_neg[[s]])
      }
    }
    post_eps_neg_lower <- sapply(epsilon_neg, function(x) {
      quantile(x, lower_quantile)
    })
    post_eps_neg_med <- sapply(epsilon_neg, function(x) {
      quantile(x, .5)
    })
    post_eps_neg_upper <- sapply(epsilon_neg, function(x) {
      quantile(x, upper_quantile)
    })
    post_eps_neg_mean <- sapply(epsilon_neg, mean)

    return(data.frame(
      sample_id = mcmc_results$args$data$sample_ids,
      post_eps_neg_lower, post_eps_neg_med, post_eps_neg_upper, post_eps_neg_mean
    ))
  } else {
    chain_eps_neg <- lapply(1:length(mcmc_results$chains), function(idx) {
      epsilon_neg <- mcmc_results$chains[[idx]]$eps_neg
      post_eps_neg_lower <- sapply(epsilon_neg, function(x) {
        quantile(x, lower_quantile)
      })
      post_eps_neg_med <- sapply(epsilon_neg, function(x) {
        quantile(x, .5)
      })
      post_eps_neg_upper <- sapply(epsilon_neg, function(x) {
        quantile(x, upper_quantile)
      })
      post_eps_neg_mean <- sapply(epsilon_neg, mean)

      return(data.frame(
        sample_id = mcmc_results$args$data$sample_ids,
        post_eps_neg_lower, post_eps_neg_med, post_eps_neg_upper, post_eps_neg_mean,
        chain = idx
      ))
    })
    eps_neg_data <- do.call(rbind, chain_eps_neg)
    return(eps_neg_data)
  }
}

#' Summarize epsilon_pos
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
  if (merge_chains) {
    epsilon_pos <- lapply(1:length(mcmc_results$args$data$sample_ids), function(x) c())
    for (chain in mcmc_results$chains) {
      for (s in 1:length(chain$eps_pos)) {
        epsilon_pos[[s]] <- c(epsilon_pos[[s]], chain$eps_pos[[s]])
      }
    }
    post_eps_pos_lower <- sapply(epsilon_pos, function(x) {
      quantile(x, lower_quantile)
    })
    post_eps_pos_med <- sapply(epsilon_pos, function(x) {
      quantile(x, .5)
    })
    post_eps_pos_upper <- sapply(epsilon_pos, function(x) {
      quantile(x, upper_quantile)
    })
    post_eps_pos_mean <- sapply(epsilon_pos, mean)

    return(data.frame(
      sample_id = mcmc_results$args$data$sample_ids,
      post_eps_pos_lower, post_eps_pos_med, post_eps_pos_upper, post_eps_pos_mean
    ))
  } else {
    chain_eps_pos <- lapply(1:length(mcmc_results$chains), function(idx) {
      epsilon_pos <- mcmc_results$chains[[idx]]$eps_pos
      post_eps_pos_lower <- sapply(epsilon_pos, function(x) {
        quantile(x, lower_quantile)
      })
      post_eps_pos_med <- sapply(epsilon_pos, function(x) {
        quantile(x, .5)
      })
      post_eps_pos_upper <- sapply(epsilon_pos, function(x) {
        quantile(x, upper_quantile)
      })
      post_eps_pos_mean <- sapply(epsilon_pos, mean)

      return(data.frame(
        sample_id = mcmc_results$args$data$sample_ids,
        post_eps_pos_lower, post_eps_pos_med, post_eps_pos_upper, post_eps_pos_mean,
        chain = idx
      ))
    })
    eps_pos_data <- do.call(rbind, chain_eps_pos)
    return(eps_pos_data)
  }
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
  if (merge_chains) {
    post_allele_freqs <- lapply(1:length(mcmc_results$args$data$loci), function(x) c())

    for (chain in mcmc_results$chains) {
      for (l in 1:length(chain$allele_freqs)) {
        post_allele_freqs[[l]] <- c(post_allele_freqs[[l]], chain$allele_freqs[[l]])
      }
    }

    post_statistic <- lapply(post_allele_freqs, function(locus_posterior) {
      sapply(locus_posterior, function(allele_freq_sample) fn(allele_freq_sample))
    })

    res <- data.frame(
      locus = mcmc_results$args$data$loci,
      post_stat_lower = sapply(
        post_statistic,
        function(x) quantile(x, lower_quantile)
      ),
      post_stat_med = sapply(
        post_statistic,
        function(x) quantile(x, .5)
      ),
      post_stat_upper = sapply(
        post_statistic,
        function(x) quantile(x, upper_quantile)
      ),
      post_stat_mean = sapply(post_statistic, mean)
    )

    return(res)
  } else {
    res <- lapply(1:length(mcmc_results$chains), function(idx) {
      post_allele_freqs <- mcmc_results$chains[[idx]]$allele_freqs

      post_statistic <- lapply(post_allele_freqs, function(locus_posterior) {
        sapply(locus_posterior, function(allele_freq_sample) fn(allele_freq_sample))
      })

      chain_res <- data.frame(
        locus = mcmc_results$args$data$loci,
        post_stat_lower = sapply(
          post_statistic,
          function(x) quantile(x, lower_quantile)
        ),
        post_stat_med = sapply(
          post_statistic,
          function(x) quantile(x, .5)
        ),
        post_stat_upper = sapply(
          post_statistic,
          function(x) quantile(x, upper_quantile)
        ),
        post_stat_mean = sapply(post_statistic, mean),
        chain = idx
      )

      return(chain_res)
    })
    return(do.call(rbind, res))
  }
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
  locus_alleles <- do.call(
    rbind,
    purrr::map2(
      mcmc_results$args$data$data,
      seq_along(mcmc_results$args$data$data),
      ~ data.frame(locus = mcmc_results$args$data$loci[.y], allele = names_or_idxs(.x[[1]]))
    )
  )

  warning_flag <- FALSE

  if (merge_chains) {
    allele_freq_matrices <- lapply(1:length(mcmc_results$args$data$loci), function(x) c())
    total_samples <- 0
    for (chain in mcmc_results$chains) {
      total_samples <- total_samples + length(chain$allele_freqs[[1]])
      for (l in 1:length(chain$allele_freqs)) {
        locus <- chain$allele_freqs[[l]]
        allele_freq_matrices[[l]] <- c(allele_freq_matrices[[l]], unlist(locus))
      }
    }
    allele_freq_matrices <- lapply(allele_freq_matrices, function(x) matrix(x, ncol = total_samples))
    res <- lapply(allele_freq_matrices, function(allele_freq_matrix) {
      if (any(is.na(allele_freq_matrix))) {
        if (!warning_flag) {
          warning_flag <- TRUE
          warning("NA values detected in allele frequency matrix. This may indicate a problem with the MCMC chain or there are loci with no diversity. NA values will be replaced with 0.")
        }
        allele_freq_matrix <- replace(allele_freq_matrix, which(is.na(allele_freq_matrix)), 0)
      }
      post_allele_freqs_lower <- apply(
        allele_freq_matrix, 1, function(x) quantile(x, lower_quantile)
      )
      post_allele_freqs_med <- apply(
        allele_freq_matrix, 1, function(x) quantile(x, .5)
      )
      post_allele_freqs_upper <- apply(
        allele_freq_matrix, 1, function(x) quantile(x, upper_quantile)
      )
      post_allele_freqs_mean <- apply(
        allele_freq_matrix, 1, mean
      )

      return(data.frame(
        post_allele_freqs_lower = post_allele_freqs_lower,
        post_allele_freqs_med = post_allele_freqs_med,
        post_allele_freqs_upper = post_allele_freqs_upper,
        post_allele_freqs_mean = post_allele_freqs_mean
      ))
    })
    return(cbind(do.call(rbind, res), locus_alleles))
  } else {
    res <- list()
    for (idx in 1:length(mcmc_results$chains)) {
      chain <- mcmc_results$chains[[idx]]
      chain_res <- lapply(
        chain$allele_freqs,
        function(locus) {
          num_alleles <- length(locus[[1]])
          allele_freq_matrix <- matrix(unlist(locus), nrow = num_alleles)

          if (any(is.na(allele_freq_matrix))) {
            if (!warning_flag) {
              warning_flag <- TRUE
              warning("NA values detected in allele frequency matrix. This may indicate a problem with the MCMC chain or there are loci with no diversity. NA values will be replaced with 0.")
            }
            allele_freq_matrix <- replace(allele_freq_matrix, which(is.na(allele_freq_matrix)), 0)
          }

          post_allele_freqs_lower <- apply(
            allele_freq_matrix, 1, function(x) quantile(x, lower_quantile)
          )
          post_allele_freqs_med <- apply(
            allele_freq_matrix, 1, function(x) quantile(x, .5)
          )
          post_allele_freqs_upper <- apply(
            allele_freq_matrix, 1, function(x) quantile(x, upper_quantile)
          )
          post_allele_freqs_mean <- apply(
            allele_freq_matrix, 1, mean
          )

          data.frame(
            post_allele_freqs_lower = post_allele_freqs_lower,
            post_allele_freqs_med = post_allele_freqs_med,
            post_allele_freqs_upper = post_allele_freqs_upper,
            post_allele_freqs_mean = post_allele_freqs_mean
          )
        }
      )
      chain_res <- cbind(do.call(rbind, chain_res), locus_alleles)
      chain_res$chain <- idx
      res[[idx]] <- chain_res
    }
    return(do.call(rbind, res))
  }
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
  if (merge_chains) {
    relatedness <- lapply(1:length(mcmc_results$args$data$sample_ids), function(x) c())
    for (chain in mcmc_results$chains) {
      for (s in 1:length(chain$relatedness)) {
        # Only include relatedness values for samples with COI > 1
        mask <- chain$coi[[s]] > 1
        rel <- chain$relatedness[[s]]
        rel[!mask] <- NA
        relatedness[[s]] <- c(relatedness[[s]], rel)
      }
    }

    post_relatedness_lower <- sapply(relatedness, function(x) {
      quantile(x, lower_quantile, na.rm = TRUE)
    })
    post_relatedness_med <- sapply(relatedness, function(x) {
      quantile(x, .5, na.rm = TRUE)
    })
    post_relatedness_upper <- sapply(relatedness, function(x) {
      quantile(x, upper_quantile, na.rm = TRUE)
    })
    post_relatedness_mean <- sapply(relatedness, function(x) mean(x, na.rm = TRUE))

    return(data.frame(
      sample_id = mcmc_results$args$data$sample_ids,
      post_relatedness_lower, post_relatedness_med, post_relatedness_upper, post_relatedness_mean
    ))
  } else {
    chain_relatedness <- lapply(1:length(mcmc_results$chains), function(idx) {
      coi <- mcmc_results$chains[[idx]]$coi
      relatedness <- mcmc_results$chains[[idx]]$relatedness * (coi > 1)
      relatedness[coi <= 1] <- NA
      post_relatedness_lower <- sapply(relatedness, function(x) {
        quantile(x, lower_quantile, na.rm = TRUE)
      })
      post_relatedness_med <- sapply(relatedness, function(x) {
        quantile(x, .5, na.rm = TRUE)
      })
      post_relatedness_upper <- sapply(relatedness, function(x) {
        quantile(x, upper_quantile, na.rm = TRUE)
      })
      post_relatedness_mean <- sapply(relatedness, mean)

      return(data.frame(
        sample_id = mcmc_results$args$data$sample_ids,
        post_relatedness_lower, post_relatedness_med, post_relatedness_upper, post_relatedness_mean,
        chain = idx
      ))
    })
    relatedness_data <- do.call(rbind, chain_relatedness)
    return(relatedness_data)
  }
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
#'  `FALSE`) giving posterior quantiles and mean of effective COI,
#'  `(1 - relatedness) * (COI - 1) + 1`.
#'
#' @examples
#' effective_coi_summary <- summarize_effective_coi(mcmc_results)
#' head(effective_coi_summary)
summarize_effective_coi <- function(mcmc_results, lower_quantile = .025, upper_quantile = .975, merge_chains = TRUE) {
  if (merge_chains) {
    effective_coi <- lapply(1:length(mcmc_results$args$data$sample_ids), function(x) c())
    for (chain in mcmc_results$chains) {
      for (s in 1:length(chain$relatedness)) {
        effective_coi[[s]] <- c(effective_coi[[s]], (1 - chain$relatedness[[s]]) * (chain$coi[[s]] - 1) + 1)
      }
    }
    post_effective_coi_lower <- sapply(effective_coi, function(x) {
      quantile(x, lower_quantile)
    })
    post_effective_coi_med <- sapply(effective_coi, function(x) {
      quantile(x, .5)
    })
    post_effective_coi_upper <- sapply(effective_coi, function(x) {
      quantile(x, upper_quantile)
    })
    post_effective_coi_mean <- sapply(effective_coi, mean)

    return(data.frame(
      sample_id = mcmc_results$args$data$sample_ids,
      post_effective_coi_lower, post_effective_coi_med, post_effective_coi_upper, post_effective_coi_mean
    ))
  } else {
    chain_effective_coi <- lapply(1:length(mcmc_results$chains), function(idx) {
      chain <- mcmc_results$chains[[idx]]
      r <- chain$relatedness
      coi <- chain$coi

      effective_coi <- purrr::map2(r, coi, ~ (1 - .x) * (.y - 1) + 1)

      post_effective_coi_lower <- sapply(effective_coi, function(x) {
        quantile(x, lower_quantile)
      })
      post_effective_coi_med <- sapply(effective_coi, function(x) {
        quantile(x, .5)
      })
      post_effective_coi_upper <- sapply(effective_coi, function(x) {
        quantile(x, upper_quantile)
      })
      post_effective_coi_mean <- sapply(effective_coi, mean)

      return(data.frame(
        sample_id = mcmc_results$args$data$sample_ids,
        post_effective_coi_lower, post_effective_coi_med, post_effective_coi_upper, post_effective_coi_mean,
        chain = idx
      ))
    })
    relatedness_data <- do.call(rbind, chain_effective_coi)
    return(relatedness_data)
  }
}


#' Summarize recovered mass and detected richness
#'
#' @details Total COI is not identified: further lineages can sit under the
#'  reporting floor. These two posterior functionals are. At each recorded
#'  step they treat the sample's lineages as
#'  \(\mathrm{Dirichlet}(\kappa_i)\) components and average over observed
#'  loci, where \(\tau\) is the more demanding of the pipeline fraction
#'  and \((T - 0.5)/D\) at that locus's depth.
#'
#'  **Recovered mass** is the expected fraction of that simplex above
#'  \(\tau\), \(1 - I_\tau(\kappa_i+1,\;\kappa_i(n-1))\). **Detected
#'  richness** is the expected number of lineages above \(\tau\),
#'  \(n\,(1 - I_\tau(\kappa_i,\;\kappa_i(n-1)))\). A monoclonal sample
#'  contributes 1 and 1. Under `co_transmission = TRUE`, \(n\) is the
#'  strain count \(J + B\), not the inoculation count `coi`.
#'
#'  Only defined for the count observation model. This is a derived
#'  summary of \((\kappa_i, n, D)\), not a new sampling coordinate, and it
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
  if (is.null(mcmc_results$chains[[1]]$within_host_evenness)) {
    stop("these results were not fit with the count observation model")
  }
  data <- mcmc_results$args$data
  depth <- data$depth
  if (is.null(depth)) {
    stop("`summarize_recovered_mass()` needs a depth matrix on the data")
  }
  floor <- data$detection_floor
  floor_fraction <- if (is.null(floor$min_fraction)) 0 else as.numeric(floor$min_fraction)
  floor_reads <- if (is.null(floor$min_reads)) 0 else as.numeric(floor$min_reads)
  detection_reads <- mcmc_results$args$detection_reads
  if (is.null(detection_reads)) {
    detection_reads <- 20
  }
  missing <- recovered_mass_missing(mcmc_results, dim(depth))
  tau <- assay_tau(depth, floor_fraction, floor_reads, detection_reads)
  tau[missing | !is.finite(depth) | depth <= 0] <- NA_real_
  sample_ids <- data$sample_ids

  per_chain(mcmc_results, function(chains) {
    draws_mass <- vector("list", length(sample_ids))
    draws_rich <- vector("list", length(sample_ids))
    for (s in seq_along(sample_ids)) {
      kappa <- unlist(lapply(chains, function(ch) ch$within_host_evenness[[s]]),
                      use.names = FALSE)
      n_strains <- unlist(lapply(chains, function(ch) {
        m <- ch$coi[[s]]
        if (is.null(ch$co_transmitting)) m else m + ch$co_transmitting[[s]]
      }), use.names = FALSE)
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

# Reporting floor at each depth, matching CountObservationModel::dropout_probability.
assay_tau <- function(depth, floor_fraction, floor_reads, detection_reads) {
  tau <- array(floor_fraction, dim = dim(depth))
  storage.mode(tau) <- "double"
  reads_floor <- max(floor_reads, detection_reads)
  if (reads_floor > 0) {
    pos <- is.finite(depth) & depth > 0
    tau[pos] <- pmax(tau[pos], (reads_floor - 0.5) / depth[pos])
  }
  pmin(pmax(tau, 1e-6), 0.5)
}

recovered_mass_missing <- function(mcmc_results, dim_depth) {
  missing <- mcmc_results$args$is_missing
  if (is.null(missing) || (is.logical(missing) && length(missing) == 1L &&
    isFALSE(missing))) {
    missing <- mcmc_results$args$data$is_missing
  }
  if (is.null(missing) || (is.logical(missing) && length(missing) == 1L)) {
    return(array(FALSE, dim = dim_depth))
  }
  missing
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
