#' Summarize a fit
#'
#' @details One sample table and one parameter table, which is the pair to
#'  hand someone who will quote effective COI. Allele frequencies,
#'  heterozygosity, error rates, and naive COI stay on their own
#'  `summarize_*()` functions. Effective sample size is not a column; see
#'  [check_fit()].
#'
#'  The sample table always has effective COI. A relatedness fit adds COI
#'  and relatedness. A co-transmission fit adds inoculations, relatedness,
#'  and strain count (`J + B`); inoculations are not labelled COI.
#'  Relatedness is omitted when the fit neither sampled it nor used
#'  co-transmission. A count-model fit adds recovered mass, detected
#'  richness, and within-host evenness. With more than one population,
#'  membership is one probability column per population.
#'
#'  The parameter table is one row per parameter. `population` is blank
#'  when the parameter is shared. `post_occupied` is the fraction of
#'  retained steps in which that population had a member, and is blank for
#'  a shared parameter. Mean COI is the mean of the zero-truncated Poisson prior
#'  on COI, \eqn{\lambda/(1-e^{-\lambda})}, where \eqn{\lambda} is the
#'  COI rate (`coi_rate` in [simulate_data()]). With one
#'  population the table is that mean, plus the co-transmission rows when
#'  that model was fit.
#'
#' @param mcmc_results Result of calling [run_mcmc()].
#' @param lower_quantile,upper_quantile Quantiles of each posterior to
#'  return.
#' @param merge_chains If `TRUE` (the default), pool every chain. If
#'  `FALSE`, the tables gain a `chain` column.
#'
#' @return A list with two data frames, `samples` and `parameters`.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' fit <- run_mcmc(sim, burnin = 100, samples_per_chain = 100)
#' summarize_fit(fit)
#' }
summarize_fit <- function(mcmc_results, lower_quantile = 0.025,
                           upper_quantile = 0.975, merge_chains = TRUE) {
  mcmc_results <- align_fit(mcmc_results)
  list(
    samples = sample_table(mcmc_results, lower_quantile, upper_quantile, merge_chains),
    parameters = parameter_table(
      mcmc_results, lower_quantile, upper_quantile, merge_chains
    )
  )
}

#' Check a fit before quoting it
#'
#' @details Flags samples whose effective COI has not mixed, and parameters
#'  whose draws have not mixed or whose posterior interval still covers the
#'  middle of a fixed prior. The sample table from [summarize_fit()] is
#'  unchanged either way: a flagged sample is still in it, and its effective COI is
#'  still there to quote. Printing a `moire_fit` runs this and
#'  then prints the size of the run.
#'
#'  A sample is flagged only on its effective COI. COI, relatedness,
#'  evenness, recovered mass, and detected richness are not flagged on
#'  their own. False-positive and false-negative rates are per sample and are left to
#'  [summarize_epsilon_pos()] and [summarize_epsilon_neg()]; a
#'  false-positive rate that stays on its prior is the prior doing the job
#'  it was given.
#'
#'  The prior check applies to the duplication probability and to each
#'  population's co-transmission fraction, using the Beta priors stored on
#'  the fit. Drift, that fraction, extra lineages per inoculation, and a
#'  per-population mean COI are skipped when the population was occupied in
#'  fewer than `min_occupancy` of the retained steps. Mixing weights are
#'  always checked. The shared mean COI is always checked. Split-R-hat is
#'  computed across `num_chains` and never across parallel-tempering
#'  temperatures. With one chain it is skipped.
#'
#' @param mcmc_results Result of calling [run_mcmc()].
#' @param ess_min Flag a sample's effective COI, or a parameter, whose effective
#'  sample size is below this.
#' @param rhat_max Flag a sample or parameter whose split-R-hat exceeds this. Used only
#'  when the fit has more than one chain.
#' @param prior_mass A posterior is flagged when its interval covers this
#'  central fraction of the prior.
#' @param min_occupancy Skip drift, co-transmission, and per-population
#'  mean COI for a population occupied in a smaller fraction of steps than
#'  this.
#' @param lower_quantile,upper_quantile Quantiles that define the posterior
#'  interval in the prior check. Match [summarize_fit()].
#'
#' @return A data frame with one row per flagged sample or parameter and
#'  per reason: `sample_id`, `parameter`, `population`, and `reason`. Empty
#'  when nothing was flagged. Returned invisibly; the table is printed.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' check_fit(fit)
#' }
check_fit <- function(mcmc_results, ess_min = 50, rhat_max = 1.01,
                       prior_mass = 0.5, min_occupancy = 0.5,
                       lower_quantile = 0.025, upper_quantile = 0.975) {
  check_fit_args(ess_min, rhat_max, prior_mass, min_occupancy,
                 lower_quantile, upper_quantile)
  mcmc_results <- align_fit(mcmc_results)
  flags <- rbind(
    sample_flags(mcmc_results, ess_min, rhat_max),
    parameter_flags(mcmc_results, ess_min, rhat_max, prior_mass,
                    min_occupancy, lower_quantile, upper_quantile)
  )
  rownames(flags) <- NULL
  if (nrow(flags) == 0) {
    cat("No sample or parameter was flagged.\n")
  } else {
    print(flags)
  }
  invisible(flags)
}

#' @param x A `moire_fit`, as returned by [run_mcmc()].
#' @param ... Ignored.
#' @rdname check_fit
#' @export
print.moire_fit <- function(x, ...) {
  check_fit(x)
  n_samples <- length(x$args$data$sample_ids)
  n_loci <- length(x$args$data$loci)
  n_chains <- length(x$chains)
  n_draws <- length(recorded_posterior(x$chains[[1]], x$args$thin))
  plural <- function(n, word, many = paste0(word, "s")) {
    paste0(n, " ", if (n == 1) word else many)
  }
  cat(
    plural(n_samples, "sample"), ", ",
    plural(n_loci, "locus", "loci"), ", ",
    plural(n_chains, "chain"), ", ",
    n_draws, " retained draws per chain\n",
    sep = ""
  )
  invisible(x)
}

align_fit <- function(mcmc_results) {
  if (population_count(mcmc_results) > 1) {
    mcmc_results <- ensure_relabeled(mcmc_results)
  }
  mcmc_results
}

check_fit_args <- function(ess_min, rhat_max, prior_mass, min_occupancy,
                            lower_quantile, upper_quantile) {
  one_number <- function(x, name) {
    if (length(x) != 1L || !is.finite(x)) {
      stop("`", name, "` must be a single finite number")
    }
  }
  one_number(ess_min, "ess_min")
  one_number(rhat_max, "rhat_max")
  one_number(prior_mass, "prior_mass")
  one_number(min_occupancy, "min_occupancy")
  one_number(lower_quantile, "lower_quantile")
  one_number(upper_quantile, "upper_quantile")
  if (ess_min < 0) stop("`ess_min` must be non-negative")
  if (rhat_max <= 0) stop("`rhat_max` must be positive")
  if (prior_mass <= 0 || prior_mass >= 1) {
    stop("`prior_mass` must be between 0 and 1")
  }
  if (min_occupancy < 0 || min_occupancy > 1) {
    stop("`min_occupancy` must be between 0 and 1")
  }
  if (lower_quantile < 0 || upper_quantile > 1 || lower_quantile >= upper_quantile) {
    stop("`lower_quantile` and `upper_quantile` must satisfy 0 <= lower < upper <= 1")
  }
}

empty_flags <- function() {
  data.frame(
    sample_id = character(),
    parameter = character(),
    population = integer(),
    reason = character(),
    stringsAsFactors = FALSE
  )
}

flag_row <- function(sample_id, parameter, population, reason) {
  data.frame(
    sample_id = sample_id,
    parameter = parameter,
    population = population,
    reason = reason,
    stringsAsFactors = FALSE
  )
}

# Geyer's initial monotone sequence. A constant series has effective
# sample size equal to its length. Independent chains add.
ess_draws <- function(x) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 4L) {
    return(NA_real_)
  }
  if (stats::sd(x) == 0) {
    return(as.numeric(n))
  }
  rho <- as.numeric(stats::acf(x, lag.max = n - 1L, plot = FALSE, demean = TRUE)$acf)[-1]
  n_pairs <- length(rho) %/% 2L
  if (n_pairs < 1L) {
    return(as.numeric(n))
  }
  pairs <- rho[seq(1, by = 2, length.out = n_pairs)] +
    rho[seq(2, by = 2, length.out = n_pairs)]
  nonpos <- which(pairs <= 0)
  if (length(nonpos)) {
    if (nonpos[1] == 1L) {
      return(as.numeric(n))
    }
    pairs <- pairs[seq_len(nonpos[1] - 1L)]
  }
  pairs <- cummin(pairs)
  n / (1 + 2 * sum(pairs))
}

ess_chains <- function(chains) {
  pieces <- vapply(chains, ess_draws, numeric(1))
  if (any(!is.finite(pieces))) NA_real_ else sum(pieces)
}

# Split-R-hat across independent chains. Within-chain variance of zero
# with chains at different levels is a failure, not a match.
split_rhat <- function(chains) {
  if (length(chains) < 2L) {
    return(NA_real_)
  }
  clean <- lapply(chains, function(x) {
    x <- as.numeric(x)
    x[is.finite(x)]
  })
  n <- min(vapply(clean, length, integer(1)))
  n <- n - n %% 2L
  if (n < 4L) {
    return(NA_real_)
  }
  halves <- unlist(lapply(clean, function(x) {
    x <- x[seq_len(n)]
    mid <- n %/% 2L
    list(x[seq_len(mid)], x[seq(mid + 1L, length.out = mid)])
  }), recursive = FALSE)
  means <- vapply(halves, mean, numeric(1))
  vars <- vapply(halves, stats::var, numeric(1))
  w <- mean(vars)
  if (!is.finite(w) || w == 0) {
    return(if (stats::sd(means) == 0) 1 else Inf)
  }
  b <- (n %/% 2L) * stats::var(means)
  var_hat <- ((n %/% 2L) - 1) / (n %/% 2L) * w + b / (n %/% 2L)
  sqrt(var_hat / w)
}

mixing_reasons <- function(chains, ess_min, rhat_max) {
  reasons <- character()
  ess <- ess_chains(chains)
  if (!is.finite(ess)) {
    reasons <- c(reasons, sprintf(
      "effective sample size could not be computed (ess_min is %g)", ess_min
    ))
  } else if (ess < ess_min) {
    reasons <- c(reasons, sprintf(
      "effective sample size %.4g is below ess_min %g", ess, ess_min
    ))
  }
  if (length(chains) > 1L) {
    rhat <- split_rhat(chains)
    if (!is.na(rhat) && rhat > rhat_max) {
      reasons <- c(reasons, sprintf(
        "split-R-hat %.3f exceeds rhat_max %g", rhat, rhat_max
      ))
    }
  }
  reasons
}

sample_flags <- function(mcmc_results, ess_min, rhat_max) {
  ids <- mcmc_results$args$data$sample_ids
  rows <- empty_flags()
  for (s in seq_along(ids)) {
    chains <- lapply(mcmc_results$chains, function(chain) sample_effective_coi(chain, s))
    for (reason in mixing_reasons(chains, ess_min, rhat_max)) {
      rows <- rbind(rows, flag_row(ids[[s]], "effective_coi", NA_integer_, reason))
    }
  }
  rows
}

# Fraction of retained steps, pooled over chains, in which population k
# has at least one member.
occupancy_fraction <- function(chains, k) {
  occupied <- unlist(lapply(chains, function(chain) {
    rowSums(label_matrix(chain) == k) > 0
  }), use.names = FALSE)
  mean(occupied)
}

omega_matrix <- function(chain) {
  omega <- chain$co_transmission_fraction
  if (is.null(omega)) {
    return(NULL)
  }
  if (is.list(omega)) do.call(cbind, omega) else cbind(omega)
}

fit_series <- function(mcmc_results) {
  chains <- mcmc_results$chains
  args <- mcmc_results$args
  k_pop <- population_count(mcmc_results)
  out <- list()
  add <- function(parameter, population, occupied, series, prior = NULL) {
    out[[length(out) + 1L]] <- list(
      parameter = parameter,
      population = population,
      occupied = occupied,
      chains = series,
      prior = prior
    )
    out
  }

  if (is.list(chains[[1]]$mean_coi)) {
    for (k in seq_len(k_pop)) {
      out <- add("mean_coi", k, occupancy_fraction(chains, k),
          lapply(chains, function(chain) chain$mean_coi[[k]]))
    }
  } else {
    out <- add("mean_coi", NA_integer_, NA_real_,
        lapply(chains, function(chain) chain$mean_coi))
  }

  if (k_pop > 1L && length(chains[[1]]$population_drift)) {
    for (k in seq_len(k_pop)) {
      out <- add("drift", k, occupancy_fraction(chains, k),
          lapply(chains, function(chain) chain$population_drift[[k]]))
    }
  }
  if (length(chains[[1]]$population_drift_mean)) {
    out <- add("drift_prior_mean", NA_integer_, NA_real_,
        lapply(chains, `[[`, "population_drift_mean"))
    out <- add("drift_prior_concentration", NA_integer_, NA_real_,
        lapply(chains, `[[`, "population_drift_concentration"))
  }
  if (k_pop > 1L && length(chains[[1]]$population_weights)) {
    for (k in seq_len(k_pop)) {
      out <- add("weight", k, occupancy_fraction(chains, k),
          lapply(chains, function(chain) {
            vapply(chain$population_weights, `[[`, numeric(1), k)
          }))
    }
  }
  if (!is.null(chains[[1]]$co_transmission_fraction)) {
    n_omega <- ncol(omega_matrix(chains[[1]]))
    for (k in seq_len(n_omega)) {
      occupied <- if (k_pop > 1L) occupancy_fraction(chains, k) else 1
      out <- add("co_transmission_fraction", k, occupied,
          lapply(chains, function(chain) omega_matrix(chain)[, k]),
          prior = c(args$omega_alpha, args$omega_beta))
      out <- add("extra_lineages", k, occupied,
          lapply(chains, function(chain) {
            omega_matrix(chain)[, k] * chain$co_transmission_duplication
          }))
    }
    out <- add("duplication_probability", NA_integer_, NA_real_,
        lapply(chains, `[[`, "co_transmission_duplication"),
        prior = c(args$psi_alpha, args$psi_beta))
  }
  out
}

spare_population <- function(series, min_occupancy) {
  if (is.na(series$occupied) || series$occupied >= min_occupancy) {
    return(FALSE)
  }
  series$parameter %in% c(
    "drift", "co_transmission_fraction", "extra_lineages", "mean_coi"
  )
}

posterior_interval <- function(series, lower_quantile, upper_quantile) {
  x <- unlist(series$chains, use.names = FALSE)
  x <- x[is.finite(x)]
  if (!length(x)) {
    return(c(NA_real_, NA_real_, NA_real_, NA_real_))
  }
  qs <- stats::quantile(x, c(lower_quantile, 0.5, upper_quantile), names = FALSE)
  c(qs, mean(x))
}

parameter_row <- function(series, draws, occupied, lower_quantile, upper_quantile) {
  saved <- series$chains
  series$chains <- draws
  qs <- posterior_interval(series, lower_quantile, upper_quantile)
  series$chains <- saved
  data.frame(
    parameter = series$parameter,
    population = series$population,
    post_lower = qs[1],
    post_med = qs[2],
    post_upper = qs[3],
    post_mean = qs[4],
    post_occupied = occupied,
    stringsAsFactors = FALSE
  )
}

parameter_table <- function(mcmc_results, lower_quantile, upper_quantile, merge_chains) {
  series <- fit_series(mcmc_results)
  if (merge_chains) {
    rows <- lapply(series, function(s) {
      parameter_row(s, s$chains, s$occupied, lower_quantile, upper_quantile)
    })
    return(do.call(rbind, rows))
  }
  rows <- lapply(seq_along(mcmc_results$chains), function(i) {
    chain_rows <- lapply(series, function(s) {
      occupied <- s$occupied
      if (!is.na(s$population) && population_count(mcmc_results) > 1L) {
        occupied <- occupancy_fraction(mcmc_results$chains[i], s$population)
      }
      parameter_row(s, s$chains[i], occupied, lower_quantile, upper_quantile)
    })
    out <- do.call(rbind, chain_rows)
    out$chain <- i
    out
  })
  do.call(rbind, rows)
}

parameter_flags <- function(mcmc_results, ess_min, rhat_max, prior_mass,
                             min_occupancy, lower_quantile, upper_quantile) {
  rows <- empty_flags()
  for (series in fit_series(mcmc_results)) {
    if (spare_population(series, min_occupancy)) {
      next
    }
    for (reason in mixing_reasons(series$chains, ess_min, rhat_max)) {
      rows <- rbind(rows, flag_row(
        NA_character_, series$parameter, series$population, reason
      ))
    }
    if (is.null(series$prior)) {
      next
    }
    qs <- posterior_interval(series, lower_quantile, upper_quantile)
    tail <- (1 - prior_mass) / 2
    prior_lo <- stats::qbeta(tail, series$prior[1], series$prior[2])
    prior_hi <- stats::qbeta(1 - tail, series$prior[1], series$prior[2])
    if (is.finite(qs[1]) && qs[1] <= prior_lo && qs[3] >= prior_hi) {
      rows <- rbind(rows, flag_row(
        NA_character_, series$parameter, series$population,
        sprintf(
          "posterior interval [%.3g, %.3g] covers the central %g of the prior [%.3g, %.3g]",
          qs[1], qs[3], prior_mass, prior_lo, prior_hi
        )
      ))
    }
  }
  rows
}

drop_join_keys <- function(df) {
  df$sample_id <- NULL
  df$chain <- NULL
  df
}

sample_table <- function(mcmc_results, lower_quantile, upper_quantile, merge_chains) {
  ids <- mcmc_results$args$data$sample_ids
  samples <- summarize_effective_coi(
    mcmc_results, lower_quantile, upper_quantile, merge_chains
  )
  co_transmission <- !is.null(mcmc_results$chains[[1]]$co_transmitting)
  if (co_transmission) {
    samples <- cbind(
      samples,
      drop_join_keys(draw_summary(
        mcmc_results, "inoculations", lower_quantile, upper_quantile, merge_chains,
        function(chain, s) chain$coi[[s]]
      )),
      drop_join_keys(draw_summary(
        mcmc_results, "relatedness", lower_quantile, upper_quantile, merge_chains,
        function(chain, s) chain$relatedness[[s]]
      )),
      drop_join_keys(draw_summary(
        mcmc_results, "strain_count", lower_quantile, upper_quantile, merge_chains,
        function(chain, s) chain$coi[[s]] + chain$co_transmitting[[s]]
      ))
    )
  } else {
    coi <- summarize_coi(mcmc_results, lower_quantile, upper_quantile, merge_chains = merge_chains)
    coi$naive_coi <- NULL
    coi$offset_naive_coi <- NULL
    samples <- cbind(samples, drop_join_keys(coi))
    if (isTRUE(mcmc_results$args$allow_relatedness)) {
      samples <- cbind(samples, drop_join_keys(summarize_relatedness(
        mcmc_results, lower_quantile, upper_quantile, merge_chains
      )))
    }
  }
  if (!is.null(mcmc_results$chains[[1]]$within_host_evenness)) {
    recovered <- summarize_recovered_mass(
      mcmc_results, lower_quantile, upper_quantile, merge_chains
    )
    samples <- cbind(
      samples,
      drop_join_keys(recovered),
      drop_join_keys(draw_summary(
        mcmc_results, "evenness", lower_quantile, upper_quantile, merge_chains,
        function(chain, s) chain$within_host_evenness[[s]]
      ))
    )
  }
  if (population_count(mcmc_results) > 1L) {
    samples <- cbind(samples, drop_join_keys(membership_columns(
      mcmc_results, merge_chains
    )))
  }
  rownames(samples) <- NULL
  samples
}

draw_summary <- function(mcmc_results, prefix, lower_quantile, upper_quantile,
                          merge_chains, extract) {
  ids <- mcmc_results$args$data$sample_ids
  per_chain(mcmc_results, function(chains) {
    draws <- lapply(seq_along(ids), function(s) {
      unlist(lapply(chains, function(chain) extract(chain, s)), use.names = FALSE)
    })
    cbind(
      data.frame(sample_id = ids, stringsAsFactors = FALSE),
      summarize_draws(draws, prefix, lower_quantile, upper_quantile)
    )
  }, merge_chains)
}

membership_columns <- function(mcmc_results, merge_chains) {
  assignments <- summarize_population_membership(mcmc_results, merge_chains)
  ids <- mcmc_results$args$data$sample_ids
  populations <- sort(unique(assignments$population))
  per_group <- if ("chain" %in% names(assignments)) {
    split(assignments, assignments$chain)
  } else {
    list(assignments)
  }
  rows <- lapply(per_group, function(group) {
    out <- data.frame(sample_id = ids, stringsAsFactors = FALSE)
    for (k in populations) {
      part <- group[group$population == k, ]
      out[[paste0("post_membership_", k)]] <- part$post_prob[match(ids, part$sample_id)]
    }
    if ("chain" %in% names(group)) {
      out$chain <- group$chain[1]
    }
    out
  })
  do.call(rbind, rows)
}
