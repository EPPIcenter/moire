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
#'  that model was fit. A clone-sharing fit adds the clone fill rate,
#'  clone concentration and founder mismatch rate, each shared; the shared
#'  clones themselves are in [summarize_shared_clones()]. A clone-family fit
#'  adds the group drift, shared; the related groups are in
#'  [summarize_shared_clones()] too.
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
  model <- fit_model(mcmc_results)
  mcmc_results <- fit_view(
    mcmc_results,
    c(sample_table_fields(model, mcmc_results), fit_series_fields(model))
  )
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
#'  A sample is also flagged when it sits at `max_coi` in more than
#'  `max_coi_share` of the draws: its COI, or under co-transmission its
#'  inoculations plus co-transmitting inoculations, which the cap bounds.
#'  The cap is then cutting its posterior off, and the fit should be rerun
#'  with a larger `max_coi`.
#'
#'  Otherwise a sample is flagged only on its effective COI. COI, relatedness,
#'  evenness, recovered mass, and detected richness are not flagged on
#'  their own. False-positive and false-negative rates are per sample and are left to
#'  [summarize_epsilon_pos()] and [summarize_epsilon_neg()]; a
#'  false-positive rate that stays on its prior is the prior doing the job
#'  it was given.
#'
#'  The prior check applies to the duplication probability, to each
#'  population's co-transmission fraction, to the clone fill rate,
#'  clone concentration and founder mismatch rate, and to the group
#'  drift, using the priors stored
#'  on the fit. Drift, that fraction, extra lineages per inoculation, and a
#'  per-population mean COI are skipped when the population was occupied in
#'  fewer than `min_occupancy` of the retained steps. Mixing weights are
#'  always checked. The shared mean COI and the clone-sharing parameters
#'  are always checked. Split-R-hat is
#'  computed across `num_chains` and never across parallel-tempering
#'  temperatures. With one chain it is skipped.
#'
#'  With clone sharing, the `uncertain_pairs` pairs of samples whose
#'  co-carriage is nearest one half are also checked: a pair is flagged when
#'  the split-R-hat of its carriage indicator (1 at a step where the two
#'  carry one shared clone) exceeds `rhat_max` across chains. Such a pair's
#'  co-carriage is an average of chains that disagree. The flag's
#'  `sample_id` is the pair's first sample and `reason` names the second.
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
#' @param uncertain_pairs With clone sharing, how many pairs of samples,
#'  those with co-carriage nearest one half, to check for mixing. Pairs the
#'  chains place firmly together or apart carry little information on
#'  mixing, and checking every pair would flag some by chance alone.
#'
#' @param max_coi_share Flag a sample whose COI is at `max_coi` in more
#'  than this share of the retained draws.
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
                       lower_quantile = 0.025, upper_quantile = 0.975,
                       uncertain_pairs = 10, max_coi_share = 0.01) {
  check_fit_args(ess_min, rhat_max, prior_mass, min_occupancy,
                 lower_quantile, upper_quantile, uncertain_pairs)
  if (length(max_coi_share) != 1L || !is.finite(max_coi_share) ||
      max_coi_share < 0 || max_coi_share >= 1) {
    stop("`max_coi_share` must be a single number in [0, 1)")
  }
  mcmc_results <- align_fit(mcmc_results)
  mcmc_results <- resolve_store_draw_chains(mcmc_results)
  model <- fit_model(mcmc_results)
  view <- fit_view(mcmc_results, check_fit_fields(model, mcmc_results))
  flags <- rbind(
    sample_flags(view, ess_min, rhat_max),
    coi_cap_flags(view, max_coi_share),
    parameter_flags(view, ess_min, rhat_max, prior_mass,
                    min_occupancy, lower_quantile, upper_quantile)
  )
  rm(view)
  flags <- rbind(
    flags,
    co_carriage_flags(mcmc_results, rhat_max, uncertain_pairs)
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
  view <- fit_view(x, "posterior_recorded")
  n_samples <- length(view$args$data$sample_ids)
  n_loci <- length(view$args$data$loci)
  n_chains <- length(view$chains)
  n_draws <- length(view$chains[[1]]$posterior_recorded)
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

sample_table_fields <- function(model, x = NULL) {
  c(
    effective_coi_fields(model, x),
    relatedness_fields(model),
    if (identical(model$observation, "counts")) "within_host_evenness",
    if (isTRUE(model$biomass_dropout)) "template_biomass",
    if (model$num_populations > 1L) "population_membership"
  )
}

fit_series_fields <- function(model) {
  k_pop <- model$num_populations
  site_field <- isTRUE(model$site_field)
  fixed_labels <- isTRUE(model$fixed_labels)
  co_tx <- identical(model$within_host, "co_transmission")
  parents <- if (is.null(model$group_parents)) 0L else as.integer(model$group_parents)
  need_labels <- isTRUE(model$population_coi) ||
    (k_pop > 1L && !site_field) ||
    (k_pop > 1L && !fixed_labels) ||
    (co_tx && k_pop > 1L)
  c(
    "mean_coi",
    if (need_labels) "population_labels",
    if (k_pop > 1L && !site_field) "population_drift",
    if (site_field) {
      c("site_field_variance", "site_field_length", "site_field_nugget")
    },
    if (isTRUE(model$learned_drift_prior)) {
      c("population_drift_mean", "population_drift_concentration")
    },
    if (k_pop > 1L && !fixed_labels) "population_weights",
    if (co_tx) c("co_transmission_fraction", "co_transmission_duplication"),
    if (isTRUE(model$biomass_dropout) && isTRUE(model$has_parasite_density)) {
      "biomass_calibration"
    },
    if (isTRUE(model$eps_pos_density)) "eps_pos_density_slope",
    if (isTRUE(model$clone_sharing)) {
      c("clone_fill_rate", "clone_concentration", "founder_mismatch_rate")
    },
    if (isTRUE(model$clone_families) && parents == 0L) "group_drift"
  )
}

check_fit_fields <- function(model, x = NULL) {
  c(
    effective_coi_fields(model, x),
    # coi_cap_flags() bounds the strain count, J + B under co-transmission.
    if (identical(model$within_host, "co_transmission")) "co_transmitting",
    fit_series_fields(model)
  )
}

check_fit_args <- function(ess_min, rhat_max, prior_mass, min_occupancy,
                            lower_quantile, upper_quantile, uncertain_pairs) {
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
  one_number(uncertain_pairs, "uncertain_pairs")
  if (uncertain_pairs < 0 || uncertain_pairs != round(uncertain_pairs)) {
    stop("`uncertain_pairs` must be a non-negative whole number")
  }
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
  model <- fit_model(mcmc_results)
  rows <- empty_flags()
  for (s in seq_along(ids)) {
    chains <- lapply(mcmc_results$chains, function(chain) sample_effective_coi(chain, s, model))
    for (reason in mixing_reasons(chains, ess_min, rhat_max)) {
      rows <- rbind(rows, flag_row(ids[[s]], "effective_coi", NA_integer_, reason))
    }
  }
  rows
}

# A sample at max_coi in more than `max_coi_share` of the retained draws,
# pooled over chains: its posterior is cut off by the cap. The cap bounds
# COI, and under co-transmission the inoculations plus the co-transmitting
# ones, which `coi` alone (the inoculations) reaches only when there are
# none of the second.
coi_cap_flags <- function(mcmc_results, max_coi_share) {
  ids <- mcmc_results$args$data$sample_ids
  max_coi <- mcmc_results$sampler_args$max_coi
  co_transmission <- fit_model(mcmc_results)$within_host == "co_transmission"
  capped <- function(chain, s) {
    bound <- chain$coi[[s]]
    if (co_transmission) {
      bound <- bound + chain$co_transmitting[[s]]
    }
    bound >= max_coi
  }
  rows <- empty_flags()
  for (s in seq_along(ids)) {
    share <- mean(unlist(lapply(mcmc_results$chains, capped, s = s)))
    if (share > max_coi_share) {
      rows <- rbind(rows, flag_row(ids[[s]], "coi", NA_integer_, sprintf(
        "at max_coi (%d) in %.1f%% of draws; refit with a larger max_coi",
        as.integer(max_coi), 100 * share
      )))
    }
  }
  rows
}

# The co-carriage of the `uncertain_pairs` pairs nearest one half, flagged
# when its carriage indicator's split-R-hat across chains exceeds
# `rhat_max`. Ties keep the pairs' order. Streams `carried_clones` in two
# passes over draw blocks so a Run store never loads every chain at once.
co_carriage_flags <- function(mcmc_results, rhat_max, uncertain_pairs) {
  if (!isTRUE(fit_model(mcmc_results)$clone_sharing) || uncertain_pairs == 0) {
    return(empty_flags())
  }
  groups <- draw_blocks(mcmc_results, "carried_clones", merge_chains = FALSE)
  if (length(groups) < 2L) {
    return(empty_flags())
  }
  ids <- fit_sample_ids(mcmc_results)
  n <- length(ids)
  if (n < 2L) {
    return(empty_flags())
  }

  # Pass 1: pooled co-carriage across every selected chain.
  pooled <- co_carriage_matrix(unlist(groups, recursive = FALSE), n)
  upper <- sample_pairs(n)
  share <- pooled[upper]
  checked <- order(abs(share - 0.5))[seq_len(min(uncertain_pairs, nrow(upper)))]
  n_checked <- length(checked)
  pair_i <- upper[checked, 1L]
  pair_j <- upper[checked, 2L]

  # Pass 2: stream each chain once for the checked pairs' carriage indicators.
  n_chains <- length(groups)
  carriage <- lapply(seq_len(n_checked), function(...) vector("list", n_chains))
  for (g in seq_len(n_chains)) {
    blocks <- as_block_stream(groups[[g]])
    n_blocks <- length(blocks)
    chain_parts <- lapply(seq_len(n_checked), function(...) vector("list", n_blocks))
    for (b in seq_len(n_blocks)) {
      blk <- NULL
      cc <- NULL
      ci <- NULL
      cj <- NULL
      blk <- blocks[[b]]()
      n_b <- block_n_steps(blk)
      if (n_b > 0L) {
        cc <- blk$carried_clones
        for (p in seq_len(n_checked)) {
          ci <- cc[[pair_i[[p]]]]
          cj <- cc[[pair_j[[p]]]]
          chain_parts[[p]][[b]] <- as.numeric(vapply(
            seq_len(n_b),
            function(t) {
              a <- ci[[t]]
              b_cl <- cj[[t]]
              length(a) > 0L && length(b_cl) > 0L && any(a %in% b_cl)
            },
            logical(1)
          ))
        }
      }
      is_win <- !is.na(attr(blk, "window"))
      cc <- NULL
      ci <- NULL
      cj <- NULL
      blk <- NULL
      if (is_win && n_blocks > 1L) gc(FALSE)
    }
    for (p in seq_len(n_checked)) {
      vals <- unlist(chain_parts[[p]], use.names = FALSE)
      carriage[[p]][[g]] <- if (is.null(vals)) numeric(0) else vals
    }
  }

  rows <- empty_flags()
  for (p in seq_len(n_checked)) {
    k <- checked[[p]]
    rhat <- split_rhat(carriage[[p]])
    if (!is.na(rhat) && rhat > rhat_max) {
      rows <- rbind(rows, flag_row(ids[[pair_i[[p]]]], "co_carriage", NA_integer_, sprintf(
        "co-carriage with %s (%.3g): split-R-hat %.3f exceeds rhat_max %g",
        ids[[pair_j[[p]]]], share[[k]], rhat, rhat_max
      )))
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
  args <- mcmc_results$sampler_args
  model <- fit_model(mcmc_results)
  k_pop <- model$num_populations
  out <- list()
  # `prior` is the quantile function of a fixed prior, for the prior check.
  beta_prior <- function(a, b) function(p) stats::qbeta(p, a, b)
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

  if (model$population_coi) {
    for (k in seq_len(k_pop)) {
      out <- add("mean_coi", k, occupancy_fraction(chains, k),
          lapply(chains, function(chain) chain$mean_coi[[k]]))
    }
  } else {
    out <- add("mean_coi", NA_integer_, NA_real_,
        lapply(chains, function(chain) chain$mean_coi))
  }

  if (k_pop > 1L && !model$site_field) {
    for (k in seq_len(k_pop)) {
      out <- add("drift", k, occupancy_fraction(chains, k),
          lapply(chains, function(chain) chain$population_drift[[k]]))
    }
  }
  if (model$site_field) {
    for (nm in c("site_field_variance", "site_field_length", "site_field_nugget")) {
      out <- add(nm, NA_integer_, NA_real_, lapply(chains, `[[`, nm))
    }
  }
  if (model$learned_drift_prior) {
    out <- add("drift_prior_mean", NA_integer_, NA_real_,
        lapply(chains, `[[`, "population_drift_mean"))
    out <- add("drift_prior_concentration", NA_integer_, NA_real_,
        lapply(chains, `[[`, "population_drift_concentration"))
  }
  # Known sites' weights are their share of the samples, not a parameter.
  if (k_pop > 1L && !model$fixed_labels) {
    for (k in seq_len(k_pop)) {
      out <- add("weight", k, occupancy_fraction(chains, k),
          lapply(chains, function(chain) {
            vapply(chain$population_weights, `[[`, numeric(1), k)
          }))
    }
  }
  if (model$within_host == "co_transmission") {
    n_omega <- ncol(omega_matrix(chains[[1]]))
    for (k in seq_len(n_omega)) {
      occupied <- if (k_pop > 1L) occupancy_fraction(chains, k) else 1
      out <- add("co_transmission_fraction", k, occupied,
          lapply(chains, function(chain) omega_matrix(chain)[, k]),
          prior = beta_prior(args$omega_alpha, args$omega_beta))
      out <- add("extra_lineages", k, occupied,
          lapply(chains, function(chain) {
            omega_matrix(chain)[, k] * chain$co_transmission_duplication
          }))
    }
    out <- add("duplication_probability", NA_integer_, NA_real_,
        lapply(chains, `[[`, "co_transmission_duplication"),
        prior = beta_prior(args$psi_alpha, args$psi_beta))
  }
  if (isTRUE(model$biomass_dropout) && isTRUE(model$has_parasite_density)) {
    n_b <- length(chains[[1]]$biomass_calibration)
    cal_prior <- function(p) {
      stats::qnorm(p, mean = args$biomass_calibration_mean,
                   sd = args$biomass_calibration_sd)
    }
    for (b in seq_len(n_b)) {
      pname <- if (n_b == 1L) {
        "biomass_calibration"
      } else {
        paste0("biomass_calibration[", b, "]")
      }
      out <- add(pname, NA_integer_, NA_real_,
                 lapply(chains, function(ch) ch$biomass_calibration[[b]]),
                 prior = cal_prior)
    }
  }
  if (isTRUE(model$eps_pos_density)) {
    out <- add("eps_pos_density_slope", NA_integer_, NA_real_,
               lapply(chains, `[[`, "eps_pos_density_slope"),
               prior = function(p) {
                 stats::qnorm(p, mean = 0, sd = args$eps_pos_density_slope_sd)
               })
  }
  if (model$clone_sharing) {
    out <- add("clone_fill_rate", NA_integer_, NA_real_,
        lapply(chains, `[[`, "clone_fill_rate"),
        prior = beta_prior(args$clone_fill_alpha, args$clone_fill_beta))
    out <- add("clone_concentration", NA_integer_, NA_real_,
        lapply(chains, `[[`, "clone_concentration"),
        prior = function(p) {
          stats::qgamma(p, shape = args$clone_concentration_shape,
                        rate = args$clone_concentration_rate)
        })
    out <- add("founder_mismatch_rate", NA_integer_, NA_real_,
        lapply(chains, `[[`, "founder_mismatch_rate"),
        prior = beta_prior(args$founder_mismatch_alpha, args$founder_mismatch_beta))
  }
  # The parent law has no group drift (ADR-0017).
  if (isTRUE(model$clone_families) && model$group_parents == 0L) {
    out <- add("group_drift", NA_integer_, NA_real_,
        lapply(chains, `[[`, "group_drift"),
        prior = function(p) {
          # F rescaled onto [0, 1] from [group_drift_min, group_drift_max]
          # has the Beta prior.
          args$group_drift_min + (args$group_drift_max - args$group_drift_min) *
            stats::qbeta(p, args$group_drift_alpha, args$group_drift_beta)
        })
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

parameter_row <- function(series, draws, occupied, lower_quantile, upper_quantile) {
  qs <- draw_quantiles(unlist(draws, use.names = FALSE), lower_quantile, upper_quantile)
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
  chain_ids <- fit_chain_ids(mcmc_results)
  rows <- lapply(seq_along(mcmc_results$chains), function(i) {
    chain_rows <- lapply(series, function(s) {
      occupied <- s$occupied
      if (!is.na(s$population) && population_count(mcmc_results) > 1L) {
        occupied <- occupancy_fraction(mcmc_results$chains[i], s$population)
      }
      parameter_row(s, s$chains[i], occupied, lower_quantile, upper_quantile)
    })
    out <- do.call(rbind, chain_rows)
    out$chain <- chain_ids[[i]]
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
    qs <- draw_quantiles(unlist(series$chains, use.names = FALSE),
                         lower_quantile, upper_quantile)
    tail <- (1 - prior_mass) / 2
    prior_lo <- series$prior(tail)
    prior_hi <- series$prior(1 - tail)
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
  model <- fit_model(mcmc_results)
  quantities <- sample_quantities(model)
  columns <- lapply(names(quantities), function(prefix) {
    summarize_sample_draws(mcmc_results, prefix, quantities[[prefix]],
                           lower_quantile, upper_quantile, merge_chains)
  })
  if (model$observation == "counts") {
    columns <- c(columns, list(
      summarize_recovered_mass(mcmc_results, lower_quantile, upper_quantile,
                               merge_chains),
      summarize_sample_draws(mcmc_results, "evenness",
                             function(chain, s) chain$within_host_evenness[[s]],
                             lower_quantile, upper_quantile, merge_chains)
    ))
  }
  if (isTRUE(model$biomass_dropout)) {
    columns <- c(columns, list(
      summarize_template_biomass(mcmc_results, lower_quantile, upper_quantile,
                                 merge_chains)
    ))
  }
  if (model$num_populations > 1L) {
    columns <- c(columns, list(membership_columns(mcmc_results, merge_chains)))
  }
  # Every piece has one row per sample, in sample order, chain by chain.
  samples <- Reduce(function(a, b) cbind(a, drop_join_keys(b)), columns[-1], columns[[1]])
  rownames(samples) <- NULL
  samples
}

# The per-sample quantities the sample table reports, by column prefix, each
# with the function that gives a sample's draws in one chain. Under
# co-transmission COI is inoculations and the strain count is reported
# beside it. Evenness, under the count model, follows the recovered mass.
sample_quantities <- function(model) {
  out <- list(effective_coi = function(chain, s) sample_effective_coi(chain, s, model))
  if (model$within_host == "co_transmission") {
    out$inoculations <- function(chain, s) chain$coi[[s]]
    out$relatedness <- function(chain, s) chain$relatedness[[s]]
    out$strain_count <- function(chain, s) strain_count(chain, s, model)
  } else {
    out$coi <- function(chain, s) chain$coi[[s]]
    if (model$within_host == "related_strains") {
      out$relatedness <- function(chain, s) multi_strain_relatedness(chain, s, model)
    }
  }
  out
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
