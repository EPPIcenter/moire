#' Align population labels across MCMC steps and chains
#'
#' @details Population labels are exchangeable: nothing in the model
#'  distinguishes population 1 from population 2, so a chain can swap labels
#'  between steps and two chains can use different labellings for the same
#'  partition. This aligns every recorded step to a pivot allocation by the
#'  equivalence-classes-representatives method of Papastamoulis and
#'  Iliopoulos (2010): for each step the permutation of labels that agrees
#'  with the pivot on the most samples is found (a linear assignment problem) and
#'  applied to that step's labels, membership probabilities, mixing weights,
#'  drifts and allele-frequency tables. The pivot is the allocation at the recorded draw of
#'  highest log posterior over all chains unless one is supplied.
#'
#'  The summary functions call this themselves, so it is only needed
#'  directly to relabel once and reuse, or to supply a pivot. Acceptance
#'  rates and sampling variances are accumulated over the run and cannot be
#'  aligned; they are left as they are.
#'
#' @export
#'
#' @param mcmc_results Result of calling run_mcmc() with
#'  `num_populations > 1`
#' @param pivot Optional integer vector of 1-based labels, one per sample,
#'  to align to. Defaults to the allocation at the step of highest log
#'  posterior.
#'
#' @return `mcmc_results` with every chain's population-indexed output
#'  relabelled, and `pivot` set to the pivot allocation used.
#'
#' @references Papastamoulis, P. and Iliopoulos, G. (2010). An artificial
#'  allocations based solution to the label switching problem in Bayesian
#'  analysis of mixtures of distributions. Journal of Computational and
#'  Graphical Statistics 19, 313--331.
relabel_populations <- function(mcmc_results, pivot = NULL) {
  model <- fit_model(mcmc_results)
  num_populations <- model$num_populations
  if (num_populations < 2) {
    return(mcmc_results)
  }
  if (inherits(mcmc_results, "moire_store")) {
    if (isTRUE(model$fixed_labels)) {
      return(mcmc_results)
    }
    return(relabel_store(mcmc_results, pivot = pivot))
  }
  if (is.null(pivot)) {
    pivot <- map_allocation(mcmc_results)
  }
  mcmc_results <- fit_view(mcmc_results, relabel_fields(model))
  pivot <- as.integer(pivot)
  if (length(pivot) != length(mcmc_results$args$data$sample_ids) ||
    anyNA(pivot) || any(pivot < 1L | pivot > num_populations)) {
    stop("`pivot` must give one label in 1..num_populations per sample")
  }
  mcmc_results$chains <- lapply(mcmc_results$chains, relabel_chain, pivot = pivot,
                                num_populations = num_populations,
                                model = model)
  mcmc_results$pivot <- pivot
  mcmc_results
}

relabel_fields <- function(model) {
  c("population_labels", "population_membership", names(population_fields(model)))
}

population_count <- function(mcmc_results) {
  fit_model(mcmc_results)$num_populations
}

# Labels of one chain as a [step x sample] integer matrix.
label_matrix <- function(chain) {
  do.call(cbind, lapply(chain$population_labels, as.integer))
}

# Log posterior at the recorded draws. The sampler records it every sweep
# and the draws every thin-th sweep, from the first.
recorded_posterior <- function(chain, thin) {
  thin <- max(1L, as.integer(thin))
  n <- length(chain$posterior_sample)
  if (n == 0L) {
    return(numeric(0))
  }
  chain$posterior_sample[seq(1L, n, by = thin)]
}

# Allocation at the recorded draw of highest log posterior across chains.
map_allocation <- function(mcmc_results) {
  view <- fit_view(mcmc_results, c("population_labels", "posterior_recorded"))
  best <- lapply(view$chains, function(chain) {
    posterior <- chain$posterior_recorded
    step <- which.max(posterior)
    list(value = posterior[step], labels = label_matrix(chain)[step, ])
  })
  best[[which.max(sapply(best, `[[`, "value"))]]$labels
}

relabel_chain <- function(chain, pivot, num_populations, model) {
  labels <- label_matrix(chain)
  num_steps <- nrow(labels)
  perms <- matrix(0L, num_steps, num_populations)
  for (t in seq_len(num_steps)) {
    perms[t, ] <- best_permutation(labels[t, ], pivot, num_populations)
  }
  identity <- all(perms == rep(seq_len(num_populations), each = num_steps))
  if (identity) {
    return(chain)
  }

  new_labels <- labels
  for (t in seq_len(num_steps)) {
    new_labels[t, ] <- perms[t, labels[t, ]]
  }
  chain$population_labels <- lapply(seq_len(ncol(labels)), function(i) new_labels[, i])

  # A permutation p sends old label k to new label p[k]; a vector indexed by
  # population is reordered so that entry p[k] holds the old entry k.
  inverse <- t(apply(perms, 1, order))
  chain$population_membership <- lapply(chain$population_membership, function(per_sample) {
    permute_population_field(per_sample, "per_step", inverse, num_populations)
  })
  fields <- population_fields(model)
  for (field in names(fields)) {
    if (length(chain[[field]])) {
      chain[[field]] <- permute_population_field(chain[[field]], fields[[field]],
                                                 inverse, num_populations)
    }
  }
  chain
}

# Reorders one population-indexed field step by step; `layout` is as in
# population_fields().
permute_population_field <- function(x, layout, inverse, num_populations) {
  num_steps <- nrow(inverse)
  switch(layout,
    per_step = lapply(seq_len(num_steps), function(t) x[[t]][inverse[t, ]]),
    per_population = {
      by_step <- do.call(cbind, x)
      by_step <- t(sapply(seq_len(num_steps), function(t) by_step[t, inverse[t, ]]))
      lapply(seq_len(num_populations), function(k) by_step[, k])
    },
    tables = lapply(seq_len(num_populations), function(k_new) {
      lapply(seq_along(x[[1]]), function(l) {
        lapply(seq_len(num_steps), function(t) x[[inverse[t, k_new]]][[l]][[t]])
      })
    }),
    stop("unknown population field layout: ", layout)
  )
}

# Permutation p (new label for each old label) maximising the number of
# samples on which p[labels] agrees with pivot.
best_permutation <- function(labels, pivot, num_populations) {
  agreement <- matrix(0, num_populations, num_populations)
  counts <- table(factor(labels, levels = seq_len(num_populations)),
                  factor(pivot, levels = seq_len(num_populations)))
  agreement[] <- counts
  hungarian(-agreement)
}

# Minimum-cost assignment of rows to columns of a square matrix, returning
# the column assigned to each row. O(n^3); n is the number of populations.
hungarian <- function(cost) {
  n <- nrow(cost)
  # Columns are indexed 1..n+1 with column 1 a dummy, so that index j + 1
  # stands for real column j.
  u <- numeric(n + 1)
  v <- numeric(n + 1)
  p <- integer(n + 1)
  way <- integer(n + 1)
  for (i in seq_len(n)) {
    p[1] <- i
    j0 <- 1L
    minv <- rep(Inf, n + 1)
    used <- rep(FALSE, n + 1)
    repeat {
      used[j0] <- TRUE
      i0 <- p[j0]
      delta <- Inf
      j1 <- 0L
      for (j in 2:(n + 1)) {
        if (!used[j]) {
          cur <- cost[i0, j - 1] - u[i0] - v[j]
          if (cur < minv[j]) {
            minv[j] <- cur
            way[j] <- j0
          }
          if (minv[j] < delta) {
            delta <- minv[j]
            j1 <- j
          }
        }
      }
      for (j in seq_len(n + 1)) {
        if (used[j]) {
          if (p[j] > 0) u[p[j]] <- u[p[j]] + delta
          v[j] <- v[j] - delta
        } else {
          minv[j] <- minv[j] - delta
        }
      }
      j0 <- j1
      if (p[j0] == 0L) break
    }
    repeat {
      j1 <- way[j0]
      p[j0] <- p[j1]
      j0 <- j1
      if (j0 == 1L) break
    }
  }
  assignment <- integer(n)
  for (j in 2:(n + 1)) {
    assignment[p[j]] <- j - 1L
  }
  assignment
}

# Relabel unless already done (pivot recorded) or labels are fixed / K = 1.
ensure_relabeled <- function(mcmc_results) {
  model <- fit_model(mcmc_results)
  if (model$num_populations < 2L || isTRUE(model$fixed_labels)) {
    return(mcmc_results)
  }
  if (inherits(mcmc_results, "moire_store")) {
    return(ensure_store_relabeled(mcmc_results))
  }
  if (is.null(mcmc_results$pivot)) {
    relabel_populations(mcmc_results)
  } else {
    mcmc_results
  }
}

#' Summarize population membership
#'
#' @details Posterior probability that each sample belongs to each
#'  population, averaged over recorded steps (and chains) after aligning
#'  labels with [relabel_populations()]. On Gibbs sweeps each step contributes
#'  the normalised label conditional; on Metropolized sweeps it contributes the
#'  sampled label (see `label_gibbs_interval` in [run_mcmc()]).
#'
#' @export
#'
#' @param mcmc_results Result of calling run_mcmc() with
#'  `num_populations > 1`
#' @param merge_chains boolean indicating that all chain results should be
#'  merged
#'
#' @return Data frame with one row per sample and population (per chain if
#'  `merge_chains` is `FALSE`): `sample_id`, `population`, `post_prob`, and
#'  `modal` marking the population of highest posterior probability for
#'  the sample.
#'
#' @examples
#' \dontrun{
#' res <- run_mcmc(simulated_data, num_populations = 3,
#'                 burnin = 100, samples_per_chain = 100)
#' membership <- summarize_population_membership(res)
#' subset(membership, modal)
#' }
summarize_population_membership <- function(mcmc_results, merge_chains = TRUE) {
  check_populations(mcmc_results)
  mcmc_results <- ensure_relabeled(mcmc_results)
  if (use_store_sql(mcmc_results)) {
    return(sql_summarize_population_membership(mcmc_results, merge_chains))
  }
  mcmc_results <- fit_view(mcmc_results, "population_membership")
  sample_ids <- mcmc_results$args$data$sample_ids
  num_populations <- population_count(mcmc_results)
  per_chain(mcmc_results, function(chains) {
    probs <- Reduce(`+`, lapply(chains, function(chain) {
      t(sapply(chain$population_membership, function(per_sample) {
        Reduce(`+`, per_sample) / length(per_sample)
      }))
    })) / length(chains)
    modal <- apply(probs, 1, which.max)
    data.frame(
      sample_id = rep(sample_ids, times = num_populations),
      population = rep(seq_len(num_populations), each = length(sample_ids)),
      post_prob = as.vector(probs),
      modal = as.vector(probs == probs[cbind(seq_along(modal), modal)])
    )
  }, merge_chains)
}

#' @describeIn summarize_population_membership Deprecated name, from when
#'  membership was called assignment.
#' @export
summarize_population_assignments <- function(mcmc_results, merge_chains = TRUE) {
  warning("`summarize_population_assignments()` is deprecated; use ",
          "`summarize_population_membership()`.", call. = FALSE)
  summarize_population_membership(mcmc_results, merge_chains)
}

#' Summarize population mixing weights
#'
#' @details Posterior summaries of the mixing weight of each population and
#'  the fraction of recorded steps in which it had at least one member,
#'  after aligning labels with [relabel_populations()]. Spare populations,
#'  occupied in few steps, are the surplus of an overfitted mixture;
#'  [check_fit()] skips those below `min_occupancy`.
#'
#' @export
#'
#' @inheritParams summarize_population_assignments
#' @param lower_quantile The lower quantile of the posterior distribution to
#'  return
#' @param upper_quantile The upper quantile of the posterior distribution to
#'  return
#'
#' @return Data frame with one row per population (per chain if
#'  `merge_chains` is `FALSE`): posterior quantiles and mean of the weight
#'  and `post_occupied`, the fraction of steps with at least one member.
summarize_population_weights <- function(mcmc_results, lower_quantile = .025,
                                         upper_quantile = .975, merge_chains = TRUE) {
  check_populations(mcmc_results)
  mcmc_results <- ensure_relabeled(mcmc_results)
  if (use_store_sql(mcmc_results)) {
    return(sql_summarize_population_weights(mcmc_results, lower_quantile,
                                            upper_quantile, merge_chains))
  }
  mcmc_results <- fit_view(mcmc_results, c("population_weights", "population_labels"))
  num_populations <- population_count(mcmc_results)
  per_chain(mcmc_results, function(chains) {
    weights <- do.call(rbind, lapply(chains, function(chain) do.call(rbind, chain$population_weights)))
    labels <- do.call(rbind, lapply(chains, label_matrix))
    occupied <- sapply(seq_len(num_populations), function(k) mean(rowSums(labels == k) > 0))
    out <- summarize_draws(lapply(seq_len(num_populations), function(k) weights[, k]), "weight",
                           lower_quantile, upper_quantile)
    cbind(data.frame(population = seq_len(num_populations)), out, post_occupied = occupied)
  }, merge_chains)
}

#' Summarize population drift
#'
#' @details Posterior summaries of each population's drift \eqn{F_k} from
#'  the ancestral allele-frequency table, after aligning labels with
#'  [relabel_populations()]. Steps at which a population had no members
#'  are excluded, since its drift is then a draw from the prior. With
#'  `hierarchical_drift = TRUE` the learned prior's mean and concentration
#'  are summarised as `post_drift_prior_mean_*` and
#'  `post_drift_prior_concentration_*`, repeated on every row.
#'
#' @export
#'
#' @inheritParams summarize_population_weights
#'
#' @return Data frame with one row per population (per chain if
#'  `merge_chains` is `FALSE`) giving posterior quantiles and mean of the
#'  drift over steps with members, and `n_steps_occupied`.
summarize_population_drift <- function(mcmc_results, lower_quantile = .025,
                                       upper_quantile = .975, merge_chains = TRUE) {
  check_populations(mcmc_results)
  mcmc_results <- ensure_relabeled(mcmc_results)
  model <- fit_model(mcmc_results)
  if (use_store_sql(mcmc_results)) {
    return(sql_summarize_population_drift(mcmc_results, model, lower_quantile,
                                          upper_quantile, merge_chains))
  }
  fields <- c(
    "population_drift", "population_labels",
    if (isTRUE(model$learned_drift_prior)) {
      c("population_drift_mean", "population_drift_concentration")
    }
  )
  mcmc_results <- fit_view(mcmc_results, fields)
  num_populations <- model$num_populations
  per_chain(mcmc_results, function(chains) {
    drift <- do.call(rbind, lapply(chains, function(chain) do.call(cbind, chain$population_drift)))
    labels <- do.call(rbind, lapply(chains, label_matrix))
    draws <- lapply(seq_len(num_populations), function(k) {
      d <- drift[, k]
      d[rowSums(labels == k) == 0] <- NA
      d
    })
    out <- cbind(
      data.frame(population = seq_len(num_populations)),
      summarize_draws(draws, "drift", lower_quantile, upper_quantile),
      n_steps_occupied = sapply(draws, function(d) sum(!is.na(d)))
    )
    if (fit_model(mcmc_results)$learned_drift_prior) {
      hyper <- cbind(
        summarize_draws(list(unlist(lapply(chains, `[[`, "population_drift_mean"))),
                        "drift_prior_mean", lower_quantile, upper_quantile),
        summarize_draws(list(unlist(lapply(chains, `[[`, "population_drift_concentration"))),
                        "drift_prior_concentration", lower_quantile, upper_quantile)
      )
      out <- cbind(out, hyper[rep(1, num_populations), , drop = FALSE])
      rownames(out) <- NULL
    }
    out
  }, merge_chains)
}

#' Summarize co-transmission
#'
#' @details The co-transmission fraction \eqn{\omega_k}: the probability
#'  that an inoculation carried co-transmitted siblings rather than a single
#'  strain, per population. This is exploratory: it has not passed a predictive
#'  check on real data. It is the output of `run_mcmc(co_transmission = TRUE)`; with one population it is one row.
#'  The shared duplication probability \eqn{\psi} is carried alongside,
#'  since the two trade off in the mean lineage count and the pair should be
#'  read together.
#'
#'  Per-sample evidence is much weaker than the population fraction: report
#'  `post_co_transmitting_mean` as an expected count, never as a call on
#'  whether a given infection was co-transmitted.
#'  [summarize_fit()] reports the fraction, the duplication probability,
#'  and their product. [check_fit()] flags either one when its posterior
#'  interval still covers the middle of its prior.
#'
#'  Three further preconditions. Multiallelic markers: on biallelic data both this
#'  and the COI are biased, because \eqn{B \le J} ties the strain count to
#'  the inoculation count and the data cannot pin either. Population
#'  structure must be modelled where it exists, since drift and within-host
#'  co-transmission both make alleles co-occur and a single table has
#'  nowhere but \eqn{\omega} to put the sharing: at \eqn{F_{ST} = 0.15} a
#'  one-population fit reads \eqn{\omega = 0.4} as 0.57, which
#'  `num_populations = 2` brings back to 0.46. And the error rates must
#'  reflect the assay: an extra observed allele is either a false positive
#'  or a lineage, and the data cannot say which, so the prior decides.
#'  [run_mcmc()] centres false positives at 0.005 expected per locus and
#'  false negatives at 0.1; a flat `Beta(1, 1)` prior on the same range
#'  read a simulated \eqn{\omega = 0.6} with 1% false positives as 0.38.
#'  Prefer understating dropout to overstating it; see "Error rate priors"
#'  in [run_mcmc()].
#'
#' @export
#'
#' @inheritParams summarize_population_weights
#'
#' @return Data frame with one row per population (per chain if
#'  `merge_chains` is `FALSE`): `population`, posterior quantiles and mean
#'  of the co-transmission fraction, of the shared duplication probability,
#'  and `n_steps_occupied`.
#'
#' @examples
#' \dontrun{
#' res <- run_mcmc(sim, co_transmission = TRUE,
#'                 burnin = 500, samples_per_chain = 500)
#' summarize_co_transmission(res)
#' }
summarize_co_transmission <- function(mcmc_results, lower_quantile = .025,
                                      upper_quantile = .975,
                                      merge_chains = TRUE) {
  model <- fit_model(mcmc_results)
  if (model$within_host != "co_transmission") {
    stop("these results were not fit with `co_transmission = TRUE`")
  }
  num_populations <- model$num_populations
  if (num_populations > 1) {
    mcmc_results <- ensure_relabeled(mcmc_results)
  }
  if (use_store_sql(mcmc_results)) {
    return(sql_summarize_co_transmission(mcmc_results, model, lower_quantile,
                                         upper_quantile, merge_chains))
  }
  fields <- c(
    "co_transmission_fraction", "co_transmission_duplication",
    if (num_populations > 1L) "population_labels"
  )
  mcmc_results <- fit_view(mcmc_results, fields)
  per_chain(mcmc_results, function(chains) {
    omega <- do.call(rbind, lapply(chains, function(chain) {
      do.call(cbind, chain$co_transmission_fraction)
    }))
    draws <- lapply(seq_len(num_populations), function(k) omega[, k])
    if (num_populations > 1) {
      labels <- do.call(rbind, lapply(chains, label_matrix))
      draws <- lapply(seq_len(num_populations), function(k) {
        d <- omega[, k]
        d[rowSums(labels == k) == 0] <- NA
        d
      })
    }
    psi <- unlist(lapply(chains, `[[`, "co_transmission_duplication"))
    out <- cbind(
      data.frame(population = seq_len(num_populations)),
      summarize_draws(draws, "co_transmission_fraction",
                      lower_quantile, upper_quantile),
      summarize_draws(list(psi), "duplication",
                      lower_quantile, upper_quantile)[
        rep(1, num_populations), , drop = FALSE],
      n_steps_occupied = sapply(draws, function(d) sum(!is.na(d)))
    )
    rownames(out) <- NULL
    out
  }, merge_chains)
}

#' Summarize complexity of infection by population
#'
#' @details At each recorded step, the average COI of the samples currently
#'  in each population; summarised over steps (and chains) after aligning
#'  labels with [relabel_populations()]. Steps at which a population had no
#'  members are excluded. This is not the mean COI of the prior: with
#'  `population_coi = TRUE` that is the `mean_coi` row of [summarize_fit()]'s
#'  parameter table. Under co-transmission it averages inoculations.
#'
#' @export
#'
#' @inheritParams summarize_population_weights
#'
#' @return Data frame with one row per population (per chain if
#'  `merge_chains` is `FALSE`): `post_population_coi_lower`, `_med`,
#'  `_upper` and `_mean` summarise that average, and `n_steps_occupied`
#'  counts the steps with members.
summarize_population_coi <- function(mcmc_results, lower_quantile = .025,
                                     upper_quantile = .975, merge_chains = TRUE) {
  check_populations(mcmc_results)
  mcmc_results <- ensure_relabeled(mcmc_results)
  if (use_store_sql(mcmc_results)) {
    return(sql_summarize_population_coi(mcmc_results, lower_quantile,
                                        upper_quantile, merge_chains))
  }
  mcmc_results <- fit_view(mcmc_results, c("population_labels", "coi"))
  num_populations <- population_count(mcmc_results)
  per_chain(mcmc_results, function(chains) {
    draws <- lapply(seq_len(num_populations), function(k) {
      unlist(lapply(chains, function(chain) {
        labels <- label_matrix(chain)
        coi <- do.call(cbind, chain$coi)
        sapply(seq_len(nrow(labels)), function(t) {
          members <- labels[t, ] == k
          if (any(members)) mean(coi[t, members]) else NA_real_
        })
      }))
    })
    cbind(
      data.frame(population = seq_len(num_populations)),
      summarize_draws(draws, "population_coi", lower_quantile, upper_quantile),
      n_steps_occupied = sapply(draws, function(d) sum(!is.na(d)))
    )
  }, merge_chains)
}

#' Summarize ancestral allele frequencies
#'
#' @details Posterior summaries of the shared ancestral allele-frequency
#'  table of the F-model, in the same form as [summarize_allele_freqs()].
#'  Requires a run with `num_populations > 1` and `sample_ancestral = TRUE`.
#'
#' @export
#'
#' @inheritParams summarize_population_weights
#'
#' @return Data frame with one row per allele (per chain if `merge_chains`
#'  is `FALSE`) giving posterior quantiles and mean of its ancestral
#'  frequency.
summarize_ancestral_freqs <- function(mcmc_results, lower_quantile = .025,
                                      upper_quantile = .975, merge_chains = TRUE) {
  check_populations(mcmc_results)
  if (!fit_model(mcmc_results)$sampled_ancestor) {
    stop("no ancestral table was sampled; run with `sample_ancestral = TRUE`")
  }
  if (use_store_sql(mcmc_results)) {
    return(sql_summarize_ancestral_freqs(mcmc_results, lower_quantile,
                                         upper_quantile, merge_chains))
  }
  mcmc_results <- fit_view(mcmc_results, "ancestral_freqs")
  mcmc_results$chains <- lapply(mcmc_results$chains, function(chain) {
    chain$allele_freqs <- chain$ancestral_freqs
    chain
  })
  summarize_allele_freqs_impl(mcmc_results, lower_quantile = lower_quantile,
                              upper_quantile = upper_quantile, merge_chains = merge_chains)
}

check_populations <- function(mcmc_results) {
  if (population_count(mcmc_results) < 2) {
    stop("this summary needs a run with `num_populations > 1`")
  }
}
