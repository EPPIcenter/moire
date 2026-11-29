# Posterior summaries of draws and the draw-view seam. Every summary asks
# fit_view() for the chain fields it reads before reading any draws; the
# quantile and per-chain helpers decide pooling, quantiles, and undefined
# draws once.

# Chain fields the model holds, by the names in design/fit-object.md, plus
# the virtual field `posterior_recorded`.
model_chain_fields <- function(model) {
  k_pop <- model$num_populations
  families <- isTRUE(model$clone_families)
  parents <- if (is.null(model$group_parents)) 0L else as.integer(model$group_parents)
  c(
    "posterior_recorded",
    "llik_burnin", "llik_sample", "prior_burnin", "prior_sample",
    "posterior_burnin", "posterior_sample", "data_llik",
    "coi", "lam_coi", "mean_coi",
    "allele_freqs", "eps_neg", "eps_pos", "relatedness",
    "latent_genotypes",
    "population_labels", "population_membership", "population_weights",
    "observed_coi",
    "swap_store", "swap_acceptances", "swap_barriers", "temp_gradient",
    "acceptance_rates", "sampling_variances", "label_schedule",
    "max_runtime_reached", "total_runtime",
    if (k_pop > 1L && !isTRUE(model$site_field)) "population_drift",
    if (isTRUE(model$learned_drift_prior)) {
      c("population_drift_mean", "population_drift_concentration")
    },
    if (isTRUE(model$sampled_ancestor)) "ancestral_freqs",
    if (isTRUE(model$site_field)) {
      c("site_field_variance", "site_field_length", "site_field_nugget")
    },
    if (identical(model$observation, "counts")) {
      c("within_host_evenness", "evenness_log_mean", "evenness_log_sd")
    },
    if (identical(model$within_host, "co_transmission")) {
      c("co_transmitting", "co_transmission_fraction", "co_transmission_duplication")
    },
    if (isTRUE(model$clone_sharing)) {
      c("carried_clones", "clone_founders", "clone_fill_rate",
        "clone_concentration", "founder_mismatch_rate")
    },
    if (families) c("clone_family", "family_joining_rate"),
    if (families && parents == 0L) "group_drift",
    if (families && parents == 2L) "clone_parent_likeness",
    if (isTRUE(model$parent_sides)) {
      c("clone_side", "member_side_rate", "partial_side_rate")
    },
    if (isTRUE(model$free_origin)) c("clone_origin", "clone_outsider_origin"),
    if (isTRUE(model$free_origin) && isTRUE(model$descent_share)) "outsider_local_rate",
    if (isTRUE(model$descent_share)) {
      c("clone_descent_share", "clone_partial", "partial_member_rate")
    },
    if (isTRUE(model$outcross)) "clone_outcross"
  )
}

# Return a moire_fit whose chains hold at least `fields` (the names in
# design/fit-object.md, plus the virtual field `posterior_recorded`). For an
# in-memory moire_fit this checks every requested field against the model and
# chains and returns `x` (attaching `posterior_recorded` only when requested).
fit_view <- function(x, fields) {
  model <- fit_model(x)
  if (!is.character(fields) || anyNA(fields)) {
    stop("`fields` must be a character vector of chain field names", call. = FALSE)
  }
  fields <- unique(fields)
  invalid <- setdiff(fields, model_chain_fields(model))
  if (length(invalid)) {
    stop(
      "fit does not hold field(s) for its model: ",
      paste(invalid, collapse = ", "),
      call. = FALSE
    )
  }
  if (inherits(x, "moire_store")) {
    return(store_fit_view(x, fields, model))
  }
  need_posterior <- "posterior_recorded" %in% fields
  stored <- setdiff(fields, "posterior_recorded")
  for (i in seq_along(x$chains)) {
    chain <- x$chains[[i]]
    missing <- stored[vapply(stored, function(f) is.null(chain[[f]]), logical(1))]
    if (need_posterior && is.null(chain$posterior_recorded) &&
        is.null(chain$posterior_sample)) {
      missing <- c(missing, "posterior_recorded")
    }
    if (length(missing)) {
      stop(
        "chain ", i, " is missing field(s): ",
        paste(missing, collapse = ", "),
        call. = FALSE
      )
    }
  }
  if (need_posterior) {
    thin <- model$thin
    x$chains <- lapply(x$chains, function(chain) {
      if (is.null(chain$posterior_recorded)) {
        chain$posterior_recorded <- recorded_posterior(chain, thin)
      }
      chain
    })
  }
  x
}

# Lower, median and upper quantiles and the mean of one vector of draws,
# over its finite draws; NA when there are none (the relatedness of a sample
# that never has two strains).
draw_quantiles <- function(x, lower_quantile, upper_quantile) {
  x <- x[is.finite(x)]
  if (!length(x)) {
    return(c(NA_real_, NA_real_, NA_real_, NA_real_))
  }
  c(stats::quantile(x, c(lower_quantile, 0.5, upper_quantile), names = FALSE),
    mean(x))
}

# One row per element of `draws` (a list of draw vectors), with columns
# post_<prefix>_lower, _med, _upper and _mean.
summarize_draws <- function(draws, prefix, lower_quantile, upper_quantile) {
  qs <- vapply(draws, draw_quantiles, numeric(4), lower_quantile, upper_quantile)
  out <- as.data.frame(matrix(qs, ncol = 4, byrow = TRUE))
  names(out) <- paste0("post_", prefix, c("_lower", "_med", "_upper", "_mean"))
  out
}

# Apply `fn(chains)` to all chains pooled (merge_chains) or to each chain
# alone, row-binding the results with a chain column.
per_chain <- function(mcmc_results, fn, merge_chains) {
  if (merge_chains) {
    return(fn(mcmc_results$chains))
  }
  do.call(rbind, lapply(seq_along(mcmc_results$chains), function(i) {
    out <- fn(mcmc_results$chains[i])
    out$chain <- i
    out
  }))
}

# One row per sample: `extract(chain, sample)` gives that sample's draws in
# one chain.
summarize_sample_draws <- function(mcmc_results, prefix, extract,
                                   lower_quantile, upper_quantile, merge_chains) {
  ids <- mcmc_results$args$data$sample_ids
  per_chain(mcmc_results, function(chains) {
    draws <- lapply(seq_along(ids), function(s) {
      unlist(lapply(chains, extract, s), use.names = FALSE)
    })
    cbind(
      data.frame(sample_id = ids, stringsAsFactors = FALSE),
      summarize_draws(draws, prefix, lower_quantile, upper_quantile)
    )
  }, merge_chains)
}

# One row per locus: `extract(chain, locus)` gives that locus's draws in one
# chain.
summarize_locus_draws <- function(mcmc_results, prefix, extract,
                                  lower_quantile, upper_quantile, merge_chains) {
  loci <- mcmc_results$args$data$loci
  per_chain(mcmc_results, function(chains) {
    draws <- lapply(seq_along(loci), function(l) {
      unlist(lapply(chains, extract, l), use.names = FALSE)
    })
    cbind(
      data.frame(locus = loci, stringsAsFactors = FALSE),
      summarize_draws(draws, prefix, lower_quantile, upper_quantile)
    )
  }, merge_chains)
}
