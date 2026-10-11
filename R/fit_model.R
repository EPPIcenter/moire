# What a fit was run with. `fit$args` holds the arguments as passed, which is
# not always what ran (count_observation = NULL, population_coi with one
# population), so summaries ask fit_model() instead, and never test which
# fields a chain happens to carry. design/fit-object.md describes the fields.

# The resolved model of a run, from run_mcmc()'s argument list after
# defaulting, and the chains it returned (NULL before the run, when the
# label interval the sampler will choose is not known yet).
resolved_fit_model <- function(mcmc_args, chains = NULL) {
  k <- as.integer(mcmc_args$num_populations)
  list(
    within_host = within_host_model(mcmc_args$co_transmission,
                                    mcmc_args$allow_relatedness),
    observation = if (isTRUE(mcmc_args$count_observation)) "counts" else "binary",
    num_populations = k,
    population_coi = isTRUE(mcmc_args$population_coi),
    learned_drift_prior = k > 1 && isTRUE(mcmc_args$hierarchical_drift),
    sampled_ancestor = k > 1 && isTRUE(mcmc_args$sample_ancestral),
    spatial = isTRUE(mcmc_args$spatial),
    thin = max(1L, as.integer(mcmc_args$thin)),
    label_gibbs_interval = gibbs_interval_used(chains)
  )
}

# The within-host model, named as the lineage-count law it uses
# (src/lineage_law.h).
within_host_model <- function(co_transmission, allow_relatedness) {
  if (isTRUE(co_transmission)) {
    "co_transmission"
  } else if (isTRUE(allow_relatedness)) {
    "related_strains"
  } else {
    "independent_strains"
  }
}

# The Gibbs label pass cadence in force after burn-in, which the sampler
# chooses when label_gibbs_interval = "auto".
gibbs_interval_used <- function(chains) {
  if (!length(chains)) {
    return(NA_integer_)
  }
  schedule <- chains[[1]]$label_schedule
  if (!length(schedule)) {
    return(NA_integer_)
  }
  as.integer(schedule[[1]][["gibbs_interval"]])
}

#' @noRd
fit_model <- function(mcmc_results) {
  if (!is.null(mcmc_results$model)) {
    return(mcmc_results$model)
  }
  inferred_fit_model(mcmc_results)
}

# Fits saved before fit$model existed: the same descriptor, read from the
# fields each option adds. The only place that tests field presence.
inferred_fit_model <- function(mcmc_results) {
  args <- mcmc_results$args
  chain <- mcmc_results$chains[[1]]
  k <- if (is.null(args$num_populations)) 1L else as.integer(args$num_populations)
  allow_relatedness <- if (is.null(args$allow_relatedness)) TRUE else args$allow_relatedness
  list(
    within_host = within_host_model(!is.null(chain$co_transmitting), allow_relatedness),
    observation = if (is.null(chain$within_host_evenness)) "binary" else "counts",
    num_populations = k,
    population_coi = is.list(chain$lam_coi),
    learned_drift_prior = k > 1 && length(chain$population_drift_mean) > 0,
    sampled_ancestor = k > 1 && length(chain$ancestral_freqs) > 0,
    spatial = isTRUE(args$spatial),
    thin = if (is.null(args$thin)) 1L else max(1L, as.integer(args$thin)),
    label_gibbs_interval = gibbs_interval_used(mcmc_results$chains)
  )
}

# Fields indexed by population that relabelling permutes, with their layout:
#   per_population  list over populations of numeric over steps
#   per_step        list over steps of numeric over populations
#   tables          list over populations of list over loci of list over steps
# Labels and membership are permuted separately: labels map through the
# permutation, membership is a per-sample per_step field.
population_fields <- function(model) {
  fields <- c(
    population_weights = "per_step",
    population_drift = "per_population",
    allele_freqs = "tables"
  )
  if (model$population_coi) {
    fields <- c(fields, lam_coi = "per_population", mean_coi = "per_population")
  }
  if (model$within_host == "co_transmission") {
    fields <- c(fields, co_transmission_fraction = "per_population")
  }
  fields
}

# A sample's strain count at each recorded step: COI, or under
# co-transmission the inoculations plus the co-transmitting ones.
strain_count <- function(chain, sample, model) {
  if (model$within_host == "co_transmission") {
    chain$coi[[sample]] + chain$co_transmitting[[sample]]
  } else {
    chain$coi[[sample]]
  }
}

new_moire_fit <- function(chains, args, model, sampler_args, seed = NULL,
                          chain_seeds = NULL, runtime = NULL) {
  structure(
    list(
      runtime = runtime, chains = chains, args = args, seed = seed,
      chain_seeds = chain_seeds, model = model, sampler_args = sampler_args
    ),
    class = "moire_fit"
  )
}
