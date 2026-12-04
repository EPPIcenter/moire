# What a fit was run with. `fit$args` holds the arguments as passed, which is
# not always what ran (count_observation = NULL, population_coi with one
# population), so summaries ask fit_model() for the model and read values
# from `fit$sampler_args`, and never test which fields a chain happens to
# carry. design/fit-object.md describes the fields.

# The resolved model of a run, from run_mcmc()'s argument list after
# defaulting, and the chains it returned (NULL before the run, when the
# label interval the sampler will choose is not known yet).
resolved_fit_model <- function(mcmc_args, chains = NULL) {
  k <- as.integer(mcmc_args$num_populations)
  list(
    within_host = within_host_model(mcmc_args$co_transmission,
                                    mcmc_args$allow_relatedness),
    observation = if (isTRUE(mcmc_args$count_observation)) "counts" else "binary",
    biomass_dropout = isTRUE(mcmc_args$biomass_dropout),
    include_zero_read_loci = isTRUE(mcmc_args$biomass_dropout) &&
      isTRUE(mcmc_args$include_zero_read_loci),
    has_parasite_density = isTRUE(mcmc_args$has_parasite_density),
    eps_pos_density = isTRUE(mcmc_args$eps_pos_density),
    num_batches = if (is.null(mcmc_args$num_batches)) {
      1L
    } else {
      as.integer(mcmc_args$num_batches)
    },
    num_populations = k,
    fixed_labels = isTRUE(mcmc_args$fixed_labels),
    population_coi = isTRUE(mcmc_args$population_coi),
    learned_drift_prior = k > 1 && isTRUE(mcmc_args$hierarchical_drift) &&
      !isTRUE(mcmc_args$site_field),
    sampled_ancestor = k > 1 && (isTRUE(mcmc_args$sample_ancestral) ||
      isTRUE(mcmc_args$site_field)),
    clone_sharing = isTRUE(mcmc_args$clone_sharing),
    clone_families = isTRUE(mcmc_args$clone_families),
    group_parents = if (isTRUE(mcmc_args$clone_families)) {
      as.integer(mcmc_args$group_parents)
    } else {
      0L
    },
    descent_share = isTRUE(mcmc_args$clone_families) && isTRUE(mcmc_args$descent_share),
    outcross = isTRUE(mcmc_args$clone_families) && isTRUE(mcmc_args$descent_share) &&
      isTRUE(mcmc_args$outcross),
    parent_sides = isTRUE(mcmc_args$clone_families) && isTRUE(mcmc_args$parent_sides),
    free_origin = isTRUE(mcmc_args$clone_families) && isTRUE(mcmc_args$free_origin),
    fixed_site_freqs = !is.null(mcmc_args$site_freqs),
    site_field = isTRUE(mcmc_args$site_field),
    thin = {
      t <- suppressWarnings(as.integer(mcmc_args$thin))
      if (length(t) == 1L && !is.na(t) && t >= 1L) t else 1L
    },
    label_gibbs_interval = if (isTRUE(mcmc_args$fixed_labels)) {
      NA_integer_
    } else {
      gibbs_interval_used(chains)
    }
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

# The model of a fit or store. A fit is read only through the fields the
# current version writes; anything else is refused here rather than half-read.
#' @noRd
fit_model <- function(mcmc_results) {
  if (inherits(mcmc_results, "moire_store")) {
    if (is.null(mcmc_results$analysis) || is.null(mcmc_results$analysis$model)) {
      stop(
        "cannot read model from a standalone Run store without `analysis.rds`",
        call. = FALSE
      )
    }
    model <- mcmc_results$analysis$model
    model$label_gibbs_interval <- store_label_gibbs_interval(mcmc_results, model)
    return(model)
  }
  if (!inherits(mcmc_results, "moire_fit") || is.null(mcmc_results$model)) {
    stop(
      "not a fit from this version of moire's run_mcmc(); fits saved by ",
      "earlier versions are not read",
      call. = FALSE
    )
  }
  mcmc_results$model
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
    if (!isTRUE(model$site_field)) c(population_drift = "per_population"),
    allele_freqs = "tables"
  )
  if (isTRUE(model$population_coi)) {
    fields <- c(fields, lam_coi = "per_population", mean_coi = "per_population")
  }
  if (identical(model$within_host, "co_transmission")) {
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
