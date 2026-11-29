# Disjoint store hooks for populations, site field, count observation and
# co-transmission tables/columns. Stubbed here so population/relabel work fills
# this file without colliding on shared store modules.

schema_populations <- function(model, sampler_args) {
  list()
}

run_scalars_population_columns <- function(model, sampler_args) {
  list()
}

samples_population_columns <- function(model, sampler_args) {
  list()
}

export_structure_populations <- function(run_dir, fit, model, sampler_args, schema) {
  invisible(NULL)
}

export_populations <- function(fit, chain, step_indices, iterations, window,
                               tables, model, sampler_args) {
  tables
}

view_populations <- function(store, fields, chain_views, model, sampler_args) {
  list(chains = chain_views, handled = character(0))
}
