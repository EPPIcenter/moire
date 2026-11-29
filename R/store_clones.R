# Disjoint store hooks for shared clones, related groups, clone founders and
# latent genotypes. Stubbed here so clone-table work fills this file without
# colliding on shared store modules.

schema_clones <- function(model, sampler_args) {
  list()
}

run_scalars_clone_columns <- function(model, sampler_args) {
  list()
}

export_clones <- function(fit, chain, step_indices, iterations, window,
                          tables, model, sampler_args) {
  tables
}

view_clones <- function(store, fields, chain_views, model, sampler_args) {
  list(chains = chain_views, handled = character(0))
}
