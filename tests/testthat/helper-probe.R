# The sampler arguments of a short single-chain run, as run_mcmc() would
# pass them to C++, for the sampler probes in src/chain_probe.cpp. With
# clone families the group drift is unfloored unless a test sets
# `group_drift_min`: the probes fix F at values the floor would exclude.
probe_args <- function(data, ...) {
  opts <- list(
    verbose = FALSE, burnin = 1, samples_per_chain = 1, pt_chains = 1,
    seed = 5L
  )
  extra <- list(...)
  if (isTRUE(extra$clone_families)) {
    opts$group_drift_min <- 0
  }
  opts[names(extra)] <- extra
  moire:::chain_args(do.call(moire:::resolve_mcmc_args, c(list(data), opts)), 1)
}
