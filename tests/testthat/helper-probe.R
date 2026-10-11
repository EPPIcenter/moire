# The sampler arguments of a short single-chain run, as run_mcmc() would
# pass them to C++, for the sampler probes in src/chain_probe.cpp.
probe_args <- function(data, ...) {
  opts <- list(
    verbose = FALSE, burnin = 1, samples_per_chain = 1, pt_chains = 1,
    seed = 5L
  )
  extra <- list(...)
  opts[names(extra)] <- extra
  moire:::chain_args(do.call(moire:::resolve_mcmc_args, c(list(data), opts)), 1)
}
