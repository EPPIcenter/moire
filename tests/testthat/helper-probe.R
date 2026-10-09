# run_mcmc's resolved argument list, captured where it would cross into C++,
# for the sampler probes in src/chain_probe.cpp.
probe_args <- function(data, ...) {
  captured <- NULL
  testthat::local_mocked_bindings(
    run_mcmc_rcpp = function(args) {
      captured <<- args
      stop("captured")
    },
    .package = "moire"
  )
  try(suppressMessages(moire::run_mcmc(
    data, verbose = FALSE, burnin = 1, samples_per_chain = 1,
    pt_chains = 1, seed = 5L, ...
  )), silent = TRUE)
  captured$chain_number <- 1
  captured$simple_verbose <- FALSE
  captured$samples <- captured$samples_per_chain
  captured
}
