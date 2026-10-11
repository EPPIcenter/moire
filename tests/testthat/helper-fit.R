# A fit built by hand around chains a test writes, through the same resolver
# and constructor as run_mcmc(), so its model and sampler arguments are the
# ones a run with these options would record. `...` are run_mcmc() options.
fake_fit <- function(chains, ...) {
  n <- length(chains[[1]]$coi)
  data <- list(
    sample_ids = paste0("S", seq_len(n)),
    loci = c("L1", "L2"),
    data = lapply(1:2, function(locus) {
      lapply(seq_len(n), function(sample) c(1, 0, 0))
    })
  )
  r <- moire:::resolve_mcmc_args(data, num_chains = length(chains), seed = 1L, ...)
  moire:::new_moire_fit(
    chains = chains,
    args = r$call_args,
    model = moire:::resolved_fit_model(r$args, chains),
    sampler_args = moire:::recorded_sampler_args(r$args)
  )
}
