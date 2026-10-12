# Do the population moves mix on real data? Fits one Namibia region with
# an overfitted mixture and independent chains, without tempering, and
# saves the whole fit for mixing.R.
#
#   Rscript data-raw/population_mixing/fit.R <lib> <region> <out.rds>
#
# <lib> is the library holding the moire build to test; <region> a Region
# of namibia_data ("Zambezi", "Kavango"). MOIRE_CHECK_SWEEPS sets burn-in
# and samples (default 10000 each, thinned by 5), MOIRE_CHECK_K
# num_populations (default 4), MOIRE_CHECK_CHAINS the chains (default 4).

args <- commandArgs(trailingOnly = TRUE)
lib <- args[1]
region <- args[2]
out <- args[3]
suppressMessages(library(moire, lib.loc = lib))

sweeps <- as.integer(Sys.getenv("MOIRE_CHECK_SWEEPS", "10000"))
k <- as.integer(Sys.getenv("MOIRE_CHECK_K", "4"))
chains <- as.integer(Sys.getenv("MOIRE_CHECK_CHAINS", "4"))

d <- moire::namibia_data
data <- load_long_form_data(d[d$Region == region, c("sample_id", "locus", "allele")])
fit <- run_mcmc(
  data, num_populations = k, burnin = sweeps, samples_per_chain = sweeps,
  thin = 5, num_chains = chains, num_cores = chains, seed = 2026L,
  verbose = TRUE
)
saveRDS(fit, out)
cat(sprintf("%s K = %d: %d samples, %.1f minutes\n", region, k,
            length(data$sample_ids), as.numeric(fit$runtime, units = "mins")))
