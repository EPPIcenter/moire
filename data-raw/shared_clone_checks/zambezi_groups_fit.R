# ADR-0016, ticket 11: the Zambezi fit with related groups (urn law, clones
# carried once in groups), as zambezi.R calls run_mcmc() with families on
# (4 chains, 5,000 + 5,000 sweeps thinned by 5, seed 2026), at K
# populations and a population drift cap. Progress goes to stdout
# (verbose = TRUE): run it in the background. From the package root:
#
#   Rscript data-raw/shared_clone_checks/zambezi_groups_fit.R <lib> <fit.rds> <K> [max_population_drift] [burnin] [samples] [cores] [chains] [seed]
#
# Defaults: drift cap 0.99 (off), 5,000 burn-in sweeps, 5,000 samples, 4
# cores, 4 chains, seed 2026. The fit is saved to <fit.rds>; zambezi_groups.R reads it.

a <- commandArgs(trailingOnly = TRUE)
lib <- a[1]
fit_path <- a[2]
num_populations <- as.integer(a[3])
max_drift <- if (length(a) >= 4) as.numeric(a[4]) else 0.99
burnin <- if (length(a) >= 5) as.integer(a[5]) else 5000L
samples <- if (length(a) >= 6) as.integer(a[6]) else 5000L
cores <- if (length(a) >= 7) as.integer(a[7]) else 4L
chains <- if (length(a) >= 8) as.integer(a[8]) else 4L
seed <- if (length(a) >= 9) as.integer(a[9]) else 2026L
suppressMessages(library(moire, lib.loc = lib))

long <- as.data.frame(moire::namibia_data)
long <- long[long$Region == "Zambezi", c("sample_id", "locus", "allele")]
data <- load_long_form_data(long)

fit <- run_mcmc(
  data, num_populations = num_populations, clone_sharing = TRUE,
  clone_families = TRUE, family_founder_law = "urn",
  max_population_drift = max_drift,
  num_chains = chains, num_cores = cores,
  burnin = burnin, samples_per_chain = samples, thin = 5,
  seed = seed, verbose = TRUE
)
saveRDS(fit, fit_path)
cat(sprintf("\nZambezi K = %d, urn, max_population_drift %.2f: %d + %d sweeps, %.1f minutes\n",
            num_populations, max_drift, burnin, samples,
            as.numeric(fit$runtime, units = "mins")))
