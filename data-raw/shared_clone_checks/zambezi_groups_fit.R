# ADR-0016, ticket 11: the Zambezi fit with related groups (clones carried
# once in groups), as zambezi.R calls run_mcmc() with families on
# (4 chains, 5,000 + 5,000 sweeps thinned by 5, seed 2026), at K
# populations and a population drift cap. Progress goes to stdout
# (verbose = TRUE): run it in the background. From the package root:
#
#   Rscript data-raw/shared_clone_checks/zambezi_groups_fit.R <lib> <fit.rds> <K> [max_population_drift] [burnin] [samples] [cores] [chains] [seed]
#
# Defaults: drift cap 0.99 (off), 5,000 burn-in sweeps, 5,000 samples, 4
# cores, 4 chains, seed 2026. The fit is saved to <fit.rds>; zambezi_groups.R reads it.
#
# Ticket 14: with PT_RUNGS set (and PT_MIN_TEMP, default 0.3), targeted
# tempering on a geometric ladder of PT_RUNGS temperatures from 1 to
# PT_MIN_TEMP, adapted in burn-in, the tempered samples chosen at the
# defaults (TEMPERING_MIN_GROUP overrides tempering_min_group), or with
# TEMPERED_IDS the sample IDs in that file, one per line
# (data-raw/targeted_tempering/zambezi_kin_ids.R writes the plain 22 and
# 11). Chain seeds are then seed + (i - 1) * PT_RUNGS. Ticket 15:
# TEMPERING_TERMS sets tempering_terms ("likelihood" or "transmission").
# ADR-0017: GROUP_DRIFT_MIN sets group_drift_min (unset, the default 0.4);
# GROUP_PARENTS (2 or 3) sets group_parents, the parent law.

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

# Ticket 16: GROUP_EXCHANGE=TRUE or FALSE in the environment sets
# group_exchange; unset, the option is not passed.
extra <- if (nzchar(Sys.getenv("GROUP_EXCHANGE"))) {
  list(group_exchange = as.logical(Sys.getenv("GROUP_EXCHANGE")))
} else {
  list()
}
if (nzchar(Sys.getenv("GROUP_DRIFT_MIN"))) {
  extra$group_drift_min <- as.numeric(Sys.getenv("GROUP_DRIFT_MIN"))
}
if (nzchar(Sys.getenv("GROUP_PARENTS"))) {
  extra$group_parents <- as.integer(Sys.getenv("GROUP_PARENTS"))
}
rungs <- as.integer(Sys.getenv("PT_RUNGS", "1"))
tempering <- list()
if (rungs > 1) {
  min_temp <- as.numeric(Sys.getenv("PT_MIN_TEMP", "0.3"))
  tempering <- list(pt_chains = exp(seq(0, log(min_temp), length.out = rungs)),
                    targeted_tempering = TRUE)
  if (nzchar(Sys.getenv("TEMPERED_IDS"))) {
    tempering$tempered_samples <- readLines(Sys.getenv("TEMPERED_IDS"))
  }
  if (nzchar(Sys.getenv("TEMPERING_TERMS"))) {
    tempering$tempering_terms <- Sys.getenv("TEMPERING_TERMS")
  }
  if (nzchar(Sys.getenv("TEMPERING_MIN_GROUP"))) {
    tempering$tempering_min_group <- as.integer(Sys.getenv("TEMPERING_MIN_GROUP"))
  }
}
fit <- do.call(run_mcmc, c(list(
  data, num_populations = num_populations, clone_sharing = TRUE,
  clone_families = TRUE,
  max_population_drift = max_drift,
  num_chains = chains, num_cores = cores,
  burnin = burnin, samples_per_chain = samples, thin = 5,
  seed = seed, verbose = TRUE
), tempering, extra))
saveRDS(fit, fit_path)
cat(sprintf("\nZambezi K = %d, related groups, max_population_drift %.2f: %d + %d sweeps, %.1f minutes\n",
            num_populations, max_drift, burnin, samples,
            as.numeric(fit$runtime, units = "mins")))
