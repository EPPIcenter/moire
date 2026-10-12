# Run time with clone sharing on and off on a region of namibia_data (the
# spec's user story 26, recorded with ADR-0014's checks). One chain each,
# the same sweeps and seed, run one after the other so they see the same
# machine load. Run from the package root:
#
#   Rscript data-raw/shared_clone_checks/run_time.R <lib> <region> [n] [sweeps] [num_populations]
#
# <region> is a Region of namibia_data. With [n] (default "all"), a random n
# of its samples (seed 1), as in data-raw/between_host_relatedness/dcifer.R.
# [sweeps] is the burn-in and the samples (default 1000 each).

args <- commandArgs(trailingOnly = TRUE)
lib <- args[1]
region <- args[2]
n_keep <- if (length(args) >= 3 && args[3] != "all") as.integer(args[3]) else NA
sweeps <- if (length(args) >= 4) as.integer(args[4]) else 1000L
num_populations <- if (length(args) >= 5) as.integer(args[5]) else 1L
suppressMessages(library(moire, lib.loc = lib))

long <- as.data.frame(moire::namibia_data)
long <- long[long$Region == region, c("sample_id", "locus", "allele")]
total <- length(unique(long$sample_id))
if (!is.na(n_keep)) {
  set.seed(1)
  ids <- unique(long$sample_id)
  long <- long[long$sample_id %in% sample(ids, min(n_keep, length(ids))), ]
}
data <- load_long_form_data(long)

for (clone_sharing in c(FALSE, TRUE)) {
  fit <- run_mcmc(data, num_populations = num_populations,
                  clone_sharing = clone_sharing, burnin = sweeps,
                  samples_per_chain = sweeps, thin = 5, seed = 2026L,
                  verbose = FALSE)
  minutes <- as.numeric(fit$runtime, units = "mins")
  cat(sprintf("%s (%d of %d samples), K = %d, clone_sharing = %s: %.1f minutes for %d sweeps (%.3f s per sweep)\n",
              region, length(data$sample_ids), total, num_populations,
              clone_sharing, minutes, 2L * sweeps, 60 * minutes / (2 * sweeps)))
}
