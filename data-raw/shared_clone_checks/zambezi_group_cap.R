# A short Zambezi fit at K = 8 with related groups (ADR-0016, ticket 09): how
# often the group-label move leaves a family group in place because a
# locus has more than 512 joint founder classes (`clone_group_capped`), now
# that clones carried once join families and family groups grow. Also
# prints the posterior groups of five or more carriers with their group
# share. Run from the package root, in the background:
#
#   Rscript data-raw/shared_clone_checks/zambezi_group_cap.R <lib> <fit.rds> [chains] [burnin] [samples]
#
# Defaults: 4 chains, 1,500 burn-in sweeps (three times a short run's 500,
# as fresh clone-family fits settle about three times slower) and 500
# samples, thinned by 5. The fit is saved to <fit.rds>, and read from there
# if it exists.

a <- commandArgs(trailingOnly = TRUE)
lib <- a[1]
fit_path <- a[2]
num_chains <- if (length(a) >= 3) as.integer(a[3]) else 4L
burnin <- if (length(a) >= 4) as.integer(a[4]) else 1500L
samples <- if (length(a) >= 5) as.integer(a[5]) else 500L
suppressMessages(library(moire, lib.loc = lib))

long <- as.data.frame(moire::namibia_data)
long <- long[long$Region == "Zambezi", c("sample_id", "locus", "allele")]
data <- load_long_form_data(long)

if (file.exists(fit_path)) {
  fit <- readRDS(fit_path)
} else {
  fit <- run_mcmc(
    data, num_populations = 8, clone_sharing = TRUE, clone_families = TRUE,
    num_chains = num_chains, num_cores = num_chains,
    burnin = burnin, samples_per_chain = samples, thin = 5,
    seed = 2026L, verbose = TRUE
  )
  saveRDS(fit, fit_path)
}
cat(sprintf("\nZambezi K = 8, related groups: %d samples, %d chains, %d + %d sweeps, %.1f minutes\n",
            length(data$sample_ids), length(fit$chains), burnin, samples,
            as.numeric(fit$runtime, units = "mins")))

for (r in seq_along(fit$chains)) {
  rates <- fit$chains[[r]]$acceptance_rates[[1]]
  cat(sprintf("chain %d: group cap left %d of %d group visits in place (%.2f%%)\n",
              r, as.integer(rates$clone_group_capped), as.integer(rates$clone_group_attempt),
              100 * rates$clone_group_capped / max(rates$clone_group_attempt, 1)))
}

by_chain <- summarize_shared_clones(fit, merge_chains = FALSE)
groups <- by_chain$groups[by_chain$groups$carriers >= 5, ]
cat("\nPosterior groups of five or more carriers, by chain:\n")
print(groups, digits = 3, row.names = FALSE)
steps <- by_chain$steps
cat("\nFamilies of two or more clones per step, median by chain:",
    tapply(steps$families, steps$chain, stats::median), "\n")
