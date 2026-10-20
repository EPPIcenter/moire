# ADR-0016, ticket 12: the urn as the clone-family model leaves the urn's
# chains as they were. Runs the same configurations against a build that
# still has the star (with `family_founder_law = "urn"` and the urn's
# priors under their old names) and a build without it, each in its own R
# process, and compares the chains with identical() after renaming the old
# build's fields to the new names. Clone sharing alone, families at K = 1,
# and families at K = 3 with fixed and automatic label schedules, on data
# with and without related groups (clones carried once in them). Run from
# the package root:
#
#   Rscript data-raw/shared_clone_checks/urn_identity.R <lib_before> <lib_after>

args <- commandArgs(trailingOnly = TRUE)

run_configurations <- function(lib, out, before) {
  suppressMessages(library(moire, lib.loc = lib))
  set.seed(4)
  plain <- simulate_data(
    coi_rate = 1.5, num_samples = 40,
    locus_freq_alphas = replicate(8, rep(1, 5), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.05,
    clone_sharing_fraction = 0.6, clone_concentration = 2
  )
  # Data with related groups, drawn by the build at hand's simulator under
  # the urn: the old build names its arguments differently.
  set.seed(5)
  group_args <- list(
    coi_rate = 1.5, num_samples = 40,
    locus_freq_alphas = replicate(8, rep(1, 5), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.05,
    clone_sharing_fraction = 0.7, clone_concentration = 2,
    clone_families = TRUE, family_joining_rate = 0.6,
    family_clones_carried_once = TRUE
  )
  group_args <- c(group_args, if (before) {
    list(family_founder_law = "urn", family_drift = 0.6)
  } else {
    list(group_drift = 0.6)
  })
  grouped <- do.call(simulate_data, group_args)
  base <- list(
    verbose = FALSE, burnin = 60, samples_per_chain = 40, pt_chains = 3,
    thin = 2, seed = 7L, clone_sharing = TRUE, max_shared_clones = 2
  )
  k3 <- list(num_populations = 3, population_concentration = 1)
  fixed <- list(label_gibbs_interval = 1L)
  on <- c(list(clone_families = TRUE), if (before) {
    list(family_founder_law = "urn", family_drift_alpha = 2,
         family_drift_beta = 3, family_drift_max = 0.85)
  } else {
    list(group_drift_alpha = 2, group_drift_beta = 3, group_drift_max = 0.85)
  })
  cfgs <- list(
    sharing_k1 = list(plain),
    sharing_k3_fixed = c(list(plain), k3, fixed),
    groups_k1 = c(list(plain), on),
    groups_k3_fixed = c(list(plain), k3, fixed, on),
    groups_k3_auto = c(list(plain), k3, on),
    grouped_data_k1 = c(list(grouped), on),
    grouped_data_k3_fixed = c(list(grouped), k3, fixed, on)
  )
  res <- lapply(cfgs, function(cfg) {
    fit <- do.call(run_mcmc, c(cfg, base))
    fit$chains
  })
  saveRDS(res, out)
}

if (length(args) == 4 && args[1] == "--run") {
  run_configurations(args[2], args[3], args[4] == "TRUE")
  quit(save = "no")
}

script <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))
outs <- c(tempfile(fileext = ".rds"), tempfile(fileext = ".rds"))
for (j in 1:2) {
  status <- system2("Rscript", c(script, "--run", args[j], outs[j], j == 1))
  if (status != 0) stop("run failed for ", args[j])
}
rename <- function(x, from, to) {
  names(x)[names(x) == from] <- to
  x
}
# The old build's names for what the new build reports.
renamed <- function(chains) lapply(chains, function(ch) {
  ch <- rename(ch, "family_drift", "group_drift")
  ch$acceptance_rates <- lapply(ch$acceptance_rates, rename,
                                "family_drift_accept", "group_drift_accept")
  ch$sampling_variances <- lapply(ch$sampling_variances, rename,
                                  "family_drift_var", "group_drift_var")
  ch
})
before <- lapply(readRDS(outs[1]), renamed)
after <- readRDS(outs[2])
for (name in names(before)) {
  cat(sprintf("%-22s %s\n", name,
              if (identical(before[[name]], after[[name]])) "identical" else "DIFFERENT"))
}
