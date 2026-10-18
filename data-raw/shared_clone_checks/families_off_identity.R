# ADR-0015, check 1: with `clone_families = FALSE`, chains are bit-identical
# to clone sharing alone. Runs clone sharing at K = 1 and K = 3 (fixed and
# automatic label schedules; parallel tempering on) against two builds, each
# in its own R process, and compares the chains with identical(), leaving
# out the group-label move's cap counters, which the families branch added
# as reports (bb9da65). With `--families`, it runs the same configurations
# with `clone_families = TRUE` as well, for a change that must leave the
# family layer's chains as they were. Run from the package root:
#
#   Rscript data-raw/shared_clone_checks/families_off_identity.R <lib_sharing> <lib_families> [--families]
#
# <lib_sharing> holds clone sharing alone (the `clone-sharing` branch, with
# any speed-ups the families build carries applied to it), <lib_families>
# the families build. With `--families`, both builds carry families: the
# build before a change and the build after it.

args <- commandArgs(trailingOnly = TRUE)

run_configurations <- function(lib, out, families) {
  suppressMessages(library(moire, lib.loc = lib))
  set.seed(4)
  d <- simulate_data(
    coi_rate = 1.5, num_samples = 40,
    locus_freq_alphas = replicate(8, rep(1, 5), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.05,
    clone_sharing_fraction = 0.6, clone_concentration = 2
  )
  base <- list(
    verbose = FALSE, burnin = 60, samples_per_chain = 40, pt_chains = 3,
    thin = 2, seed = 7L, clone_sharing = TRUE, max_shared_clones = 2
  )
  k3 <- list(num_populations = 3, population_concentration = 1)
  fixed <- list(label_gibbs_interval = 1L)
  cfgs <- list(
    sharing_k1 = list(d),
    sharing_k3_fixed = c(list(d), k3, fixed),
    sharing_k3_auto = c(list(d), k3)
  )
  if (families) {
    on <- list(clone_families = TRUE)
    cfgs <- c(cfgs, list(
      families_k1 = c(list(d), on),
      families_k3_fixed = c(list(d), k3, fixed, on),
      families_k3_auto = c(list(d), k3, on)
    ))
  }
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

families <- "--families" %in% args
libs <- setdiff(args, "--families")
script <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))
outs <- c(tempfile(fileext = ".rds"), tempfile(fileext = ".rds"))
for (j in 1:2) {
  status <- system2("Rscript", c(script, "--run", libs[j], outs[j], families))
  if (status != 0) stop("run failed for ", libs[j])
}
# The group-label move's cap counters (bb9da65) are reports, not draws.
strip <- function(chains) lapply(chains, function(ch) {
  ch$acceptance_rates <- lapply(ch$acceptance_rates, function(r) {
    r[setdiff(names(r), c("clone_group_attempt", "clone_group_capped"))]
  })
  ch
})
before <- lapply(readRDS(outs[1]), strip)
after <- lapply(readRDS(outs[2]), strip)
for (name in names(before)) {
  cat(sprintf("%-18s %s\n", name,
              if (identical(before[[name]], after[[name]])) "identical" else "DIFFERENT"))
}
