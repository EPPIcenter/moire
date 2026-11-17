# A speed-up of the related-group moves that should leave the chains
# unchanged: fits with clone sharing and related groups on a simulation with
# planted kin (300 hosts, 26 loci, 30 deme sites; planted_kin.R's
# `simulate` mode writes it) against two or more builds, each in its own R
# process, and compares every build's fit with the first's by identical().
# bit_identity.R covers the plain model and the urn on small simulations;
# this covers the parent law (group_parents = 2) at K = 1 and at sites
# with fixed and free origins, with the F-model and with the site field,
# the urn (group_parents = 0) at K = 1 and at sites, and the urn at K = 3, where groups sit in different populations, with
# the label schedule automatic and fixed (label_gibbs_interval = 1). One
# chain each (two tempered rungs at K = 3), burn-in long enough to run a
# few hundred sweeps past clone formation. Run from the package root:
#
#   Rscript data-raw/profiling/bit_identity_groups.R <data.rds> <lib_1> <lib_2> [<lib_3> ...]
#
# <data.rds> is the simulation (e.g. kin_r1_even_planted.rds). Prints, per
# configuration, whether each build's chains and whole fit match the first
# build's. In builds with descent shares, three configurations run with
# them on (descent_k1, descent_sites, descent_field). Environment variables: CONFIGS, a comma-separated subset of the
# configurations; KEEP, a directory to keep each build's fits in.

args <- commandArgs(trailingOnly = TRUE)

configurations <- function(sim) {
  kin <- list(clone_sharing = TRUE, clone_families = TRUE, group_drift_min = 0.4,
              group_parents = 2L, founder_mismatch_beta = 1e5, family_join_beta = 1)
  # Descent shares off, in a build that has them: off, chains match a
  # build without.
  if ("descent_share" %in% names(formals(run_mcmc))) kin$descent_share <- FALSE
  urn <- list(clone_sharing = TRUE, clone_families = TRUE)
  sites <- as.integer(factor(sim$demes))
  names(sites) <- sim$sample_ids
  site_xy <- apply(sim$coordinates, 2, function(x) tapply(x, sites, mean))
  at_sites <- list(population_labels = sites, free_origin = TRUE)
  k3 <- list(num_populations = 3L, pt_chains = 2)
  res <- list(
    plain = list(num_populations = 1L),
    urn = c(list(num_populations = 1L), urn),
    kin_k1 = c(list(num_populations = 1L), kin),
    sites = c(at_sites, kin),
    sites_field = c(at_sites, kin, list(site_field = TRUE, site_coordinates = site_xy)),
    sites_urn = c(list(population_labels = sites), urn),
    sites_kin_fixed_origin = c(list(population_labels = sites), kin),
    urn_k3_auto = c(k3, urn),
    urn_k3_fixed = c(k3, urn, list(label_gibbs_interval = 1L))
  )
  # Descent shares on, in a build that has them, at K = 1, at sites with
  # free origins and under the site field: with outcross off (its default,
  # in a build that has it), chains match a build without outcrosses.
  if ("descent_share" %in% names(formals(run_mcmc))) {
    descent <- kin
    descent$descent_share <- TRUE
    res$descent_k1 <- c(list(num_populations = 1L), descent)
    res$descent_sites <- c(at_sites, descent)
    res$descent_field <- c(at_sites, descent,
                           list(site_field = TRUE, site_coordinates = site_xy))
  }
  res
}

run_configurations <- function(lib, data, out) {
  suppressMessages(library(moire, lib.loc = lib))
  sim <- readRDS(data)
  cfgs <- configurations(sim)
  if (nzchar(Sys.getenv("CONFIGS"))) {
    cfgs <- cfgs[strsplit(Sys.getenv("CONFIGS"), ",")[[1]]]
  }
  base <- list(is_missing = sim$is_missing, verbose = FALSE, burnin = 400,
               samples_per_chain = 100, pt_chains = 1, seed = 101L)
  res <- lapply(cfgs, function(cfg) {
    rest <- base[setdiff(names(base), names(cfg))]
    fit <- do.call(run_mcmc, c(list(sim), cfg, rest))
    fit
  })
  saveRDS(res, paste0(out, ".part"))
  file.rename(paste0(out, ".part"), out)
}

if (length(args) == 4 && args[1] == "--run") {
  run_configurations(args[2], args[3], args[4])
  quit(save = "no")
}

script <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))
data <- args[1]
libs <- args[-1]
keep <- Sys.getenv("KEEP")
outs <- if (nzchar(keep)) {
  file.path(keep, paste0(seq_along(libs), "_", basename(libs), ".rds"))
} else {
  vapply(libs, function(x) tempfile(fileext = ".rds"), "")
}
unlink(outs)
# Every build at once, each in its own process.
for (j in seq_along(libs)) {
  system2("Rscript", c(script, "--run", libs[j], data, outs[j]), wait = FALSE,
          stdout = paste0(outs[j], ".log"), stderr = paste0(outs[j], ".log"))
}
logs <- paste0(outs, ".log")
while (!all(file.exists(outs))) {
  Sys.sleep(10)
  for (j in seq_along(libs)) {
    if (file.exists(logs[j]) && any(grepl("Execution halted", readLines(logs[j])))) {
      stop("run failed for ", libs[j], ":\n", paste(readLines(logs[j]), collapse = "\n"))
    }
  }
}
fits <- lapply(outs, readRDS)
# A fit's timings (its runtime and each chain's total_runtime) differ
# between runs whatever the build.
untimed <- function(x) {
  x[grepl("runtime", names(x))] <- NULL
  x
}
for (name in names(fits[[1]])) {
  for (j in seq_along(libs)[-1]) {
    a <- untimed(fits[[1]][[name]])
    b <- untimed(fits[[j]][[name]])
    a$chains <- lapply(a$chains, untimed)
    b$chains <- lapply(b$chains, untimed)
    cat(sprintf("%-24s %-40s chains %-9s fit %s\n", name, basename(libs[j]),
                if (identical(a$chains, b$chains)) "identical" else "DIFFERENT",
                if (identical(a, b)) "identical" else "DIFFERENT"))
  }
}
