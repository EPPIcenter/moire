# ADR-0014, check 1: with `clone_sharing = FALSE`, chains are bit-identical
# to the build before clone sharing. Runs the same configurations (default,
# independent, co-transmission, K = 3 with and without co-transmission,
# read counts at K = 1 and K = 3, spatial; parallel tempering on) against
# two builds, each in its own R process, and compares the chains with
# identical(). Run from the package root:
#
#   Rscript data-raw/shared_clone_checks/bit_identity.R <lib_before> <lib_after>
#
# Each lib holds one moire build: <lib_before> the build before clone
# sharing (moire-ps at 1d0016b), <lib_after> the one to check.

args <- commandArgs(trailingOnly = TRUE)

run_configurations <- function(lib, out) {
  suppressMessages(library(moire, lib.loc = lib))
  sim <- function(evenness = NULL) {
    set.seed(1)
    simulate_data(
      coi_rate = 3, num_samples = 30,
      locus_freq_alphas = replicate(6, rep(1, 6), simplify = FALSE),
      epsilon_pos = 0.01, epsilon_neg = 0.1,
      co_transmission_fraction = 0.4, co_transmission_duplication = 1 / 3,
      within_host_evenness = evenness
    )
  }
  d <- sim()
  dc <- sim(2)
  knots <- cbind(seq(0, 100, by = 20), 0)
  coords <- cbind(rep(knots[, 1], each = 5), 0)
  set.seed(11)
  ds <- simulate_spatial_data(
    coords, knots, ell = 60, knot_field = as.numeric(scale(knots[, 1])),
    baselines = rep(list(c(-0.2, 0.4, 0.1, -0.3)), 4),
    loadings = rep(list(c(1.4, 0.4, -0.4, -1.4)), 4),
    mean_coi = NULL, sample_cois = rep(2L, nrow(coords)),
    epsilon_pos = 0.01, epsilon_neg = 0.05,
    internal_relatedness = rep(0.3, nrow(coords)), missingness = 0
  )
  base <- list(verbose = FALSE, burnin = 60, samples_per_chain = 40,
               pt_chains = 3, thin = 2, seed = 7L)
  configurations <- list(
    default = list(d),
    independent = list(d, allow_relatedness = FALSE),
    co = list(d, co_transmission = TRUE),
    co_k3 = list(d, num_populations = 3, population_concentration = 1,
                 co_transmission = TRUE, population_coi = TRUE),
    k3 = list(d, num_populations = 3, population_concentration = 1),
    counts = list(dc),
    counts_k3 = list(dc, num_populations = 3, population_concentration = 1),
    spatial = list(ds, spatial = TRUE, coordinates = ds$coordinates,
                   knots = ds$knots, spatial_length_range = c(10, 150))
  )
  chains <- lapply(configurations, function(cfg) {
    do.call(run_mcmc, c(cfg, base))$chains
  })
  saveRDS(chains, out)
}

if (length(args) == 3 && args[1] == "--run") {
  run_configurations(args[2], args[3])
  quit(save = "no")
}

script <- sub("--file=", "", grep("--file=", commandArgs(), value = TRUE))
libs <- c(before = args[1], after = args[2])
outs <- vapply(names(libs), function(nm) tempfile(nm, fileext = ".rds"), "")
status <- vapply(names(libs), function(nm) {
  system2("Rscript", c(script, "--run", libs[[nm]], outs[[nm]]))
}, integer(1))
if (any(status != 0)) stop("a run failed")
before <- readRDS(outs[["before"]])
after <- readRDS(outs[["after"]])
same <- vapply(names(before), function(nm) identical(before[[nm]], after[[nm]]),
               logical(1))
print(same)
cat(sprintf("%d of %d configurations bit-identical\n", sum(same), length(same)))
