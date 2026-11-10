# Where a sweep's time goes, move by move, when related groups are fitted:
# on a simulation with planted kin (300 hosts, 26 loci, 30 deme sites;
# data-raw/sampling_frame/planted_kin.R's `simulate` mode writes it), one
# chain, no parallel tempering, timed by sweep_timing_probe after a warm-up
# of burn-in sweeps (past clone formation). Configurations: no clone
# sharing (plain), the urn at K = 1 (urn), two parents at K = 1 (kin_k1),
# two parents at the deme sites with free origins under the F-model
# (sites) and under the site field (sites_field). Run from the package
# root:
#
#   Rscript data-raw/profiling/group_moves.R <lib> <data.rds> [warmup] [sweeps] [out.rds] [configs]
#
# <lib> holds the moire build to time, <data.rds> the simulation;
# [configs] is a comma-separated subset. Prints ms per timed sweep by move
# (wall clock) and the CPU ms per sweep of the whole run, warm-up included,
# which a loaded machine does not inflate; with [out.rds] saves the table.

args <- commandArgs(trailingOnly = TRUE)
lib <- args[1]
sim <- readRDS(args[2])
warmup <- if (length(args) >= 3) as.integer(args[3]) else 600L
sweeps <- if (length(args) >= 4) as.integer(args[4]) else 100L
out <- if (length(args) >= 5 && nzchar(args[5])) args[5] else NULL
suppressMessages(library(moire, lib.loc = lib))

kin <- list(clone_sharing = TRUE, clone_families = TRUE, group_drift_min = 0.4,
            group_parents = 2L, founder_mismatch_beta = 1e5, family_join_beta = 1)
sites <- as.integer(factor(sim$demes))
names(sites) <- sim$sample_ids
site_xy <- apply(sim$coordinates, 2, function(x) tapply(x, sites, mean))
configs <- list(
  plain = list(num_populations = 1L),
  urn = list(num_populations = 1L, clone_sharing = TRUE, clone_families = TRUE),
  kin_k1 = c(list(num_populations = 1L), kin),
  sites = c(list(population_labels = sites, free_origin = TRUE), kin),
  sites_field = c(list(population_labels = sites, free_origin = TRUE,
                       site_field = TRUE, site_coordinates = site_xy), kin)
)
if (length(args) >= 6) configs <- configs[strsplit(args[6], ",")[[1]]]

time_config <- function(opts) {
  opts <- c(opts, list(is_missing = sim$is_missing, verbose = FALSE,
                       burnin = warmup, samples_per_chain = sweeps,
                       pt_chains = 1, seed = 101L))
  run_args <- moire:::chain_args(do.call(moire:::resolve_mcmc_args, c(list(sim), opts)), 1)
  cpu <- proc.time()
  res <- moire:::sweep_timing_probe(run_args, warmup, sweeps)
  cpu <- proc.time() - cpu
  res$per_sweep_ms <- 1000 * res$seconds / sweeps
  attr(res, "cpu_ms") <- 1000 * (cpu[["user.self"]] + cpu[["sys.self"]]) / (warmup + sweeps)
  res
}

rows <- list()
for (name in names(configs)) {
  res <- time_config(configs[[name]])
  res$config <- name
  rows[[length(rows) + 1]] <- res
  cat(sprintf("%-12s %.1f ms per timed sweep; %.1f CPU ms per sweep with warm-up\n",
              name, sum(res$per_sweep_ms), attr(res, "cpu_ms")))
}
all <- do.call(rbind, rows)

wide <- reshape(all[, c("move", "config", "per_sweep_ms")], idvar = "move",
                timevar = "config", direction = "wide")
names(wide) <- sub("per_sweep_ms.", "", names(wide), fixed = TRUE)
wide[is.na(wide)] <- 0
wide <- wide[order(-rowSums(wide[-1])), ]
wide <- wide[rowSums(wide[-1]) > 0.005 * sum(wide[-1]), ]
cat("\nms per timed sweep by move (moves above 0.5% of the total)\n")
wide[-1] <- round(wide[-1], 2)
print(wide, row.names = FALSE)
if (!is.null(out)) saveRDS(all, out)
