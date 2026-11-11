# What the kin-table moves cost: a sweep's time by move, with the kin moves
# off and on, on a saved fit's data and options. One chain, no parallel
# tempering, timed by sweep_timing_probe after a warm-up (past clone
# formation). Run from the package root:
#
#   Rscript data-raw/profiling/kin_moves.R <lib> <data.rds> <fit.rds> \
#     [warmup] [sweeps] [on|off|both]
#
# <lib> holds the moire build to time (installed with --preclean),
# <data.rds> the data the fit was run on, and <fit.rds> a list whose
# $fit$args are the options run_mcmc() was called with (the planted-kin
# fits save these). Prints ms per sweep by move.

args <- commandArgs(trailingOnly = TRUE)
lib <- args[1]
data <- readRDS(args[2])
opts <- readRDS(args[3])$fit$args
warmup <- if (length(args) >= 4) as.integer(args[4]) else 1500L
sweeps <- if (length(args) >= 5) as.integer(args[5]) else 200L
which <- if (length(args) >= 6) args[6] else "both"
suppressMessages(library(moire, lib.loc = lib))

opts$data <- NULL
opts$num_populations <- NULL
opts$pt_chains <- NULL
opts$is_missing <- data$is_missing
opts$num_chains <- 1
opts$num_cores <- 1
opts$verbose <- FALSE
opts$burnin <- 300
opts$samples_per_chain <- 30

for (kin in switch(which, on = TRUE, off = FALSE, c(FALSE, TRUE))) {
  opts$kin_table_moves <- kin
  run_args <- moire:::chain_args(
    do.call(moire:::resolve_mcmc_args, c(list(data), opts)), 1)
  res <- moire:::sweep_timing_probe(run_args, warmup, sweeps)
  res$ms <- round(1000 * res$seconds / sweeps, 2)
  cat(sprintf("kin moves %s: %.1f ms per sweep\n", if (kin) "on" else "off",
              sum(res$ms)))
  print(head(res[order(-res$ms), c("move", "ms")], 12), row.names = FALSE)
}
