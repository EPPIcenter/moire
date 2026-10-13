# Where a sweep's time goes, move by move, on Zambezi (namibia_data,
# Region == "Zambezi", 457 samples): one chain, no parallel tempering,
# timed by sweep_timing_probe after a warm-up of burn-in sweeps (past clone
# formation). Fits without clone sharing, with clone sharing, and with clone
# families, at K = 1 and K = 8. Run from the package root:
#
#   Rscript data-raw/profiling/sweep_moves.R <lib> [warmup] [sweeps] [out.rds]
#
# <lib> holds the moire build to time. Prints seconds per sweep by move and
# configuration; with [out.rds] saves the table.

args <- commandArgs(trailingOnly = TRUE)
lib <- args[1]
warmup <- if (length(args) >= 2) as.integer(args[2]) else 300L
sweeps <- if (length(args) >= 3) as.integer(args[3]) else 100L
out <- if (length(args) >= 4) args[4] else NULL
suppressMessages(library(moire, lib.loc = lib))

long <- as.data.frame(moire::namibia_data)
long <- long[long$Region == "Zambezi", c("sample_id", "locus", "allele")]
data <- load_long_form_data(long)

configs <- list(
  plain = list(),
  clone_sharing = list(clone_sharing = TRUE),
  clone_families = list(clone_sharing = TRUE, clone_families = TRUE)
)

time_config <- function(opts, k) {
  opts <- c(opts, list(
    num_populations = k, verbose = FALSE, burnin = warmup,
    samples_per_chain = sweeps, pt_chains = 1, seed = 2026L
  ))
  # Random starting labels, passed explicitly: NULL in a list is dropped.
  if (k > 1) {
    set.seed(2026)
    opts$initial_population_labels <- sample.int(k, length(data$sample_ids), replace = TRUE)
  }
  run_args <- moire:::chain_args(do.call(moire:::resolve_mcmc_args, c(list(data), opts)), 1)
  start <- Sys.time()
  res <- moire:::sweep_timing_probe(run_args, warmup, sweeps)
  res$per_sweep_ms <- 1000 * res$seconds / sweeps
  attr(res, "wall") <- as.numeric(Sys.time() - start, units = "secs")
  res
}

rows <- list()
for (k in c(1L, 8L)) {
  for (name in names(configs)) {
    res <- time_config(configs[[name]], k)
    res$config <- name
    res$k <- k
    rows[[length(rows) + 1]] <- res
    cat(sprintf("%-15s K = %d: %.1f ms per timed sweep (%.0f s with warm-up)\n",
                name, k, sum(res$per_sweep_ms), attr(res, "wall")))
  }
}
all <- do.call(rbind, rows)

for (k in c(1L, 8L)) {
  sub <- all[all$k == k, ]
  wide <- reshape(sub[, c("move", "config", "per_sweep_ms")], idvar = "move",
                  timevar = "config", direction = "wide")
  names(wide) <- sub("per_sweep_ms.", "", names(wide), fixed = TRUE)
  wide[is.na(wide)] <- 0
  wide <- wide[order(-wide[[ncol(wide)]]), ]
  cat(sprintf("\nK = %d, ms per sweep by move\n", k))
  wide[-1] <- round(wide[-1], 2)
  print(wide, row.names = FALSE)
}
if (!is.null(out)) saveRDS(all, out)
