# Seconds per sweep, move by move, as the sample count grows: Namibia
# (namibia_data) subsampled to N samples, one chain, no parallel tempering,
# timed by sweep_timing_probe after a short warm-up. Configurations: K = 1,
# K = 8 and known sites (population_labels = HealthDistrict). Run from the
# package root:
#
#   Rscript data-raw/profiling/scaling.R <lib> [warmup] [sweeps] [out.rds]
#
# <lib> holds the moire build to time. Prints ms per sweep by move.

args <- commandArgs(trailingOnly = TRUE)
lib <- args[1]
warmup <- if (length(args) >= 2) as.integer(args[2]) else 100L
sweeps <- if (length(args) >= 3) as.integer(args[3]) else 50L
out <- if (length(args) >= 4) args[4] else NULL
suppressMessages(library(moire, lib.loc = lib))

long <- as.data.frame(moire::namibia_data)
ids <- unique(long$sample_id)
set.seed(1)
ids <- sample(ids)

time_config <- function(n, name) {
  sub <- long[long$sample_id %in% ids[seq_len(n)], ]
  data <- load_long_form_data(sub[, c("sample_id", "locus", "allele")])
  opts <- list(verbose = FALSE, burnin = warmup, samples_per_chain = sweeps,
               pt_chains = 1, seed = 2026L)
  if (name == "K8") {
    opts$num_populations <- 8L
    set.seed(2026)
    opts$initial_population_labels <- sample.int(8L, length(data$sample_ids), replace = TRUE)
  }
  if (name == "sites") {
    site <- sub$HealthDistrict[match(data$sample_ids, sub$sample_id)]
    opts$population_labels <- site
  }
  run_args <- moire:::chain_args(do.call(moire:::resolve_mcmc_args, c(list(data), opts)), 1)
  res <- moire:::sweep_timing_probe(run_args, warmup, sweeps)
  res$per_sweep_ms <- 1000 * res$seconds / sweeps
  res$config <- name
  res$n <- n
  res
}

rows <- list()
for (name in c("K1", "K8", "sites")) {
  for (n in c(300L, 1000L, length(ids))) {
    res <- time_config(n, name)
    rows[[length(rows) + 1]] <- res
    cat(sprintf("%-6s N = %4d: %7.1f ms per sweep\n", name, n, sum(res$per_sweep_ms)))
  }
}
all <- do.call(rbind, rows)

for (name in unique(all$config)) {
  sub <- all[all$config == name, ]
  wide <- reshape(sub[, c("move", "n", "per_sweep_ms")], idvar = "move",
                  timevar = "n", direction = "wide")
  names(wide) <- sub("per_sweep_ms.", "N", names(wide), fixed = TRUE)
  wide[is.na(wide)] <- 0
  wide <- wide[order(-wide[[ncol(wide)]]), ]
  wide[-1] <- round(wide[-1], 2)
  cat(sprintf("\n%s, ms per sweep by move\n", name))
  print(wide[wide[[ncol(wide)]] > 0.05, ], row.names = FALSE)
}
if (!is.null(out)) saveRDS(all, out)
