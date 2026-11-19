# Where a sweep's time goes, move by move, in the paper's configuration on
# Zambezi (namibia_data, Region == "Zambezi"): known sites (health
# facilities) with the site field, free origins, two parents and descent
# shares, as data-raw/real_data/known_sites_fit.R fits them. One chain, no
# parallel tempering, timed by sweep_timing_probe after a warm-up of
# burn-in sweeps (past clone formation). Run once per build, from the
# package root:
#
#   Rscript data-raw/profiling/paper_config_moves.R <lib> <label> <out.rds> [warmup] [sweeps]
#
# SIDES=false in the environment runs with parent_sides = FALSE where the
# build has that option; LIMIT=<k> with slot_group_limit = k.

a <- commandArgs(trailingOnly = TRUE)
lib <- a[1]
label <- a[2]
out <- a[3]
warmup <- if (length(a) >= 4) as.integer(a[4]) else 300L
sweeps <- if (length(a) >= 5) as.integer(a[5]) else 100L
suppressMessages(library(moire, lib.loc = lib))

long <- as.data.frame(moire::namibia_data)
long <- long[long$Region == "Zambezi", ]
data <- load_long_form_data(long[, c("sample_id", "locus", "allele")],
                            warn_uninformative = FALSE)
facility <- long$HealthFacility[match(data$sample_ids, long$sample_id)]
facilities <- utils::read.csv("data-raw/spatial_namibia/facilities.csv",
                              stringsAsFactors = FALSE)
sites <- sort(unique(facility))
labels <- stats::setNames(match(facility, sites), data$sample_ids)
coordinates <- as.matrix(facilities[match(sites, facilities$HealthFacility),
                                    c("east_km", "north_km")])
rownames(coordinates) <- seq_along(sites)

opts <- list(
  population_labels = labels, site_field = TRUE, site_coordinates = coordinates,
  free_origin = TRUE, clone_sharing = TRUE, clone_families = TRUE,
  group_parents = 2L, descent_share = TRUE,
  verbose = FALSE, burnin = warmup, samples_per_chain = sweeps, pt_chains = 1,
  seed = 2026L
)
if ("parent_sides" %in% names(formals(run_mcmc)) &&
    Sys.getenv("SIDES", "true") == "false") {
  opts$parent_sides <- FALSE
}
if (nzchar(Sys.getenv("LIMIT"))) {
  opts$slot_group_limit <- as.integer(Sys.getenv("LIMIT"))
}
run_args <- moire:::chain_args(do.call(moire:::resolve_mcmc_args, c(list(data), opts)), 1)
start <- Sys.time()
res <- moire:::sweep_timing_probe(run_args, warmup, sweeps)
res$per_sweep_ms <- 1000 * res$seconds / sweeps
res$label <- label
wall <- as.numeric(Sys.time() - start, units = "secs")
cat(sprintf("%s: %d samples, %d sites; %.1f ms per timed sweep (%.0f s with warm-up)\n",
            label, length(data$sample_ids), length(sites), sum(res$per_sweep_ms), wall))
res <- res[order(-res$per_sweep_ms), ]
print(res[, c("move", "per_sweep_ms")], row.names = FALSE, digits = 3)
saveRDS(res, out)
