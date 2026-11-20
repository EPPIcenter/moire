# The Namibia microsatellites fitted with the model ADR-0017 settled on for
# known sites: each health facility a site, the sites' tables under the
# site field (facility coordinates from data-raw/spatial_namibia/
# facilities.csv, which fit_namibia.R writes), clone sharing with related
# groups of two parents and free origins, and the defaults otherwise (kin
# moves on, no table shift, no clone formation hold). Real data are read,
# not gated (ADR-0017): this is for whether the chains agree, and what
# they say. Run from the package root:
#
#   Rscript data-raw/real_data/known_sites_fit.R <lib> <fit.rds> <region>
#
# <region> is Zambezi, Kavango or all. BURNIN (default 6000), SAMPLES
# (4000), THIN (5), CHAINS (4), CORES (CHAINS) and SEED (2026) in the
# environment, SLOT_GROUP_LIMIT=<k> for the slot move's group limit
# (slot_group_limit; the build's default without it), MAX_SHARED_CLONES=<k>
# for a sample's clone slots, min(COI, k) (max_shared_clones; the default
# without it),
# and DESCENT_SHARE=true for a descent share for each clone of
# a related group (`descent_share`, ADR-0017 step 6; without it none,
# whatever run_mcmc's default), with which OUTCROSS=true lets a group's
# partial members form outcrosses (`outcross`, step 8). MAX_RUNTIME, in
# minutes, ends each chain there with what it has recorded (`max_runtime`),
# so that a job's time limit doesn't lose the fit. Progress goes to stdout
# (verbose = TRUE).

a <- commandArgs(trailingOnly = TRUE)
lib <- a[1]
fit_path <- a[2]
region <- a[3]
env_int <- function(name, default) as.integer(Sys.getenv(name, default))
chains <- env_int("CHAINS", "4")
suppressMessages(library(moire, lib.loc = lib))

long <- as.data.frame(moire::namibia_data)
if (region != "all") long <- long[long$Region == region, ]
if (!nrow(long)) stop("no samples in region ", region)
data <- load_long_form_data(long[, c("sample_id", "locus", "allele")],
                            warn_uninformative = FALSE)
facility <- long$HealthFacility[match(data$sample_ids, long$sample_id)]

facilities <- utils::read.csv("data-raw/spatial_namibia/facilities.csv",
                              stringsAsFactors = FALSE)
sites <- sort(unique(facility))
labels <- match(facility, sites)
names(labels) <- data$sample_ids
coordinates <- as.matrix(facilities[match(sites, facilities$HealthFacility),
                                    c("east_km", "north_km")])
if (anyNA(coordinates)) stop("a facility has no coordinates")
rownames(coordinates) <- seq_along(sites)
cat(sprintf("%s: %d samples, %d loci, %d sites\n", region,
            length(data$sample_ids), length(data$loci), length(sites)))

descent <- Sys.getenv("DESCENT_SHARE") == "true"
outcross <- Sys.getenv("OUTCROSS") == "true"
t0 <- Sys.time()
fit <- do.call(run_mcmc, c(list(
  data, data$is_missing,
  population_labels = labels,
  site_field = TRUE, site_coordinates = coordinates,
  free_origin = TRUE,
  clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
  burnin = env_int("BURNIN", "6000"),
  samples_per_chain = env_int("SAMPLES", "4000"),
  thin = env_int("THIN", "5"),
  num_chains = chains, num_cores = env_int("CORES", chains),
  seed = env_int("SEED", "2026"), verbose = TRUE,
  max_runtime = as.numeric(Sys.getenv("MAX_RUNTIME", "Inf"))
), if ("descent_share" %in% names(formals(run_mcmc))) list(descent_share = descent),
   if (outcross) list(outcross = TRUE),
   if (nzchar(Sys.getenv("SLOT_GROUP_LIMIT")))
     list(slot_group_limit = env_int("SLOT_GROUP_LIMIT", "0")),
   if (nzchar(Sys.getenv("MAX_SHARED_CLONES")))
     list(max_shared_clones = env_int("MAX_SHARED_CLONES", "3"))))
minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
saveRDS(list(fit = fit, region = region, sites = sites, minutes = minutes),
        fit_path)
cat(sprintf("\n%s: %d chains, %.1f minutes\n", region, chains, minutes))
