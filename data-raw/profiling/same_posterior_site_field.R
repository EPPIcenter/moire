# Two builds that should sample the same posterior under the site field
# (ADR-0017, step 4): the sites_field configuration of group_moves.R (deme
# sites with free origins, two parents, the site field) on a simulation
# with planted kin, one chain per seed and build, the same seeds for both
# builds, at most two chains running at a time. Compares each build's
# posterior means of the field's variance, length and nugget, a few site
# tables' entries, the mean COI and the log-likelihood. For changes that
# keep the target but not the chain (rounding-level changes to how a move
# scores its proposals), which bit identity cannot check. Run from the
# package root:
#
#   Rscript data-raw/profiling/same_posterior_site_field.R <lib_a> <lib_b> <data.rds> [--sweeps=3000] [--burnin=600] [--seeds=4]
#
# <data.rds> is the simulation (e.g. kin_r1_even_planted.rds, from
# data-raw/sampling_frame/planted_kin.R's `simulate` mode). Prints, per
# quantity, the two builds' means and z, the difference over the spread of
# the chains' means: chains from different seeds are independent, where a
# batch-means error within a chain understates the error of a slowly
# mixing one.

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) as.integer(sub(".*=", "", hit)) else default
}
pos <- grep("^--", args, value = TRUE, invert = TRUE)
sweeps <- opt("sweeps", 3000L)
burnin <- opt("burnin", 600L)
seeds <- opt("seeds", 4L)

# A few sites' tables: the first entries of the first loci.
tracked_sites <- 1:3
tracked_loci <- 1:2

if (length(pos) >= 1 && pos[1] == "run") {
  suppressMessages(library(moire, lib.loc = pos[2]))
  sim <- readRDS(pos[3])
  sites <- as.integer(factor(sim$demes))
  names(sites) <- sim$sample_ids
  site_xy <- apply(sim$coordinates, 2, function(x) tapply(x, sites, mean))
  fit <- run_mcmc(
    sim, is_missing = sim$is_missing, verbose = FALSE,
    clone_sharing = TRUE, clone_families = TRUE, group_drift_min = 0.4,
    group_parents = 2L, founder_mismatch_beta = 1e5, family_join_beta = 1,
    population_labels = sites, free_origin = TRUE, site_field = TRUE,
    site_coordinates = site_xy, burnin = burnin, samples_per_chain = sweeps,
    thin = 1, pt_chains = 1, seed = as.integer(pos[4])
  )
  ch <- fit$chains[[1]]
  draws <- data.frame(
    field_variance = unlist(ch$site_field_variance),
    field_length = unlist(ch$site_field_length),
    field_nugget = unlist(ch$site_field_nugget),
    mean_coi = unlist(ch$mean_coi),
    llik = unlist(ch$llik_sample)
  )
  for (d in tracked_sites) {
    for (l in tracked_loci) {
      steps <- do.call(rbind, ch$allele_freqs[[d]][[l]])
      for (a in seq_len(min(3, ncol(steps)))) {
        draws[[sprintf("site%d_locus%d_allele%d", d, l, a)]] <- steps[, a]
      }
    }
  }
  saveRDS(draws, paste0(pos[5], ".part"))
  file.rename(paste0(pos[5], ".part"), pos[5])
  quit(save = "no")
}

libs <- pos[1:2]
data <- pos[3]
script <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))
jobs <- expand.grid(seed = seq_len(seeds), lib = libs, stringsAsFactors = FALSE)
jobs$file <- vapply(seq_len(nrow(jobs)), function(i) tempfile(fileext = ".rds"), "")
# Two at a time, each seed's pair together.
for (start in seq(1, nrow(jobs), by = 2)) {
  batch <- start:min(start + 1, nrow(jobs))
  for (i in batch) {
    system2("Rscript", c(script, "run", jobs$lib[i], data, jobs$seed[i], jobs$file[i],
                         paste0("--sweeps=", sweeps), paste0("--burnin=", burnin)),
            wait = FALSE)
  }
  while (!all(file.exists(jobs$file[batch]))) Sys.sleep(5)
}
res <- lapply(jobs$file, readRDS)

chain_means <- function(lib) do.call(rbind, lapply(res[jobs$lib == lib], colMeans))
a <- chain_means(libs[1])
b <- chain_means(libs[2])
se <- sqrt(apply(a, 2, var) / nrow(a) + apply(b, 2, var) / nrow(b))
z <- (colMeans(b) - colMeans(a)) / se
out <- data.frame(quantity = names(z), a = signif(colMeans(a), 5),
                  b = signif(colMeans(b), 5), z = round(z, 2))
print(out, row.names = FALSE)
cat(sprintf("%d quantities; |z| > 2: %d, > 3: %d; largest |z| %.2f (%s)\n",
            length(z), sum(abs(z) > 2), sum(abs(z) > 3), max(abs(z)),
            names(z)[which.max(abs(z))]))
