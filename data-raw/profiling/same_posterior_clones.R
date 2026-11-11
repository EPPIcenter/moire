# Two builds that should sample the same posterior with clone sharing: one
# simulated data set with shared clones in related groups (60 samples, 10
# loci of 5 alleles), one chain per seed and build, the same seeds for both
# builds, in three configurations: `families` (related groups under the
# urn, K = 1), `populations` (the same at K = 3 under the automatic label
# schedule, whose choice follows the sweep's count of transmission
# evaluations, so a build that makes fewer can run different chains) and
# `kin` (four known sites with known tables, two parents, free origins).
# All run the kin-table moves. Compares each build's posterior
# means of the clone layer's rates, the mean COI, the log-likelihood and
# the counts of filled slots, shared clones and related groups. For changes
# that keep the target but not the chain (rounding-level changes to how a
# clone move scores its options), which bit identity cannot check. Run from
# the package root:
#
#   Rscript data-raw/profiling/same_posterior_clones.R <lib_a> <lib_b> [--sweeps=4000] [--burnin=1000] [--seeds=6] [--cores=4]
#
# Prints, per configuration and quantity, the two builds' means and z, the
# difference over the spread of the chains' means, and how many chains of
# the second build are identical to the first's.

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) as.integer(sub(".*=", "", hit)) else default
}
libs <- grep("^--", args, value = TRUE, invert = TRUE)
sweeps <- opt("sweeps", 4000L)
burnin <- opt("burnin", 1000L)
seeds <- opt("seeds", 6L)
cores <- opt("cores", 4L)

if (length(libs) >= 1 && libs[1] == "run") {
  suppressMessages(library(moire, lib.loc = libs[2]))
  set.seed(21)
  sim <- simulate_data(
    coi_rate = 1.5, num_samples = 60,
    locus_freq_alphas = replicate(10, rep(1, 5), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.05,
    clone_sharing_fraction = 0.6, clone_concentration = 2,
    clone_families = TRUE, group_drift = 0.36
  )
  opts <- list(
    sim, is_missing = sim$is_missing, verbose = FALSE, burnin = burnin,
    samples_per_chain = sweeps, thin = 1, pt_chains = 1,
    clone_sharing = TRUE, clone_families = TRUE, seed = as.integer(libs[4])
  )
  if (libs[3] == "populations") {
    opts <- c(opts, list(num_populations = 3, population_concentration = 1))
  }
  if (libs[3] == "kin") {
    set.seed(22)
    site_freqs <- replicate(4, replicate(10, {
      f <- stats::rgamma(5, 1)
      f / sum(f)
    }, simplify = FALSE), simplify = FALSE)
    opts <- c(opts, list(
      population_labels = rep(c("a", "b", "c", "d"), length.out = 60),
      group_parents = 2L, free_origin = TRUE, site_freqs = site_freqs
    ))
  }
  ch <- do.call(run_mcmc, opts)$chains[[1]]
  draws <- data.frame(
    clone_fill_rate = unlist(ch$clone_fill_rate),
    clone_concentration = unlist(ch$clone_concentration),
    founder_mismatch_rate = unlist(ch$founder_mismatch_rate),
    family_joining_rate = unlist(ch$family_joining_rate),
    mean_coi = unlist(ch$mean_coi),
    llik = unlist(ch$llik_sample)
  )
  # Each draw's clones by sample: the slots filled, the clones with two or
  # more carriers, and the related groups of the clones carried.
  for (t in seq_len(nrow(draws))) {
    carried <- unlist(lapply(ch$carried_clones, function(s) s[[t]]))
    draws$filled_slots[t] <- length(carried)
    draws$shared_clones[t] <- sum(table(carried) > 1)
    draws$groups[t] <- length(unique(ch$clone_family[[t]][unique(carried)]))
  }
  saveRDS(draws, paste0(libs[5], ".part"))
  file.rename(paste0(libs[5], ".part"), libs[5])
  quit(save = "no")
}

script <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))
jobs <- expand.grid(lib = libs, seed = seq_len(seeds), config = c("families", "populations", "kin"),
                    stringsAsFactors = FALSE)
jobs$file <- vapply(seq_len(nrow(jobs)), function(i) tempfile(fileext = ".rds"), "")
for (start in seq(1, nrow(jobs), by = cores)) {
  batch <- start:min(start + cores - 1, nrow(jobs))
  for (i in batch) {
    system2("Rscript", c(script, "run", jobs$lib[i], jobs$config[i], jobs$seed[i],
                         jobs$file[i], paste0("--sweeps=", sweeps),
                         paste0("--burnin=", burnin)), wait = FALSE)
  }
  while (!all(file.exists(jobs$file[batch]))) Sys.sleep(2)
}
res <- lapply(jobs$file, readRDS)

for (config in unique(jobs$config)) {
  of <- function(lib) res[jobs$lib == lib & jobs$config == config]
  means <- function(lib) do.call(rbind, lapply(of(lib), colMeans))
  a <- means(libs[1])
  b <- means(libs[2])
  se <- sqrt(apply(a, 2, var) / nrow(a) + apply(b, 2, var) / nrow(b))
  z <- (colMeans(b) - colMeans(a)) / se
  cat(sprintf("\n%s: %d of %d chains identical\n", config,
              sum(mapply(identical, of(libs[1]), of(libs[2]))), seeds))
  print(data.frame(quantity = names(z), a = signif(colMeans(a), 5),
                   b = signif(colMeans(b), 5), z = round(z, 2)), row.names = FALSE)
  cat(sprintf("largest |z| %.2f (%s)\n", max(abs(z)), names(z)[which.max(abs(z))]))
}
