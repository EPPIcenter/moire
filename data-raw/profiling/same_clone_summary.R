# Two builds whose summarize_shared_clones() should give the same tables
# from the same fit: for changes to how the summary is computed (how
# posterior_sets() matches cores to a step's clones or groups), not to
# what it is. Fits simulated data with shared clones in related groups (80
# samples, 10 loci of 5 alleles, two chains of 100 recorded steps) with the
# first build, in three
# configurations: `families` (related groups under the urn, K = 1),
# `populations` (the same at K = 3) and `kin` (four known sites with known
# tables, two parents, free origins, descent shares). Each build then
# summarises every fit with chains merged, chain by chain, and at a
# threshold of 0.2, where more cores merge. Run from the package root:
#
#   Rscript data-raw/profiling/same_clone_summary.R <lib_a> <lib_b> [--seeds=4] [--cores=4] [--samples=80] [--steps=100]
#
# A build from before posterior_sets() looked each core's samples up takes
# minutes a summary at 120 samples and 150 steps, so keep these small when
# one of the builds is that old.
#
# Prints, per configuration, how many summaries are identical and, where
# one is not, the tables that differ with all.equal()'s account of them
# (the carriage shares are counts over the steps, which the two builds may
# round differently in the last place).

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) as.integer(sub(".*=", "", hit)) else default
}
libs <- grep("^--", args, value = TRUE, invert = TRUE)
seeds <- opt("seeds", 4L)
cores <- opt("cores", 4L)
samples <- opt("samples", 80L)
steps <- opt("steps", 100L)
done <- function(value, file) {
  saveRDS(value, file)
  quit(save = "no")
}

if (length(libs) >= 1 && libs[1] == "fit") {
  suppressMessages(library(moire, lib.loc = libs[2]))
  seed <- as.integer(libs[4])
  set.seed(20 + seed)
  sim <- simulate_data(
    coi_rate = 1.5, num_samples = samples,
    locus_freq_alphas = replicate(10, rep(1, 5), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.05,
    clone_sharing_fraction = 0.6, clone_concentration = 2,
    clone_families = TRUE, group_drift = 0.36
  )
  opts <- list(
    sim, is_missing = sim$is_missing, verbose = FALSE, burnin = 300,
    samples_per_chain = 2L * steps, thin = 2, pt_chains = 1, num_chains = 2,
    clone_sharing = TRUE, clone_families = TRUE, seed = seed
  )
  if (libs[3] == "populations") {
    opts <- c(opts, list(num_populations = 3, population_concentration = 1))
  }
  if (libs[3] == "kin") {
    site_freqs <- replicate(4, replicate(10, {
      f <- stats::rgamma(5, 1)
      f / sum(f)
    }, simplify = FALSE), simplify = FALSE)
    opts <- c(opts, list(
      population_labels = rep(c("a", "b", "c", "d"), length.out = samples),
      group_parents = 2L, free_origin = TRUE, site_freqs = site_freqs
    ))
  }
  done(do.call(run_mcmc, opts), libs[5])
}

if (length(libs) >= 1 && libs[1] == "summarise") {
  suppressMessages(library(moire, lib.loc = libs[2]))
  fit <- readRDS(libs[3])
  done(list(
    merged = summarize_shared_clones(fit),
    by_chain = summarize_shared_clones(fit, merge_chains = FALSE),
    low_threshold = summarize_shared_clones(fit, threshold = 0.2)
  ), libs[4])
}

script <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))
in_batches <- function(calls) {
  failed <- unlist(parallel::mclapply(calls, function(call) {
    system2("Rscript", c(script, call))
  }, mc.cores = cores)) != 0
  if (any(failed)) stop(sum(failed), " of ", length(calls), " runs failed")
}
fits <- expand.grid(seed = seq_len(seeds), config = c("families", "populations", "kin"),
                    stringsAsFactors = FALSE)
fits$file <- vapply(seq_len(nrow(fits)), function(i) tempfile(fileext = ".rds"), "")
in_batches(lapply(seq_len(nrow(fits)), function(i) {
  c("fit", libs[1], fits$config[i], fits$seed[i], fits$file[i],
    paste0("--samples=", samples), paste0("--steps=", steps))
}))
jobs <- merge(fits, data.frame(lib = libs[1:2], stringsAsFactors = FALSE))
jobs$out <- vapply(seq_len(nrow(jobs)), function(i) tempfile(fileext = ".rds"), "")
in_batches(lapply(seq_len(nrow(jobs)), function(i) {
  c("summarise", jobs$lib[i], jobs$file[i], jobs$out[i])
}))

for (config in unique(fits$config)) {
  same <- 0L
  total <- 0L
  kept <- 0L
  for (seed in seq_len(seeds)) {
    of <- function(lib) readRDS(jobs$out[jobs$lib == lib & jobs$config == config & jobs$seed == seed])
    a <- of(libs[1])
    b <- of(libs[2])
    for (how in names(a)) {
      total <- total + 1L
      kept <- kept + nrow(a[[how]]$clones)
      if (identical(a[[how]], b[[how]])) {
        same <- same + 1L
        next
      }
      for (table in names(a[[how]])) {
        if (!identical(a[[how]][[table]], b[[how]][[table]])) {
          cat(sprintf("%s, seed %d, %s, $%s: %s\n", config, seed, how, table,
                      paste(format(all.equal(a[[how]][[table]], b[[how]][[table]], tolerance = 0)),
                            collapse = "; ")))
        }
      }
    }
  }
  cat(sprintf("%s: %d of %d summaries identical (%d posterior clones in all)\n", config, same, total, kept))
}
