# A speed-up that should leave the chains unchanged: runs clone sharing and
# clone families (star, and the urn at K = 3) at K = 1 and K = 3 (parallel
# tempering on) against two
# builds, each in its own R process, and compares the chains with
# identical(). At K = 3 the label schedule is fixed (label_gibbs_interval =
# 1) as well as automatic: the automatic schedule counts transmission
# evaluations as its cost, so a change that makes fewer of them can move it.
# Run from the package root:
#
#   Rscript data-raw/profiling/bit_identity.R <lib_before> <lib_after>

args <- commandArgs(trailingOnly = TRUE)

run_configurations <- function(lib, out) {
  suppressMessages(library(moire, lib.loc = lib))
  sim <- function(families) {
    set.seed(4)
    simulate_data(
      coi_rate = 1.5, num_samples = 40,
      locus_freq_alphas = replicate(8, rep(1, 5), simplify = FALSE),
      epsilon_pos = 0.01, epsilon_neg = 0.05,
      clone_sharing_fraction = 0.6, clone_concentration = 2,
      clone_families = families, family_copying_rate = 0.6
    )
  }
  d <- sim(FALSE)
  df <- sim(TRUE)
  base <- list(
    verbose = FALSE, burnin = 60, samples_per_chain = 40, pt_chains = 3,
    thin = 2, seed = 7L, clone_sharing = TRUE, max_shared_clones = 2
  )
  k3 <- list(num_populations = 3, population_concentration = 1)
  fixed <- list(label_gibbs_interval = 1L)
  cfgs <- list(
    sharing_k1 = list(d),
    sharing_k3_fixed = c(list(d), k3, fixed),
    sharing_k3_auto = c(list(d), k3),
    families_k1 = list(df, clone_families = TRUE),
    families_k3_fixed = c(list(df, clone_families = TRUE), k3, fixed),
    families_k3_auto = c(list(df, clone_families = TRUE), k3),
    urn_k3_fixed = c(list(df, clone_families = TRUE, family_founder_law = "urn"), k3, fixed)
  )
  res <- lapply(cfgs, function(cfg) {
    fit <- do.call(run_mcmc, c(cfg, base))
    fit$chains
  })
  saveRDS(res, out)
}

if (length(args) == 3 && args[1] == "--run") {
  run_configurations(args[2], args[3])
  quit(save = "no")
}

script <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))
outs <- c(tempfile(fileext = ".rds"), tempfile(fileext = ".rds"))
for (j in 1:2) {
  status <- system2("Rscript", c(script, "--run", args[j], outs[j]))
  if (status != 0) stop("run failed for ", args[j])
}
before <- readRDS(outs[1])
after <- readRDS(outs[2])
for (name in names(before)) {
  cat(sprintf("%-18s %s\n", name,
              if (identical(before[[name]], after[[name]])) "identical" else "DIFFERENT"))
}
