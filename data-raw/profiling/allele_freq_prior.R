# The allele-frequency move (update_p) against its prior: no data (every
# observation missing), one population, loci of 2, 5, 12 and 30 alleles, so
# every frequency is marginally Beta(1, A - 1) under the flat Dirichlet.
# Compares one allele's draws at each locus with that law (mean, variance,
# and the chance of falling below five of its quantiles), in batch-means
# standard errors, for each build given. Run from the package root:
#
#   Rscript data-raw/profiling/allele_freq_prior.R <lib> [<lib> ...] [--sweeps=40000]
#
# Check a new proposal with a planted error as well (a Hastings term left
# out): the check is evidence only if that build fails it.

args <- commandArgs(trailingOnly = TRUE)
libs <- grep("^--", args, value = TRUE, invert = TRUE)
sweeps_arg <- grep("^--sweeps=", args, value = TRUE)
sweeps <- if (length(sweeps_arg)) as.integer(sub(".*=", "", sweeps_arg)) else 40000L

if (length(libs) == 3 && libs[1] == "run") {
  suppressMessages(library(moire, lib.loc = libs[2]))
  alleles <- c(2, 5, 12, 30)
  set.seed(3)
  sim <- simulate_data(
    coi_rate = 1, num_samples = 5,
    locus_freq_alphas = lapply(alleles, function(a) rep(1, a)),
    epsilon_pos = 0.01, epsilon_neg = 0.05
  )
  sim$is_missing[] <- TRUE
  fit <- run_mcmc(sim, is_missing = sim$is_missing, verbose = FALSE,
                  burnin = 1000, samples_per_chain = sweeps, thin = 10,
                  pt_chains = 1, max_coi = 6, seed = 5L)
  draws <- fit$chains[[1]]$allele_freqs[[1]]
  saveRDS(list(alleles = alleles, draws = draws), libs[3])
  quit(save = "no")
}

batch_se <- function(x, batches = 20) {
  b <- split(x, cut(seq_along(x), batches))
  sd(vapply(b, mean, numeric(1))) / sqrt(batches)
}

script <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))
for (lib in libs) {
  out <- tempfile(fileext = ".rds")
  system2("Rscript", c(script, "run", lib, out, paste0("--sweeps=", sweeps)))
  res <- readRDS(out)
  cat("\n", lib, "\n", sep = "")
  rows <- list()
  for (l in seq_along(res$alleles)) {
    a <- res$alleles[l]
    # draws[[l]] is a list over steps of the locus's frequency vector.
    m <- do.call(rbind, res$draws[[l]])
    qs <- qbeta(c(0.01, 0.1, 0.5, 0.9, 0.99), 1, a - 1)
    # One allele's series (the alleles are exchangeable, and the locus's
    # mean is one over A by construction), with its batch-means errors.
    x <- m[, 1]
    stats <- c(
      mean = mean(x) - 1 / a,
      var = mean((x - 1 / a)^2) - (a - 1) / (a^2 * (a + 1)),
      setNames(vapply(qs, function(q) mean(x < q), numeric(1)) -
                 c(0.01, 0.1, 0.5, 0.9, 0.99),
               paste0("below_q", c(1, 10, 50, 90, 99)))
    )
    ses <- c(batch_se(x), batch_se((x - 1 / a)^2),
             vapply(qs, function(q) batch_se(as.numeric(x < q)), numeric(1)))
    rows[[l]] <- data.frame(alleles = a, stat = names(stats),
                            diff = signif(stats, 3),
                            z = round(stats / ses, 2))
  }
  print(do.call(rbind, rows), row.names = FALSE)
}
