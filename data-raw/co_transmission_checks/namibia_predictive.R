# Posterior predictive check on the Namibia data (ADR-0009, postscript 2).
#
# Both within-host models can match any mean lineage count; they differ in
# how the across-locus variance of the allele count is constrained, which
# is what the co-transmission decomposition rests on. This fits one model
# at num_populations = 8 to the bundled namibia_data (2585 samples, 26
# microsatellites), replicates the allele counts from the fit's own draws,
# and compares dispersion statistics against the observed ones.
#
#   Rscript data-raw/co_transmission_checks/namibia_predictive.R \
#     <lib> <co_transmission|relatedness> <out.rds>
#
# <lib> is the library holding the moire build to test. MOIRE_CHECK_SWEEPS
# sets burn-in (samples are two thirds of it, unthinned), and
# MOIRE_CHECK_DRAWS the replicates per chain.

args <- commandArgs(trailingOnly = TRUE)
lib <- args[1]
model <- match.arg(args[2], c("co_transmission", "relatedness"))
out <- args[3]
library(moire, lib.loc = lib)

burnin <- as.integer(Sys.getenv("MOIRE_CHECK_SWEEPS", "3000"))
draws_per_chain <- as.integer(Sys.getenv("MOIRE_CHECK_DRAWS", "100"))

# Allele count per locus and sample, NA where the observation is missing.
observed_counts <- function(dat) {
  counts <- t(sapply(dat$data, function(locus) {
    sapply(locus, function(v) sum(v > 0))
  }))
  counts[counts == 0] <- NA
  counts[dat$is_missing] <- NA
  counts
}

# The statistics of ADR-0009's table, on a [locus x sample] count matrix.
# Per-sample variance is across loci. The between-locus component is the
# variance of the locus effects once each sample's mean is removed, and the
# residual is the per-sample variance once the locus effects are removed
# too.
dispersion_stats <- function(x) {
  ok <- !is.na(x)
  keep <- colSums(ok) >= 2
  per_mean <- colMeans(x, na.rm = TRUE)
  per_var <- apply(x, 2, var, na.rm = TRUE)
  centered <- sweep(x, 2, per_mean)
  locus_effect <- rowMeans(centered, na.rm = TRUE)
  residual <- sweep(centered, 1, locus_effect)
  c(
    mean_count = mean(per_mean),
    mean_var = mean(per_var[keep]),
    sd_var = sd(per_var[keep]),
    slope = unname(coef(lm(per_var[keep] ~ per_mean[keep]))[2]),
    one = mean(x[ok] == 1),
    five_plus = mean(x[ok] >= 5),
    between = var(locus_effect),
    residual = mean(apply(residual, 2, var, na.rm = TRUE)[keep])
  )
}

# One replicate of the allele counts from recorded step `step` of `chain`:
# lineages per locus from the sample's lineage law, alleles from its
# population's table, then the presence/absence observation model with the
# sample's error rates (expected counts per locus, spread over the alleles).
replicate_counts <- function(chain, step, is_missing, n_alleles) {
  at <- function(field) vapply(chain[[field]], `[[`, numeric(1), step)
  z <- at("population_labels")
  m <- at("coi")
  eps_pos <- at("eps_pos")
  eps_neg <- at("eps_neg")
  if (model == "co_transmission") {
    b <- at("co_transmitting")
    psi <- chain$co_transmission_duplication[[step]]
  } else {
    r <- at("relatedness")
  }
  n <- length(m)
  counts <- matrix(NA_integer_, length(n_alleles), n)
  for (l in seq_along(n_alleles)) {
    a <- n_alleles[l]
    d <- if (model == "co_transmission") {
      m + rbinom(n, b, psi)
    } else {
      1 + rbinom(n, m - 1, 1 - r)
    }
    present <- matrix(FALSE, n, a)
    for (k in unique(z)) {
      idx <- which(z == k)
      alleles <- sample.int(
        a, sum(d[idx]), replace = TRUE,
        prob = chain$allele_freqs[[k]][[l]][[step]]
      )
      present[cbind(rep(idx, d[idx]), alleles)] <- TRUE
    }
    kept <- matrix(runif(n * a), n, a) >= eps_neg / a
    false_pos <- matrix(runif(n * a), n, a) < eps_pos / a
    called <- rowSums((present & kept) | (!present & false_pos))
    called[called == 0] <- NA
    counts[l, ] <- called
  }
  counts[is_missing] <- NA
  counts
}

dat <- load_long_form_data(namibia_data)
started <- Sys.time()
fit <- run_mcmc(
  dat, co_transmission = model == "co_transmission",
  num_populations = 8, burnin = burnin,
  samples_per_chain = round(2 * burnin / 3), thin = 1,
  num_chains = 2, num_cores = 2, pt_chains = 1, seed = 2026L,
  verbose = TRUE
)
minutes <- as.numeric(difftime(Sys.time(), started, units = "mins"))

set.seed(7)
observed <- dispersion_stats(observed_counts(dat))
n_alleles <- vapply(dat$data, function(locus) length(locus[[1]]), integer(1))
replicated <- do.call(rbind, lapply(fit$chains, function(chain) {
  steps <- length(chain$population_labels[[1]])
  picks <- round(seq(1, steps, length.out = draws_per_chain))
  t(vapply(picks, function(s) {
    dispersion_stats(replicate_counts(chain, s, dat$is_missing, n_alleles))
  }, numeric(length(observed))))
}))

summary_table <- data.frame(
  statistic = names(observed),
  observed = unname(observed),
  replicated = colMeans(replicated),
  p_upper = colMeans(sweep(replicated, 2, observed, `>=`))
)

res <- list(
  model = model, lib = lib, minutes = minutes, burnin = burnin,
  predictive = summary_table, replicated = replicated,
  weights = summarize_population_weights(fit),
  population_coi = summarize_population_coi(fit),
  membership = summarize_population_membership(fit)
)
if (model == "co_transmission") {
  res$co_transmission <- summarize_co_transmission(fit)
}
saveRDS(res, out)
saveRDS(fit, sub("\\.rds$", "_fit.rds", out))
print(summary_table, digits = 3)
