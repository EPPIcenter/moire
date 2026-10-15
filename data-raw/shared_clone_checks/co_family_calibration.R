# ADR-0015, check 4 as amended on 2026-10-14 (ticket 12): co-family
# probabilities calibrated. On data drawn from the prior, a pair's co-family
# probability is the probability that it carries clones of one family, so
# among pairs of carriers of different true clones with co-family near q,
# about a share q should carry clones of one true family.
#
# Each data set is the recovery design (120 samples, 30 loci of 8 alleles,
# 60% of samples carrying a shared clone, clone concentration 8) with the
# family joining rate xi ~ Beta(1, 1) and the family copying rate phi /
# 0.95 ~ Beta(4, 2), the fit's priors. The rest is fixed at the design's
# values, and the simulator's clones are not the fit's slot process, so the
# check is approximate: it holds the families to their prior given the
# clones, which is the part chance look-alikes test. Pairs within a data
# set share families, so each bin's interval resamples data sets.
#
# Pairs of carriers of one true clone are reported too, as a control on
# co-carriage. Run from the package root:
#
#   Rscript data-raw/shared_clone_checks/co_family_calibration.R <lib> [data_seeds] [cores] [out.rds] ["<extra run_mcmc args>"]
#
# [data_seeds] an R expression (default 1:40); [cores] parallel fits
# (default 6), each of two chains on one core.

a <- commandArgs(trailingOnly = TRUE)
lib <- a[1]
data_seeds <- if (length(a) >= 2) eval(parse(text = a[2])) else 1:40
cores <- if (length(a) >= 3) as.integer(a[3]) else 6L
out <- if (length(a) >= 4 && nzchar(a[4])) a[4] else NA
extra <- eval(parse(text = paste0("list(", if (length(a) >= 5) a[5] else "", ")")))
suppressMessages(library(moire, lib.loc = lib))

# The fit's priors on the family layer (run_mcmc's defaults).
join_alpha <- 1
join_beta <- 1
copy_alpha <- 4
copy_beta <- 2
copy_max <- 0.95
# Bins of the co-family probability, finer near 0 where most pairs fall.
breaks <- c(0, 0.02, 0.1, 0.3, 0.5, 0.7, 0.9, 1)
# Data-set resamples for each bin's interval, and the fewest data sets a
# bin needs for one.
resamples <- 2000L
min_data_sets <- 10L

one_data_set <- function(seed) {
  set.seed(seed)
  xi <- stats::rbeta(1, join_alpha, join_beta)
  phi <- copy_max * stats::rbeta(1, copy_alpha, copy_beta)
  sim <- simulate_data(
    coi_rate = 1.5, num_samples = 120,
    locus_freq_alphas = replicate(30, rep(1, 8), simplify = FALSE),
    epsilon_pos = 0.005, epsilon_neg = 0.1,
    clone_sharing_fraction = 0.6, clone_concentration = 8,
    clone_families = TRUE, family_joining_rate = xi, family_copying_rate = phi
  )
  fit <- do.call(run_mcmc, c(list(sim, clone_sharing = TRUE, clone_families = TRUE,
                  num_chains = 2, num_cores = 1, burnin = 1000,
                  samples_per_chain = 300, verbose = FALSE, seed = 11L), extra))
  n <- length(sim$sample_ids)
  co_family <- moire:::co_carriage_matrix(fit$chains, n, by_family = TRUE)
  co_carriage <- moire:::co_carriage_matrix(fit$chains, n)
  carriers <- which(!is.na(sim$sample_clone))
  pairs <- t(utils::combn(carriers, 2))
  clone <- sim$sample_clone
  family <- sim$clone_family[clone]
  data.frame(
    seed = seed, xi = xi, phi = phi,
    same_clone = clone[pairs[, 1]] == clone[pairs[, 2]],
    related = family[pairs[, 1]] == family[pairs[, 2]],
    co_family = co_family[pairs],
    co_carriage = co_carriage[pairs]
  )
}

started <- Sys.time()
pairs <- do.call(rbind, parallel::mclapply(data_seeds, one_data_set,
                                           mc.cores = cores))
cat(sprintf("%d data sets, %.1f minutes; xi from %.2f to %.2f, phi from %.2f to %.2f\n",
            length(unique(pairs$seed)),
            as.numeric(difftime(Sys.time(), started, units = "mins")),
            min(pairs$xi), max(pairs$xi), min(pairs$phi), max(pairs$phi)))

# Per bin of `prob`, the pairs, the mean probability, the share of pairs
# where `truth` holds, and that share's 90% interval over resampled data
# sets.
calibration <- function(prob, truth, seed) {
  bin <- cut(prob, breaks, include.lowest = TRUE)
  seeds <- unique(seed)
  by_seed <- split(seq_along(prob), seed)
  boot <- replicate(resamples, {
    rows <- unlist(by_seed[as.character(sample(seeds, replace = TRUE))])
    tapply(truth[rows], bin[rows], mean)
  })
  res <- data.frame(
    bin = levels(bin),
    pairs = as.vector(table(bin)),
    data_sets = as.vector(tapply(seed, bin, function(s) length(unique(s)))),
    mean_prob = as.vector(tapply(prob, bin, mean)),
    share_true = as.vector(tapply(truth, bin, mean)),
    lo = apply(boot, 1, stats::quantile, 0.05, na.rm = TRUE),
    hi = apply(boot, 1, stats::quantile, 0.95, na.rm = TRUE)
  )
  # A bin seen in few data sets has no usable interval.
  res$inside <- ifelse(res$data_sets >= min_data_sets,
                       res$lo <= res$mean_prob & res$mean_prob <= res$hi, NA)
  res
}

different <- !pairs$same_clone
cat("\nCo-family, pairs of carriers of different true clones (truth: one family):\n")
family_cal <- calibration(pairs$co_family[different], pairs$related[different],
                          pairs$seed[different])
print(family_cal, digits = 3, row.names = FALSE)
cat("\nCo-carriage, all pairs of carriers (truth: one clone), the control:\n")
clone_cal <- calibration(pairs$co_carriage, pairs$same_clone, pairs$seed)
print(clone_cal, digits = 3, row.names = FALSE)
if (!is.na(out)) saveRDS(list(pairs = pairs, family = family_cal, clone = clone_cal), out)
