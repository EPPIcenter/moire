# Co-family calibration (ADR-0015 check 4) on data drawn from the fit's own
# prior: family_calibration.R's setting and simulator (30 samples, 10 loci
# of 5 alleles, every parameter from the prior), where co_family_calibration.R
# uses the recovery design and a simulator whose clones are not the fit's
# slot process. Under FAMILY_LAW=urn every clone, carried once included, is
# in the family process (ADR-0016, ticket 09). Every pair of samples is
# binned, since a selection that reads the truth (true carriers, pairs that
# share no true clone) is not calibrated even for an exact sampler; clones
# carried once are checked through posterior means of two counts against
# the truth: relatives that share no clone, and clones carried once in
# families of two or more. Replicate r has family_calibration.R's seeds, so
# its data. Run from the package root:
#
#   Rscript data-raw/shared_clone_checks/co_family_exact.R <lib> [replicates] [cores] [out.rds]
#
# [replicates] a count (default 400) or a range such as 401:800. Fits run
# family_calibration.R's length, the urn's at three times the burn-in
# (BURNIN_FACTOR overrides it).

a <- commandArgs(trailingOnly = TRUE)
lib <- a[1]
replicates <- if (length(a) >= 2) a[2] else "400"
replicates <- if (grepl(":", replicates)) {
  bounds <- as.integer(strsplit(replicates, ":")[[1]])
  seq(bounds[1], bounds[2])
} else {
  seq_len(as.integer(replicates))
}
cores <- if (length(a) >= 3) as.integer(a[3]) else 4L
out <- if (length(a) >= 4) a[4] else NA

# family_calibration.R's setting, prior and simulator, without running it.
source_calibration_setting <- function(lib) {
  exprs <- parse("data-raw/shared_clone_checks/family_calibration.R")
  stop_at <- which(vapply(exprs, function(e) {
    grepl("^if \\(prior_check\\)", deparse(e)[1])
  }, logical(1)))
  env <- globalenv()
  own <- mget(ls(env), envir = env)
  assign("commandArgs", function(...) c(lib, "0", "1"), envir = env)
  for (e in exprs[seq_len(max(stop_at) - 1)]) eval(e, env)
  rm("commandArgs", envir = env)
  invisible(list2env(own, envir = env))
}
source_calibration_setting(lib)

breaks <- c(0, 0.02, 0.1, 0.3, 0.5, 0.7, 0.9, 1)
resamples <- 2000L
min_data_sets <- 10L

replicate_pairs <- function(rep) {
  set.seed(1000L + rep)
  truth <- draw_truth()
  data <- simulate_observations(truth)
  fit <- do.call(run_mcmc, fit_args(data, seed = 5000L + rep,
                                    burnin = burnin * burnin_factor,
                                    samples_per_chain = samples, thin = thin))
  chain <- fit$chains[[1]]
  co_family <- moire:::co_carriage_matrix(list(chain), num_samples, by_family = TRUE)
  # The truth as the fit records a step: every clone in a family, a clone
  # in none (under the star, carried once) alone in one of its own.
  family <- truth$family
  alone <- is.na(family)
  family[alone] <- max(c(0L, family), na.rm = TRUE) + seq_len(sum(alone))
  truth_chain <- list(carried_clones = lapply(truth$carried, list),
                      clone_family = list(family))
  steps <- seq_along(chain$clone_fill_rate)
  counts <- function(ch, t) {
    by_family <- moire:::step_co_carriage(ch, t, num_samples, TRUE)
    by_clone <- moire:::step_co_carriage(ch, t, num_samples, FALSE)
    carriers <- tabulate(unlist(lapply(ch$carried_clones, `[[`, t)),
                         length(ch$clone_family[[t]]))
    held <- carriers > 0
    sizes <- tabulate(ch$clone_family[[t]][held])
    c(relatives_no_clone = sum((by_family & !by_clone)[upper.tri(by_family)]),
      once_in_families = sum(held & carriers == 1L &
                               sizes[ch$clone_family[[t]]] >= 2L, na.rm = TRUE))
  }
  posterior <- rowMeans(vapply(steps, function(t) counts(chain, t), numeric(2)))
  true_counts <- counts(truth_chain, 1L)
  pairs <- which(upper.tri(co_family), arr.ind = TRUE)
  list(
    pairs = data.frame(seed = rep, related = moire:::step_co_carriage(
      truth_chain, 1L, num_samples, TRUE)[pairs], co_family = co_family[pairs]),
    counts = c(seed = rep, drift = if (urn) truth$drift else truth$phi,
               true = true_counts, post = posterior)
  )
}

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
  res$inside <- ifelse(res$data_sets >= min_data_sets,
                       res$lo <= res$mean_prob & res$mean_prob <= res$hi, NA)
  res
}

started <- Sys.time()
res <- parallel::mclapply(replicates, function(rep) {
  tryCatch(replicate_pairs(rep), error = function(e) {
    message(sprintf("replicate %d: %s", rep, conditionMessage(e)))
    NULL
  })
}, mc.cores = cores, mc.preschedule = FALSE)
res <- Filter(Negate(is.null), res)
pairs <- do.call(rbind, lapply(res, `[[`, "pairs"))
counts <- do.call(rbind, lapply(res, `[[`, "counts"))
cat(sprintf("%s: %d replicates, %d pairs, %.1f minutes, %g burn-in sweeps\n",
            if (urn) "urn" else "star", nrow(counts), nrow(pairs),
            as.numeric(difftime(Sys.time(), started, units = "mins")),
            burnin * burnin_factor))
# Every pair of samples: the selection uses no part of the truth, so a
# calibrated fit puts a share q of relatives (carrying clones of one family,
# or one clone) in the bin of co-family q. Keeping only true carriers, or
# pairs that share no true clone, conditions on the state and is not
# calibrated even for an exact sampler.
cat("\nCo-family, every pair of samples (truth: clones of one family, or one clone):\n")
family_cal <- calibration(pairs$co_family, pairs$related, pairs$seed)
print(family_cal, digits = 3, row.names = FALSE)
# Posterior means of state counts against the truth, averaged over
# replicates, as simulation-based calibration's mean: relatives that share
# no clone, and clones carried once in families of two or more.
cat("\nPosterior mean against the truth, over replicates (paired):\n")
for (s in c("relatives_no_clone", "once_in_families")) {
  d <- counts[, paste0("post.", s)] - counts[, paste0("true.", s)]
  cat(sprintf("  %-20s truth %.3f, posterior %.3f, difference %+.3f +/- %.3f\n", s,
              mean(counts[, paste0("true.", s)]), mean(counts[, paste0("post.", s)]),
              mean(d), stats::sd(d) / sqrt(length(d))))
}
if (!is.na(out)) saveRDS(list(pairs = pairs, counts = counts, family = family_cal), out)
