# Co-family calibration (ADR-0015 check 4) on data drawn from the fit's own
# prior: family_calibration.R's setting and simulator (30 samples, 10 loci
# of 5 alleles, every parameter from the prior), where co_family_calibration.R
# uses the recovery design and a simulator whose clones are not the fit's
# slot process. Under FAMILY_LAW=urn every clone, carried once included, is
# in the family process, so pairs with a carrier of a clone carried once are
# calibrated exactly too (ADR-0016, ticket 09). Replicate r has
# family_calibration.R's seeds, so its data. Run from the package root:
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
  carriers <- which(lengths(truth$carried) > 0)
  if (length(carriers) < 2) return(NULL)
  co_family <- moire:::co_carriage_matrix(fit$chains, num_samples, by_family = TRUE)
  times <- tabulate(unlist(truth$carried), length(truth$family))
  pairs <- t(utils::combn(carriers, 2))
  share <- function(i, j, of) length(intersect(of(truth$carried[[i]]), of(truth$carried[[j]]))) > 0
  data.frame(
    seed = rep,
    drift = if (urn) truth$drift else truth$phi,
    same_clone = mapply(share, pairs[, 1], pairs[, 2], MoreArgs = list(of = identity)),
    related = mapply(share, pairs[, 1], pairs[, 2],
                     MoreArgs = list(of = function(c) truth$family[c][!is.na(truth$family[c])])),
    carried_once = vapply(seq_len(nrow(pairs)), function(q) {
      any(times[unlist(truth$carried[pairs[q, ]])] == 1L)
    }, logical(1)),
    co_family = co_family[pairs]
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
pairs <- do.call(rbind, parallel::mclapply(replicates, function(rep) {
  tryCatch(replicate_pairs(rep), error = function(e) {
    message(sprintf("replicate %d: %s", rep, conditionMessage(e)))
    NULL
  })
}, mc.cores = cores, mc.preschedule = FALSE))
cat(sprintf("%s: %d replicates with pairs, %d pairs, %.1f minutes, %g burn-in sweeps\n",
            if (urn) "urn" else "star", length(unique(pairs$seed)), nrow(pairs),
            as.numeric(difftime(Sys.time(), started, units = "mins")),
            burnin * burnin_factor))
different <- !pairs$same_clone
cat("\nCo-family, pairs of carriers sharing no true clone (truth: one family):\n")
family_cal <- calibration(pairs$co_family[different], pairs$related[different],
                          pairs$seed[different])
print(family_cal, digits = 3, row.names = FALSE)
once <- different & pairs$carried_once
cat("\nThose pairs with a carrier of a clone carried once:\n")
once_cal <- calibration(pairs$co_family[once], pairs$related[once], pairs$seed[once])
print(once_cal, digits = 3, row.names = FALSE)
if (!is.na(out)) saveRDS(list(pairs = pairs, family = family_cal, carried_once = once_cal), out)
