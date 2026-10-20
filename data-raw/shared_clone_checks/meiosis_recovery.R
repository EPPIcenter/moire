# ADR-0015, check 6: recovery on relatedness simulated by meiosis, which
# the model did not generate (`simulate_meiotic_data()`). 100 samples, 30
# loci of 8 alleles, COI rate 1.5, as in family_recovery.R. Scenarios:
#
#   crosses  4 crosses of 3 offspring each, plus 3 unrelated clones
#   clones   no crosses: 15 unrelated clones
#
# each clone carried by 2 to 5 hosts. Every data set is fitted at K = 1
# with clone sharing and clone families at default priors, once per fit
# seed; and once without clone sharing on one carrier per true clone
# ("dedup", the frequency reference) and on all samples ("plain"). Checks
# are judged on rates over data seeds and chains (ADR-0015, 2026-10-14).
# Run from the package root:
#
#   Rscript data-raw/shared_clone_checks/meiosis_recovery.R <lib> <scenario> [chains] [burnin] [samples] [data_seeds] [fit_seeds] [cores] [out.rds]
#
# [data_seeds] and [fit_seeds] are R expressions (defaults 24:28 and
# c(11, 31); chain k of a fit is seeded fit seed + k, so fit seeds at
# least `chains` apart share no chain). [cores] is mclapply's mc.cores over
# fits, each fit running its chains in turn.
#
# Reports per data set and chain: clone and family ARI of the co-carriage
# and co-family partitions (pairs above one half), the group drift F and xi
# with F's 90% interval, families of two or more clones per step, and posterior
# families of two or more clones (in the posterior majority, as
# summarize_shared_clones() builds them). Per fit: allele-frequency error
# (mean absolute, medoid frequencies) against the frequencies with each
# clone counted once and against the population's. Then the criteria.

args <- commandArgs(trailingOnly = TRUE)
lib <- if (length(args) >= 1 && nzchar(args[1])) args[1] else NULL
scenario <- if (length(args) >= 2) args[2] else "crosses"
num_chains <- if (length(args) >= 3) as.integer(args[3]) else 4L
burnin <- if (length(args) >= 4) as.integer(args[4]) else 1000L
samples <- if (length(args) >= 5) as.integer(args[5]) else 300L
data_seeds <- if (length(args) >= 6) eval(parse(text = args[6])) else 24:28
fit_seeds <- if (length(args) >= 7) eval(parse(text = args[7])) else c(11L, 31L)
cores <- if (length(args) >= 8) as.integer(args[8]) else 6L
out_file <- if (length(args) >= 9) args[9] else NULL
library(moire, lib.loc = lib)

design <- switch(scenario,
  crosses = list(num_crosses = 4, offspring_per_cross = 3, unrelated_clones = 3),
  clones = list(num_crosses = 0, offspring_per_cross = 1, unrelated_clones = 15),
  stop("scenario must be 'crosses' or 'clones'")
)

simulate <- function(seed) {
  set.seed(seed)
  freqs <- lapply(seq_len(30), function(l) {
    p <- as.numeric(rdirichlet(1, rep(1, 8)))
    stats::setNames(p, paste0("L", l, "_", seq_len(8)))
  })
  names(freqs) <- paste0("L", seq_len(30))
  do.call(simulate_meiotic_data, c(list(
    num_samples = 100, allele_freqs = freqs, coi_rate = 1.5,
    clone_carriers = c(2, 5), epsilon_pos = 0.005, epsilon_neg = 0.1
  ), design))
}

adjusted_rand <- function(a, b) {
  tab <- table(a, b)
  pairs <- function(x) sum(choose(x, 2))
  expected <- pairs(rowSums(tab)) * pairs(colSums(tab)) / choose(length(a), 2)
  maximum <- (pairs(rowSums(tab)) + pairs(colSums(tab))) / 2
  (pairs(tab) - expected) / (maximum - expected)
}
# Samples joined when a pair's probability is above one half.
partition <- function(prob, n = nrow(prob)) {
  label <- seq_len(n)
  root <- function(x) {
    while (label[x] != x) x <- label[x]
    x
  }
  linked <- which(prob > 0.5 & upper.tri(prob), arr.ind = TRUE)
  for (k in seq_len(nrow(linked))) {
    a <- root(linked[k, 1])
    b <- root(linked[k, 2])
    label[max(a, b)] <- min(a, b)
  }
  vapply(seq_len(n), root, integer(1))
}
frequency_error <- function(fit, truth) {
  est <- calculate_med_allele_freqs(fit)
  mean(unlist(Map(function(e, t) abs(e / sum(e) - t), est[names(truth)], truth)))
}
# One sample per true clone: what removing the clone sharing by hand gives.
deduplicate <- function(sim) {
  keep <- is.na(sim$sample_clone) | !duplicated(sim$sample_clone)
  out <- sim
  out$data <- lapply(sim$data, function(locus) locus[keep])
  out$sample_ids <- sim$sample_ids[keep]
  out$is_missing <- sim$is_missing[, keep, drop = FALSE]
  out
}

score_chains <- function(fit, sim) {
  n <- length(sim$sample_ids)
  alone <- seq_len(n) + 1000L
  true_clone <- ifelse(is.na(sim$sample_clone), alone, sim$sample_clone)
  true_family <- ifelse(is.na(sim$sample_clone), alone,
                        sim$clone_family[sim$sample_clone])
  families <- summarize_shared_clones(fit, merge_chains = FALSE)$families
  t(vapply(seq_along(fit$chains), function(k) {
    chain <- fit$chains[k]
    drift <- chain[[1]]$group_drift
    per_step <- vapply(seq_along(drift), function(t) {
      carried <- lapply(chain[[1]]$carried_clones, `[[`, t)
      held <- table(unlist(carried))
      shared <- as.integer(names(held)[held >= 2])
      sum(table(chain[[1]]$clone_family[[t]][shared]) >= 2)
    }, numeric(1))
    c(clone_ari = adjusted_rand(true_clone, partition(
        moire:::co_carriage_matrix(chain, n))),
      family_ari = adjusted_rand(true_family, partition(
        moire:::co_carriage_matrix(chain, n, by_family = TRUE))),
      drift = mean(drift), drift_lo = unname(stats::quantile(drift, 0.05)),
      drift_hi = unname(stats::quantile(drift, 0.95)),
      xi = mean(chain[[1]]$family_joining_rate),
      families_2_per_step = stats::median(per_step),
      majority_families_2 = sum(families$chain == k & families$clones >= 2),
      posterior = mean(chain[[1]]$posterior_sample))
  }, numeric(9)))
}

jobs <- rbind(
  expand.grid(data_seed = data_seeds, fit = "clone_families", fit_seed = fit_seeds,
              stringsAsFactors = FALSE),
  expand.grid(data_seed = data_seeds, fit = c("dedup", "plain"),
              fit_seed = fit_seeds[1], stringsAsFactors = FALSE)
)
started <- Sys.time()
results <- parallel::mclapply(seq_len(nrow(jobs)), function(j) {
  job <- jobs[j, ]
  sim <- simulate(job$data_seed)
  data <- if (job$fit == "dedup") deduplicate(sim) else sim
  t0 <- Sys.time()
  fit <- run_mcmc(
    data, num_populations = 1, clone_sharing = job$fit == "clone_families",
    clone_families = job$fit == "clone_families",
    num_chains = num_chains, num_cores = 1, burnin = burnin,
    samples_per_chain = samples, verbose = FALSE, seed = job$fit_seed
  )
  list(job = job,
       minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")),
       error_strains = frequency_error(fit, sim$strain_freqs),
       error_population = frequency_error(fit, sim$allele_freqs),
       chains = if (job$fit == "clone_families") score_chains(fit, sim))
}, mc.cores = cores)
failed <- vapply(results, inherits, logical(1), "try-error")
if (any(failed)) {
  print(results[failed])
  stop("some fits failed")
}
cat(sprintf("== %s: %d fits, %.1f min\n", scenario, length(results),
            as.numeric(difftime(Sys.time(), started, units = "mins"))))

for (seed in data_seeds) {
  sim <- simulate(seed)
  cat(sprintf("\n== data seed %d: %d carriers of %d clones, %d families of two or more clones\n",
              seed, sum(!is.na(sim$sample_clone)), ncol(sim$clone_founders),
              sum(tabulate(sim$clone_family) >= 2)))
  for (r in results) {
    if (r$job$data_seed != seed) next
    cat(sprintf("%-14s fit seed %d (%.1f min): frequency error %.4f (strains), %.4f (population)\n",
                r$job$fit, r$job$fit_seed, r$minutes, r$error_strains, r$error_population))
    if (!is.null(r$chains)) print(round(r$chains, 3))
  }
}

chains <- do.call(rbind, lapply(results, function(r) {
  if (is.null(r$chains)) return(NULL)
  data.frame(data_seed = r$job$data_seed, fit_seed = r$job$fit_seed,
             chain = seq_len(nrow(r$chains)), r$chains)
}))
errors <- do.call(rbind, lapply(results, function(r) {
  data.frame(data_seed = r$job$data_seed, fit = r$job$fit, fit_seed = r$job$fit_seed,
             error_strains = r$error_strains, error_population = r$error_population)
}))
dedup <- errors[errors$fit == "dedup", ]
on <- errors[errors$fit == "clone_families", ]
on$dedup_strains <- dedup$error_strains[match(on$data_seed, dedup$data_seed)]
on$dedup_population <- dedup$error_population[match(on$data_seed, dedup$data_seed)]

cat(sprintf(paste0("\n== %s over %d chains of %d data sets:\n",
                   "clone ARI median %.3f, >= 0.95 in %.0f%%\n",
                   "family ARI median %.3f, >= 0.9 in %.0f%%\n",
                   "frequency error (each clone once) median %.4f, dedup %.4f; no worse in %d of %d fits\n",
                   "frequency error (population) median %.4f, dedup %.4f; no worse in %d of %d fits\n",
                   "chains with a posterior-majority family of two or more clones: %d of %d\n",
                   "F by chain: median %.2f, range %.2f to %.2f\n"),
            scenario, nrow(chains), length(data_seeds),
            stats::median(chains$clone_ari), 100 * mean(chains$clone_ari >= 0.95),
            stats::median(chains$family_ari), 100 * mean(chains$family_ari >= 0.9),
            stats::median(on$error_strains), stats::median(on$dedup_strains),
            sum(on$error_strains <= on$dedup_strains), nrow(on),
            stats::median(on$error_population), stats::median(on$dedup_population),
            sum(on$error_population <= on$dedup_population), nrow(on),
            sum(chains$majority_families_2 > 0), nrow(chains),
            stats::median(chains$drift), min(chains$drift), max(chains$drift)))
if (!is.null(out_file)) saveRDS(list(chains = chains, errors = errors), out_file)
