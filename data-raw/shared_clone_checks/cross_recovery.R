# ADR-0016, ticket 06: ADR-0015's check 6 (relatedness simulated by
# meiosis) with crosses of 3, 6, 11 and 20 offspring, fitted under one
# founder law per run (FAMILY_LAW=star or urn) so the two laws see the same
# data. 30 loci of 8 alleles, COI rate 1.5, each clone carried by 2 to 5
# hosts. Scenarios:
#
#   cross3   120 samples: 4 crosses of 3 offspring, plus 3 unrelated clones
#   cross6   120 samples: 2 crosses of 6, plus 3 unrelated clones
#   cross11  120 samples: 1 cross of 11, plus 3 unrelated clones
#   cross20  120 samples: 1 cross of 20, plus 3 unrelated clones
#   mixed    220 samples: crosses of 3, 6, 11 and 20, plus 3 unrelated clones
#   clones   100 samples: no crosses, 15 unrelated clones (ADR-0015's)
#
# Every data set is fitted at K = 1 with clone sharing and clone families at
# default priors, once per fit seed, and (unless DEDUP=0) once without clone
# sharing on one carrier per true clone ("dedup", the frequency reference).
# The urn runs BURNIN_FACTOR (default 3) times the given burn-in, since its
# fresh fits settle about three times slower (ADR-0016, ticket 04). Run from
# the package root:
#
#   FAMILY_LAW=urn Rscript data-raw/shared_clone_checks/cross_recovery.R <lib> <scenario> [chains] [burnin] [samples] [data_seeds] [fit_seeds] [cores] [out.rds]
#
# [data_seeds] and [fit_seeds] are R expressions (defaults 24:28 and
# c(11, 31)); [cores] is mclapply's mc.cores over fits, each fit running its
# chains in turn. Summarise and compare the laws with
# cross_recovery_summary.R.
#
# Per chain: clone and family ARI (pairs above one half, as
# meiosis_recovery.R), the shared drift (phi under the star, F under the
# urn) with its 90% interval, xi, posterior-majority families of two or
# more clones, and per cross: recall (mean co-family probability over pairs
# of carriers of different offspring of the cross), false links (mean
# co-family probability between the cross's carriers and other clones'
# carriers), and a group drift F_G for the cross: at each step the family
# holding most of the cross's clones, its founders' Dirichlet-multinomial
# likelihood under Dir((1 - F_G) / F_G p) with the step's frequencies,
# F_G / 0.9 ~ Beta(2, 2) on a grid, averaged over steps. The same on the
# true offspring and frequencies is the data's own drift for the cross.

args <- commandArgs(trailingOnly = TRUE)
lib <- if (length(args) >= 1 && nzchar(args[1])) args[1] else NULL
scenario <- if (length(args) >= 2) args[2] else "cross6"
num_chains <- if (length(args) >= 3) as.integer(args[3]) else 4L
burnin <- if (length(args) >= 4) as.integer(args[4]) else 1000L
samples <- if (length(args) >= 5) as.integer(args[5]) else 500L
data_seeds <- if (length(args) >= 6) eval(parse(text = args[6])) else 24:28
fit_seeds <- if (length(args) >= 7) eval(parse(text = args[7])) else c(11L, 31L)
cores <- if (length(args) >= 8) as.integer(args[8]) else 4L
out_file <- if (length(args) >= 9) args[9] else NULL
law <- Sys.getenv("FAMILY_LAW", "star")
stopifnot(law %in% c("star", "urn"))
burnin_factor <- as.numeric(Sys.getenv("BURNIN_FACTOR", if (law == "urn") "3" else "1"))
fit_burnin <- as.integer(round(burnin * burnin_factor))
dedup_fits <- Sys.getenv("DEDUP", "1") != "0"
library(moire, lib.loc = lib)

design <- switch(scenario,
  cross3 = list(num_samples = 120, num_crosses = 4, offspring_per_cross = 3, unrelated_clones = 3),
  cross6 = list(num_samples = 120, num_crosses = 2, offspring_per_cross = 6, unrelated_clones = 3),
  cross11 = list(num_samples = 120, num_crosses = 1, offspring_per_cross = 11, unrelated_clones = 3),
  cross20 = list(num_samples = 120, num_crosses = 1, offspring_per_cross = 20, unrelated_clones = 3),
  mixed = list(num_samples = 220, num_crosses = 4, offspring_per_cross = c(3, 6, 11, 20),
               unrelated_clones = 3),
  clones = list(num_samples = 100, num_crosses = 0, offspring_per_cross = 1, unrelated_clones = 15),
  stop("unknown scenario")
)

simulate <- function(seed) {
  set.seed(seed)
  freqs <- lapply(seq_len(30), function(l) {
    p <- as.numeric(rdirichlet(1, rep(1, 8)))
    stats::setNames(p, paste0("L", l, "_", seq_len(8)))
  })
  names(freqs) <- paste0("L", seq_len(30))
  do.call(simulate_meiotic_data, c(list(
    allele_freqs = freqs, coi_rate = 1.5,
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
deduplicate <- function(sim) {
  keep <- is.na(sim$sample_clone) | !duplicated(sim$sample_clone)
  out <- sim
  out$data <- lapply(sim$data, function(locus) locus[keep])
  out$sample_ids <- sim$sample_ids[keep]
  out$is_missing <- sim$is_missing[, keep, drop = FALSE]
  out
}

drift_grid <- seq(0.005, 0.895, by = 0.01)
drift_log_prior <- stats::dbeta(drift_grid / 0.9, 2, 2, log = TRUE)
# Log posterior of F_G on the grid, unnormalised, for founders (loci x
# clones, allele indices) drawn from Dir((1 - F) / F p_l) at each locus.
group_drift_log_post <- function(founders, freqs) {
  theta <- (1 - drift_grid) / drift_grid
  out <- drift_log_prior
  for (l in seq_len(nrow(founders))) {
    p <- freqs[[l]]
    counts <- tabulate(founders[l, ], length(p))
    seen <- counts > 0
    out <- out + lgamma(theta) - lgamma(theta + sum(counts)) +
      vapply(theta, function(th) {
        sum(lgamma(th * p[seen] + counts[seen]) - lgamma(th * p[seen]))
      }, numeric(1))
  }
  out
}
normalise <- function(log_post) {
  w <- exp(log_post - max(log_post))
  w / sum(w)
}
summarise_grid <- function(w) {
  cdf <- cumsum(w)
  c(mean = sum(w * drift_grid), lo = drift_grid[which(cdf >= 0.05)[1]],
    hi = drift_grid[which(cdf >= 0.95)[1]])
}

crosses_of <- function(sim) {
  sizes <- tabulate(sim$clone_family)
  which(seq_along(sizes) <= design$num_crosses & sizes >= 2)
}

true_cross_drift <- function(sim) {
  crosses <- crosses_of(sim)
  do.call(rbind, lapply(crosses, function(c) {
    clones <- which(sim$clone_family == c)
    s <- summarise_grid(normalise(group_drift_log_post(
      sim$clone_founders[, clones, drop = FALSE], sim$allele_freqs)))
    data.frame(cross = c, offspring = length(clones), drift_mean = s[["mean"]],
               drift_lo = s[["lo"]], drift_hi = s[["hi"]])
  }))
}

score_chains <- function(fit, sim) {
  n <- length(sim$sample_ids)
  alone <- seq_len(n) + 1000L
  true_clone <- ifelse(is.na(sim$sample_clone), alone, sim$sample_clone)
  true_family <- ifelse(is.na(sim$sample_clone), alone,
                        sim$clone_family[sim$sample_clone])
  crosses <- crosses_of(sim)
  families <- summarize_shared_clones(fit, merge_chains = FALSE)$families
  per_chain <- lapply(seq_along(fit$chains), function(k) {
    chain <- fit$chains[k]
    ch <- chain[[1]]
    drift <- if (law == "urn") ch$family_drift else ch$family_copying_rate
    steps <- seq_along(drift)
    carried_at <- function(t) lapply(ch$carried_clones, `[[`, t)
    per_step <- vapply(steps, function(t) {
      held <- table(unlist(carried_at(t)))
      shared <- as.integer(names(held)[held >= 2])
      sum(table(ch$clone_family[[t]][shared]) >= 2)
    }, numeric(1))
    co_family <- moire:::co_carriage_matrix(chain, n, by_family = TRUE)

    cross_rows <- lapply(crosses, function(c) {
      clones <- which(sim$clone_family == c)
      sample_family <- sim$clone_family[sim$sample_clone]
      in_cross <- !is.na(sample_family) & sample_family == c
      other <- !is.na(sample_family) & !in_cross
      ii <- which(in_cross)
      sib <- outer(sim$sample_clone[ii], sim$sample_clone[ii], `!=`) & upper.tri(diag(length(ii)))
      recall <- mean(co_family[ii, ii][sib])
      false_links <- if (any(other)) mean(co_family[ii, other]) else NA_real_
      # The family holding most of the cross's clones, step by step.
      w <- Reduce(`+`, lapply(steps, function(t) {
        carried <- carried_at(t)
        modal <- vapply(clones, function(j) {
          ids <- unlist(carried[which(sim$sample_clone == j)])
          if (length(ids) == 0) NA_integer_ else as.integer(names(which.max(table(ids))))
        }, integer(1))
        fam <- ch$clone_family[[t]][modal[!is.na(modal)]]
        if (length(fam) == 0) return(0 * drift_grid)
        g <- as.integer(names(which.max(table(fam))))
        held <- table(unlist(carried))
        shared <- as.integer(names(held)[held >= 2])
        members <- shared[ch$clone_family[[t]][shared] == g]
        if (length(members) < 2) return(0 * drift_grid)
        freqs <- lapply(ch$allele_freqs[[1]], `[[`, t)
        normalise(group_drift_log_post(ch$clone_founders[[t]][, members, drop = FALSE], freqs))
      }))
      held_steps <- sum(w)
      s <- if (held_steps > 0) summarise_grid(w / held_steps) else c(mean = NA, lo = NA, hi = NA)
      data.frame(chain = k, cross = c, offspring = length(clones), recall = recall,
                 false_links = false_links, group_steps = held_steps / length(steps),
                 group_drift_mean = s[["mean"]], group_drift_lo = s[["lo"]],
                 group_drift_hi = s[["hi"]])
    })

    list(
      chain = data.frame(
        chain = k,
        clone_ari = adjusted_rand(true_clone, partition(moire:::co_carriage_matrix(chain, n))),
        family_ari = adjusted_rand(true_family, partition(co_family)),
        drift = mean(drift), drift_lo = unname(stats::quantile(drift, 0.05)),
        drift_hi = unname(stats::quantile(drift, 0.95)),
        xi = mean(ch$family_joining_rate),
        families_2_per_step = stats::median(per_step),
        majority_families_2 = sum(families$chain == k & families$clones >= 2),
        posterior = mean(ch$posterior_sample)),
      crosses = do.call(rbind, cross_rows))
  })
  list(chains = do.call(rbind, lapply(per_chain, `[[`, "chain")),
       crosses = do.call(rbind, lapply(per_chain, `[[`, "crosses")))
}

jobs <- expand.grid(data_seed = data_seeds, fit = "clone_families", fit_seed = fit_seeds,
                    stringsAsFactors = FALSE)
if (dedup_fits) {
  jobs <- rbind(jobs, data.frame(data_seed = data_seeds, fit = "dedup", fit_seed = fit_seeds[1]))
}
cat(sprintf("== %s under the %s: %d fits, %d chains, %d + %d sweeps, %d cores\n",
            scenario, law, nrow(jobs), num_chains, fit_burnin, samples, cores))
started <- Sys.time()
results <- parallel::mclapply(seq_len(nrow(jobs)), function(j) {
  job <- jobs[j, ]
  sim <- simulate(job$data_seed)
  data <- if (job$fit == "dedup") deduplicate(sim) else sim
  families_on <- job$fit == "clone_families"
  t0 <- Sys.time()
  fit <- run_mcmc(
    data, num_populations = 1, clone_sharing = families_on,
    clone_families = families_on,
    family_founder_law = if (families_on) law else "star",
    num_chains = num_chains, num_cores = 1,
    burnin = if (families_on) fit_burnin else burnin,
    samples_per_chain = samples, verbose = FALSE, seed = job$fit_seed
  )
  scores <- if (families_on) score_chains(fit, sim)
  out <- list(job = job, law = law, burnin = if (families_on) fit_burnin else burnin,
              minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")),
              error_strains = frequency_error(fit, sim$strain_freqs),
              error_population = frequency_error(fit, sim$allele_freqs),
              chains = scores$chains, crosses = scores$crosses)
  cat(sprintf("done: data seed %d, %s, fit seed %d, %.1f min\n", job$data_seed, job$fit,
              job$fit_seed, out$minutes))
  out
}, mc.cores = cores, mc.preschedule = FALSE)
failed <- vapply(results, inherits, logical(1), "try-error")
if (any(failed)) {
  print(results[failed])
  stop("some fits failed")
}
cat(sprintf("== %s under the %s: %.1f min\n", scenario, law,
            as.numeric(difftime(Sys.time(), started, units = "mins"))))

tag <- function(r, df) {
  if (is.null(df)) return(NULL)
  data.frame(scenario = scenario, law = law, data_seed = r$job$data_seed,
             fit_seed = r$job$fit_seed, df)
}
chains <- do.call(rbind, lapply(results, function(r) tag(r, r$chains)))
crosses <- do.call(rbind, lapply(results, function(r) tag(r, r$crosses)))
errors <- do.call(rbind, lapply(results, function(r) {
  data.frame(scenario = scenario, law = law, data_seed = r$job$data_seed, fit = r$job$fit,
             fit_seed = r$job$fit_seed, burnin = r$burnin, minutes = r$minutes,
             error_strains = r$error_strains, error_population = r$error_population)
}))
truth <- do.call(rbind, lapply(data_seeds, function(seed) {
  d <- true_cross_drift(simulate(seed))
  if (is.null(d)) NULL else data.frame(scenario = scenario, data_seed = seed, d)
}))

print(chains, digits = 3)
if (!is.null(crosses)) print(crosses, digits = 3)
print(errors, digits = 3)
if (!is.null(out_file)) {
  saveRDS(list(chains = chains, crosses = crosses, errors = errors, truth = truth,
               settings = list(scenario = scenario, law = law, chains = num_chains,
                               burnin = fit_burnin, samples = samples)), out_file)
}
