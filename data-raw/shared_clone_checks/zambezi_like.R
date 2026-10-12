# ADR-0014, check 3: on Zambezi-like simulated data, shared clones are
# recovered with adjusted Rand index >= 0.95, and when founders carry rare
# alleles, allele-frequency error with clone sharing is no worse than
# fitting one sample per true clone. Run from the package root:
#
#   Rscript data-raw/shared_clone_checks/zambezi_like.R <lib> <dcifer.rds> [seeds] [sweeps] [cores] [out.rds]
#
# Zambezi-like (as in data-raw/between_host_relatedness/experiment.R): 457
# samples, Zambezi's allele frequencies (from dcifer.R's output for
# Zambezi), COI rate 3.2 (mean COI 3.4), relatedness Beta(0.1, 1), 62% of
# samples in clone sharing at clone concentration 30. Two founder draws:
# from the frequencies (founder_tilt = 1), and favouring rare alleles
# (founder_tilt = -1). Each seed fits, at K = 1:
#   clones     founders from the frequencies, clone sharing on
#   rare_on    rare-allele founders, clone sharing on
#   rare_off   rare-allele founders, clone sharing off
#   rare_one   rare-allele founders, one sample per true clone, off
# [seeds] is how many seeds (default 3); [sweeps] the burn-in and samples
# (default 2000 each, thinned by 4).

args <- commandArgs(trailingOnly = TRUE)
lib <- args[1]
afreq <- readRDS(args[2])$afreq
num_seeds <- if (length(args) >= 3) as.integer(args[3]) else 3L
sweeps <- if (length(args) >= 4) as.integer(args[4]) else 2000L
cores <- if (length(args) >= 5) as.integer(args[5]) else 4L
out <- if (length(args) >= 6) args[6] else NA
suppressMessages(library(moire, lib.loc = lib))

freqs <- lapply(afreq, function(x) {
  x <- unname(x / sum(x))
  names(x) <- paste0("A", seq_along(x))
  x
})
names(freqs) <- paste0("L", seq_along(freqs))

simulate <- function(seed, founder_tilt) {
  set.seed(seed)
  simulate_data(
    coi_rate = 3.2, num_samples = 457, allele_freqs = freqs,
    internal_relatedness_alpha = 0.1, internal_relatedness_beta = 1,
    epsilon_pos = 0.005, epsilon_neg = 0.1,
    clone_sharing_fraction = 0.62, clone_concentration = 30,
    founder_tilt = founder_tilt
  )
}

one_per_clone <- function(sim) {
  keep <- is.na(sim$sample_clone) | !duplicated(sim$sample_clone)
  sim$data <- lapply(sim$data, function(locus) locus[keep])
  sim$sample_ids <- sim$sample_ids[keep]
  sim$is_missing <- sim$is_missing[, keep, drop = FALSE]
  sim
}

adjusted_rand <- function(a, b) {
  tab <- table(a, b)
  pairs <- function(x) sum(choose(x, 2))
  expected <- pairs(rowSums(tab)) * pairs(colSums(tab)) / choose(length(a), 2)
  maximum <- (pairs(rowSums(tab)) + pairs(colSums(tab))) / 2
  if (maximum == expected) return(1)
  (pairs(tab) - expected) / (maximum - expected)
}

# Samples joined when their co-carriage is above one half, a label each.
co_carriage_partition <- function(pairs, ids) {
  label <- seq_along(ids)
  root <- function(x) {
    while (label[x] != x) x <- label[x]
    x
  }
  linked <- pairs[pairs$post_co_carriage > 0.5, ]
  for (k in seq_len(nrow(linked))) {
    a <- root(match(linked$sample_1[k], ids))
    b <- root(match(linked$sample_2[k], ids))
    label[max(a, b)] <- min(a, b)
  }
  vapply(seq_along(ids), root, integer(1))
}

frequency_error <- function(fit, truth, alleles = NULL) {
  est <- calculate_med_allele_freqs(fit)
  err <- unlist(Map(function(e, t) abs(e / sum(e) - t), est, truth))
  if (is.null(alleles)) mean(err) else mean(err[alleles])
}

# Positions, in the unlisted frequencies, of the founders' alleles.
founder_positions <- function(sim) {
  offsets <- c(0, cumsum(lengths(sim$allele_freqs)))
  unique(unlist(lapply(seq_len(nrow(sim$clone_founders)), function(l) {
    offsets[l] + sim$clone_founders[l, ]
  })))
}

jobs <- expand.grid(seed = seq_len(num_seeds),
                    fit = c("clones", "rare_on", "rare_off", "rare_one"),
                    stringsAsFactors = FALSE)
started <- Sys.time()
fits <- parallel::mclapply(seq_len(nrow(jobs)), function(j) {
  seed <- jobs$seed[j]
  fit <- jobs$fit[j]
  sim <- simulate(seed, if (fit == "clones") 1 else -1)
  data <- if (fit == "rare_one") one_per_clone(sim) else sim
  t0 <- Sys.time()
  res <- run_mcmc(data, clone_sharing = fit %in% c("clones", "rare_on"),
                  burnin = sweeps, samples_per_chain = sweeps, thin = 4,
                  seed = 100L + seed, verbose = FALSE)
  out <- list(minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
  if (fit %in% c("clones", "rare_on")) {
    shared <- summarize_shared_clones(res)
    truth <- ifelse(is.na(sim$sample_clone),
                    seq_along(sim$sample_clone) + 10000L, sim$sample_clone)
    out$ari <- adjusted_rand(truth, co_carriage_partition(shared$pairs, sim$sample_ids))
    same <- truth[match(shared$pairs$sample_1, sim$sample_ids)] ==
      truth[match(shared$pairs$sample_2, sim$sample_ids)]
    out$true_pairs_found <- mean(shared$pairs$post_co_carriage[same] >= 0.5)
    out$false_pairs <- sum(shared$pairs$post_co_carriage[!same] >= 0.5)
    out$eta <- median(res$chains[[1]]$founder_mismatch_rate)
  }
  if (fit != "clones") {
    out$error <- frequency_error(res, sim$allele_freqs)
    out$founder_error <- frequency_error(res, sim$allele_freqs, founder_positions(sim))
  }
  out$carriers <- sum(!is.na(sim$sample_clone))
  out$clones <- ncol(sim$clone_founders)
  out
}, mc.cores = cores)
failed <- vapply(fits, inherits, logical(1), "try-error")
if (any(failed)) stop(paste(vapply(fits[failed], as.character, ""), collapse = "; "))
if (!is.na(out)) saveRDS(list(jobs = jobs, fits = fits), out)

cat(sprintf("Zambezi-like: 457 samples, %d seeds, %d + %d sweeps, %.1f minutes\n",
            num_seeds, sweeps, sweeps,
            as.numeric(difftime(Sys.time(), started, units = "mins"))))
get <- function(fit, seed, field) {
  x <- fits[[which(jobs$fit == fit & jobs$seed == seed)]][[field]]
  if (is.null(x)) NA_real_ else x
}
for (seed in seq_len(num_seeds)) {
  cat(sprintf("seed %d\n", seed))
  for (fit in c("clones", "rare_on")) {
    cat(sprintf("  %-8s %d carriers of %d clones: ARI %.3f, true pairs found %.3f, false pairs %d, eta median %.3f (%.1f min)\n",
                fit, get(fit, seed, "carriers"), get(fit, seed, "clones"),
                get(fit, seed, "ari"), get(fit, seed, "true_pairs_found"),
                get(fit, seed, "false_pairs"), get(fit, seed, "eta"),
                get(fit, seed, "minutes")))
  }
  for (fit in c("rare_on", "rare_off", "rare_one")) {
    cat(sprintf("  %-8s allele-frequency error %.4f, at founders' alleles %.4f\n",
                fit, get(fit, seed, "error"), get(fit, seed, "founder_error")))
  }
}
