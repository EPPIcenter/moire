# What between-host relatedness does to MOIRE's estimates, on data with a
# known truth (simulate_clonal.R). Zambezi-like: 457 hosts, mean COI 3.4,
# Zambezi's allele frequencies (from dcifer.R's output), 62% of hosts in
# clonal transmission (alpha 30).
#
#   Rscript data-raw/between_host_relatedness/experiment.R <lib> <dcifer_zambezi.rds> <out.rds> [seed]
#
# Fits, each against the same truth:
#   control    the same hosts with no clonal transmission, K = 1
#   clonal     clonal transmission, K = 1
#   deduped    clonal, one host per true cluster, K = 1 (what removing the
#              relatedness by hand would buy)
#   clonal_k8  clonal, num_populations = 8, four chains
# MOIRE_CHECK_SWEEPS sets burn-in and samples (default 5000 each).

args <- commandArgs(trailingOnly = TRUE)
lib <- args[1]
seed <- if (length(args) >= 4) as.integer(args[4]) else 1L
suppressMessages(library(moire, lib.loc = lib))
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE))),
                 "simulate_clonal.R"))
sweeps <- as.integer(Sys.getenv("MOIRE_CHECK_SWEEPS", "5000"))

p <- readRDS(args[2])$afreq
p <- lapply(p, function(x) unname(x / sum(x)))
names(p) <- paste0("L", seq_along(p))
coi_rate <- 3.2  # zero-truncated Poisson mean 3.4

set.seed(seed)
clonal <- simulate_clonal_data(p, 457, coi_rate, 0.005, 0.1)
set.seed(seed)
control <- simulate_clonal_data(p, 457, coi_rate, 0.005, 0.1, clonal = 0)
keep <- !duplicated(clonal$cluster)
deduped <- clonal
deduped$data <- lapply(clonal$data, function(locus) locus[keep])
deduped$sample_ids <- clonal$sample_ids[keep]
deduped$is_missing <- clonal$is_missing[, keep, drop = FALSE]

fit <- function(data, ...) {
  run_mcmc(data, burnin = sweeps, samples_per_chain = sweeps, thin = 5,
           seed = 2026L + seed, verbose = FALSE, ...)
}
jobs <- list(
  control = function() fit(control),
  clonal = function() fit(clonal),
  deduped = function() fit(deduped),
  clonal_k8 = function() fit(clonal, num_populations = 8, num_chains = 4, num_cores = 4)
)
fits <- parallel::mclapply(jobs, function(job) job(), mc.cores = length(jobs))
failed <- vapply(fits, inherits, logical(1), "try-error")
if (any(failed)) {
  stop("fits failed: ", paste(names(fits)[failed], vapply(fits[failed], as.character, ""), collapse = "; "))
}
saveRDS(list(clonal = clonal, control = control, keep = keep, fits = fits), args[3])

adjusted_rand <- function(a, b) {
  tab <- table(a, b)
  pairs <- function(x) sum(choose(x, 2))
  expected <- pairs(rowSums(tab)) * pairs(colSums(tab)) / choose(length(a), 2)
  maximum <- (pairs(rowSums(tab)) + pairs(colSums(tab))) / 2
  if (maximum == expected) return(1)
  (pairs(tab) - expected) / (maximum - expected)
}

frequency_error <- function(f) {
  est <- calculate_med_allele_freqs(f)
  unlist(Map(function(e, truth) abs(e / sum(e) - truth), est, p))
}
# The founders' alleles: one per locus per cluster of two or more.
founder_alleles <- unlist(lapply(seq_along(p), function(l) {
  big <- which(tabulate(clonal$cluster) > 1)
  founders <- vapply(big, function(c) {
    which(clonal$true_genotypes[[l]][[which(clonal$cluster == c)[1]]] > 0)[1]
  }, integer(1))
  offset <- sum(lengths(p)[seq_len(l - 1)])
  offset + unique(founders)
}))

cat(sprintf("truth: %d hosts, %d in %d clusters of two or more, largest %d\n",
            length(clonal$cluster), sum(clonal$shares_clone),
            sum(tabulate(clonal$cluster) > 1), max(tabulate(clonal$cluster))))
for (nm in c("control", "clonal", "deduped")) {
  f <- fits[[nm]]
  err <- frequency_error(f)
  truth <- if (nm == "control") control else clonal
  idx <- if (nm == "deduped") which(keep) else seq_along(truth$sample_cois)
  coi <- summarize_coi(f)$post_coi_med
  ecoi <- summarize_effective_coi(f)$post_effective_coi_med
  true_ecoi <- 1 + (truth$sample_cois[idx] - 1) * (1 - truth$sample_relatedness[idx])
  founder_err <- if (nm == "control") NA else mean(err[founder_alleles])
  cat(sprintf(
    "%-8s allele freq error: mean %.4f, 95%% %.3f, max %.3f, founders' alleles %.3f | COI error %.2f, eCOI error %.2f\n",
    nm, mean(err), quantile(err, 0.95), max(err), founder_err,
    mean(abs(coi - truth$sample_cois[idx])), mean(abs(ecoi - true_ecoi))
  ))
}

k8 <- fits$clonal_k8
membership <- summarize_population_membership(k8, merge_chains = FALSE)
modal <- lapply(seq_along(k8$chains), function(i) {
  m <- membership[membership$chain == i & membership$modal, ]
  m <- m[!duplicated(m$sample_id), ]
  setNames(m$population, m$sample_id)[clonal$sample_ids]
})
agree <- combn(length(modal), 2, function(ij) adjusted_rand(modal[[ij[1]]], modal[[ij[2]]]))
cat(sprintf("K = 8: chains' partitions agree (ARI) %s\n", paste(sprintf("%.2f", agree), collapse = " ")))
cat(sprintf("K = 8: mean log posterior by chain %s\n",
            paste(sprintf("%.0f", vapply(k8$chains, function(ch) mean(ch$posterior_sample), numeric(1))), collapse = " ")))
for (i in seq_along(modal)) {
  z <- modal[[i]]
  sizes <- table(z)
  purity <- vapply(names(sizes), function(k) {
    members <- which(z == as.integer(k))
    mean(clonal$shares_clone[members])
  }, numeric(1))
  cat(sprintf("  chain %d: population sizes %s; share of members carrying a shared clone %s; ARI with true clusters %.2f\n",
              i, paste(sizes, collapse = " "), paste(sprintf("%.2f", purity), collapse = " "),
              adjusted_rand(z, clonal$cluster)))
}

