#!/usr/bin/env Rscript
# Within-sample relatedness under clone sharing: a minimal reproduction.
#
# Data from simulate_data(): 120 samples, 150 loci, COI 1/2/3, relatedness 0,
# no shared clones. Plain MOIRE recovers relatedness near 0 (COI 2: mean
# 0.03, 95% interval 0.002 to 0.09). With clone_sharing = TRUE the fit seats
# almost every strain in a clone slot of its own (fill rate about 0.97,
# every clone one carrier), founders then explain every strain's alleles,
# and relatedness returns its Beta(r_alpha, r_beta) prior (COI 2: mean 0.30,
# interval 0.06 to 0.72). Effective COI, (m - 1)(1 - r) + 1, inherits it.
# Found 2026-11-29 on 0c395ab (the Paper 1 build) and 1aac1a8.
#
# Usage, from the package root:
#   Rscript data-raw/clone_sharing_relatedness/repro.R <variant> [lib] [r] [loci]
# variant: plain | sharing | families | paper (the Paper 1 options).
# lib: library holding the moire build to test (default: the installed one).
# r: true relatedness of every sample (default 0). loci: default 150.
args <- commandArgs(TRUE)
variant <- if (length(args) >= 1L) args[1L] else "sharing"
lib <- if (length(args) >= 2L && nzchar(args[2L])) args[2L] else NULL
true_r <- if (length(args) >= 3L) as.numeric(args[3L]) else 0
L <- if (length(args) >= 4L) as.integer(args[4L]) else 150L
library(moire, lib.loc = lib)
set.seed(7)
n <- 120
cois <- rep(c(1, 2, 3), c(30, 60, 30))
sim <- simulate_data(num_samples = n, epsilon_pos = 0.005, epsilon_neg = 0.03, sample_cois = cois,
                     locus_freq_alphas = replicate(L, rep(1, 8), simplify = FALSE), internal_relatedness = rep(true_r, n))
opts <- list(data = sim, is_missing = sim$is_missing, r_alpha = 1, r_beta = 3,
             num_chains = 1, burnin = 600, samples_per_chain = 600, verbose = FALSE, seed = 11L)
extra <- switch(variant,
  plain = list(),
  sharing = list(clone_sharing = TRUE),
  families = list(clone_sharing = TRUE, clone_families = TRUE),
  paper = list(clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L),
  stop("unknown variant ", variant))
fit <- do.call(run_mcmc, c(opts, extra))
rel <- summarize_relatedness(fit); coi <- summarize_coi(fit); ecoi <- summarize_effective_coi(fit)
truth_r <- sim$sample_relatedness
d <- data.frame(true_coi = cois, r_mean = rel$post_relatedness_mean, lower = rel$post_relatedness_lower,
                upper = rel$post_relatedness_upper, coi = coi$post_coi_mean,
                ecoi = ecoi$post_effective_coi_mean, true_ecoi = 1 + (cois - 1) * (1 - truth_r))
d$covered <- truth_r >= d$lower & truth_r <= d$upper
cat(sprintf("variant %s, true r %g, %d loci\n", variant, true_r, L))
print(aggregate(cbind(r_mean, lower, upper, covered, coi, ecoi, true_ecoi) ~ true_coi, d[d$true_coi > 1, ], mean), digits = 3)
if (!is.null(fit$chains[[1]]$carried_clones)) {
  cc <- fit$chains[[1]]$carried_clones
  last <- unlist(lapply(cc, function(s) s[[length(s)]]))
  cat(sprintf("last draw: %d clones; carriers per clone: %s\n", length(unique(last)),
              paste(names(table(table(last))), table(table(last)), sep = " x", collapse = ", ")))
}
