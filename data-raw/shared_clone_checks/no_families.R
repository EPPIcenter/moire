# ADR-0015's amendment after the split diagnosis: on data with no clone
# families (one_population_k8's data, 10 true shared clones), a clone-family
# fit should co-carry at least 95% of true clone-mates in every chain, with
# family-only pairs near 0 and phi off its cap. Prints per chain the shared
# clones, families of two or more clones, true clones split, phi, eta, the
# pairs and the clone split-merge's acceptances; then ADR-0015's check 4:
# the posterior families of two or more clones (summarize_shared_clones,
# none should hold in the posterior majority) and check_fit()'s family
# flags. Run from the package root:
#
#   Rscript data-raw/shared_clone_checks/no_families.R <lib> <label> "<extra run_mcmc args>" [chains] [burnin] [samples] [out.rds]
#
# e.g. extra "num_populations = 8, initial_population_labels = 'none'" for
# K = 8 from random labels, or "family_founder_law = 'urn'" for ADR-0016's
# urn, which reports the family drift F in place of phi. An extra
# `sim_seed = n` simulates other data of the same design (default 21)
# instead of reaching run_mcmc.
a <- commandArgs(TRUE)
library(moire, lib.loc = a[1])
a <- a[-1]
label <- a[1]
extra <- eval(parse(text = paste0("list(", if (length(a) >= 2) a[2] else "", ")")))
nch <- if (length(a) >= 3) as.integer(a[3]) else 2L
burnin <- if (length(a) >= 4) as.integer(a[4]) else 500L
samples <- if (length(a) >= 5) as.integer(a[5]) else 300L
sim_seed <- if (is.null(extra$sim_seed)) 21L else as.integer(extra$sim_seed)
extra$sim_seed <- NULL
set.seed(sim_seed)
sim <- simulate_data(coi_rate = 1.5, num_samples = 120,
  locus_freq_alphas = replicate(30, rep(1, 8), simplify = FALSE),
  epsilon_pos = 0.005, epsilon_neg = 0.1, clone_sharing_fraction = 0.6,
  clone_concentration = 8, clone_families = FALSE, family_copying_rate = 0.6)
truth <- sim$sample_clone
args <- c(list(sim, num_populations = 1, num_chains = nch, num_cores = min(nch, 2L),
  burnin = burnin, samples_per_chain = samples, verbose = FALSE, seed = 5L,
  clone_sharing = TRUE, clone_families = TRUE)); args <- modifyList(args, extra); if (identical(args$initial_population_labels, "none")) args["initial_population_labels"] <- list(NULL)
t0 <- Sys.time()
fit <- do.call(run_mcmc, args)
cat(sprintf("== %s (%s; data seed %d) %.1f min; true shared clones %d\n", label, a[2], sim_seed,
  as.numeric(difftime(Sys.time(), t0, units = "mins")),
  sum(table(truth) >= 2)))
fam_on <- isTRUE(args$clone_families)
for (k in seq_along(fit$chains)) {
  ch <- fit$chains[[k]]
  nt <- length(ch$carried_clones[[1]])
  stats <- t(vapply(seq_len(nt), function(t) {
    car <- lapply(ch$carried_clones, `[[`, t)
    n <- table(unlist(car))
    shared <- as.integer(names(n)[n >= 2])
    nfam <- NA
    if (fam_on) {
      f <- ch$clone_family[[t]][shared]
      nfam <- sum(table(f) >= 2)
    }
    # true clones split: carriers of one true clone carrying >= 2 fitted shared clones
    first <- vapply(car, function(s) if (length(s)) s[1] else NA_real_, 1)
    split <- sum(tapply(first, truth, function(x) length(unique(x[!is.na(x)])) >= 2), na.rm = TRUE)
    c(shared = length(shared), fam2 = nfam, split = split)
  }, numeric(3)))
  # The star's phi, or the urn's family drift F.
  urn <- identical(fit$model$family_founder_law, "urn")
  phi <- if (!fam_on) NA else if (urn) unlist(ch$family_drift) else unlist(ch$family_copying_rate)
  eta <- unlist(ch$founder_mismatch_rate)
  cat(sprintf("chain %d: shared %.1f (last %d), fam2+ %.2f (last %s), true split %.2f, %s %.3f [%.2f, %.2f], eta %.4f, logpost %.1f, llik %.1f\n",
    k, mean(stats[, 1]), stats[nt, 1], mean(stats[, 2]), stats[nt, 2], mean(stats[, 3]),
    if (urn) "F" else "phi",
    mean(phi), quantile(phi, .05, na.rm = TRUE), quantile(phi, .95, na.rm = TRUE),
    mean(eta), mean(ch$posterior_sample), mean(ch$llik_sample)))
}
if (length(a) >= 6) saveRDS(list(sim = sim, fit = fit), a[6])
# Posterior-majority pairs (check 4): pairs co-family > 0.5 but co-carriage < 0.5
n <- length(truth)
same_true <- outer(truth, truth, "==") & !is.na(outer(truth, truth, "=="))
ut <- upper.tri(diag(n))
for (k in seq_along(fit$chains)) {
  cc <- moire:::co_carriage_matrix(fit$chains[k], n)
  if (fam_on) {
    cf <- moire:::co_carriage_matrix(fit$chains[k], n, by_family = TRUE)
    fam_only <- ut & cf > 0.5 & cc < 0.5
    cat(sprintf("chain %d pairs: family-only majority %d (same true clone %d, different %d); true-mate pairs co-carried %.3f of %d\n",
      k, sum(fam_only), sum(fam_only & same_true), sum(fam_only & !same_true),
      mean(cc[ut & same_true] > 0.5), sum(ut & same_true)))
  } else {
    cat(sprintf("chain %d pairs: true-mate pairs co-carried %.3f of %d; false co-carriage %d\n", k,
      mean(cc[ut & same_true] > 0.5), sum(ut & same_true), sum(ut & !same_true & cc > 0.5)))
  }
}
for (k in seq_along(fit$chains)) {
  r <- fit$chains[[k]]$acceptance_rates[[1]]
  if (!is.null(r$clone_split_attempt)) {
    cat(sprintf("chain %d clone split %d/%d, merge %d/%d accepted\n", k,
      r$clone_split_accept, r$clone_split_attempt, r$clone_merge_accept, r$clone_merge_attempt))
  }
}
if (fam_on) {
  summary <- summarize_shared_clones(fit)
  held <- summary$families[summary$families$clones >= 2 &
                             summary$families$post_co_family > 0.5, ]
  cat(sprintf("posterior families of two or more clones: %d (co-family > 0.5: %d)\n",
              sum(summary$families$clones >= 2), nrow(held)))
  invisible(capture.output(flags <- check_fit(fit)))
  family_rows <- flags[flags$parameter %in% "family_copying_rate", ]
  cat(sprintf("check_fit family flags: %d\n", nrow(family_rows)))
  if (nrow(family_rows) > 0) print(family_rows)
}
