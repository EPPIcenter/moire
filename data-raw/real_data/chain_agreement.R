# Do a real-data fit's chains agree? known_sites_fit.R's fits have no
# truth to gate on (ADR-0017), but chains of one posterior should agree
# with each other whatever the truth. For each fit:
#
# - scalar series per chain (log likelihood, mean COI, mean relatedness,
#   shared clones, related groups, share of samples carrying a shared
#   clone, the site field's parameters): each chain's mean, split R-hat
#   and bulk ESS (posterior's rank-normalised versions);
# - each sample's mean COI per chain: the largest gap between chains, in
#   pooled posterior sds;
# - each pair's post_related per chain (related by a shared clone or a
#   related group): pairs some chain calls kin (above 0.5) that another
#   calls unrelated (below 0.1), against pairs all chains call kin.
#
#   Rscript data-raw/real_data/chain_agreement.R <lib> <fit.rds> ...

a <- commandArgs(trailingOnly = TRUE)
suppressMessages(library(moire, lib.loc = a[1]))

scalar_series <- function(chain) {
  n_clones <- vapply(chain$clone_founders, ncol, integer(1))
  n_groups <- vapply(chain$clone_family, function(f) if (length(f)) max(f) else 0L, integer(1))
  carrying <- Reduce(`+`, lapply(chain$carried_clones, function(s) lengths(s) > 0)) /
    length(chain$carried_clones)
  steps <- length(n_clones)
  llik <- chain$llik_sample
  llik <- llik[round(seq(length(llik) / steps, length(llik), length.out = steps))]
  out <- list(
    llik = llik,
    mean_coi = Reduce(`+`, chain$coi) / length(chain$coi),
    mean_relatedness = Reduce(`+`, chain$relatedness) / length(chain$relatedness),
    shared_clones = n_clones,
    related_groups = n_groups,
    carrying = carrying
  )
  for (f in c("site_field_variance", "site_field_length", "site_field_nugget")) {
    if (!is.null(chain[[f]])) out[[f]] <- chain[[f]]
  }
  out
}

for (path in a[-1]) {
  x <- readRDS(path)
  fit <- x$fit
  chains <- fit$chains
  n <- length(fit$args$data$sample_ids)
  cat(sprintf("\n== %s: %d samples, %d chains, %d recorded steps each, %.0f minutes\n",
              x$region, n, length(chains), length(chains[[1]]$coi[[1]]), x$minutes))

  series <- lapply(chains, scalar_series)
  cat("\nScalars: chain means; split R-hat; bulk ESS (all chains)\n")
  for (s in names(series[[1]])) {
    m <- sapply(series, `[[`, s)
    cat(sprintf("  %-20s %s; R-hat %.3f; ESS %.0f\n", s,
                paste(formatC(colMeans(m), digits = 4, format = "g"), collapse = ", "),
                posterior::rhat(m), posterior::ess_bulk(m)))
  }

  coi <- sapply(chains, function(ch) vapply(ch$coi, mean, numeric(1)))
  pooled_sd <- vapply(seq_len(n), function(i) {
    sd(unlist(lapply(chains, function(ch) ch$coi[[i]])))
  }, numeric(1))
  gap <- (apply(coi, 1, max) - apply(coi, 1, min)) / pmax(pooled_sd, 0.1)
  cat(sprintf("\nPer-sample mean COI: largest chain gap in pooled sds, median %.2f, 95%% %.2f, max %.2f; samples above 1: %d of %d\n",
              median(gap), quantile(gap, 0.95), max(gap), sum(gap > 1), n))

  related <- lapply(seq_along(chains), function(r) {
    moire:::related_matrix(chains[r], n, TRUE, FALSE)
  })
  upper <- upper.tri(related[[1]])
  per_pair <- sapply(related, function(R) R[upper])
  hi <- apply(per_pair, 1, max)
  lo <- apply(per_pair, 1, min)
  pooled <- rowMeans(per_pair)
  cat(sprintf("\nPairs: %d; pooled post_related above 0.5: %d; every chain above 0.5: %d; some chain above 0.5 and another below 0.1: %d\n",
              length(pooled), sum(pooled > 0.5), sum(lo > 0.5), sum(hi > 0.5 & lo < 0.1)))
  split <- which(hi > 0.5 & lo < 0.1)
  if (length(split)) {
    idx <- which(upper, arr.ind = TRUE)[split, , drop = FALSE]
    ids <- fit$args$data$sample_ids
    shown <- head(order(-pooled[split]), 20)
    tab <- data.frame(a = ids[idx[shown, 1]], b = ids[idx[shown, 2]],
                      round(per_pair[split[shown], , drop = FALSE], 2))
    names(tab)[-(1:2)] <- paste0("chain", seq_along(chains))
    cat("Split pairs, by pooled post_related (first 20):\n")
    print(tab, row.names = FALSE)
  }
  saveRDS(list(series = series, coi = coi, pooled_sd = pooled_sd, per_pair = per_pair),
          sub("\\.rds$", "_agreement.rds", path))
}
