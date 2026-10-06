# Posterior summaries of draws. Every summarize_*() function and the two
# report tables go through these, so pooling over chains, the quantiles, and
# what to do with undefined draws are decided once.

# Lower, median and upper quantiles and the mean of one vector of draws,
# over its finite draws; NA when there are none (the relatedness of a sample
# that never has two strains).
draw_quantiles <- function(x, lower_quantile, upper_quantile) {
  x <- x[is.finite(x)]
  if (!length(x)) {
    return(c(NA_real_, NA_real_, NA_real_, NA_real_))
  }
  c(stats::quantile(x, c(lower_quantile, 0.5, upper_quantile), names = FALSE),
    mean(x))
}

# One row per element of `draws` (a list of draw vectors), with columns
# post_<prefix>_lower, _med, _upper and _mean.
summarize_draws <- function(draws, prefix, lower_quantile, upper_quantile) {
  qs <- vapply(draws, draw_quantiles, numeric(4), lower_quantile, upper_quantile)
  out <- as.data.frame(matrix(qs, ncol = 4, byrow = TRUE))
  names(out) <- paste0("post_", prefix, c("_lower", "_med", "_upper", "_mean"))
  out
}

# Apply `fn(chains)` to all chains pooled (merge_chains) or to each chain
# alone, row-binding the results with a chain column.
per_chain <- function(mcmc_results, fn, merge_chains) {
  if (merge_chains) {
    return(fn(mcmc_results$chains))
  }
  do.call(rbind, lapply(seq_along(mcmc_results$chains), function(i) {
    out <- fn(mcmc_results$chains[i])
    out$chain <- i
    out
  }))
}

# One row per sample: `extract(chain, sample)` gives that sample's draws in
# one chain.
summarize_sample_draws <- function(mcmc_results, prefix, extract,
                                   lower_quantile, upper_quantile, merge_chains) {
  ids <- mcmc_results$args$data$sample_ids
  per_chain(mcmc_results, function(chains) {
    draws <- lapply(seq_along(ids), function(s) {
      unlist(lapply(chains, extract, s), use.names = FALSE)
    })
    cbind(
      data.frame(sample_id = ids, stringsAsFactors = FALSE),
      summarize_draws(draws, prefix, lower_quantile, upper_quantile)
    )
  }, merge_chains)
}

# One row per locus: `extract(chain, locus)` gives that locus's draws in one
# chain.
summarize_locus_draws <- function(mcmc_results, prefix, extract,
                                  lower_quantile, upper_quantile, merge_chains) {
  loci <- mcmc_results$args$data$loci
  per_chain(mcmc_results, function(chains) {
    draws <- lapply(seq_along(loci), function(l) {
      unlist(lapply(chains, extract, l), use.names = FALSE)
    })
    cbind(
      data.frame(locus = loci, stringsAsFactors = FALSE),
      summarize_draws(draws, prefix, lower_quantile, upper_quantile)
    )
  }, merge_chains)
}
