# ADR-0016, ticket 14: a tempered fit's ladder, per chain: the tempered
# samples and when they were frozen, the final temperatures, swap
# acceptance per adjacent pair over sampling, and the run time.
#
#   Rscript data-raw/targeted_tempering/ladder_summary.R <fit.rds> ...

for (path in commandArgs(trailingOnly = TRUE)) {
  fit <- readRDS(path)
  samples <- fit$args$samples_per_chain
  cat(sprintf("%s: %.1f minutes, %d chains, %d samples per chain\n", path,
              as.numeric(fit$runtime, units = "mins"), length(fit$chains), samples))
  for (i in seq_along(fit$chains)) {
    ch <- fit$chains[[i]]
    cat(sprintf("  chain %d: |S| = %d (frozen at sweep %d)\n    ladder %s\n    swap acceptance %s\n",
                i, length(ch$tempered_samples), ch$tempering_frozen_at,
                paste(sprintf("%.3f", ch$temp_gradient), collapse = " "),
                paste(sprintf("%.3f", ch$swap_acceptances / samples), collapse = " ")))
  }
}
