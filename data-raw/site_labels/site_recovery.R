# Known-site recovery over several seeds; see site_recovery_lib.R. Run from
# the package root with moire installed in <lib>:
#
#   Rscript data-raw/site_labels/site_recovery.R <lib> [seeds]
#
# [seeds] defaults to 1:5. Prints each seed's drift table and ancestral
# errors (with a K = 1 fit for comparison), then the share of sites whose
# drift interval holds the truth.

a <- commandArgs(trailingOnly = TRUE)
lib <- if (length(a) >= 1) a[1] else .libPaths()[1]
seeds <- if (length(a) >= 2) eval(parse(text = a[2])) else 1:5
suppressMessages(library(moire, lib.loc = lib))
source("data-raw/site_labels/site_recovery_lib.R")

results <- lapply(seeds, function(s) {
  res <- site_recovery(seed = s, compare_k1 = TRUE)
  cat(sprintf("\nseed %d (%.1f min)\n", s, res$minutes))
  print(res$drift, digits = 3, row.names = FALSE)
  print(round(res$ancestral_error, 4))
  res
})

drift <- do.call(rbind, lapply(results, `[[`, "drift"))
covered <- with(drift, lower <= truth & truth <= upper)
cat("\nDrift intervals holding the truth, by site size:\n")
print(tapply(covered, drift$samples, mean))
errors <- do.call(rbind, lapply(results, `[[`, "ancestral_error"))
cat("\nAncestral table error (half L1, mean over loci), mean over seeds:\n")
print(round(colMeans(errors), 4))
cat("Seeds where the fit beats the sample-weighted mean:",
    sum(errors[, "fit"] < errors[, "pooled"]), "of", nrow(errors), "\n")
