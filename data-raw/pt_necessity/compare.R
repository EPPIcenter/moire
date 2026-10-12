# Set the single and tempered arms of each case side by side (run.R).
#
#   Rscript data-raw/pt_necessity/compare.R <dir>
#
# <dir> holds run.R's outputs, named <case>_<single|pt>.rds. Per arm: run
# time, the flags check_fit() raised, and how far the four chains' sample
# medians of effective COI sit from each other. Across arms: how far the
# pooled medians sit apart. If tempering found something the single chains
# miss, the across-arm gap exceeds the chain-to-chain spread, or the single
# arm carries R-hat flags the tempered arm does not.

dir <- commandArgs(trailingOnly = TRUE)[1]

# Adjusted Rand index between two labellings of the same samples.
adjusted_rand <- function(a, b) {
  tab <- table(a, b)
  pairs <- function(x) sum(choose(x, 2))
  index <- pairs(tab)
  expected <- pairs(rowSums(tab)) * pairs(colSums(tab)) / choose(length(a), 2)
  maximum <- (pairs(rowSums(tab)) + pairs(colSums(tab))) / 2
  if (maximum == expected) return(1)
  (index - expected) / (maximum - expected)
}

modal_labels <- function(membership, chain) {
  m <- membership[membership$chain == chain & membership$modal, ]
  m <- m[!duplicated(m$sample_id), ]
  setNames(m$population, m$sample_id)
}

chain_spread <- function(ecoi) {
  wide <- tapply(ecoi$post_effective_coi_med, list(ecoi$sample_id, ecoi$chain), mean)
  apply(wide, 1, function(x) max(x) - min(x))
}

flag_counts <- function(flags) {
  kind <- ifelse(grepl("R-hat", flags$reason), "rhat",
                 ifelse(grepl("effective sample size", flags$reason), "ess", "other"))
  c(rhat = sum(kind == "rhat"), ess = sum(kind == "ess"), other = sum(kind == "other"))
}

cases <- unique(sub("_(single|pt)\\.rds$", "", list.files(dir, "\\.rds$")))
for (case in cases) {
  paths <- file.path(dir, paste0(case, c("_single", "_pt"), ".rds"))
  if (!all(file.exists(paths))) next
  arms <- setNames(lapply(paths, readRDS), c("single", "pt"))
  cat(sprintf("\n== %s (%d samples)\n", case, arms$single$num_samples))
  for (nm in names(arms)) {
    a <- arms[[nm]]
    f <- flag_counts(a$flags)
    spread <- chain_spread(a$effective_coi)
    mean_coi <- a$parameters[a$parameters$parameter == "mean_coi" & is.na(a$parameters$population), "post_med"]
    llik <- vapply(a$log_likelihood, mean, numeric(1))
    cat(sprintf(
      "  %-6s %3d replicas %6.1f min | flags: R-hat %d, ESS %d, other %d | eCOI chain spread median %.3f max %.3f | mean COI by chain %s | mean llik by chain %s\n",
      nm, a$replicas, a$minutes, f["rhat"], f["ess"], f["other"],
      median(spread), max(spread), paste(sprintf("%.2f", mean_coi), collapse = " "),
      paste(sprintf("%.0f", llik), collapse = " ")
    ))
    if (!is.null(a$swap)) {
      cat(sprintf("         swap acceptance median %s, barrier %s\n",
                  paste(sprintf("%.2f", a$swap["median", ]), collapse = " "),
                  paste(sprintf("%.1f", a$swap["barrier", ]), collapse = " ")))
    }
  }
  pooled <- lapply(arms, function(a) {
    setNames(a$effective_coi_pooled$post_effective_coi_med, a$effective_coi_pooled$sample_id)
  })
  gap <- abs(pooled$single - pooled$pt[names(pooled$single)])
  cat(sprintf("  across arms: eCOI median gap median %.3f, 95%% %.3f, max %.3f\n",
              median(gap), quantile(gap, 0.95), max(gap)))
  if (!is.null(arms$single$membership)) {
    labels <- lapply(arms, function(a) lapply(1:4, function(ch) modal_labels(a$membership, ch)))
    within <- lapply(labels, function(l) {
      combn(4, 2, function(p) adjusted_rand(l[[p[1]]], l[[p[2]]][names(l[[p[1]]])]))
    })
    across <- outer(1:4, 1:4, Vectorize(function(i, j) {
      adjusted_rand(labels$single[[i]], labels$pt[[j]][names(labels$single[[i]])])
    }))
    cat(sprintf("  modal population agreement (adjusted Rand): within single %s | within pt %s | across arms min %.2f median %.2f\n",
                paste(sprintf("%.2f", within$single), collapse = " "),
                paste(sprintf("%.2f", within$pt), collapse = " "),
                min(across), median(across)))
  }
}
