# How the population moves mixed in a fit from fit.R.
#
#   Rscript data-raw/population_mixing/mixing.R <lib> <fit.rds>
#
# Per chain: the log posterior over ten windows of the sampling phase, the
# occupied populations, how far the partition moves between windows
# (adjusted Rand index of the labels at each window start against the
# first), and the split-merge and label-move counters. Across chains: how
# well their modal partitions agree. Chains in different modes show as
# separated posteriors and low agreement; one mode, poorly mixed, as
# similar posteriors with partitions that do not move.

args <- commandArgs(trailingOnly = TRUE)
suppressMessages(library(moire, lib.loc = args[1]))
fit <- readRDS(args[2])

adjusted_rand <- function(a, b) {
  tab <- table(a, b)
  pairs <- function(x) sum(choose(x, 2))
  expected <- pairs(rowSums(tab)) * pairs(colSums(tab)) / choose(length(a), 2)
  maximum <- (pairs(rowSums(tab)) + pairs(colSums(tab))) / 2
  if (maximum == expected) return(1)
  (pairs(tab) - expected) / (maximum - expected)
}

labels_at <- function(chain, step) {
  vapply(chain$population_labels, `[[`, integer(1), step)
}

windows <- 10
for (i in seq_along(fit$chains)) {
  ch <- fit$chains[[i]]
  post <- ch$posterior_sample
  cut <- split(post, cut(seq_along(post), windows, labels = FALSE))
  steps <- length(ch$population_labels[[1]])
  starts <- round(seq(1, steps, length.out = windows))
  occupied <- vapply(starts, function(s) {
    sum(table(labels_at(ch, s)) >= 0.05 * length(ch$population_labels))
  }, numeric(1))
  moved <- vapply(starts, function(s) {
    adjusted_rand(labels_at(ch, starts[1]), labels_at(ch, s))
  }, numeric(1))
  a <- ch$acceptance_rates[[1]]
  cat(sprintf("\nchain %d\n", i))
  cat("  log posterior by window: ", sprintf("%.0f", vapply(cut, mean, numeric(1))), "\n")
  cat(sprintf("  log posterior sd within the chain: %.1f\n", sd(post)))
  cat("  populations with >= 5% of samples: ", occupied, "\n")
  cat("  partition vs the first window (ARI): ", sprintf("%.2f", moved), "\n")
  cat(sprintf(
    "  split %d/%d accepted (%d blocked), merge %d/%d accepted\n",
    a$split_accept, a$split_attempt, a$split_blocked,
    a$merge_accept, a$merge_attempt
  ))
  sched <- ch$label_schedule[[1]]
  cat(sprintf("  label switches: Gibbs %s, MH %s (Gibbs interval %s)\n",
              sched[["switches_gibbs"]], sched[["switches_mh"]],
              sched[["gibbs_interval"]]))
}

membership <- summarize_population_membership(fit, merge_chains = FALSE)
modal <- lapply(seq_along(fit$chains), function(i) {
  m <- membership[membership$chain == i & membership$modal, ]
  m <- m[!duplicated(m$sample_id), ]
  setNames(m$population, m$sample_id)
})
n <- length(modal)
agree <- outer(seq_len(n), seq_len(n), Vectorize(function(i, j) {
  adjusted_rand(modal[[i]], modal[[j]][names(modal[[i]])])
}))
cat("\nmodal partitions across chains (ARI):\n")
print(round(agree, 2))
cat("\npopulation weights by chain:\n")
w <- summarize_population_weights(fit, merge_chains = FALSE)
print(w[, intersect(c("chain", "population", "post_weight_med", "post_med"), names(w))])
