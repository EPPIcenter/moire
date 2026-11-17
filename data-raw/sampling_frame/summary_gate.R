# Does shared descent as summarize_shared_clones() reports it call more
# false related pairs than the rule the descent-share gate was read with
# (ADR-0017, step 6)? The gate (descent_gate.R, descent_relatedness.R) took
# two clones of one related group to share half the product of their
# descent shares. The summary adds the group's parent likeness, estimated
# from the group's founders, which can only raise a pair's shared descent:
# an estimate bounded below at 0 is biased up in a small group, and a pair
# of a member and a false partial member could cross `min_shared_descent`.
#
# Reads planted_kin.R fits made with DESCENT_SHARE=true, each with its
# simulated data, and prints per fit, under each rule:
#
#   false_related  pairs that aren't planted kin, summed over their
#                  posterior probability of being related (0.3 or more)
#   clones, sibs   the mean of that probability over planted clone pairs
#                  and planted sibship pairs
#   sib_shared     the mean shared descent of planted sibship pairs; full
#                  siblings of unrelated parents share 0.5
#
# With a third file, dcifer_on_planted.R's for the same data, a row for
# Dcifer: related is significant at a false discovery rate of 0.05, and
# shared descent its estimate. On the Namibia data Dcifer reads the
# related pairs higher than shared descent does; here the truth is known.
#
#   Rscript data-raw/sampling_frame/summary_gate.R <lib> <fit.rds>=<sim.rds>[=<dcifer.rds>] ...

a <- commandArgs(trailingOnly = TRUE)
suppressMessages(library(moire, lib.loc = a[1]))
source("data-raw/sampling_frame/descent_relatedness.R")
rows <- list()
for (spec in a[-1]) {
  files <- strsplit(spec, "=", fixed = TRUE)[[1]]
  fit <- readRDS(files[1])$fit
  sim <- readRDS(files[2])
  ids <- fit$args$data$sample_ids
  at <- match(ids, sim$sample_ids)
  n <- length(ids)
  sets <- sim$kin_set[at]
  kinds <- sim$kin_kind[at]
  same <- outer(sets, sets, "==")
  kin <- !is.na(same) & same
  kind <- outer(kinds, kinds, function(u, v) ifelse(u == v, u, NA))

  R <- lapply(fit$chains, chain_relatedness, n = n)
  half <- list(related = Reduce(`+`, lapply(R, `[[`, "close")) / length(R),
               shared = Reduce(`+`, lapply(R, `[[`, "relatedness")) / length(R))
  pairs <- summarize_shared_clones(fit)$pairs
  i <- match(pairs$sample_1, ids)
  j <- match(pairs$sample_2, ids)
  likeness <- list(related = matrix(0, n, n), shared = matrix(0, n, n))
  likeness$related[cbind(i, j)] <- pairs$post_related
  likeness$shared[cbind(i, j)] <- pairs$post_shared_descent
  likeness <- lapply(likeness, function(m) m + t(m))

  rules <- list(half = half, likeness = likeness)
  if (length(files) > 2) {
    dc <- readRDS(files[3])
    k <- match(ids, rownames(dc$rhat))
    lower <- lower.tri(dc$pval)
    q <- dc$pval
    q[lower] <- stats::p.adjust(dc$pval[lower], "BH")
    both <- function(m) {
      m[upper.tri(m)] <- t(m)[upper.tri(m)]
      m[k, k]
    }
    rules$dcifer <- list(related = both(q < 0.05) * 1, shared = both(dc$rhat))
  }
  up <- upper.tri(kin)
  for (rule in names(rules)) {
    x <- rules[[rule]]
    sibs <- up & kin & kind %in% "sibship"
    rows[[length(rows) + 1]] <- data.frame(
      fit = sub("\\.rds$", "", basename(files[1])), rule = rule,
      false_related = sum(x$related[up & !kin]),
      false_over_half = sum(x$related[up & !kin] > 0.5),
      clones = mean(x$related[up & kin & kind %in% "clone"]),
      sibs = mean(x$related[sibs]),
      clone_shared = mean(x$shared[up & kin & kind %in% "clone"]),
      sib_shared = mean(x$shared[sibs]),
      # Among the sibship pairs the fit holds as related at most steps.
      sib_shared_held = mean(x$shared[sibs & x$related > 0.9])
    )
  }
}
d <- do.call(rbind, rows)
print(d, digits = 3, row.names = FALSE)
cat("\nMeans over fits\n")
print(stats::aggregate(d[setdiff(names(d), c("fit", "rule"))], d["rule"], mean), digits = 3, row.names = FALSE)
