# What a known_sites_fit.R fit with `outcross` (ADR-0017, step 8) holds as
# outcrosses: two or more partial members of one related group that share
# an outsider parent. Real data are read, not gated (ADR-0017): whether the
# chains hold outcrosses at all, whether they agree on which samples, and
# where those samples are.
#
#   Rscript data-raw/real_data/outcross_report.R <lib> <fit.rds> [sets.rds]
#
# Prints
#
#   per chain   outcrosses a step, their clones and the samples carrying
#               them, the share of steps with any, and the outcrosses a
#               step by quarter of the run
#   sizes       over the recorded outcrosses, the clones and samples of one
#               and the clones of the related group it is in
#   sets        the samples that are in one outcross at more than half the
#               steps, pooled over chains, joined into sets: each set's
#               samples, the share of steps a pair of them is in one
#               outcross by chain, and their facilities and the largest
#               distance between them
#
# and saves the sets and the pooled share of steps of each pair above 0.05
# to [sets.rds]. A fit without `outcross` has nothing to report.

a <- commandArgs(trailingOnly = TRUE)
suppressMessages(library(moire, lib.loc = a[1]))
x <- readRDS(a[2])
fit <- x$fit
ids <- fit$args$data$sample_ids
n <- length(ids)
if (is.null(fit$chains[[1]]$clone_outcross)) {
  cat("The fit records no outcrosses (`outcross` was off)\n")
  quit(status = 0)
}

# One chain: per step, the outcrosses' sizes, and the steps at which each
# pair of samples carries clones of one outcross.
read_chain <- function(chain) {
  steps <- length(chain$clone_outcross)
  together <- matrix(0, n, n)
  sizes <- vector("list", steps)
  for (t in seq_len(steps)) {
    outcross <- chain$clone_outcross[[t]]
    if (!any(outcross > 0L)) next
    family <- chain$clone_family[[t]]
    carried <- lapply(chain$carried_clones, `[[`, t)
    host <- rep(seq_len(n), lengths(carried))
    clone <- unlist(carried)
    crossed <- outcross[clone] > 0L
    # Outcross numbers are a step's own; the group is kept beside them.
    key <- paste(family[clone[crossed]], outcross[clone[crossed]])
    group_clones <- tabulate(family[unique(clone)])
    sizes[[t]] <- do.call(rbind, lapply(split(which(crossed), key), function(at) {
      who <- unique(host[at])
      together[who, who] <<- together[who, who] + 1
      data.frame(step = t, clones = length(unique(clone[at])), samples = length(who),
                 group_clones = group_clones[family[clone[at[1]]]])
    }))
  }
  diag(together) <- 0
  list(steps = steps, together = together / steps, sizes = do.call(rbind, sizes))
}
chains <- lapply(fit$chains, read_chain)

cat(sprintf("%s: %d samples, %d chains of %d recorded steps\n", x$region, n,
            length(chains), chains[[1]]$steps))
cat("\nPer chain: outcrosses a step, their clones and samples, steps with any, and outcrosses a step by quarter\n")
per_chain <- do.call(rbind, lapply(seq_along(chains), function(k) {
  s <- chains[[k]]$sizes
  steps <- chains[[k]]$steps
  if (is.null(s)) s <- data.frame(step = integer(0), clones = integer(0), samples = integer(0))
  quarter <- tabulate(ceiling(4 * s$step / steps), 4) / (steps / 4)
  data.frame(chain = k, outcrosses = nrow(s) / steps, clones = sum(s$clones) / steps,
             samples = sum(s$samples) / steps, steps_with_any = length(unique(s$step)) / steps,
             q1 = quarter[1], q2 = quarter[2], q3 = quarter[3], q4 = quarter[4])
}))
print(per_chain, digits = 3, row.names = FALSE)

sizes <- do.call(rbind, lapply(chains, `[[`, "sizes"))
if (is.null(sizes)) {
  cat("\nNo chain holds an outcross at any recorded step\n")
  quit(status = 0)
}
cat("\nSizes over the recorded outcrosses (quartiles and range)\n")
print(t(vapply(sizes[c("clones", "samples", "group_clones")], function(v) {
  stats::quantile(v, c(0, 0.25, 0.5, 0.75, 1))
}, numeric(5))), digits = 3)

pooled <- Reduce(`+`, lapply(chains, `[[`, "together")) / length(chains)
linked <- pooled > 0.5
comp <- seq_len(n)
repeat {
  nxt <- pmin(comp, apply(linked, 1, function(r) if (any(r)) min(comp[r]) else Inf))
  if (identical(nxt, comp)) break
  comp <- nxt
}
sets <- Filter(function(s) length(s) > 1L, split(seq_len(n), comp))
sets <- sets[order(-lengths(sets))]
cat(sprintf("\nPairs of samples in one outcross at more than half the steps: %d; at more than a tenth: %d; sets: %d\n",
            sum(linked) / 2, sum(pooled > 0.1) / 2, length(sets)))
if (length(sets)) {
  first <- as.data.frame(moire::namibia_data)
  first <- first[match(ids, first$sample_id), ]
  fac <- utils::read.csv("data-raw/spatial_namibia/facilities.csv", stringsAsFactors = FALSE)
  xy <- as.matrix(fac[match(first$HealthFacility, fac$HealthFacility), c("east_km", "north_km")])
  table_of_sets <- do.call(rbind, lapply(seq_along(sets), function(k) {
    s <- sets[[k]]
    pairs <- utils::combn(s, 2)
    by_chain <- vapply(chains, function(ch) mean(ch$together[t(pairs)]), numeric(1))
    places <- sort(table(first$HealthFacility[s]), decreasing = TRUE)
    data.frame(set = k, samples = length(s), pooled = mean(pooled[t(pairs)]),
               by_chain = paste(sprintf("%.2f", by_chain), collapse = " "),
               facilities = length(places),
               largest_km = max(stats::dist(xy[s, , drop = FALSE])),
               where = paste(sprintf("%s (%d)", names(places), places)[seq_len(min(3, length(places)))],
                             collapse = ", "))
  }))
  cat("Sets: their samples, the share of steps a pair is in one outcross (pooled and by chain), and where\n")
  print(table_of_sets, digits = 2, row.names = FALSE)
}
if (length(a) >= 3) {
  at <- which(pooled > 0.05 & upper.tri(pooled), arr.ind = TRUE)
  saveRDS(list(sets = lapply(sets, function(s) ids[s]),
               pairs = data.frame(sample_1 = ids[at[, 1]], sample_2 = ids[at[, 2]],
                                  post_one_outcross = pooled[at])), a[3])
}
