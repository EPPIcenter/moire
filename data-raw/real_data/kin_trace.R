# Are chains that disagree on kin in different modes? Per recorded step of
# each chain: the kin pairs (hosts carrying clones of one related group,
# shared clones included) between the two regions and between each
# Kavango district and Zambezi, with the log-likelihood. Then the
# components of host pairs whose kin call one chain makes and another
# doesn't, with each chain's share of steps holding them, by quarter of
# the run: a component a chain holds in no quarter while another holds it
# in every quarter is a mode the chains don't cross.
#
#   Rscript data-raw/real_data/kin_trace.R <lib> <fit.rds> <agreement.rds> <out.rds>

a <- commandArgs(trailingOnly = TRUE)
suppressMessages(library(moire, lib.loc = a[1]))
x <- readRDS(a[2])
agree <- readRDS(a[3])
fit <- x$fit
chains <- fit$chains
long <- as.data.frame(moire::namibia_data)
if (x$region != "all") long <- long[long$Region == x$region, ]
first <- long[match(fit$args$data$sample_ids, long$sample_id), ]
district <- first$HealthDistrict
n <- length(district)

# Hosts in each related group at step t, as a list of host vectors.
groups_at <- function(ch, t) {
  fam <- ch$clone_family[[t]]
  carried <- lapply(ch$carried_clones, `[[`, t)
  host <- rep(seq_len(n), lengths(carried))
  g <- split(host, fam[unlist(carried)])
  g <- lapply(g, unique)
  g[lengths(g) > 1]
}

kavango <- setdiff(unique(district), "Zambezi")
trace <- list()
for (r in seq_along(chains)) {
  ch <- chains[[r]]
  steps <- length(ch$clone_family)
  llik <- ch$llik_sample[round(seq(1, length(ch$llik_sample), length.out = steps))]
  for (t in seq_len(steps)) {
    pairs <- do.call(rbind, lapply(groups_at(ch, t), function(g) {
      if (length(g) < 2) return(NULL)
      p <- t(utils::combn(sort(g), 2))
      p[district[p[, 1]] != district[p[, 2]] &
          (district[p[, 1]] == "Zambezi" | district[p[, 2]] == "Zambezi"), , drop = FALSE]
    }))
    pairs <- if (is.null(pairs)) matrix(integer(), 0, 2) else unique(pairs)
    other <- ifelse(district[pairs[, 1]] == "Zambezi", district[pairs[, 2]], district[pairs[, 1]])
    trace[[length(trace) + 1]] <- data.frame(
      chain = r, step = t, llik = llik[t], between_regions = nrow(pairs),
      t(vapply(kavango, function(k) sum(other == k), 0))
    )
  }
}
trace <- do.call(rbind, trace)
q <- cut(trace$step, 4, labels = paste0("q", 1:4))
cat("Kin pairs between the regions and Kavango district to Zambezi, mean by chain and quarter of the run\n")
print(stats::aggregate(cbind(between_regions, Nyangana, Andara, Rundu, llik) ~ chain + q,
                       data = cbind(trace, q = q), FUN = mean), digits = 5, row.names = FALSE)
cat("\nRange over steps, by chain\n")
print(stats::aggregate(cbind(between_regions, Nyangana) ~ chain, data = trace, FUN = range), row.names = FALSE)

# Components of split pairs: one chain above 0.5, another below 0.1.
up <- which(upper.tri(matrix(FALSE, n, n)), arr.ind = TRUE)
pp <- agree$per_pair
split_pairs <- which(apply(pp, 1, max) > 0.5 & apply(pp, 1, min) < 0.1)
e <- up[split_pairs, , drop = FALSE]
comp <- seq_len(n)
find <- function(i) { while (comp[i] != i) i <- comp[i]; i }
for (k in seq_len(nrow(e))) {
  u <- find(e[k, 1]); v <- find(e[k, 2])
  if (u != v) comp[max(u, v)] <- min(u, v)
}
root <- vapply(seq_len(n), find, 0L)
hosts <- unique(c(e))
sizes <- sort(table(root[hosts]), decreasing = TRUE)
cat(sprintf("\n%d split pairs in %d components; largest components:\n", nrow(e), length(sizes)))
for (c in head(names(sizes), 8)) {
  members <- hosts[root[hosts] == as.integer(c)]
  sel <- split_pairs[e[, 1] %in% members]
  cat(sprintf("  %d hosts (%s), %d split pairs; mean post_related by chain: %s\n",
              length(members), paste(names(table(district[members])), table(district[members]), collapse = ", "),
              length(sel), paste(sprintf("%.2f", colMeans(pp[sel, , drop = FALSE])), collapse = " ")))
}
saveRDS(list(trace = trace, root = root, split_pairs = split_pairs), a[4])
