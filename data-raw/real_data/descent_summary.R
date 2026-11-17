# What descent shares (ADR-0017, step 6) do in a known_sites_fit.R fit of
# the Namibia data, to read (real data are interpreted, not gated). For a
# fit with `descent_share` and, if given, one of the same data without:
#
#   the partial members: their rate, their number a step, and their shares
#   host pairs by chain: linked (in one related group), close kin
#     (relatedness 0.3 or more: a member with a member is 0.48, a half
#     relative 0.25; see descent_relatedness.R) and their relatedness
#   whether the chains agree on the pairs: called in every chain, and
#     split (one chain above 0.5, another below 0.1)
#   the related groups holding partial members at the last recorded step
#
#   Rscript data-raw/real_data/descent_summary.R <lib> <descent fit.rds> [<fit without.rds>]

a <- commandArgs(trailingOnly = TRUE)
suppressMessages(library(moire, lib.loc = a[1]))
source("data-raw/sampling_frame/descent_relatedness.R")
long <- as.data.frame(moire::namibia_data)

pairs_of <- function(path) {
  x <- readRDS(path)
  fit <- x$fit
  n <- length(fit$args$data$sample_ids)
  up <- upper.tri(matrix(0, n, n))
  R <- parallel::mclapply(fit$chains, chain_relatedness, n = n, mc.cores = length(fit$chains))
  list(x = x, n = n,
       linked = vapply(R, function(r) r$linked[up], numeric(sum(up))),
       close = vapply(R, function(r) r$close[up], numeric(sum(up))),
       relatedness = vapply(R, function(r) r$relatedness[up], numeric(sum(up))))
}
agreement <- function(m, what) {
  cat(sprintf("  %-7s above 0.5 by chain: %s; in every chain %d; pooled %d; split %d\n", what,
              paste(colSums(m > 0.5), collapse = ", "), sum(apply(m, 1, min) > 0.5),
              sum(rowMeans(m) > 0.5), sum(apply(m, 1, max) > 0.5 & apply(m, 1, min) < 0.1)))
}
report <- function(p, label) {
  cat(sprintf("\n== %s: %s, %d samples, %d chains, %.1f minutes\n", label, p$x$region, p$n,
              length(p$x$fit$chains), p$x$minutes))
  agreement(p$linked, "linked")
  agreement(p$close, "close")
  cat(sprintf("  expected relatedness summed over pairs, by chain: %s\n",
              paste(round(colSums(p$relatedness)), collapse = ", ")))
}

on <- pairs_of(a[2])
report(on, "with descent shares")
chains <- on$x$fit$chains
cat("  partial member rate by chain:", paste(round(vapply(chains, function(ch) mean(ch$partial_member_rate), 0), 3), collapse = ", "), "\n")
cat("  clones a step by chain:", paste(round(vapply(chains, function(ch) mean(lengths(ch$clone_descent_share)), 0)), collapse = ", "),
    "; partial members:", paste(round(vapply(chains, function(ch) mean(vapply(ch$clone_descent_share, function(v) sum(v < 0.97), 0)), 0), 1), collapse = ", "), "\n")
# Partial members in groups of two or more clones, where the share enters.
in_groups <- lapply(chains, function(ch) {
  unlist(lapply(seq_along(ch$clone_family), function(t) {
    fam <- ch$clone_family[[t]]
    share <- ch$clone_descent_share[[t]]
    share[share < 0.97 & tabulate(fam)[fam] >= 2]
  }))
})
steps <- length(chains[[1]]$clone_family)
cat("  partial members in groups of two or more clones, a step:",
    paste(round(lengths(in_groups) / steps, 1), collapse = ", "), "\n")
all_shares <- unlist(in_groups)
if (length(all_shares)) {
  cat("  their shares, pooled (share of them by band):\n")
  print(round(prop.table(table(cut(all_shares, c(0, 0.2, 0.4, 0.6, 0.8, 1)))), 2))
}

# The groups holding partial members at the last recorded step of chain 1.
ch <- chains[[1]]
fam <- ch$clone_family[[steps]]
share <- ch$clone_descent_share[[steps]]
carried <- lapply(ch$carried_clones, `[[`, steps)
host <- rep(seq_len(on$n), lengths(carried))
clone <- unlist(carried)
first <- long[match(on$x$fit$args$data$sample_ids, long$sample_id), ]
groups <- which(tabulate(fam) >= 2 & tapply(share < 0.97, factor(fam, seq_len(max(fam))), any))
cat(sprintf("\nChain 1, last step: %d related groups of two or more clones, %d of them with a partial member:\n",
            sum(tabulate(fam) >= 2), length(groups)))
sizes <- vapply(groups, function(g) length(unique(host[fam[clone] == g])), 0)
for (g in groups[order(-sizes)][seq_len(min(12, length(groups)))]) {
  members <- which(fam == g)
  hosts_of <- function(cl) unique(host[clone %in% cl])
  full <- members[share[members] > 0.97]
  part <- members[share[members] < 0.97]
  place <- function(h) paste(names(table(first$HealthDistrict[h])), table(first$HealthDistrict[h]), collapse = ", ")
  cat(sprintf("  %d hosts: %d member clones (%d hosts: %s); partial clones at %s (%d hosts: %s)\n",
              length(hosts_of(members)), length(full), length(hosts_of(full)), place(hosts_of(full)),
              paste(sprintf("%.2f", share[part]), collapse = " "), length(hosts_of(part)), place(hosts_of(part))))
}

if (length(a) >= 3) {
  off <- pairs_of(a[3])
  report(off, "without descent shares")
  both <- rowMeans(on$close) > 0.5 & rowMeans(off$linked) > 0.5
  cat(sprintf("\nPairs pooled above 0.5: linked without %d; close with %d; both %d; linked with %d\n",
              sum(rowMeans(off$linked) > 0.5), sum(rowMeans(on$close) > 0.5), sum(both),
              sum(rowMeans(on$linked) > 0.5)))
  coi <- function(p) summarize_coi(p$x$fit)$post_coi_mean
  cat(sprintf("Mean COI: without %.3f, with %.3f; largest change in a sample's posterior mean %.2f\n",
              mean(coi(off)), mean(coi(on)), max(abs(coi(on) - coi(off)))))
}
