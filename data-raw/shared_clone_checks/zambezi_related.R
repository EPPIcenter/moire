# ADR-0016, ticket 02: on Zambezi at K = 8, the clone fit's chains agree on
# which samples are related (`post_related` of summarize_shared_clones())
# inside the groups a plain fit (no clone sharing) makes, even where their
# modal labels disagree on whether a group is a population or clone
# carriers. A group passes when, for every pair of its samples, the chains'
# `post_related` lie within `max_spread` of one another. The check is on the
# plain fit's 22- and 11-sample groups (ADR-0015, 2026-10-15); every group
# but the main one is printed. Run from the package root:
#
#   Rscript data-raw/shared_clone_checks/zambezi_related.R <lib> <clone_fit.rds> <plain_fit.rds>
#
# <clone_fit.rds> is a fit saved by zambezi.R with families on (4 chains).
# <plain_fit.rds> is read, or fitted and saved, as zambezi_populations.R
# does (K = 8, 4 chains, 2000 + 500 sweeps, seed 1).

a <- commandArgs(trailingOnly = TRUE)
lib <- a[1]
clone_file <- a[2]
plain_file <- a[3]
suppressMessages(library(moire, lib.loc = lib))

num_populations <- 8L
max_spread <- 0.1
checked_sizes <- c(22L, 11L)
# A plain group is made of carriers when this share of its samples carry a
# shared clone at most steps (zambezi_populations.R's `carrier_share`).
carrier_share <- 0.8

read_fit <- function(file) {
  x <- readRDS(file)
  if (is.null(x$chains)) x$fit else x
}
clone_fit <- read_fit(clone_file)
plain_fit <- if (file.exists(plain_file)) {
  read_fit(plain_file)
} else {
  long <- as.data.frame(moire::namibia_data)
  data <- load_long_form_data(long[long$Region == "Zambezi", c("sample_id", "locus", "allele")])
  fit <- run_mcmc(data, num_populations = num_populations, burnin = 2000L,
                  samples_per_chain = 500L, num_chains = 4L, num_cores = 4L,
                  verbose = TRUE, seed = 1L)
  saveRDS(fit, plain_file)
  fit
}
ids <- clone_fit$args$data$sample_ids
stopifnot(identical(ids, plain_fit$args$data$sample_ids))

modal_labels <- function(chain) {
  labels <- moire:::label_matrix(chain)
  labels <- labels[(nrow(labels) %/% 2):nrow(labels), , drop = FALSE]
  apply(labels, 2, function(x) as.integer(names(which.max(table(x)))))
}
carrier_frequency <- function(chain) {
  steps <- seq_along(chain$clone_family)
  steps <- steps[(length(steps) %/% 2):length(steps)]
  carrying <- sapply(steps, function(s) {
    carried <- lapply(chain$carried_clones, `[[`, s)
    shared <- which(tabulate(unlist(carried), length(chain$clone_family[[s]])) >= 2)
    vapply(carried, function(v) any(v %in% shared), logical(1))
  })
  rowMeans(carrying)
}

pairs <- summarize_shared_clones(clone_fit, merge_chains = FALSE)$pairs
chains <- sort(unique(pairs$chain))
cat(sprintf("Zambezi K = 8 clone fit: %d samples, %d chains, %.1f minutes\n",
            length(ids), length(chains), as.numeric(clone_fit$runtime, units = "mins")))
# [pair x chain] matrices of one column of `pairs`, pairs in one order.
by_chain <- function(column) {
  sapply(chains, function(k) pairs[[column]][pairs$chain == k])
}
first <- pairs[pairs$chain == chains[1], ]
index_1 <- match(first$sample_1, ids)
index_2 <- match(first$sample_2, ids)
related <- by_chain("post_related")
co_family <- by_chain("post_co_family")
co_population <- by_chain("post_co_population")

plain <- modal_labels(plain_fit$chains[[1]])
clone_modal <- lapply(clone_fit$chains, modal_labels)
carrier <- rowMeans(sapply(clone_fit$chains, carrier_frequency)) > 0.5
main <- as.integer(names(which.max(table(plain))))
cat(sprintf("plain fit chain 1: populations of %s samples\n\n",
            paste(sort(table(plain), decreasing = TRUE), collapse = ", ")))

passed <- TRUE
checked <- 0L
for (p in setdiff(names(sort(table(plain), decreasing = TRUE)), main)) {
  members <- which(plain == as.integer(p))
  inside <- index_1 %in% members & index_2 %in% members
  spread <- apply(related[inside, , drop = FALSE], 1, function(x) diff(range(x)))
  is_checked <- length(members) %in% checked_sizes
  if (is_checked) {
    checked <- checked + 1L
    if (max(spread) > max_spread) passed <- FALSE
  }
  cat(sprintf("plain population of %d (%.0f%% carriers%s)%s: max spread of post_related across chains %.3f\n",
              length(members), 100 * mean(carrier[members]),
              if (mean(carrier[members]) >= carrier_share) ", made of carriers" else "",
              if (is_checked) " [checked]" else "", max(spread)))
  if (is_checked && max(spread) > max_spread) {
    # Samples most of whose pairs in the group the chains disagree on, and
    # the spread over the pairs of the others.
    wide <- spread > max_spread
    disputed <- members[vapply(members, function(i) {
      mean(wide[index_1[inside] == i | index_2[inside] == i]) > 0.5
    }, logical(1))]
    core <- !(index_1[inside] %in% disputed | index_2[inside] %in% disputed)
    cat(sprintf("  disputed samples %s; the other %d: max spread %.3f\n",
                paste(ids[disputed], collapse = ", "),
                length(members) - length(disputed), max(c(0, spread[core]))))
    for (i in disputed) {
      with_group <- index_1[inside] == i | index_2[inside] == i
      cat(sprintf("    %s: mean related to the group by chain %s\n", ids[i],
                  paste(sprintf("%.3f", colMeans(related[inside, , drop = FALSE][with_group, , drop = FALSE])),
                        collapse = " ")))
    }
  }
  for (j in seq_along(chains)) {
    placed <- table(clone_modal[[chains[j]]][members])
    cat(sprintf("  chain %d: mean related %.3f, co-family %.3f, co-population %.3f; modal labels %s\n",
                chains[j], mean(related[inside, j]), mean(co_family[inside, j]),
                mean(co_population[inside, j]),
                paste(names(placed), placed, sep = ":", collapse = " ")))
  }
}
if (checked < length(checked_sizes)) {
  passed <- FALSE
  cat(sprintf("\nThe plain fit has %d of the %d checked group sizes\n", checked, length(checked_sizes)))
}
cat(sprintf("\n%s: every pair inside the %s-sample groups within %.1f across chains\n",
            if (passed) "PASS" else "FAIL", paste(checked_sizes, collapse = "- and "),
            max_spread))
