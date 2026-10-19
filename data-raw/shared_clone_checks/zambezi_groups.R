# ADR-0016, ticket 11: Zambezi with related groups against the current
# model. Reads urn fits made by zambezi_groups_fit.R beside the current
# model's clone fit (zambezi.R with families, the star) and the plain fit
# (no clone sharing, zambezi_populations.R's), and reports, for each urn fit:
#
# - convergence: log posterior, shared drift F, families and the plain
#   groups' route by chain and stretch of the run;
# - the group-label move's cap (`clone_group_capped`) by chain;
# - each plain population other than the main one, mapped onto the urn
#   chain's posterior groups by membership overlap, with its route
#   (co-family, co-population, related), group share, and drift;
# - the early read's (or any other urn fit's) groups mapped the same way;
# - samples 253, 355 and 444 against the plain 22-sample group;
# - ADR-0015's check 5 (populations made of carriers absorbed);
# - pairs `post_related` calls related under both models;
# - the main population's allele frequencies against the current model's.
#
# Run from the package root (minutes per fit; summaries are cached beside
# each fit as <fit>.summary.rds):
#
#   Rscript data-raw/shared_clone_checks/zambezi_groups.R <lib> <clone_fit.rds> <plain_fit.rds> <label>=<urn_fit.rds> ...

a <- commandArgs(trailingOnly = TRUE)
lib <- a[1]
clone_file <- a[2]
plain_file <- a[3]
urn_files <- sub("^[^=]*=", "", a[-(1:3)])
names(urn_files) <- sub("=.*$", "", a[-(1:3)])
suppressMessages(library(moire, lib.loc = lib))

related_cut <- 0.5
carrier_share <- 0.8
kept_share <- 0.8
spread_cut <- 0.1
stuck_samples <- c("253", "355", "444")

summary_of <- function(file, fit) {
  cache <- sub("\\.rds$", ".summary.rds", file)
  if (file.exists(cache)) return(readRDS(cache))
  s <- summarize_shared_clones(fit, merge_chains = FALSE)
  saveRDS(s, cache)
  s
}

clone_fit <- readRDS(clone_file)
plain_fit <- readRDS(plain_file)
ids <- plain_fit$args$data$sample_ids
n <- length(ids)

second_half <- function(m) m[(nrow(m) %/% 2):nrow(m), , drop = FALSE]
modal_labels <- function(chain) {
  apply(second_half(moire:::label_matrix(chain)), 2,
        function(x) as.integer(names(which.max(table(x)))))
}

# Per step, over the pairs inside `members`: the share co-family (or
# co-carrying, without families), the share in one population other than
# the main one, and the share related by either.
route_trace <- function(chain, members) {
  labels <- moire:::label_matrix(chain)
  steps <- seq_along(chain$carried_clones[[1]])
  pairs <- utils::combn(members, 2)
  t(vapply(steps, function(t) {
    carried <- lapply(chain$carried_clones[members], `[[`, t)
    if (!is.null(chain$clone_family)) carried <- lapply(carried, function(c) chain$clone_family[[t]][c])
    names(carried) <- members
    co_family <- vapply(seq_len(ncol(pairs)), function(j) {
      length(intersect(carried[[as.character(pairs[1, j])]],
                       carried[[as.character(pairs[2, j])]])) > 0
    }, logical(1))
    z <- labels[t, ]
    sizes <- tabulate(z)
    minor <- sizes[z] < max(sizes)
    co_population <- z[pairs[1, ]] == z[pairs[2, ]] & minor[pairs[1, ]] & minor[pairs[2, ]]
    c(co_family = mean(co_family), co_population = mean(co_population),
      related = mean(co_family | co_population))
  }, numeric(3)))
}

# Per step, the share of steps at which sample i is related to the members.
related_to <- function(pairs_by_chain, i, members) {
  vapply(pairs_by_chain, function(p) {
    with_i <- (p$sample_1 == ids[i] & p$sample_2 %in% ids[members]) |
      (p$sample_2 == ids[i] & p$sample_1 %in% ids[members])
    mean(p$post_related[with_i])
  }, numeric(1))
}

# Shares of each chain's second-half steps at which a sample carries a
# clone another sample carries too.
carrier_frequency <- function(chain) {
  steps <- seq_along(chain$carried_clones[[1]])
  steps <- steps[(length(steps) %/% 2):length(steps)]
  rowMeans(sapply(steps, function(s) {
    carried <- lapply(chain$carried_clones, `[[`, s)
    shared <- which(tabulate(unlist(carried), length(chain$clone_founders[[s]][1, ])) >= 2)
    vapply(carried, function(v) any(v %in% shared), logical(1))
  }))
}

# Posterior mean drift of each population over the steps it is occupied.
mean_drift <- function(chain) {
  labels <- moire:::label_matrix(chain)
  vapply(seq_along(chain$population_drift), function(k) {
    occupied <- apply(labels, 1, function(z) any(z == k))
    if (!any(occupied)) NA_real_ else mean(chain$population_drift[[k]][occupied])
  }, numeric(1))
}

# The main population's allele frequencies, per step the occupied
# population with the most samples, averaged over steps: one vector over
# every (locus, allele).
main_frequencies <- function(chain) {
  labels <- moire:::label_matrix(chain)
  steps <- seq_len(nrow(labels))
  main <- apply(labels, 1, function(z) which.max(tabulate(z)))
  loci <- seq_along(chain$allele_freqs[[1]])
  unlist(lapply(loci, function(l) {
    rowMeans(vapply(steps, function(t) chain$allele_freqs[[main[t]]][[l]][[t]],
                    numeric(length(chain$allele_freqs[[1]][[l]][[1]]))))
  }))
}

describe_populations <- function(chain) {
  if (length(chain$population_drift) == 0) return("one population")
  labels <- modal_labels(chain)
  drift <- mean_drift(chain)
  sizes <- sort(table(labels), decreasing = TRUE)
  paste(sprintf("%d (F %.2f)", as.integer(sizes), drift[as.integer(names(sizes))]),
        collapse = ", ")
}

plain <- modal_labels(plain_fit$chains[[1]])
plain_sizes <- sort(table(plain), decreasing = TRUE)
plain_main <- as.integer(names(plain_sizes)[1])
plain_groups <- lapply(names(plain_sizes)[-1], function(p) which(plain == as.integer(p)))
names(plain_groups) <- as.integer(plain_sizes[-1])
group_22 <- plain_groups[["22"]]
group_11 <- plain_groups[["11"]]
cat(sprintf("Plain fit (no clone sharing), chain 1: populations of %s samples\n",
            paste(plain_sizes, collapse = ", ")))

clone_summary <- summary_of(clone_file, clone_fit)
split_pairs <- function(s) split(s$pairs, s$pairs$chain)
clone_pairs <- split_pairs(clone_summary)
cat(sprintf("Current model (star families, K = 8): %d chains, %.1f minutes\n",
            length(clone_fit$chains), as.numeric(clone_fit$runtime, units = "mins")))

# The posterior groups of an urn chain that overlap `members`, largest
# overlap first: carriers, overlap and group share.
overlapping_groups <- function(s, chain, members, at_least = 2) {
  gc <- s$group_carriers[s$group_carriers$chain == chain, ]
  g <- s$groups[s$groups$chain == chain, ]
  hit <- tapply(gc$sample_id %in% ids[members], gc$group, sum)
  hit <- hit[hit >= at_least]
  if (!length(hit)) return("none")
  hit <- sort(hit, decreasing = TRUE)
  paste(vapply(names(hit), function(k) {
    row <- g[g$group == as.integer(k), ]
    sprintf("%d of a %d-carrier group (share %.2f, present %.2f)",
            hit[[k]], row$carriers, row$group_share, row$post_present)
  }, character(1)), collapse = "; ")
}

report_route <- function(fit, s, members, label) {
  for (r in seq_along(fit$chains)) {
    chain <- fit$chains[[r]]
    trace <- route_trace(chain, members)
    half <- nrow(trace) %/% 2
    first <- colMeans(trace[seq_len(half), , drop = FALSE])
    last <- colMeans(trace[-seq_len(half), , drop = FALSE])
    modal <- modal_labels(chain)
    placed <- sort(table(modal[members]), decreasing = TRUE)
    main <- as.integer(names(which.max(table(modal))))
    drift <- if (length(chain$population_drift)) mean_drift(chain) else NULL
    held_in <- as.integer(names(placed)[1])
    cat(sprintf("  chain %d: co-family %.2f / %.2f, co-population %.2f / %.2f, related %.2f / %.2f (first / second half)\n",
                r, first[1], last[1], first[2], last[2], first[3], last[3]))
    cat(sprintf("    modal labels %s%s\n",
                paste(names(placed), placed, sep = ":", collapse = " "),
                if (!is.null(drift) && held_in != main)
                  sprintf("; population %d (F %.2f) holds %d", held_in, drift[held_in], placed[[1]])
                else if (!is.null(drift)) "; mostly in the main population" else ""))
    if (!is.null(s$groups)) cat("    groups:", overlapping_groups(s, r, members), "\n")
  }
}

frequency_rows <- function(fit) lapply(fit$chains, main_frequencies)
mean_abs <- function(x, y) mean(abs(x - y))
pairwise_mad <- function(a, b = NULL) {
  if (is.null(b)) {
    if (length(a) < 2) return(NA_real_)
    return(utils::combn(length(a), 2, function(ij) mean_abs(a[[ij[1]]], a[[ij[2]]])))
  }
  as.vector(outer(seq_along(a), seq_along(b), Vectorize(function(i, j) mean_abs(a[[i]], b[[j]]))))
}
clone_freqs <- frequency_rows(clone_fit)
plain_freqs <- frequency_rows(plain_fit)

related_calls <- function(pairs_by_chain) {
  rowMeans(sapply(pairs_by_chain, `[[`, "post_related")) >= related_cut
}
spread_of <- function(pairs_by_chain) {
  m <- sapply(pairs_by_chain, `[[`, "post_related")
  apply(m, 1, function(x) diff(range(x)))
}
clone_related <- related_calls(clone_pairs)
clone_spread <- spread_of(clone_pairs)

fits <- list()
summaries <- list()
for (label in names(urn_files)) {
  file <- urn_files[[label]]
  fit <- readRDS(file)
  s <- summary_of(file, fit)
  fits[[label]] <- fit
  summaries[[label]] <- s
  stopifnot(identical(fit$args$data$sample_ids, ids))
  cat(sprintf("\n==== %s: urn, K = %d, max_population_drift %.2f, %d chains, %d + %d sweeps, %.1f minutes\n",
              label, fit$args$num_populations, fit$sampler_args$max_population_drift,
              length(fit$chains), fit$args$burnin, fit$args$samples_per_chain,
              as.numeric(fit$runtime, units = "mins")))

  cat("\nConvergence by chain: log posterior (last fifth of burn-in, sampling halves); F; families of 2+; shared clones (sampling halves)\n")
  for (r in seq_along(fit$chains)) {
    chain <- fit$chains[[r]]
    burn <- chain$posterior_burnin
    post <- chain$posterior_sample
    h <- length(post) %/% 2
    steps <- s$steps[s$steps$chain == r, ]
    hs <- nrow(steps) %/% 2
    f <- chain$family_drift
    hf <- length(f) %/% 2
    cat(sprintf("  chain %d: %.0f | %.0f, %.0f; F %.2f, %.2f; families %.1f, %.1f; shared %.1f, %.1f\n",
                r, mean(utils::tail(burn, length(burn) %/% 5)), mean(post[seq_len(h)]),
                mean(post[-seq_len(h)]), mean(f[seq_len(hf)]), mean(f[-seq_len(hf)]),
                mean(steps$families[seq_len(hs)]), mean(steps$families[-seq_len(hs)]),
                mean(steps$shared_clones[seq_len(hs)]), mean(steps$shared_clones[-seq_len(hs)])))
  }
  cat("\nShared drift F by chain: mean (90%)\n")
  for (r in seq_along(fit$chains)) {
    f <- fit$chains[[r]]$family_drift
    cat(sprintf("  chain %d: %.2f (%.2f to %.2f)\n", r, mean(f), stats::quantile(f, 0.05), stats::quantile(f, 0.95)))
  }

  cat("\nGroup-label cap by chain\n")
  for (r in seq_along(fit$chains)) {
    rates <- fit$chains[[r]]$acceptance_rates[[1]]
    cat(sprintf("  chain %d: %d of %d group visits left in place (%.2f%%)\n", r,
                as.integer(rates$clone_group_capped), as.integer(rates$clone_group_attempt),
                100 * rates$clone_group_capped / max(rates$clone_group_attempt, 1)))
  }

  cat("\nPopulations by chain (modal labels, posterior mean drift)\n")
  for (r in seq_along(fit$chains)) cat(sprintf("  chain %d: %s\n", r, describe_populations(fit$chains[[r]])))

  cat("\nPosterior groups of five or more carriers, by chain\n")
  g <- s$groups[s$groups$carriers >= 5, ]
  print(g, digits = 3, row.names = FALSE)

  for (name in names(plain_groups)) {
    members <- plain_groups[[name]]
    cat(sprintf("\nPlain population of %s samples%s\n", name,
                if (name %in% c("22", "11")) " [checked]" else ""))
    report_route(fit, s, members, label)
  }

  urn_pairs <- split_pairs(s)
  cat("\nSamples 253, 355, 444: mean post_related to the rest of the plain 22-sample group, by chain\n")
  for (id in stuck_samples) {
    i <- match(id, ids)
    rest <- setdiff(group_22, i)
    cat(sprintf("  %s: urn %s; current %s\n", id,
                paste(sprintf("%.3f", related_to(urn_pairs, i, rest)), collapse = " "),
                paste(sprintf("%.3f", related_to(clone_pairs, i, rest)), collapse = " ")))
  }
  for (nm in c("22", "11")) {
    members <- plain_groups[[nm]]
    inside <- urn_pairs[[1]]$sample_1 %in% ids[members] & urn_pairs[[1]]$sample_2 %in% ids[members]
    cat(sprintf("Plain %s-sample group: max spread of post_related across chains, urn %.3f, current %.3f\n",
                nm, max(spread_of(urn_pairs)[inside]), max(clone_spread[inside])))
  }

  cat("\nADR-0015 check 5: plain populations made of carriers absorbed in every chain\n")
  passed <- TRUE
  for (r in seq_along(fit$chains)) {
    chain <- fit$chains[[r]]
    modal <- modal_labels(chain)
    carrier <- carrier_frequency(chain) > 0.5
    rows <- character(0)
    for (p in names(plain_sizes)) {
      members <- which(plain == as.integer(p))
      made <- mean(carrier[members]) >= carrier_share
      kept <- any(vapply(unique(modal[members]), function(q) {
        in_q <- modal == q
        mean(in_q[members]) >= kept_share && mean(plain[in_q] == as.integer(p)) >= kept_share
      }, logical(1)))
      if (made && kept) passed <- FALSE
      rows <- c(rows, sprintf("%d%s %s", length(members), if (made) "*" else "", if (kept) "kept" else "absorbed"))
    }
    cat(sprintf("  chain %d: %s\n", r, paste(rows, collapse = ", ")))
  }
  cat(sprintf("  (* made of carriers) %s\n", if (passed) "PASS" else "FAIL"))

  urn_related <- related_calls(urn_pairs)
  urn_spread <- spread_of(urn_pairs)
  cat(sprintf("\nRoute-invariant summary, chains averaged, related = post_related >= %.1f:\n", related_cut))
  cat(sprintf("  related under both %d; urn only %d; current only %d; pairs whose chains spread > %.1f: urn %d, current %d\n",
              sum(urn_related & clone_related), sum(urn_related & !clone_related),
              sum(!urn_related & clone_related), spread_cut,
              sum(urn_spread > spread_cut), sum(clone_spread > spread_cut)))
  if (fit$args$num_populations > 1) {
    by_route <- function(col) rowMeans(sapply(urn_pairs, `[[`, col))
    both <- urn_related & clone_related
    cat(sprintf("  of the pairs related under both, mean urn co-family %.2f and co-population %.2f\n",
                mean(by_route("post_co_family")[both]), mean(by_route("post_co_population")[both])))
  }

  urn_freqs <- frequency_rows(fit)
  cat("\nMain population allele frequencies: mean absolute difference over every (locus, allele), mean (range) over chain pairs\n")
  show <- function(x) sprintf("%.4f (%.4f to %.4f)", mean(x), min(x), max(x))
  cat(sprintf("  urn chains with each other  %s\n", show(pairwise_mad(urn_freqs))))
  cat(sprintf("  current chains with each other %s\n", show(pairwise_mad(clone_freqs))))
  cat(sprintf("  urn against current         %s\n", show(pairwise_mad(urn_freqs, clone_freqs))))
  cat(sprintf("  urn against plain           %s\n", show(pairwise_mad(urn_freqs, plain_freqs))))
  cat(sprintf("  current against plain       %s\n", show(pairwise_mad(clone_freqs, plain_freqs))))
}

# Groups of one urn fit (the early read, say) mapped onto another's chains
# and onto the plain populations, by membership overlap.
if (length(fits) >= 2) {
  cat("\n==== Groups of ten or more carriers, mapped onto the plain populations\n")
  for (label in names(fits)) {
    s <- summaries[[label]]
    g <- s$groups[s$groups$carriers >= 10, ]
    cat(sprintf("\n%s\n", label))
    for (j in seq_len(nrow(g))) {
      who <- match(s$group_carriers$sample_id[s$group_carriers$chain == g$chain[j] &
                                                s$group_carriers$group == g$group[j]], ids)
      in_plain <- table(factor(plain[who], as.integer(names(plain_sizes))))
      names(in_plain) <- as.integer(plain_sizes)
      in_plain <- in_plain[in_plain > 0]
      cat(sprintf("  chain %d group of %d (share %.2f): plain populations %s\n",
                  g$chain[j], g$carriers[j], g$group_share[j],
                  paste(names(in_plain), in_plain, sep = ":", collapse = " ")))
    }
  }
}
