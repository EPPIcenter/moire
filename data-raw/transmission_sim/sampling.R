# Sampling a field, observing the sample, and the truth for every pair of
# sampled hosts: stage 4 of the transmission simulator
# (design/specs/simulator.md). Sourced after field.R; observe_sample()
# needs the moire package.

# Sampled hosts, among the infected, by a scheme:
#   random    `n` at random.
#   facility  each infected host attends its nearest of `facilities` (a
#             two-column matrix of coordinates) with chance `attend`; `n`
#             of those at random. The location reported is the facility.
#   uneven    half of `n` within `radius` of `centre`, the rest at random
#             elsewhere.
#   reactive  `index` hosts at random, then every infected host within
#             `radius` of an index host's household, up to `n`.
# Returns a data frame of the sampled hosts with `reported_x`,
# `reported_y` (where the analyst places them) and, for `facility`, the
# facility.
sample_field <- function(field, scheme = "random", n = 300L, facilities = NULL, attend = 0.5,
                         centre = NULL, radius = 5, index = 20L) {
  hosts <- field$hosts
  infected <- which(lengths(field$infections) > 0)
  pick <- function(from, k) from[sample.int(length(from), min(k, length(from)))]
  near <- function(x, y, r) infected[(hosts$x[infected] - x)^2 + (hosts$y[infected] - y)^2 <= r^2]
  out <- NULL
  if (scheme == "random") {
    chosen <- pick(infected, n)
  } else if (scheme == "facility") {
    nearest <- vapply(infected, function(h) which.min((facilities[, 1] - hosts$x[h])^2 + (facilities[, 2] - hosts$y[h])^2), integer(1))
    came <- stats::runif(length(infected)) < attend
    chosen <- pick(infected[came], n)
    out <- data.frame(facility = nearest[match(chosen, infected)])
  } else if (scheme == "uneven") {
    dense <- near(centre[1], centre[2], radius)
    first <- pick(dense, n %/% 2L)
    chosen <- c(first, pick(setdiff(infected, dense), n - length(first)))
  } else if (scheme == "reactive") {
    seeds <- pick(infected, index)
    around <- unique(unlist(lapply(seeds, function(h) near(hosts$x[h], hosts$y[h], radius))))
    chosen <- unique(c(seeds, pick(setdiff(around, seeds), n - length(seeds))))
  } else {
    stop("scheme must be random, facility, uneven or reactive")
  }
  res <- hosts[chosen, ]
  res$reported_x <- res$x; res$reported_y <- res$y
  if (!is.null(out)) {
    res$facility <- out$facility
    res$reported_x <- facilities[out$facility, 1]; res$reported_y <- facilities[out$facility, 2]
  }
  rownames(res) <- NULL
  res
}

# The sample observed by the package's process: simulate_data() on the
# sampled hosts' strains, at the lattice's pooled frequencies for the
# alleles' names. `loci` picks loci (default all). Returns simulate_data()'s
# list with the sample's hosts and each host's strains (genome ids).
observe_sample <- function(field, sample, landscape, loci = seq_along(landscape), ...) {
  g <- field$genomes
  freqs <- lapply(loci, function(l) {
    p <- colMeans(landscape[[l]])
    stats::setNames(p / sum(p), paste0("L", l, "_", seq_along(p)))
  })
  names(freqs) <- paste0("L", loci)
  strains <- lapply(sample$id, function(h) {
    x <- t(g$alleles[field$infections[[h]], loci, drop = FALSE])
    storage.mode(x) <- "integer"
    unname(x)
  })
  sim <- moire::simulate_data(num_samples = nrow(sample), allele_freqs = freqs, strains = strains, ...)
  sim$hosts <- sample
  sim$strain_ids <- lapply(sample$id, function(h) field$infections[[h]])
  sim$loci_used <- loci
  sim
}

# The kind of the relation between two strains from the pedigree: one
# clone line; a strain and a cross it is a parent of; two crosses of the
# same two parents (full siblings) or sharing one (half siblings); else
# "other". A parent is counted by its clone line.
strain_kind <- function(field, a, b) {
  g <- field$genomes; root <- field$root
  ra <- root[a]; rb <- root[b]
  if (ra == rb) return("clone")
  lines <- function(x) {
    p <- g$parents[x, ]
    if (anyNA(p) || p[1] == p[2]) integer(0) else sort(root[p])
  }
  pa <- lines(ra); pb <- lines(rb)
  if (ra %in% pb || rb %in% pa) return("parent and offspring")
  if (length(pa) == 2 && length(pb) == 2) {
    shared <- length(intersect(pa, pb))
    if (shared == 2) return("full siblings")
    if (shared == 1) return("half siblings")
  }
  "other"
}

# One row a pair of sampled hosts: the distance between them (true and as
# reported), their strain counts, the largest shared descent between a
# strain of each at every depth, and the kind of the pair of strains
# closest at depth 1: "clone" where they share descent at every locus
# there, strain_kind()'s otherwise, and "unrelated" when no pair shares
# descent at depth 1.
pair_table <- function(field, sample) {
  g <- field$genomes
  n <- nrow(sample)
  pairs <- t(utils::combn(n, 2))
  strains <- lapply(sample$id, function(h) field$infections[[h]])
  depths <- field$depths
  descent <- matrix(0, nrow(pairs), length(depths), dimnames = list(NULL, paste0("descent_", depths)))
  kind <- rep("unrelated", nrow(pairs))
  deepest <- length(depths)
  for (k in seq_len(nrow(pairs))) {
    a <- strains[[pairs[k, 1]]]; b <- strains[[pairs[k, 2]]]
    # Related at all only if related at the deepest depth.
    deep <- vapply(a, function(x) rowMeans(t(t(g$labels[[deepest]][b, , drop = FALSE]) == g$labels[[deepest]][x, ])), numeric(length(b)))
    if (max(deep) == 0) next
    for (d in seq_along(depths)) {
      at <- vapply(a, function(x) rowMeans(t(t(g$labels[[d]][b, , drop = FALSE]) == g$labels[[d]][x, ])), numeric(length(b)))
      at <- matrix(at, length(b), length(a))
      descent[k, d] <- max(at)
      if (d == 1L && max(at) > 0) {
        best <- which(at == max(at), arr.ind = TRUE)[1, ]
        # Descent at every locus one step back is a clone, a mutation
        # in the line or not.
        kind[k] <- if (max(at) == 1) "clone" else strain_kind(field, a[best[2]], b[best[1]])
      }
    }
  }
  data.frame(
    i = pairs[, 1], j = pairs[, 2], host_1 = sample$id[pairs[, 1]], host_2 = sample$id[pairs[, 2]],
    distance = sqrt((sample$x[pairs[, 1]] - sample$x[pairs[, 2]])^2 + (sample$y[pairs[, 1]] - sample$y[pairs[, 2]])^2),
    reported_distance = sqrt((sample$reported_x[pairs[, 1]] - sample$reported_x[pairs[, 2]])^2 +
                               (sample$reported_y[pairs[, 1]] - sample$reported_y[pairs[, 2]])^2),
    coi_1 = lengths(strains)[pairs[, 1]], coi_2 = lengths(strains)[pairs[, 2]],
    kind = kind, descent, check.names = FALSE
  )
}
