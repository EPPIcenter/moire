# A field: hosts at household coordinates on the stepping-stone lattice,
# local transmission for the last steps, and every infection at the
# sampling date with its truth. Stage 3 of the transmission simulator
# (design/specs/simulator.md). Sourced after meiosis.R, transmission.R and
# data-raw/sampling_frame/stepping_stone.R.

# Hosts in households in villages over the lattice's area (a square of
# `side` demes `spacing` apart): village centres even over the area,
# households normal about their village's centre at `village_sd`, each of
# 1 + Poisson(`household_mean` - 1) hosts. A host's deme is the nearest
# lattice node.
make_hosts <- function(num_hosts, side, spacing, villages = 20L, village_sd = 2,
                       household_mean = 4) {
  extent <- (side - 1) * spacing
  centres <- cbind(stats::runif(villages, 0, extent), stats::runif(villages, 0, extent))
  size <- integer(0)
  while (sum(size) < num_hosts) size <- c(size, 1L + stats::rpois(1, household_mean - 1))
  size[length(size)] <- size[length(size)] - (sum(size) - num_hosts)
  village <- sample.int(villages, length(size), replace = TRUE)
  xy <- centres[village, , drop = FALSE] + matrix(stats::rnorm(2 * length(size), 0, village_sd), ncol = 2)
  xy <- pmin(pmax(xy, 0), extent)
  household <- rep(seq_along(size), size)
  nodes <- deme_coordinates(side, spacing)
  x <- xy[household, 1]; y <- xy[household, 2]
  deme <- vapply(seq_along(x), function(i) which.min((nodes[, 1] - x[i])^2 + (nodes[, 2] - y[i])^2), integer(1))
  data.frame(id = seq_len(num_hosts), x = x, y = y, household = household,
             village = village[household], deme = deme)
}

# The weight of each host as the source of a bite on each other: an
# exponential kernel of scale `dispersal` on the distance between their
# households, with housemates at distance `within_household`.
dispersal_kernel <- function(hosts, dispersal, within_household = 0.05) {
  d <- as.matrix(stats::dist(hosts[, c("x", "y")]))
  d[d < within_household] <- within_household
  diag(d) <- 0
  list(distance = d, weight = exp(-d / dispersal))
}

# A lattice's tables by deme: tables[[deme]][[locus]].
landscape_tables <- function(landscape) {
  lapply(seq_len(nrow(landscape[[1]])), function(k) lapply(landscape, function(p) p[k, ]))
}

# One field. `landscape` is simulate_landscape()'s, one matrix a locus in
# the panel's order. Returns the hosts, each host's strains at sampling
# (genome ids), the genomes with their pedigree and labels, each strain's
# clone line, the logs and the parameters.
simulate_field <- function(hosts, landscape, r, depths = c(1L, 2L, 3L, 5L, 10L, 20L),
                           steps = 20L, dispersal = 2, bite_rate = 0.6, ...) {
  k <- dispersal_kernel(hosts, dispersal)
  out <- simulate_transmission(steps = steps, tables = landscape_tables(landscape), deme = hosts$deme,
                               r = r, depths = depths, bite_rate = bite_rate,
                               kernel = k$weight, distance = k$distance, ...)
  out$hosts <- hosts
  out$parameters <- c(list(steps = steps, dispersal = dispersal, bite_rate = bite_rate), list(...))
  out
}

# Every pair of strains in different hosts at sampling: the distance
# between their hosts, whether they are of one clone line, and their
# shared descent at each depth. `max_pairs` samples the pairs.
strain_pairs <- function(field, max_pairs = 2e5) {
  g <- field$genomes
  strain <- unlist(field$infections)
  host <- rep(seq_along(field$infections), lengths(field$infections))
  n <- length(strain)
  total <- n * (n - 1) / 2
  if (total > max_pairs) {
    i <- sample.int(n, max_pairs, replace = TRUE); j <- sample.int(n, max_pairs, replace = TRUE)
    keep <- i < j; i <- i[keep]; j <- j[keep]
  } else {
    ij <- utils::combn(n, 2); i <- ij[1, ]; j <- ij[2, ]
  }
  keep <- host[i] != host[j]
  i <- i[keep]; j <- j[keep]
  out <- data.frame(
    host_1 = host[i], host_2 = host[j], strain_1 = strain[i], strain_2 = strain[j],
    distance = sqrt((field$hosts$x[host[i]] - field$hosts$x[host[j]])^2 +
                      (field$hosts$y[host[i]] - field$hosts$y[host[j]])^2),
    clone = field$root[strain[i]] == field$root[strain[j]]
  )
  for (d in seq_along(field$depths)) {
    out[[paste0("descent_", field$depths[d])]] <-
      rowMeans(g$labels[[d]][strain[i], , drop = FALSE] == g$labels[[d]][strain[j], , drop = FALSE])
  }
  out
}
