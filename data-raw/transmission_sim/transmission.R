# The transmission step: stages 2 and 3 of the transmission simulator
# (design/specs/simulator.md). Sourced after meiosis.R.
#
# Hosts carry strains (genome ids). Each step every strain persists with
# chance `persistence`, and every host receives Poisson(`bite_rate`)
# infectious bites. A bite is an import with chance `import` (one genome
# drawn from the host's deme's table, related to nothing), or else takes
# a source host among the infected of the step before (never the bitten
# host), by `kernel` where given (a hosts x hosts matrix of weights, the
# bitten host's row) and evenly otherwise, and inoculates
# 1 + Poisson(`cotransmission`) products. Each product is the zygote of
# two of the source's strains drawn with replacement: the same strain
# twice gives that strain again (selfed, a clone), two different ones a
# meiotic product. So a source of one strain passes clones only, and a
# source of m strains selfs with chance 1 / m. A new genome mutates at
# each locus with chance `mutation`, to an allele drawn from its host's
# deme's table. A host holds one copy of a strain: a clone of one it
# already carries, or the same clone twice in a bite, adds nothing.
#
# Sampling is at the end of the last step. A depth's ancestors, the
# genomes present `depth` steps before that, get their labels at the end
# of their step (meiosis.R, relabel()).

# One allele a locus from `table` (a list of frequency vectors), for `n`
# genomes: an n x loci matrix.
draw_alleles <- function(n, table) {
  vapply(table, function(p) sample.int(length(p), n, replace = TRUE, prob = p), integer(n))
}

# One deme, sources drawn evenly: `table` its table.
simulate_deme <- function(hosts, steps, table, ...) {
  simulate_transmission(steps = steps, tables = list(table), deme = rep(1L, hosts), ...)
}

# `tables` is a list over demes of tables (each a list of frequency
# vectors, one a locus) and `deme` each host's deme. With `kernel`,
# `distance` (hosts x hosts) is logged for each bite with its expectation
# and variance under the kernel.
simulate_transmission <- function(steps, tables, deme, r, depths, bite_rate,
                                  kernel = NULL, distance = NULL,
                                  import = 0.05, cotransmission = 0.3, persistence = 0.5,
                                  mutation = 0.001, start_strains = 1, plant = "none") {
  hosts <- length(deme)
  loci <- length(tables[[1]])
  # One allele a locus for a genome in each of `at` (hosts), from their
  # demes' tables.
  draw_for <- function(at) {
    out <- matrix(0L, length(at), loci)
    for (k in unique(deme[at])) {
      rows <- which(deme[at] == k)
      out[rows, ] <- draw_alleles(length(rows), tables[[k]])
    }
    out
  }
  # Start: each host with Poisson(start_strains) unrelated strains.
  count <- stats::rpois(hosts, start_strains)
  g <- found_genomes(draw_for(rep(seq_len(hosts), count)), depths)
  infections <- split(seq_len(sum(count)), factor(rep(seq_len(hosts), count), seq_len(hosts)))
  infections <- unname(lapply(infections, as.integer))
  # A strain's clone line: the genome it is an unmutated copy of.
  root <- seq_len(sum(count))
  log <- list()
  flux <- list()
  bites_all <- list()
  for (step in seq_len(steps)) {
    before <- infections
    infected <- which(lengths(before) > 0)
    # Persistence, a strain at a time.
    kept <- if (plant == "persist_hosts") {
      lapply(before, function(s) if (stats::runif(1) < persistence) s else integer(0))
    } else {
      lapply(before, function(s) s[stats::runif(length(s)) < persistence])
    }
    bites <- stats::rpois(hosts, bite_rate)
    bitten <- rep(seq_len(hosts), bites)
    imported <- stats::runif(length(bitten)) < import | length(infected) < 2
    # The products, gathered for one append: each new genome's host, its
    # two parents (NA for an import) and whether it is a cross.
    host <- integer(0); first <- integer(0); second <- integer(0); source_coi <- integer(0)
    bite_log <- vector("list", length(bitten))
    for (b in seq_along(bitten)) {
      h <- bitten[b]
      if (imported[b]) {
        host <- c(host, h); first <- c(first, NA); second <- c(second, NA); source_coi <- c(source_coi, NA)
        next
      }
      others <- infected[infected != h]
      if (is.null(kernel) || plant == "kernel_even") {
        from <- others[sample.int(length(others), 1L)]
      } else {
        w <- kernel[h, others]
        from <- others[sample.int(length(others), 1L, prob = w)]
      }
      if (!is.null(kernel)) {
        w <- kernel[h, others] / sum(kernel[h, others]); d <- distance[h, others]
        bite_log[[b]] <- c(step = step, host = h, source = from, distance = distance[h, from],
                           expected = sum(w * d), variance = sum(w * d^2) - sum(w * d)^2)
      }
      src <- before[[from]]
      products <- 1L + stats::rpois(1, cotransmission)
      a <- src[sample.int(length(src), products, replace = TRUE)]
      b2 <- if (plant == "outcross_only" && length(src) > 1) {
        vapply(a, function(x) { o <- src[src != x]; o[sample.int(length(o), 1L)] }, integer(1))
      } else {
        src[sample.int(length(src), products, replace = TRUE)]
      }
      # The same clone twice in a bite is one strain.
      selfed <- a == b2
      keep <- !(selfed & duplicated(paste(a, b2)))
      host <- c(host, rep(h, sum(keep))); first <- c(first, a[keep]); second <- c(second, b2[keep])
      source_coi <- c(source_coi, rep(length(src), sum(keep)))
    }
    n_new <- length(host)
    new_ids <- integer(0)
    if (n_new) {
      is_import <- is.na(first)
      base <- nrow(g$alleles)
      # Imports first, then the products of parents, in one append each.
      if (any(is_import)) {
        at <- host[is_import]
        if (plant == "import_deme") at <- sample(seq_len(hosts), length(at), replace = TRUE)
        g <- import_genomes(g, draw_for(at), step)
      }
      kids <- which(!is_import)
      if (length(kids)) {
        cross <- first[kids] != second[kids]
        origin <- matrix(FALSE, length(kids), loci)
        if (any(cross)) origin[cross, ] <- meiotic_origins(sum(cross), r)
        g <- append_genomes(g, first[kids], second[kids], origin, step)
      }
      new_ids <- integer(n_new)
      new_ids[is_import] <- base + seq_len(sum(is_import))
      new_ids[kids] <- base + sum(is_import) + seq_along(kids)
      root[new_ids] <- new_ids
      clone <- !is_import & first == second
      root[new_ids[clone]] <- root[first[clone]]
      # Mutation: an allele from the table, and the clone line ends.
      hit <- which(matrix(stats::runif(n_new * loci) < mutation, n_new, loci), arr.ind = TRUE)
      if (plant == "import_labels" && any(is_import)) {
        for (d in seq_along(g$labels)) g$labels[[d]][new_ids[is_import], ] <- g$labels[[d]][rep(1L, sum(is_import)), ]
      }
      if (nrow(hit)) {
        for (k in seq_len(nrow(hit))) {
          p <- tables[[deme[host[hit[k, 1]]]]][[hit[k, 2]]]
          g$alleles[new_ids[hit[k, 1]], hit[k, 2]] <- sample.int(length(p), 1L, prob = p)
        }
        root[new_ids[unique(hit[, 1])]] <- new_ids[unique(hit[, 1])]
      }
      log[[step]] <- data.frame(step = step, id = new_ids, host = host,
                                kind = ifelse(is_import, "import", ifelse(clone, "clone", "cross")),
                                source_coi = source_coi)
    }
    # A host takes a new strain unless it holds that clone line already.
    infections <- kept
    added <- 0L
    for (k in seq_len(n_new)) {
      h <- host[k]
      if (!root[new_ids[k]] %in% root[infections[[h]]]) {
        infections[[h]] <- c(infections[[h]], new_ids[k])
        added <- added + 1L
      }
    }
    bites_all[[step]] <- do.call(rbind, bite_log)
    flux[[step]] <- data.frame(step = step, before = sum(lengths(before)), kept = sum(lengths(kept)),
                               added = added, after = sum(lengths(infections)))
    relabel_at <- if (plant == "relabel_late") steps - depths + 1L else steps - depths
    for (d in seq_along(depths)) {
      if (step == relabel_at[d]) g <- relabel(g, d, unlist(infections))
    }
  }
  list(genomes = g, infections = infections, root = root, log = do.call(rbind, log),
       flux = do.call(rbind, flux), bites = as.data.frame(do.call(rbind, bites_all)),
       steps = steps, depths = depths)
}
