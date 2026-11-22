# Genomes, meiosis with a linkage map, and shared descent carried as
# labels: stage 1 of the transmission simulator
# (design/specs/simulator.md). Sourced by the later stages and by
# check_meiosis.R.
#
# A set of genomes is a list: `alleles`, a genomes x loci integer matrix;
# `born`, the step each genome arose; `parents`, a genomes x 2 matrix of
# genome ids (NA, NA for a genome with no parent here; the same id twice
# for a clone); `origin`, a genomes x loci logical matrix, TRUE where the
# locus came from the second parent (NA without parents); and `labels`, a
# list with one genomes x loci integer matrix per depth. Two genomes
# share descent at a depth at the loci where that depth's labels match.

# A panel's loci: chromosome and position (the target's midpoint), in
# map order. `path` is a csv with chromosome, start and end.
read_panel <- function(path) {
  x <- utils::read.csv(path, stringsAsFactors = FALSE)
  x$position <- (x$start + x$end) / 2
  x <- x[order(x$chromosome, x$position), ]
  rownames(x) <- NULL
  x
}

# The chance of a recombination between each locus and the one before it,
# by Haldane's map function at `kb_per_cm` kilobases a centimorgan; a
# half for a chromosome's first locus, which starts afresh.
# 13.5 kb/cM is the figure quoted for P. falciparum from Miles et al.
# (2016, doi:10.1101/gr.203711.115); check it against the paper before a
# result depends on it.
recombination_fractions <- function(panel, kb_per_cm = 13.5) {
  first <- c(TRUE, diff(panel$chromosome) != 0)
  morgans <- c(0, diff(panel$position)) / (kb_per_cm * 1e3 * 100)
  ifelse(first, 0.5, (1 - exp(-2 * morgans)) / 2)
}

# The parent each locus of `n` meiotic products comes from: an n x loci
# logical matrix, TRUE for the second parent. A product changes parent
# between adjacent loci with chance `r`; no interference.
meiotic_origins <- function(n, r) {
  loci <- length(r)
  change <- matrix(stats::runif(n * loci) < rep(r, each = n), n, loci)
  origin <- change
  if (loci > 1) {
    for (l in 2:loci) origin[, l] <- xor(origin[, l - 1], change[, l])
  }
  origin
}

# Genomes with no parents here, each with labels of its own at every
# depth. `alleles` is a genomes x loci matrix.
found_genomes <- function(alleles, depths, step = 0L) {
  n <- nrow(alleles)
  g <- list(
    alleles = alleles, born = rep(as.integer(step), n),
    parents = matrix(NA_integer_, n, 2), origin = matrix(NA, n, ncol(alleles)),
    labels = stats::setNames(vector("list", length(depths)), depths), next_label = 0L
  )
  for (d in seq_along(depths)) {
    g$labels[[d]] <- matrix(0L, n, ncol(alleles))
    g <- relabel(g, d, seq_len(n))
  }
  g
}

# Give `ids` labels of their own in depth `d`'s array: they are the
# ancestors that depth counts from.
relabel <- function(g, d, ids) {
  loci <- ncol(g$alleles)
  g$labels[[d]][ids, ] <- matrix(g$next_label + seq_len(length(ids) * loci), length(ids), loci)
  g$next_label <- g$next_label + length(ids) * loci
  g
}

# Append genomes whose loci come from `first` or `second` (genome ids, one
# per new genome) as `origin` says (new genomes x loci, TRUE the second),
# alleles and every depth's labels alike. Returns the set; the new ids
# are its last rows.
append_genomes <- function(g, first, second, origin, step) {
  take <- function(m) {
    out <- m[first, , drop = FALSE]
    out[origin] <- m[second, , drop = FALSE][origin]
    out
  }
  g$alleles <- rbind(g$alleles, take(g$alleles))
  for (d in seq_along(g$labels)) g$labels[[d]] <- rbind(g$labels[[d]], take(g$labels[[d]]))
  g$born <- c(g$born, rep(as.integer(step), length(first)))
  g$parents <- rbind(g$parents, cbind(first, second))
  g$origin <- rbind(g$origin, origin)
  g
}

# Append genomes with no parents here (imports), each with labels of its
# own at every depth: related to nothing. `alleles` is new genomes x loci.
import_genomes <- function(g, alleles, step) {
  n <- nrow(alleles)
  ids <- nrow(g$alleles) + seq_len(n)
  g$alleles <- rbind(g$alleles, alleles)
  for (d in seq_along(g$labels)) g$labels[[d]] <- rbind(g$labels[[d]], matrix(0L, n, ncol(alleles)))
  g$born <- c(g$born, rep(as.integer(step), n))
  g$parents <- rbind(g$parents, matrix(NA_integer_, n, 2))
  g$origin <- rbind(g$origin, matrix(NA, n, ncol(alleles)))
  for (d in seq_along(g$labels)) g <- relabel(g, d, ids)
  g
}

# `n` meiotic products of the cross of genomes `a` and `b`.
cross_genomes <- function(g, a, b, n, r, step) {
  append_genomes(g, rep(a, n), rep(b, n), meiotic_origins(n, r), step)
}

# `n` copies of genome `a`: a selfed transmission's products.
clone_genomes <- function(g, a, n, step) {
  append_genomes(g, rep(a, n), rep(a, n), matrix(FALSE, n, ncol(g$alleles)), step)
}

# The share of loci at which genomes i and j share descent at depth d.
shared_descent <- function(g, i, j, d) {
  mean(g$labels[[d]][i, ] == g$labels[[d]][j, ])
}

# The same from the pedigree, for checking: each locus of a genome traced
# back through its parents to the genome that carried it at step `time`.
ancestor_at <- function(g, id, time) {
  loci <- ncol(g$alleles)
  at <- rep(id, loci)
  repeat {
    late <- which(g$born[at] > time & !is.na(g$parents[at, 1]))
    if (!length(late)) break
    from_second <- g$origin[cbind(at[late], late)]
    at[late] <- ifelse(from_second, g$parents[at[late], 2], g$parents[at[late], 1])
  }
  at
}

pedigree_descent <- function(g, i, j, time) {
  mean(ancestor_at(g, i, time) == ancestor_at(g, j, time))
}
