# Stage 1 checks of the transmission simulator (design/specs/simulator.md,
# checks 1 to 3): meiosis against the map, clones, and shared descent
# from the labels against the same traced through the pedigree. Seconds.
#
#   Rscript data-raw/transmission_sim/check_meiosis.R [planted error]
#
# A planted error (each must fail a check): `morgans` reads the map's rate
# as kilobases a morgan; `chromosomes` carries the parent across
# chromosomes; `clone_labels` gives a clone labels of its own;
# `label_parent` takes labels from the other parent than the alleles'.
source("data-raw/transmission_sim/meiosis.R")
plant <- commandArgs(trailingOnly = TRUE)
plant <- if (length(plant)) plant[1] else "none"
set.seed(1)
panel <- read_panel("data-raw/transmission_sim/panels/mad4hatter_d1.csv")
r <- recombination_fractions(panel)
used <- r
if (plant == "morgans") used <- recombination_fractions(panel, kb_per_cm = 13.5 * 100)
if (plant == "chromosomes") used[r == 0.5] <- 0
if (plant == "clone_labels") {
  clone_genomes <- function(g, a, n, step) {
    g <- append_genomes(g, rep(a, n), rep(a, n), matrix(FALSE, n, ncol(g$alleles)), step)
    relabel(g, 1L, nrow(g$alleles) - n + seq_len(n))
  }
}
if (plant == "label_parent") {
  append_alleles <- append_genomes
  append_genomes <- function(g, first, second, origin, step) {
    out <- append_alleles(g, first, second, origin, step)
    wrong <- append_alleles(g, second, first, origin, step)
    out$labels <- wrong$labels
    out
  }
}
failed <- 0L
check <- function(name, ok, detail) {
  cat(sprintf("%s  %s: %s\n", if (ok) "pass" else "FAIL", name, detail))
  if (!ok) failed <<- failed + 1L
}
loci <- nrow(panel)
cat(sprintf("%d loci on %d chromosomes; planted error: %s\n", loci, length(unique(panel$chromosome)), plant))

# 1. Meiosis against the map.
n <- 20000L
origin <- meiotic_origins(n, used)
within <- r < 0.5
changes <- rowSums(origin[, -1, drop = FALSE] != origin[, -loci, drop = FALSE] & rep(within[-1], each = n))
expected <- sum(r[within])
z <- (mean(changes) - expected) / sqrt(sum(r[within] * (1 - r[within])) / n)
check("changes of parent within chromosomes", abs(z) < 4,
      sprintf("%.3f a product, %.3f expected (z %.1f)", mean(changes), expected, z))
# Two loci of one chromosome come from one parent with chance
# (1 + exp(-2 d)) / 2 at d morgans apart; of two chromosomes, a half.
pairs <- utils::combn(loci, 2)
pairs <- pairs[, sample.int(ncol(pairs), 3000L)]
same_chromosome <- panel$chromosome[pairs[1, ]] == panel$chromosome[pairs[2, ]]
morgans <- abs(panel$position[pairs[1, ]] - panel$position[pairs[2, ]]) / (13.5 * 1e5)
chance <- ifelse(same_chromosome, (1 + exp(-2 * morgans)) / 2, 0.5)
together <- colMeans(origin[, pairs[1, ]] == origin[, pairs[2, ]])
zs <- (together - chance) / sqrt(pmax(chance * (1 - chance), 1e-12) / n)
exact <- chance > 1 - 1e-9
check("two loci from one parent, by map distance", max(abs(zs[!exact])) < 4.5 && all(together[exact] == 1),
      sprintf("largest |z| %.1f over %d pairs (%d on one chromosome)", max(abs(zs[!exact])), ncol(pairs), sum(same_chromosome)))
check("each parent at half the loci", abs(mean(origin) - 0.5) < 4 * 0.5 / sqrt(n * 14),
      sprintf("second parent at %.4f", mean(origin)))

# 2 and 3. Clones, siblings, and labels against the pedigree, on a
# pedigree of four steps: founders at step 0, then each step every genome
# is a cross of two of the step before or a clone of one. Depth 1 counts
# from step 3 and depth 2 from step 2 (sampling at step 4).
depths <- c(1L, 2L, 4L)
alleles <- matrix(sample.int(8L, 12L * loci, replace = TRUE), 12L, loci)
g <- found_genomes(alleles, depths)
ids <- seq_len(12L)
for (step in 1:4) {
  new <- integer(0)
  for (k in 1:12) {
    before <- nrow(g$alleles)
    if (stats::runif(1) < 0.3) {
      g <- clone_genomes(g, sample(ids, 1L), 1L, step)
    } else {
      p <- sample(ids, 2L)
      g <- cross_genomes(g, p[1], p[2], 2L, used, step)
    }
    new <- c(new, (before + 1L):nrow(g$alleles))
  }
  ids <- new
  # A depth's ancestors get their labels at the step it counts from.
  for (d in seq_along(depths)) if (step == 4L - depths[d]) g <- relabel(g, d, ids)
}
final <- ids
pair <- utils::combn(final, 2)
worst <- 0
for (d in 1:2) {
  from_labels <- apply(pair, 2, function(q) shared_descent(g, q[1], q[2], d))
  from_pedigree <- apply(pair, 2, function(q) pedigree_descent(g, q[1], q[2], 4L - depths[d]))
  worst <- max(worst, abs(from_labels - from_pedigree))
}
check("shared descent from labels equals the pedigree's", worst == 0,
      sprintf("largest difference %.3g over %d pairs at depths 1 and 2", worst, ncol(pair)))
d1 <- apply(pair, 2, function(q) shared_descent(g, q[1], q[2], 1L))
d2 <- apply(pair, 2, function(q) shared_descent(g, q[1], q[2], 2L))
d4 <- apply(pair, 2, function(q) shared_descent(g, q[1], q[2], 3L))
check("shared descent never falls with depth", all(d2 >= d1) && all(d4 >= d2),
      sprintf("means %.3f, %.3f, %.3f at depths 1, 2, 4", mean(d1), mean(d2), mean(d4)))
# Full siblings and clones at depth 1, on fresh crosses.
h <- found_genomes(matrix(sample.int(8L, 2L * loci, replace = TRUE), 2L, loci), 1L)
h <- cross_genomes(h, 1L, 2L, 2000L, used, 1L)
h <- clone_genomes(h, 3L, 3L, 1L)
sibs <- vapply(seq(3L, 2001L, by = 2L), function(i) shared_descent(h, i, i + 1L, 1L), numeric(1))
z <- (mean(sibs) - 0.5) / (stats::sd(sibs) / sqrt(length(sibs)))
check("full siblings share a half", abs(z) < 4, sprintf("mean %.4f over %d pairs (z %.1f), sd %.3f", mean(sibs), length(sibs), z, stats::sd(sibs)))
check("clones share all", all(vapply(2003:2005, function(i) shared_descent(h, 3L, i, 1L), numeric(1)) == 1) &&
        identical(h$alleles[3, ], h$alleles[2005, ]), "three copies of one genome")
cat(sprintf("%d failed\n", failed))
quit(status = if (failed) 1L else 0L)
