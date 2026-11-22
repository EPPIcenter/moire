# Stage 3 checks of the transmission simulator (design/specs/simulator.md,
# checks 6 and 7): a small field on a lattice, the sources against the
# dispersal kernel, imports against their deme's table, and shared
# descent against distance. Under a minute.
#
#   Rscript data-raw/transmission_sim/check_field.R [planted error]
#
# A planted error (each must fail a check): `kernel_even` draws sources
# evenly; `import_deme` draws an import from another host's deme's table;
# `relabel_late` as in check_transmission.R.
source("data-raw/sampling_frame/stepping_stone.R")
source("data-raw/transmission_sim/meiosis.R")
source("data-raw/transmission_sim/transmission.R")
source("data-raw/transmission_sim/field.R")
plant <- commandArgs(trailingOnly = TRUE)
plant <- if (length(plant)) plant[1] else "none"
set.seed(3)
panel <- read_panel("data-raw/transmission_sim/panels/mad4hatter_d1.csv")
panel <- panel[sort(sample.int(nrow(panel), 60L)), ]
r <- recombination_fractions(panel)
loci <- nrow(panel)
side <- 6L; spacing <- 10
started <- Sys.time()
landscape <- simulate_landscape(side = side, size = 100L, migration = 0.05, mutation = 1e-3,
                                num_loci = loci, num_alleles = sample(4:12, loci, replace = TRUE),
                                generations = 600L)
lattice_seconds <- as.numeric(difftime(Sys.time(), started, units = "secs"))
hosts <- make_hosts(800L, side, spacing, villages = 16L)
started <- Sys.time()
field <- simulate_field(hosts, landscape, r, dispersal = 2, bite_rate = 0.6, plant = plant)
seconds <- as.numeric(difftime(Sys.time(), started, units = "secs"))
g <- field$genomes
failed <- 0L
check <- function(name, ok, detail) {
  cat(sprintf("%s  %s: %s\n", if (ok) "pass" else "FAIL", name, detail))
  if (!ok) failed <<- failed + 1L
}
coi <- lengths(field$infections)
cat(sprintf("%d hosts in %d households and %d villages on a %d x %d lattice, %d loci; lattice %.0f s, field %.1f s, %d genomes; planted error: %s\n",
            nrow(hosts), max(hosts$household), max(hosts$village), side, side, loci, lattice_seconds, seconds, nrow(g$alleles), plant))
cat(sprintf("at sampling: %d infected hosts, mean COI %.2f among them\n", sum(coi > 0), mean(coi[coi > 0])))

f <- field$flux
check("strains after a step are the kept and the added", all(f$after == f$kept + f$added), sprintf("%d steps", nrow(f)))

# Sources against the kernel: each bite's distance less its expectation
# given the infected hosts, in units of its standard deviation.
b <- field$bites
z <- sum(b$distance - b$expected) / sqrt(sum(b$variance))
check("sources follow the dispersal kernel", abs(z) < 4,
      sprintf("mean distance %.2f km over %d bites, %.2f expected (z %.1f)", mean(b$distance), nrow(b), mean(b$expected), z))

# Imports against their deme's table: an import's log likelihood under
# its own deme's table less that under another deme's has a known mean
# and variance when it is a draw from its own.
tables <- landscape_tables(landscape)
log <- field$log
imports <- log[log$kind == "import", ]
floor_log <- function(p) log(pmax(p, 1e-6))
gain <- expected <- variance <- numeric(nrow(imports))
for (i in seq_len(nrow(imports))) {
  k <- hosts$deme[imports$host[i]]
  j <- sample(setdiff(seq_len(side * side), k), 1L)
  a <- g$alleles[imports$id[i], ]
  for (l in seq_len(loci)) {
    pk <- tables[[k]][[l]]; step <- floor_log(pk) - floor_log(tables[[j]][[l]])
    gain[i] <- gain[i] + step[a[l]]
    expected[i] <- expected[i] + sum(pk * step)
    variance[i] <- variance[i] + sum(pk * step^2) - sum(pk * step)^2
  }
}
z <- sum(gain - expected) / sqrt(sum(variance))
check("imports are draws from their deme's table", abs(z) < 4,
      sprintf("log likelihood %.1f higher under their own deme's than another's over %d imports, %.1f expected (z %.1f)",
              mean(gain), length(gain), mean(expected), z))

# Labels against the pedigree.
final <- unlist(field$infections)
pair <- utils::combn(final, 2)
pair <- pair[, sample.int(ncol(pair), 400L)]
worst <- 0
for (d in 1:4) {
  from_labels <- rowMeans(g$labels[[d]][pair[1, ], , drop = FALSE] == g$labels[[d]][pair[2, ], , drop = FALSE])
  from_pedigree <- vapply(seq_len(ncol(pair)), function(k) pedigree_descent(g, pair[1, k], pair[2, k], field$steps - field$depths[d]), numeric(1))
  worst <- max(worst, abs(from_labels - from_pedigree))
}
check("shared descent from labels equals the pedigree's", worst == 0, sprintf("largest difference %.3g over 400 pairs at depths 1, 2, 3 and 5", worst))

# Shared descent against distance.
pairs <- strain_pairs(field)
pairs$band <- cut(pairs$distance, c(-Inf, 1, 5, 15, Inf), labels = c("under 1 km", "1 to 5", "5 to 15", "over 15"))
by_band <- do.call(rbind, lapply(split(pairs, pairs$band), function(x) data.frame(
  pairs = nrow(x), clones = mean(x$clone), related_1 = mean(x$descent_1 > 0.25), descent_5 = mean(x$descent_5),
  descent_20 = mean(x$descent_20))))
cat("pairs of strains in different hosts, by the distance between the hosts (share of one clone line, share over 0.25 at depth 1, mean shared descent at depths 5 and 20):\n")
print(by_band, digits = 3)
check("shared descent falls with distance", all(diff(by_band$descent_20) < 0) && by_band$clones[1] > 5 * by_band$clones[4],
      sprintf("depth 20: %s", paste(sprintf("%.4f", by_band$descent_20), collapse = " > ")))
cat(sprintf("%d failed\n", failed))
quit(status = if (failed) 1L else 0L)
