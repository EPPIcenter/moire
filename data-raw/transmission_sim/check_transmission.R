# Stage 2 checks of the transmission simulator (design/specs/simulator.md,
# checks 3 to 5 in one deme): the bookkeeping of a step, selfing against
# the sources' strain counts, and shared descent from the labels against
# the pedigree after 20 steps. Seconds.
#
#   Rscript data-raw/transmission_sim/check_transmission.R [planted error]
#
# A planted error (each must fail a check): `persist_hosts` keeps or
# clears a host's strains together; `outcross_only` never selfs in a host
# of several strains; `relabel_late` gives a depth's ancestors their
# labels a step late; `import_labels` gives imports another genome's
# labels.
source("data-raw/transmission_sim/meiosis.R")
source("data-raw/transmission_sim/transmission.R")
plant <- commandArgs(trailingOnly = TRUE)
plant <- if (length(plant)) plant[1] else "none"
set.seed(2)
panel <- read_panel("data-raw/transmission_sim/panels/mad4hatter_d1.csv")
r <- recombination_fractions(panel)
loci <- nrow(panel)
table <- lapply(seq_len(loci), function(l) { x <- stats::rgamma(8, 1); x / sum(x) })
depths <- c(1L, 2L, 3L, 5L, 10L, 20L)
persistence <- 0.5; import <- 0.05
started <- Sys.time()
sim <- simulate_deme(hosts = 400L, steps = 20L, table = table, r = r, depths = depths,
                     bite_rate = 0.8, import = import, cotransmission = 0.3,
                     persistence = persistence, plant = plant)
seconds <- as.numeric(difftime(Sys.time(), started, units = "secs"))
g <- sim$genomes
failed <- 0L
check <- function(name, ok, detail) {
  cat(sprintf("%s  %s: %s\n", if (ok) "pass" else "FAIL", name, detail))
  if (!ok) failed <<- failed + 1L
}
coi <- lengths(sim$infections)
cat(sprintf("400 hosts, 20 steps, %d genomes in %.1f seconds; planted error: %s\n", nrow(g$alleles), seconds, plant))
cat(sprintf("at sampling: %d infected hosts, mean COI %.2f among them (%s)\n", sum(coi > 0), mean(coi[coi > 0]),
            paste(sprintf("%d: %d", as.integer(names(table(coi))), as.vector(table(coi))), collapse = ", ")))

# Bookkeeping: strains after a step are those kept and those added.
f <- sim$flux
check("strains after a step are the kept and the added", all(f$after == f$kept + f$added),
      sprintf("%d steps", nrow(f)))
# Persistence a strain at a time: the kept share, and hosts that keep
# some strains and lose others.
kept_share <- sum(f$kept) / sum(f$before)
z <- (kept_share - persistence) / sqrt(persistence * (1 - persistence) / sum(f$before))
check("strains persist at the persistence chance", abs(z) < 4, sprintf("%.4f kept of %d (z %.1f)", kept_share, sum(f$before), z))
# Over-dispersion of the kept count shows strains kept by the host.
per_step <- (f$kept - persistence * f$before) / sqrt(persistence * (1 - persistence) * f$before)
check("the kept count's spread is binomial", stats::var(per_step) < 2.2,
      sprintf("variance of the steps' z %.2f (1 expected)", stats::var(per_step)))
# Imports among bites' first products, and selfing against 1 / source COI.
log <- sim$log
bites_import <- mean(log$kind == "import")
kids <- log[log$kind != "import", ]
expected_selfed <- mean(1 / kids$source_coi)
se <- sqrt(mean((1 / kids$source_coi) * (1 - 1 / kids$source_coi)) / nrow(kids))
# Products kept after one copy a clone a bite: the expectation is for
# products, so compare where a bite gave one product only or a cross.
z <- (mean(kids$kind == "clone") - expected_selfed) / se
check("selfed share is the mean of 1 / the source's strains", abs(z) < 4.5,
      sprintf("%.4f selfed of %d products, %.4f expected (z %.1f)", mean(kids$kind == "clone"), nrow(kids), expected_selfed, z))
check("a source of one strain passes clones only", all(kids$kind[kids$source_coi == 1] == "clone"),
      sprintf("%d products of single-strain sources", sum(kids$source_coi == 1)))

# Shared descent from the labels against the pedigree, on the strains at
# sampling.
final <- unlist(sim$infections)
pair <- utils::combn(final, 2)
pair <- pair[, sample.int(ncol(pair), min(ncol(pair), 4000L))]
worst <- 0
means <- numeric(length(depths))
previous <- rep(0, ncol(pair)); monotone <- TRUE
for (d in seq_along(depths)) {
  from_labels <- rowMeans(g$labels[[d]][pair[1, ], , drop = FALSE] == g$labels[[d]][pair[2, ], , drop = FALSE])
  if (d <= 4) {
    sub <- seq_len(min(600L, ncol(pair)))
    from_pedigree <- vapply(sub, function(k) pedigree_descent(g, pair[1, k], pair[2, k], sim$steps - depths[d]), numeric(1))
    worst <- max(worst, abs(from_labels[sub] - from_pedigree))
  }
  monotone <- monotone && all(from_labels >= previous)
  previous <- from_labels; means[d] <- mean(from_labels)
}
check("shared descent from labels equals the pedigree's", worst == 0,
      sprintf("largest difference %.3g over 600 pairs at depths 1, 2, 3 and 5", worst))
check("shared descent never falls with depth", monotone,
      sprintf("means %s at depths %s", paste(sprintf("%.4f", means), collapse = ", "), paste(depths, collapse = ", ")))
# An import of the last step, which has no descendants yet, is related
# to nothing at any depth.
imports <- intersect(final, log$id[log$kind == "import" & log$step == sim$steps])
if (length(imports)) {
  share <- vapply(imports, function(i) {
    others <- setdiff(final, i)
    max(vapply(seq_along(depths), function(d) max(colMeans(t(g$labels[[d]][others, , drop = FALSE]) == g$labels[[d]][i, ])), numeric(1)))
  }, numeric(1))
  check("the last step's imports share descent with nothing", all(share == 0),
        sprintf("%d imports, largest share %.3g", length(imports), max(share)))
}
# Kinds of relative at sampling, from the pedigree: strains of one clone
# line, and full siblings (two crosses of the same two parents).
same_line <- sim$root[pair[1, ]] == sim$root[pair[2, ]]
d1 <- rowMeans(g$labels[[1]][pair[1, ], , drop = FALSE] == g$labels[[1]][pair[2, ], , drop = FALSE])
parents <- function(i) apply(g$parents[i, , drop = FALSE], 1, function(x) paste(sort(x), collapse = "-"))
full_sib <- !same_line & g$parents[pair[1, ], 1] != g$parents[pair[1, ], 2] &
  !is.na(g$parents[pair[1, ], 1]) & parents(pair[1, ]) == parents(pair[2, ]) &
  g$born[pair[1, ]] == sim$steps & g$born[pair[2, ]] == sim$steps
full_sib[is.na(full_sib)] <- FALSE
cat(sprintf("pairs of strains at sampling (of %d): %d of one clone line, %d full siblings born in the last step (shared descent at depth 1: %.3f)\n",
            ncol(pair), sum(same_line), sum(full_sib), if (any(full_sib)) mean(d1[full_sib]) else NA))
cat(sprintf("%d failed\n", failed))
quit(status = if (failed) 1L else 0L)
