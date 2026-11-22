# Stage 4 checks of the transmission simulator: the schemes sample
# infected hosts as they say, and the pair table's kinds of relative have
# the shared descent their pedigree gives. Under a minute.
#
#   Rscript data-raw/transmission_sim/check_sampling.R <lib> [planted error]
#
# <lib> holds moire (for the observation step). A planted error (must
# fail a check): `half_as_full` calls half siblings full.
a <- commandArgs(trailingOnly = TRUE)
suppressMessages(library(moire, lib.loc = a[1]))
plant <- if (length(a) >= 2) a[2] else "none"
source("data-raw/sampling_frame/stepping_stone.R")
for (f in c("meiosis.R", "transmission.R", "field.R", "sampling.R")) source(file.path("data-raw/transmission_sim", f))
if (plant == "half_as_full") {
  true_kind <- strain_kind
  strain_kind <- function(field, a, b) sub("half siblings", "full siblings", true_kind(field, a, b))
}
set.seed(4)
panel <- read_panel("data-raw/transmission_sim/panels/mad4hatter_d1.csv")
r <- recombination_fractions(panel)
loci <- nrow(panel)
side <- 6L; spacing <- 10
landscape <- simulate_landscape(side = side, size = 100L, num_loci = loci,
                                num_alleles = sample(4:12, loci, replace = TRUE), generations = 400L)
hosts <- make_hosts(1500L, side, spacing, villages = 16L)
field <- simulate_field(hosts, landscape, r, dispersal = 2, bite_rate = 0.6, cotransmission = 0.5)
failed <- 0L
check <- function(name, ok, detail) {
  cat(sprintf("%s  %s: %s\n", if (ok) "pass" else "FAIL", name, detail))
  if (!ok) failed <<- failed + 1L
}
infected <- which(lengths(field$infections) > 0)
cat(sprintf("%d hosts, %d infected, %d loci; planted error: %s\n", nrow(hosts), length(infected), loci, plant))

# The schemes.
facilities <- cbind(c(10, 40, 25), c(10, 15, 40))
schemes <- list(
  random = sample_field(field, "random", n = 300L),
  facility = sample_field(field, "facility", n = 300L, facilities = facilities),
  uneven = sample_field(field, "uneven", n = 300L, centre = c(25, 25), radius = 8),
  reactive = sample_field(field, "reactive", n = 600L, index = 80L, radius = 2)
)
for (s in names(schemes)) {
  x <- schemes[[s]]
  check(sprintf("%s: infected hosts, each once", s), all(x$id %in% infected) && !anyDuplicated(x$id) && nrow(x) <= 600L,
        sprintf("%d hosts", nrow(x)))
}
fac <- schemes$facility
nearest <- vapply(seq_len(nrow(fac)), function(i) which.min((facilities[, 1] - fac$x[i])^2 + (facilities[, 2] - fac$y[i])^2), integer(1))
check("facility: each host at its nearest facility, reported there", all(fac$facility == nearest) && all(fac$reported_x == facilities[nearest, 1]),
      paste(sprintf("%d", table(fac$facility)), collapse = ", "))
un <- schemes$uneven
inside <- function(x, y) (x - 25)^2 + (y - 25)^2 <= 64
dense <- sum(inside(hosts$x[infected], hosts$y[infected]))
check("uneven: half the sample from the dense area, or all of its infected hosts",
      sum(inside(un$x, un$y)) == min(150L, dense), sprintf("%d of %d sampled there (%d infected there)", sum(inside(un$x, un$y)), nrow(un), dense))

# The pair table, on the reactive sample (the richest in relatives).
started <- Sys.time()
pt <- pair_table(field, schemes$reactive)
seconds <- as.numeric(difftime(Sys.time(), started, units = "secs"))
cat(sprintf("pair table of %d pairs in %.1f seconds\n", nrow(pt), seconds))
kinds <- do.call(rbind, lapply(split(pt, pt$kind), function(x) data.frame(
  pairs = nrow(x), descent_1 = mean(x$descent_1), sd = stats::sd(x$descent_1), descent_2 = mean(x$descent_2),
  descent_20 = mean(x$descent_20), km = stats::median(x$distance))))
print(kinds, digits = 3)
expect <- c("clone" = 1, "parent and offspring" = 0.5, "full siblings" = 0.5, "half siblings" = 0.25, "unrelated" = 0)
for (k in intersect(names(expect), rownames(kinds))) {
  x <- pt$descent_1[pt$kind == k]
  if (k %in% c("clone", "unrelated")) {
    check(sprintf("%s: shared descent at depth 1", k), all(x == expect[[k]]), sprintf("%d pairs, all %g", length(x), expect[[k]]))
  } else if (length(x) >= 6) {
    # The largest over a host pair's strains, so at or a little above
    # the pedigree's value.
    z <- (mean(x) - expect[[k]]) / (stats::sd(x) / sqrt(length(x)))
    check(sprintf("%s: shared descent at depth 1", k), z > -3.5 && mean(x) < expect[[k]] + 0.08,
          sprintf("mean %.3f over %d pairs, %g by pedigree (z %.1f)", mean(x), length(x), expect[[k]], z))
  }
}
check("shared descent never falls with depth", all(pt$descent_2 >= pt$descent_1) && all(pt$descent_20 >= pt$descent_10),
      sprintf("%d pairs related at depth 20, %d at depth 1", sum(pt$descent_20 > 0), sum(pt$descent_1 > 0)))

# Observation: the sample through simulate_data().
sim <- observe_sample(field, schemes$reactive, landscape, epsilon_pos = 0.01, epsilon_neg = 0.05)
check("the observed sample holds the sampled hosts' strain counts", identical(as.integer(sim$sample_cois), lengths(sim$strain_ids)),
      sprintf("%d samples, mean COI %.2f, %d loci", length(sim$sample_ids), mean(sim$sample_cois), length(sim$loci)))
cat(sprintf("%d failed\n", failed))
quit(status = if (failed) 1L else 0L)
