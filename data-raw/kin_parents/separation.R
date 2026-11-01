# Does the parent founder law (parent_law.R) separate kin from background
# drift? On the stepping-stone landscapes of data-raw/sampling_frame/,
# groups of known founders are drawn as kin (full sibships, an inbred
# lineage, half-sibships) or as background (unrelated strains from one
# deme, from a deme and its four neighbours, or from anywhere), and each
# group is scored against the members being unrelated: the log likelihood
# ratio per member under M = 2 and M = 3 parents, and under the current
# urn (ADR-0016) at F = 0.2 and 0.4. Founders are taken as known, without
# observation error, so this bounds what a fit can separate. Tables are
# the landscape's mean (a K = 1 fit's view) or the group's deme table (a
# known site's), the latter only for groups drawn from that deme. Run from the package root:
#
#   Rscript data-raw/kin_parents/separation.R <landscape dir> <out.rds> [groups per cell]
#
# <landscape dir> holds landscape_r1.rds to landscape_r3.rds
# (data-raw/sampling_frame/planted_kin.R simulate writes them).

a <- commandArgs(trailingOnly = TRUE)
dir <- a[1]
out <- a[2]
per_cell <- if (length(a) >= 3) as.integer(a[3]) else 20L
source("data-raw/kin_parents/parent_law.R")
source("data-raw/sampling_frame/stepping_stone.R")

side <- 10L
eta <- 0.02
sizes <- c(2L, 4L, 8L, 16L, 32L)
kinds <- c("sibship", "inbred", "half_sibship", "background_deme",
           "background_area", "background_far")

neighbours <- function(d) {
  r <- (d - 1) %/% side
  c <- (d - 1) %% side
  c(if (r > 0) d - side, if (r < side - 1) d + side,
    if (c > 0) d - 1, if (c < side - 1) d + 1)
}

draw_strain <- function(landscape, deme) {
  vapply(landscape, function(p) sample.int(ncol(p), 1L, prob = p[deme, ]),
         integer(1))
}

# One offspring of two parent strains: each locus from either, at random.
cross <- function(a, b) ifelse(stats::runif(length(a)) < 0.5, a, b)

# Founders (loci x n) of a group of `kind` centred on `deme`.
draw_group <- function(landscape, kind, n, deme) {
  switch(kind,
    sibship = {
      pa <- draw_strain(landscape, deme); pb <- draw_strain(landscape, deme)
      sapply(seq_len(n), function(i) cross(pa, pb))
    },
    # Two founders, then ten generations of random mating within a
    # lineage of 40: low transmission, every cross between relatives.
    inbred = {
      pa <- draw_strain(landscape, deme); pb <- draw_strain(landscape, deme)
      gen <- sapply(1:40, function(i) cross(pa, pb))
      for (g in 1:10) {
        gen <- sapply(1:40, function(i) {
          two <- sample.int(40, 2L)
          cross(gen[, two[1]], gen[, two[2]])
        })
      }
      gen[, sample.int(40, n), drop = FALSE]
    },
    half_sibship = {
      pa <- draw_strain(landscape, deme); pb <- draw_strain(landscape, deme)
      pc <- draw_strain(landscape, deme)
      sapply(seq_len(n), function(i) if (i %% 2) cross(pa, pb) else cross(pa, pc))
    },
    background_deme = sapply(seq_len(n), function(i) draw_strain(landscape, deme)),
    background_area = {
      area <- c(deme, neighbours(deme))
      sapply(seq_len(n), function(i) draw_strain(landscape, area[sample.int(length(area), 1L)]))
    },
    background_far = sapply(seq_len(n), function(i) {
      draw_strain(landscape, sample.int(side * side, 1L))
    })
  )
}

rows <- list()
for (rep in 1:3) {
  landscape <- readRDS(file.path(dir, sprintf("landscape_r%d.rds", rep)))
  pooled <- lapply(landscape, colMeans)
  set.seed(500L + rep)
  for (kind in kinds) for (n in sizes) for (i in seq_len(per_cell)) {
    deme <- sample.int(side * side, 1L)
    f <- matrix(draw_group(landscape, kind, n, deme), nrow = length(landscape))
    # A deme's table can lack alleles of groups drawn beyond it.
    tables <- if (kind %in% c("background_area", "background_far")) "pooled" else c("pooled", "site")
    for (table in tables) {
      tabs <- if (table == "pooled") pooled else lapply(landscape, function(p) p[deme, ])
      null <- unrelated_loglik(f, tabs)
      rows[[length(rows) + 1L]] <- data.frame(
        rep = rep, kind = kind, n = n, table = table,
        parents_2 = (parent_loglik(f, tabs, 2, eta) - null) / n,
        parents_3 = (parent_loglik(f, tabs, 3, eta) - null) / n,
        urn_0.2 = (urn_loglik(f, tabs, 0.2) - null) / n,
        urn_0.4 = (urn_loglik(f, tabs, 0.4) - null) / n,
        alleles = mean(apply(f, 1, function(x) length(unique(x))))
      )
    }
  }
}
rows <- do.call(rbind, rows)
saveRDS(rows, out)

cat("Median log likelihood ratio per member against unrelated (positive",
    "favours the group), and mean distinct alleles per locus\n")
for (table in c("pooled", "site")) {
  cat("\nTable:", table, "\n")
  r <- rows[rows$table == table, ]
  med <- stats::aggregate(cbind(parents_2, parents_3, urn_0.2, urn_0.4, alleles) ~ kind + n,
                          data = r, FUN = stats::median)
  med <- med[order(match(med$kind, kinds), med$n), ]
  print(med, digits = 2, row.names = FALSE)
}
cat("\nShare of groups favoured (ratio > 0), pooled table\n")
r <- rows[rows$table == "pooled", ]
fav <- stats::aggregate(cbind(parents_2 > 0, parents_3 > 0, urn_0.2 > 0, urn_0.4 > 0) ~ kind + n,
                        data = r, FUN = mean)
names(fav)[3:6] <- c("parents_2", "parents_3", "urn_0.2", "urn_0.4")
print(fav[order(match(fav$kind, kinds), fav$n), ], digits = 2, row.names = FALSE)
