# One planted kin set's state over a fit's draws: whether it is formed
# (two or more of its hosts in one related group, or all in one clone),
# how often it switches, and its sites' tables on its alleles (centred
# log(p / anc), family alleles present in at least half its members), for
# a fresh field fit (floor p2b100000os1f) and one started from the planted
# kin (p2b100000os1fk). ADR-0017 step 4, 2026-11-09.
#
#   Rscript data-raw/site_field/kin_table_states.R <lib> <dir> <rep>_<frame> <set>
#
# e.g. ... /tmp/sf/kstart r2_even 6. <dir> holds planted_kin.R's data
# sets and both fits.

a <- commandArgs(TRUE)
suppressMessages(library(moire, lib.loc = a[1]))
d <- a[2]; key <- a[3]; set <- as.integer(a[4])
sim <- readRDS(sprintf("%s/kin_%s_planted.rds", d, key))
for (k in c("", "k")) {
  x <- readRDS(sprintf("%s/kinfit_%s_planted_fp2b100000os1f%s.rds", d, key, k))$fit
  ids <- match(x$args$data$sample_ids, sim$sample_ids); lab <- x$args$population_labels
  m <- which(sim$kin_set[ids] == set); dat <- x$args$data$data; L <- length(dat)
  S <- sort(unique(lab[m]))
  fa <- lapply(seq_len(L), function(l)
    colMeans(do.call(rbind, lapply(m, function(i) dat[[l]][[i]]))) >= 0.5)
  for (c in seq_along(x$chains)) {
    ch <- x$chains[[c]]; T <- length(ch$clone_family)
    res <- t(sapply(seq_len(T), function(t) {
      cl <- lapply(m, function(i) ch$carried_clones[[i]][[t]])
      fam <- sapply(cl, function(z) if (length(z)) ch$clone_family[[t]][z[1]] else NA)
      on <- (sum(!is.na(fam)) >= 2 && length(unique(na.omit(fam))) == 1) ||
        (length(unique(unlist(cl))) == 1 && length(unlist(cl)) == length(m))
      h <- mean(unlist(lapply(seq_len(L), function(l) {
        anc <- ch$ancestral_freqs[[l]][[t]]
        sapply(S, function(s) {
          lp <- log(ch$allele_freqs[[s]][[l]][[t]]) - log(anc)
          (lp - mean(lp))[fa[[l]]]
        })
      })))
      c(on, h)
    }))
    cat(sprintf("%-5s chain %d  sites %s  formed %.2f  switches %d  table on family alleles: formed %.3f, dropped %.3f\n",
                if (k == "") "fresh" else "kin", c, paste(S, collapse = ","), mean(res[, 1]),
                sum(diff(res[, 1]) != 0), mean(res[res[, 1] == 1, 2]), mean(res[res[, 1] == 0, 2])))
  }
  rm(x); invisible(gc())
}
