# Oracle evidence for each planted kin set (ADR-0017 step 4): the log
# likelihood ratio of the set as kin (one clone, or full sibs of two parents
# drawn from the seed deme) against unrelated (each member's kin strain a
# draw from its own deme), under the true deme tables, with no genotyping
# error. Two versions:
#   phased: the members' kin strains themselves (column 1 of the strains);
#   observed: each member's true allele set at a locus, its other COI - 1
#     strains drawn from its deme, as the model sees a host.
# Prints them by set with the share of chains holding the set (related > 0.5)
# per fit type from per_chain5.rds, to ask whether the sets lost are those
# with too little evidence (power), not too little mixing.
# Usage: Rscript oracle_kin_bf.R <lib> <dir with kin_r*_planted.rds and per_chain5.rds>
a <- commandArgs(TRUE)
suppressMessages(library(moire, lib.loc = a[1]))
d <- a[2]
source("data-raw/sampling_frame/stepping_stone.R")

landscape_for <- function(rep) {
  path <- file.path(d, sprintf("landscape_r%d.rds", rep))
  if (file.exists(path)) return(readRDS(path))
  set.seed(1000L + rep)  # planted_kin.R's seed and call
  l <- simulate_landscape(side = 10L, size = 100L, migration = 0.05,
                          mutation = 1e-3, num_loci = 26L, num_alleles = 10L,
                          generations = 4000L)
  saveRDS(l, path)
  l
}

# A deme's table with a half-count pseudocount, so that an allele its
# 100 genomes lack is rare rather than impossible.
table_of <- function(l, deme) (l[deme, ] * 100 + 0.5) / (100 + 0.5 * ncol(l))

# P(the allele set S at a host | its kin strain carries a, m other strains
# drawn from p): the m draws lie in S and cover S without a.
set_given <- function(S, a, m, p) {
  if (!(a %in% S)) return(0)
  rest <- setdiff(S, a)
  if (m == 0) return(as.numeric(length(rest) == 0))
  tot <- 0
  for (k in 0:length(rest)) {
    # combn on indices: combn(5, 1) would mean 1:5.
    V <- if (k == 0) list(integer(0)) else
      lapply(utils::combn(length(rest), k, simplify = FALSE), function(j) rest[j])
    for (v in V) tot <- tot + (-1)^k * sum(p[setdiff(S, v)])^m
  }
  max(tot, 0)
}

log_sum <- function(x) { m <- max(x); m + log(sum(exp(x - m))) }

set_bf <- function(sim, l, members, kind, seed_deme) {
  out <- c(phased = 0, observed = 0)
  A <- ncol(l[[1]])
  for (locus in seq_along(l)) {
    home <- table_of(l[[locus]], seed_deme)
    own <- lapply(members, function(i) table_of(l[[locus]], sim$demes[i]))
    x <- vapply(members, function(i) sim$input$strains[[i]][locus, 1], integer(1))
    S <- lapply(members, function(i) sort(unique(sim$input$strains[[i]][locus, ])))
    m <- sim$sample_cois[members] - 1L
    # lik[j, a]: member j's data given its kin strain carries allele a.
    lik_ph <- t(vapply(seq_along(members), function(j) as.numeric(seq_len(A) == x[j]), numeric(A)))
    lik_ob <- t(vapply(seq_along(members), function(j)
      vapply(seq_len(A), function(al) set_given(S[[j]], al, m[j], own[[j]]), numeric(1)), numeric(A)))
    for (v in c("phased", "observed")) {
      lik <- if (v == "phased") lik_ph else lik_ob
      unrel <- sum(log(vapply(seq_along(members), function(j) sum(own[[j]] * lik[j, ]), numeric(1))))
      kin <- if (kind == "clone") {
        log(sum(home * apply(lik, 2, prod)))
      } else {
        terms <- outer(seq_len(A), seq_len(A), Vectorize(function(p1, p2)
          log(home[p1]) + log(home[p2]) + sum(log(0.5 * lik[, p1] + 0.5 * lik[, p2]))))
        log_sum(terms[is.finite(terms)])
      }
      out[v] <- out[v] + kin - unrel
    }
  }
  out
}

pc <- readRDS(file.path(d, "per_chain5.rds"))
held <- aggregate(related ~ rep + frame + set + start, pc, function(r) mean(r > 0.5))
held <- reshape(held, idvar = c("rep", "frame", "set"), timevar = "start", direction = "wide")
names(held) <- sub("related\\.", "", names(held))

rows <- list()
for (rep in 1:3) {
  l <- landscape_for(rep)
  for (frame in c("even", "uneven")) {
    sim <- readRDS(file.path(d, sprintf("kin_r%d_%s_planted.rds", rep, frame)))
    for (s in sort(unique(na.omit(sim$kin_set)))) {
      members <- which(sim$kin_set == s)
      kind <- sim$kin_kind[members[1]]
      # The seed deme: the members' commonest (the seed is among them).
      seed_deme <- as.integer(names(which.max(table(sim$demes[members]))))
      bf <- set_bf(sim, l, members, kind, seed_deme)
      rows[[length(rows) + 1]] <- data.frame(
        rep, frame, set = s, kind, size = length(members),
        demes = length(unique(sim$demes[members])),
        monoclonal = sum(sim$sample_cois[members] == 1L),
        bf_phased = bf[["phased"]], bf_observed = bf[["observed"]])
    }
  }
}
x <- merge(do.call(rbind, rows), held, by = c("rep", "frame", "set"))
x <- x[order(x$bf_observed), ]
print(x[, c("rep", "frame", "set", "kind", "size", "demes", "monoclonal", "bf_phased", "bf_observed", "fresh", "kin", "nohold", "moves")], digits = 2, row.names = FALSE)
saveRDS(x, file.path(d, "oracle_bf.rds"))
