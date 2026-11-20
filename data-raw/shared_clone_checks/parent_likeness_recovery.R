# Recovery of each related group's parent likeness h (parent law, second
# version, (c)) on simulated sibships: selfed ones, whose two parents are
# one genome (h = 1), and outbred ones, whose parents are unrelated
# strains (h = 0), at 26 and 150 loci.
#
# Each data set has 84 hosts at one site: 60 carry unrelated strains only,
# and 24 carry one offspring each of six crosses, three selfed and three
# outbred, four offspring a cross, with their other strains unrelated. An
# offspring takes each locus from either parent, evenly, loci unlinked, and
# at a mutation rate of 0.02 (run_mcmc()'s parent_mismatch_rate) a fresh
# allele from the frequencies, so that a selfed sibship is not one clone
# exactly. COI is zero-truncated Poisson at 1; 8 alleles a locus,
# frequencies flat Dirichlet; observed by simulate_data() with its error
# rates as below. Fitted at run_mcmc()'s defaults with clone_sharing,
# clone_families and group_parents = 2 (descent shares on, parent
# likeness Beta(1, 1)).
#
#   Rscript data-raw/shared_clone_checks/parent_likeness_recovery.R <lib> <out dir> [loci] [seeds] [chains] [burnin] [samples] [cores]
#
# [loci] and [seeds] are R expressions (defaults c(26, 150) and 1:2); one
# fit per loci and seed, its chains run in turn, fits [cores] (default 4)
# at a time. Defaults: 4 chains, 3000 burn-in, 1000 samples. Each fit is
# saved to <out dir>/fit_l<loci>_s<seed>.rds with its truth, and the
# report printed and saved to <out dir>/report.txt. It prints per fit and
# cross type:
#
#   h          the posterior mean of the h of the group holding most of a
#              cross's clones, averaged over the crosses of the type,
#              beside the truth
#   one clone  the share of steps at which a cross's four hosts carry one
#              clone (a selfed sibship's offspring differ only by
#              mutation, so the sampler may hold them as one; its h is
#              then a prior draw)
#   descent    post_shared_descent of the pairs of a cross's hosts,
#              averaged, beside the pedigree's (1 selfed, 0.5 outbred; the
#              model's members reach (1 - 0.02)^2 = 0.96 and 0.48), and of
#              pairs of hosts of two crosses or unrelated hosts (0)
#   related    post_related of those pairs
#
# CROSSES in the environment sets the crosses, as type=count pairs
# (default "selfed=3,outbred=3"). Besides selfed (h = 1) and outbred
# (h = 0): fullsib, whose two parents are full siblings, offspring of two
# unrelated strains (h = 1/2), and halfsib, whose parents share one of
# their parents (h = 1/4). A cross's offspring share 1 + h over 2 by
# pedigree. Varying the selfed count against the rest gives a population
# at a selfing rate: the report adds, over all crosses, the share read as
# selfed (posterior mean h above 1/2) beside the true share.
#
# then, for reference, each cross's exact posterior mean of h under the
# fit's prior were its four offspring one group's members with their true
# founders (UrnFounderLaw::readings through founder_law_probe): what the
# loci say about h with the group and its founders known.

a <- commandArgs(trailingOnly = TRUE)
lib <- a[1]
out_dir <- a[2]
loci_set <- if (length(a) >= 3) eval(parse(text = a[3])) else c(26, 150)
seeds <- if (length(a) >= 4) eval(parse(text = a[4])) else 1:2
chains <- if (length(a) >= 5) as.integer(a[5]) else 4L
burnin <- if (length(a) >= 6) as.integer(a[6]) else 3000L
samples <- if (length(a) >= 7) as.integer(a[7]) else 1000L
cores <- if (length(a) >= 8) as.integer(a[8]) else 4L
suppressMessages(library(moire, lib.loc = lib))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

num_alleles <- 8L
background_hosts <- 60L
crosses <- local({
  spec <- strsplit(strsplit(Sys.getenv("CROSSES", "selfed=3,outbred=3"), ",")[[1]], "=")
  x <- stats::setNames(as.integer(vapply(spec, `[`, "", 2)), vapply(spec, `[`, "", 1))
  stopifnot(all(names(x) %in% c("selfed", "outbred", "fullsib", "halfsib")), all(x >= 0))
  x[x > 0]
})
truth_h <- c(selfed = 1, outbred = 0, fullsib = 0.5, halfsib = 0.25)
offspring <- 4L
mutation <- 0.02

simulate <- function(num_loci, seed) {
  set.seed(seed)
  freqs <- lapply(seq_len(num_loci), function(l) {
    x <- stats::rgamma(num_alleles, 1)
    stats::setNames(x / sum(x), paste0("L", l, "_", seq_len(num_alleles)))
  })
  names(freqs) <- paste0("L", seq_len(num_loci))
  strain <- function() {
    vapply(freqs, function(p) sample.int(num_alleles, 1L, prob = p), integer(1))
  }
  coi <- function() {
    repeat {
      m <- stats::rpois(1, 1)
      if (m > 0) return(m)
    }
  }
  type <- rep(names(crosses), crosses)
  # An offspring of x and y: each locus from either, evenly.
  child <- function(x, y) ifelse(stats::runif(num_loci) < 0.5, y, x)
  sib_strains <- lapply(type, function(t) {
    parents <- switch(t,
      selfed = { g <- strain(); list(g, g) },
      outbred = list(strain(), strain()),
      fullsib = { g1 <- strain(); g2 <- strain(); list(child(g1, g2), child(g1, g2)) },
      halfsib = { g <- strain(); list(child(g, strain()), child(g, strain())) })
    first <- parents[[1]]
    second <- parents[[2]]
    vapply(seq_len(offspring), function(k) {
      from_second <- stats::runif(num_loci) < 0.5
      x <- ifelse(from_second, second, first)
      mutated <- stats::runif(num_loci) < mutation
      x[mutated] <- vapply(which(mutated), function(l) {
        sample.int(num_alleles, 1L, prob = freqs[[l]])
      }, integer(1))
      x
    }, integer(num_loci))
  })
  hosts <- background_hosts + length(type) * offspring
  cross_of <- c(rep(NA_integer_, background_hosts), rep(seq_along(type), each = offspring))
  strains <- lapply(seq_len(hosts), function(i) {
    m <- coi()
    own <- if (is.na(cross_of[i])) NULL else
      sib_strains[[cross_of[i]]][, (i - background_hosts - 1L) %% offspring + 1L]
    count <- m - !is.null(own)
    fresh <- if (count > 0) matrix(replicate(count, strain()), nrow = num_loci)
    x <- unname(cbind(own, fresh))
    storage.mode(x) <- "integer"
    x
  })
  sim <- moire::simulate_data(num_samples = hosts, allele_freqs = freqs, strains = strains,
                              epsilon_pos = 0.005, epsilon_neg = 0.05)
  sim$cross_of <- cross_of
  sim$cross_type <- type
  sim$sib_strains <- sib_strains
  sim
}

# The exact posterior mean of h, Beta(1, 1) prior, for a group of members
# with founders `x` (loci x clones) under the true frequencies.
exact_likeness <- function(x, freqs) {
  readings <- t(vapply(seq_len(nrow(x)), function(l) {
    res <- moire:::founder_law_probe(as.numeric(freqs[[l]]), as.integer(x[l, ]), 2L, mutation)
    c(res$alike, res$apart)
  }, numeric(2)))
  h <- seq(0.0005, 0.9995, by = 0.001)
  peak <- pmax(readings[, 1], readings[, 2])
  log_lik <- vapply(h, function(v) {
    sum(log(v * exp(readings[, 1] - peak) + (1 - v) * exp(readings[, 2] - peak)))
  }, numeric(1))
  w <- exp(log_lik - max(log_lik))
  sum(h * w) / sum(w)
}

fit_one <- function(job) {
  sim <- simulate(job$loci, job$seed)
  started <- Sys.time()
  fit <- moire::run_mcmc(sim, sim$is_missing,
    clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
    num_chains = chains, num_cores = 1, burnin = burnin, samples_per_chain = samples,
    verbose = FALSE, seed = 100L * job$seed + job$loci
  )
  res <- list(job = job, sim = sim, fit = fit,
              minutes = as.numeric(difftime(Sys.time(), started, units = "mins")))
  saveRDS(res, file.path(out_dir, sprintf("fit_l%d_s%d.rds", job$loci, job$seed)))
  res
}

# For each chain step and cross: the group holding most of the cross's
# hosts' clones, its h, and whether the four hosts carry one clone.
cross_readings <- function(chain, cross_of, num_crosses) {
  steps <- length(chain$clone_family)
  out <- list(h = matrix(NA_real_, steps, num_crosses),
              one_clone = matrix(FALSE, steps, num_crosses))
  for (t in seq_len(steps)) {
    family <- chain$clone_family[[t]]
    likeness <- chain$clone_parent_likeness[[t]]
    for (k in seq_len(num_crosses)) {
      hosts <- which(cross_of == k)
      held <- lapply(chain$carried_clones[hosts], `[[`, t)
      clones <- unlist(held)
      if (!length(clones)) next
      groups <- family[clones]
      top <- as.integer(names(which.max(table(groups))))
      out$h[t, k] <- likeness[clones[groups == top][1]]
      shared <- Reduce(intersect, held)
      out$one_clone[t, k] <- length(shared) > 0
    }
  }
  out
}

jobs <- do.call(c, lapply(loci_set, function(l) lapply(seeds, function(s) list(loci = l, seed = s))))
results <- parallel::mclapply(jobs, function(job) try(fit_one(job)), mc.cores = cores,
                              mc.preschedule = FALSE)

report <- character(0)
say <- function(...) {
  line <- sprintf(...)
  cat(line, "\n", sep = "")
  report <<- c(report, line)
}
say("parent likeness recovery: %d background hosts, crosses %s, %d offspring each",
    background_hosts, paste(names(crosses), crosses, sep = "=", collapse = ","), offspring)
say("%d chains x (%d burn-in + %d samples) a fit", chains, burnin, samples)
for (res in results) {
  if (inherits(res, "try-error")) {
    say("a fit failed: %s", as.character(res))
    next
  }
  sim <- res$sim
  num_crosses <- length(sim$cross_type)
  pairs <- moire::summarize_shared_clones(res$fit)$pairs
  index <- function(ids) match(ids, sim$sample_ids)
  i <- index(pairs$sample_1)
  j <- index(pairs$sample_2)
  ci <- sim$cross_of[i]
  cj <- sim$cross_of[j]
  same <- !is.na(ci) & !is.na(cj) & ci == cj
  say("%d loci, seed %d (%.1f minutes)", res$job$loci, res$job$seed, res$minutes)
  readings <- lapply(res$fit$chains, cross_readings, sim$cross_of, num_crosses)
  for (type in names(crosses)) {
    ks <- which(sim$cross_type == type)
    h_chain <- vapply(readings, function(r) mean(r$h[, ks], na.rm = TRUE), numeric(1))
    one <- vapply(readings, function(r) mean(r$one_clone[, ks]), numeric(1))
    h_cross <- colMeans(do.call(rbind, lapply(readings, function(r) r$h[, ks, drop = FALSE])),
                        na.rm = TRUE)
    within <- same & ci %in% ks
    say(paste("  %-8s h %.3f (truth %.2f; by chain %s; by cross %s)  one clone %.2f",
              " descent %.3f (pedigree %.3f)  related %.3f"),
        type, mean(h_chain), truth_h[[type]],
        paste(sprintf("%.2f", h_chain), collapse = " "),
        paste(sprintf("%.2f", h_cross), collapse = " "), mean(one),
        mean(pairs$post_shared_descent[within]), (1 + truth_h[[type]]) / 2,
        mean(pairs$post_related[within]))
  }
  h_all <- colMeans(do.call(rbind, lapply(readings, `[[`, "h")), na.rm = TRUE)
  say("  read as selfed (mean h > 1/2): %.2f of crosses (truth %.2f)",
      mean(h_all > 0.5), mean(sim$cross_type == "selfed"))
  say("  exact h given the true group: %s",
      paste(sprintf("%s %.3f", sim$cross_type,
                    vapply(sim$sib_strains, exact_likeness, numeric(1), sim$allele_freqs)),
            collapse = ", "))
  apart <- !same
  say("  %-8s descent %.4f (pedigree 0)  related %.4f  over %d pairs", "unrelated",
      mean(pairs$post_shared_descent[apart]), mean(pairs$post_related[apart]), sum(apart))
}
writeLines(report, file.path(out_dir, "report.txt"))
