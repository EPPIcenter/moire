# What does the known-sites model make of relatives between "unrelated"
# and "one related group" (ADR-0017, step 6)? On the Namibia data, chains
# split on whether a clone carried at Nyangana belongs to a related group
# centred on Zambezi: its founders are among the group's parents' alleles
# at 19 of 26 loci, too many for an unrelated strain and too few for a
# member. This plants that case with the truth known.
#
# Each data set is a stepping-stone landscape of sampling_frame.R (300
# hosts, 3 a deme) with two lineage pairs, each in opposite corners:
#
#   lineage A  20 hosts nearest a seed host, carrying 6 clones (7, 5, 4, 2,
#              1 and 1 carriers) that are recombinants of two parents drawn
#              from the seed's deme: a related group as the model has it
#   cluster B  12 hosts nearest a seed in the opposite corner, carrying one
#              clone that takes, at each locus, an allele of A's parents
#              with probability <share> (its descent share) and otherwise
#              the allele of one strain drawn from B's seed's deme
#
# <share> 0 is an unrelated clone and 1 a member of A's group; 0.5 is the
# offspring of a member and a local strain. The arms of one replicate
# share every random draw, so their data differ only where B's clone does.
# Fitted as the Namibia data are (data-raw/real_data/known_sites_fit.R):
# demes as known sites, the site field, free origins, two parents.
#
#   Rscript data-raw/sampling_frame/half_relatives.R <lib> <out> simulate <rep> <share>
#   Rscript data-raw/sampling_frame/half_relatives.R <lib> <out> fit <rep> <share>
#   Rscript data-raw/sampling_frame/half_relatives.R <lib> <out> summarize
#
# <out> must hold landscape_r<rep>.rds, copied from where it was simulated:
# a landscape doesn't regenerate across machines (design/lessons.md).
# CHAINS (4), BURNIN (6000) and SAMPLES (2000) in the environment set the
# fit, and DESCENT_SHARE=true fits descent shares (`descent_share`; give
# it its own <out>). summarize prints, per share, each chain's link
# between B's hosts and A's (the share of steps they are in one related
# group), their relatedness and B's clone's descent share when linked,
# and how the link moves over the run.

a <- commandArgs(trailingOnly = TRUE)
lib <- a[1]
out <- a[2]
mode <- a[3]
suppressMessages(library(moire, lib.loc = lib))
source("data-raw/sampling_frame/stepping_stone.R")
source("data-raw/sampling_frame/descent_relatedness.R")

side <- 10L
spacing <- 10
per_deme <- 3L
coi_rate <- 1.5
a_carriers <- c(7L, 5L, 4L, 2L, 1L, 1L)
b_hosts <- 12L
# Seed demes' corners (rows and columns 1 to 3, or 8 to 10), A then B.
corners <- list(list(a = c(1, 1), b = c(8, 8)), list(a = c(1, 8), b = c(8, 1)))

name_of <- function(rep, share) sprintf("r%d_s%03d", rep, round(100 * share))

draw_strain <- function(landscape, deme) {
  vapply(landscape, function(p) sample.int(ncol(p), 1L, prob = p[deme, ]), integer(1))
}

simulate_one <- function(rep, share) {
  path <- file.path(out, sprintf("landscape_r%d.rds", rep))
  if (!file.exists(path)) stop(path, " is missing: copy it from where it was simulated", call. = FALSE)
  landscape <- readRDS(path)
  loci <- length(landscape)
  freqs <- lapply(seq_len(loci), function(l) {
    p <- colMeans(landscape[[l]])
    names(p) <- paste0("L", l, "_", seq_along(p))
    p
  })
  names(freqs) <- paste0("L", seq_len(loci))
  set.seed(3000L + rep)
  demes <- rep(seq_len(side * side), each = per_deme)
  n <- length(demes)
  xy <- deme_coordinates(side, spacing)[demes, , drop = FALSE]
  xy <- xy + matrix(stats::runif(2L * n, -spacing / 2, spacing / 2), ncol = 2)
  cois <- simulate_sample_coi(n, coi_rate)
  strains <- lapply(seq_len(n), function(i) {
    matrix(replicate(cois[i], draw_strain(landscape, demes[i])), nrow = loci)
  })
  pair <- rep(NA_integer_, n)
  role <- rep(NA_character_, n)
  clone <- rep(NA_integer_, n)
  nearest <- function(seed, k) {
    free <- which(is.na(pair))
    d <- sqrt(colSums((t(xy[free, , drop = FALSE]) - xy[seed, ])^2))
    free[order(d, stats::runif(length(free)))][seq_len(k)]
  }
  seed_in <- function(corner) {
    deme <- (corner[1] + sample.int(3L, 1L) - 2L) * side + corner[2] + sample.int(3L, 1L) - 1L
    which(demes == deme)[sample.int(per_deme, 1L)]
  }
  truth <- list()
  for (k in seq_along(corners)) {
    seed_a <- seed_in(corners[[k]]$a)
    parents <- cbind(draw_strain(landscape, demes[seed_a]), draw_strain(landscape, demes[seed_a]))
    members <- nearest(seed_a, sum(a_carriers))
    members <- members[sample.int(length(members))]
    which_clone <- rep(seq_along(a_carriers), a_carriers)
    for (c in seq_along(a_carriers)) {
      pick <- sample.int(2L, loci, replace = TRUE)
      founder <- parents[cbind(seq_len(loci), pick)]
      for (i in members[which_clone == c]) strains[[i]][, 1] <- founder
    }
    pair[members] <- k
    role[members] <- "A"
    clone[members] <- which_clone
    seed_b <- seed_in(corners[[k]]$b)
    local <- draw_strain(landscape, demes[seed_b])
    from_a <- parents[cbind(seq_len(loci), sample.int(2L, loci, replace = TRUE))]
    u <- stats::runif(loci)
    founder_b <- ifelse(u < share, from_a, local)
    cluster <- nearest(seed_b, b_hosts)
    for (i in cluster) strains[[i]][, 1] <- founder_b
    pair[cluster] <- k
    role[cluster] <- "B"
    clone[cluster] <- 1L
    truth[[k]] <- list(parents = parents, founder_b = founder_b, descended = u < share,
                       in_parents = founder_b == parents[, 1] | founder_b == parents[, 2])
  }
  sim <- simulate_data(num_samples = n, allele_freqs = freqs, strains = strains,
                       epsilon_pos = 0.01, epsilon_neg = 0.05, missingness = 0)
  sim$demes <- demes
  sim$coordinates <- xy
  sim$pair <- pair
  sim$role <- role
  sim$planted_clone <- clone
  sim$share <- share
  sim$truth <- truth
  saveRDS(sim, file.path(out, sprintf("half_%s.rds", name_of(rep, share))))
}

fit_one <- function(rep, share) {
  sim <- readRDS(file.path(out, sprintf("half_%s.rds", name_of(rep, share))))
  sites <- as.integer(factor(sim$demes))
  names(sites) <- sim$sample_ids
  coordinates <- apply(sim$coordinates, 2, function(v) tapply(v, sites, mean))
  chains <- as.integer(Sys.getenv("CHAINS", "4"))
  extra <- list()
  # The partner lists are off, as they are by default from 4e35378.
  if ("kin_neighbours" %in% names(formals(run_mcmc))) extra$kin_neighbours <- 0L
  if ("descent_share" %in% names(formals(run_mcmc))) {
    extra$descent_share <- Sys.getenv("DESCENT_SHARE") == "true"
  }
  t0 <- Sys.time()
  fit <- do.call(run_mcmc, c(list(
    data = sim, is_missing = sim$is_missing, population_labels = sites,
    site_field = TRUE, site_coordinates = coordinates, free_origin = TRUE,
    clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
    burnin = as.integer(Sys.getenv("BURNIN", "6000")),
    samples_per_chain = as.integer(Sys.getenv("SAMPLES", "2000")), thin = 5L,
    num_chains = chains, num_cores = chains, seed = 100L + rep, verbose = TRUE
  ), extra))
  minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  saveRDS(list(fit = fit, minutes = minutes),
          file.path(out, sprintf("halffit_%s.rds", name_of(rep, share))))
  cat(sprintf("rep %d share %.2f: %.1f minutes\n", rep, share, minutes))
}

# Per recorded step, for a lineage pair: the share of (B host, A host)
# pairs in one related group, and the descent share of B's most carried
# clone if it is in the group most of A's clones are in (NA otherwise, and
# 0.98 without descent shares).
pair_by_step <- function(ch, A, B) {
  steps <- length(ch$clone_family)
  t(vapply(seq_len(steps), function(t) {
    fam <- ch$clone_family[[t]]
    groups <- lapply(ch$carried_clones, function(s) unique(fam[s[[t]]]))
    link <- mean(vapply(B, function(b) {
      mean(vapply(A, function(a) length(intersect(groups[[b]], groups[[a]])) > 0, TRUE))
    }, 0))
    cb <- unlist(lapply(B, function(i) ch$carried_clones[[i]][[t]]))
    ca <- unlist(lapply(A, function(i) ch$carried_clones[[i]][[t]]))
    share <- NA_real_
    if (length(cb) && length(ca)) {
      top <- as.integer(names(which.max(table(cb))))
      if (fam[top] == as.integer(names(which.max(table(fam[ca]))))) {
        share <- if (is.null(ch$clone_descent_share)) 0.98 else ch$clone_descent_share[[t]][top]
      }
    }
    c(link = link, share = share)
  }, c(0, 0)))
}

summarize_all <- function() {
  files <- list.files(out, "^halffit_r\\d+_s\\d+\\.rds$")
  rows <- list()
  for (f in files) {
    x <- readRDS(file.path(out, f))
    fit <- x$fit
    sim <- readRDS(file.path(out, sub("^halffit_", "half_", f)))
    rep <- as.integer(sub("halffit_r(\\d+)_.*", "\\1", f))
    ids <- match(fit$args$data$sample_ids, sim$sample_ids)
    pair <- sim$pair[ids]
    role <- sim$role[ids]
    n <- length(ids)
    up <- upper.tri(matrix(0, n, n))
    in_pair <- !is.na(outer(pair, pair, "==")) & outer(pair, pair, "==")
    for (r in seq_along(fit$chains)) {
      R <- chain_relatedness(fit$chains[[r]], n)
      for (k in sort(unique(stats::na.omit(pair)))) {
        A <- which(pair == k & role == "A")
        B <- which(pair == k & role == "B")
        by_step <- pair_by_step(fit$chains[[r]], A, B)
        quarters <- tapply(by_step[, "link"], cut(seq_len(nrow(by_step)), 4, labels = FALSE), mean)
        rows[[length(rows) + 1]] <- data.frame(
          share = sim$share, rep = rep, pair = k, chain = r,
          in_parents = sum(sim$truth[[k]]$in_parents),
          link = mean(R$linked[B, A]), close = mean(R$close[B, A]),
          relatedness = mean(R$relatedness[B, A]),
          descent = mean(by_step[, "share"], na.rm = TRUE),
          within_a = mean(R$close[A, A][upper.tri(R$close[A, A])]),
          within_b = mean(R$close[B, B][upper.tri(R$close[B, B])]),
          quarter_min = min(quarters), quarter_max = max(quarters),
          false_close = sum(R$close[up & !in_pair]), false_linked = sum(R$linked[up & !in_pair]),
          minutes = x$minutes
        )
      }
    }
    rm(fit, x)
    gc()
  }
  d <- do.call(rbind, rows)
  d <- d[order(d$share, d$rep, d$pair, d$chain), ]
  saveRDS(d, file.path(out, "half_summary.rds"))
  cat("Per chain and lineage pair: link is the share of steps B's hosts and A's are in one group,\n",
      "close the share they are close kin (relatedness 0.3 or more), descent B's clone's share when linked\n", sep = "")
  print(d, digits = 2, row.names = FALSE)
  cat("\nBy planted share. True relatedness between B's hosts and A's is half the share's\n",
      "(times 0.98). Chains by their link; lineage pairs whose chains split (one above 0.5,\n",
      "another below 0.1); chains that move (quarters of the run differ by 0.3 or more)\n", sep = "")
  by_share <- do.call(rbind, lapply(split(d, d$share), function(s) {
    sets <- split(s$link, paste(s$rep, s$pair))
    data.frame(
      share = s$share[1], loci_in_parents = mean(s$in_parents), chains = nrow(s),
      linked = sum(s$link > 0.5), between = sum(s$link >= 0.1 & s$link <= 0.5),
      apart = sum(s$link < 0.1), mean_link = mean(s$link),
      relatedness = mean(s$relatedness), true_relatedness = 0.49 * s$share[1],
      descent_when_linked = mean(s$descent, na.rm = TRUE),
      called_close = mean(s$close),
      pairs = length(sets), pairs_split = sum(vapply(sets, function(v) max(v) > 0.5 & min(v) < 0.1, TRUE)),
      chains_moving = sum(s$quarter_max - s$quarter_min >= 0.3),
      within_a = mean(s$within_a), within_b = mean(s$within_b),
      false_close = mean(s$false_close), false_linked = mean(s$false_linked),
      minutes = mean(s$minutes)
    )
  }))
  print(by_share, digits = 2, row.names = FALSE)
}

switch(mode,
  simulate = simulate_one(as.integer(a[4]), as.numeric(a[5])),
  fit = fit_one(as.integer(a[4]), as.numeric(a[5])),
  summarize = summarize_all(),
  stop("mode must be simulate, fit or summarize")
)
