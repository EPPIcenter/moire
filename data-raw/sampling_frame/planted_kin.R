# Does the group drift floor (ADR-0017, Next step 1) keep related groups
# to kin? Kin (clones and full sibships) are planted on the stepping-stone
# landscapes of sampling_frame.R, in both sampling frames, and the data
# are fitted at K = 1 with related groups. The gate: pairs that aren't
# planted kin have post_related near zero at every distance, planted kin
# pairs are recovered, at a rate that doesn't depend on the frame, and COI
# is no worse. Run from the package root:
#
#   Rscript data-raw/sampling_frame/planted_kin.R <lib> <out> simulate <rep>
#   Rscript data-raw/sampling_frame/planted_kin.R <lib> <out> fit <rep> <frame> <kin> <floor>
#   Rscript data-raw/sampling_frame/planted_kin.R <lib> <out> summarize
#
# <kin> is planted or none (the landscape alone); <floor> is the
# `group_drift_min` (0.4 is the default, 0 the unfloored prior), or p2 or
# p3 for ADR-0017's parent law with that many parents (`group_parents`);
# either may end in b<beta>, which sets `founder_mismatch_beta` (the
# founder mismatch rate's prior Beta(1, beta)), e.g. p2b500, then in
# j<beta>, which sets `family_join_beta` (the joining rate's prior
# Beta(1, beta)), e.g. p2b100000j99, then in o, which gives each related
# group a free origin (`free_origin`), and then in s<block>, which fits
# known sites (`population_labels`): squares of <block> x <block> demes,
# so s1 is the true deme (100 sites), s2 25 sites and s5 4, e.g. p2b100000s2,
# optionally followed by t, which fixes each site's table at its demes' true
# mean table (`site_freqs`, floored at 0.005 an allele so that an allele only
# genotyping error shows stays possible), e.g. p2b100000os1t, or by f, which
# fits the sites' tables under the site field (`site_field`) with each site
# at the mean of its hosts' coordinates, e.g. p2b100000os1f. A final k
# starts every chain at the planted kin (`initial_clones` for clone sets,
# `initial_families` for sibships), with no clone formation, e.g.
# p2b100000os1fk: whether a fit keeps kin it is given. An x after f or t
# (before any k) adds the kin-table moves (`kin_table_moves`), e.g.
# p2b100000os1fx; with t, as p2b100000os1tx0n, they shift no table;
# x0 adds them with no table shift (`kin_table_shift = 0`). An n after
# that (before any k) skips clone formation (`clone_formation_fraction =
# 0`; otherwise 0.25, the default before ADR-0017 made it 0 with known
# sites), e.g. p2b100000os1fn, p2b100000os1tn with true tables, or with
# the moves p2b100000os1fx0n or p2b100000os1tx0n. The
# moves include the sib kind (two hosts' clones as a new related group)
# from 2026-11-09.
# KIN_NEIGHBOURS in the environment sets `kin_neighbours` (2026-11-15), and
# DESCENT_SHARE=true `descent_share` (2026-11-16), with which OUTCROSS=true
# sets `outcross` (2026-11-17); descent_gate.R reads
# those fits. PARENT_SIDES=false turns the sides off (`parent_sides`, on
# by default with two parents) and SLOT_GROUP_LIMIT=<k> sets
# `slot_group_limit` (default 20); unset, the build's defaults. Give each
# its own <out>.
# NUM_LOCI in the environment (default 26) sets the landscape's loci; the
# first 26 are the default landscape's. NUM_ALLELES (default 10) sets the
# alleles a locus, and COI_RATE (default 1.5) the rate of the samples'
# COI. Use a separate <out> per value.
# planted_kin.sh runs the lot.

a <- commandArgs(trailingOnly = TRUE)
lib <- a[1]
out <- a[2]
mode <- a[3]
suppressMessages(library(moire, lib.loc = lib))
source("data-raw/sampling_frame/stepping_stone.R")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

side <- 10L
spacing <- 10
# NUM_SAMPLES in the environment (default 300) sets the hosts per data
# set; the kin plan below repeats once per 300 hosts, so kin stay about an
# eighth of the hosts. Use a separate <out> per value.
num_samples <- as.integer(Sys.getenv("NUM_SAMPLES", "300"))
dense_deme <- 3L * side + 4L
coi_rate <- as.numeric(Sys.getenv("COI_RATE", "1.5"))
# Planted kin per data set: clones (every member carries one strain) and
# full sibships (each member carries a different recombinant of the same
# two parents). About 40 of the 300 hosts.
kin_plan <- data.frame(
  kind = c("clone", "clone", "clone", "sibship", "sibship", "sibship",
           "sibship", "sibship"),
  size = c(2L, 3L, 4L, 3L, 4L, 5L, 6L, 8L)
)
kin_plan <- kin_plan[rep(seq_len(nrow(kin_plan)), max(1L, num_samples %/% 300L)), ]

neighbours <- function(d) {
  r <- (d - 1) %/% side
  c <- (d - 1) %% side
  c(if (r > 0) d - side, if (r < side - 1) d + side,
    if (c > 0) d - 1, if (c < side - 1) d + 1)
}

# As sampling_frame.R's sample_demes().
sample_demes <- function(frame) {
  if (frame == "even") {
    return(rep(seq_len(side * side), each = num_samples %/% (side * side)))
  }
  site <- c(dense_deme, neighbours(dense_deme))
  dense <- c(rep(dense_deme, 50L), rep(neighbours(dense_deme), each = 25L))
  rest <- sample(setdiff(seq_len(side * side), site),
                 num_samples - length(dense), replace = TRUE)
  sort(c(dense, rest))
}

landscape_for <- function(rep) {
  path <- file.path(out, sprintf("landscape_r%d.rds", rep))
  if (file.exists(path)) {
    return(readRDS(path))
  }
  # The seed does not make a landscape portable: over 4000 generations a
  # last-bit difference between machines flips a draw and the stream
  # diverges (on CoreHPC, from the third locus). So data simulated from a
  # landscape need that landscape's file, never a regenerated one.
  if (length(list.files(out, sprintf("^kin_r%d_.*\\.rds$", rep))) > 0) {
    stop(sprintf("%s is missing but replicate %d's data exist in %s: copy the landscape they were simulated from",
                 path, rep, out), call. = FALSE)
  }
  # sampling_frame.R's seed and call, so the landscapes are the same.
  set.seed(1000L + rep)
  landscape <- simulate_landscape(side = side, size = 100L, migration = 0.05,
                                  mutation = 1e-3,
                                  num_loci = as.integer(Sys.getenv("NUM_LOCI", "26")),
                                  num_alleles = as.integer(Sys.getenv("NUM_ALLELES", "10")),
                                  generations = 4000L)
  saveRDS(landscape, path)
  landscape
}

draw_strain <- function(landscape, deme) {
  vapply(landscape, function(p) sample.int(ncol(p), 1L, prob = p[deme, ]),
         integer(1))
}

# Hosts' strains (loci x strains) drawn from their demes' tables, then kin
# planted: each kin set takes a seed host and its nearest unplanted hosts
# (ties at random), and replaces each member's first strain with the
# set's clone or with a sibling, both drawn from the seed host's deme.
plant <- function(landscape, demes, xy, kin) {
  n <- length(demes)
  cois <- simulate_sample_coi(n, coi_rate)
  strains <- lapply(seq_len(n), function(i) {
    matrix(replicate(cois[i], draw_strain(landscape, demes[i])),
           nrow = length(landscape))
  })
  kin_set <- rep(NA_integer_, n)
  kind <- rep(NA_character_, n)
  if (kin) {
    for (k in seq_len(nrow(kin_plan))) {
      free <- which(is.na(kin_set))
      seed <- free[sample.int(length(free), 1L)]
      d <- sqrt(colSums((t(xy[free, , drop = FALSE]) - xy[seed, ])^2))
      members <- free[order(d, stats::runif(length(free)))][seq_len(kin_plan$size[k])]
      home <- demes[seed]
      if (kin_plan$kind[k] == "clone") {
        clone <- draw_strain(landscape, home)
        for (i in members) strains[[i]][, 1] <- clone
      } else {
        parents <- cbind(draw_strain(landscape, home), draw_strain(landscape, home))
        for (i in members) {
          pick <- sample.int(2L, length(landscape), replace = TRUE)
          strains[[i]][, 1] <- parents[cbind(seq_len(nrow(parents)), pick)]
        }
      }
      kin_set[members] <- k
      kind[members] <- kin_plan$kind[k]
    }
  }
  list(strains = strains, kin_set = kin_set, kind = kind)
}

simulate_rep <- function(rep) {
  landscape <- landscape_for(rep)
  xy_demes <- deme_coordinates(side, spacing)
  # The observation model only needs which alleles exist.
  freqs <- lapply(seq_along(landscape), function(l) {
    p <- colMeans(landscape[[l]])
    names(p) <- paste0("L", l, "_", seq_along(p))
    p
  })
  names(freqs) <- paste0("L", seq_along(freqs))
  for (frame in c("even", "uneven")) {
    for (kin in c("planted", "none")) {
      set.seed(2000L + 10L * rep + (frame == "uneven") + 2L * (kin == "planted"))
      demes <- sample_demes(frame)
      xy <- xy_demes[demes, , drop = FALSE]
      # Jitter within a deme, so that nearest-neighbour picks within one
      # break ties at random and kin sets spill into neighbouring demes.
      xy <- xy + matrix(stats::runif(2L * length(demes), -spacing / 2, spacing / 2), ncol = 2)
      p <- plant(landscape, demes, xy, kin == "planted")
      sim <- simulate_data(
        num_samples = length(demes), allele_freqs = freqs, strains = p$strains,
        epsilon_pos = 0.01, epsilon_neg = 0.05, missingness = 0
      )
      sim$demes <- demes
      sim$coordinates <- xy
      sim$dense <- demes %in% c(dense_deme, neighbours(dense_deme))
      sim$kin_set <- p$kin_set
      sim$kin_kind <- p$kind
      saveRDS(sim, file.path(out, sprintf("kin_r%d_%s_%s.rds", rep, frame, kin)))
    }
  }
}

fit_name <- function(rep, frame, kin, floor) {
  sprintf("kinfit_r%d_%s_%s_f%s.rds", rep, frame, kin, floor)
}

fit_one <- function(rep, frame, kin, floor) {
  start_kin <- grepl("k$", floor)
  name <- floor
  floor <- sub("k$", "", floor)
  no_hold <- grepl("[ft](x0?)?n$", floor)
  floor <- sub("n$", "", floor)
  no_shift <- grepl("[ft]x0$", floor)
  kin_tables <- grepl("[ft]x0?$", floor)
  floor <- sub("x0?$", "", floor)
  true_tables <- grepl("s[0-9]+t$", floor)
  field <- grepl("s[0-9]+f$", floor)
  floor_spec <- sub("[tf]$", "", floor)
  block <- if (grepl("s[0-9]+$", floor_spec)) as.integer(sub(".*s", "", floor_spec)) else NA_integer_
  spec <- sub("s[0-9]+$", "", floor_spec)
  origin <- grepl("o$", spec)
  spec <- sub("o$", "", spec)
  join_beta <- if (grepl("j[0-9]+$", spec)) as.numeric(sub(".*j", "", spec)) else 1
  spec <- sub("j[0-9]+$", "", spec)
  law <- sub("b[0-9]+$", "", spec)
  mismatch_beta <- if (grepl("b[0-9]+$", spec)) as.numeric(sub(".*b", "", spec)) else NULL
  sim <- readRDS(file.path(out, sprintf("kin_r%d_%s_%s.rds", rep, frame, kin)))
  sites <- NULL
  if (!is.na(block)) {
    r <- (sim$demes - 1L) %/% side %/% block
    c <- (sim$demes - 1L) %% side %/% block
    sites <- as.integer(factor(r * side + c))
    names(sites) <- sim$sample_ids
  }
  site_freqs <- NULL
  if (true_tables) {
    # Each site's table: the mean of its sampled demes' true tables.
    landscape <- landscape_for(rep)
    site_freqs <- lapply(sort(unique(sites)), function(k) {
      demes <- unique(sim$demes[sites == k])
      lapply(landscape, function(p) {
        f <- colMeans(p[demes, , drop = FALSE]) + 0.005
        f / sum(f)
      })
    })
  }
  site_coordinates <- NULL
  if (field) {
    # Each site at the mean of its hosts' coordinates: the sampled
    # locations.
    site_coordinates <- apply(sim$coordinates, 2, function(x) tapply(x, sites, mean))
  }
  # The hold is given either way: with known sites its default became 0
  # (ADR-0017), and the earlier floors were fitted with 0.25.
  start <- list(clone_formation_fraction = if (no_hold) 0 else 0.25)
  if (start_kin) {
    start <- list(
      initial_clones = ifelse(sim$kin_kind %in% "clone", sim$kin_set, NA),
      initial_families = ifelse(sim$kin_kind %in% "sibship", sim$kin_set, NA)
    )
  }
  # KIN_NEIGHBOURS in the environment sets the kin moves' partner lists
  # (`kin_neighbours`; unset, the default); give each value its own <out>.
  if (nzchar(Sys.getenv("KIN_NEIGHBOURS"))) {
    start$kin_neighbours <- as.integer(Sys.getenv("KIN_NEIGHBOURS"))
  }
  # DESCENT_SHARE=true in the environment gives each clone of a related
  # group a descent share (`descent_share`, ADR-0017 step 6), and
  # otherwise none, whatever run_mcmc's default; give it its own <out>.
  if ("descent_share" %in% names(formals(run_mcmc))) {
    start$descent_share <- Sys.getenv("DESCENT_SHARE") == "true"
  }
  # OUTCROSS=true lets partial members of a group share an outsider
  # (`outcross`, ADR-0017 step 8); it needs DESCENT_SHARE=true.
  if (Sys.getenv("OUTCROSS") == "true") {
    start$outcross <- TRUE
  }
  if (nzchar(Sys.getenv("PARENT_SIDES"))) {
    start$parent_sides <- Sys.getenv("PARENT_SIDES") == "true"
  }
  if (nzchar(Sys.getenv("SLOT_GROUP_LIMIT"))) {
    start$slot_group_limit <- as.integer(Sys.getenv("SLOT_GROUP_LIMIT"))
  }
  t0 <- Sys.time()
  populations <- if (is.null(sites)) list(num_populations = 1L) else
    list(population_labels = sites, free_origin = origin, site_freqs = site_freqs,
         site_field = field, site_coordinates = site_coordinates,
         kin_table_moves = kin_tables, kin_table_shift = if (no_shift || !field) 0 else 2)
  fit <- do.call(run_mcmc, c(populations, start, list(
    data = sim, is_missing = sim$is_missing, verbose = TRUE,
    clone_sharing = TRUE, clone_families = TRUE,
    group_drift_min = if (grepl("^p", law)) 0.4 else as.numeric(law),
    group_parents = if (grepl("^p", law)) as.integer(sub("^p", "", law)) else 0L,
    founder_mismatch_beta = mismatch_beta,
    family_join_beta = join_beta,
    burnin = as.integer(Sys.getenv("BURNIN", "6000")),
    samples_per_chain = as.integer(Sys.getenv("SAMPLES", "2000")), thin = 5L,
    num_chains = 3L, num_cores = 3L, seed = 100L + rep
  )))
  minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  saveRDS(list(fit = fit, minutes = minutes),
          file.path(out, fit_name(rep, frame, kin, name)))
  cat(sprintf("rep %d %s %s floor %s: %.1f minutes\n", rep, frame, kin, name, minutes))
}

distance_bin <- function(d) {
  cut(d, c(-Inf, 5, 15, 30, 60, Inf),
      labels = c("0-5", "5-15", "15-30", "30-60", "60+"))
}

# Per pair: distance, whether planted kin (and of which kind), whether both
# at the dense site, and post_related.
# post_related per pair, as summarize_shared_clones() gives it (K = 1, so
# no population route), without its per-clone tables, which took about 6
# of a fit's 6 minutes here.
pair_table <- function(fit, sim) {
  n <- length(fit$args$data$sample_ids)
  upper <- moire:::sample_pairs(n)
  related <- moire:::related_matrix(fit$chains, n, TRUE, FALSE)[upper]
  ids <- fit$args$data$sample_ids
  pairs <- data.frame(sample_1 = ids[upper[, 1]], sample_2 = ids[upper[, 2]],
                      post_related = related)
  i <- match(pairs$sample_1, sim$sample_ids)
  j <- match(pairs$sample_2, sim$sample_ids)
  d <- sqrt(rowSums((sim$coordinates[i, , drop = FALSE] -
                       sim$coordinates[j, , drop = FALSE])^2))
  kin <- !is.na(sim$kin_set[i]) & !is.na(sim$kin_set[j]) &
    sim$kin_set[i] == sim$kin_set[j]
  kin[is.na(kin)] <- FALSE
  data.frame(i = i, j = j, distance = d, bin = distance_bin(d), kin = kin,
             kind = ifelse(kin, sim$kin_kind[i], "not kin"),
             dense = sim$dense[i] & sim$dense[j],
             post_related = pairs$post_related)
}

summarize_all <- function() {
  files <- list.files(out, "^kinfit_r\\d+_")
  rows <- list()
  pairs <- list()
  for (f in files) {
    m <- regmatches(f, regexec("kinfit_r(\\d+)_(even|uneven)_(planted|none)_f((?:[0-9.]+|p[23])(?:b[0-9]+)?(?:j[0-9]+)?o?(?:s[0-9]+[tf]?)?(?:x0?)?n?k?)\\.rds", f, perl = TRUE))[[1]]
    rep <- as.integer(m[2]); frame <- m[3]; kin <- m[4]; floor <- m[5]
    x <- readRDS(file.path(out, f))
    sim <- readRDS(file.path(out, sprintf("kin_r%d_%s_%s.rds", rep, frame, kin)))
    coi <- summarize_coi(x$fit)$post_coi_mean
    drift <- unlist(lapply(x$fit$chains, `[[`, "group_drift"))
    pt <- pair_table(x$fit, sim)
    pairs[[f]] <- cbind(rep = rep, frame = frame, kin_data = kin, floor = floor, pt)
    rows[[f]] <- data.frame(
      rep = rep, frame = frame, kin = kin, floor = floor, minutes = x$minutes,
      coi_mae = mean(abs(coi - sim$sample_cois)),
      group_drift = mean(drift),
      not_kin_mean = mean(pt$post_related[!pt$kin]),
      not_kin_over_half = mean(pt$post_related[!pt$kin] > 0.5),
      clone_pairs = if (any(pt$kind == "clone")) mean(pt$post_related[pt$kind == "clone"]) else NA,
      sib_pairs = if (any(pt$kind == "sibship")) mean(pt$post_related[pt$kind == "sibship"]) else NA
    )
  }
  rows <- do.call(rbind, rows)
  pairs <- do.call(rbind, pairs)
  saveRDS(list(rows = rows, pairs = pairs), file.path(out, "kin_summary.rds"))
  cat("Per fit\n")
  print(rows[order(rows$kin, rows$floor, rows$frame, rows$rep), ], digits = 2, row.names = FALSE)
  cat("\nNot-kin pairs: mean post_related by distance (km), pooled over reps\n")
  nk <- pairs[!pairs$kin, ]
  print(round(with(nk, tapply(post_related, list(paste(kin_data, "floor", floor, frame,
                                                        ifelse(dense, "dense", "other")), bin),
                              mean)), 3))
  cat("\nPlanted kin pairs: mean post_related, pooled over reps\n")
  k <- pairs[pairs$kin, ]
  print(round(with(k, tapply(post_related, list(paste("floor", floor, frame), kind), mean)), 3))
}

switch(mode,
  simulate = simulate_rep(as.integer(a[4])),
  fit = fit_one(as.integer(a[4]), a[5], a[6], a[7]),
  summarize = summarize_all()
)
