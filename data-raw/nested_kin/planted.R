# What does the model make of nested kin: the offspring of a member of a
# related group and an outsider (ADR-0017, step 6)? A related group's
# parents are summed out as unrelated draws from its origin's table, and a
# partial member takes background alleles, drawn clone by clone, wherever
# it doesn't take the parents'. So such offspring have two readings, a
# related group of their own (unrelated to the member's) or partial
# members of the member's group (hardly related to each other), and
# neither is right. This plants that case with the truth known.
#
# Each data set is half_relatives.R's stepping-stone landscape (300
# samples, 3 a deme) with two lineage pairs, each in opposite corners:
#
#   lineage A  20 samples nearest a seed sample, carrying 6 clones (7, 5,
#              4, 2, 1 and 1 carriers) that are recombinants of two parents
#              drawn from the seed's deme. m is the first, with 7 carriers.
#   group B    12 samples nearest a seed in the opposite corner, by <arm>:
#     nested3     3 clones (5, 4 and 3 carriers), recombinants of m and X,
#                 one strain drawn from B's seed's deme
#     nested1     the first of those clones, carried by all 12: one
#                 offspring of a member and a local strain, as
#                 half_relatives.R's share 0.5, and the sampler's control
#     unrelated3  3 clones, recombinants of X and a second strain drawn
#                 from B's seed's deme, taking X's allele where nested3's
#                 do: a related group of its own, which nothing should link
#
# True shared descent is 1 within a clone, 0.5 between clones of A, between
# clones of B and between B and m, and 0.25 between B and A's other clones
# (0 between B and A in unrelated3). The arms of one replicate share every
# random draw up to the observed barcodes, so their strains differ only
# where B's clones do. Fitted as half_relatives.R's are, with descent
# shares: demes as known sites, the site field, free origins, two parents.
#
#   Rscript data-raw/nested_kin/planted.R <lib> <out> simulate <rep> <arm>
#   Rscript data-raw/nested_kin/planted.R <lib> <out> fit <rep> <arm>
#   Rscript data-raw/nested_kin/planted.R <lib> <out> summarize
#
# <out> must hold landscape_r<rep>.rds, copied from where it was simulated:
# a landscape doesn't regenerate across machines (design/lessons.md).
# CHAINS (4), BURNIN (6000) and SAMPLES (2000) in the environment set the
# fit. START starts every chain from the planted clones, with B's clones
# in a related group of their own (`own`) or in A's (`joined`), to see
# whether a reading is the posterior's or the start's (give each its own
# <out>). OUTCROSS=true fits with `outcross` (ADR-0017, step 8), so that
# B's clones can be an outcross of A's group (give it its own <out>).
# PARENT_SIDES=false turns the sides off (`parent_sides`) and
# SLOT_GROUP_LIMIT=<k> sets `slot_group_limit`; unset, the build's
# defaults (give each its own <out>).
# summarize prints, per arm, lineage pair and chain:
#
#   held      the model clones carried by each planted clone's samples,
#             how many of those are copies of it (the planted clone's
#             founders at 9 loci of 10 or more: 1 if it is held as one
#             clone, more where the sampler holds it as duplicates), and
#             the share of its samples carrying the most carried one
#   reading   by quarter of the run, the share of steps B's clones are in
#             a group apart from A's (`own`; `own+m` if m's clone is in
#             B's group), all in A's group as one outcross (`outcross`),
#             all in A's group otherwise (`in A`, with their descent
#             share) or some of each (`mixed`)
#   descent   `post_shared_descent` and `post_related` of
#             summarize_shared_clones(), averaged over the pairs of
#             samples of each kind, by chain and pooled, beside the truth
#   split     pairs one chain calls related (`post_related` above 0.5) and
#             another doesn't (below 0.1)
#   false     related pairs among samples that aren't planted kin, a step,
#             and the fit's minutes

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
b_carriers <- c(5L, 4L, 3L)
arms <- c("nested3", "nested1", "unrelated3")
# Seed demes' corners (rows and columns 1 to 3, or 8 to 10), A then B.
corners <- list(list(a = c(1, 1), b = c(8, 8)), list(a = c(1, 8), b = c(8, 1)))

name_of <- function(rep, arm) sprintf("r%d_%s", rep, match.arg(arm, arms))

draw_strain <- function(landscape, deme) {
  vapply(landscape, function(p) sample.int(ncol(p), 1L, prob = p[deme, ]), integer(1))
}

simulate_one <- function(rep, arm) {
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
    picks_a <- matrix(0L, loci, length(a_carriers))
    founders_a <- picks_a
    for (c in seq_along(a_carriers)) {
      picks_a[, c] <- sample.int(2L, loci, replace = TRUE)
      founders_a[, c] <- parents[cbind(seq_len(loci), picks_a[, c])]
      for (i in members[which_clone == c]) strains[[i]][, 1] <- founders_a[, c]
    }
    pair[members] <- k
    role[members] <- "A"
    clone[members] <- which_clone
    # Every arm takes every draw. B's clones take, at each locus, their
    # first parent's allele (m's, or in unrelated3 the second local
    # strain's) or X's.
    m <- founders_a[, 1]
    seed_b <- seed_in(corners[[k]]$b)
    x <- draw_strain(landscape, demes[seed_b])
    second <- draw_strain(landscape, demes[seed_b])
    picks_b <- matrix(sample.int(2L, loci * length(b_carriers), replace = TRUE), loci)
    cluster <- nearest(seed_b, sum(b_carriers))
    cluster <- cluster[sample.int(length(cluster))]
    founders_b <- ifelse(picks_b == 1L, if (arm == "unrelated3") second else m, x)
    which_b <- if (arm == "nested1") rep(1L, length(cluster)) else rep(seq_along(b_carriers), b_carriers)
    for (i in seq_along(cluster)) strains[[cluster[i]]][, 1] <- founders_b[, which_b[i]]
    pair[cluster] <- k
    role[cluster] <- "B"
    clone[cluster] <- which_b
    kept <- unique(which_b)
    truth[[k]] <- list(parents = parents, picks_a = picks_a, founders_a = founders_a,
                       x = x, second = second,
                       picks_b = picks_b[, kept, drop = FALSE],
                       founders_b = founders_b[, kept, drop = FALSE])
  }
  sim <- simulate_data(num_samples = n, allele_freqs = freqs, strains = strains,
                       epsilon_pos = 0.01, epsilon_neg = 0.05, missingness = 0)
  sim$demes <- demes
  sim$coordinates <- xy
  sim$pair <- pair
  sim$role <- role
  sim$planted_clone <- clone
  sim$arm <- arm
  sim$truth <- truth
  saveRDS(sim, file.path(out, sprintf("nested_%s.rds", name_of(rep, arm))))
}

fit_one <- function(rep, arm) {
  sim <- readRDS(file.path(out, sprintf("nested_%s.rds", name_of(rep, arm))))
  sites <- as.integer(factor(sim$demes))
  names(sites) <- sim$sample_ids
  coordinates <- apply(sim$coordinates, 2, function(v) tapply(v, sites, mean))
  chains <- as.integer(Sys.getenv("CHAINS", "4"))
  start <- Sys.getenv("START")
  extra <- list()
  if (nzchar(Sys.getenv("PARENT_SIDES"))) {
    extra$parent_sides <- Sys.getenv("PARENT_SIDES") == "true"
  }
  if (nzchar(Sys.getenv("SLOT_GROUP_LIMIT"))) {
    extra$slot_group_limit <- as.integer(Sys.getenv("SLOT_GROUP_LIMIT"))
  }
  if (nzchar(start)) {
    planted <- !is.na(sim$pair)
    group <- if (match.arg(start, c("own", "joined")) == "own") paste(sim$pair, sim$role) else sim$pair
    extra$initial_clones <- ifelse(planted, paste(sim$pair, sim$role, sim$planted_clone), NA)
    extra$initial_families <- ifelse(planted, group, NA)
  }
  t0 <- Sys.time()
  # The partner lists are off, as they are by default from 4e35378.
  fit <- do.call(run_mcmc, c(list(
    data = sim, is_missing = sim$is_missing, population_labels = sites,
    site_field = TRUE, site_coordinates = coordinates, free_origin = TRUE,
    clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
    descent_share = TRUE, outcross = tolower(Sys.getenv("OUTCROSS", "false")) == "true",
    kin_neighbours = 0L,
    burnin = as.integer(Sys.getenv("BURNIN", "6000")),
    samples_per_chain = as.integer(Sys.getenv("SAMPLES", "2000")), thin = 5L,
    num_chains = chains, num_cores = chains, seed = 100L + rep, verbose = TRUE
  ), extra))
  minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  saveRDS(list(fit = fit, minutes = minutes),
          file.path(out, sprintf("nestedfit_%s.rds", name_of(rep, arm))))
  cat(sprintf("rep %d %s: %.1f minutes\n", rep, arm, minutes))
}

# The share of loci at which two planted clones of a lineage pair carry one
# allele by descent, [clone x clone] over A's clones and then B's, from the
# parent each took at each locus.
true_descent <- function(truth, arm) {
  pa <- truth$picks_a
  pb <- truth$picks_b
  alike <- function(u, v) {
    matrix(vapply(seq_len(ncol(v)), function(j) colMeans(u == v[, j]), numeric(ncol(u))),
           nrow = ncol(u))
  }
  # B's clone has A's clone's allele by descent where it took m's and A's
  # clone took the parent m did.
  as_m <- pa == pa[, 1]
  ab <- if (arm == "unrelated3") {
    matrix(0, ncol(pa), ncol(pb))
  } else {
    matrix(vapply(seq_len(ncol(pb)), function(j) colMeans(as_m & pb[, j] == 1L), numeric(ncol(pa))),
           nrow = ncol(pa))
  }
  out <- rbind(cbind(alike(pa, pa), ab), cbind(t(ab), alike(pb, pb)))
  dimnames(out) <- rep(list(c(paste0("A", seq_len(ncol(pa))), paste0("B", seq_len(ncol(pb))))), 2)
  out
}

readings <- c("own", "own+m", "in A", "mixed", "outcross")

# Per recorded step of a chain, for one lineage pair (`carriers`: each
# planted clone's samples, A's clones first and m first of them;
# `founders`: the planted clones' founders, [locus x clone]):
#   count, cover  per planted clone, the model clones its samples carry
#                 and the share of them carrying the most carried one
#   copies        how many of those model clones have the planted clone's
#                 founders at 9 loci of 10 or more
#   reading       where B's clones' most carried model clones are, against
#                 the group most of A's samples' clones are in: 1 none in
#                 it, 2 none in it and m's clone in B's group, 3 all in
#                 it, 4 some in it, 5 all in it as one outcross
#   b_share       the mean descent share of B's clones in A's group
#   a_share       the mean descent share of A's clones in it
#   b_one         B's clones are in one group
trace_pair <- function(ch, carriers, founders) {
  steps <- length(ch$clone_family)
  of_a <- startsWith(names(carriers), "A")
  count <- matrix(0, steps, length(carriers), dimnames = list(NULL, names(carriers)))
  cover <- count
  copies <- count
  reading <- integer(steps)
  b_share <- rep(NA_real_, steps)
  a_share <- b_share
  b_one <- logical(steps)
  modal <- function(v) if (length(v)) as.integer(names(which.max(table(v)))) else NA_integer_
  for (t in seq_len(steps)) {
    fam <- ch$clone_family[[t]]
    share <- ch$clone_descent_share[[t]]
    held <- lapply(carriers, function(h) unlist(lapply(ch$carried_clones[h], `[[`, t)))
    count[t, ] <- vapply(held, function(v) length(unique(v)), 0)
    drawn <- ch$clone_founders[[t]]
    copies[t, ] <- vapply(seq_along(held), function(c) {
      sum(colMeans(drawn[, unique(held[[c]]), drop = FALSE] == founders[, c]) >= 0.9)
    }, 0)
    top <- vapply(held, modal, 0L)
    cover[t, ] <- mapply(function(v, c, h) sum(v == c) / length(h), held, top, carriers)
    fam_a <- modal(fam[unlist(held[of_a])])
    fam_b <- modal(fam[unlist(held[!of_a])])
    top_fam <- fam[top]
    in_a <- !is.na(top_fam) & !is.na(fam_a) & top_fam == fam_a
    with_m <- !is.na(top_fam[1]) && !is.na(fam_b) && !in_a[1] && top_fam[1] == fam_b
    b_in <- in_a[!of_a]
    reading[t] <- if (all(b_in)) 3L else if (any(b_in)) 4L else if (with_m) 2L else 1L
    if (all(b_in) && !is.null(ch$clone_outcross)) {
      crosses <- ch$clone_outcross[[t]][top[!of_a]]
      if (all(crosses > 0) && length(unique(crosses)) == 1L) reading[t] <- 5L
    }
    if (any(b_in)) b_share[t] <- mean(share[top[!of_a][b_in]])
    if (any(in_a[of_a])) a_share[t] <- mean(share[top[of_a][in_a[of_a]]])
    b_fam <- top_fam[!of_a]
    b_one[t] <- !anyNA(b_fam) && length(unique(b_fam)) == 1L
  }
  list(count = count, cover = cover, copies = copies, reading = reading, b_share = b_share,
       a_share = a_share, b_one = b_one)
}

# Reading shares of 0.05 or more over some steps, as "own 0.62, in A 0.38
# (share 0.50)": the share in brackets is B's clones' descent share.
describe_reading <- function(reading, b_share) {
  freq <- tabulate(reading, length(readings)) / length(reading)
  parts <- vapply(which(freq >= 0.05), function(r) {
    part <- sprintf("%s %.2f", readings[r], freq[r])
    at <- mean(b_share[reading == r], na.rm = TRUE)
    if (is.finite(at)) part <- sprintf("%s (share %.2f)", part, at)
    part
  }, "")
  paste(parts, collapse = ", ")
}

# The kinds of pairs of a lineage pair's samples, as logical vectors over
# the pairs (i, j), with their true shared descent.
pair_kinds <- function(key_i, key_j, arm) {
  a_i <- startsWith(key_i, "A")
  a_j <- startsWith(key_j, "A")
  one <- key_i == key_j
  m <- key_i == "A1" | key_j == "A1"
  between <- a_i != a_j
  linked <- if (arm == "unrelated3") 0 else 1
  list(
    "A, one clone" = list(of = a_i & a_j & one, truth = 1),
    "A - A" = list(of = a_i & a_j & !one, truth = 0.5),
    "  m - other A" = list(of = a_i & a_j & !one & m, truth = 0.5),
    "B, one clone" = list(of = !a_i & !a_j & one, truth = 1),
    "Bi - Bj" = list(of = !a_i & !a_j & !one, truth = 0.5),
    "B - m" = list(of = between & m, truth = 0.5 * linked),
    "B - other A" = list(of = between & !m, truth = 0.25 * linked)
  )
}

summarize_all <- function() {
  files <- list.files(out, "^nestedfit_r\\d+_[a-z0-9]+\\.rds$")
  held <- list()
  by_quarter <- list()
  by_chain <- list()
  by_kind <- list()
  for (f in files) {
    x <- readRDS(file.path(out, f))
    fit <- x$fit
    sim <- readRDS(file.path(out, sub("^nestedfit_", "nested_", f)))
    rep <- as.integer(sub("nestedfit_r(\\d+)_.*", "\\1", f))
    arm <- sim$arm
    ids <- match(fit$args$data$sample_ids, sim$sample_ids)
    pair <- sim$pair[ids]
    role <- sim$role[ids]
    key <- paste0(role, sim$planted_clone[ids])
    n <- length(ids)
    num_chains <- length(fit$chains)
    # Each chain's shared descent and related share, [sample x sample].
    # The chains have equal steps, so their mean is the pooled value.
    pairs <- summarize_shared_clones(fit, merge_chains = FALSE)$pairs
    at <- cbind(match(pairs$sample_1, fit$args$data$sample_ids),
                match(pairs$sample_2, fit$args$data$sample_ids))
    as_matrix <- function(v, r) {
      out <- matrix(0, n, n)
      out[at[pairs$chain == r, ]] <- v[pairs$chain == r]
      out + t(out)
    }
    descent <- lapply(seq_len(num_chains), function(r) as_matrix(pairs$post_shared_descent, r))
    related <- lapply(seq_len(num_chains), function(r) as_matrix(pairs$post_related, r))
    up <- upper.tri(matrix(0, n, n))
    # Planted kin: one lineage pair's samples, and in unrelated3 only A's
    # among themselves and B's among themselves.
    kin <- !is.na(outer(pair, pair, "==")) & outer(pair, pair, "==")
    if (arm == "unrelated3") kin <- kin & outer(role, role, "==")
    false_related <- vapply(related, function(m) sum(m[up & !kin]), 0)
    false_pairs <- vapply(related, function(m) sum(m[up & !kin] > 0.5), 0)
    for (k in sort(unique(stats::na.omit(pair)))) {
      here <- which(pair == k)
      carriers <- split(here, key[here])
      truth <- true_descent(sim$truth[[k]], arm)
      carriers <- carriers[rownames(truth)]
      founders <- cbind(sim$truth[[k]]$founders_a, sim$truth[[k]]$founders_b)
      id <- data.frame(rep = rep, arm = arm, pair = k)
      ij <- which(upper.tri(matrix(0, length(here), length(here))), arr.ind = TRUE)
      i <- here[ij[, 1]]
      j <- here[ij[, 2]]
      kinds <- pair_kinds(key[i], key[j], arm)
      realised <- truth[cbind(key[i], key[j])]
      of_pairs <- function(m) m[cbind(i, j)]
      d <- vapply(descent, of_pairs, numeric(length(i)))
      rel <- vapply(related, of_pairs, numeric(length(i)))
      split_pairs <- apply(rel, 1, max) > 0.5 & apply(rel, 1, min) < 0.1
      for (kind in names(kinds)) {
        of <- kinds[[kind]]$of
        if (!any(of)) next
        by_kind[[length(by_kind) + 1]] <- cbind(id, data.frame(
          kind = kind, pairs = sum(of), truth = kinds[[kind]]$truth,
          realised = mean(realised[of]),
          descent = I(matrix(colMeans(d[of, , drop = FALSE]), 1)),
          descent_pooled = mean(d[of, ]),
          related = I(matrix(colMeans(rel[of, , drop = FALSE]), 1)),
          related_pooled = mean(rel[of, ]), split = sum(split_pairs[of])
        ))
      }
      for (r in seq_len(num_chains)) {
        tr <- trace_pair(fit$chains[[r]], carriers, founders)
        held[[length(held) + 1]] <- cbind(id, data.frame(
          chain = r, clone = names(carriers), carriers = lengths(carriers),
          model_clones = colMeans(tr$count), copies = colMeans(tr$copies),
          cover = colMeans(tr$cover)
        ))
        quarter <- cut(seq_along(tr$reading), 4, labels = FALSE)
        for (q in 1:4) {
          at_q <- quarter == q
          freq <- tabulate(tr$reading[at_q], length(readings)) / sum(at_q)
          by_quarter[[length(by_quarter) + 1]] <- cbind(id, data.frame(
            chain = r, quarter = q, own = freq[1], own_m = freq[2], in_a = freq[3],
            mixed = freq[4], outcross = freq[5], b_share = mean(tr$b_share[at_q], na.rm = TRUE),
            a_share = mean(tr$a_share[at_q], na.rm = TRUE), b_one = mean(tr$b_one[at_q]),
            reading = describe_reading(tr$reading[at_q], tr$b_share[at_q])
          ))
        }
        freq <- tabulate(tr$reading, length(readings)) / length(tr$reading)
        of_b <- !startsWith(names(carriers), "A")
        mean_of <- function(kind) {
          of <- kinds[[kind]]$of
          if (any(of)) mean(d[of, r]) else NA_real_
        }
        by_chain[[length(by_chain) + 1]] <- cbind(id, data.frame(
          chain = r, own = freq[1], own_m = freq[2], in_a = freq[3], mixed = freq[4],
          outcross = freq[5], b_share = mean(tr$b_share, na.rm = TRUE), a_share = mean(tr$a_share, na.rm = TRUE),
          b_one = mean(tr$b_one),
          a_clones = mean(tr$count[, !of_b]), b_clones = mean(tr$count[, of_b]),
          a_copies = mean(tr$copies[, !of_b]), b_copies = mean(tr$copies[, of_b]),
          a_cover = mean(tr$cover[, !of_b]), b_cover = mean(tr$cover[, of_b]),
          a_a = mean_of("A - A"), b_same = mean_of("B, one clone"), bi_bj = mean_of("Bi - Bj"),
          b_m = mean_of("B - m"), b_other_a = mean_of("B - other A"),
          false_related = false_related[r], false_pairs = false_pairs[r], minutes = x$minutes
        ))
      }
    }
    rm(fit, x)
    gc()
  }
  bind <- function(rows) {
    d <- do.call(rbind, rows)
    rownames(d) <- NULL
    d[order(d$rep, match(d$arm, arms), d$pair), ]
  }
  held <- bind(held)
  by_quarter <- bind(by_quarter)
  by_chain <- bind(by_chain)
  by_kind <- bind(by_kind)
  saveRDS(list(held = held, by_quarter = by_quarter, by_chain = by_chain, by_kind = by_kind),
          file.path(out, "nested_summary.rds"))
  options(width = 250)
  show <- function(d, digits = 2) print(d, digits = digits, row.names = FALSE)
  wide <- function(value) {
    w <- stats::reshape(held[c("rep", "arm", "pair", "chain", "clone", value)], direction = "wide",
                        idvar = c("rep", "arm", "pair", "chain"), timevar = "clone")
    names(w) <- sub(paste0(value, "."), "", names(w), fixed = TRUE)
    w
  }
  cat("1. Model clones carried by each planted clone's samples, a step (A5 and A6 have one carrier,\n",
      "   B2 and B3 are absent from nested1)\n", sep = "")
  show(wide("model_clones"))
  cat("\n   Those that are copies of the planted clone (its founders at 9 loci of 10 or more): 1 is\n",
      "   the clone held as one, more is the sampler holding it as duplicates\n", sep = "")
  show(wide("copies"))
  cat("\n   The share of a planted clone's samples carrying its most carried model clone\n")
  show(wide("cover"))
  cat("\n2. B's reading by quarter of the run: the share of steps B's clones are in a group apart\n",
      "   from A's (own; own+m with m's clone in B's group), all in A's group as one outcross\n",
      "   (outcross), all in A's group otherwise (in A, with their descent share) or some of each\n",
      "   (mixed)\n", sep = "")
  quarters <- stats::reshape(by_quarter[c("rep", "arm", "pair", "chain", "quarter", "reading")],
                             direction = "wide", idvar = c("rep", "arm", "pair", "chain"),
                             timevar = "quarter")
  names(quarters) <- sub("reading.", "Q", names(quarters), fixed = TRUE)
  print(quarters, row.names = FALSE, right = FALSE)
  cat("\n   Over the run, with A's clones' descent share in their group (a_share), whether B's\n",
      "   clones are in one group (b_one), copies a planted clone (a_copies, b_copies), and\n",
      "   shared descent by kind of pair\n", sep = "")
  show(by_chain[c("rep", "arm", "pair", "chain", "own", "own_m", "in_a", "mixed", "outcross",
                  "b_share",
                  "a_share", "b_one", "a_copies", "b_copies", "a_a", "b_same", "bi_bj", "b_m",
                  "b_other_a")])
  cat("\n3. Shared descent (post_shared_descent) by kind of pair: the truth, the truth as realised\n",
      "   over the loci, each chain and the chains pooled\n", sep = "")
  flat <- function(value) {
    m <- unclass(by_kind[[value]])
    colnames(m) <- paste0("chain", seq_len(ncol(m)))
    cbind(by_kind[c("rep", "arm", "pair", "kind", "pairs", "truth", "realised")], m,
          pooled = by_kind[[paste0(value, "_pooled")]])
  }
  print(flat("descent"), digits = 2, row.names = FALSE, right = FALSE)
  cat("\n   The share of steps related (post_related), and 4. pairs the chains split on (one above\n",
      "   0.5, another below 0.1)\n", sep = "")
  print(cbind(flat("related"), split = by_kind$split), digits = 2, row.names = FALSE, right = FALSE)
  cat("\n   By arm, over replicates and lineage pairs\n")
  by_arm <- do.call(rbind, lapply(split(by_kind, list(by_kind$kind, by_kind$arm), drop = TRUE), function(s) {
    data.frame(arm = s$arm[1], kind = s$kind[1], lineage_pairs = nrow(s), truth = s$truth[1],
               realised = mean(s$realised), descent = mean(s$descent_pooled),
               chain_min = min(s$descent), chain_max = max(s$descent),
               related = mean(s$related_pooled), split = sum(s$split), pairs = sum(s$pairs))
  }))
  by_arm <- by_arm[order(match(by_arm$arm, arms), match(by_arm$kind, unique(by_kind$kind))), ]
  print(by_arm, digits = 2, row.names = FALSE, right = FALSE)
  cat("\n5. Related pairs among samples that aren't planted kin (in unrelated3, B's with A's too):\n",
      "   their number a step (false_related), those related at over half the steps (false_pairs),\n",
      "   and the fit's minutes\n", sep = "")
  show(unique(by_chain[c("rep", "arm", "chain", "false_related", "false_pairs", "minutes")]), digits = 3)
}

switch(mode,
  simulate = simulate_one(as.integer(a[4]), a[5]),
  fit = fit_one(as.integer(a[4]), a[5]),
  summarize = summarize_all(),
  stop("mode must be simulate, fit or summarize")
)
