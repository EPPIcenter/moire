# Does discrete population structure follow the sampling frame?
#
# One stepping-stone landscape (stepping_stone.R: isolation by distance,
# no discrete populations) is sampled two ways: `even`, three hosts per
# deme, and `uneven`, half the hosts from one deme and its four neighbours
# and the rest spread over the other demes. Each data set is fitted at
# K = 1, at K = 8, and with the spatial frequency surface (ADR-0012). The
# question is whether K = 8 finds populations where the sampling is dense,
# and whether the surface's frequencies hold across frames. Run from the
# package root:
#
#   Rscript data-raw/sampling_frame/sampling_frame.R <lib> <out> simulate <rep>
#   Rscript data-raw/sampling_frame/sampling_frame.R <lib> <out> fit <rep> <frame> <model>
#   Rscript data-raw/sampling_frame/sampling_frame.R <lib> <out> summarize
#
# <frame> is even or uneven; <model> is k1, k8, spatial or groups (K = 1
# with related groups, ADR-0016). run.sh runs the lot; groups.sh the
# related-groups fits.

a <- commandArgs(trailingOnly = TRUE)
lib <- a[1]
out <- a[2]
mode <- a[3]
suppressMessages(library(moire, lib.loc = lib))
source("data-raw/sampling_frame/stepping_stone.R")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

side <- 10L
spacing <- 10 # km between neighbouring demes
num_samples <- 300L
dense_deme <- 3L * side + 4L # row 3, column 4 (1-based), off-centre

neighbours <- function(d) {
  r <- (d - 1) %/% side
  c <- (d - 1) %% side
  nb <- c(if (r > 0) d - side, if (r < side - 1) d + side,
          if (c > 0) d - 1, if (c < side - 1) d + 1)
  nb
}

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

simulate_rep <- function(rep) {
  set.seed(1000L + rep)
  landscape <- simulate_landscape(side = side, size = 100L, migration = 0.05,
                                  mutation = 1e-3, num_loci = 26L,
                                  num_alleles = 10L, generations = 4000L)
  xy <- deme_coordinates(side, spacing)
  for (frame in c("even", "uneven")) {
    demes <- sample_demes(frame)
    freqs <- lapply(seq_along(landscape), function(l) {
      p <- landscape[[l]][demes, , drop = FALSE]
      colnames(p) <- paste0("L", l, "_", seq_len(ncol(p)))
      p
    })
    names(freqs) <- paste0("L", seq_along(freqs))
    sim <- simulate_data(
      num_samples = length(demes), allele_freqs = freqs,
      sample_cois = simulate_sample_coi(length(demes), coi_rate = 1.5),
      internal_relatedness = rep(0, length(demes)),
      epsilon_pos = 0.01, epsilon_neg = 0.05, missingness = 0
    )
    sim$demes <- demes
    sim$coordinates <- xy[demes, , drop = FALSE]
    sim$dense <- demes %in% c(dense_deme, neighbours(dense_deme))
    saveRDS(sim, file.path(out, sprintf("sim_r%d_%s.rds", rep, frame)))
  }
  saveRDS(landscape, file.path(out, sprintf("landscape_r%d.rds", rep)))
}

fit_one <- function(rep, frame, model) {
  sim <- readRDS(file.path(out, sprintf("sim_r%d_%s.rds", rep, frame)))
  common <- list(
    data = sim, is_missing = sim$is_missing, verbose = FALSE,
    burnin = as.integer(Sys.getenv("BURNIN", "2000")),
    samples_per_chain = as.integer(Sys.getenv("SAMPLES", "1000")), thin = 2L,
    num_chains = 3L, num_cores = 3L, seed = 100L + rep
  )
  extra <- switch(model,
    k1 = list(num_populations = 1L),
    k8 = list(num_populations = 8L),
    spatial = list(spatial = TRUE, coordinates = sim$coordinates),
    # Related groups need about three times the burn-in (status.md).
    groups = list(num_populations = 1L, clone_sharing = TRUE,
                  clone_families = TRUE,
                  burnin = as.integer(Sys.getenv("BURNIN", "6000")),
                  samples_per_chain = as.integer(Sys.getenv("SAMPLES", "2000")),
                  thin = 5L)
  )
  common <- common[setdiff(names(common), names(extra))]
  t0 <- Sys.time()
  fit <- do.call(run_mcmc, c(common, extra))
  minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  saveRDS(list(fit = fit, minutes = minutes),
          file.path(out, sprintf("fit_r%d_%s_%s.rds", rep, frame, model)))
  cat(sprintf("rep %d %s %s: %.1f minutes\n", rep, frame, model, minutes))
}

# Per sample, the posterior mean frequency table it is scored under, per
# locus (samples x alleles).
sample_tables <- function(fit, sim, model) {
  num_loci <- length(sim$allele_freqs)
  if (model == "spatial") {
    demes <- sort(unique(sim$demes))
    grid <- deme_coordinates(side, spacing)[demes, , drop = FALSE]
    surf <- summarize_spatial_field(fit, grid = grid)
    return(lapply(seq_len(num_loci), function(l) {
      surf$frequency[[l]][match(sim$demes, demes), , drop = FALSE]
    }))
  }
  lapply(seq_len(num_loci), function(l) {
    acc <- 0
    steps <- 0
    for (chain in fit$chains) {
      labels <- do.call(cbind, chain$population_labels) # steps x samples
      for (s in seq_len(nrow(labels))) {
        tab <- do.call(rbind, lapply(chain$allele_freqs, function(k) k[[l]][[s]]))
        acc <- acc + tab[labels[s, ], , drop = FALSE]
        steps <- steps + 1
      }
    }
    acc / steps
  })
}

# Half the L1 distance between estimated and true tables, averaged over
# loci, per sample.
frequency_error <- function(tables, sim) {
  per_locus <- sapply(seq_along(tables), function(l) {
    0.5 * rowSums(abs(tables[[l]] - sim$allele_freqs[[l]]))
  })
  rowMeans(per_locus)
}

# Share of steps, over chains, at which two samples share a population.
co_population <- function(fit) {
  acc <- 0
  steps <- 0
  for (chain in fit$chains) {
    labels <- do.call(cbind, chain$population_labels)
    for (s in seq_len(nrow(labels))) {
      acc <- acc + outer(labels[s, ], labels[s, ], "==")
      steps <- steps + 1
    }
  }
  acc / steps
}

# Each chain's populations over its second half: sizes, share from the
# dense site, distinct demes and spread (mean km from the centroid).
chain_populations <- function(fit, sim) {
  do.call(rbind, lapply(seq_along(fit$chains), function(i) {
    labels <- do.call(cbind, fit$chains[[i]]$population_labels)
    labels <- labels[(nrow(labels) %/% 2):nrow(labels), , drop = FALSE]
    modal <- apply(labels, 2, function(x) as.integer(names(which.max(table(x)))))
    do.call(rbind, lapply(sort(unique(modal)), function(k) {
      m <- modal == k
      xy <- sim$coordinates[m, , drop = FALSE]
      centre <- colMeans(xy)
      data.frame(chain = i, population = k, n = sum(m),
                 dense_share = mean(sim$dense[m]),
                 demes = length(unique(sim$demes[m])),
                 spread_km = mean(sqrt(rowSums(sweep(xy, 2, centre)^2))))
    }))
  }))
}

distance_bins <- function(d) {
  cut(d, c(-1, 0, 10, 25, 50, 80, 130),
      labels = c("same deme", "10", "11-25", "26-50", "51-80", "81+"))
}

# Mean post_related by distance bin, for pairs both at the dense site, both
# in the sparse part, and all pairs. Also the share of pairs with
# post_related above 0.5.
related_by_distance <- function(fit, sim) {
  pairs <- summarize_shared_clones(fit)$pairs
  i <- match(pairs$sample_1, sim$sample_ids)
  j <- match(pairs$sample_2, sim$sample_ids)
  d <- sqrt(rowSums((sim$coordinates[i, , drop = FALSE] -
                     sim$coordinates[j, , drop = FALSE])^2))
  bins <- distance_bins(d)
  do.call(rbind, lapply(c("dense", "sparse", "all"), function(pair) {
    keep <- switch(pair, dense = sim$dense[i] & sim$dense[j],
                   sparse = !sim$dense[i] & !sim$dense[j], all = TRUE)
    v <- tapply(pairs$post_related[keep], bins[keep], mean)
    data.frame(pairs = pair, bin = names(v), post_related = as.numeric(v))
  }))
}

# Posterior groups present in at least half the steps with two or more
# carriers: carriers, demes, spread and dense-site share.
posterior_groups <- function(fit, sim) {
  sc <- summarize_shared_clones(fit)
  g <- sc$groups[sc$groups$carriers >= 2 & sc$groups$post_present >= 0.5, ]
  if (nrow(g) == 0) {
    return(data.frame(group = NA, carriers = 0, group_share = NA, demes = NA,
                      spread_km = NA, dense_share = NA))
  }
  do.call(rbind, lapply(g$group, function(k) {
    gc <- sc$group_carriers
    ids <- gc$sample_id[gc$group == k & gc$post_carriage >= 0.5]
    m <- match(ids, sim$sample_ids)
    xy <- sim$coordinates[m, , drop = FALSE]
    data.frame(group = k, carriers = length(m),
               group_share = g$group_share[g$group == k],
               demes = length(unique(sim$demes[m])),
               spread_km = mean(sqrt(rowSums(sweep(xy, 2, colMeans(xy))^2))),
               dense_share = mean(sim$dense[m]))
  }))
}

summarize_all <- function() {
  files <- list.files(out, "^fit_r.*\\.rds$")
  rows <- list()
  pops <- list()
  copop <- list()
  related <- list()
  grp <- list()
  for (f in files) {
    parts <- regmatches(f, regexec("fit_r(\\d+)_(\\w+?)_(\\w+)\\.rds", f))[[1]]
    rep <- as.integer(parts[2]); frame <- parts[3]; model <- parts[4]
    x <- readRDS(file.path(out, f))
    sim <- readRDS(file.path(out, sprintf("sim_r%d_%s.rds", rep, frame)))
    err <- frequency_error(sample_tables(x$fit, sim, model), sim)
    coi <- summarize_coi(x$fit)
    coi_mean <- coi$post_coi_mean
    rows[[f]] <- data.frame(
      rep = rep, frame = frame, model = model, minutes = round(x$minutes, 1),
      freq_err_dense = mean(err[sim$dense]),
      freq_err_sparse = mean(err[!sim$dense]),
      coi_mae = mean(abs(coi_mean - sim$sample_cois)),
      ell_km = if (model == "spatial") summarize_spatial_field(x$fit)$length_mean else NA
    )
    if (model == "groups") {
      rel <- related_by_distance(x$fit, sim)
      related[[f]] <- cbind(rep = rep, frame = frame, rel)
      grp[[f]] <- cbind(rep = rep, frame = frame, posterior_groups(x$fit, sim))
    }
    if (model == "k8") {
      pops[[f]] <- cbind(rep = rep, frame = frame, chain_populations(x$fit, sim))
      cp <- co_population(x$fit)
      d <- as.matrix(dist(sim$coordinates))
      both_dense <- outer(sim$dense, sim$dense, "&")
      both_sparse <- outer(!sim$dense, !sim$dense, "&")
      up <- upper.tri(d)
      bins <- cut(d, c(-1, 0, 10, 25, 50, 80, 130),
                  labels = c("same deme", "10", "11-25", "26-50", "51-80", "81+"))
      for (pair in c("dense", "sparse", "all")) {
        keep <- up & switch(pair, dense = both_dense, sparse = both_sparse, all = TRUE)
        v <- tapply(cp[keep], bins[keep], mean)
        copop[[paste(f, pair)]] <- data.frame(rep = rep, frame = frame, pairs = pair,
                                              bin = names(v), co_population = as.numeric(v))
      }
    }
  }
  rows <- do.call(rbind, rows)
  pops <- do.call(rbind, pops)
  copop <- do.call(rbind, copop)
  related <- do.call(rbind, related)
  grp <- do.call(rbind, grp)
  saveRDS(list(fits = rows, populations = pops, co_population = copop,
               related = related, groups = grp),
          file.path(out, "summary.rds"))
  options(width = 140)
  cat("Frequency error (half L1 to the true deme table, mean over loci and samples), COI error, minutes\n")
  print(rows[order(rows$rep, rows$frame, rows$model), ], digits = 3, row.names = FALSE)
  if (!is.null(pops)) {
    cat("\nK = 8 populations of 5 or more samples, by chain (modal labels, second half)\n")
    print(pops[pops$n >= 5, ], digits = 2, row.names = FALSE)
    cat("\nK = 8 co-population probability by distance (km)\n")
    wide <- stats::reshape(copop, idvar = c("rep", "frame", "pairs"), timevar = "bin",
                           direction = "wide")
    names(wide) <- sub("co_population.", "", names(wide))
    print(wide[order(wide$pairs, wide$rep, wide$frame), ], digits = 2, row.names = FALSE)
  }
  if (!is.null(related)) {
    cat("\nRelated groups (K = 1): mean post_related by distance (km)\n")
    wide <- stats::reshape(related, idvar = c("rep", "frame", "pairs"), timevar = "bin",
                           direction = "wide")
    names(wide) <- sub("post_related.", "", names(wide))
    print(wide[order(wide$pairs, wide$rep, wide$frame), ], digits = 2, row.names = FALSE)
    cat("\nRelated groups (K = 1): posterior groups of 2 or more carriers\n")
    print(grp, digits = 2, row.names = FALSE)
  }
}

switch(mode,
  simulate = simulate_rep(as.integer(a[4])),
  fit = fit_one(as.integer(a[4]), a[5], a[6]),
  summarize = summarize_all()
)
