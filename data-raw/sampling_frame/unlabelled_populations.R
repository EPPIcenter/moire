# What does fitting one population cost when the samples come from two and
# carry no labels? ADR-0017 infers no populations: its tiers are no
# locations (one population and kin), site labels, and coordinates. This
# is the case that leaves out: a minority of infections from elsewhere
# (imported, say), with nothing to say which. Pooled allele frequencies
# are then wrong for the minority, whose samples share alleles that are
# rare in the pool, which could read as kin and bias COI.
#
# Each data set: 300 hosts, 26 loci of 10 alleles, a <minority> share of
# the hosts from a second population. The two populations' tables are
# Dirichlet draws about one ancestral table at drift <drift> (their F_ST).
# Kin are planted within each population (clones and full sibships), so
# that kept kin can be read beside false kin. Fitted three ways:
#
#   one     one population, no labels: clone sharing, related groups of two
#           parents, descent shares (the model as it is for unlabelled data)
#   labels  the true population of every host given (`population_labels`),
#           free origins: what supplying labels buys
#   k2      two populations inferred (`num_populations = 2`), related
#           groups under the urn, which inferred populations need: what
#           inferring them buys, at the true number
#
#   Rscript data-raw/sampling_frame/unlabelled_populations.R <lib> <out> simulate <rep> <minority> <drift>
#   Rscript data-raw/sampling_frame/unlabelled_populations.R <lib> <out> fit <rep> <minority> <drift> <arm>
#   Rscript data-raw/sampling_frame/unlabelled_populations.R <lib> <out> summarize
#   Rscript data-raw/sampling_frame/unlabelled_populations.R <lib> <out> convergence
#
# CHAINS (4), BURNIN (6000) and SAMPLES (2000) in the environment set the
# fit. summarize prints, per setting and arm: COI error by population;
# false close kin pairs within the majority, within the minority and
# between them (close kin: relatedness 0.3 or more at a step, see
# descent_relatedness.R; under the urn, two samples of one group); the
# planted kin kept; and how the minority's hosts sit in related groups.
# convergence prints, per fit, the split R-hat and bulk ESS over the chains
# of the log-likelihood, the mean COI, the shared clones and the related
# groups, the largest gap between chains in a sample's mean COI (in pooled
# posterior sds), and the sweeps a second of a chain (needs posterior).

a <- commandArgs(trailingOnly = TRUE)
lib <- a[1]
out <- a[2]
mode <- a[3]
suppressMessages(library(moire, lib.loc = lib))
source("data-raw/sampling_frame/descent_relatedness.R")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

num_samples <- 300L
num_loci <- 26L
num_alleles <- 10L
coi_rate <- 1.5
# Planted kin: sets of clones and full sibships, in the majority and, by
# its size, in the minority.
majority_plan <- data.frame(kind = c("clone", "clone", "clone", "sibship", "sibship", "sibship"),
                            size = c(2L, 3L, 4L, 3L, 4L, 5L))
minority_plan <- function(n) {
  if (n >= 60) {
    data.frame(kind = c("clone", "clone", "sibship", "sibship"), size = c(2L, 3L, 3L, 4L))
  } else {
    data.frame(kind = c("clone", "sibship"), size = c(2L, 3L))
  }
}

name_of <- function(rep, minority, drift) {
  sprintf("r%d_m%02d_f%02d", rep, round(100 * minority), round(100 * drift))
}

rdirichlet <- function(alpha) {
  x <- stats::rgamma(length(alpha), alpha)
  x / sum(x)
}

simulate_one <- function(rep, minority, drift) {
  set.seed(5000L + rep)
  ancestral <- lapply(seq_len(num_loci), function(l) rdirichlet(rep(1, num_alleles)))
  theta <- (1 - drift) / drift
  # Floored so that every allele stays possible in both populations.
  tables <- lapply(1:2, function(k) lapply(ancestral, function(p) {
    q <- rdirichlet(theta * p) + 1e-4
    q / sum(q)
  }))
  n_minor <- round(minority * num_samples)
  population <- sample(rep(1:2, c(num_samples - n_minor, n_minor)))
  cois <- simulate_sample_coi(num_samples, coi_rate)
  draw_strain <- function(k) {
    vapply(tables[[k]], function(p) sample.int(num_alleles, 1L, prob = p), integer(1))
  }
  strains <- lapply(seq_len(num_samples), function(i) {
    matrix(replicate(cois[i], draw_strain(population[i])), nrow = num_loci)
  })
  kin_set <- rep(NA_integer_, num_samples)
  kin_kind <- rep(NA_character_, num_samples)
  set_id <- 0L
  for (k in 1:2) {
    plan <- if (k == 1) majority_plan else minority_plan(n_minor)
    for (s in seq_len(nrow(plan))) {
      free <- which(is.na(kin_set) & population == k)
      members <- free[sample.int(length(free), plan$size[s])]
      set_id <- set_id + 1L
      if (plan$kind[s] == "clone") {
        clone <- draw_strain(k)
        for (i in members) strains[[i]][, 1] <- clone
      } else {
        parents <- cbind(draw_strain(k), draw_strain(k))
        for (i in members) {
          pick <- sample.int(2L, num_loci, replace = TRUE)
          strains[[i]][, 1] <- parents[cbind(seq_len(num_loci), pick)]
        }
      }
      kin_set[members] <- set_id
      kin_kind[members] <- plan$kind[s]
    }
  }
  freqs <- lapply(seq_len(num_loci), function(l) {
    p <- (tables[[1]][[l]] + tables[[2]][[l]]) / 2
    names(p) <- paste0("L", l, "_", seq_along(p))
    p
  })
  names(freqs) <- paste0("L", seq_len(num_loci))
  sim <- simulate_data(num_samples = num_samples, allele_freqs = freqs, strains = strains,
                       epsilon_pos = 0.01, epsilon_neg = 0.05, missingness = 0)
  sim$population <- population
  sim$kin_set <- kin_set
  sim$kin_kind <- kin_kind
  sim$tables <- tables
  sim$minority <- minority
  sim$drift <- drift
  # The populations' F_ST as drawn (Hudson's, ratio of averages).
  hw <- vapply(seq_len(num_loci), function(l) {
    mean(c(1 - sum(tables[[1]][[l]]^2), 1 - sum(tables[[2]][[l]]^2)))
  }, 0)
  hb <- vapply(seq_len(num_loci), function(l) 1 - sum(tables[[1]][[l]] * tables[[2]][[l]]), 0)
  sim$fst <- 1 - mean(hw) / mean(hb)
  saveRDS(sim, file.path(out, sprintf("pop_%s.rds", name_of(rep, minority, drift))))
}

fit_one <- function(rep, minority, drift, arm) {
  sim <- readRDS(file.path(out, sprintf("pop_%s.rds", name_of(rep, minority, drift))))
  chains <- as.integer(Sys.getenv("CHAINS", "4"))
  has <- function(option) option %in% names(formals(run_mcmc))
  model <- switch(arm,
    one = c(list(group_parents = 2L), if (has("descent_share")) list(descent_share = TRUE)),
    labels = c(list(population_labels = stats::setNames(sim$population, sim$sample_ids),
                    group_parents = 2L, free_origin = TRUE),
               if (has("descent_share")) list(descent_share = TRUE)),
    k2 = list(num_populations = 2L),
    stop("arm must be one, labels or k2")
  )
  t0 <- Sys.time()
  fit <- do.call(run_mcmc, c(list(
    data = sim, is_missing = sim$is_missing, clone_sharing = TRUE, clone_families = TRUE,
    burnin = as.integer(Sys.getenv("BURNIN", "6000")),
    samples_per_chain = as.integer(Sys.getenv("SAMPLES", "2000")), thin = 5L,
    num_chains = chains, num_cores = chains, seed = 100L + rep, verbose = TRUE
  ), model))
  minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  saveRDS(list(fit = fit, minutes = minutes),
          file.path(out, sprintf("popfit_%s_%s.rds", name_of(rep, minority, drift), arm)))
  cat(sprintf("rep %d minority %.2f drift %.2f %s: %.1f minutes\n", rep, minority, drift, arm, minutes))
}

summarize_all <- function() {
  files <- list.files(out, "^popfit_r\\d+_m\\d+_f\\d+_[a-z0-9]+\\.rds$")
  rows <- list()
  for (f in files) {
    m <- regmatches(f, regexec("popfit_(r\\d+_m\\d+_f\\d+)_([a-z0-9]+)\\.rds", f))[[1]]
    x <- readRDS(file.path(out, f))
    fit <- x$fit
    sim <- readRDS(file.path(out, sprintf("pop_%s.rds", m[2])))
    ids <- match(fit$args$data$sample_ids, sim$sample_ids)
    n <- length(ids)
    pop <- sim$population[ids]
    sets <- sim$kin_set[ids]
    kinds <- sim$kin_kind[ids]
    R <- lapply(fit$chains, chain_relatedness, n = n)
    close <- Reduce(`+`, lapply(R, `[[`, "close")) / length(R)
    linked <- Reduce(`+`, lapply(R, `[[`, "linked")) / length(R)
    # The chains' spread on the close kin calls: pairs one chain calls and
    # another does not.
    split <- sum(Reduce(pmax, lapply(R, function(r) r$close[upper.tri(r$close)])) > 0.5 &
                   Reduce(pmin, lapply(R, function(r) r$close[upper.tri(r$close)])) < 0.1)
    up <- upper.tri(close)
    same <- outer(sets, sets, "==")
    kin <- !is.na(same) & same
    kind <- outer(kinds, kinds, function(u, v) ifelse(u == v, u, NA))
    type <- outer(pop, pop, function(u, v) ifelse(u != v, "between", ifelse(u == 1, "majority", "minority")))
    false_by <- function(mat, which) sum(mat[up & !kin & type == which])
    share_by <- function(which) mean(close[up & !kin & type == which])
    coi <- summarize_coi(fit)$post_coi_mean
    truth <- sim$sample_cois[ids]
    kept <- function(k, p) {
      sel <- up & kin & kind %in% k & type == p
      if (any(sel)) mean(close[sel]) else NA_real_
    }
    # Where the minority's hosts sit: the share of minority pairs in one
    # related group at all.
    rows[[length(rows) + 1]] <- data.frame(
      minority = sim$minority, drift = sim$drift, fst = sim$fst, arm = m[3],
      rep = as.integer(sub("r(\\d+)_.*", "\\1", m[2])),
      coi_mae_major = mean(abs(coi - truth)[pop == 1]), coi_mae_minor = mean(abs(coi - truth)[pop == 2]),
      coi_bias_major = mean((coi - truth)[pop == 1]), coi_bias_minor = mean((coi - truth)[pop == 2]),
      false_major = false_by(close, "majority"), false_minor = false_by(close, "minority"),
      false_between = false_by(close, "between"),
      minor_pairs_close = share_by("minority"), minor_pairs_linked = mean(linked[up & !kin & type == "minority"]),
      clones_major = kept("clone", "majority"), sibs_major = kept("sibship", "majority"),
      clones_minor = kept("clone", "minority"), sibs_minor = kept("sibship", "minority"),
      split_pairs = split, minutes = x$minutes
    )
    rm(fit, x, R)
    gc()
  }
  d <- do.call(rbind, rows)
  d <- d[order(d$minority, d$drift, d$arm, d$rep), ]
  saveRDS(d, file.path(out, "pop_summary.rds"))
  cat("Per fit\n")
  print(d, digits = 3, row.names = FALSE)
  cat("\nBy setting and arm, mean over replicates. false_*: expected false close kin pairs within the\n",
      "majority, within the minority and between them; minor_pairs_*: the share of the minority's\n",
      "pairs that aren't kin called close kin, and in one related group at all\n", sep = "")
  measures <- setdiff(names(d), c("minority", "drift", "arm", "rep"))
  agg <- stats::aggregate(d[measures], d[c("arm", "drift", "minority")], mean, na.rm = TRUE)
  print(agg[order(agg$minority, agg$drift, agg$arm), ], digits = 3, row.names = FALSE)
}

convergence_all <- function() {
  files <- list.files(out, "^popfit_r\\d+_m\\d+_f\\d+_[a-z0-9]+\\.rds$")
  rows <- lapply(files, function(f) {
    m <- regmatches(f, regexec("popfit_r(\\d+)_m(\\d+)_f(\\d+)_([a-z0-9]+)\\.rds", f))[[1]]
    x <- readRDS(file.path(out, f))
    chains <- x$fit$chains
    steps <- length(chains[[1]]$clone_family)
    series <- list(
      llik = function(ch) ch$llik_sample[round(seq(length(ch$llik_sample) / steps, length(ch$llik_sample),
                                                   length.out = steps))],
      coi = function(ch) Reduce(`+`, ch$coi) / length(ch$coi),
      clones = function(ch) vapply(ch$clone_founders, ncol, integer(1)),
      groups = function(ch) vapply(ch$clone_family, function(v) if (length(v)) max(v) else 0L, integer(1))
    )
    stats <- unlist(lapply(names(series), function(s) {
      draws <- sapply(chains, series[[s]])
      stats::setNames(c(posterior::rhat(draws), posterior::ess_bulk(draws)), paste0(c("rhat_", "ess_"), s))
    }))
    coi <- sapply(chains, function(ch) vapply(ch$coi, mean, numeric(1)))
    pooled_sd <- vapply(seq_len(nrow(coi)), function(i) {
      stats::sd(unlist(lapply(chains, function(ch) ch$coi[[i]])))
    }, numeric(1))
    gap <- (apply(coi, 1, max) - apply(coi, 1, min)) / pmax(pooled_sd, 0.1)
    sweeps <- x$fit$args$burnin + x$fit$args$samples_per_chain
    data.frame(minority = as.integer(m[3]) / 100, drift = as.integer(m[4]) / 100, arm = m[5],
               rep = as.integer(m[2]), t(stats), coi_gap_max = max(gap), coi_gap_over_1 = sum(gap > 1),
               minutes = x$minutes, sweeps_per_second = sweeps / (60 * x$minutes))
  })
  d <- do.call(rbind, rows)
  d <- d[order(d$minority, d$drift, d$arm, d$rep), ]
  saveRDS(d, file.path(out, "pop_convergence.rds"))
  cat("Per fit\n")
  print(d, digits = 3, row.names = FALSE)
  cat("\nBy setting and arm: the worst R-hat and the least ESS over replicates, and the mean speed\n")
  worst <- stats::aggregate(d[grep("^rhat_|^coi_gap", names(d))], d[c("arm", "drift", "minority")], max)
  least <- stats::aggregate(d[grep("^ess_", names(d))], d[c("arm", "drift", "minority")], min)
  speed <- stats::aggregate(d[c("minutes", "sweeps_per_second")], d[c("arm", "drift", "minority")], mean)
  agg <- cbind(worst, least[grep("^ess_", names(least))], speed[c("minutes", "sweeps_per_second")])
  print(agg[order(agg$minority, agg$drift, agg$arm), ], digits = 3, row.names = FALSE)
}

switch(mode,
  simulate = simulate_one(as.integer(a[4]), as.numeric(a[5]), as.numeric(a[6])),
  fit = fit_one(as.integer(a[4]), as.numeric(a[5]), as.numeric(a[6]), a[7]),
  summarize = summarize_all(),
  convergence = convergence_all(),
  stop("mode must be simulate, fit, summarize or convergence")
)
