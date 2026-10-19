# ADR-0015, check 2: simulation-based calibration (Talts et al. 2018) of
# the family copying rate phi and the family joining rate xi, with the
# clone-sharing parameters and summaries calibration.R checks, at K = 1 on
# small data with clone_sharing = TRUE, clone_families = TRUE. Each
# replicate draws every parameter from the fit's own prior, simulates data
# from them, fits, and records the rank of the true value among the
# thinned posterior draws; calibrated, the ranks are uniform. Run from the
# package root:
#
#   Rscript data-raw/shared_clone_checks/family_calibration.R <lib> [replicates] [cores] [out.rds] [earlier.rds ...]
#
# [replicates] is a count (default 300) or a range such as 1001:2000;
# replicate i always uses the same seeds, so ranges extend a run. Ranks
# saved by earlier runs ([earlier.rds ...]) are pooled into the report; with
# [replicates] 0 nothing is run and the pooled ranks are saved to [out.rds].
# `--prior N` in place of [replicates] skips the calibration and compares
# N draws of this script's prior with [cores] chains of N steps of the
# sampler with every observation missing (no data), so that the simulator
# is checked against the sampler before ranks are read. On 2026-10-13, at
# N = 60000 with 8 chains, and delta's Gamma prior then in place of xi,
# every summary (rho, gamma, eta, phi, delta, filled slots, clones, shared
# clones, carriers, families of two or more and their clones) agreed to
# within 0.7%.
#
# The prior is the model's, including its restriction: a sample cannot hold
# one clone in two slots. The target is the product of the slot, clone
# Chinese restaurant, family Chinese restaurant, founder and other terms,
# restricted to states without such a repeat, unnormalised; its normaliser
# is one constant over the whole state, so drawing from the unrestricted
# product and rejecting a draw with a repeat draws from it exactly. Given
# the slots and the clones they seat, the family terms (families by a
# Chinese restaurant process over the shared clones, family founders and
# the clones' founders) are a normalised conditional that the restriction
# does not touch, so they are drawn after the accepted clone state; the
# same is true of phi and xi, which no restricted term involves. That
# is the rejection of the whole product with the unrejectable part drawn
# once. As in the sampler (src/clone_families.cpp, and the enumeration in
# src/chain_probe.cpp's family_log_weight):
#
# - only shared clones (two or more carriers) join families, by a Chinese
#   restaurant process with concentration delta = (n - 1)(1 - xi) / xi over
#   the n shared clones (one family for one); a clone carried once is in
#   no family and its founders are table draws;
# - each family has a family founder per locus, a draw from the table, and
#   a clone's founder copies it with probability phi and is otherwise a
#   fresh table draw (which may equal it);
# - phi / family_copy_max ~ Beta(family_copy_alpha, family_copy_beta) and
#   xi ~ Beta(family_join_alpha, family_join_beta).
#
# The clone-sharing setting is calibration.R's (30 samples, 10 loci of 5
# alleles, two slots, rho ~ Beta(2, 2), gamma ~ Gamma(2, 1), eta ~
# Beta(2, 8)), so that its summaries compare directly; the family layer
# changes their prior through the founders. The family hyperparameters
# make the layer matter on this data, where a draw has about 5 clones, 3 of
# them shared: xi at its default Beta(1, 1), which makes families of two or
# more common here; phi / 0.95 ~ Beta(2, 2), wide (sd 0.21 on phi) and off
# the boundaries, where
# the default Beta(4, 2) is tighter and leans on the cap. Phi is ranked on
# its rescaled scale, phi / family_copy_max (ranks are unchanged by the
# rescaling).
#
# Independent strains (allow_relatedness = FALSE) keep the lineage count at
# m, so a sample's present founders never outnumber its lineages. Every
# other parameter is drawn from the prior the fit uses: the COI rate from
# its Gamma, COI zero-truncated Poisson, flat allele-frequency tables (K =
# 1), and per-sample error rates from their Betas, scaled as the binary
# observation model scales them (rate * 2 / alleles per allele). All loci
# are marked observed, so a barcode with no calls is data, not missing.
#
# FAMILY_LAW=urn in the environment puts ADR-0016's urn in place of the
# star, in the fit and the simulator: a family of two or more clones has a
# group table q ~ Dir(theta p) per locus, theta = (1 - F) / F, and its
# clones' founders are draws from q; a family of one has ADR-0014's founder,
# a table draw. Under the urn every clone, carried once or more, is in the
# family process (ADR-0016, ticket 09). F / family_drift_max ~ Beta(family_drift_alpha,
# family_drift_beta) at run_mcmc()'s defaults, Beta(2, 2) on [0, 0.9], and
# F takes phi's place in the report, ranked as F / family_drift_max. Fresh
# urn fits take about three times the star's burn-in to settle (ADR-0016,
# ticket 04), so the urn triples both burn-ins (BURNIN_FACTOR in the
# environment overrides the factor, for either law).
#
# Families are calibrated through label-free functions of them: the number
# of families with two or more clones, and the number of shared clones in
# such families. Founders are calibrated as in calibration.R: the number of
# carried clones whose founder is allele 1, summed over loci, and the mean
# frequency of the founders' alleles. The number of shared clones (two or
# more carriers) and of carriers are reported too.

args <- commandArgs(trailingOnly = TRUE)
lib <- args[1]
prior_check <- length(args) >= 2 && args[2] == "--prior"
if (prior_check) {
  prior_draws <- if (length(args) >= 3) as.integer(args[3]) else 20000L
  # The rest of the command line keeps its places ([cores] third).
  args <- c(args[1], "1", args[-(1:3)])
}
replicates <- if (length(args) >= 2) args[2] else "300"
replicates <- if (grepl(":", replicates)) {
  bounds <- as.integer(strsplit(replicates, ":")[[1]])
  seq(bounds[1], bounds[2])
} else {
  seq_len(as.integer(replicates))
}
cores <- if (length(args) >= 3) as.integer(args[3]) else 8L
out <- if (length(args) >= 4) args[4] else NA
earlier <- if (length(args) >= 5) args[-(1:4)] else character(0)
suppressMessages(library(moire, lib.loc = lib))
options(width = 160)

num_samples <- 30
num_loci <- 10
num_alleles <- 5
prior <- list(
  mean_coi_shape = 5, mean_coi_scale = 0.4,
  eps_pos_alpha = 1, eps_pos_beta = 399,
  eps_neg_alpha = 10, eps_neg_beta = 190,
  clone_fill_alpha = 2, clone_fill_beta = 2,
  clone_concentration_shape = 2, clone_concentration_rate = 1,
  founder_mismatch_alpha = 2, founder_mismatch_beta = 8,
  max_shared_clones = 2L,
  family_copy_alpha = 2, family_copy_beta = 2, family_copy_max = 0.95,
  family_join_alpha = 1, family_join_beta = 1
)
max_coi <- 40
max_eps <- 2
burnin <- 2000
samples <- 5000
thin <- 25
urn <- Sys.getenv("FAMILY_LAW", "star") == "urn"
# Applied where this script runs fits, not to `burnin`, which the scripts
# that source this setting read. BURNIN_FACTOR in the environment sets it.
burnin_factor <- as.numeric(Sys.getenv("BURNIN_FACTOR", if (urn) 3 else 1))
if (urn) {
  prior[c("family_copy_alpha", "family_copy_beta", "family_copy_max")] <- NULL
  prior$family_founder_law <- "urn"
  prior$family_drift_alpha <- 2
  prior$family_drift_beta <- 2
  prior$family_drift_max <- 0.9
}
# The family's founder-law parameter, on the scale it is ranked on.
rate_name <- if (urn) "drift" else "phi"
true_rate <- function(truth) {
  if (urn) truth$drift / prior$family_drift_max else truth$phi / prior$family_copy_max
}
chain_rate <- function(chain) {
  if (urn) {
    chain$family_drift / prior$family_drift_max
  } else {
    chain$family_copying_rate / prior$family_copy_max
  }
}

# One draw of Dir(alpha), through log Gamma draws, log G(a) = log G(a + 1) +
# log(U) / a: at high F the shapes are small enough for G(a) to underflow.
rdirichlet <- function(alpha) {
  log_gamma <- log(stats::rgamma(length(alpha), alpha + 1)) +
    log(stats::runif(length(alpha))) / alpha
  q <- exp(log_gamma - max(log_gamma))
  q / sum(q)
}

rztpois <- function(n, lambda) {
  # Inverse CDF on (P(0), 1], truncated at max_coi as the sampler is.
  u <- stats::runif(n, stats::dpois(0, lambda), 1)
  pmin(stats::qpois(u, lambda), max_coi)
}

# Seats `n` customers at tables by a Chinese restaurant process.
crp <- function(n, concentration) {
  z <- integer(n)
  k <- 0L
  for (i in seq_len(n)) {
    j <- sample.int(k + 1L, 1L, prob = c(tabulate(z[seq_len(i - 1)], k), concentration))
    if (j > k) k <- k + 1L
    z[i] <- j
  }
  z
}

draw_truth <- function() {
  repeat {
    lambda <- stats::rgamma(1, prior$mean_coi_shape, scale = prior$mean_coi_scale)
    coi <- rztpois(num_samples, lambda)
    rho <- stats::rbeta(1, prior$clone_fill_alpha, prior$clone_fill_beta)
    gamma <- stats::rgamma(1, prior$clone_concentration_shape,
                           rate = prior$clone_concentration_rate)
    eta <- stats::rbeta(1, prior$founder_mismatch_alpha, prior$founder_mismatch_beta)
    slots <- pmin(coi, prior$max_shared_clones)
    filled <- stats::rbinom(num_samples, slots, rho)
    seats <- crp(sum(filled), gamma)
    carried <- split(seats, factor(rep(seq_len(num_samples), filled),
                                   levels = seq_len(num_samples)))
    if (all(!vapply(carried, anyDuplicated, integer(1)))) break
  }
  num_clones <- max(c(0L, seats))
  carriers <- tabulate(seats, num_clones)
  shared <- which(carriers >= 2)
  if (urn) {
    drift <- prior$family_drift_max *
      stats::rbeta(1, prior$family_drift_alpha, prior$family_drift_beta)
  } else {
    phi <- prior$family_copy_max *
      stats::rbeta(1, prior$family_copy_alpha, prior$family_copy_beta)
  }
  xi <- stats::rbeta(1, prior$family_join_alpha, prior$family_join_beta)
  # Families over the clones of the family process, at delta(n): under the
  # star the shared clones only, NA for a clone carried once; under the urn
  # every clone.
  in_process <- if (urn) seq_len(num_clones) else shared
  family <- rep(NA_integer_, num_clones)
  n <- length(in_process)
  family[in_process] <- if (n <= 1) seq_len(n) else crp(n, (n - 1) * (1 - xi) / xi)
  num_families <- max(c(0L, family), na.rm = TRUE)
  freqs <- lapply(seq_len(num_loci), function(l) {
    x <- stats::rgamma(num_alleles, 1)
    x / sum(x)
  })
  founders <- matrix(0L, num_loci, num_clones)
  sizes <- tabulate(family, num_families)
  for (l in seq_len(num_loci)) {
    p <- freqs[[l]]
    if (urn) {
      founders[l, ] <- sample.int(num_alleles, num_clones, replace = TRUE, prob = p)
      for (g in which(sizes >= 2)) {
        q <- rdirichlet((1 - drift) / drift * p)
        members <- which(family == g)
        founders[l, members] <- sample.int(num_alleles, length(members),
                                           replace = TRUE, prob = q)
      }
      next
    }
    family_founder <- sample.int(num_alleles, num_families, replace = TRUE, prob = p)
    fresh <- sample.int(num_alleles, num_clones, replace = TRUE, prob = p)
    copies <- !is.na(family) & stats::runif(num_clones) < phi
    founders[l, ] <- ifelse(copies, family_founder[family], fresh)
  }
  list(lambda = lambda, coi = coi, rho = rho, gamma = gamma, eta = eta,
       phi = if (!urn) phi, drift = if (urn) drift, xi = xi, family = family,
       carried = lapply(carried, as.integer), freqs = freqs,
       founders = founders,
       eps_pos = stats::rbeta(num_samples, prior$eps_pos_alpha, prior$eps_pos_beta),
       eps_neg = stats::rbeta(num_samples, prior$eps_neg_alpha, prior$eps_neg_beta))
}

# The data, with each sample's latent genotype at each locus (1-based
# alleles, [locus][sample]) as the attribute "latent".
simulate_observations <- function(truth) {
  latent <- vector("list", num_loci)
  data <- lapply(seq_len(num_loci), function(l) {
    p <- truth$freqs[[l]]
    latent[[l]] <<- vector("list", num_samples)
    lapply(seq_len(num_samples), function(i) {
      present <- truth$founders[l, truth$carried[[i]]]
      present <- present[stats::runif(length(present)) >= truth$eta]
      fresh <- sample.int(num_alleles, truth$coi[i] - length(present),
                          replace = TRUE, prob = p)
      is_latent <- seq_len(num_alleles) %in% c(present, fresh)
      latent[[l]][[i]] <<- which(is_latent)
      fn <- truth$eps_neg[i] * max_eps / num_alleles
      fp <- truth$eps_pos[i] * max_eps / num_alleles
      called <- ifelse(is_latent, stats::runif(num_alleles) >= fn,
                       stats::runif(num_alleles) < fp)
      as.integer(called)
    })
  })
  structure(list(data = data, sample_ids = paste0("S", seq_len(num_samples)),
                 loci = paste0("L", seq_len(num_loci)),
                 is_missing = matrix(FALSE, num_loci, num_samples)),
            latent = latent)
}

# Label-free functions of the clone state at one step: `carried` is a list
# over samples of clone ids, `founders` a loci x clones matrix, `family` the
# family of each clone id (a clone carried once is alone in its own, or NA).
statistic_names <- c("founders_at_allele_1", "founder_frequency",
                     "shared_clones", "carriers", "families_2plus",
                     "clones_in_families_2plus")
clone_statistics <- function(carried, founders, freqs, family) {
  ids <- sort(unique(unlist(carried)))
  carriers <- tabulate(unlist(carried), max(c(0L, ids)))
  f <- founders[, ids, drop = FALSE]
  founder_freq <- if (length(ids)) {
    mean(vapply(seq_len(num_loci), function(l) mean(freqs[[l]][f[l, ]]), numeric(1)))
  } else {
    NA_real_
  }
  sizes <- table(family[ids])
  c(founders_at_allele_1 = sum(f == 1L),
    founder_frequency = founder_freq,
    shared_clones = sum(carriers >= 2),
    carriers = sum(lengths(carried) > 0 &
                     vapply(carried, function(s) any(carriers[s] >= 2), logical(1))),
    families_2plus = sum(sizes >= 2),
    clones_in_families_2plus = sum(sizes[sizes >= 2]))
}

chain_statistics <- function(chain) {
  steps <- seq_along(chain$clone_fill_rate)
  freq_at <- function(t) lapply(chain$allele_freqs[[1]], function(locus) locus[[t]])
  t(vapply(steps, function(t) {
    clone_statistics(lapply(chain$carried_clones, `[[`, t),
                     chain$clone_founders[[t]], freq_at(t), chain$clone_family[[t]])
  }, numeric(length(statistic_names))))
}

fit_args <- function(data, seed, ...) {
  c(list(data, is_missing = data$is_missing, clone_sharing = TRUE,
         clone_families = TRUE, allow_relatedness = FALSE, max_coi = max_coi,
         verbose = FALSE, seed = seed, ...), prior)
}

# The share of loci at which two shared clones' founders agree, over pairs
# of one family and pairs of different families: how phi couples the
# founders of a family. NA without such a pair.
founder_agreement <- function(carried, founders, family) {
  ids <- sort(unique(unlist(carried)))
  carriers <- tabulate(unlist(carried), max(c(0L, ids)))
  shared <- ids[carriers[ids] >= 2]
  if (length(shared) < 2) return(c(same_family_agreement = NA, other_family_agreement = NA))
  pairs <- utils::combn(shared, 2)
  same <- family[pairs[1, ]] == family[pairs[2, ]]
  agree <- colMeans(founders[, pairs[1, ], drop = FALSE] ==
                      founders[, pairs[2, ], drop = FALSE])
  c(same_family_agreement = if (any(same)) mean(agree[same]) else NA,
    other_family_agreement = if (any(!same)) mean(agree[!same]) else NA)
}

if (prior_check) {
  # The simulator's prior against the sampler's with no data. The clone
  # state does not depend on the data's alleles, so any data of the right
  # shape serve; every observation is marked missing. Without data the
  # sampler's tables are draws from their flat prior, as the simulator's
  # are, so the founders' summaries compare too.
  set.seed(1L)
  started <- Sys.time()
  draws <- t(vapply(seq_len(prior_draws), function(i) {
    truth <- draw_truth()
    c(rho = truth$rho, gamma = truth$gamma, eta = truth$eta,
      stats::setNames(true_rate(truth), paste0(rate_name, "_scaled")), xi = truth$xi,
      filled = sum(lengths(truth$carried)), clones = ncol(truth$founders),
      clone_statistics(truth$carried, truth$founders, truth$freqs, truth$family),
      founder_agreement(truth$carried, truth$founders, truth$family))
  }, numeric(9 + length(statistic_names))))
  data <- simulate_observations(draw_truth())
  data$is_missing[] <- TRUE
  fits <- parallel::mclapply(seq_len(cores), function(r) {
    do.call(run_mcmc, fit_args(data, seed = 7000L + r, burnin = 1000 * burnin_factor,
                               samples_per_chain = prior_draws, thin = 1))
  }, mc.cores = cores)
  sampler <- do.call(rbind, lapply(fits, function(fit) {
    chain <- fit$chains[[1]]
    rate <- matrix(chain_rate(chain), dimnames = list(NULL, paste0(rate_name, "_scaled")))
    cbind(rho = chain$clone_fill_rate, gamma = chain$clone_concentration,
          eta = chain$founder_mismatch_rate, rate,
          xi = chain$family_joining_rate,
          filled = Reduce(`+`, lapply(chain$carried_clones, lengths)),
          clones = vapply(chain$clone_founders, ncol, integer(1)),
          chain_statistics(chain),
          t(vapply(seq_along(chain$clone_family), function(t) {
            founder_agreement(lapply(chain$carried_clones, `[[`, t),
                              chain$clone_founders[[t]], chain$clone_family[[t]])
          }, numeric(2))))
  }))
  keep <- colnames(draws)
  report <- data.frame(
    quantity = keep,
    simulator = colMeans(draws[, keep], na.rm = TRUE),
    sampler = colMeans(sampler[, keep], na.rm = TRUE),
    simulator_sd = apply(draws[, keep], 2, sd, na.rm = TRUE),
    sampler_sd = apply(sampler[, keep], 2, sd, na.rm = TRUE)
  )
  report$relative_gap <- report$sampler / report$simulator - 1
  cat(sprintf("%s: %d simulator draws; sampler %d chains x %d steps, no data; %.1f minutes\n",
              if (urn) "urn" else "star", prior_draws, cores, prior_draws,
              as.numeric(difftime(Sys.time(), started, units = "mins"))))
  print(report, digits = 4, row.names = FALSE)
  freq <- function(x) round(table(factor(x, levels = 0:6)) / length(x), 4)
  cat("families of two or more, share of draws at 0..6: simulator, sampler\n")
  print(rbind(simulator = freq(draws[, "families_2plus"]),
              sampler = freq(sampler[, "families_2plus"])))
  quit(save = "no")
}

# Rank of the truth among the draws, ties broken at random.
rank_of <- function(truth, draws) {
  draws <- draws[!is.na(draws)]
  if (is.na(truth) || !length(draws)) return(NA_real_)
  below <- sum(draws < truth)
  ties <- sum(draws == truth)
  (below + sample.int(ties + 1L, 1L) - 1L) / length(draws)
}

replicate_ranks <- function(rep) {
  set.seed(1000L + rep)
  truth <- draw_truth()
  data <- simulate_observations(truth)
  fit <- do.call(run_mcmc, fit_args(data, seed = 5000L + rep,
                                    burnin = burnin * burnin_factor,
                                    samples_per_chain = samples, thin = thin))
  chain <- fit$chains[[1]]
  post <- chain_statistics(chain)
  true_stats <- clone_statistics(truth$carried, truth$founders, truth$freqs,
                                 truth$family)
  c(rho = rank_of(truth$rho, chain$clone_fill_rate),
    gamma = rank_of(truth$gamma, chain$clone_concentration),
    eta = rank_of(truth$eta, chain$founder_mismatch_rate),
    stats::setNames(rank_of(true_rate(truth), chain_rate(chain)), rate_name),
    xi = rank_of(truth$xi, chain$family_joining_rate),
    coi_rate = rank_of(truth$lambda, chain$lam_coi),
    vapply(colnames(post), function(s) rank_of(true_stats[[s]], post[, s]), numeric(1)),
    true_shared_clones = true_stats[["shared_clones"]],
    true_carriers = true_stats[["carriers"]],
    true_families_2plus = true_stats[["families_2plus"]])
}

started <- Sys.time()
ranks <- parallel::mclapply(replicates, function(rep) {
  tryCatch(replicate_ranks(rep), error = function(e) {
    message(sprintf("replicate %d: %s", rep, conditionMessage(e)))
    NULL
  })
}, mc.cores = cores)
failed <- vapply(ranks, is.null, logical(1))
ranks <- do.call(rbind, ranks[!failed])
if (!is.na(out) && length(replicates)) saveRDS(ranks, out)
ranks <- do.call(rbind, c(lapply(earlier, readRDS), list(ranks)))
if (!is.na(out) && !length(replicates)) saveRDS(ranks, out)

cat(sprintf("%s: %d replicates (%d failed), %d samples x %d loci of %d alleles, %d draws each, %.1f minutes\n",
            if (urn) "urn" else "star", nrow(ranks), sum(failed), num_samples, num_loci, num_alleles,
            samples / thin, as.numeric(difftime(Sys.time(), started, units = "mins"))))
cat(sprintf("true shared clones per replicate: median %.0f (range %d to %d); carriers median %.0f\n",
            median(ranks[, "true_shared_clones"]), min(ranks[, "true_shared_clones"]),
            max(ranks[, "true_shared_clones"]), median(ranks[, "true_carriers"])))
cat(sprintf("true families of two or more: share with at least one %.2f, mean %.2f\n",
            mean(ranks[, "true_families_2plus"] >= 1), mean(ranks[, "true_families_2plus"])))
quantities <- c("rho", "gamma", "eta", rate_name, "xi", "coi_rate",
                statistic_names)
report <- do.call(rbind, lapply(quantities, function(q) {
  u <- ranks[, q]
  u <- u[!is.na(u)]
  # Ranks lie on a grid of draws + 1 points; jitter within a cell for KS.
  jittered <- pmin(u + stats::runif(length(u), 0, 1 / (samples / thin)), 1)
  bins <- table(cut(u, seq(0, 1, length.out = 11), include.lowest = TRUE))
  data.frame(
    quantity = q, replicates = length(u),
    rank_mean = mean(u), rank_sd = sd(u),
    ks_p = suppressWarnings(stats::ks.test(jittered, "punif")$p.value),
    chisq_p = suppressWarnings(stats::chisq.test(bins)$p.value),
    bins = paste(as.integer(bins), collapse = " ")
  )
}))
print(report, digits = 3, row.names = FALSE)
cat("(uniform ranks: mean 0.5, sd 0.289)\n")
