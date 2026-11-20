# ADR-0014, check 2: simulation-based calibration (Talts et al. 2018) of
# the clone fill rate rho, the clone concentration gamma, the founder
# mismatch rate eta and the founders, at K = 1 on small data. Each
# replicate draws every parameter from the fit's own prior, simulates data
# from them, fits, and records the rank of the true value among the
# thinned posterior draws; calibrated, the ranks are uniform. Run from the
# package root:
#
#   Rscript data-raw/shared_clone_checks/calibration.R <lib> [replicates] [cores] [out.rds] [earlier.rds ...]
#
# [replicates] is a count (default 300) or a range such as 1001:2000;
# replicate i always uses the same seeds, so ranges extend a run. Ranks
# saved by earlier runs ([earlier.rds ...]) are pooled into the report.
#
# The prior is the model's, including its restriction: a sample cannot hold
# one clone in two slots, so the target is the product of the slot, Chinese
# restaurant and other terms restricted to states without such a repeat,
# unnormalised. Its normaliser is one constant over the whole state, so
# drawing from the unrestricted product and rejecting a draw with a repeat
# draws from it exactly. Two slots per sample and a small clone
# concentration make the restriction bite (about half the draws are
# rejected).
#
# Independent strains (allow_relatedness = FALSE) keep the lineage count at
# m, so a sample's present founders never outnumber its lineages. Every
# other parameter is drawn from the prior the fit uses: the COI rate from
# its Gamma, COI zero-truncated Poisson, flat allele-frequency tables (K =
# 1), and per-sample error rates from their Betas, scaled as the binary
# observation model scales them (rate * 2 / alleles per allele). All loci
# are marked observed, so a barcode with no calls is data, not missing.
#
# Founders are calibrated through label-free functions of them: the number
# of carried clones whose founder is allele 1, summed over loci, and the
# mean frequency of the founders' alleles. The number of shared clones
# (two or more carriers) and of carriers are reported too.

args <- commandArgs(trailingOnly = TRUE)
lib <- args[1]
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
  max_shared_clones = 2L
)
max_coi <- 40
max_eps <- 2
burnin <- 2000
samples <- 5000
thin <- 25

rztpois <- function(n, lambda) {
  # Inverse CDF on (P(0), P(max_coi)]: Poisson on 1..max_coi, the
  # sampler's COI prior (model review, G2).
  u <- stats::runif(n, stats::dpois(0, lambda), stats::ppois(max_coi, lambda))
  pmin(stats::qpois(u, lambda), max_coi)
}

# Seats `n` filled slots at clones by a Chinese restaurant process.
crp <- function(n, gamma) {
  z <- integer(n)
  k <- 0L
  for (i in seq_len(n)) {
    j <- sample.int(k + 1L, 1L, prob = c(tabulate(z[seq_len(i - 1)], k), gamma))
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
  freqs <- lapply(seq_len(num_loci), function(l) {
    x <- stats::rgamma(num_alleles, 1)
    x / sum(x)
  })
  founders <- t(vapply(freqs, function(p) {
    sample.int(num_alleles, max(c(0L, seats)), replace = TRUE, prob = p)
  }, integer(max(c(0L, seats)))))
  if (max(c(0L, seats)) <= 1) founders <- matrix(founders, nrow = num_loci)
  list(lambda = lambda, coi = coi, rho = rho, gamma = gamma, eta = eta,
       carried = lapply(carried, as.integer), freqs = freqs,
       founders = founders,
       eps_pos = stats::rbeta(num_samples, prior$eps_pos_alpha, prior$eps_pos_beta),
       eps_neg = stats::rbeta(num_samples, prior$eps_neg_alpha, prior$eps_neg_beta))
}

simulate_observations <- function(truth) {
  data <- lapply(seq_len(num_loci), function(l) {
    p <- truth$freqs[[l]]
    lapply(seq_len(num_samples), function(i) {
      present <- truth$founders[l, truth$carried[[i]]]
      present <- present[stats::runif(length(present)) >= truth$eta]
      fresh <- sample.int(num_alleles, truth$coi[i] - length(present),
                          replace = TRUE, prob = p)
      latent <- seq_len(num_alleles) %in% c(present, fresh)
      fn <- truth$eps_neg[i] * max_eps / num_alleles
      fp <- truth$eps_pos[i] * max_eps / num_alleles
      called <- ifelse(latent, stats::runif(num_alleles) >= fn,
                       stats::runif(num_alleles) < fp)
      as.integer(called)
    })
  })
  list(data = data, sample_ids = paste0("S", seq_len(num_samples)),
       loci = paste0("L", seq_len(num_loci)),
       is_missing = matrix(FALSE, num_loci, num_samples))
}

# Label-free functions of the clone state at one step: `carried` is a list
# over samples of clone ids, `founders` a loci x clones matrix.
clone_statistics <- function(carried, founders, freqs) {
  ids <- sort(unique(unlist(carried)))
  carriers <- tabulate(unlist(carried), max(c(0L, ids)))
  f <- founders[, ids, drop = FALSE]
  founder_freq <- if (length(ids)) {
    mean(vapply(seq_len(num_loci), function(l) mean(freqs[[l]][f[l, ]]), numeric(1)))
  } else {
    NA_real_
  }
  c(founders_at_allele_1 = sum(f == 1L),
    founder_frequency = founder_freq,
    shared_clones = sum(carriers >= 2),
    carriers = sum(lengths(carried) > 0 &
                     vapply(carried, function(s) any(carriers[s] >= 2), logical(1))))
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
  fit <- do.call(run_mcmc, c(list(
    data, is_missing = data$is_missing, clone_sharing = TRUE,
    allow_relatedness = FALSE, max_coi = max_coi,
    burnin = burnin, samples_per_chain = samples, thin = thin,
    verbose = FALSE, seed = 5000L + rep
  ), prior))
  chain <- fit$chains[[1]]
  steps <- seq_along(chain$clone_fill_rate)
  freq_at <- function(t) lapply(chain$allele_freqs[[1]], function(locus) locus[[t]])
  post <- t(vapply(steps, function(t) {
    clone_statistics(lapply(chain$carried_clones, `[[`, t),
                     chain$clone_founders[[t]], freq_at(t))
  }, numeric(4)))
  true_stats <- clone_statistics(truth$carried, truth$founders, truth$freqs)
  c(rho = rank_of(truth$rho, chain$clone_fill_rate),
    gamma = rank_of(truth$gamma, chain$clone_concentration),
    eta = rank_of(truth$eta, chain$founder_mismatch_rate),
    coi_rate = rank_of(truth$lambda, chain$lam_coi),
    vapply(colnames(post), function(s) rank_of(true_stats[[s]], post[, s]), numeric(1)),
    true_shared_clones = true_stats[["shared_clones"]],
    true_carriers = true_stats[["carriers"]])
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
if (!is.na(out)) saveRDS(ranks, out)
ranks <- do.call(rbind, c(lapply(earlier, readRDS), list(ranks)))

cat(sprintf("%d replicates (%d failed), %d samples x %d loci of %d alleles, %d draws each, %.1f minutes\n",
            nrow(ranks), sum(failed), num_samples, num_loci, num_alleles,
            samples / thin, as.numeric(difftime(Sys.time(), started, units = "mins"))))
cat(sprintf("true shared clones per replicate: median %.0f (range %d to %d); carriers median %.0f\n",
            median(ranks[, "true_shared_clones"]), min(ranks[, "true_shared_clones"]),
            max(ranks[, "true_shared_clones"]), median(ranks[, "true_carriers"])))
quantities <- c("rho", "gamma", "eta", "coi_rate", "founders_at_allele_1",
                "founder_frequency", "shared_clones", "carriers")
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
