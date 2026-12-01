# ADR-0015, check 2, with ADR-0016's related groups: simulation-based
# calibration (Talts et al. 2018) of the group drift F and the family
# joining rate xi, with the clone-sharing parameters and summaries
# calibration.R checks, at K = 1 on small data with clone_sharing = TRUE,
# clone_families = TRUE. Each replicate draws every parameter from the fit's
# own prior, simulates data from them, fits, and records the rank of the
# true value among the thinned posterior draws; calibrated, the ranks are
# uniform. Run from the package root:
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
# is checked against the sampler before ranks are read.
#
# The prior is the model's, including its restriction: a sample cannot hold
# one clone in two slots. The target is the product of the slot, clone
# Chinese restaurant, family Chinese restaurant, founder and other terms,
# restricted to states without such a repeat, unnormalised; its normaliser
# is one constant over the whole state, so drawing from the unrestricted
# product and rejecting a draw with a repeat draws from it exactly. Given
# the slots and the clones they seat, the family terms (related groups by a
# Chinese restaurant process over the clones, group tables and the clones'
# founders) are a normalised conditional that the restriction does not
# touch, so they are drawn after the accepted clone state; the same is true
# of F and xi, which no restricted term involves. That is the rejection of
# the whole product with the unrejectable part drawn once. As in the
# sampler (src/clone_families.cpp, and the enumeration in
# src/chain_probe.cpp):
#
# - every clone, carried once or more, joins a related group, by a Chinese
#   restaurant process with concentration delta = (n - 1)(1 - xi) / xi over
#   the n clones (one group for one);
# - a group of two or more clones has a group table q ~ Dir(theta p) per
#   locus, theta = (1 - F) / F, and its clones' founders are draws from q;
#   a group of one has ADR-0014's founder, a table draw;
# - (F - group_drift_min) / (group_drift_max - group_drift_min) ~
#   Beta(group_drift_alpha, group_drift_beta) and
#   xi ~ Beta(family_join_alpha, family_join_beta).
#
# The clone-sharing setting is calibration.R's (30 samples, 10 loci of 5
# alleles, two slots, rho ~ Beta(2, 2), gamma ~ Gamma(2, 1), eta ~
# Beta(2, 8)), so that its summaries compare directly; the group layer
# changes their prior through the founders. xi is at its default Beta(1, 1),
# which makes groups of two or more common here, where a draw has about 5
# clones, 3 of them shared; F at run_mcmc()'s default, Beta(2, 2) on
# [0.4, 0.9] (ADR-0017's floor). F is ranked on its rescaled scale (ranks
# are unchanged by the rescaling), and reported as "drift". Fresh fits take
# about three times the burn-in to settle (ADR-0016, ticket 04), so fits
# here triple both burn-ins (BURNIN_FACTOR in the environment overrides the
# factor).
#
# Independent strains (allow_relatedness = FALSE, the default here) keep
# the lineage count at m, so a sample's present founders never outnumber
# its lineages; RELATED=true runs related strains (below). Every
# other parameter is drawn from the prior the fit uses: the COI rate from
# its Gamma, COI zero-truncated Poisson, flat allele-frequency tables (K =
# 1), and per-sample error rates from their Betas, scaled as the binary
# observation model scales them (rate * 2 / alleles per allele). All loci
# are marked observed, so a barcode with no calls is data, not missing.
#
# Groups are calibrated through label-free functions of them: the number
# of groups with two or more clones, and the number of shared clones in
# such groups. Founders are calibrated as in calibration.R: the number of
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
  # MEAN_COI_SHAPE in the environment raises the COI rate's prior (mean
  # shape times 0.4), so that more samples carry two clones beside other
  # strains, where the related-strains law turns on the clones.
  mean_coi_shape = as.numeric(Sys.getenv("MEAN_COI_SHAPE", "5")), mean_coi_scale = 0.4,
  eps_pos_alpha = 1, eps_pos_beta = 399,
  eps_neg_alpha = 10, eps_neg_beta = 190,
  clone_fill_alpha = 2, clone_fill_beta = 2,
  clone_concentration_shape = 2, clone_concentration_rate = 1,
  founder_mismatch_alpha = 2, founder_mismatch_beta = 8,
  max_shared_clones = 2L,
  group_drift_alpha = 2, group_drift_beta = 2, group_drift_min = 0.4,
  group_drift_max = 0.9,
  family_join_alpha = 1, family_join_beta = 1,
  # ADR-0017's parent law: GROUP_PARENTS (2 or 3) in the environment draws
  # each group's founders from that many parents instead of a group table.
  group_parents = as.integer(Sys.getenv("GROUP_PARENTS", "0")),
  parent_mismatch_rate = 0.02,
  # ADR-0017, step 6: DESCENT_SHARE=true (with GROUP_PARENTS) gives each
  # clone a descent share, a member's (1 - parent_mismatch_rate) or, for
  # the share of clones `partial_member_rate` draws, one of
  # `descent_share_levels` values evenly spaced inside (0, 1).
  descent_share = Sys.getenv("DESCENT_SHARE", "false") == "true",
  descent_share_alpha = as.numeric(Sys.getenv("DESCENT_ALPHA", "2")),
  descent_share_beta = as.numeric(Sys.getenv("DESCENT_BETA", "3")),
  descent_share_levels = as.integer(Sys.getenv("DESCENT_LEVELS", "9")),
  # ADR-0017, step 8: OUTCROSS=true (with DESCENT_SHARE) partitions each
  # group's partial members into blocks by a Chinese restaurant process
  # at OUTCROSS_CONCENTRATION; a block of two or more is an outcross.
  outcross = Sys.getenv("OUTCROSS", "false") == "true",
  outcross_concentration = as.numeric(Sys.getenv("OUTCROSS_CONCENTRATION", "9")),
  # Parent law, second version, (c): with GROUP_PARENTS=2 each group's
  # parent likeness h ~ Beta(LIKENESS_ALPHA, LIKENESS_BETA), and at each
  # locus its two parents are one genome with chance h. Not flat by
  # default, so that a move that leaves h's prior density out of its ratio
  # shows.
  parent_likeness_alpha = as.numeric(Sys.getenv("LIKENESS_ALPHA", "2")),
  parent_likeness_beta = as.numeric(Sys.getenv("LIKENESS_BETA", "3")),
  # Parent law, second version, (b): with GROUP_PARENTS=2 each clone of a
  # group has a side, * or one parent at every locus (SIDES=false: every
  # side *). A member is at each side with chance zeta / 2, zeta ~
  # Beta(MEMBER_SIDE_ALPHA, MEMBER_SIDE_BETA), its group's members drawn
  # together given that no two share a side; a partial member alone in its
  # block, or an outcross, with chance omega / 2, omega ~
  # Beta(PARTIAL_SIDE_ALPHA, PARTIAL_SIDE_BETA). Defaults (2, 3) and (3, 2)
  # make sides common and their priors not flat, so that a move that
  # drops a side's density shows.
  parent_sides = Sys.getenv("GROUP_PARENTS", "0") == "2" &&
    Sys.getenv("SIDES", "true") == "true",
  member_side_alpha = as.numeric(Sys.getenv("MEMBER_SIDE_ALPHA", "2")),
  member_side_beta = as.numeric(Sys.getenv("MEMBER_SIDE_BETA", "3")),
  partial_side_alpha = as.numeric(Sys.getenv("PARTIAL_SIDE_ALPHA", "3")),
  partial_side_beta = as.numeric(Sys.getenv("PARTIAL_SIDE_BETA", "2"))
)
# RELATED=true runs the related-strains model (allow_relatedness = TRUE):
# each sample's relatedness r ~ Beta(r_alpha, r_beta). Each clone a sample
# carries is a strain with a lineage of its own, carrying its founder with
# probability 1 - eta and otherwise a fresh draw, and each other strain adds
# a lineage with probability 1 - r: d = b + Binom(m - b, 1 - r) lineages at
# a locus, b = max(1, clones carried) (ADR-0014, amended 2026-11-29).
related <- Sys.getenv("RELATED", "false") == "true"
if (related) prior <- c(prior, list(r_alpha = 1, r_beta = 1))
max_coi <- 40
max_eps <- 2
burnin <- 2000
samples <- 5000
thin <- 25
# Applied where this script runs fits, not to `burnin`, which the scripts
# that source this setting read. BURNIN_FACTOR in the environment sets it.
burnin_factor <- as.numeric(Sys.getenv("BURNIN_FACTOR", 3))
# The group drift, on the scale it is ranked on.
rate_name <- "drift"
drift_scale <- function(f) {
  (f - prior$group_drift_min) / (prior$group_drift_max - prior$group_drift_min)
}
true_rate <- function(truth) drift_scale(truth$drift)
chain_rate <- function(chain) drift_scale(chain$group_drift)

# One draw of Dir(alpha), through log Gamma draws, log G(a) = log G(a + 1) +
# log(U) / a: at high F the shapes are small enough for G(a) to underflow.
rdirichlet <- function(alpha) {
  log_gamma <- log(stats::rgamma(length(alpha), alpha + 1)) +
    log(stats::runif(length(alpha))) / alpha
  q <- exp(log_gamma - max(log_gamma))
  q / sum(q)
}

rztpois <- function(n, lambda) {
  # Inverse CDF on (P(0), P(max_coi)]: Poisson on 1..max_coi, the
  # sampler's COI prior (model review, G2).
  u <- stats::runif(n, stats::dpois(0, lambda), stats::ppois(max_coi, lambda))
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
  drift <- prior$group_drift_min +
    (prior$group_drift_max - prior$group_drift_min) *
      stats::rbeta(1, prior$group_drift_alpha, prior$group_drift_beta)
  xi <- stats::rbeta(1, prior$family_join_alpha, prior$family_join_beta)
  # Groups over every clone, at delta(n).
  n <- num_clones
  family <- if (n <= 1) seq_len(n) else crp(n, (n - 1) * (1 - xi) / xi)
  num_families <- max(c(0L, family))
  freqs <- lapply(seq_len(num_loci), function(l) {
    x <- stats::rgamma(num_alleles, 1)
    x / sum(x)
  })
  founders <- matrix(0L, num_loci, num_clones)
  sizes <- tabulate(family, num_families)
  # Each clone's descent level: 0 a member, or j of the levels a share of
  # j / (levels + 1).
  partial_rate <- if (prior$descent_share) {
    stats::rbeta(1, prior$descent_share_alpha, prior$descent_share_beta)
  } else {
    0
  }
  descent <- ifelse(stats::runif(num_clones) < partial_rate,
                    sample.int(prior$descent_share_levels, num_clones, replace = TRUE), 0L)
  if (!prior$descent_share) descent <- integer(num_clones)
  share <- ifelse(descent == 0L, 1 - prior$parent_mismatch_rate,
                  descent / (prior$descent_share_levels + 1))
  # Each clone's outcross: 0, or an id, unique over the groups, shared by
  # the two or more partial members of one block. A clone keeps its level
  # in an outcross, which its founders do not read.
  outcross <- integer(num_clones)
  if (prior$outcross) {
    next_id <- 0L
    for (g in seq_len(num_families)) {
      partial <- which(family == g & descent != 0L)
      if (length(partial) < 2) next
      block <- crp(length(partial), prior$outcross_concentration)
      for (b in which(tabulate(block) >= 2)) {
        next_id <- next_id + 1L
        outcross[partial[block == b]] <- next_id
      }
    }
  }
  # Each group's parent likeness, with two parents (a group of one's too,
  # which its founders do not read).
  likeness <- if (prior$group_parents == 2) {
    stats::rbeta(num_families, prior$parent_likeness_alpha, prior$parent_likeness_beta)
  }
  # Each clone's side (0 for *, 1 or 2), with sides: each group's members
  # together from their product given that no two share a side (a
  # configuration by its weight, then its members uniformly), each partial
  # member alone in its block and each outcross on its own.
  sides <- integer(num_clones)
  member_side_rate <- partial_side_rate <- 0
  if (prior$parent_sides) {
    member_side_rate <- stats::rbeta(1, prior$member_side_alpha, prior$member_side_beta)
    partial_side_rate <- stats::rbeta(1, prior$partial_side_alpha, prior$partial_side_beta)
    zeta <- member_side_rate
    for (g in seq_len(num_families)) {
      members <- which(family == g & descent == 0L)
      n <- length(members)
      if (n > 0) {
        weight <- c(none = (1 - zeta)^n, one = 2 * n * zeta / 2 * (1 - zeta)^(n - 1),
                    two = if (n >= 2) n * (n - 1) * (zeta / 2)^2 * (1 - zeta)^(n - 2) else 0)
        config <- sample.int(3, 1, prob = weight)
        picked <- members[sample.int(n, min(n, config - 1L))]
        if (config == 2) sides[picked] <- sample.int(2, 1)
        if (config == 3) sides[picked] <- 1:2
      }
      for (c in which(family == g & descent != 0L & outcross == 0L)) {
        sides[c] <- if (stats::runif(1) < partial_side_rate) sample.int(2, 1) else 0L
      }
    }
    for (s in setdiff(unique(outcross), 0L)) {
      sides[outcross == s] <- if (stats::runif(1) < partial_side_rate) sample.int(2, 1) else 0L
    }
  }
  for (l in seq_len(num_loci)) {
    p <- freqs[[l]]
    founders[l, ] <- sample.int(num_alleles, num_clones, replace = TRUE, prob = p)
    for (g in which(sizes >= 2)) {
      members <- which(family == g)
      if (prior$group_parents > 0) {
        parents <- sample.int(num_alleles, prior$group_parents, replace = TRUE, prob = p)
        # One genome, with chance h.
        if (prior$group_parents == 2 && stats::runif(1) < likeness[g]) {
          parents[2] <- parents[1]
        }
        fresh <- stats::runif(length(members)) > share[members]
        # A clone at side m takes parent m's allele, at * a parent chosen
        # afresh.
        chosen <- ifelse(sides[members] == 0L,
                         sample.int(prior$group_parents, length(members), replace = TRUE),
                         sides[members])
        founders[l, members] <- ifelse(
          fresh, sample.int(num_alleles, length(members), replace = TRUE, prob = p),
          parents[chosen]
        )
        # An outcross's clones share one side u, its side's parent or at *
        # a parent chosen uniformly, and the outsider's allele X from the
        # table: each is u's or X's, chosen uniformly, or at the parents'
        # mismatch rate a fresh draw.
        for (s in setdiff(unique(outcross[members]), 0L)) {
          cross <- which(outcross == s)
          side <- sides[cross[1]]
          u <- parents[if (side == 0L) sample.int(prior$group_parents, 1L) else side]
          x <- sample.int(num_alleles, 1L, prob = p)
          inherited <- ifelse(stats::runif(length(cross)) < 0.5, u, x)
          founders[l, cross] <- ifelse(
            stats::runif(length(cross)) < prior$parent_mismatch_rate,
            sample.int(num_alleles, length(cross), replace = TRUE, prob = p), inherited
          )
        }
        next
      }
      q <- rdirichlet((1 - drift) / drift * p)
      founders[l, members] <- sample.int(num_alleles, length(members),
                                         replace = TRUE, prob = q)
    }
  }
  list(lambda = lambda, coi = coi, rho = rho, gamma = gamma, eta = eta,
       drift = drift, xi = xi, family = family,
       descent = as.integer(descent), partial_member_rate = partial_rate,
       outcross = outcross, likeness = likeness, side = sides,
       member_side_rate = member_side_rate, partial_side_rate = partial_side_rate,
       carried = lapply(carried, as.integer), freqs = freqs,
       founders = founders,
       eps_pos = stats::rbeta(num_samples, prior$eps_pos_alpha, prior$eps_pos_beta),
       eps_neg = stats::rbeta(num_samples, prior$eps_neg_alpha, prior$eps_neg_beta),
       r = if (related) stats::rbeta(num_samples, prior$r_alpha, prior$r_beta))
}

# The data, with each sample's latent genotype at each locus (1-based
# alleles, [locus][sample]) as the attribute "latent".
simulate_observations <- function(truth) {
  latent <- vector("list", num_loci)
  data <- lapply(seq_len(num_loci), function(l) {
    p <- truth$freqs[[l]]
    latent[[l]] <<- vector("list", num_samples)
    lapply(seq_len(num_samples), function(i) {
      carried_founders <- truth$founders[l, truth$carried[[i]]]
      present <- carried_founders[stats::runif(length(carried_founders)) >= truth$eta]
      # Independent strains: m lineages. Related strains: one per clone
      # carried (at least one), and each other strain one more with
      # probability 1 - r. Either holds every present founder.
      lineages <- if (is.null(truth$r)) {
        truth$coi[i]
      } else {
        base <- max(1L, length(carried_founders))
        base + stats::rbinom(1, truth$coi[i] - base, 1 - truth$r[i])
      }
      fresh <- sample.int(num_alleles, lineages - length(present),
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
# related group of each clone id.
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
         clone_families = TRUE, allow_relatedness = related, max_coi = max_coi,
         verbose = FALSE, seed = seed, ...), prior)
}

# The share of loci at which two shared clones' founders agree, over pairs
# of one group and pairs of different groups: how F couples the founders
# of a group. NA without such a pair.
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
              "groups", prior_draws, cores, prior_draws,
              as.numeric(difftime(Sys.time(), started, units = "mins"))))
  print(report, digits = 4, row.names = FALSE)
  freq <- function(x) round(table(factor(x, levels = 0:6)) / length(x), 4)
  cat("groups of two or more, share of draws at 0..6: simulator, sampler\n")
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
            "groups", nrow(ranks), sum(failed), num_samples, num_loci, num_alleles,
            samples / thin, as.numeric(difftime(Sys.time(), started, units = "mins"))))
cat(sprintf("true shared clones per replicate: median %.0f (range %d to %d); carriers median %.0f\n",
            median(ranks[, "true_shared_clones"]), min(ranks[, "true_shared_clones"]),
            max(ranks[, "true_shared_clones"]), median(ranks[, "true_carriers"])))
cat(sprintf("true groups of two or more: share with at least one %.2f, mean %.2f\n",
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
