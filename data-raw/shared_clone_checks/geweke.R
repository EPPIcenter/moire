# Geweke's (2004) joint-distribution test of the clone-sharing and
# clone-family moves: successive-conditional chains (geweke_probe in
# src/chain_probe.cpp: a sweep given the data, then fresh data given the
# latent genotypes) against draws of family_calibration.R's prior
# simulator, on its setting (K = 1, 30 samples, 10 loci of 5 alleles, its
# priors). A sampler that keeps every conditional leaves the chain's draws
# of the state distributed as the prior, so each summary's mean must agree
# with the simulator's; a gap of several standard errors points at a move.
# The standard error of the chain means comes from the spread between
# chains (batch means), so use several long chains. Run from the package
# root:
#
#   Rscript data-raw/shared_clone_checks/geweke.R <lib> [chains] [sweeps] [families] [prior_draws] [out.rds]
#
# Defaults: 6 chains of 20000 sweeps after 2000 of burn-in, thinned by 10;
# families TRUE (related groups, group drift F); 20000 simulator draws.
# With [families] FALSE the sampler runs clone sharing alone; the simulator
# still draws group founders from group tables, which leaves each founder a
# table draw at the margin, so the means the test compares are unchanged.
# SEED_OFF in the environment shifts the chains' seeds (default 100), so
# that runs saved to [out.rds] can be pooled: the COI rate, and with it the
# clone counts, mix slowly in these chains, and 6 chains give a rough
# standard error.
#
# By default every chain starts from the initialiser on one data set and
# burns in, which sets COI above the observed allele counts; nothing in
# these chains pulls the COI rate back, and it stays high for longer than
# the run (ADR-0016, ticket 13). START=exact starts each chain at its own
# simulator draw, the data drawn from it, without burn-in or adaptation, so
# the chain's draws follow the prior from the first sweep however slowly it
# mixes: use it to read the COI rate and the clone counts. SKIP, a
# comma-separated list of the move names sweep passes its hook ("m",
# "samples", "latent_genotypes", "clone_slots" and so on, in src/mcmc.cpp),
# leaves those moves out, to find which one biases the joint; leave out
# only moves whose variables another move also updates. CORES caps the
# chains run at once (default all).
#
# NUM_POPULATIONS in the environment (default 1) runs the test at K > 1
# with the population-group exchange on (ADR-0016, ticket 16; SKIP=
# group_exchange leaves it out): mixing weights pi ~ Dir(1), labels from
# them, drifts from a fixed Beta(1, 9), the ancestral table flat and
# sampled, each population's table Dir(theta_k p_anc). A clone's carriers
# and a group's clones share one population, a restriction on the product
# of the label, slot, clone and group terms, so the simulator draws those
# together and rejects a draw that breaks it, as it rejects a repeated
# clone; the drifts, tables, F and founders are drawn after. Summaries add
# the occupied populations and the largest one's size. Use START=exact.
#
# SLOT_GROUP_LIMIT=<k> limits the slot move's new clone to k related
# groups (`slot_group_limit`); 1 makes the limit bind wherever a sample
# could join two groups of different scores.
#
# RELOAD in the environment (default 0, none) saves each chain's state
# every that many steps and loads it into a freshly built run, as a resumed
# checkpoint does: a field the checkpoint missed, or a load that changed
# the target, shows as a gap.
#
# The kin moves (`kin_table_moves`, src/kin_tables.cpp) run, as they do
# by default with clone sharing (ADR-0017); KIN=false leaves them out.
# KIN_NEIGHBOURS sets the length of their partner lists (`kin_neighbours`,
# default 20 of the 29 other samples); 3 makes the lists matter. The lists
# are rebuilt with each fresh data set.
#
# RELATED=true runs the related-strains model (family_calibration.R's
# RELATED): each sample's relatedness from its Beta(1, 1) prior, each clone
# it carries a lineage of its own and each other strain one more with
# probability 1 - r (ADR-0014, amended 2026-11-29). Summaries add
# the mean relatedness, and relatedness and COI summed over the samples
# carrying a clone. K = 1 only; use START=exact.
#
# GROUP_PARENTS=2 runs the parent law (ADR-0017, step 1b), and with it
# DESCENT_SHARE=true a descent share for each clone (step 6): the
# simulator draws each clone's level, and the summaries add the partial
# members' rate, their number, their shares' sum and those in groups of
# two or more.
#
# With GROUP_PARENTS=2 each group has a parent likeness h (parent law,
# second version, (c)): the simulator draws it from Beta(LIKENESS_ALPHA,
# LIKENESS_BETA) (default 2 and 3, not flat, so that a move that leaves
# h's prior density out of its ratio shows) and makes the group's two
# parents one genome at each locus with chance h. Summaries add h summed,
# and squared, over the groups of two or more clones, and the report two
# rows that compare each with its exact mean given those groups' count
# (`*_given_groups`: the sum less the count times h's prior mean or
# second moment, whose prior mean is 0, since under the prior h is a draw
# of its Beta whatever the groups).
#
# With GROUP_PARENTS=2 each clone of a group has a side (parent law,
# second version, (b); SIDES=false turns them off): the simulator draws the
# two side rates from Beta(MEMBER_SIDE_ALPHA, MEMBER_SIDE_BETA) and
# Beta(PARTIAL_SIDE_ALPHA, PARTIAL_SIDE_BETA) (defaults (2, 3) and (3, 2),
# not flat and with sides common), each group's members' sides together
# given that no two share one, and each partial member's alone in its
# block and each outcross's on its own; a clone at side m takes parent m's
# allele at every locus. Summaries add both rates and, over the groups of
# two or more clones, the members at a side, the groups with a member at
# each side and the partial units at a side, and the report three rows
# that compare each count with its exact mean given the groups' members
# and units and the rates (`*_given_groups`, mean 0 under the prior).
#
# OUTCROSS=true with GROUP_PARENTS=2 DESCENT_SHARE=true runs outcrosses
# (ADR-0017, step 8; `outcross`): the simulator partitions each group's
# partial members into blocks by a Chinese restaurant process at
# OUTCROSS_CONCENTRATION (default 9, outcross_concentration's), and an
# outcross's clones share one side of the group's parents and one
# outsider's allele at each locus; the start hands the chain the blocks.
# Summaries add the outcrosses and their clones, and the report adds two
# rows that compare each with its exact mean given the clone count
# (`*_given_clones`: the count less that mean, whose prior mean is 0;
# outcross_means.R). At the default concentration outcrosses
# are rare in 30 samples: OUTCROSS_CONCENTRATION=1 and DESCENT_ALPHA=3
# DESCENT_BETA=2 (the partial members' Beta prior, default 2 and 3) make
# them common. The parent law runs at K = 1 only here (NUM_POPULATIONS > 1
# has no known sites), where the table moves rescore a group in full; the
# open sum they keep with free origins is checked by
# data-raw/site_field/geweke.R's `outcross` mode.

a <- commandArgs(trailingOnly = TRUE)
lib <- a[1]
chains <- if (length(a) >= 2) as.integer(a[2]) else 6L
sweeps <- if (length(a) >= 3) as.integer(a[3]) else 20000L
families <- if (length(a) >= 4) as.logical(a[4]) else TRUE
prior_draws <- if (length(a) >= 5) as.integer(a[5]) else 20000L
out <- if (length(a) >= 6) a[6] else NA
burn <- 2000L
thin <- 10L
skip <- strsplit(Sys.getenv("SKIP", ""), ",")[[1]]
reload_every <- as.integer(Sys.getenv("RELOAD", "0"))

# family_calibration.R's setting, prior and simulator, without running it.
source_calibration_setting <- function(lib) {
  exprs <- parse("data-raw/shared_clone_checks/family_calibration.R")
  stop_at <- which(vapply(exprs, function(e) {
    grepl("^if \\(prior_check\\)", deparse(e)[1])
  }, logical(1)))
  env <- globalenv()
  # family_calibration.R reads its own arguments into cores, out and the
  # like; keep this script's.
  own <- mget(ls(env), envir = env)
  assign("commandArgs", function(...) c(lib, "0", "1"), envir = env)
  for (e in exprs[seq_len(max(stop_at) - 1)]) eval(e, env)
  rm("commandArgs", envir = env)
  invisible(list2env(own, envir = env))
}
source_calibration_setting(lib)
source("tests/testthat/helper-probe.R")

num_populations <- as.integer(Sys.getenv("NUM_POPULATIONS", "1"))
if (related && num_populations > 1) stop("RELATED=true runs at K = 1 only")
population_prior <- list(
  population_concentration = 1, drift_alpha = 1, drift_beta = 9,
  hierarchical_drift = FALSE, ancestral_offset = 0, sample_ancestral = TRUE
)
if (num_populations > 1) {
  rlog_dirichlet <- function(alpha) {
    log_gamma <- log(stats::rgamma(length(alpha), alpha + 1)) +
      log(stats::runif(length(alpha))) / alpha
    m <- max(log_gamma)
    log_gamma - (m + log(sum(exp(log_gamma - m))))
  }
  # The K = 1 simulator, draw_truth(), with the population layer.
  draw_truth <- function() {
    k <- num_populations
    repeat {
      lambda <- stats::rgamma(1, prior$mean_coi_shape, scale = prior$mean_coi_scale)
      coi <- rztpois(num_samples, lambda)
      rho <- stats::rbeta(1, prior$clone_fill_alpha, prior$clone_fill_beta)
      gamma <- stats::rgamma(1, prior$clone_concentration_shape,
                             rate = prior$clone_concentration_rate)
      eta <- stats::rbeta(1, prior$founder_mismatch_alpha, prior$founder_mismatch_beta)
      filled <- stats::rbinom(num_samples, pmin(coi, prior$max_shared_clones), rho)
      seats <- crp(sum(filled), gamma)
      carried <- split(seats, factor(rep(seq_len(num_samples), filled),
                                     levels = seq_len(num_samples)))
      log_pi <- rlog_dirichlet(rep(population_prior$population_concentration, k))
      pi <- exp(log_pi)
      z <- sample.int(k, num_samples, replace = TRUE, prob = pi)
      xi <- stats::rbeta(1, prior$family_join_alpha, prior$family_join_beta)
      num_clones <- max(c(0L, seats))
      family <- if (num_clones <= 1) seq_len(num_clones) else
        crp(num_clones, (num_clones - 1) * (1 - xi) / xi)
      if (any(vapply(carried, anyDuplicated, integer(1)) > 0)) next
      clone_pop <- integer(num_clones)
      for (i in seq_len(num_samples)) clone_pop[carried[[i]]] <- z[i]
      one_population <- vapply(seq_len(num_samples), function(i) {
        all(clone_pop[carried[[i]]] == z[i])
      }, logical(1))
      groups_whole <- vapply(split(clone_pop, family), function(x) {
        length(unique(x)) <= 1
      }, logical(1))
      if (all(one_population) && all(groups_whole)) break
    }
    drift <- prior$group_drift_min +
      (prior$group_drift_max - prior$group_drift_min) *
        stats::rbeta(1, prior$group_drift_alpha, prior$group_drift_beta)
    log_p_anc <- lapply(seq_len(num_loci), function(l) rlog_dirichlet(rep(1, num_alleles)))
    p_anc <- lapply(log_p_anc, exp)
    population_drift <- vapply(seq_len(k), function(j) {
      stats::rbeta(1, population_prior$drift_alpha, population_prior$drift_beta)
    }, numeric(1))
    log_tables <- lapply(population_drift, function(f) {
      lapply(p_anc, function(pa) {
        rlog_dirichlet(population_prior$ancestral_offset + (1 - f) / f * pa)
      })
    })
    tables <- lapply(log_tables, function(by_l) lapply(by_l, exp))
    num_families <- max(c(0L, family))
    sizes <- tabulate(family, num_families)
    founders <- matrix(0L, num_loci, num_clones)
    for (l in seq_len(num_loci)) {
      for (cl in seq_len(num_clones)) {
        founders[l, cl] <- sample.int(num_alleles, 1L,
                                      prob = tables[[clone_pop[cl]]][[l]])
      }
      for (g in which(sizes >= 2)) {
        members <- which(family == g)
        p <- tables[[clone_pop[members[1]]]][[l]]
        q <- rdirichlet((1 - drift) / drift * p)
        founders[l, members] <- sample.int(num_alleles, length(members),
                                           replace = TRUE, prob = q)
      }
    }
    list(lambda = lambda, coi = coi, rho = rho, gamma = gamma, eta = eta,
         drift = drift, xi = xi, family = family, r = NULL,
         carried = lapply(carried, as.integer), z = z, pi = pi, log_pi = log_pi,
         population_drift = population_drift, p_anc = p_anc, log_p_anc = log_p_anc,
         tables = tables, log_tables = log_tables,
         freqs = tables[[1]], founders = founders,
         eps_pos = stats::rbeta(num_samples, prior$eps_pos_alpha, prior$eps_pos_beta),
         eps_neg = stats::rbeta(num_samples, prior$eps_neg_alpha, prior$eps_neg_beta))
  }
  # simulate_observations() draws fresh strains from truth$freqs; here from
  # each sample's population's table.
  simulate_observations_k1 <- simulate_observations
  simulate_observations <- function(truth) {
    by_population <- lapply(seq_len(num_populations), function(j) {
      t <- truth
      t$freqs <- truth$tables[[j]]
      simulate_observations_k1(t)
    })
    data <- by_population[[1]]
    latent <- attr(data, "latent")
    for (l in seq_len(num_loci)) {
      for (i in seq_len(num_samples)) {
        own <- by_population[[truth$z[i]]]
        data$data[[l]][[i]] <- own$data[[l]][[i]]
        latent[[l]][[i]] <- attr(own, "latent")[[l]][[i]]
      }
    }
    attr(data, "latent") <- latent
    data
  }
}

# The probe's summaries (ChainProbe::summaries) of a simulator draw.
truth_summaries <- function(truth) {
  ids <- sort(unique(unlist(truth$carried)))
  carriers <- tabulate(unlist(truth$carried), max(c(0L, ids)))
  family <- if (families) truth$family else rep(NA_integer_, length(carriers))
  sizes <- table(family[ids])
  in_2plus <- !is.na(family[ids]) & sizes[as.character(family[ids])] >= 2
  shared <- ids[carriers[ids] >= 2]
  # The probe counts pairs of clones in one group, clones carried once too.
  near <- 0
  if (families && length(ids) >= 2) {
    pairs <- utils::combn(ids, 2)
    same <- family[pairs[1, ]] == family[pairs[2, ]]
    differ <- colSums(truth$founders[, pairs[1, ], drop = FALSE] !=
                        truth$founders[, pairs[2, ], drop = FALSE])
    near <- sum(same & differ <= 1)
  }
  # Sides (GROUP_PARENTS=2): over the groups of two or more clones, the
  # members at a side and the groups with a member at each, and the
  # partial units at a side, each with its exact mean given the rates.
  side_rows <- c(members_sided_2plus = 0, members_sided_expected = 0,
                 members_both_sides_2plus = 0, members_both_sides_expected = 0,
                 partial_sided_2plus = 0, partial_sided_expected = 0)
  if (families && prior$parent_sides) {
    zeta <- truth$member_side_rate
    for (g in as.integer(names(sizes)[sizes >= 2])) {
      in_g <- ids[family[ids] == g]
      members <- in_g[truth$descent[in_g] == 0L]
      n <- length(members)
      if (n > 0) {
        z_n <- (1 - zeta)^n + n * zeta * (1 - zeta)^(n - 1) +
          n * (n - 1) * zeta^2 / 4 * (1 - zeta)^(n - 2)
        two <- if (n >= 2) n * (n - 1) * zeta^2 / 4 * (1 - zeta)^(n - 2) / z_n else 0
        side_rows["members_sided_2plus"] <- side_rows["members_sided_2plus"] +
          sum(truth$side[members] != 0L)
        side_rows["members_sided_expected"] <- side_rows["members_sided_expected"] +
          n * zeta * (1 - zeta)^(n - 1) / z_n + 2 * two
        side_rows["members_both_sides_2plus"] <- side_rows["members_both_sides_2plus"] +
          all(1:2 %in% truth$side[members])
        side_rows["members_both_sides_expected"] <-
          side_rows["members_both_sides_expected"] + two
      }
      partial <- in_g[truth$descent[in_g] != 0L]
      blocks <- truth$outcross[partial]
      units <- partial[blocks == 0L | !duplicated(blocks)]
      side_rows["partial_sided_2plus"] <- side_rows["partial_sided_2plus"] +
        sum(truth$side[units] != 0L)
      side_rows["partial_sided_expected"] <- side_rows["partial_sided_expected"] +
        length(units) * truth$partial_side_rate
    }
  }
  c(clone_fill_rate = truth$rho, clone_concentration = truth$gamma,
    founder_mismatch_rate = truth$eta,
    group_drift = if (families) truth$drift else 0,
    family_joining_rate = if (families) truth$xi else 0,
    coi_rate = truth$lambda, mean_coi = mean(truth$coi),
    filled_slots = sum(lengths(truth$carried)), clones = length(ids),
    shared_clones = length(shared), families_2plus = sum(sizes >= 2),
    clones_in_families_2plus = sum(sizes[sizes >= 2]),
    once_in_families_2plus = sum(in_2plus & carriers[ids] == 1L, na.rm = TRUE),
    founders_at_allele_1 = sum(truth$founders[, ids] == 1L),
    near_duplicates = near,
    occupied_populations = if (is.null(truth$z)) 1 else length(unique(truth$z)),
    largest_population = if (is.null(truth$z)) num_samples else max(table(truth$z)),
    # Descent shares (DESCENT_SHARE=true): the partial members among the
    # clones with carriers, their shares' sum, and those in groups of two
    # or more.
    partial_member_rate = truth$partial_member_rate,
    partial_members = sum(truth$descent[ids] != 0L),
    partial_share_sum = sum(truth$descent[ids] / (prior$descent_share_levels + 1)),
    partial_in_families_2plus = sum(truth$descent[ids] != 0L & in_2plus, na.rm = TRUE),
    outcrosses = length(setdiff(unique(truth$outcross[ids]), 0L)),
    outcross_clones = sum(truth$outcross[ids] != 0L),
    # Relatedness (RELATED=true), and relatedness and COI summed over the
    # samples carrying a clone, which the founders' divisor reads.
    mean_relatedness = if (related) mean(truth$r) else 0,
    relatedness_carriers = if (related) sum(truth$r[lengths(truth$carried) > 0]) else 0,
    coi_carriers = sum(truth$coi[lengths(truth$carried) > 0]),
    # Over the samples carrying two or more clones, where a clone's strain
    # holding a lineage of its own changes the law (ADR-0014, amended
    # 2026-11-29): their relatedness, their strains beyond the clones, and
    # the relatedness of those with such strains.
    relatedness_multi = if (related) sum(truth$r[lengths(truth$carried) >= 2]) else 0,
    extra_strains_multi = sum((truth$coi - lengths(truth$carried))[lengths(truth$carried) >= 2]),
    relatedness_multi_extra = if (related) {
      sum(truth$r[lengths(truth$carried) >= 2 & truth$coi > lengths(truth$carried)])
    } else 0,
    # The probe's two-origins rows, not drawn here (K = 1).
    outsider_local_rate = 0, outsider_local_clones = 0,
    # Parent likeness (GROUP_PARENTS=2), summed and squared over the groups
    # of two or more clones.
    likeness_sum_2plus = if (is.null(truth$likeness)) 0 else
      sum(truth$likeness[as.integer(names(sizes)[sizes >= 2])]),
    likeness_square_sum_2plus = if (is.null(truth$likeness)) 0 else
      sum(truth$likeness[as.integer(names(sizes)[sizes >= 2])]^2),
    member_side_rate = if (families && prior$parent_sides) truth$member_side_rate else 0,
    partial_side_rate = if (families && prior$parent_sides) truth$partial_side_rate else 0,
    side_rows)
}

# Each draw's outcrosses and their clones less their exact means at its
# clone count (outcross_means.R): mean 0 under the prior.
source("data-raw/shared_clone_checks/outcross_means.R")
given_clones <- function(s) {
  if (!prior$outcross) {
    return(cbind(outcrosses_given_clones = 0 * s[, "clones"],
                 outcross_clones_given_clones = 0 * s[, "clones"]))
  }
  outcross_given_clones(s, prior$outcross_concentration, prior$descent_share_alpha,
                        prior$descent_share_beta, prior$family_join_alpha,
                        prior$family_join_beta)
}

# Each draw's parent likeness summed and squared over its groups of two or
# more clones less their exact means given those groups' count: mean 0
# under the prior.
given_groups <- function(s) {
  a <- prior$parent_likeness_alpha
  b <- prior$parent_likeness_beta
  likeness <- prior$group_parents == 2
  cbind(likeness_given_groups = s[, "likeness_sum_2plus"] -
          likeness * a / (a + b) * s[, "families_2plus"],
        likeness_square_given_groups = s[, "likeness_square_sum_2plus"] -
          likeness * a * (a + 1) / ((a + b) * (a + b + 1)) * s[, "families_2plus"],
        members_sided_given_groups = s[, "members_sided_2plus"] -
          s[, "members_sided_expected"],
        members_both_sides_given_groups = s[, "members_both_sides_2plus"] -
          s[, "members_both_sides_expected"],
        partial_sided_given_groups = s[, "partial_sided_2plus"] -
          s[, "partial_sided_expected"])
}

num_summaries <- length(truth_summaries(draw_truth()))
set.seed(1)
draws <- t(vapply(seq_len(prior_draws), function(i) truth_summaries(draw_truth()),
                  numeric(num_summaries)))
draws <- cbind(draws, given_clones(draws), given_groups(draws))

sampler_prior <- if (families) prior else {
  prior[!grepl("^(family|group|descent|outcross)_?", names(prior))]
}
chain_args <- function(data, burnin) {
  do.call(probe_args, c(
    list(data, is_missing = data$is_missing, clone_sharing = TRUE,
         clone_families = families, allow_relatedness = related, max_coi = max_coi,
         burnin = burnin, samples_per_chain = sweeps, thin = thin,
         freq_sampler = Sys.getenv("FREQ_SAMPLER", "nuts"),
         within_chain_threads = as.integer(Sys.getenv("WITHIN_CHAIN_THREADS", "1")),
         kin_table_moves = Sys.getenv("KIN", "true") == "true"),
    if (nzchar(Sys.getenv("KIN_NEIGHBOURS"))) {
      list(kin_neighbours = as.integer(Sys.getenv("KIN_NEIGHBOURS")))
    },
    if (nzchar(Sys.getenv("SLOT_GROUP_LIMIT")) && families) {
      list(slot_group_limit = as.integer(Sys.getenv("SLOT_GROUP_LIMIT")))
    },
    sampler_prior,
    if (num_populations > 1) {
      c(list(num_populations = num_populations),
        population_prior)
    }
  ))
}
# A simulator draw as geweke_probe's `start` (0-based).
start_state <- function(truth, data) {
  num_clones <- ncol(truth$founders)
  family <- if (families) truth$family else rep(NA_integer_, num_clones)
  st <- list(coi = truth$coi, eps_neg = truth$eps_neg, eps_pos = truth$eps_pos,
       latent = lapply(seq_len(num_samples), function(i) {
         lapply(attr(data, "latent"), function(l) as.integer(l[[i]] - 1L))
       }),
       carried = lapply(truth$carried, function(x) as.integer(x - 1L)),
       founders = matrix(as.integer(truth$founders - 1L), num_loci, num_clones),
       family = as.integer(ifelse(is.na(family), -1L, family - 1L)),
       descent = truth$descent, partial_member_rate = truth$partial_member_rate,
       outcross = truth$outcross, likeness = truth$likeness,
       side = truth$side, member_side_rate = truth$member_side_rate,
       partial_side_rate = truth$partial_side_rate,
       freqs = truth$freqs, coi_rate = truth$lambda, rho = truth$rho,
       gamma = truth$gamma, eta = truth$eta,
       group_drift = if (families) truth$drift else 0,
       xi = if (families) truth$xi else 0.5,
       z = if (is.null(truth$z)) NULL else as.integer(truth$z - 1L),
       pi = truth$pi, drift = truth$population_drift, p_anc = truth$p_anc,
       tables = truth$tables, r = truth$r)
  if (!is.null(truth$log_pi)) st$log_pi <- truth$log_pi
  if (!is.null(truth$log_p_anc)) st$log_p_anc <- truth$log_p_anc
  if (!is.null(truth$log_tables)) st$log_tables <- truth$log_tables
  st
}
exact_start <- Sys.getenv("START", "") == "exact"
data <- simulate_observations(draw_truth())
args <- chain_args(data, burn)
started <- Sys.time()
runs <- parallel::mclapply(seq_len(chains), function(k) {
  seed <- as.integer(Sys.getenv("SEED_OFF", "100")) + k
  if (!exact_start) {
    args$seed <- seed
    return(moire:::geweke_probe(args, burn, sweeps, thin, skip = skip,
                                reload_every = reload_every)$summaries)
  }
  set.seed(seed)
  truth <- draw_truth()
  data <- simulate_observations(truth)
  args <- chain_args(data, 1L)
  args$seed <- seed
  moire:::geweke_probe(args, 0L, sweeps, thin, skip = skip,
                       start = start_state(truth, data),
                       reload_every = reload_every)$summaries
  # Chains from exact starts differ in cost, so they are handed out one at
  # a time rather than in blocks per core.
}, mc.cores = as.integer(Sys.getenv("CORES", chains)), mc.preschedule = FALSE)
cat(sprintf("%d chains x %d sweeps (K = %d, families %s, %s start, skipping %s, reloading %s), %.1f minutes\n",
            chains, sweeps, num_populations, families,
            if (exact_start) "exact" else "initialised",
            if (length(skip)) paste(skip, collapse = ", ") else "nothing",
            if (reload_every > 0) paste("every", reload_every, "steps") else "never",
            as.numeric(difftime(Sys.time(), started, units = "mins"))))

runs <- lapply(runs, function(r) cbind(r, given_clones(r), given_groups(r)))
chain_means <- t(vapply(runs, colMeans, numeric(ncol(runs[[1]]))))
quantities <- colnames(draws)
report <- data.frame(
  prior = colMeans(draws[, quantities]),
  prior_se = apply(draws[, quantities], 2, sd) / sqrt(nrow(draws)),
  geweke = colMeans(chain_means[, quantities, drop = FALSE]),
  geweke_se = apply(chain_means[, quantities, drop = FALSE], 2, sd) / sqrt(chains)
)
# The rows given the clone count against their exact mean, 0; the
# simulator's own mean, printed below, checks it.
exact <- grepl("_given_(clones|groups)$", quantities)
simulator_given <- report[exact, c("prior", "prior_se")]
report[exact, c("prior", "prior_se")] <- 0
report$z <- (report$geweke - report$prior) / sqrt(report$prior_se^2 + report$geweke_se^2)
print(report, digits = 4)
if (prior$outcross || prior$group_parents == 2) {
  # (The exact rate means: member_side_rate MEMBER_SIDE_ALPHA / (alpha +
  # beta), partial_side_rate likewise.)
  cat("The simulator against the exact means given the clone or group count (z of its mean against 0):\n")
  print(cbind(simulator_given, z = simulator_given$prior / simulator_given$prior_se), digits = 4)
}
if (!is.na(out)) saveRDS(list(draws = draws, runs = runs, report = report), out)
