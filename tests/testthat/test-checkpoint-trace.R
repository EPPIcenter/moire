# Exact checkpoint save/load and Chain::canonicalize() verification
# (src/state_io.h, src/checkpoint.cpp).

first_field_diff <- function(a, b, prefix = "") {
  if (identical(a, b)) {
    return(NULL)
  }
  if (is.list(a) && is.list(b)) {
    na <- names(a)
    nb <- names(b)
    if (!identical(na, nb)) {
      return(paste0(if (nzchar(prefix)) paste0(prefix, ": ") else "", "names differ"))
    }
    if (length(a) != length(b)) {
      return(paste0(if (nzchar(prefix)) paste0(prefix, ": ") else "", "lengths differ"))
    }
    for (i in seq_along(a)) {
      label <- if (!is.null(na) && nzchar(na[[i]])) {
        if (nzchar(prefix)) paste0(prefix, "$", na[[i]]) else na[[i]]
      } else {
        paste0(prefix, "[[", i, "]]")
      }
      sub <- first_field_diff(a[[i]], b[[i]], label)
      if (!is.null(sub)) {
        return(sub)
      }
    }
  }
  if (nzchar(prefix)) prefix else "<root>"
}

first_trace_diff <- function(trace) {
  n <- length(trace$in_place)
  for (s in seq_len(n)) {
    diff_path <- first_field_diff(trace$in_place[[s]], trace$resumed[[s]])
    if (!is.null(diff_path)) {
      return(list(sweep = s, field = diff_path))
    }
  }
  NULL
}

expect_trace_match <- function(args, sweeps, checkpoint_every, resume_at = 0L) {
  trace <- moire:::checkpoint_trace_probe(
    args,
    sweeps = as.integer(sweeps),
    checkpoint_every = as.integer(checkpoint_every),
    resume_at = as.integer(resume_at)
  )
  diff <- first_trace_diff(trace)
  expect(
    is.null(diff),
    if (is.null(diff)) "" else sprintf("first difference at sweep %d, field `%s`", diff$sweep, diff$field)
  )
  invisible(trace)
}

checkpoint_sim <- function(within_host_evenness = NULL,
                           clone_sharing_fraction = 0,
                           clone_families = FALSE,
                           num_samples = 18L,
                           num_loci = 4L,
                           num_alleles = 5L,
                           seed = 1L) {
  set.seed(seed)
  moire::simulate_data(
    coi_rate = 2.5,
    num_samples = num_samples,
    locus_freq_alphas = replicate(num_loci, rep(1, num_alleles), simplify = FALSE),
    epsilon_pos = 0.01,
    epsilon_neg = 0.1,
    co_transmission_fraction = 0.4,
    co_transmission_duplication = 1 / 3,
    within_host_evenness = within_host_evenness,
    clone_sharing_fraction = clone_sharing_fraction,
    clone_concentration = 2,
    clone_families = clone_families,
    group_drift = 0.6,
    family_joining_rate = 2 / 3
  )
}

checkpoint_args <- function(data, ...) {
  opts <- list(
    verbose = FALSE,
    burnin = 12,
    samples_per_chain = 10,
    pt_chains = 3,
    pre_adapt_steps = 3,
    temp_adapt_steps = 4,
    adapt_temp = TRUE,
    thin = 1,
    seed = 7L
  )
  extra <- list(...)
  opts[names(extra)] <- extra
  moire:::chain_args(do.call(moire:::resolve_mcmc_args, c(list(data), opts)), 1L)
}

test_that("checkpoint_trace_probe matches for K = 1 plain across burn-in, sampling and PT swaps", {
  data <- checkpoint_sim()
  args <- checkpoint_args(data, pt_chains = c(1, 0.92, 0.8))
  trace <- expect_trace_match(args, sweeps = 22L, checkpoint_every = 5L)
  expect_gt(sum(trace$in_place[[22L]]$swap_acceptances), 0)
  # Also exercise single-point resume at a specific checkpoint boundary.
  expect_trace_match(args, sweeps = 20L, checkpoint_every = 5L, resume_at = 10L)
})

test_that("checkpoint_trace_probe matches for K = 3 unlabelled with split-merge and auto label schedule", {
  data <- checkpoint_sim()
  args <- checkpoint_args(
    data,
    num_populations = 3,
    population_concentration = 1,
    population_coi = TRUE,
    sample_ancestral = TRUE,
    hierarchical_drift = TRUE,
    split_merge_interval = 2,
    label_gibbs_interval = "auto",
    burnin = 22,
    samples_per_chain = 8
  )
  trace <- expect_trace_match(args, sweeps = 30L, checkpoint_every = 5L)
  # Confirm the automatic label schedule progressed through adapting and froze in sampling.
  stages <- vapply(trace$in_place, function(st) st$chains[[1]]$label_schedule.stage, integer(1))
  expect_true(2L %in% stages)
})

test_that("checkpoint_trace_probe matches for known sites with the site field and kin-table shift", {
  data <- checkpoint_sim(clone_sharing_fraction = 0.8, clone_families = TRUE)
  labels <- setNames(rep(1:3, length.out = length(data$sample_ids)), data$sample_ids)
  coords <- cbind(c(0, 10, 20), c(0, 5, 0))
  args <- checkpoint_args(
    data,
    population_labels = labels,
    site_field = TRUE,
    site_coordinates = coords,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 2L,
    free_origin = TRUE,
    kin_table_moves = TRUE,
    kin_table_shift = 1.5,
    max_coi = 6,
    burnin = 12,
    samples_per_chain = 6,
    clone_formation_fraction = 0.35
  )
  expect_trace_match(args, sweeps = 18L, checkpoint_every = 4L)
})

test_that("checkpoint_trace_probe matches for count observations (within-host evenness)", {
  data <- checkpoint_sim(within_host_evenness = 2)
  args <- checkpoint_args(
    data,
    num_populations = 2,
    population_concentration = 1,
    burnin = 12,
    samples_per_chain = 6
  )
  trace <- expect_trace_match(args, sweeps = 18L, checkpoint_every = 5L)
  expect_true("evenness.kappa" %in% names(trace$in_place[[1]]$chains[[1]]))
})

test_that("checkpoint_trace_probe matches for co-transmission", {
  data <- checkpoint_sim()
  args <- checkpoint_args(
    data,
    co_transmission = TRUE,
    num_populations = 2,
    population_concentration = 1,
    population_coi = TRUE,
    burnin = 12,
    samples_per_chain = 6
  )
  expect_trace_match(args, sweeps = 18L, checkpoint_every = 5L)
})

test_that("checkpoint_trace_probe matches for clone families with parent law, descent shares, outcrosses, free origins and sides", {
  data <- checkpoint_sim(clone_sharing_fraction = 0.8, clone_families = TRUE)
  labels <- setNames(rep(c("a", "b", "c"), length.out = length(data$sample_ids)), data$sample_ids)
  args <- checkpoint_args(
    data,
    population_labels = labels,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 2L,
    free_origin = TRUE,
    descent_share = TRUE,
    descent_share_beta = 1,
    outcross = TRUE,
    outcross_concentration = 0.3,
    parent_likeness_alpha = 2,
    parent_likeness_beta = 3,
    parent_sides = TRUE,
    member_side_alpha = 3,
    member_side_beta = 2,
    partial_side_alpha = 3,
    partial_side_beta = 2,
    max_coi = 6,
    burnin = 14,
    samples_per_chain = 6,
    clone_formation_fraction = 0.35
  )
  trace <- expect_trace_match(args, sweeps = 20L, checkpoint_every = 4L)
  # Confirm checkpoints bridged clone formation (held -> active), dead slots,
  # partial members, outcrosses and parent sides.
  held <- vapply(trace$in_place, function(st) st$chains[[1]]$families_held_, logical(1))
  expect_true(any(held) && any(!held))
  last_chain <- trace$in_place[[20L]]$chains[[1]]
  expect_gt(sum(last_chain$clones_$carriers == 0L), 0L)
  expect_gt(sum(last_chain$families_$clones == 0L), 0L)
  expect_gt(sum(last_chain$clones_$side > 0L), 0L)
  # Partial members and outcrosses come and go: some checkpointed state
  # (every fourth sweep) holds them (sweep 8 holds both).
  checkpointed <- lapply(trace$in_place[seq(4L, 20L, by = 4L)], function(st) st$chains[[1]])
  expect_true(any(vapply(checkpointed, function(ch) any(ch$clones_$descent > 0L), logical(1))))
  expect_true(any(vapply(checkpointed, function(ch) any(ch$clones_$outcross > 0L), logical(1))))
})

test_that("checkpoint_trace_probe matches for urn clone families with K > 1 and group-status moves", {
  data <- checkpoint_sim(clone_sharing_fraction = 0.8, clone_families = TRUE)
  # Urn founder law (group_parents = 0) with K = 2 exercises group_drift and HeldGroupTablesScope.
  args_urn <- checkpoint_args(
    data,
    num_populations = 2,
    population_concentration = 1,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 0L,
    max_coi = 6,
    burnin = 12,
    samples_per_chain = 6,
    clone_formation_fraction = 0.35
  )
  expect_trace_match(args_urn, sweeps = 18L, checkpoint_every = 4L)

  # Parent law with descent shares + sides and outcross = FALSE exercises group_status.
  args_status <- checkpoint_args(
    data,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 2L,
    descent_share = TRUE,
    descent_share_beta = 1,
    outcross = FALSE,
    parent_sides = TRUE,
    member_side_alpha = 3,
    member_side_beta = 2,
    partial_side_alpha = 3,
    partial_side_beta = 2,
    max_coi = 6,
    burnin = 10,
    samples_per_chain = 4,
    clone_formation_fraction = 0.3
  )
  expect_trace_match(args_status, sweeps = 14L, checkpoint_every = 4L)
})

test_that("canonicalize() leaves engine state strings and tx_evals_ unchanged", {
  data <- checkpoint_sim(clone_sharing_fraction = 0.8, clone_families = TRUE)
  labels <- setNames(rep(1:3, length.out = length(data$sample_ids)), data$sample_ids)
  coords <- cbind(c(0, 10, 20), c(0, 5, 0))
  args <- checkpoint_args(
    data,
    population_labels = labels,
    site_field = TRUE,
    site_coordinates = coords,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 2L,
    free_origin = TRUE,
    max_coi = 6,
    burnin = 10,
    samples_per_chain = 4
  )
  res <- moire:::checkpoint_canonicalize_probe(args, sweeps = 12L)
  expect_identical(res$engines_after, res$engines_before)
  expect_identical(res$swap_engine_after, res$swap_engine_before)
  expect_identical(res$tx_evals_after, res$tx_evals_before)
  expect_true(all(is.finite(res$llik_after)))
  expect_true(all(is.finite(res$prior_after)))
})

test_that("load_state() rejects dimension mismatches, extra fields, and missing fields", {
  data <- checkpoint_sim(num_samples = 10L, num_loci = 3L, num_alleles = 4L)
  args <- checkpoint_args(
    data,
    num_populations = 2,
    pt_chains = 2,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 0L,
    max_coi = 6,
    burnin = 6,
    samples_per_chain = 2
  )
  state <- moire:::checkpoint_trace_probe(args, sweeps = 6L, checkpoint_every = 6L)$in_place[[6L]]

  # Dimension mismatches: num_tempered_chains, num_populations, num_samples, num_loci.
  args_pt <- checkpoint_args(
    data,
    num_populations = 2,
    pt_chains = 3,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 0L,
    max_coi = 6,
    burnin = 6,
    samples_per_chain = 2
  )
  expect_error(
    moire:::checkpoint_load_probe(args_pt, state),
    "num_tempered_chains"
  )

  args_pop <- checkpoint_args(
    data,
    num_populations = 3,
    pt_chains = 2,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 0L,
    max_coi = 6,
    burnin = 6,
    samples_per_chain = 2
  )
  expect_error(
    moire:::checkpoint_load_probe(args_pop, state),
    "num_populations"
  )

  data_samples <- checkpoint_sim(num_samples = 12L, num_loci = 3L, num_alleles = 4L)
  args_samples <- checkpoint_args(
    data_samples,
    num_populations = 2,
    pt_chains = 2,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 0L,
    max_coi = 6,
    burnin = 6,
    samples_per_chain = 2
  )
  expect_error(
    moire:::checkpoint_load_probe(args_samples, state),
    "num_samples"
  )

  data_loci <- checkpoint_sim(num_samples = 10L, num_loci = 4L, num_alleles = 4L)
  args_loci <- checkpoint_args(
    data_loci,
    num_populations = 2,
    pt_chains = 2,
    clone_sharing = TRUE,
    clone_families = TRUE,
    group_parents = 0L,
    max_coi = 6,
    burnin = 6,
    samples_per_chain = 2
  )
  expect_error(
    moire:::checkpoint_load_probe(args_loci, state),
    "num_loci"
  )

  # Extra field caught by Reader::finish() at top level, chain level, and nested struct level.
  extra_top <- state
  extra_top$rogue_top_field <- 1L
  expect_error(
    moire:::checkpoint_load_probe(args, extra_top),
    "rogue_top_field.*nothing reads"
  )

  extra_chain <- state
  extra_chain$chains[[1]]$rogue_chain_field <- 1L
  expect_error(
    moire:::checkpoint_load_probe(args, extra_chain),
    "rogue_chain_field.*nothing reads"
  )

  extra_clone <- state
  extra_clone$chains[[1]]$clones_$rogue_clone_field <- integer(length(extra_clone$chains[[1]]$clones_$carriers))
  expect_error(
    moire:::checkpoint_load_probe(args, extra_clone),
    "rogue_clone_field.*nothing reads"
  )

  # Missing field errors naming the field.
  missing_top <- state
  missing_top$swap_barriers <- NULL
  expect_error(
    moire:::checkpoint_load_probe(args, missing_top),
    "no field `swap_barriers`"
  )

  missing_chain <- state
  missing_chain$chains[[1]]$drift_a <- NULL
  expect_error(
    moire:::checkpoint_load_probe(args, missing_chain),
    "no field `drift_a`"
  )

  missing_clone <- state
  missing_clone$chains[[1]]$clones_$side <- NULL
  expect_error(
    moire:::checkpoint_load_probe(args, missing_clone),
    "no field `side`"
  )
})

test_that("load-mode MCMC succeeds and loads cleanly on an ill-conditioned start", {
  # 20 samples observing allele 1 at a 20-allele locus with fixed site_freqs
  # placing mass 1 on allele 1 and 0 on alleles 2..20: fresh initialization
  # draws false negatives at rate 0.2 and hits -Inf log-likelihood on try 0.
  n_samples <- 20L
  n_alleles <- 20L
  obs <- rep(list(c(1L, rep(0L, n_alleles - 1L))), n_samples)
  names(obs) <- paste0("S", seq_len(n_samples))
  data <- list(
    data = list(L1 = obs),
    sample_ids = names(obs),
    loci = "L1"
  )
  args_ok <- checkpoint_args(
    data,
    pt_chains = 1,
    burnin = 2,
    samples_per_chain = 2,
    max_coi = 4,
    seed = 1L
  )
  args_ok$site_freqs <- list(list(c(1, rep(0, n_alleles - 1L))))
  args_ok$max_initialization_tries <- 1000L

  # Build a valid state when retries are allowed.
  valid_state <- moire:::checkpoint_trace_probe(
    args_ok,
    sweeps = 2L,
    checkpoint_every = 2L
  )$in_place[[2L]]

  # With max_initialization_tries = 0, find a seed whose fresh MCMC fails.
  args_ill <- args_ok
  args_ill$max_initialization_tries <- 0L
  failed_seed <- NA_integer_
  for (s in 1:50) {
    args_ill$seed <- as.integer(s)
    probe_normal <- moire:::checkpoint_load_probe(args_ill, valid_state, use_load_mode = FALSE)
    if (isTRUE(probe_normal$initialization_failed)) {
      failed_seed <- s
      break
    }
  }
  expect_false(is.na(failed_seed))

  # Load-mode MCMC constructs cleanly on the exact same ill-conditioned start
  # and loads the valid state with finite likelihood and prior.
  probe_load <- moire:::checkpoint_load_probe(args_ill, valid_state, use_load_mode = TRUE)
  expect_false(isTRUE(probe_load$initialization_failed))
  expect_true(all(is.finite(probe_load$llik)))
  expect_true(all(is.finite(probe_load$prior)))
  expect_identical(probe_load$state, valid_state)
})
