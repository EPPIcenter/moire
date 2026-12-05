# run_mcmc()'s options, resolved into the argument list the sampler reads
# (src/parameters.cpp). Defaults live in run_mcmc()'s formals. Each part of
# the model owns an entry of `option_layers`: the options that act only in
# that part, whether the resolved model has that part, and how its options
# are checked and turned into sampler arguments.

# Resolve a run: `data` and the options a call supplied, the rest taking
# their defaults. Returns
#   call_args    the options as passed, `seed` and `is_missing` resolved
#                (`fit$args`)
#   args         the sampler's argument list, less the per-chain fields
#   model        the resolved model (resolved_fit_model())
#   changed      the options set away from their default
#   chain_seeds  one seed per independent chain
resolve_mcmc_args <- function(data, ...) {
  supplied <- list(...)
  defaults <- formals(run_mcmc)
  unknown <- setdiff(names(supplied), names(defaults))
  if (length(unknown)) {
    stop("unknown option ", paste0("`", unknown, "`", collapse = ", "),
         call. = FALSE)
  }
  opts <- lapply(defaults[-1], eval, baseenv())
  opts[names(supplied)] <- supplied

  opts$is_missing <- resolve_is_missing(opts$is_missing, data)
  n_pt <- if (length(opts$pt_chains) == 1L) {
    as.integer(opts$pt_chains)
  } else {
    length(opts$pt_chains)
  }
  seeds <- resolve_mcmc_seeds(opts$seed, opts$num_chains, n_pt)
  opts$seed <- seeds$seed
  call_args <- c(list(data = data), opts)
  changed <- changed_options(call_args, names(supplied))

  args <- call_args
  args$data <- data$data
  args$sample_ids <- data$sample_ids
  args$loci <- data$loci
  # 1. Validate shape-determining and cross-layer scalar options before any
  #    later stage reads them.
  args <- validate_shape_options(args, names(supplied))
  # 2. Resolve the model shape and NULL-defaulted shape flags in dependency
  #    order.
  args <- resolve_model_shape(args, data, names(supplied))
  # 3. Check all cross-option incompatibilities before emitting unused-option
  #    warnings.
  check_option_rules(args, changed)
  # 4. Validate and transform each layer's remaining options.
  for (layer in option_layers) {
    if (!is.null(layer$resolve)) {
      args <- layer$resolve(args, data)
    }
  }
  list(
    call_args = call_args,
    args = args,
    model = resolved_fit_model(args),
    changed = changed,
    chain_seeds = seeds$chain_seeds
  )
}

# The sampler arguments a fit records (`fit$sampler_args`): the run's, less
# the data (held in `fit$args$data`) and `output_dir` (so moving a store leaves
# no stale machine path in `analysis.rds`).
recorded_sampler_args <- function(args) {
  args[setdiff(names(args), c("data", "read_counts", "sample_ids", "loci", "output_dir"))]
}

# The sampler arguments of independent chain `i` of a resolved run.
chain_args <- function(resolved, i) {
  args <- resolved$args
  args$chain_number <- i
  args$seed <- resolved$chain_seeds[[i]]
  args$simple_verbose <- args$num_chains > 1
  args$samples <- round(args$samples_per_chain)
  interrupt_after <- getOption("moire.interrupt_after")
  if (!is.null(interrupt_after)) {
    args$interrupt_after <- interrupt_after
  }
  # Developer-only ablation toggles for `freq_sampler = "nuts"` benchmarking
  # (not part of the public run_mcmc() API; default TRUE for both).
  freq_nuts_joint <- getOption("moire.freq_nuts_joint")
  if (!is.null(freq_nuts_joint)) {
    args$freq_nuts_joint_locus <- isTRUE(freq_nuts_joint)
  }
  freq_nuts_nc <- getOption("moire.freq_nuts_noncentered")
  if (!is.null(freq_nuts_nc)) {
    args$freq_nuts_noncentered <- isTRUE(freq_nuts_nc)
  }
  # Developer-only toggle to route serial within_chain_threads = 1L through the
  # deterministic DetRng kernels for thread-count bit-identity tests.
  parallel_kernels <- getOption("moire.parallel_kernels")
  if (!is.null(parallel_kernels)) {
    args$parallel_kernels <- isTRUE(parallel_kernels)
  }
  args
}

# Stage 1: validate shape-determining and cross-layer scalar options so no
# later stage reads an unvalidated value.
validate_shape_options <- function(args, supplied = character(0)) {
  args <- resolve_population_labels(args, supplied)
  num_populations <- as.integer(args$num_populations)
  if (length(num_populations) != 1L || is.na(num_populations) || num_populations < 1L) {
    stop("`num_populations` must be a single integer of at least 1")
  }
  args$num_populations <- num_populations
  for (nm in c("pt_num_threads", "within_chain_threads")) {
    val <- args[[nm]]
    if (!is.numeric(val) || length(val) != 1L || !is.finite(val) ||
        val < 1 || val != round(val) || val > .Machine$integer.max) {
      stop("`", nm, "` must be a single positive integer", call. = FALSE)
    }
    args[[nm]] <- as.integer(val)
  }
  require_flag(args$allow_relatedness, "allow_relatedness")
  require_flag(args$marginalize_latents, "marginalize_latents")
  require_flag(args$include_zero_read_loci, "include_zero_read_loci")
  require_flag(args$co_transmission, "co_transmission")
  require_flag(args$clone_sharing, "clone_sharing")
  require_flag(args$clone_families, "clone_families")
  parents <- args$group_parents
  if (!is.numeric(parents) || length(parents) != 1L || is.na(parents) ||
        !parents %in% c(0, 2, 3)) {
    stop("`group_parents` must be 0 (the urn), 2 or 3")
  }
  args$group_parents <- as.integer(parents)
  require_flag(args$outcross, "outcross")
  shift <- args$kin_table_shift
  if (!is.numeric(shift) || length(shift) != 1L || !is.finite(shift) || shift < 0) {
    stop("`kin_table_shift` must be a single number, 0 or more", call. = FALSE)
  }
  args$kin_table_shift <- as.numeric(shift)
  args
}

# Stage 2: resolve the model shape and NULL-defaulted shape flags in explicit
# dependency order (`count_observation`, `clone_sharing`, `site_field`,
# `free_origin`, `descent_share`, `parent_sides`). `supplied` names the
# options the call gave.
resolve_model_shape <- function(args, data, supplied = character(0)) {
  have_reads <- !is.null(data$read_counts)
  if (is.null(args$count_observation)) {
    args$count_observation <- have_reads
  }
  if (!is.logical(args$count_observation) || length(args$count_observation) != 1L ||
    is.na(args$count_observation)) {
    stop("`count_observation` must be TRUE, FALSE or NULL")
  }
  if (args$count_observation && !have_reads) {
    stop(
      "`count_observation = TRUE` needs read counts; load the data with ",
      "`load_long_form_data()` on a table that has a `reads` column"
    )
  }
  # Parasite density, batch labels, biomass dropout, and density-aware eps_pos
  # (ADR-0030).
  args <- resolve_density_and_batch_shape(args, data)
  if (args$clone_families && !args$clone_sharing && !"clone_sharing" %in% supplied) {
    args$clone_sharing <- TRUE
  }
  if (is.null(args$site_field)) {
    args$site_field <- !is.null(args$site_coordinates)
  }
  require_flag(args$site_field, "site_field")
  if (is.null(args$free_origin)) {
    args$free_origin <- args$clone_families && args$fixed_labels &&
      args$num_populations > 1L && args$group_parents > 0L
  }
  require_flag(args$free_origin, "free_origin")
  # On by default with the parent law, unless the kin moves shift
  # tables, which a partial member's group does not allow for.
  if (is.null(args$descent_share)) {
    args$descent_share <- args$clone_families && args$group_parents > 0L &&
      !(args$site_field && args$kin_table_shift > 0)
  }
  require_flag(args$descent_share, "descent_share")
  # Sides read two parents (parent law, second version, (b)).
  if (is.null(args$parent_sides)) {
    args$parent_sides <- args$clone_families && args$group_parents == 2L
  }
  require_flag(args$parent_sides, "parent_sides")
  # Default NUTS samplers fall back silently when omitted alongside a mode that
  # cannot use them; explicit `freq_sampler = "nuts"` or
  # `site_field_sampler = "nuts"` still errors in `check_option_rules()`.
  if (args$site_field && !("freq_sampler" %in% supplied)) {
    args$freq_sampler <- "salt"
  }
  if (args$marginalize_latents) {
    if (!("freq_sampler" %in% supplied)) {
      args$freq_sampler <- "salt"
    }
    if (args$site_field && !("site_field_sampler" %in% supplied)) {
      args$site_field_sampler <- "rw"
    }
  }
  args
}

# Known sites (`population_labels`) as populations: labels 1..K in the
# order of the factor's levels or of the sorted distinct values, which set
# `num_populations`. A named vector is matched to the samples by ID.
resolve_population_labels <- function(args, supplied) {
  labels <- args$population_labels
  args$fixed_labels <- !is.null(labels)
  if (is.null(labels)) {
    args$sites <- NULL
    return(args)
  }
  ids <- as.character(args$sample_ids)
  if (!is.null(names(labels))) {
    idx <- match(ids, names(labels))
    if (anyNA(idx)) {
      stop("`population_labels` has names, but not one for every sample ID")
    }
    labels <- labels[idx]
  }
  if (!(is.factor(labels) || is.character(labels) || is.numeric(labels)) ||
    length(labels) != length(ids) || anyNA(labels)) {
    stop(
      "`population_labels` must be one site label per sample (integer, ",
      "character or factor), with no missing values"
    )
  }
  sites <- if (is.factor(labels)) {
    levels(droplevels(labels))
  } else {
    as.character(sort(unique(labels), method = "radix"))
  }
  k <- length(sites)
  if ("num_populations" %in% supplied &&
    !identical(as.integer(args$num_populations), k)) {
    stop(sprintf(
      "`population_labels` has %d distinct sites, so `num_populations` is %d; drop `num_populations` or set it to %d",
      k, k, k
    ))
  }
  args$population_labels <- match(as.character(labels), sites)
  args$sites <- sites
  args$num_populations <- k
  args
}

require_flag <- function(value, name) {
  if (!is.logical(value) || length(value) != 1L || is.na(value)) {
    stop(sprintf("`%s` must be TRUE or FALSE", name))
  }
}

require_positive <- function(value, name) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) || value <= 0) {
    stop("`", name, "` must be a single positive number")
  }
}

# The parts of the model, with the run_mcmc() options each one owns. A part
# with `used` acts only when the resolved model has it: setting one of its
# `options` away from the default while it is off warns in `check_option_rules`.
# `resolve` checks each part's scalar options unconditionally (so invalid values
# are caught even when a part is off) and transforms active parts into sampler
# arguments (`site_field` skips matrix/coordinate resolution when off).
option_layers <- list(
  run = list(
    resolve = function(args, data) {
      total_alleles <- lapply(args$data, function(x) length(x[[1]]))
      if (any(total_alleles < 2)) {
        stop("Loci with less than 2 alleles present, remove these loci")
      }
      if (args$max_coi < 1) {
        stop("Max COI must be greater than 1")
      }
      thin <- args$thin
      if (!is.numeric(thin) || length(thin) != 1L || !is.finite(thin) ||
          thin < 1 || thin != round(thin) || thin > .Machine$integer.max) {
        stop("`thin` must be a single positive integer", call. = FALSE)
      }
      args$thin <- as.integer(thin)
      hw_threads <- hardware_concurrency_rcpp()
      if (args$within_chain_threads > hw_threads) {
        warning(
          sprintf(
            "`within_chain_threads` (%d) exceeds hardware concurrency (%d); capping at %d",
            args$within_chain_threads, hw_threads, hw_threads
          ),
          call. = FALSE
        )
        args$within_chain_threads <- as.integer(hw_threads)
      }
      if (!is.null(args$output_dir)) {
        output_dir <- args$output_dir
        if (!is.character(output_dir) || length(output_dir) != 1L ||
            is.na(output_dir) || !nzchar(output_dir)) {
          stop("`output_dir` must be a single non-empty directory path",
               call. = FALSE)
        }
        args$output_dir <- output_dir
      }
      if (!is.null(args$window)) {
        args$window <- validate_store_window(args$window, args$thin)
      } else if (!is.null(args$output_dir)) {
        args$window <- store_default_window(args$thin)
      }
      if (length(args$pt_chains) == 1) {
        args$pt_chains <- seq(1, 0, length.out = args$pt_chains)**args$pt_grad
      }
      args
    }
  ),
  populations = list(
    used = function(model) model$num_populations > 1,
    without = "`num_populations` > 1",
    options = c(
      "population_concentration", "initial_population_labels",
      "drift_alpha", "drift_beta", "hierarchical_drift",
      "max_population_drift",
      "split_merge_interval", "label_gibbs_interval", "ancestral_offset",
      "sample_ancestral", "population_coi", "site_freqs"
    ),
    resolve = function(args, data) {
      k <- args$num_populations
      concentration <- args$population_concentration
      if (length(concentration) == 1L) {
        concentration <- rep(concentration, k)
      }
      if (length(concentration) != k || any(!is.finite(concentration)) ||
        any(concentration <= 0)) {
        stop(
          "`population_concentration` must be a positive scalar or a positive ",
          "vector of length `num_populations`"
        )
      }
      args$population_concentration <- as.numeric(concentration)
      args$site_freqs <- resolve_site_freqs(args$site_freqs, args, data)
      if (args$fixed_labels) {
        args$initial_population_labels <- args$population_labels
        args$split_merge_interval <- 0L
        args$label_gibbs_interval <- 1L
        args$label_gibbs_auto <- FALSE
      }
      if (!is.null(args$initial_population_labels)) {
        labels <- as.integer(args$initial_population_labels)
        if (length(labels) != length(args$sample_ids) || anyNA(labels) ||
          any(labels < 1L) || any(labels > k)) {
          stop(
            "`initial_population_labels` must be one integer per sample in ",
            "1..`num_populations`"
          )
        }
        args$initial_population_labels <- labels
      }
      for (nm in c("drift_alpha", "drift_beta")) {
        value <- args[[nm]]
        if (length(value) != 1L || !is.finite(value) || value <= 0) {
          stop(sprintf("`%s` must be a single positive number", nm))
        }
      }
      max_population_drift <- args$max_population_drift
      if (length(max_population_drift) != 1L ||
        !is.finite(max_population_drift) || max_population_drift <= 1e-6 ||
        max_population_drift > 0.99) {
        stop("`max_population_drift` must be a single number in (1e-6, 0.99]")
      }
      args$max_population_drift <- as.numeric(max_population_drift)
      split_merge_interval <- as.integer(args$split_merge_interval)
      if (length(split_merge_interval) != 1L || is.na(split_merge_interval) ||
        split_merge_interval < 0L) {
        stop("`split_merge_interval` must be a single non-negative integer")
      }
      args$split_merge_interval <- split_merge_interval
      if (args$fixed_labels) {
        # Set above: no label move runs.
      } else if (identical(args$label_gibbs_interval, "auto")) {
        args$label_gibbs_auto <- TRUE
        args$label_gibbs_interval <- 1L
      } else {
        interval <- suppressWarnings(as.integer(args$label_gibbs_interval))
        if (length(interval) != 1L || is.na(interval) || interval < 1L) {
          stop("`label_gibbs_interval` must be \"auto\" or a single positive integer")
        }
        args$label_gibbs_auto <- FALSE
        args$label_gibbs_interval <- interval
      }
      require_flag(args$hierarchical_drift, "hierarchical_drift")
      if (length(args$ancestral_offset) != 1L || !is.finite(args$ancestral_offset) ||
        args$ancestral_offset < 0) {
        stop("`ancestral_offset` must be a single non-negative number")
      }
      require_flag(args$sample_ancestral, "sample_ancestral")
      args$ancestral_offset <- as.numeric(args$ancestral_offset)
      require_flag(args$population_coi, "population_coi")
      args$population_coi <- args$population_coi && k > 1
      args
    }
  ),
  related_strains = list(
    used = function(model) model$within_host == "related_strains",
    without = "the related-strains model (`allow_relatedness = TRUE`, `co_transmission = FALSE`)",
    options = c("r_alpha", "r_beta")
  ),
  co_transmission = list(
    used = function(model) model$within_host == "co_transmission",
    without = "`co_transmission = TRUE`",
    options = c("omega_alpha", "omega_beta", "psi_alpha", "psi_beta", "fixed_psi"),
    resolve = function(args, data) {
      require_flag(args$fixed_psi, "fixed_psi")
      for (nm in c("omega_alpha", "omega_beta", "psi_alpha", "psi_beta")) {
        require_positive(args[[nm]], nm)
        args[[nm]] <- as.numeric(args[[nm]])
      }
      args
    }
  ),
  counts = list(
    used = function(model) model$observation == "counts",
    without = "the count observation model",
    options = c(
      "detection_reads", "kappa_mu_mean", "kappa_mu_sd",
      "kappa_sigma_shape", "kappa_sigma_scale"
    ),
    resolve = function(args, data) {
      for (nm in c(
        "kappa_mu_mean", "kappa_mu_sd", "kappa_sigma_shape", "kappa_sigma_scale"
      )) {
        value <- args[[nm]]
        if (!is.numeric(value) || length(value) != 1L || !is.finite(value)) {
          stop("`", nm, "` must be a single finite number")
        }
        if (nm != "kappa_mu_mean" && value <= 0) {
          stop("`", nm, "` must be positive")
        }
        args[[nm]] <- as.numeric(value)
      }
      detection_reads <- args$detection_reads
      if (!is.numeric(detection_reads) || length(detection_reads) != 1L ||
        !is.finite(detection_reads) || detection_reads < 0) {
        stop("`detection_reads` must be a single non-negative number")
      }
      args$read_counts <- if (args$count_observation) data$read_counts else NULL
      floor <- data$detection_floor
      args$floor_fraction <- if (is.null(floor$min_fraction)) {
        0
      } else {
        as.numeric(floor$min_fraction)
      }
      args$floor_reads <- if (is.null(floor$min_reads)) {
        0
      } else {
        as.numeric(floor$min_reads)
      }
      args
    }
  ),
  within_host_obs = list(
    used = function(model) model$observation == "counts" || model$biomass_dropout,
    without = "the count observation model or `biomass_dropout = TRUE`",
    options = c("within_host_sampler"),
    resolve = function(args, data) {
      wh_sampler <- args$within_host_sampler
      if (!is.character(wh_sampler) || length(wh_sampler) != 1L ||
          is.na(wh_sampler) || !wh_sampler %in% c("rw", "nuts")) {
        stop('`within_host_sampler` must be "rw" or "nuts"', call. = FALSE)
      }
      args$within_host_sampler <- wh_sampler
      args$within_host_use_nuts <- identical(wh_sampler, "nuts") &&
        (isTRUE(args$count_observation) || isTRUE(args$biomass_dropout))
      args
    }
  ),
  biomass = list(
    used = function(model) model$biomass_dropout,
    without = "`biomass_dropout = TRUE`",
    options = c(
      "include_zero_read_loci", "zero_read_loci", "locus_failure_rate",
      "locus_efficiency",
      "biomass_calibration_mean", "biomass_calibration_sd",
      "biomass_residual_sd", "biomass_prior_mean", "biomass_prior_sd"
    ),
    resolve = function(args, data) {
      for (nm in c(
        "biomass_calibration_mean", "biomass_calibration_sd",
        "biomass_residual_sd", "biomass_prior_mean", "biomass_prior_sd"
      )) {
        value <- args[[nm]]
        if (!is.numeric(value) || length(value) != 1L || !is.finite(value)) {
          stop("`", nm, "` must be a single finite number", call. = FALSE)
        }
        if (nm %in% c(
          "biomass_calibration_sd", "biomass_residual_sd", "biomass_prior_sd"
        ) && value <= 0) {
          stop("`", nm, "` must be positive", call. = FALSE)
        }
        args[[nm]] <- as.numeric(value)
      }
      lfr <- args$locus_failure_rate
      if (!is.numeric(lfr) || length(lfr) != 1L || !is.finite(lfr) ||
          lfr < 0 || lfr >= 1) {
        stop("`locus_failure_rate` must be a single number in [0, 1)",
             call. = FALSE)
      }
      args$locus_failure_rate <- as.numeric(lfr)
      args$locus_efficiency <- resolve_locus_efficiency(
        args$locus_efficiency, args$loci
      )
      args$zero_read_loci <- resolve_zero_read_loci(
        args$zero_read_loci, args$include_zero_read_loci,
        args$biomass_dropout, args$is_missing, data
      )
      args
    }
  ),
  eps_pos_density = list(
    used = function(model) model$eps_pos_density,
    without = "`eps_pos_density = TRUE`",
    options = c(
      "eps_pos_density_slope_sd",
      "eps_pos_hier_sigma_shape", "eps_pos_hier_sigma_scale"
    ),
    resolve = function(args, data) {
      for (nm in c(
        "eps_pos_density_slope_sd",
        "eps_pos_hier_sigma_shape", "eps_pos_hier_sigma_scale"
      )) {
        require_positive(args[[nm]], nm)
        args[[nm]] <- as.numeric(args[[nm]])
      }
      # Delta-method moment match of Beta(eps_pos_alpha, eps_pos_beta) onto
      # the logit scale for the batch-intercept hyperprior.
      a_ep <- as.numeric(args$eps_pos_alpha)
      b_ep <- as.numeric(args$eps_pos_beta)
      mean_ep <- min(max(a_ep / (a_ep + b_ep), 1e-6), 1 - 1e-6)
      var_ep <- (a_ep * b_ep) / ((a_ep + b_ep)^2 * (a_ep + b_ep + 1))
      args$eps_pos_hier_mu0 <- log(mean_ep / (1 - mean_ep))
      denom <- mean_ep * (1 - mean_ep)
      args$eps_pos_hier_sd0 <- max(0.25, sqrt(var_ep) / denom)
      args
    }
  ),
  batch = list(
    used = function(model) model$biomass_dropout || model$eps_pos_density,
    without = "`biomass_dropout = TRUE` or `eps_pos_density = TRUE`",
    options = c("batch")
  ),
  clone_sharing = list(
    used = function(model) model$clone_sharing,
    without = "`clone_sharing = TRUE`",
    options = c(
      "max_shared_clones", "clone_fill_alpha", "clone_fill_beta",
      "clone_concentration_shape", "clone_concentration_rate",
      "founder_mismatch_alpha", "founder_mismatch_beta",
      "clone_formation_fraction", "initial_clones", "kin_table_moves",
      "kin_neighbours"
    ),
    resolve = function(args, data) {
      require_flag(args$kin_table_moves, "kin_table_moves")
      neighbours <- suppressWarnings(as.integer(args$kin_neighbours))
      if (length(neighbours) != 1L || is.na(neighbours) || neighbours < 0L ||
        neighbours != args$kin_neighbours) {
        stop("`kin_neighbours` must be a single integer, 0 or more", call. = FALSE)
      }
      args$kin_neighbours <- neighbours
      max_shared_clones <- suppressWarnings(as.integer(args$max_shared_clones))
      if (length(max_shared_clones) != 1L || is.na(max_shared_clones) ||
        max_shared_clones < 1L || max_shared_clones != args$max_shared_clones) {
        stop("`max_shared_clones` must be a single positive integer")
      }
      args$max_shared_clones <- max_shared_clones
      if (is.null(args$founder_mismatch_beta)) {
        args$founder_mismatch_beta <- default_founder_mismatch_beta(
          args$clone_families, args$group_parents
        )
      }
      for (nm in c(
        "clone_fill_alpha", "clone_fill_beta", "clone_concentration_shape",
        "clone_concentration_rate", "founder_mismatch_alpha",
        "founder_mismatch_beta"
      )) {
        require_positive(args[[nm]], nm)
        args[[nm]] <- as.numeric(args[[nm]])
      }
      fraction <- args$clone_formation_fraction
      if (is.null(fraction)) {
        # With known sites the labels never move and the sites' tables, not
        # families, hold the sibships the hold keeps out (ADR-0017, step 4).
        fraction <- if (is.null(args$population_labels)) 0.25 else 0
      }
      if (!is.numeric(fraction) || length(fraction) != 1L || is.na(fraction) ||
        fraction < 0 || fraction >= 1) {
        stop("`clone_formation_fraction` must be a single number in [0, 1)")
      }
      args$clone_formation_fraction <- as.numeric(fraction)
      # Unused without the layer it starts (a warning says so).
      args$initial_clones <- if (args$clone_sharing) {
        resolve_start_labels(args$initial_clones, "initial_clones", args)
      }
      if (!is.null(args$initial_clones)) {
        args$clone_formation_fraction <- 0
      }
      args
    }
  ),
  clone_families = list(
    used = function(model) model$clone_families,
    without = "`clone_families = TRUE`",
    options = c("family_join_alpha", "family_join_beta", "group_drift_alpha",
                "group_drift_beta", "group_drift_min", "group_drift_max",
                "group_parents", "parent_mismatch_rate",
                "descent_share", "descent_share_alpha", "descent_share_beta",
                "descent_share_levels", "outcross", "outcross_concentration",
                "free_origin", "outsider_local_alpha", "outsider_local_beta",
                "parent_likeness_alpha", "parent_likeness_beta", "parent_sides",
                "member_side_alpha", "member_side_beta", "partial_side_alpha",
                "partial_side_beta", "initial_families", "slot_group_limit"),
    resolve = function(args, data) {
      for (nm in c("family_join_alpha", "family_join_beta", "group_drift_alpha",
                   "group_drift_beta")) {
        require_positive(args[[nm]], nm)
        args[[nm]] <- as.numeric(args[[nm]])
      }
      args$group_drift_max <- require_upper_bound(args$group_drift_max, "group_drift_max")
      min <- args$group_drift_min
      if (!is.numeric(min) || length(min) != 1L || is.na(min) || min < 0 ||
        min >= args$group_drift_max) {
        stop("`group_drift_min` must be a single number in [0, `group_drift_max`)")
      }
      args$group_drift_min <- as.numeric(min)
      mismatch <- args$parent_mismatch_rate
      if (!is.numeric(mismatch) || length(mismatch) != 1L || is.na(mismatch) ||
        mismatch <= 0 || mismatch >= 1) {
        stop("`parent_mismatch_rate` must be a single number in (0, 1)")
      }
      args$parent_mismatch_rate <- as.numeric(mismatch)
      for (nm in c("descent_share_alpha", "descent_share_beta")) {
        require_positive(args[[nm]], nm)
        args[[nm]] <- as.numeric(args[[nm]])
      }
      levels <- suppressWarnings(as.integer(args$descent_share_levels))
      if (length(levels) != 1L || is.na(levels) || levels < 1L || levels > 99L ||
        levels != args$descent_share_levels) {
        stop("`descent_share_levels` must be a single integer from 1 to 99", call. = FALSE)
      }
      args$descent_share_levels <- levels
      args$free_origin <- args$free_origin && args$clone_families
      args$descent_share <- args$descent_share && args$clone_families
      args$outcross <- args$outcross && args$descent_share
      require_positive(args$outcross_concentration, "outcross_concentration")
      args$outcross_concentration <- as.numeric(args$outcross_concentration)
      for (nm in c("outsider_local_alpha", "outsider_local_beta", "parent_likeness_alpha",
                   "parent_likeness_beta", "member_side_alpha", "member_side_beta",
                   "partial_side_alpha", "partial_side_beta")) {
        require_positive(args[[nm]], nm)
        args[[nm]] <- as.numeric(args[[nm]])
      }
      args$parent_sides <- args$parent_sides && args$clone_families
      limit <- suppressWarnings(as.integer(args$slot_group_limit))
      if (length(limit) != 1L || is.na(limit) || limit < 0L ||
        limit != args$slot_group_limit) {
        stop("`slot_group_limit` must be a single integer, 0 or more", call. = FALSE)
      }
      args$slot_group_limit <- limit
      args$initial_families <- if (args$clone_families) {
        resolve_start_labels(args$initial_families, "initial_families", args)
      }
      if (!is.null(args$initial_families)) {
        args$clone_formation_fraction <- 0
      }
      check_start_labels_populations(args)
      args
    }
  ),
  site_field = list(
    used = function(model) model$site_field,
    without = "`site_field = TRUE`",
    options = c("site_coordinates", "site_field_length_range",
                "site_field_sampler", "kin_table_shift"),
    resolve = function(args, data) {
      sf_sampler <- args$site_field_sampler
      if (!is.character(sf_sampler) || length(sf_sampler) != 1L ||
          is.na(sf_sampler) || !sf_sampler %in% c("rw", "nuts")) {
        stop('`site_field_sampler` must be "rw" or "nuts"', call. = FALSE)
      }
      args$site_field_sampler <- sf_sampler
      args$site_field_use_nuts <- args$site_field &&
        identical(sf_sampler, "nuts") && !args$marginalize_latents
      if (!args$site_field) {
        return(args)
      }
      resolve_site_field(args)
    }
  ),
  freq_sampler = list(
    used = function(model) !model$site_field && !model$fixed_site_freqs,
    without = "sampled allele-frequency tables (disabled with `site_field = TRUE` or `site_freqs`)",
    options = c("freq_sampler"),
    resolve = function(args, data) {
      freq_sampler <- args$freq_sampler
      if (!is.character(freq_sampler) || length(freq_sampler) != 1L ||
          is.na(freq_sampler) || !freq_sampler %in% c("salt", "nuts")) {
        stop('`freq_sampler` must be "salt" or "nuts"', call. = FALSE)
      }
      args$freq_sampler <- freq_sampler
      args$freq_use_nuts <- identical(freq_sampler, "nuts") &&
        is.null(args$site_freqs) && !args$site_field && !args$marginalize_latents
      args
    }
  )
)

# A rate's upper bound: a single number in (0, 1].
require_upper_bound <- function(value, name) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
    value <= 0 || value > 1) {
    stop("`", name, "` must be a single number in (0, 1]")
  }
  as.numeric(value)
}

# The founder mismatch rate's default prior is Beta(1, b), with b by model
# (ADR-0015, third amendment). With clone families a shared clone is the
# same strain give or take rare differences, mean 0.02, and relatives
# belong to families. With clone sharing alone a clone must hold close
# relatives, mean 0.05: the tighter prior left them a spare population of
# their own on one-population data.
# With the parent law (`group_parents`) it is held near 0, mean 1e-5:
# at the 0.2 to 0.4 a looser prior settles on, a group's clones stray from
# its parents at a fifth of their loci or more, the parents no longer bound
# the alleles a group shows, and background drift joins groups (ADR-0017,
# step 1b).
founder_mismatch_beta_with_parents <- 1e5
founder_mismatch_beta_with_families <- 49
founder_mismatch_beta_alone <- 19

default_founder_mismatch_beta <- function(clone_families, group_parents = 2L) {
  if (isTRUE(clone_families) && group_parents > 0L) {
    founder_mismatch_beta_with_parents
  } else if (isTRUE(clone_families)) {
    founder_mismatch_beta_with_families
  } else {
    founder_mismatch_beta_alone
  }
}

# Stage 3: rules between run_mcmc()'s options, checked once shape options are
# validated and resolved. Every combination the sampler cannot run errors here
# before any unused-option warning fires; an option set away from its default
# for an inactive part of the model warns and does not error. `changed` names
# the options the call set to something other than their default.
check_option_rules <- function(args, changed) {
  if (args$within_chain_threads > 1L && args$pt_num_threads > 1L) {
    stop(
      "`within_chain_threads > 1` cannot be combined with ",
      "`pt_num_threads > 1`; use one level of threading inside a chain",
      call. = FALSE
    )
  }
  if (args$fixed_labels) {
    check_fixed_label_rules(args, changed)
  }
  if (args$marginalize_latents && args$count_observation) {
    stop(
      "`marginalize_latents = TRUE` cannot be combined with ",
      "`count_observation = TRUE`; exact latent-genotype marginalization ",
      "applies only to the binary observation model",
      call. = FALSE
    )
  }
  if (args$biomass_dropout && !isTRUE(args$has_parasite_density)) {
    stop(
      "`biomass_dropout = TRUE` requires positive `parasite_density` data ",
      "(pass `parasite_density` or load with `load_long_form_data(density_col = ...)`)",
      call. = FALSE
    )
  }
  if (args$marginalize_latents && args$biomass_dropout) {
    stop(
      "`marginalize_latents = TRUE` cannot be combined with ",
      "`biomass_dropout = TRUE` (pass `biomass_dropout = FALSE` to use ",
      "`eps_pos_density` alone under exact latent marginalization)",
      call. = FALSE
    )
  }
  if (args$include_zero_read_loci && !args$biomass_dropout) {
    stop(
      "`include_zero_read_loci = TRUE` requires `biomass_dropout = TRUE` ",
      "(with `parasite_density` data)",
      call. = FALSE
    )
  }
  if (args$eps_pos_density && !isTRUE(args$has_density_variance)) {
    stop(
      "`eps_pos_density = TRUE` requires at least two positive finite ",
      "`parasite_density` values with positive log-variance",
      call. = FALSE
    )
  }
  if (args$marginalize_latents && identical(args$freq_sampler, "nuts")) {
    stop(
      '`marginalize_latents = TRUE` cannot be combined with ',
      '`freq_sampler = "nuts"` yet (F-model NUTS differentiates through ',
      "explicit latent genotypes)",
      call. = FALSE
    )
  }
  if (args$marginalize_latents && args$site_field &&
      identical(args$site_field_sampler, "nuts")) {
    stop(
      '`marginalize_latents = TRUE` cannot be combined with ',
      '`site_field_sampler = "nuts"` yet (site-field NUTS differentiates ',
      "through explicit latent genotypes)",
      call. = FALSE
    )
  }
  if (args$co_transmission && !args$allow_relatedness) {
    stop(
      "`co_transmission = TRUE` models within-host relatedness through ",
      "(J, B), so `allow_relatedness` cannot be FALSE",
      call. = FALSE
    )
  }
  if (args$clone_sharing && args$co_transmission) {
    stop(
      "`clone_sharing = TRUE` cannot be combined with `co_transmission = TRUE` yet",
      call. = FALSE
    )
  }
  if (args$clone_families && !args$clone_sharing) {
    stop("`clone_families = TRUE` needs `clone_sharing = TRUE`", call. = FALSE)
  }
  if (args$clone_families) {
    if (args$group_parents > 0L && args$num_populations > 1L && !args$fixed_labels) {
      stop("`group_parents` needs `num_populations = 1` or `population_labels`: ",
           "pass `population_labels` for multi-site related groups (or set ",
           "`group_parents = 0` for the legacy urn)", call. = FALSE)
    }
    if (args$group_parents == 3L && !args$fixed_labels) {
      stop("`group_parents = 3` needs `population_labels`: without known sites ",
           "three parents take in background drift (ADR-0017)", call. = FALSE)
    }
    if (args$descent_share && args$group_parents == 0L) {
      stop("`descent_share` needs `group_parents` 2 or 3", call. = FALSE)
    }
    if (args$outcross && !args$descent_share) {
      stop("`outcross` needs `descent_share`: an outcross's clones are partial ",
           "members of a related group", call. = FALSE)
    }
    if (args$free_origin && (!args$fixed_labels || args$group_parents == 0L)) {
      stop("`free_origin` needs `population_labels` and `group_parents` 2 or 3",
           call. = FALSE)
    }
    if (args$parent_sides && args$group_parents != 2L) {
      stop("`parent_sides` needs `group_parents = 2`", call. = FALSE)
    }
  }
  if (args$site_field) {
    if (identical(args$freq_sampler, "nuts")) {
      stop(
        '`freq_sampler = "nuts"` cannot be combined with `site_field = TRUE` ',
        "(the site field updates site tables through its own moves)",
        call. = FALSE
      )
    }
    if (!args$fixed_labels || args$num_populations < 2L) {
      stop("`site_field` needs `population_labels` with two or more sites",
           call. = FALSE)
    }
    if (!is.null(args$site_freqs)) {
      stop("`site_field` and `site_freqs` both set the sites' tables; use one",
           call. = FALSE)
    }
    if (is.null(args$site_coordinates)) {
      stop("`site_field = TRUE` needs `site_coordinates`", call. = FALSE)
    }
    if (args$kin_table_shift > 0 && args$clone_families && args$descent_share) {
      stop("`descent_share` needs `kin_table_shift = 0`: a partial member's ",
           "other alleles read every site's table, which a shifted table's ",
           "move does not rescore", call. = FALSE)
    }
  }
  if (!is.null(args$site_freqs) && !args$fixed_labels) {
    stop("`site_freqs` needs `population_labels`", call. = FALSE)
  }
  if (args$num_populations > 1L && !args$fixed_labels) {
    if (args$clone_sharing && !is.null(args$initial_clones)) {
      stop("`initial_clones` at `num_populations` > 1 needs `population_labels`",
           call. = FALSE)
    }
    if (args$clone_families && !is.null(args$initial_families)) {
      stop("`initial_families` at `num_populations` > 1 needs `population_labels`",
           call. = FALSE)
    }
  }
  model <- resolved_fit_model(args)
  notes <- character(0)
  for (layer in option_layers) {
    unused <- intersect(changed, layer$options)
    if (length(unused) && !layer$used(model)) {
      notes <- c(notes, paste0(
        paste0("`", unused, "`", collapse = ", "),
        if (length(unused) == 1L) " has" else " have",
        " no effect without ", layer$without, "."
      ))
    }
  }
  if (length(notes)) {
    warning(paste(notes, collapse = "\n"), call. = FALSE)
  }
  invisible(model)
}

# A starting label per sample (initial_clones, initial_families): in sample
# order or named by sample ID, NA for none; returned as 0-based integer
# codes with -1 for none, or NULL when not given.
resolve_start_labels <- function(x, name, args) {
  if (is.null(x)) {
    return(NULL)
  }
  ids <- args$sample_ids
  if (!is.null(names(x))) {
    if (!all(ids %in% names(x)) && !all(names(x) %in% ids)) {
      stop("`", name, "` is named, but not by the data's sample IDs")
    }
    x <- unname(x[match(ids, names(x))])
  }
  if (length(x) != length(ids) || !(is.atomic(x))) {
    stop("`", name, "` must have one label per sample (NA for none)")
  }
  codes <- match(x, unique(x[!is.na(x)])) - 1L
  codes[is.na(codes)] <- -1L
  as.integer(codes)
}

# A starting clone's carriers, and a starting family's clones' carriers,
# share a site unless families have free origins.
check_start_labels_populations <- function(args) {
  given <- Filter(Negate(is.null), args[c("initial_clones", "initial_families")])
  if (!length(given) || args$num_populations == 1L || args$free_origin) {
    return(invisible())
  }
  for (nm in names(given)) {
    codes <- given[[nm]]
    at <- codes >= 0L
    spans <- tapply(args$population_labels[at], codes[at], function(x) length(unique(x)) > 1L)
    if (any(spans)) {
      stop("`", nm, "` puts samples at different sites in one ",
           if (nm == "initial_clones") "clone" else "family",
           "; that needs `free_origin = TRUE`", call. = FALSE)
    }
  }
  invisible()
}

# With known sites no move changes a label and the mixing weights are not
# sampled, so the options of those moves, and a second source of labels,
# are errors rather than notes.
fixed_label_options <- c(
  "initial_population_labels", "population_concentration",
  "split_merge_interval", "label_gibbs_interval"
)

check_fixed_label_rules <- function(args, changed) {
  given <- intersect(changed, fixed_label_options)
  if (length(given)) {
    stop(
      paste0("`", given, "`", collapse = ", "),
      if (length(given) == 1L) " acts" else " act",
      " on population labels, which `population_labels` fixes; drop ",
      if (length(given) == 1L) "it" else "them",
      call. = FALSE
    )
  }
  invisible(NULL)
}

# The options a call supplied with a value other than their default.
changed_options <- function(args, supplied) {
  defaults <- formals(run_mcmc)
  Filter(function(nm) {
    if (identical(defaults[[nm]], quote(expr = ))) {
      return(TRUE)
    }
    !isTRUE(all.equal(args[[nm]], eval(defaults[[nm]], baseenv()),
                      check.attributes = FALSE))
  }, intersect(supplied, names(defaults)))
}

# NULL takes the data's matrix, or none missing if the data has none. FALSE
# means none missing. A matrix is loci by samples.
resolve_is_missing <- function(is_missing, data) {
  dims <- c(length(data$loci), length(data$sample_ids))
  if (is.null(is_missing)) {
    is_missing <- data$is_missing
  }
  if (is.null(is_missing) || isFALSE(is_missing)) {
    return(matrix(FALSE, nrow = dims[1], ncol = dims[2]))
  }
  if (!is.logical(is_missing) || !is.matrix(is_missing) ||
    !identical(dim(is_missing), as.integer(dims))) {
    stop(sprintf(
      "is_missing must be a logical matrix with %d rows (loci) and %d columns (samples), or FALSE",
      dims[1], dims[2]
    ))
  }
  is_missing
}

# PT replicas use parent+0, parent+1, ... so independent MCMCs are spaced
# by the replica count. See Seed::pt_replica in src/seed.h.
resolve_mcmc_seeds <- function(seed, num_chains, n_pt) {
  n_pt <- as.integer(n_pt)
  if (length(n_pt) != 1L || is.na(n_pt) || n_pt < 1L) {
    stop("`pt_chains` must specify at least one temperature")
  }
  seed_stride <- n_pt
  offset_span <- as.double(seed_stride) * max(num_chains - 1L, 0L)
  if (offset_span > .Machine$integer.max - 1) {
    stop("`num_chains` is too large to form integer chain seeds")
  }
  max_seed <- as.integer(.Machine$integer.max - offset_span)
  if (max_seed < 1L) {
    stop("`num_chains` is too large to form integer chain seeds")
  }
  if (is.null(seed)) {
    seed <- sample.int(max_seed, 1L)
  }
  seed <- as.integer(seed)
  if (length(seed) != 1L || is.na(seed)) {
    stop("`seed` must be a single integer")
  }
  if (seed > max_seed) {
    stop(
      "`seed` is too large for num_chains = ", num_chains,
      " with ", n_pt, " parallel-tempering replicas; maximum is ", max_seed
    )
  }
  list(
    seed = seed,
    chain_seeds = seed + (seq_len(num_chains) - 1L) * seed_stride
  )
}

# The site field's arguments (ADR-0017, step 4): each site's coordinates,
# matched to `population_labels`' sites, and the range of correlation
# lengths.
resolve_site_field <- function(args) {
  coordinates <- args$site_coordinates
  bad <- function() {
    stop("`site_coordinates` must be a finite numeric matrix with one row per ",
         "site and two columns, in kilometres, its rows named by the sites' ",
         "labels or in their order", call. = FALSE)
  }
  coordinates <- as.matrix(coordinates)
  if (!is.numeric(coordinates) || ncol(coordinates) != 2L ||
    nrow(coordinates) != args$num_populations || any(!is.finite(coordinates))) {
    bad()
  }
  if (!is.null(rownames(coordinates))) {
    idx <- match(args$sites, rownames(coordinates))
    if (anyNA(idx)) {
      bad()
    }
    coordinates <- coordinates[idx, , drop = FALSE]
  }
  distances <- as.numeric(stats::dist(coordinates))
  if (!any(distances > 0)) {
    stop("`site_coordinates` puts every site at one point", call. = FALSE)
  }
  range <- args$site_field_length_range
  if (is.null(range)) {
    range <- c(min(distances[distances > 0]) / 2, 2 * max(distances))
  }
  if (!is.numeric(range) || length(range) != 2L || any(!is.finite(range)) ||
    range[1] <= 0 || range[1] >= range[2]) {
    stop("`site_field_length_range` must be two positive numbers, shortest then longest",
         call. = FALSE)
  }
  args$site_coordinates <- coordinates
  args$site_field_length_range <- as.numeric(range)
  args$site_x <- as.numeric(coordinates[, 1])
  args$site_y <- as.numeric(coordinates[, 2])
  args$site_field_length_min <- as.numeric(range[1])
  args$site_field_length_max <- as.numeric(range[2])
  args
}

# Known site tables (`site_freqs`), for validation on simulations: one list
# per site, in the order of `population_labels`' sites, of one frequency
# vector per locus, normalised.
resolve_site_freqs <- function(freqs, args, data) {
  if (is.null(freqs)) {
    return(NULL)
  }
  alleles <- vapply(data$data, function(x) length(x[[1]]), integer(1))
  ok <- is.list(freqs) && length(freqs) == args$num_populations &&
    all(vapply(freqs, function(site) {
      is.list(site) && length(site) == length(alleles) &&
        all(vapply(seq_along(site), function(l) {
          f <- site[[l]]
          is.numeric(f) && length(f) == alleles[l] && all(is.finite(f)) && all(f > 0)
        }, logical(1)))
    }, logical(1)))
  if (!ok) {
    stop("`site_freqs` must be a list of one list per site, each of one ",
         "positive frequency vector per locus with one entry per allele",
         call. = FALSE)
  }
  lapply(freqs, function(site) lapply(site, function(f) as.numeric(f / sum(f))))
}

# Resolve parasite_density, batch, biomass_dropout, and eps_pos_density shape
# flags (ADR-0030).
resolve_density_and_batch_shape <- function(args, data) {
  ids <- as.character(args$sample_ids)
  n_s <- length(ids)

  # 1. Parasite density: NULL inherits data$parasite_density; FALSE disables it.
  dens <- args$parasite_density
  if (is.null(dens)) {
    dens <- data$parasite_density
  } else if (isFALSE(dens)) {
    dens <- NULL
  }
  if (is.null(dens)) {
    args$has_parasite_density <- FALSE
    args$has_density_variance <- FALSE
    args$log_parasite_density <- NULL
    args$centered_log_density <- NULL
  } else {
    if (!is.null(names(dens))) {
      idx <- match(ids, names(dens))
      if (anyNA(idx)) {
        stop(
          "`parasite_density` has names, but not one for every sample ID",
          call. = FALSE
        )
      }
      dens <- unname(dens[idx])
    }
    if (!is.numeric(dens) || length(dens) != n_s) {
      stop(
        "`parasite_density` must be a numeric vector with one value per sample ",
        "(NA allowed for unmeasured samples), NULL, or FALSE",
        call. = FALSE
      )
    }
    obs <- !is.na(dens)
    if (any(!is.finite(dens[obs])) || any(dens[obs] <= 0)) {
      stop(
        "`parasite_density` values must be positive and finite ",
        "(use NA for unmeasured samples)",
        call. = FALSE
      )
    }
    log_d <- rep(NA_real_, n_s)
    log_d[obs] <- log(as.numeric(dens[obs]))
    args$has_parasite_density <- any(obs)
    if (sum(obs) >= 2L && stats::var(log_d[obs]) > 1e-4) {
      args$has_density_variance <- TRUE
      centered <- rep(0.0, n_s)
      centered[obs] <- log_d[obs] - mean(log_d[obs])
      args$centered_log_density <- centered
    } else {
      args$has_density_variance <- FALSE
      args$centered_log_density <- NULL
    }
    args$log_parasite_density <- if (args$has_parasite_density) log_d else NULL
  }

  # 2. Sequencing run / batch labels: NULL inherits data$batch; FALSE disables.
  batch <- args$batch
  if (is.null(batch)) {
    batch <- data$batch
  } else if (isFALSE(batch)) {
    batch <- NULL
  }
  if (is.null(batch)) {
    args$num_batches <- 1L
    args$batch_names <- "batch_1"
    args$sample_batch <- rep(0L, n_s)
  } else {
    if (!is.null(names(batch))) {
      idx <- match(ids, names(batch))
      if (anyNA(idx)) {
        stop(
          "`batch` has names, but not one for every sample ID",
          call. = FALSE
        )
      }
      batch <- unname(batch[idx])
    }
    if (!(is.factor(batch) || is.character(batch) || is.numeric(batch)) ||
        length(batch) != n_s || anyNA(batch)) {
      stop(
        "`batch` must be one label per sample (character, factor, or integer) ",
        "with no missing values, NULL, or FALSE",
        call. = FALSE
      )
    }
    bnames <- if (is.factor(batch)) {
      levels(droplevels(batch))
    } else {
      as.character(sort(unique(batch), method = "radix"))
    }
    args$num_batches <- length(bnames)
    args$batch_names <- bnames
    args$sample_batch <- as.integer(match(as.character(batch), bnames) - 1L)
  }

  # 3. biomass_dropout: NULL auto-enables when parasite_density is present
  #    and stays off otherwise (requiring qPCR density to anchor biomass).
  if (is.null(args$biomass_dropout)) {
    args$biomass_dropout <- isTRUE(args$has_parasite_density)
  }
  require_flag(args$biomass_dropout, "biomass_dropout")

  # 4. eps_pos_density: NULL auto-enables when parasite_density varies across
  #    at least two samples.
  if (is.null(args$eps_pos_density)) {
    args$eps_pos_density <- isTRUE(args$has_density_variance)
  }
  require_flag(args$eps_pos_density, "eps_pos_density")
  args
}

resolve_locus_efficiency <- function(eff, loci) {
  if (is.null(eff)) {
    return(NULL)
  }
  loci_chr <- as.character(loci)
  if (!is.null(names(eff))) {
    idx <- match(loci_chr, names(eff))
    if (anyNA(idx)) {
      stop(
        "`locus_efficiency` has names, but not one for every locus",
        call. = FALSE
      )
    }
    eff <- unname(eff[idx])
  }
  if (!is.numeric(eff) || length(eff) != length(loci_chr) ||
      any(!is.finite(eff)) || any(eff <= 0)) {
    stop(
      "`locus_efficiency` must be NULL or a positive finite numeric vector ",
      "with one entry per locus",
      call. = FALSE
    )
  }
  as.numeric(eff)
}

resolve_zero_read_loci <- function(zrl, include_zero, biomass_dropout,
                                   is_missing, data) {
  if (!isTRUE(biomass_dropout) || !isTRUE(include_zero)) {
    return(NULL)
  }
  dims <- dim(is_missing)
  if (is.null(zrl)) {
    return(is_missing)
  }
  if (!is.logical(zrl) || !is.matrix(zrl) ||
      !identical(dim(zrl), as.integer(dims)) || anyNA(zrl)) {
    stop(
      sprintf(
        "`zero_read_loci` must be a logical matrix with %d rows (loci) and %d columns (samples), with no NA values",
        dims[1], dims[2]
      ),
      call. = FALSE
    )
  }
  if (any(zrl & !is_missing)) {
    stop(
      "`zero_read_loci` has TRUE entries where `is_missing` is FALSE ",
      "(observed loci cannot also be zero-read failures)",
      call. = FALSE
    )
  }
  zrl
}
