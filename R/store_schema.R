# Single source of truth for Run store table schemas, Parquet column types,
# phase recording rules, and canonical sampler IDs. Consumed by the export
# producer, the live window converter, and the reader.

PARQUET_INT64 <- "INT64"
PARQUET_INT32 <- "INT32"
PARQUET_INT8 <- list("INT", bit_width = 8L, is_signed = TRUE)
PARQUET_FLOAT <- "FLOAT"
PARQUET_DOUBLE <- "DOUBLE"
PARQUET_STRING <- "STRING"
PARQUET_BOOLEAN <- "BOOLEAN"
PARQUET_LIST_INT32 <- list("LIST", element = "INT32")

store_trace_key_columns <- function() {
  list(
    iteration = PARQUET_INT64,
    phase = PARQUET_STRING,
    window = PARQUET_INT64
  )
}

store_block_key_columns <- function() {
  list(
    window = PARQUET_INT64,
    phase = PARQUET_STRING
  )
}

# Declare every active store table for `(model, sampler_args)`. Each entry is a
# list with `kind` ("structure", "trace", "block", "events"), `phases`
# (character vector of phases in which the table records), and `columns`
# (ordered named list of nanoparquet schema type specs).
store_schema <- function(model, sampler_args) {
  has_counts <- identical(model$observation, "counts")
  has_pt <- length(sampler_args$pt_chains) > 1L

  tables <- list()

  # Static structure tables (<run>/structure/*.parquet)
  tables[["structure/samples"]] <- list(
    kind = "structure",
    phases = character(0),
    columns = list(
      sample_idx = PARQUET_INT32,
      sample_id = PARQUET_STRING,
      site_idx = PARQUET_INT32,
      site = PARQUET_STRING,
      observed_coi = PARQUET_INT32
    )
  )
  tables[["structure/loci"]] <- list(
    kind = "structure",
    phases = character(0),
    columns = list(
      locus_idx = PARQUET_INT32,
      locus = PARQUET_STRING,
      allele_idx = PARQUET_INT32,
      allele = PARQUET_STRING
    )
  )
  obs_cols <- list(
    sample_idx = PARQUET_INT32,
    locus_idx = PARQUET_INT32,
    allele_idx = PARQUET_INT32,
    present = PARQUET_INT8,
    missing = PARQUET_BOOLEAN
  )
  if (has_counts) {
    obs_cols$reads <- PARQUET_DOUBLE
  }
  tables[["structure/observations"]] <- list(
    kind = "structure",
    phases = character(0),
    columns = obs_cols
  )
  if (has_counts) {
    tables[["structure/depth"]] <- list(
      kind = "structure",
      phases = character(0),
      columns = list(
        sample_idx = PARQUET_INT32,
        locus_idx = PARQUET_INT32,
        depth = PARQUET_DOUBLE
      )
    )
  }
  tables[["structure/samplers"]] <- list(
    kind = "structure",
    phases = character(0),
    columns = list(
      sampler = PARQUET_STRING,
      type = PARQUET_STRING,
      target = PARQUET_STRING
    )
  )

  # Light and heavy Trace tables
  run_scalar_cols <- c(
    store_trace_key_columns(),
    list(
      likelihood = PARQUET_FLOAT,
      prior = PARQUET_FLOAT,
      posterior = PARQUET_FLOAT
    ),
    if (!isTRUE(model$population_coi)) {
      list(
        lam_coi = PARQUET_FLOAT,
        mean_coi = PARQUET_DOUBLE
      )
    },
    run_scalars_population_columns(model, sampler_args),
    run_scalars_clone_columns(model, sampler_args)
  )
  tables[["run_scalars"]] <- list(
    kind = "trace",
    phases = c("burn_in", "sampling"),
    columns = run_scalar_cols
  )

  sample_cols <- c(
    store_trace_key_columns(),
    list(
      sample_idx = PARQUET_INT32,
      coi = PARQUET_INT32
    ),
    if (!identical(model$within_host, "independent_strains")) {
      list(relatedness = PARQUET_FLOAT)
    },
    list(
      effective_coi = PARQUET_DOUBLE,
      eps_pos = PARQUET_FLOAT,
      eps_neg = PARQUET_FLOAT
    ),
    samples_population_columns(model, sampler_args)
  )
  tables[["samples"]] <- list(
    kind = "trace",
    phases = c("burn_in", "sampling"),
    columns = sample_cols
  )

  tables[["allele_frequencies"]] <- list(
    kind = "trace",
    phases = "sampling",
    columns = c(
      store_trace_key_columns(),
      list(
        population = PARQUET_INT32,
        locus_idx = PARQUET_INT32,
        allele_idx = PARQUET_INT32,
        frequency = PARQUET_FLOAT
      )
    )
  )

  # Feature-specific tables from disjoint area hooks
  pop_tables <- schema_populations(model, sampler_args)
  if (length(pop_tables)) {
    tables[names(pop_tables)] <- pop_tables
  }
  clone_tables <- schema_clones(model, sampler_args)
  if (length(clone_tables)) {
    tables[names(clone_tables)] <- clone_tables
  }

  if (has_pt) {
    tables[["chains"]] <- list(
      kind = "trace",
      phases = c("burn_in", "sampling"),
      columns = c(
        store_trace_key_columns(),
        list(
          temperature_slot = PARQUET_INT64,
          tempered_chain = PARQUET_INT64,
          temperature = PARQUET_DOUBLE,
          prior = PARQUET_FLOAT,
          likelihood = PARQUET_FLOAT
        )
      )
    )
  }

  # Block tables
  tables[["acceptance"]] <- list(
    kind = "block",
    phases = c("burn_in", "sampling"),
    columns = c(
      store_block_key_columns(),
      list(
        tempered_chain = PARQUET_INT64,
        sampler = PARQUET_STRING,
        accepted = PARQUET_INT64,
        proposed = PARQUET_INT64
      )
    )
  )

  if (has_pt) {
    tables[["swaps"]] <- list(
      kind = "block",
      phases = c("burn_in", "sampling"),
      columns = c(
        store_block_key_columns(),
        list(
          temperature_pair = PARQUET_INT64,
          accepted = PARQUET_INT64,
          attempted = PARQUET_INT64,
          barrier = PARQUET_DOUBLE
        )
      )
    )
  }

  # Events table
  tables[["events"]] <- list(
    kind = "events",
    phases = c("burn_in", "sampling"),
    columns = c(
      store_trace_key_columns(),
      list(
        wall_time = PARQUET_STRING,
        type = PARQUET_STRING,
        payload = PARQUET_STRING
      )
    )
  )

  tables
}

# Canonical sampler lookup table for `<run>/structure/samplers.parquet`,
# matching the Shared Wire Contract sampler IDs.
active_samplers_table <- function(model, sampler_args) {
  add <- function(rows, sampler, type, target) {
    rbind(rows, data.frame(
      sampler = sampler,
      type = type,
      target = target,
      stringsAsFactors = FALSE
    ))
  }

  rows <- data.frame(
    sampler = c(
      "allele_freq", "coi", "eps_neg", "eps_pos", "eff_coi", "full_sample",
      "mean_coi", "drift", "ancestral_freq", "drift_mean", "drift_conc",
      "split", "split_blocked", "label", "merge"
    ),
    type = c(
      "mh", "mh", "mh", "mh", "mh", "mh",
      "mh", "mh", "mh", "mh", "mh",
      "split_merge", "diagnostic", "mh", "split_merge"
    ),
    target = c(
      "allele_frequencies", "coi", "eps_neg", "eps_pos", "effective_coi",
      "sample", "lam_coi", "population_drift", "ancestral_frequencies",
      "population_drift_mean", "population_drift_concentration",
      "populations", "populations", "population_labels", "populations"
    ),
    stringsAsFactors = FALSE
  )

  clone_sharing <- isTRUE(model$clone_sharing)
  k_pop <- as.integer(model$num_populations)

  if (clone_sharing) {
    rows <- add(rows, c("founder_mismatch", "founder_phase"),
                c("mh", "mh"),
                c("founder_mismatch_rate", "clone_founders"))
  }
  if (clone_sharing && k_pop > 1L) {
    rows <- add(rows, c("clone_group", "clone_group_capped"),
                c("gibbs", "diagnostic"),
                c("clone_groups", "clone_groups"))
  }
  if (clone_sharing && isTRUE(sampler_args$kin_table_moves)) {
    rows <- add(rows, c("kin_carrier", "kin_member", "kin_pair", "kin_sib"),
                rep("mh", 4L),
                rep("kin_tables", 4L))
  }
  if (isTRUE(model$clone_families)) {
    rows <- add(rows, c("group_drift", "clone_split", "clone_merge", "group_status"),
                c("mh", "split_merge", "split_merge", "mh"),
                c("group_drift", "clones", "clones", "clones"))
  }
  if (identical(model$observation, "counts")) {
    rows <- add(rows, "within_host_evenness", "mh", "within_host_evenness")
  }
  if (isTRUE(model$site_field)) {
    rows <- add(rows, c("site_field_pcn", "site_field_hyper", "site_field_anc"),
                c("pcn", "mh", "mh"),
                c("site_field", "site_field_hyperparameters", "ancestral_frequencies"))
  }
  if (isTRUE(model$outcross)) {
    rows <- add(rows, c("outcross_absorb", "outcross_release"),
                c("mh", "mh"),
                c("outcross", "outcross"))
  }
  if (identical(model$within_host, "co_transmission")) {
    rows <- add(rows, c("omega", "psi"),
                c("mh", "mh"),
                c("co_transmission_fraction", "co_transmission_duplication"))
  }

  rownames(rows) <- NULL
  rows
}
