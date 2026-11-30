# Longer exact-resume and extension verification across model configurations
# using real SIGKILL subprocesses and fresh-process `resume_mcmc()` calls.
#
# Run from the package root against an installed library:
#
#   Rscript data-raw/store_checks/exact_resume.R <lib>
#
# Set CONFIGS=<regex> in the environment to filter configurations.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) {
  stop("usage: Rscript data-raw/store_checks/exact_resume.R <lib>")
}
lib <- normalizePath(args[1L], mustWork = TRUE)
config_filter <- Sys.getenv("CONFIGS", "")

suppressMessages(library(moire, lib.loc = lib))
for (pkg in c("nanoparquet", "jsonlite", "callr")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Required package not installed: ", pkg)
  }
}

normalize_events <- function(ev, drop_resumed = FALSE, extended = FALSE) {
  if (nrow(ev) == 0L) {
    return(ev)
  }
  ev <- as.data.frame(ev, stringsAsFactors = FALSE)
  if (isTRUE(drop_resumed)) {
    ev <- ev[ev$type != "run_resumed", , drop = FALSE]
  }
  if (isTRUE(extended)) {
    if ("chain" %in% names(ev)) {
      keep <- rep(TRUE, nrow(ev))
      for (ch in unique(ev$chain)) {
        hits <- which(ev$chain == ch & ev$type == "run_ended")
        if (length(hits) > 1L) keep[hits[-length(hits)]] <- FALSE
      }
      ev <- ev[keep, , drop = FALSE]
    } else {
      hits <- which(ev$type == "run_ended")
      if (length(hits) > 1L) ev <- ev[-hits[-length(hits)], , drop = FALSE]
    }
  }
  ev$wall_time <- NULL
  ev$payload <- vapply(seq_len(nrow(ev)), function(i) {
    ty <- ev$type[[i]]
    if (ty %in% c("window_closed", "run_ended")) {
      p <- jsonlite::fromJSON(ev$payload[[i]], simplifyVector = FALSE)
      p$seconds <- NULL
      return(moire:::encode_event_payload(p))
    }
    if (isTRUE(extended) && identical(ty, "run_started")) {
      p <- jsonlite::fromJSON(ev$payload[[i]], simplifyVector = FALSE)
      p$samples <- NULL
      return(moire:::encode_event_payload(p))
    }
    ev$payload[[i]]
  }, character(1))
  rownames(ev) <- NULL
  ev
}

assert_exact_parity <- function(resumed_dir, ref_dir, label,
                                record_latent = FALSE, extended = FALSE) {
  st_res <- open_moire_store(resumed_dir)
  st_ref <- open_moire_store(ref_dir)

  model_ref <- moire:::fit_model(st_ref)
  if (!identical(moire:::fit_model(st_res), model_ref)) {
    stop(label, ": resolved fit_model() mismatch")
  }

  omitted <- c(
    "llik_burnin", "llik_sample", "prior_burnin", "prior_sample",
    "posterior_burnin", "posterior_sample", "data_llik",
    "swap_store", "acceptance_rates", "sampling_variances",
    "max_runtime_reached", "total_runtime",
    if (!isTRUE(record_latent)) "latent_genotypes"
  )
  fields <- setdiff(moire:::model_chain_fields(model_ref), omitted)
  v_res <- moire:::fit_view(st_res, fields)
  v_ref <- moire:::fit_view(st_ref, fields)
  if (!identical(v_res$chains, v_ref$chains)) {
    stop(label, ": fit_view() chains differ from reference")
  }

  schema <- moire:::store_schema(model_ref, st_ref$analysis$sampler_args)
  for (tbl in setdiff(names(schema), "events")) {
    df_res <- read_store_table(st_res, tbl)
    df_ref <- read_store_table(st_ref, tbl)
    if (!identical(df_res, df_ref)) {
      stop(label, ": table mismatch on ", tbl)
    }
  }

  ev_res <- normalize_events(read_store_table(st_res, "events"),
                             drop_resumed = TRUE, extended = extended)
  ev_ref <- normalize_events(read_store_table(st_ref, "events"),
                             drop_resumed = FALSE, extended = extended)
  if (!identical(ev_res, ev_ref)) {
    stop(label, ": events table mismatch")
  }

  for (cn in names(st_ref$run_dirs)) {
    ck_res <- readRDS(file.path(resumed_dir, cn, "checkpoint.rds"))
    ck_ref <- readRDS(file.path(ref_dir, cn, "checkpoint.rds"))
    ck_res$run_id <- NULL
    ck_ref$run_id <- NULL
    if (!identical(ck_res, ck_ref)) {
      stop(label, ": checkpoint.rds mismatch on ", cn)
    }
  }

  if (length(st_ref$analysis$sampler_args$pt_chains) > 1L) {
    p_res <- plot_chain_swaps(st_res)
    p_ref <- plot_chain_swaps(st_ref)
    for (i in seq_along(p_ref)) {
      if (!identical(p_res[[i]]$data, p_ref[[i]]$data)) {
        stop(label, ": plot_chain_swaps() mismatch on chain ", i)
      }
    }
  }
}

run_in_subproc <- function(run_args, kill_stage = NULL, kill_window = NULL,
                           kill_chain = 1L) {
  callr::r(
    function(lib, run_args, kill_stage, kill_window, kill_chain) {
      suppressMessages(library(moire, lib.loc = lib))
      if (!is.null(kill_stage)) {
        options(moire.store_hook = function(stage, chain, window) {
          if (identical(stage, kill_stage) &&
              identical(as.integer(chain), as.integer(kill_chain)) &&
              identical(as.integer(window), as.integer(kill_window))) {
            tools::pskill(Sys.getpid(), tools::SIGKILL)
          }
        })
      }
      do.call(run_mcmc, run_args)
      TRUE
    },
    args = list(
      lib = lib,
      run_args = run_args,
      kill_stage = kill_stage,
      kill_window = kill_window,
      kill_chain = kill_chain
    )
  )
}

resume_in_subproc <- function(path, ...) {
  resume_args <- c(list(path = path), list(...))
  callr::r(
    function(lib, resume_args) {
      suppressMessages(library(moire, lib.loc = lib))
      do.call(resume_mcmc, resume_args)
      TRUE
    },
    args = list(lib = lib, resume_args = resume_args)
  )
}

check_sigkill_case <- function(name, run_args, kill_points, record_latent = FALSE) {
  t0 <- Sys.time()
  ref_dir <- tempfile(paste0("moire-check-ref-", name, "-"))
  on.exit(unlink(ref_dir, recursive = TRUE), add = TRUE)
  run_in_subproc(c(run_args, list(output_dir = ref_dir)))

  for (kp in kill_points) {
    kill_dir <- tempfile(paste0("moire-check-kill-", name, "-"))
    on.exit(unlink(kill_dir, recursive = TRUE), add = TRUE)
    err <- tryCatch(
      run_in_subproc(
        c(run_args, list(output_dir = kill_dir)),
        kill_stage = kp$stage,
        kill_window = kp$window,
        kill_chain = if (is.null(kp$chain)) 1L else kp$chain
      ),
      error = function(e) e
    )
    if (!inherits(err, "error")) {
      stop(sprintf("%s (%s w=%d): child was not killed as expected",
                   name, kp$stage, kp$window))
    }
    resume_in_subproc(kill_dir)
    assert_exact_parity(
      kill_dir, ref_dir,
      label = sprintf("%s [%s w=%d c=%d]", name, kp$stage, kp$window,
                      if (is.null(kp$chain)) 1L else kp$chain),
      record_latent = record_latent
    )
  }
  dt <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  cat(sprintf("PASS  %-34s (%d kill points, %.1fs)\n", name, length(kill_points), dt))
}

check_extend_case <- function(name, base_args, short_samples, long_samples) {
  t0 <- Sys.time()
  ref_dir <- tempfile(paste0("moire-check-extref-", name, "-"))
  ext_dir <- tempfile(paste0("moire-check-ext-", name, "-"))
  on.exit(unlink(c(ref_dir, ext_dir), recursive = TRUE), add = TRUE)

  run_in_subproc(c(base_args, list(samples_per_chain = long_samples, output_dir = ref_dir)))
  run_in_subproc(c(base_args, list(samples_per_chain = short_samples, output_dir = ext_dir)))
  resume_in_subproc(ext_dir, samples_per_chain = long_samples)
  assert_exact_parity(ext_dir, ref_dir, label = paste(name, "extend"), extended = TRUE)

  dt <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  cat(sprintf("PASS  %-34s (extend %d -> %d, %.1fs)\n",
              name, short_samples, long_samples, dt))
}

# Build synthetic fixtures
set.seed(4L)
sim_k3 <- simulate_data(
  coi_rate = 2, num_samples = 18L,
  locus_freq_alphas = replicate(6L, rep(1, 5L), simplify = FALSE),
  epsilon_pos = 0.01, epsilon_neg = 0.08,
  clone_sharing_fraction = 0.8, clone_concentration = 2,
  clone_families = TRUE, group_drift = 0.6, family_joining_rate = 2 / 3
)

set.seed(1L)
sim_ks <- simulate_data(
  coi_rate = 2.5, num_samples = 16L,
  locus_freq_alphas = replicate(6L, rep(1, 5L), simplify = FALSE),
  epsilon_pos = 0.01, epsilon_neg = 0.08,
  clone_sharing_fraction = 0.8, clone_concentration = 2,
  clone_families = TRUE, group_drift = 0.6, family_joining_rate = 2 / 3
)
ks_sites <- rep(c("North", "South", "East"), length.out = length(sim_ks$sample_ids))
ks_coords <- cbind(c(0, 12, 6), c(0, 0, 10))
rownames(ks_coords) <- c("North", "South", "East")

set.seed(2003L)
sim_rc_base <- simulate_data(
  coi_rate = 2, num_samples = 12L,
  locus_freq_alphas = replicate(5L, rep(1, 4L), simplify = FALSE),
  epsilon_pos = 0.01, epsilon_neg = 0.08
)
long_rc <- as_long_form_data(sim_rc_base)
long_rc$reads <- sample(50:500, nrow(long_rc), replace = TRUE)
sim_rc <- load_long_form_data(long_rc, warn_uninformative = FALSE)

nam_long <- as.data.frame(moire::namibia_data)
nam_ids <- unique(nam_long$sample_id)[seq_len(30L)]
nam_sub <- load_long_form_data(
  nam_long[nam_long$sample_id %in% nam_ids, c("sample_id", "locus", "allele")],
  warn_uninformative = FALSE
)

checks <- list(
  unlabelled_k3_pt3 = function() {
    check_sigkill_case(
      "unlabelled_k3_pt3",
      list(
        data = sim_k3, is_missing = sim_k3$is_missing,
        num_populations = 3L, population_coi = TRUE,
        hierarchical_drift = TRUE, sample_ancestral = TRUE,
        label_gibbs_interval = "auto",
        clone_sharing = TRUE, clone_families = TRUE, group_parents = 0L,
        clone_formation_fraction = 0.25,
        pt_chains = 3L, burnin = 200L, samples_per_chain = 200L,
        thin = 5L, window = 60L, verbose = FALSE, seed = 2101L
      ),
      list(
        list(stage = "checkpoint_written", window = 1L),
        list(stage = "checkpoint_written", window = 3L),
        list(stage = "tables_written", window = 5L),
        list(stage = "marker_written", window = 5L),
        list(stage = "checkpoint_written", window = 5L)
      )
    )
  },
  known_sites_parent_law_site_field = function() {
    check_sigkill_case(
      "known_sites_parent_law_site_field",
      list(
        data = sim_ks, is_missing = sim_ks$is_missing,
        population_labels = ks_sites,
        site_field = TRUE, site_coordinates = ks_coords,
        clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
        free_origin = TRUE, descent_share = TRUE, parent_sides = TRUE,
        outcross = TRUE, clone_formation_fraction = 0.4,
        record_latent_genotypes = TRUE,
        burnin = 100L, samples_per_chain = 100L,
        thin = 4L, window = 36L, verbose = FALSE, seed = 2102L
      ),
      list(
        list(stage = "checkpoint_written", window = 0L),
        list(stage = "marker_written", window = 3L),
        list(stage = "tables_written", window = 4L)
      ),
      record_latent = TRUE
    )
  },
  count_obs_co_transmission_extend = function() {
    check_extend_case(
      "count_obs_co_transmission_extend",
      list(
        data = sim_rc, count_observation = TRUE, co_transmission = TRUE,
        pt_chains = 2L, burnin = 80L, thin = 5L, window = 50L,
        verbose = FALSE, seed = 2103L
      ),
      short_samples = 100L,
      long_samples = 200L
    )
  },
  namibia_subset_two_chains = function() {
    check_sigkill_case(
      "namibia_subset_two_chains",
      list(
        data = nam_sub, is_missing = nam_sub$is_missing,
        num_chains = 2L, num_cores = 2L, pt_chains = 2L,
        burnin = 60L, samples_per_chain = 60L,
        thin = 3L, window = 30L, verbose = FALSE, seed = 2104L
      ),
      list(
        list(stage = "marker_written", window = 2L, chain = 2L)
      )
    )
  }
)

selected <- names(checks)
if (nzchar(config_filter)) {
  selected <- selected[grepl(config_filter, selected)]
}
if (!length(selected)) {
  stop("No configurations matched CONFIGS=", config_filter)
}

cat(sprintf("Running %d exact_resume check(s) against lib: %s\n", length(selected), lib))
for (nm in selected) {
  checks[[nm]]()
}
cat("All exact_resume checks passed.\n")
