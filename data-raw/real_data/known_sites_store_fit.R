#!/usr/bin/env Rscript
# Unified v4 Namibia real-data known-sites runner using a native resumable
# Windowed Parquet run store, default site-field NUTS, log-space allele
# frequencies, clone-slot lineage fix, and opt-in within-chain parallelism.
#
# Usage (from package root):
#   Rscript data-raw/real_data/known_sites_store_fit.R <lib> <store_dir> <summary_rds> <region>
#
# <region> is Zambezi, Kavango, or all.
# Environment variables:
#   BURNIN                 (default 6000)
#   SAMPLES                (default 4000)
#   THIN                   (default 5)
#   WINDOW                 (default 250; must be a multiple of THIN)
#   CHAINS                 (default 4)
#   CORES                  (default CHAINS)
#   WITHIN_CHAIN_THREADS   (default 1; set 2 with -c 8 for `all` Namibia)
#   SEED                   (default 2026)
#   MAX_SHARED_CLONES      (default 4)
#   SLOT_GROUP_LIMIT       (optional override)
#   OUTCROSS               ("true" to enable nested outcrosses; default off)

a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 4L) {
  stop("Usage: Rscript data-raw/real_data/known_sites_store_fit.R <lib> <store_dir> <summary_rds> <region>")
}
lib         <- a[1L]
store_dir   <- a[2L]
summary_rds <- a[3L]
region      <- a[4L]

env_int <- function(name, default) as.integer(Sys.getenv(name, as.character(default)))
chains         <- env_int("CHAINS", 4L)
cores          <- env_int("CORES", chains)
within_threads <- env_int("WITHIN_CHAIN_THREADS", 1L)
burnin         <- env_int("BURNIN", 6000L)
samples        <- env_int("SAMPLES", 4000L)
thin           <- env_int("THIN", 5L)
window         <- env_int("WINDOW", 250L)
seed           <- env_int("SEED", 2026L)
max_clones     <- env_int("MAX_SHARED_CLONES", 4L)
outcross       <- identical(Sys.getenv("OUTCROSS"), "true")

if (nzchar(lib) && lib != "-") {
  suppressMessages(library(moire, lib.loc = lib))
} else {
  suppressMessages(library(moire))
}

stamp <- function(...) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), sprintf(...)))
  flush.console()
}

long <- as.data.frame(moire::namibia_data)
if (region != "all") long <- long[long$Region == region, ]
if (!nrow(long)) stop("no samples in region ", region)
data <- load_long_form_data(long[, c("sample_id", "locus", "allele")],
                            warn_uninformative = FALSE)
facility <- long$HealthFacility[match(data$sample_ids, long$sample_id)]

facilities <- utils::read.csv("data-raw/spatial_namibia/facilities.csv",
                              stringsAsFactors = FALSE)
sites <- sort(unique(facility))
labels <- match(facility, sites)
names(labels) <- data$sample_ids
coordinates <- as.matrix(facilities[match(sites, facilities$HealthFacility),
                                    c("east_km", "north_km")])
if (anyNA(coordinates)) stop("a facility has no coordinates")
rownames(coordinates) <- seq_along(sites)
stamp("Namibia %s: %d samples, %d loci, %d sites | %d chains x %d+%d (thin=%d, window=%d, cores=%d, wthreads=%d)",
      region, length(data$sample_ids), length(data$loci), length(sites),
      chains, burnin, samples, thin, window, cores, within_threads)

dir.create(dirname(store_dir), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(summary_rds), recursive = TRUE, showWarnings = FALSE)

store_is_finished <- function(dir) {
  if (!file.exists(file.path(dir, "analysis.rds"))) return(FALSE)
  an <- readRDS(file.path(dir, "analysis.rds"))
  for (cn in as.character(an$chains)) {
    ck_path <- file.path(dir, cn, "checkpoint.rds")
    if (!file.exists(ck_path)) return(FALSE)
    ck <- readRDS(ck_path)
    if (is.null(ck$samples_done) || is.null(ck$samples_target) ||
        ck$samples_done < ck$samples_target) {
      return(FALSE)
    }
  }
  TRUE
}

call <- c(list(
  data, data$is_missing,
  population_labels = labels,
  site_field = TRUE, site_coordinates = coordinates,
  free_origin = TRUE,
  clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
  descent_share = TRUE, parent_sides = TRUE,
  max_shared_clones = max_clones,
  burnin = burnin, samples_per_chain = samples, thin = thin,
  num_chains = chains, num_cores = cores,
  within_chain_threads = within_threads,
  output_dir = store_dir, window = window,
  seed = seed, verbose = TRUE
),
  if (outcross) list(outcross = TRUE),
  if (nzchar(Sys.getenv("SLOT_GROUP_LIMIT")))
    list(slot_group_limit = env_int("SLOT_GROUP_LIMIT", 20L))
)

t0 <- Sys.time()
run_status <- "completed"
if (store_is_finished(store_dir)) {
  stamp("store already finished at %s; proceeding to summaries", store_dir)
} else if (file.exists(file.path(store_dir, "analysis.rds"))) {
  stamp("resuming store at %s", store_dir)
  run_status <- tryCatch(
    {
      moire::resume_mcmc(store_dir, num_cores = cores, verbose = TRUE)
      "completed"
    },
    moire_interrupted = function(e) {
      stamp("interrupted on resume: %s", conditionMessage(e))
      "interrupted"
    }
  )
} else {
  run_status <- tryCatch(
    {
      do.call(moire::run_mcmc, call)
      "completed"
    },
    moire_interrupted = function(e) {
      stamp("interrupted: %s", conditionMessage(e))
      "interrupted"
    }
  )
}

if (identical(run_status, "interrupted")) {
  job_id <- Sys.getenv("SLURM_JOB_ID", unset = "")
  if (nzchar(job_id)) {
    stamp("requeueing Slurm job %s", job_id)
    system2("scontrol", c("requeue", job_id))
  }
  quit(status = 0L)
}

minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
stamp("MCMC finished in %.1f min; opening store and writing summaries", minutes)
store <- moire::open_moire_store(store_dir)

# Extract NUTS diagnostics from checkpoints
extract_nuts <- function(store) {
  sum_block <- function(obj) {
    acc <- c(attempts = 0, accepts = 0, accept_stat_sum = 0,
             divergences = 0, burnin_divergences = 0,
             total_leapfrog_steps = 0, max_depth_hits = 0,
             infeasible_starts = 0, n_blocks = 0)
    walk <- function(x) {
      if (!is.list(x)) return(invisible(NULL))
      if (!is.null(x$attempts) && !is.null(x$divergences)) {
        acc["attempts"] <<- acc["attempts"] + as.numeric(x$attempts)
        acc["accepts"] <<- acc["accepts"] + as.numeric(x$accepts)
        acc["accept_stat_sum"] <<- acc["accept_stat_sum"] + as.numeric(x$accept_stat_sum)
        acc["divergences"] <<- acc["divergences"] + as.numeric(x$divergences)
        acc["burnin_divergences"] <<- acc["burnin_divergences"] + as.numeric(x$burnin_divergences)
        acc["total_leapfrog_steps"] <<- acc["total_leapfrog_steps"] + as.numeric(x$total_leapfrog_steps)
        acc["max_depth_hits"] <<- acc["max_depth_hits"] + as.numeric(x$max_depth_hits)
        acc["infeasible_starts"] <<- acc["infeasible_starts"] + as.numeric(x$infeasible_starts)
        acc["n_blocks"] <<- acc["n_blocks"] + 1
      } else {
        for (el in x) walk(el)
      }
    }
    walk(obj)
    acc
  }
  by_key <- list()
  for (rdir in store$run_dirs) {
    ck <- readRDS(file.path(rdir, "checkpoint.rds"))
    ch <- ck$state$chains[[1L]]
    for (k in grep("nuts", names(ch), value = TRUE)) {
      v <- sum_block(ch[[k]])
      by_key[[k]] <- if (is.null(by_key[[k]])) v else (by_key[[k]] + v)
    }
  }
  if (!length(by_key)) return(data.frame())
  do.call(rbind, lapply(names(by_key), function(k) {
    v <- by_key[[k]]
    data.frame(
      block = k, n_blocks = as.integer(v["n_blocks"]),
      attempts = v["attempts"], divergences = v["divergences"],
      div_pct = if (v["attempts"] > 0) 100 * v["divergences"] / v["attempts"] else 0,
      burnin_divergences = v["burnin_divergences"],
      max_depth_hits = v["max_depth_hits"],
      infeasible_starts = v["infeasible_starts"],
      mean_accept_stat = if (v["attempts"] > 0) v["accept_stat_sum"] / v["attempts"] else NA_real_,
      mean_leapfrog = if (v["attempts"] > 0) v["total_leapfrog_steps"] / v["attempts"] else NA_real_,
      stringsAsFactors = FALSE
    )
  }))
}

nuts_df <- extract_nuts(store)
rownames(nuts_df) <- NULL
print(nuts_df, row.names = FALSE)

tryCatch(moire::write_summaries(store), error = function(e) {
  stamp("write_summaries warning: %s", conditionMessage(e))
})
invisible(utils::capture.output(flags <- moire::check_fit(store)))
fit_sum <- moire::summarize_fit(store)
shared  <- moire::summarize_shared_clones(store)
kin     <- moire::summarize_kin_rates(store, sites = labels, site_pairs = TRUE)

out <- list(
  region = region, sites = sites, store_dir = store_dir,
  minutes = minutes, flags = flags, nuts_diagnostics = nuts_df,
  fit_summary = fit_sum, shared = shared, kin_rates = kin
)
tmp <- sprintf("%s.tmp.%d", summary_rds, Sys.getpid())
saveRDS(out, tmp); file.rename(tmp, summary_rds)
stamp("DONE Namibia %s: %d flags, summary saved to %s", region, nrow(flags), summary_rds)
