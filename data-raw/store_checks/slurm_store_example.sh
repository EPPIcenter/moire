#!/bin/bash
# Slurm job-array template for long MOIRE Parquet run stores with graceful
# SIGINT flushing and automatic resume_mcmc() requeueing.
#
# Key requirements for reliable signal delivery on Slurm:
#   1. Run one R process per independent chain (here as a job array, where each
#      task creates its own single-chain Analysis directory at
#      $OUT_ROOT/run-01/, $OUT_ROOT/run-02/, ..., opened individually via
#      open_moire_store(); $OUT_ROOT itself is only a parent directory). Avoid
#      multi-process `num_cores > 1` forks inside a single Slurm task when
#      relying on SIGINT.
#   2. Request `#SBATCH --signal=INT@<seconds>` with enough lead time to finish
#      the current sweep and flush one Window + Checkpoint (typically 120-300s).
#   3. Launch R with `exec Rscript` so bash does not trap or swallow SIGINT.
#   4. If SIGINT arrives during an R disk write rather than inside C++, atomic
#      writes and `resume_mcmc()`'s crash recovery discard the partial Window
#      and continue cleanly from the last committed Checkpoint.
#
# Submit example (4 independent chains, 4 OpenMP threads per chain for PT):
#   sbatch --export=ALL,DATA_RDS=data.rds,OUT_ROOT=runs/namibia \
#     data-raw/store_checks/slurm_store_example.sh
#
#SBATCH --job-name=moire-store
#SBATCH --output=logs/%x-%A_%a.out
#SBATCH --array=1-4
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --signal=INT@120
#SBATCH --requeue

set -euo pipefail

# module load r/4.5.2

: "${DATA_RDS:?Set DATA_RDS to the path of the saved input data .rds}"
: "${OUT_ROOT:?Set OUT_ROOT to the output directory root}"

RUN_ID=$(printf "run-%02d" "${SLURM_ARRAY_TASK_ID}")
RUN_OUT="${OUT_ROOT}/${RUN_ID}"
BASE_SEED="${BASE_SEED:-1000}"
PT_THREADS="${SLURM_CPUS_PER_TASK:-1}"

mkdir -p "${OUT_ROOT}" logs

# Replace the shell process with Rscript so Slurm's SIGINT reaches R directly.
exec Rscript - "${DATA_RDS}" "${RUN_OUT}" "${SLURM_ARRAY_TASK_ID}" "${BASE_SEED}" "${PT_THREADS}" <<'EOF'
args <- commandArgs(trailingOnly = TRUE)
data_rds   <- args[[1L]]
out_dir    <- args[[2L]]
chain_idx  <- as.integer(args[[3L]])
base_seed  <- as.integer(args[[4L]])
pt_threads <- as.integer(args[[5L]])

library(moire)

# Space per-chain seeds so independent job-array chains do not share RNG streams.
pt_chains <- 4L
chain_seed <- base_seed + (chain_idx - 1L) * pt_chains

run_or_resume <- function() {
  if (file.exists(file.path(out_dir, "analysis.rds"))) {
    message(sprintf("[%s] Resuming store at %s", Sys.time(), out_dir))
    resume_mcmc(out_dir, verbose = TRUE)
  } else {
    message(sprintf("[%s] Starting fresh store at %s (seed = %d)",
                    Sys.time(), out_dir, chain_seed))
    dat <- readRDS(data_rds)
    run_mcmc(
      dat,
      burnin = 4000,
      samples_per_chain = 10000,
      thin = 5,
      num_chains = 1,
      num_cores = 1,
      pt_chains = pt_chains,
      pt_num_threads = pt_threads,
      seed = chain_seed,
      output_dir = out_dir,
      verbose = TRUE
    )
  }
}

status <- tryCatch(
  {
    run_or_resume()
    "completed"
  },
  moire_interrupted = function(e) {
    message(conditionMessage(e))
    "interrupted"
  }
)

if (identical(status, "interrupted")) {
  # Requeue this array task on Slurm so the next allocation calls resume_mcmc().
  job_id <- Sys.getenv("SLURM_ARRAY_JOB_ID", unset = "")
  task_id <- Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "")
  if (nzchar(job_id) && nzchar(task_id)) {
    system2("scontrol", c("requeue", paste0(job_id, "_", task_id)))
  }
  quit(save = "no", status = 0L)
}
EOF
