#!/bin/bash
# Slurm job-array wrapper for unified v4 Paper 1 production cells
# (paper1_v4_run.R) with native resumable Parquet stores, SIGINT flushing,
# and automatic Slurm requeueing.
#
# Submit examples (from package root, after syncing src_<sha> and building Rlib_<sha>):
#
#   # Short array (120 cells: 26 & 50 loci)
#   chpc submit data-raw/transmission_sim/paper1_v4_slurm.sh \
#     --project moire-kin --experiment paper1-v4 \
#     --env MOIRE_DIR=/mnt/scratch/user/mamurphy/moire-kin \
#     --env MOIRE_SRC=src_<sha> --env MOIRE_LIB=Rlib_<sha> \
#     --env MOIRE_OUT=out/paper1_v4 --env MOIRE_REF=out/paper1_v2 \
#     --env MOIRE_TASKS=paper1_v3_tasks_short.txt \
#     --chdir /mnt/scratch/user/mamurphy/moire-kin \
#     -- --job-name=moire-paper1v4-short --array=1-120 -c 4 --mem=16G --time=08:00:00
#
#   # Long array (180 cells: 100 & 150 loci)
#   chpc submit data-raw/transmission_sim/paper1_v4_slurm.sh \
#     --project moire-kin --experiment paper1-v4 \
#     --env MOIRE_DIR=/mnt/scratch/user/mamurphy/moire-kin \
#     --env MOIRE_SRC=src_<sha> --env MOIRE_LIB=Rlib_<sha> \
#     --env MOIRE_OUT=out/paper1_v4 --env MOIRE_REF=out/paper1_v2 \
#     --env MOIRE_TASKS=paper1_v3_tasks_long.txt \
#     --chdir /mnt/scratch/user/mamurphy/moire-kin \
#     -- --job-name=moire-paper1v4-long --array=1-180 -c 4 --mem=16G --time=1-12:00:00
#
#SBATCH --job-name=moire-paper1v4
#SBATCH --output=logs/%x-%A_%a.out
#SBATCH --partition=cpu,community
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --signal=INT@120
#SBATCH --requeue

set -euo pipefail
module load CBI r/4.5.2

: "${MOIRE_DIR:?Set MOIRE_DIR to the scratch run root}"
: "${MOIRE_SRC:?Set MOIRE_SRC to the source directory under MOIRE_DIR}"
: "${MOIRE_LIB:?Set MOIRE_LIB to the R library directory under MOIRE_DIR}"
: "${MOIRE_TASKS:?Set MOIRE_TASKS to the task-list path under MOIRE_DIR}"

lib="${MOIRE_DIR}/${MOIRE_LIB}"
export R_LIBS_USER="${lib}:${MOIRE_DIR}/Rlib:${MOIRE_DIR}/Rlib_storedeps"
out_dir="${MOIRE_DIR}/${MOIRE_OUT:-out/paper1_v4}"
ref_dir="${MOIRE_DIR}/${MOIRE_REF:-out/paper1_v2}"
chains="${MOIRE_CHAINS:-4}"
burnin="${MOIRE_BURNIN:-2000}"
samples="${MOIRE_SAMPLES:-1000}"
cores="${MOIRE_CORES:-${SLURM_CPUS_PER_TASK:-4}}"
window="${PAPER1_WINDOW:-250}"

mkdir -p "${out_dir}" "${MOIRE_DIR}/logs"
cd "${MOIRE_DIR}/${MOIRE_SRC}"

row=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${MOIRE_DIR}/${MOIRE_TASKS}")
if [ -z "${row}" ]; then
  echo "Empty task row for SLURM_ARRAY_TASK_ID=${SLURM_ARRAY_TASK_ID}" >&2
  exit 1
fi

# Word splitting of ${row} is intended: "<scheme> <seed> <loci> <arm>".
# Replace bash with Rscript so Slurm's SIGINT reaches R directly.
# shellcheck disable=SC2086
exec Rscript data-raw/transmission_sim/paper1_v4_run.R \
  "${lib}" "${out_dir}" "${ref_dir}" ${row} \
  "${chains}" "${burnin}" "${samples}" "${cores}" "${window}"
