#!/bin/bash
# Slurm wrapper for unified v4 Namibia real-data known-sites fits using native
# resumable Parquet stores, site-field NUTS, within-chain threads, and SIGINT
# flushing with automatic requeueing.
#
# Submit examples (from package root):
#   # Zambezi (4 chains x 1 thread = 4 CPUs)
#   chpc submit data-raw/real_data/known_sites_store_slurm.sh \
#     --project moire-kin --experiment namibia-v4 \
#     --env MOIRE_DIR=/mnt/scratch/user/mamurphy/moire-kin \
#     --env MOIRE_SRC=src_<sha> --env MOIRE_LIB=Rlib_<sha> \
#     --env MOIRE_REGION=Zambezi --env MOIRE_OUT=out/namibia_v4 \
#     --env CHAINS=4 --env CORES=4 --env WITHIN_CHAIN_THREADS=1 \
#     --chdir /mnt/scratch/user/mamurphy/moire-kin \
#     -- --job-name=moire-namibia-zambezi -c 4 --mem=16G --time=1-00:00:00
#
#   # All Namibia (N = 2,585, 29 sites; 4 chains x 2 within-chain threads = 8 CPUs)
#   chpc submit data-raw/real_data/known_sites_store_slurm.sh \
#     --project moire-kin --experiment namibia-v4 \
#     --env MOIRE_DIR=/mnt/scratch/user/mamurphy/moire-kin \
#     --env MOIRE_SRC=src_<sha> --env MOIRE_LIB=Rlib_<sha> \
#     --env MOIRE_REGION=all --env MOIRE_OUT=out/namibia_v4 \
#     --env CHAINS=4 --env CORES=4 --env WITHIN_CHAIN_THREADS=2 \
#     --chdir /mnt/scratch/user/mamurphy/moire-kin \
#     -- --job-name=moire-namibia-all -c 8 --mem=48G --time=4-00:00:00
#
#SBATCH --job-name=moire-namibia-v4
#SBATCH --output=logs/%x-%j.out
#SBATCH --partition=cpu,community
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=1-00:00:00
#SBATCH --signal=INT@300
#SBATCH --requeue

set -euo pipefail
module load CBI r/4.5.2

: "${MOIRE_DIR:?Set MOIRE_DIR to the scratch run root}"
: "${MOIRE_SRC:?Set MOIRE_SRC to the source directory under MOIRE_DIR}"
: "${MOIRE_LIB:?Set MOIRE_LIB to the R library directory under MOIRE_DIR}"
: "${MOIRE_REGION:?Set MOIRE_REGION to Zambezi, Kavango, or all}"

lib="${MOIRE_DIR}/${MOIRE_LIB}"
export R_LIBS_USER="${lib}:${MOIRE_DIR}/Rlib:${MOIRE_DIR}/Rlib_storedeps"
out_root="${MOIRE_DIR}/${MOIRE_OUT:-out/namibia_v4}"
tag="${MOIRE_TAG:-${MOIRE_REGION}}"
store_dir="${out_root}/store_${tag}"
summary_rds="${out_root}/namibia_${tag}_summary.rds"

mkdir -p "${out_root}" "${MOIRE_DIR}/logs"
cd "${MOIRE_DIR}/${MOIRE_SRC}"

exec Rscript data-raw/real_data/known_sites_store_fit.R \
  "${lib}" "${store_dir}" "${summary_rds}" "${MOIRE_REGION}"
