#!/bin/bash
# paper_config_ess.R as a Slurm job on CoreHPC: effective draws per CPU
# second on Zambezi in the paper's configuration, one chain per seed and
# slot_group_limit, all in parallel (MOIRE_LIMITS limits x MOIRE_SEEDS
# seeds processes; ask for that many CPUs, rounded up to even). From the
# package source in $MOIRE_DIR/$MOIRE_SRC with moire in
# $MOIRE_DIR/$MOIRE_LIB. Submit from the package root with
#
#   chpc submit data-raw/profiling/paper_config_ess_slurm.sh \
#     --env MOIRE_DIR=<dir> --env MOIRE_SRC=<src> --env MOIRE_LIB=<lib> \
#     --env MOIRE_LIMITS=0,10,20 --env MOIRE_SEEDS=4 --chdir <dir>
#
#SBATCH --job-name=moire-ess
#SBATCH --output=logs/%x-%j.out
#SBATCH --partition=cpu,community
#SBATCH --cpus-per-task=12
#SBATCH --mem=12G
#SBATCH --time=08:00:00

set -euo pipefail
module load CBI r/4.5.2
lib="$MOIRE_DIR/$MOIRE_LIB"
export R_LIBS_USER="$lib:$MOIRE_DIR/Rlib"
cd "$MOIRE_DIR/$MOIRE_SRC"
Rscript data-raw/profiling/paper_config_ess.R "$lib@${MOIRE_LIMITS:-0,10,20}" \
  --seeds="${MOIRE_SEEDS:-4}" --burnin="${MOIRE_BURNIN:-2000}" \
  --draws="${MOIRE_DRAWS:-4000}" --out="$MOIRE_DIR/out/ess_${SLURM_JOB_ID}.rds"
