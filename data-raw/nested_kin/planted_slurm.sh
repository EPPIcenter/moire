#!/bin/bash
# planted.R's fits as a Slurm array on CoreHPC: task i fits row i of the
# job list (<rep> <arm>), from the package source in $MOIRE_DIR/src,
# reading and writing the data sets in $MOIRE_DIR/$MOIRE_DATA, with moire
# built into $MOIRE_DIR/${MOIRE_LIB:-Rlib}. OUTCROSS, START, CHAINS, BURNIN
# and SAMPLES pass through to planted.R. Submit from the package root:
#
#   chpc submit data-raw/nested_kin/planted_slurm.sh \
#     --env MOIRE_DIR=<dir> --env MOIRE_DATA=<data dir> --env MOIRE_JOBS=<job list> \
#     --chdir <dir> --task-list <data dir>/<job list> -- --array=1-<rows>
#
#SBATCH --job-name=moire-nested-kin
#SBATCH --output=logs/%x-%A_%a.out
#SBATCH --partition=cpu,community
#SBATCH --cpus-per-task=4
#SBATCH --mem=6G
#SBATCH --time=03:00:00

set -euo pipefail
module load CBI r/4.5.2
lib="$MOIRE_DIR/${MOIRE_LIB:-Rlib}"
export R_LIBS_USER="$lib:$MOIRE_DIR/Rlib"
MOIRE_DATA_DIR=$MOIRE_DIR/$MOIRE_DATA
read -r MOIRE_REP MOIRE_ARM < <(sed -n "${SLURM_ARRAY_TASK_ID}p" "$MOIRE_DATA_DIR/$MOIRE_JOBS")
# MOIRE_SRC (default src): the source directory under MOIRE_DIR, so that
# a job runs the scripts of the build it loads.
cd "$MOIRE_DIR/${MOIRE_SRC:-src}"
Rscript data-raw/nested_kin/planted.R "$lib" "$MOIRE_DATA_DIR" fit "$MOIRE_REP" "$MOIRE_ARM"
