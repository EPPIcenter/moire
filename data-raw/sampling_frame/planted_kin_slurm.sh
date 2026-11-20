#!/bin/bash
# planted_kin.R's fits as a Slurm array on CoreHPC: task i fits row i of
# the job list (<rep> <frame> <kin> <floor>, as planted_kin.sh writes
# them), from the package source in $MOIRE_DIR/src, reading and writing
# the data sets in $MOIRE_DIR/${MOIRE_DATA:-data}, with moire built into
# $MOIRE_DIR/${MOIRE_LIB:-Rlib}. NUM_LOCI, NUM_ALLELES, NUM_SAMPLES,
# KIN_NEIGHBOURS, DESCENT_SHARE and OUTCROSS pass through to
# planted_kin.R; a row of just <rep> simulates that replicate.
# Submit from the package root with
#
#   chpc submit data-raw/sampling_frame/planted_kin_slurm.sh \
#     --env MOIRE_DIR=<dir> --env MOIRE_JOBS=<job list in data/> \
#     --chdir <dir> -- --array=1-<rows>
#
#SBATCH --job-name=moire-kin-fit
#SBATCH --output=logs/%x-%A_%a.out
#SBATCH --partition=cpu,community
#SBATCH --cpus-per-task=4
#SBATCH --mem=1G
#SBATCH --time=03:00:00

set -euo pipefail
module load CBI r/4.5.2
lib="$MOIRE_DIR/${MOIRE_LIB:-Rlib}"
export R_LIBS_USER="$lib:$MOIRE_DIR/Rlib"
MOIRE_DATA_DIR=$MOIRE_DIR/${MOIRE_DATA:-data}
read -r MOIRE_REP MOIRE_FRAME MOIRE_KIN MOIRE_FLOOR < <(sed -n "${SLURM_ARRAY_TASK_ID}p" "$MOIRE_DATA_DIR/$MOIRE_JOBS")
# MOIRE_SRC (default src): the source directory under MOIRE_DIR, so that
# a job runs the scripts of the build it loads.
cd "$MOIRE_DIR/${MOIRE_SRC:-src}"
# A row of just <rep> simulates that replicate (its landscape must be in
# the data directory already: landscapes don't regenerate across machines).
if [ -z "${MOIRE_FRAME:-}" ]; then
  exec Rscript data-raw/sampling_frame/planted_kin.R "$lib" "$MOIRE_DATA_DIR" \
    simulate "$MOIRE_REP"
fi
Rscript data-raw/sampling_frame/planted_kin.R "$lib" "$MOIRE_DATA_DIR" \
  fit "$MOIRE_REP" "$MOIRE_FRAME" "$MOIRE_KIN" "$MOIRE_FLOOR"
