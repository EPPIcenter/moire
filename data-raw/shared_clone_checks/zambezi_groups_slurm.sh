#!/bin/bash
# zambezi_groups_fit.R as a Slurm job on CoreHPC, from the package source in
# $MOIRE_DIR/src with moire built into $MOIRE_DIR/Rlib, the fit saved to
# $MOIRE_DIR/out/$MOIRE_FIT. Pass the script's environment options
# (GROUP_PARENTS, GROUP_DRIFT_MIN and so on) with --env. Submit from the
# package root with
#
#   chpc submit data-raw/shared_clone_checks/zambezi_groups_slurm.sh \
#     --env MOIRE_DIR=<dir> --env MOIRE_FIT=<name>.rds --env MOIRE_K=1 \
#     --chdir <dir>
#
#SBATCH --job-name=moire-kin-zambezi
#SBATCH --output=logs/%x-%j.out
#SBATCH --partition=cpu,community
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=06:00:00

set -euo pipefail
module load CBI r/4.5.2
export R_LIBS_USER=$MOIRE_DIR/Rlib
cd "$MOIRE_DIR/src"
Rscript data-raw/shared_clone_checks/zambezi_groups_fit.R "$MOIRE_DIR/Rlib" \
  "$MOIRE_DIR/out/$MOIRE_FIT" "$MOIRE_K"
