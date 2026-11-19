#!/bin/bash
# known_sites_fit.R as a Slurm job on CoreHPC, from the package source in
# $MOIRE_DIR/$MOIRE_SRC (default src) with moire built into $MOIRE_DIR/Rlib, the fit saved to
# $MOIRE_DIR/out/$MOIRE_FIT. Pass BURNIN, SAMPLES, CHAINS and so on with
# --env. $MOIRE_LIB (default Rlib) names the library under $MOIRE_DIR that
# holds moire, so that a newer build can sit beside one a running job
# loaded. Submit from the package root with
#
#   chpc submit data-raw/real_data/known_sites_slurm.sh \
#     --env MOIRE_DIR=<dir> --env MOIRE_FIT=<name>.rds \
#     --env MOIRE_REGION=Zambezi --chdir <dir>
#
#SBATCH --job-name=moire-real-sites
#SBATCH --output=logs/%x-%j.out
#SBATCH --partition=cpu,community
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=1-00:00:00

set -euo pipefail
module load CBI r/4.5.2
lib="$MOIRE_DIR/${MOIRE_LIB:-Rlib}"
export R_LIBS_USER="$lib:$MOIRE_DIR/Rlib"
cd "$MOIRE_DIR/${MOIRE_SRC:-src}"
Rscript data-raw/real_data/known_sites_fit.R "$lib" \
  "$MOIRE_DIR/out/$MOIRE_FIT" "$MOIRE_REGION"
