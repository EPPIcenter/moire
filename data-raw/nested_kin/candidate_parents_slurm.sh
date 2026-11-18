#!/bin/bash
# candidate_parents.R on a fit on CoreHPC, so that the text comes back and
# not the fit: does $MOIRE_DIR/out/$MOIRE_FIT hold candidates for nested
# kin (ADR-0017, step 8)? The text goes to
# $MOIRE_DIR/out/$MOIRE_TAG-candidate_parents.txt and the tables to
# $MOIRE_DIR/out/$MOIRE_TAG-candidate_parents.rds. $MOIRE_LIB (default
# Rlib) names the library under $MOIRE_DIR that holds moire. STEPS and the
# script's other settings pass through with --env. Submit from the package
# root:
#
#   chpc submit data-raw/nested_kin/candidate_parents_slurm.sh \
#     --env MOIRE_DIR=<dir> --env MOIRE_FIT=<name>.rds --env MOIRE_TAG=<tag> \
#     --chdir <dir>
#
#SBATCH --job-name=moire-candidate-parents
#SBATCH --output=logs/%x-%j.out
#SBATCH --partition=cpu,community
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=08:00:00

set -uo pipefail
module load CBI r/4.5.2
lib="$MOIRE_DIR/${MOIRE_LIB:-Rlib}"
export R_LIBS_USER="$lib:$MOIRE_DIR/Rlib"
cd "$MOIRE_DIR/src"
out="$MOIRE_DIR/out"
Rscript data-raw/nested_kin/candidate_parents.R "$lib" "$out/$MOIRE_FIT" \
  "$out/$MOIRE_TAG-candidate_parents.rds" > "$out/$MOIRE_TAG-candidate_parents.txt" 2>&1
