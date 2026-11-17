#!/bin/bash
# The descent-share gate's summaries (ADR-0017, step 6) on CoreHPC, so that
# their text comes back and not the fits: half_relatives.R's summary of
# $MOIRE_DIR/$MOIRE_HALF, and descent_gate.R over planted_kin.R's fits
# with descent shares in $MOIRE_DIR/$MOIRE_ON against those without in
# $MOIRE_DIR/datad0 (no kin) and $MOIRE_DIR/datan0 (kin planted), into
# $MOIRE_DIR/out/$MOIRE_TAG-half.txt and -kin.txt. Submit from the package
# root:
#
#   chpc submit data-raw/sampling_frame/descent_gate_slurm.sh \
#     --env MOIRE_DIR=<dir> --env MOIRE_HALF=<dir> --env MOIRE_ON=<dir> \
#     --env MOIRE_TAG=<tag> --chdir <dir>
#
#SBATCH --job-name=moire-descent-gate
#SBATCH --output=logs/%x-%j.out
#SBATCH --partition=cpu,community
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=03:00:00

set -euo pipefail
module load CBI r/4.5.2
export R_LIBS_USER=$MOIRE_DIR/Rlib
cd "$MOIRE_DIR/src"
mkdir -p "$MOIRE_DIR/out"
Rscript data-raw/sampling_frame/half_relatives.R "$MOIRE_DIR/Rlib" "$MOIRE_DIR/$MOIRE_HALF" \
  summarize > "$MOIRE_DIR/out/$MOIRE_TAG-half.txt" 2>&1
Rscript data-raw/sampling_frame/descent_gate.R "$MOIRE_DIR/Rlib" p2b100000os1fx0n \
  "off=$MOIRE_DIR/datad0" "off=$MOIRE_DIR/datan0" "on=$MOIRE_DIR/$MOIRE_ON" \
  > "$MOIRE_DIR/out/$MOIRE_TAG-kin.txt" 2>&1
