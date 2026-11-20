#!/bin/bash
# The data of the outcross gate (ADR-0017, step 8) on CoreHPC, once, for
# fits with `outcross` and without to read the same: replicates
# $MOIRE_REPS's landscapes and planted_kin.R's data (planted clones and
# sibships, and no kin), and planted.R's three arms of each (nested kin),
# into $MOIRE_DIR/$MOIRE_OFF, then copied to $MOIRE_DIR/$MOIRE_ON. With
# $MOIRE_FROM, a directory under $MOIRE_DIR, its landscapes and
# planted_kin.R data are taken first, so that fits made before read the
# same data; a replicate with neither is simulated here (a landscape does
# not regenerate across machines, so never copy data without it).
# NUM_ALLELES passes through to planted_kin.R. Submit from the package root:
#
#   chpc submit data-raw/nested_kin/outcross_gate_data_slurm.sh \
#     --env MOIRE_DIR=<dir> --env MOIRE_OFF=<dir> --env MOIRE_ON=<dir> \
#     --env "MOIRE_REPS=1 2 3" --chdir <dir>
#
#SBATCH --job-name=moire-outcross-data
#SBATCH --output=logs/%x-%j.out
#SBATCH --partition=cpu,community
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=02:00:00

set -euo pipefail
module load CBI r/4.5.2
lib="$MOIRE_DIR/${MOIRE_LIB:-Rlib}"
export R_LIBS_USER="$lib:$MOIRE_DIR/Rlib"
off="$MOIRE_DIR/$MOIRE_OFF"
on="$MOIRE_DIR/$MOIRE_ON"
mkdir -p "$off" "$on"
# MOIRE_SRC (default src): the source directory under MOIRE_DIR, so that
# a job runs the scripts of the build it loads.
cd "$MOIRE_DIR/${MOIRE_SRC:-src}"
for rep in $MOIRE_REPS; do
  if [ -n "${MOIRE_FROM:-}" ] && [ -f "$MOIRE_DIR/$MOIRE_FROM/landscape_r$rep.rds" ]; then
    cp -n "$MOIRE_DIR/$MOIRE_FROM"/landscape_r$rep.rds "$MOIRE_DIR/$MOIRE_FROM"/kin_r${rep}_*.rds "$off/"
  fi
  [ -f "$off/kin_r${rep}_uneven_none.rds" ] ||
    Rscript data-raw/sampling_frame/planted_kin.R "$lib" "$off" simulate "$rep"
  for arm in nested3 nested1 unrelated3; do
    [ -f "$off/nested_r${rep}_$arm.rds" ] ||
      Rscript data-raw/nested_kin/planted.R "$lib" "$off" simulate "$rep" "$arm"
  done
  cp -n "$off"/landscape_r$rep.rds "$off"/kin_r${rep}_*.rds "$off"/nested_r${rep}_*.rds "$on/"
done
ls "$off" | wc -l
