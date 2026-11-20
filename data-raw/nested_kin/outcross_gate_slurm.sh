#!/bin/bash
# The outcross gate's summaries (ADR-0017, step 8) on CoreHPC, so that
# their text comes back and not the fits, over the fits without `outcross`
# in $MOIRE_DIR/$MOIRE_OFF and with it in $MOIRE_DIR/$MOIRE_ON
# (outcross_gate_data_slurm.sh's directories):
#
#   $MOIRE_TAG-nested-off.txt, -nested-on.txt   planted.R's summary of each
#   $MOIRE_TAG-kin.txt       descent_gate.R over planted_kin.R's fits
#   $MOIRE_TAG-summary.txt   summary_gate.R over the same fits, off then on
#
# in $MOIRE_DIR/out. Submit from the package root, after the fits with
# -- --dependency=afterany:<job>:<job>:
#
#   chpc submit data-raw/nested_kin/outcross_gate_slurm.sh \
#     --env MOIRE_DIR=<dir> --env MOIRE_OFF=<dir> --env MOIRE_ON=<dir> \
#     --env MOIRE_TAG=<tag> --chdir <dir>
#
#SBATCH --job-name=moire-outcross-gate
#SBATCH --output=logs/%x-%j.out
#SBATCH --partition=cpu,community
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=06:00:00

set -uo pipefail
module load CBI r/4.5.2
lib="$MOIRE_DIR/${MOIRE_LIB:-Rlib}"
export R_LIBS_USER="$lib:$MOIRE_DIR/Rlib"
floor=${MOIRE_FLOOR:-p2b100000os1fx0n}
off="$MOIRE_DIR/$MOIRE_OFF"
on="$MOIRE_DIR/$MOIRE_ON"
out="$MOIRE_DIR/out"
mkdir -p "$out"
# MOIRE_SRC (default src): the source directory under MOIRE_DIR, so that
# a job runs the scripts of the build it loads.
cd "$MOIRE_DIR/${MOIRE_SRC:-src}"
# Each summary on its own, so that one failing leaves the others' text.
for arm in off on; do
  dir="$MOIRE_DIR/$([ $arm = off ] && echo "$MOIRE_OFF" || echo "$MOIRE_ON")"
  Rscript data-raw/nested_kin/planted.R "$lib" "$dir" summarize \
    > "$out/$MOIRE_TAG-nested-$arm.txt" 2>&1 || echo "nested $arm failed" >> "$out/$MOIRE_TAG-failed.txt"
done
Rscript data-raw/sampling_frame/descent_gate.R "$lib" "$floor" "off=$off" "on=$on" \
  > "$out/$MOIRE_TAG-kin.txt" 2>&1 || echo "kin failed" >> "$out/$MOIRE_TAG-failed.txt"
# summary_gate.R takes <fit.rds>=<sim.rds> for each fit.
specs() {
  for fit in "$1"/kinfit_r*_f$floor.rds; do
    sim=$(basename "$fit" | sed -e 's/^kinfit_/kin_/' -e "s/_f$floor\.rds$/.rds/")
    echo "$fit=$1/$sim"
  done
}
{
  echo "== without outcross"
  Rscript data-raw/sampling_frame/summary_gate.R "$lib" $(specs "$off")
  echo "== with outcross"
  Rscript data-raw/sampling_frame/summary_gate.R "$lib" $(specs "$on")
} > "$out/$MOIRE_TAG-summary.txt" 2>&1 || echo "summary failed" >> "$out/$MOIRE_TAG-failed.txt"
