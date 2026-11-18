#!/bin/bash
# What to read from a known_sites_fit.R fit with descent shares (ADR-0017,
# step 6), on CoreHPC, so that text and figures come back and not the fit:
# chain_agreement.R, chain_interpretation.R, kin_trace.R, outcross_report.R,
# descent_summary.R and descent_plots.R on $MOIRE_DIR/out/$MOIRE_FIT, the
# last two beside $MOIRE_DIR/out/$MOIRE_WITHOUT, a fit of the same data
# without them. The
# text goes to $MOIRE_DIR/out/$MOIRE_TAG-<script>.txt and the figures to
# $MOIRE_DIR/out/$MOIRE_TAG-plots. $MOIRE_LIB (default Rlib) names the
# library under $MOIRE_DIR that holds moire, so that a build newer than a
# running fit's can sit beside it. $MOIRE_ONLY, if set, names the scripts
# to run (space separated), to rerun one that failed. Submit from the
# package root, after the fit with -- --dependency=afterok:<job>:
#
#   chpc submit data-raw/real_data/descent_report_slurm.sh \
#     --env MOIRE_DIR=<dir> --env MOIRE_FIT=<name>.rds \
#     --env MOIRE_WITHOUT=<name>.rds --env MOIRE_TAG=<tag> --chdir <dir>
#
#SBATCH --job-name=moire-descent-report
#SBATCH --output=logs/%x-%j.out
#SBATCH --partition=cpu,community
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=08:00:00

set -uo pipefail
module load CBI r/4.5.2
lib="$MOIRE_DIR/${MOIRE_LIB:-Rlib}"
export R_LIBS_USER="$lib:$MOIRE_DIR/Rlib"
cd "$MOIRE_DIR/src"
out="$MOIRE_DIR/out"
fit="$out/$MOIRE_FIT"
without="$out/$MOIRE_WITHOUT"
agreement="${fit%.rds}_agreement.rds"
# Each script on its own, so that one failing leaves the others' text.
run() {
  name=$1
  shift
  if [ -n "${MOIRE_ONLY:-}" ] && [[ " $MOIRE_ONLY " != *" $name "* ]]; then return; fi
  Rscript "data-raw/real_data/$name.R" "$lib" "$@" > "$out/$MOIRE_TAG-$name.txt" 2>&1 ||
    echo "$name failed" >> "$out/$MOIRE_TAG-failed.txt"
}
run chain_agreement "$fit"
run chain_interpretation "$fit" "$agreement"
run kin_trace "$fit" "$agreement" "$out/$MOIRE_TAG-trace.rds"
run outcross_report "$fit" "$out/$MOIRE_TAG-outcross.rds"
run descent_summary "$fit" "$without"
run descent_plots "$fit" "$without" "$out/$MOIRE_TAG-plots"
