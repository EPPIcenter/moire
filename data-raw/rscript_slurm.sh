#!/bin/bash
# One validation script under data-raw/ as a Slurm job on CoreHPC, from the
# package source in $MOIRE_DIR/${MOIRE_SRC:-src} (run from its root, as the
# scripts expect) with moire built into $MOIRE_DIR/${MOIRE_LIB:-Rlib}:
#
#   Rscript $MOIRE_SCRIPT $MOIRE_ARGS
#
# with {lib} in MOIRE_ARGS replaced by the library's path and {out} by
# $MOIRE_DIR/out. As an array with MOIRE_TASKS, a file under MOIRE_DIR,
# {row} is replaced by the task's line of it. Its other environment
# (RELATED=true and the like) passes through. Submit from the package
# root, setting -c to the script's cores:
#
#   chpc submit data-raw/rscript_slurm.sh --env MOIRE_DIR=<dir> \
#     --env MOIRE_SRC=<src> --env MOIRE_LIB=<lib> \
#     --env MOIRE_SCRIPT=data-raw/shared_clone_checks/geweke.R \
#     --env "MOIRE_ARGS={lib} 48 20000 TRUE 20000 {out}/geweke.rds" \
#     --chdir <dir> -- --job-name=moire-geweke -c 48 --mem=24G --time=12:00:00
#
#SBATCH --job-name=moire-rscript
#SBATCH --output=logs/%x-%j.out
#SBATCH --partition=cpu,community
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=12:00:00

set -euo pipefail
module load CBI r/4.5.2
lib="$MOIRE_DIR/${MOIRE_LIB:-Rlib}"
export R_LIBS_USER="$lib:$MOIRE_DIR/Rlib"
mkdir -p "$MOIRE_DIR/out"
cd "$MOIRE_DIR/${MOIRE_SRC:-src}"
args=${MOIRE_ARGS:-}
args=${args//\{lib\}/$lib}
args=${args//\{out\}/$MOIRE_DIR/out}
if [ -n "${MOIRE_TASKS:-}" ]; then
  row=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$MOIRE_DIR/$MOIRE_TASKS")
  args=${args//\{row\}/$row}
fi
# Word splitting of $args is intended: one argument per word.
# shellcheck disable=SC2086
exec Rscript "$MOIRE_SCRIPT" $args
