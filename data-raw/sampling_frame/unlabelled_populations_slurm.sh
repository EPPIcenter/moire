#!/bin/bash
# unlabelled_populations.R on CoreHPC: task i fits row i of the job list
# (<rep> <minority> <drift> <arm>), or, for a row of just "summarize",
# summarizes every fit into $MOIRE_DIR/out/$MOIRE_DATA-summary.txt (and
# likewise "convergence", into -convergence.txt); from
# the package source in $MOIRE_DIR/src, the data sets in
# $MOIRE_DIR/$MOIRE_DATA, moire in $MOIRE_DIR/$MOIRE_LIB (default Rlib).
# CHAINS, BURNIN and SAMPLES pass through. Submit from the package root:
#
#   chpc submit data-raw/sampling_frame/unlabelled_populations_slurm.sh \
#     --env MOIRE_DIR=<dir> --env MOIRE_DATA=<data dir> --env MOIRE_JOBS=<job list> \
#     --chdir <dir> --task-list <data dir>/<job list> -- --array=1-<rows>
#
#SBATCH --job-name=moire-unlabelled
#SBATCH --output=logs/%x-%A_%a.out
#SBATCH --partition=cpu,community
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=04:00:00

set -euo pipefail
module load CBI r/4.5.2
MOIRE_LIB_DIR=$MOIRE_DIR/${MOIRE_LIB:-Rlib}
export R_LIBS_USER=$MOIRE_LIB_DIR:$MOIRE_DIR/Rlib
MOIRE_DATA_DIR=$MOIRE_DIR/$MOIRE_DATA
read -r MOIRE_REP MOIRE_MINORITY MOIRE_DRIFT MOIRE_ARM < <(sed -n "${SLURM_ARRAY_TASK_ID}p" "$MOIRE_DATA_DIR/$MOIRE_JOBS")
cd "$MOIRE_DIR/src"
if [ "$MOIRE_REP" = summarize ] || [ "$MOIRE_REP" = convergence ]; then
  mkdir -p "$MOIRE_DIR/out"
  exec Rscript data-raw/sampling_frame/unlabelled_populations.R "$MOIRE_LIB_DIR" "$MOIRE_DATA_DIR" \
    "$MOIRE_REP" > "$MOIRE_DIR/out/$MOIRE_DATA-$MOIRE_REP.txt" 2>&1
fi
Rscript data-raw/sampling_frame/unlabelled_populations.R "$MOIRE_LIB_DIR" "$MOIRE_DATA_DIR" \
  fit "$MOIRE_REP" "$MOIRE_MINORITY" "$MOIRE_DRIFT" "$MOIRE_ARM"
