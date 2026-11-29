#!/bin/bash
# Copy the Paper 1 runs from scratch to the lab share, where finished
# results are kept: the production arm files, truth and bundles
# (out/paper1_v2), and the fits, fields, truth extras and summaries
# (out/paper1_v2_rich). Submit after the runs, from the package root:
#
#   chpc submit data-raw/transmission_sim/paper1_archive.sh --project moire-kin \
#     -- -d afterany:<job ids>
#
#SBATCH --job-name=moire-paper1-archive
#SBATCH --output=logs/%x-%j.out
#SBATCH --partition=cpu,community
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=06:00:00

set -euo pipefail
moire_src=/mnt/scratch/user/mamurphy/moire-kin/out
moire_dest=/mnt/fac/CX000058_DS1/users/mamurphy/moire-paper1
mkdir -p "$moire_dest"
# -rlt, not -a: the share's user directory is owned by root.
for moire_run in paper1_v2 paper1_v2_rich; do
  rsync -rlt --exclude '*.tmp.*' "$moire_src/$moire_run/" "$moire_dest/$moire_run/"
  echo "$moire_run: $(ls "$moire_dest/$moire_run") copied"
done
for moire_part in fits rich data truth_extras; do
  echo "paper1_v2_rich/$moire_part: $(ls "$moire_dest/paper1_v2_rich/$moire_part" | wc -l) files"
done
