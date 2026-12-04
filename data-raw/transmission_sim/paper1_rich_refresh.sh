#!/bin/bash
# Pull the refitted Paper 1 cells' summaries from CoreHPC and redraw the
# figures of what the joint model reports beyond a pair's shared descent.
# Run from the package root:
#
#   data-raw/transmission_sim/paper1_rich_refresh.sh [bundle_dir] [fig_dir]
#
# The fits themselves stay on the cluster, in out/paper1_v2_rich/fits.
set -euo pipefail
bundles=${1:-data-raw/transmission_sim/pilot_out/paper1_v2_interim/bundles}
figs=${2:-manuscript/figures}
rich=data-raw/transmission_sim/pilot_out/paper1_v2_rich
remote=corehpc:/mnt/scratch/user/mamurphy/moire-kin/out/paper1_v2_rich
mkdir -p "$rich/rich" "$rich/truth_extras"
rsync -az "$remote/truth_extras/" "$rich/truth_extras/"
rsync -az "$remote/rich/" "$rich/rich/"
Rscript data-raw/transmission_sim/paper1_rich_tables.R "$bundles" "$rich"
Rscript data-raw/transmission_sim/make_paper1_rich_figures.R "$rich" "$figs"
Rscript data-raw/transmission_sim/paper1_rich_tables_fits.R "$rich" "$bundles"
# One set of stage 2 figures for each cell refitted.
for cell in "facility 26" "facility 50" "facility 100" "facility 150" "reactive 100"; do
  set -- $cell
  if ls "$rich/rich/" | grep -q "$(printf 'rich_paper1_%s_s[0-9]*_l%03d_' "$1" "$2")"; then
    Rscript data-raw/transmission_sim/make_paper1_rich_figures_fits.R "$rich" "$figs" "$1" "$2"
  fi
done
# The worked example for each cell.
for cell in "facility 26" "facility 50" "facility 100" "facility 150" "reactive 100"; do
  set -- $cell
  Rscript data-raw/transmission_sim/make_paper1_rich_example.R "$rich" "$bundles" "$figs" "$1" "$2" || true
done
