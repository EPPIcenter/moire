#!/bin/sh
# The related-groups fits (K = 1, clone families) on run.sh's data sets,
# three at a time, then the summary. Run from the package root after
# run.sh: sh data-raw/sampling_frame/groups.sh <lib> <out>
lib=$1
out=$2
script=data-raw/sampling_frame/sampling_frame.R
for r in 1 2 3; do for f in even uneven; do
  [ -f "$out/fit_r${r}_${f}_groups.rds" ] || echo "$r $f groups"
done; done | xargs -P 3 -L 1 sh -c 'Rscript '"$script"' '"$lib"' '"$out"' fit $0 $1 $2'
Rscript $script "$lib" "$out" summarize
