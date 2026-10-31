#!/bin/sh
# Simulates three landscapes and runs every fit, three at a time (each
# fit uses three cores), then prints the summary. Run from the package
# root: sh data-raw/sampling_frame/run.sh <lib> <out>
lib=$1
out=$2
script=data-raw/sampling_frame/sampling_frame.R
for r in 1 2 3; do
  [ -f "$out/sim_r${r}_even.rds" ] || Rscript $script "$lib" "$out" simulate $r
done
for r in 1 2 3; do for f in even uneven; do for m in k8 spatial k1; do
  [ -f "$out/fit_r${r}_${f}_${m}.rds" ] || echo "$r $f $m"
done; done; done | xargs -P 3 -L 1 sh -c 'Rscript '"$script"' '"$lib"' '"$out"' fit $0 $1 $2'
Rscript $script "$lib" "$out" summarize
