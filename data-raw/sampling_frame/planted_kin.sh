#!/bin/sh
# planted_kin.R end to end: simulate three replicates, fit each frame with
# kin planted and with none at the default floor (0.4), and the planted
# data of replicate 1 unfloored (0), three fits at a time, then summarize.
# Run from the package root: sh data-raw/sampling_frame/planted_kin.sh <lib> <out>
lib=$1
out=$2
script=data-raw/sampling_frame/planted_kin.R
for r in 1 2 3; do
  [ -f "$out/kin_r${r}_uneven_none.rds" ] || Rscript $script "$lib" "$out" simulate $r
done
{
  for r in 1 2 3; do for f in even uneven; do for k in planted none; do
    echo "$r $f $k 0.4"
  done; done; done
  echo "1 even planted 0"; echo "1 uneven planted 0"
} | while read r f k fl; do
  [ -f "$out/kinfit_r${r}_${f}_${k}_f${fl}.rds" ] || echo "$r $f $k $fl"
done | xargs -P 3 -L 1 sh -c 'Rscript '"$script"' '"$lib"' '"$out"' fit $0 $1 $2 $3 > '"$out"'/log_$0_$1_$2_$3.txt 2>&1'
Rscript $script "$lib" "$out" summarize
