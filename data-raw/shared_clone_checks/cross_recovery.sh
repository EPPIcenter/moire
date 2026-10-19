#!/bin/sh
# ADR-0016, ticket 06: cross_recovery.R for every scenario, 1,000 + 500
# sweeps for the dedup fits and 3,000 + 500 for the clone-family fits,
# four chains, data seeds 24 to 28, fit seeds 11 and 31, four cores,
# largest crosses first. Run from the package root:
#
#   sh data-raw/shared_clone_checks/cross_recovery.sh <lib> <outdir> [scenarios]
#
# Each run writes <outdir>/<scenario>.rds and .log; summarise with
# cross_recovery_summary.R <outdir>.

lib=$1
out=$2
scenarios=${3:-"cross20 cross11 cross6 mixed clones cross3"}
dir=data-raw/shared_clone_checks
mkdir -p "$out"

for s in $scenarios; do
  Rscript $dir/cross_recovery.R "$lib" "$s" 4 1000 500 \
    24:28 "c(11, 31)" 4 "$out/$s.rds" > "$out/$s.log" 2>&1
done
