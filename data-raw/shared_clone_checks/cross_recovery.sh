#!/bin/sh
# ADR-0016, ticket 06: cross_recovery.R for every scenario under the star
# (1,000 + 500 sweeps, with the dedup fits) and the urn (3,000 + 500, no
# dedup fits: they do not depend on the law), four chains, data seeds 24 to
# 28, fit seeds 11 and 31, four cores. The laws alternate scenario by
# scenario, largest crosses first, so partial results are paired. Run from
# the package root:
#
#   sh data-raw/shared_clone_checks/cross_recovery.sh <lib> <outdir> [scenarios]
#
# Each run writes <outdir>/<scenario>-<law>.rds and .log; summarise with
# cross_recovery_summary.R <outdir>.

lib=$1
out=$2
scenarios=${3:-"cross20 cross11 cross6 mixed clones cross3"}
dir=data-raw/shared_clone_checks
mkdir -p "$out"

for s in $scenarios; do
  FAMILY_LAW=star DEDUP=1 Rscript $dir/cross_recovery.R "$lib" "$s" 4 1000 500 \
    24:28 "c(11, 31)" 4 "$out/$s-star.rds" > "$out/$s-star.log" 2>&1
  FAMILY_LAW=urn DEDUP=0 Rscript $dir/cross_recovery.R "$lib" "$s" 4 1000 500 \
    24:28 "c(11, 31)" 4 "$out/$s-urn.rds" > "$out/$s-urn.log" 2>&1
done
