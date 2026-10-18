#!/bin/sh
# ADR-0015's population checks over the usual data seeds, for one founder
# law, on at most four cores: one population at K = 8 (data seeds 21 to 23,
# fit seeds 5 and 105, four chains each: 24 chains), two populations from
# random labels (data seeds 31 to 33, fit seeds 3, 103 and 203, two chains
# each: 18 chains), and the no-families data at K = 1 (data seeds 21 to 25,
# two chains each). Clone-family fits only. Run from the package root:
#
#   sh data-raw/shared_clone_checks/population_checks.sh <lib> <star|urn> <outdir> [burnin_factor]
#
# [burnin_factor] multiplies the K = 8 and two-population burn-in (500 and
# 300 sweeps; default 1). K8_FIT_SEEDS overrides the K = 8 fit seeds
# (ticket 04 used "5 105 205 305 405": 60 chains); CHECKS (default
# "k8 two nofam") picks the checks. Each run's report goes to
# <outdir>/<check>-<seeds>.log.

lib=$1
law=$2
out=$3
factor=${4:-1}
k8_fits=${K8_FIT_SEEDS:-5 105}
checks=${CHECKS:-k8 two nofam}
dir=data-raw/shared_clone_checks
mkdir -p "$out"

case " $checks " in *" k8 "*)
for data in 21 22 23; do
  for fit in $k8_fits; do
    DATA_SEED=$data FIT_SEED=$fit FAMILY_LAW=$law RUNS=clone_families CORES=4 \
      Rscript $dir/one_population_k8.R "$lib" 4 $((500 * factor)) \
      > "$out/k8-d$data-f$fit.log" 2>&1
  done
done
;; esac

case " $checks " in *" two "*)
for data in 31 32 33; do
  for fit in 3 103 203; do
    DATA_SEED=$data FIT_SEED=$fit FAMILY_LAW=$law RUNS=clone_families \
      Rscript $dir/two_populations.R "$lib" 2 $((300 * factor)) \
      > "$out/two-d$data-f$fit.log" 2>&1 &
    if [ "$fit" = 103 ]; then wait; fi
  done
  wait
done
;; esac

case " $checks " in *" nofam "*)
for data in 21 22 23 24 25; do
  extra="family_founder_law = '$law', sim_seed = $data"
  Rscript $dir/no_families.R "$lib" "nofam-$data" "$extra" \
    > "$out/nofam-d$data.log" 2>&1 &
  if [ $((data % 2)) = 0 ]; then wait; fi
done
wait
;; esac
