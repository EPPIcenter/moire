#!/bin/sh
# Builds a library of the package with one planted error in its parent
# likeness (parent law, second version, (c)), for the checks that should
# catch it: parent_likeness_exact.R and two_origins_exact.R (the exact
# probes), test-move-state.R (the state probe) and geweke.R. Run from the
# package root:
#
#   sh data-raw/shared_clone_checks/parent_likeness_planted.sh <plant> <lib> [work dir]
#
# It copies the committed tree (git archive HEAD) to the work directory
# (default a fresh temporary one), plants the error and installs into
# <lib>; with <lib> "-" it prints the plant's diff and installs nothing.
# The plants:
#
#   predictive_h0     every group's predictive of one more founder at h = 0
#                     (the family step, the slot move's new clone, the clone
#                     split-merge's placement, the founders' step)
#   outcross_join_h0  a clone joining an outcross weighed at h = 0
#   split_density     the clone split-merge's new family without its h's
#                     prior density
#   pair_density      the kin pair birth's new group without it
#   sib_density       the kin sib birth's new group without it
#   absorb_density    the outcross absorb without the absorbed group's
#                     h's prior density in its reverse
#   family_h          the family step's new family at h's lowest point
#                     (or a half), not a draw of its prior
#   update_prior      the likeness step without h's prior
#   update_stale      the likeness step without rescoring the founder prior
set -e
plant=$1
lib=$2
work=${3:-$(mktemp -d)}
mkdir -p "$work"
git archive HEAD | tar -x -C "$work"
cp -R "$work/src" "$work/.src_before"
before=$(cat "$work"/src/*.cpp | cksum)
case $plant in
  predictive_h0)
    perl -0pi -e 's/(crossed \? &family_outcross_ : nullptr,\n\s*)likeness_of\(family\)\);/$1predictive != nullptr ? 0.0 : likeness_of(family));/' "$work/src/clone_families.cpp" ;;
  outcross_join_h0)
    perl -0pi -e 's/(&family_shares_, &family_fresh_, &family_outcross_,\n\s*)likeness_of\(family\)\);/${1}0.0);/' "$work/src/clone_families.cpp" ;;
  split_density)
    perl -0pi -e 's/log_q \+= draw_likeness\(made\);/draw_likeness(made);/' "$work/src/clone_split_merge.cpp" ;;
  pair_density)
    perl -0pi -e 's/log_q \+= draw_likeness\(g\);/draw_likeness(g);/' "$work/src/kin_tables.cpp" ;;
  sib_density)
    perl -0pi -e 's/double log_q = draw_likeness\(f\);/draw_likeness(f);\n        double log_q = 0.0;/' "$work/src/kin_tables.cpp" ;;
  absorb_density)
    perl -0pi -e 's/double log_reverse = likeness_log_prior_of\(b\);/double log_reverse = 0.0;/' "$work/src/outcross_exchange.cpp" ;;
  family_h)
    perl -0pi -e 's/(g1 = free_family_id\(\);\n\s*)draw_likeness\(g1\);/${1}family_likeness[g1] = likeness_points_.empty() ? 0.5 : likeness_points_[0];/' "$work/src/clone_families.cpp" ;;
  update_prior)
    perl -0pi -e 's/double w = likeness_point_log_prior_\[j\];/double w = 0.0;/; s/params\.parent_likeness_alpha \+ alike,\n(\s*)params\.parent_likeness_beta \+ num_loci - alike,/1.0 + alike,\n${1}1.0 + num_loci - alike,/' "$work/src/clone_families.cpp" ;;
  update_stale)
    perl -0pi -e 's/(family_likeness\[g\] = h;\n    \}\n)    for \(int l = 0; l < num_loci; \+\+l\)\n    \{\n        calculate_founder_prior\(l\);\n        save_founder_prior\(l\);\n    \}\n/$1/' "$work/src/clone_families.cpp" ;;
  *)
    echo "unknown plant $plant" >&2; exit 1 ;;
esac
if [ "$(cat "$work"/src/*.cpp | cksum)" = "$before" ]; then
  echo "plant $plant changed nothing" >&2; exit 1
fi
if [ "$lib" = "-" ]; then
  diff -ru "$work/.src_before" "$work/src" || true
  exit 0
fi
rm -rf "$work/.src_before"
mkdir -p "$lib"
R CMD INSTALL --preclean --no-test-load -l "$lib" "$work" > "$work/install.log" 2>&1
echo "$plant installed into $lib"
