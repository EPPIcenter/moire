#!/bin/sh
# Builds a library of the package with one planted error in its sides
# (parent law, second version, (b)), for the checks that should catch it:
# sides_exact.R (the exact probes), test-move-state.R (the state probe) and
# geweke.R. Run from the package root:
#
#   sh data-raw/shared_clone_checks/sides_planted.sh <plant> <lib> [work dir]
#
# It copies the committed tree (git archive HEAD) to the work directory
# (default a fresh temporary one), plants the error and installs into
# <lib>; with <lib> "-" it prints the plant's diff and installs nothing.
# The plants:
#
#   predictive_star   every family's predictive of one more clone at side *,
#                     whatever the side asked (the family step, the slot
#                     move's new clone, the clone split-merge's placement)
#   founders_star     the founders' step at side * for every clone
#   exclusion_join    a clone joining a family as a member at a side
#                     another member holds (family step, slot move's new
#                     clone, split-merge)
#   exclusion_sides   the side step letting two members hold one side
#   join_norm         a member joining without the normaliser's change
#                     Z_n / Z_(n + 1)
#   sides_prior       the side step without the sides' prior
#   lone_side         the family step's new family's side at *, not drawn
#   split_density     the clone split-merge's new family without its
#                     clone's side's density
#   member_density    the kin member birth without its side's density
#   sib_density       the kin sib birth without its two sides' density
#   absorb_density    the outcross absorb without its block's side's
#                     density
#   release_density   the outcross release without its members' sides'
#                     density
#   zeta_norm         zeta's step without the families' normalisers
set -e
plant=$1
lib=$2
work=${3:-$(mktemp -d)}
mkdir -p "$work"
git archive HEAD | tar -x -C "$work"
cp -R "$work/src" "$work/.src_before"
before=$(cat "$work"/src/*.cpp "$work"/src/*.h | cksum)
case $plant in
  predictive_star)
    perl -0pi -e 's/return pred\[3 \* locus \+ side\];/return pred[3 * locus];/' "$work/src/clone_families.cpp" ;;
  founders_star)
    perl -0pi -e 's/const int side = side_of\(c\);\n(\s*)family_locus_log_mass\(clone_family/const int side = 0;\n${1}family_locus_log_mass(clone_family/' "$work/src/clone_sharing.cpp" ;;
  exclusion_join)
    perl -0pi -e 's/if \(side != 0 and held\[side\] > 0\)\n(\s*)\{\n(\s*)return -std::numeric_limits<double>::infinity\(\);/if (false)\n$1\{\n$2return -std::numeric_limits<double>::infinity();/' "$work/src/chain.h" ;;
  exclusion_sides)
    perl -0pi -e 's/if \(member and side != 0 and held\[side\] > 0\)/if (false)/' "$work/src/clone_sides.cpp" ;;
  join_norm)
    perl -0pi -e 's/return member_side_log_prior\(side\) \+ member_side_log_norm\(members\) -\n\s*member_side_log_norm\(members \+ 1\);/return member_side_log_prior(side);/' "$work/src/chain.h" ;;
  sides_prior)
    perl -0pi -e 's/weights\[side\] =\n(\s*)member \? member_side_log_prior\(side\) : partial_side_log_prior\(side\);/weights[side] = 0.0;/' "$work/src/clone_sides.cpp" ;;
  lone_side)
    perl -0pi -e 's/if \(g1 < 0\)\n(\s*)\{\n(\s*)draw_lone_side\(c\);/if (g1 < 0 and sides_active())\n$1\{\n$2clone_side[c] = 0;/' "$work/src/clone_families.cpp" ;;
  split_density)
    perl -0pi -e 's/log_q \+= draw_lone_side\(clone\);/draw_lone_side(clone);/' "$work/src/clone_split_merge.cpp" ;;
  member_density)
    perl -0pi -e 's/double log_q = draw \? draw_member_side\(clone, members\)\n\s*: member_side_log_density\(clone, members\);/double log_q = 0.0;\n    if (draw) draw_member_side(clone, members);/' "$work/src/kin_tables.cpp" ;;
  sib_density)
    perl -0pi -e 's/log_q \+= draw_member_sides\(\{ci, cj\}\);/draw_member_sides({ci, cj});/' "$work/src/kin_tables.cpp" ;;
  absorb_density)
    perl -0pi -e 's/log_forward \+= outcross_side_weights_\[side\] - total;//' "$work/src/outcross_exchange.cpp" ;;
  release_density)
    perl -0pi -e 's/log_forward \+= draw_member_sides\(members\);/draw_member_sides(members);/' "$work/src/outcross_exchange.cpp" ;;
  zeta_norm)
    perl -0pi -e 's/res -= member_side_log_norm\(n, zeta\);/(void)n;/' "$work/src/clone_sides.cpp" ;;
  *)
    echo "unknown plant $plant" >&2; exit 1 ;;
esac
if [ "$(cat "$work"/src/*.cpp "$work"/src/*.h | cksum)" = "$before" ]; then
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
