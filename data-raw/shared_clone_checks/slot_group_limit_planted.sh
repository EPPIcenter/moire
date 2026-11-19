#!/bin/sh
# Builds a library of the package with one planted error in the slot
# move's group limit (slot_group_limit; Chain::fill_slot_families), for
# the checks that should catch it: slot_group_limit_exact.R and
# test-clone-slot-conditional-limit.R (the exact probes). Run from the
# package root:
#
#   sh data-raw/shared_clone_checks/slot_group_limit_planted.sh <plant> <lib> [work dir]
#
# It copies the committed tree (git archive HEAD) to the work directory
# (default a fresh temporary one), plants the error and installs into
# <lib>; with <lib> "-" it prints the plant's diff and installs nothing.
# The plants, each a restriction that is not exact:
#
#   with_slot_clone  the allowed groups read the slot's own clone where it
#                    has no other carrier, so they depend on the slot
#   no_skip          a slot whose clone, carried there only, is in a group
#                    outside the allowed ones is redrawn from them, not
#                    left as it is
#   own_group        the slot's clone's group always allowed
#   id_ties          ties at the K-th score broken by group id, which the
#                    model does not have
set -e
plant=$1
lib=$2
work=${3:-$(mktemp -d)}
mkdir -p "$work"
git archive HEAD | tar -x -C "$work"
cp -R "$work/src" "$work/.src_before"
before=$(cat "$work"/src/*.cpp "$work"/src/*.h | cksum)
case $plant in
  with_slot_clone)
    perl -0pi -e 's/fill_slot_families\(i, alone \? held : -1\);/fill_slot_families(i, -1);/' "$work/src/clone_sharing.cpp" ;;
  no_skip)
    perl -0pi -e 's/if \(alone and in_family\(held\) and family_clones\[clone_family\[held\]\] >= 2 and\n\s*!slot_family_allowed_\[clone_family\[held\]\]\)/if (false)/' "$work/src/clone_sharing.cpp" ;;
  own_group)
    perl -0pi -e 's/(fill_slot_families\(i, alone \? held : -1\);)/$1\n                if (held >= 0 and in_family(held)) slot_family_allowed_[clone_family[held]] = 1;/' "$work/src/clone_sharing.cpp" ;;
  id_ties)
    perl -0pi -e 's/(slot_family_allowed_\[g\] = slot_family_score_\[g\] >= least;\n    \})/$1\n    if (static_cast<int>(candidates.size()) > limit)\n    {\n        std::sort(candidates.begin(), candidates.end(), [&](int a, int b) {\n            return slot_family_score_[a] > slot_family_score_[b] or\n                   (slot_family_score_[a] == slot_family_score_[b] and a < b);\n        });\n        for (std::size_t j = 0; j < candidates.size(); ++j)\n        {\n            slot_family_allowed_[candidates[j]] = static_cast<int>(j) < limit;\n        }\n    }/' "$work/src/clone_sharing.cpp" ;;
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
