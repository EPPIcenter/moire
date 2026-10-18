#pragma once

#include <vector>

/// Clone groups: shared clones linked through samples carrying more than
/// one, with their carriers. Ordered by their first carrier. With clone
/// families, family groups: clones linked through such samples or through
/// a family, which is what changes population as a whole.
struct CloneGroup
{
    std::vector<int> samples;
    std::vector<int> clones;
};

/// Joint founder classes at one locus beyond which the group-label move
/// leaves a group where it is: of one clone group's clones, or, in a family
/// group, of its families' family founders. The classes depend only on the
/// carriers' latent genotypes and the families, which the move does not
/// change, so skipping is itself a valid (identity) step. A single clone
/// has at most its carriers' alleles plus one; the bound bites only on
/// groups of several clones carried by samples with many alleles.
inline constexpr int max_group_founder_classes = 512;

/// A clone group's founders at one locus, by class: each clone's alleles in
/// some carrier's latent genotype, then, if any remain, one class for the
/// rest, which every carrier sees as absent.
struct GroupLocusClasses
{
    std::vector<std::vector<int>> alleles;  // [clone in group]
    std::vector<std::vector<int>> rest;     // [clone in group]
    std::vector<int> radix;                 // classes per clone
    int configurations{1};
};
