// The founder-phase move: two clones carried by one sample exchange their
// founders at a locus.
//
// The founder move (update_founders) draws one clone's founder at one
// locus given the rest. In a sample whose strains are all clones, each of
// its latent alleles is some clone's founder, so a clone that takes
// another's allele leaves its own with no strain: a founder outside the
// latent genotype, at the founder mismatch rate. Two clones can then
// trade alleles only through that state, a locus at a time, and which of
// a sample's alleles go together in a strain (its phase) stays as the
// clones formed. A relative carried beside unrelated strains kept a mix
// of its own alleles and theirs (its own at 54 to 66% of the loci where
// they differ, in the pedigree fits of
// data-raw/shared_clone_checks/pedigree_sides.R), which its group reads
// as a partial member's, the more surely the more loci there are.
//
// The move is a Gibbs step over two states: the founders of two of a
// sample's clones at a locus as they are, or exchanged. The sample's own
// term reads its clones' founders as a set, which the exchange keeps, so
// the states differ in the founder prior of the two clones' groups (or
// tables, for a clone in no group) and in the terms of the clones' other
// carriers. Every pair of every sample's clones at every locus, the
// sample's pairs in random order.

#include "chain.h"

#include <algorithm>
#include <cmath>
#include <utility>

double Chain::phase_log_weight(int first, int second, int locus,
                               std::vector<int> const &carriers)
{
    double res = 0.0;
    const int pair[2] = {first, second};
    for (int k = 0; k < 2; ++k)
    {
        const int c = pair[k];
        if (!in_family(c))
        {
            res += lone_founder_term(c, locus);
        }
        else if (k == 0 or !in_family(first) or clones_[c].family != clones_[first].family)
        {
            const int f = clones_[c].family;
            auto const &members = family_members_[f];
            res += family_locus_log_mass(f, p[clones_[members[0]].population][locus], members,
                                         -1, locus, nullptr);
        }
    }
    for (const int h : carriers)
    {
        // A carrier missing the locus has no term there.
        if (genotyping_data.is_missing(locus, h))
        {
            continue;
        }
        res += sample_temp(h) * founder_transmission(h, locus, founders_at(h, locus));
    }
    return res;
}

void Chain::update_founder_phase(int iteration)
{
    if (!params.clone_sharing)
    {
        return;
    }
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const int num_samples = static_cast<int>(carried_clones.size());
    std::vector<std::vector<int>> holders(clone_founders.size());
    for (int i = 0; i < num_samples; ++i)
    {
        for (const int c : carried_clones[i])
        {
            holders[c].push_back(i);
        }
    }
    if (params.clone_families)
    {
        collect_family_members();
    }

    bool changed = false;
    std::vector<int> carriers;
    for (int i = 0; i < num_samples; ++i)
    {
        auto const &carried = carried_clones[i];
        const int n = static_cast<int>(carried.size());
        if (n < 2)
        {
            continue;
        }
        // The sample's pairs of slots, as x * n + y, in random order: slot
        // order and clone ids say nothing about the clone state.
        phase_pairs_.clear();
        for (int x = 0; x < n; ++x)
        {
            for (int y = x + 1; y < n; ++y)
            {
                phase_pairs_.push_back(x * n + y);
            }
        }
        sampler.shuffle_vec(phase_pairs_);
        for (const int pair : phase_pairs_)
        {
            const int first = carried[pair / n];
            const int second = carried[pair % n];
            // Two clones in no group, of one table and this sample alone:
            // the exchange changes no term.
            if (!in_family(first) and !in_family(second) and
                clones_[first].population == clones_[second].population and
                holders[first].size() == 1 and holders[second].size() == 1)
            {
                continue;
            }
            // The other carriers of one of the two: a carrier of both
            // reads the set, as this sample does.
            carriers.clear();
            for (const int c : {first, second})
            {
                const int other = c == first ? second : first;
                for (const int h : holders[c])
                {
                    if (std::find(holders[other].begin(), holders[other].end(), h) ==
                        holders[other].end())
                    {
                        carriers.push_back(h);
                    }
                }
            }
            for (int l = 0; l < num_loci; ++l)
            {
                int &a = clone_founders[first][l];
                int &b = clone_founders[second][l];
                if (a == b)
                {
                    continue;
                }
                ++founder_phase_attempt;
                const double kept = phase_log_weight(first, second, l, carriers);
                std::swap(a, b);
                const double exchanged = phase_log_weight(first, second, l, carriers);
                // P(exchanged) = 1 / (1 + exp(kept - exchanged)); a state
                // of no mass is never drawn.
                const double u = sampler.sample_unif();
                const bool take =
                    std::isfinite(exchanged) and
                    (!std::isfinite(kept) or u < 1.0 / (1.0 + std::exp(kept - exchanged)));
                if (!take)
                {
                    std::swap(a, b);
                    continue;
                }
                ++founder_phase_accept;
                changed = true;
                for (const int c : {first, second})
                {
                    for (const int h : holders[c])
                    {
                        calculate_genotype_likelihood(h, l);
                        save_genotype_likelihood(h, l);
                    }
                }
            }
        }
    }
    if (!changed)
    {
        return;
    }
    for (int l = 0; l < num_loci; ++l)
    {
        calculate_founder_prior(l);
        save_founder_prior(l);
    }
    accept_llik(calc_new_likelihood());
    prior = calc_new_prior();
}
