#pragma once

#ifndef PROBANYMISSING_H
#define PROBANYMISSING_H

#include "combination_indices_generator.h"

#include <vector>

struct probAnyMissingFunctor
{
    probAnyMissingFunctor() = default;

    float operator()(const std::vector<float> &eventProbs, int numEvents);

    std::vector<float> vectorized(const std::vector<float> &eventProbs,
                                  unsigned int numEvents);

    std::vector<float> vectorized(const std::vector<float> &eventProbs,
                                  unsigned int minNumEvents,
                                  unsigned int maxNumEvents);

    // As above, into `out` (resized to maxNumEvents - minNumEvents + 1) so
    // callers in a hot path can reuse the storage.
    void vectorized(const std::vector<float> &eventProbs,
                    unsigned int minNumEvents, unsigned int maxNumEvents,
                    std::vector<float> &out);

    CombinationIndicesGenerator c;

    // Inclusion-exclusion over subsets as bitmasks. ie_base_[mask] is
    // 1 - sum of the subset's probabilities, built by stripping the highest
    // bit so the subtractions run in ascending index order; ie_order_[k]
    // lists the masks of k events by (size, lexicographic), the order the
    // combination generator produces. Together these reproduce the
    // generator-based sums bit for bit without its per-subset work.
    std::vector<float> ie_base_{};
    std::vector<std::vector<unsigned>> ie_order_{};
    void prepare_bases(const std::vector<float> &eventProbs);
    const std::vector<unsigned> &mask_order(int k);

    // Scratch for EGF coverage path (avoids per-call allocation).
    std::vector<double> egf_a{};
    std::vector<double> egf_b{};
    std::vector<double> egf_p_pow{};
};

#endif /* PROBANYMISSING_H */
