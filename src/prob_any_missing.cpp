#include "prob_any_missing.h"

#include <algorithm>
#include <cmath>
#include <vector>

namespace
{
// Hot-path threshold: float inclusion-exclusion for small latent genotypes.
// Larger k uses EGF product (stable, O(k n^2), much faster than 2^k).
constexpr int k_ie_max = 10;

// Sign of a subset's inclusion-exclusion term: + for odd sizes.
inline float ie_sign(unsigned mask)
{
    return (__builtin_popcount(mask) & 1) ? 1.0f : -1.0f;
}

float inclusion_exclusion_float(probAnyMissingFunctor &self,
                                const std::vector<float> &eventProbs,
                                int numEvents)
{
    const int k = static_cast<int>(eventProbs.size());
    self.prepare_bases(eventProbs);
    float prob = 0.0f;
    for (const unsigned mask : self.mask_order(k))
    {
        float base = self.ie_base_[mask];
        float r = ie_sign(mask);
        int multCounter = numEvents;
        while (multCounter > 0)
        {
            if (multCounter & 1)
            {
                r *= base;
            }
            base = (base * base);
            multCounter >>= 1;
        }
        prob += r;
    }
    return prob;
}

// a_m = m! [x^m] prod_i (e^{p_i x} - 1); coverage(n) = a_n.
// Recurrence: new_a[m] = sum_{j=1..m} C(m,j) a[m-j] p^j, new_a[0] = 0.
void fill_egf_coverage(probAnyMissingFunctor &self,
                       const std::vector<float> &eventProbs, int max_n)
{
    const int k = static_cast<int>(eventProbs.size());
    self.egf_a.assign(static_cast<size_t>(max_n) + 1, 0.0);
    self.egf_b.assign(static_cast<size_t>(max_n) + 1, 0.0);
    self.egf_a[0] = 1.0;

    self.egf_p_pow.resize(static_cast<size_t>(max_n) + 1);

    for (int allele = 0; allele < k; ++allele)
    {
        const double p = eventProbs[static_cast<size_t>(allele)];
        std::fill(self.egf_b.begin(), self.egf_b.end(), 0.0);

        self.egf_p_pow[0] = 0.0;
        if (max_n >= 1)
        {
            self.egf_p_pow[1] = p;
        }
        for (int j = 2; j <= max_n; ++j)
        {
            self.egf_p_pow[static_cast<size_t>(j)] =
                self.egf_p_pow[static_cast<size_t>(j - 1)] * p;
        }

        for (int m = 1; m <= max_n; ++m)
        {
            double comb = static_cast<double>(m);  // C(m,1)
            double sum = 0.0;
            for (int j = 1; j <= m; ++j)
            {
                sum += comb * self.egf_a[static_cast<size_t>(m - j)] *
                       self.egf_p_pow[static_cast<size_t>(j)];
                comb *= static_cast<double>(m - j) / static_cast<double>(j + 1);
            }
            self.egf_b[static_cast<size_t>(m)] = sum;
        }
        self.egf_a.swap(self.egf_b);
    }
}

float pam_from_coverage(double coverage)
{
    // Keep result in [0,1]; tiny negatives from roundoff → 0 coverage overshoot.
    const double pam = 1.0 - coverage;
    if (pam <= 0.0)
    {
        return 0.0f;
    }
    if (pam >= 1.0)
    {
        return 1.0f;
    }
    return static_cast<float>(pam);
}

float exact_pam_n_equals_k(const std::vector<float> &eventProbs)
{
    const int k = static_cast<int>(eventProbs.size());
    double cov = 1.0;
    for (float p : eventProbs)
    {
        cov *= p;
    }
    for (int i = 2; i <= k; ++i)
    {
        cov *= i;
    }
    return pam_from_coverage(cov);
}

}  // namespace

float probAnyMissingFunctor::operator()(const std::vector<float> &eventProbs,
                                        int numEvents)
{
    const int k = static_cast<int>(eventProbs.size());
    if (numEvents < k)
    {
        return 1.0f;
    }
    if (k == 0)
    {
        return 0.0f;
    }
    if (numEvents == k)
    {
        return exact_pam_n_equals_k(eventProbs);
    }
    if (k <= k_ie_max)
    {
        return inclusion_exclusion_float(*this, eventProbs, numEvents);
    }

    fill_egf_coverage(*this, eventProbs, numEvents);
    return pam_from_coverage(egf_a[static_cast<size_t>(numEvents)]);
}

std::vector<float> probAnyMissingFunctor::vectorized(
    const std::vector<float> &eventProbs, unsigned int numEvents)
{
    return vectorized(eventProbs, 1, numEvents);
}

std::vector<float> probAnyMissingFunctor::vectorized(
    const std::vector<float> &eventProbs, unsigned int minNumEvents,
    unsigned int maxNumEvents)
{
    std::vector<float> probVec;
    vectorized(eventProbs, minNumEvents, maxNumEvents, probVec);
    return probVec;
}

void probAnyMissingFunctor::vectorized(const std::vector<float> &eventProbs,
                                       unsigned int minNumEvents,
                                       unsigned int maxNumEvents,
                                       std::vector<float> &probVec)
{
    const std::size_t totalEvents = eventProbs.size();
    const int k = static_cast<int>(totalEvents);

    probVec.resize(maxNumEvents - minNumEvents + 1);

    if (maxNumEvents < static_cast<unsigned int>(k))
    {
        std::fill(probVec.begin(), probVec.end(), 1.0f);
        return;
    }

    // Small-k: float inclusion-exclusion, every subset's power series at
    // once. Indexed as n = j + 1 draws, so only minNumEvents = 1 is served
    // here; the chain's callers use nothing else.
    if (k <= k_ie_max and minNumEvents == 1)
    {
        std::fill_n(probVec.begin(), totalEvents - 1, 1.0f);
        std::fill(probVec.begin() + (totalEvents - 1), probVec.end(), 0.0f);
        prepare_bases(eventProbs);
        const auto &order = mask_order(k);
        const std::size_t first = totalEvents - 1;
        // Each subset's power series is a serial multiply chain. Four
        // subsets are advanced together so the chains overlap in the
        // pipeline; the terms still land in probVec in subset order.
        std::size_t s = 0;
        for (; s + 4 <= order.size(); s += 4)
        {
            const float b0 = ie_base_[order[s]];
            const float b1 = ie_base_[order[s + 1]];
            const float b2 = ie_base_[order[s + 2]];
            const float b3 = ie_base_[order[s + 3]];
            float r0 = ie_sign(order[s]);
            float r1 = ie_sign(order[s + 1]);
            float r2 = ie_sign(order[s + 2]);
            float r3 = ie_sign(order[s + 3]);
            for (std::size_t j = 0; j < first; ++j)
            {
                r0 *= b0;
                r1 *= b1;
                r2 *= b2;
                r3 *= b3;
            }
            for (std::size_t j = first; j < maxNumEvents; ++j)
            {
                r0 *= b0;
                r1 *= b1;
                r2 *= b2;
                r3 *= b3;
                float acc = probVec[j];
                acc += r0;
                acc += r1;
                acc += r2;
                acc += r3;
                probVec[j] = acc;
            }
        }
        for (; s < order.size(); ++s)
        {
            const float base = ie_base_[order[s]];
            float r = ie_sign(order[s]);
            for (std::size_t j = 0; j < first; ++j)
            {
                r *= base;
            }
            for (std::size_t j = first; j < maxNumEvents; ++j)
            {
                r *= base;
                probVec[j] += r;
            }
        }
        return;
    }

    // Large-k: one EGF build gives coverage for all n <= maxNumEvents.
    fill_egf_coverage(*this, eventProbs, static_cast<int>(maxNumEvents));
    for (unsigned int n = minNumEvents; n <= maxNumEvents; ++n)
    {
        const size_t out_idx = n - minNumEvents;
        if (static_cast<int>(n) < k)
        {
            probVec[out_idx] = 1.0f;
        }
        else
        {
            probVec[out_idx] =
                pam_from_coverage(egf_a[static_cast<size_t>(n)]);
        }
    }
}

void probAnyMissingFunctor::prepare_bases(const std::vector<float> &eventProbs)
{
    const int k = static_cast<int>(eventProbs.size());
    const unsigned n = 1u << k;
    // Never shrink: regrowing would zero-fill on every change of k.
    if (ie_base_.size() < n)
    {
        ie_base_.resize(n);
    }
    ie_base_[0] = 1.0f;
    for (unsigned mask = 1; mask < n; ++mask)
    {
        const int hi = 31 - __builtin_clz(mask);
        ie_base_[mask] = ie_base_[mask ^ (1u << hi)] - eventProbs[hi];
    }
}

const std::vector<unsigned> &probAnyMissingFunctor::mask_order(int k)
{
    if (static_cast<int>(ie_order_.size()) <= k)
    {
        ie_order_.resize(k + 1);
    }
    auto &order = ie_order_[k];
    if (order.empty())
    {
        for (int size = 1; size <= k; ++size)
        {
            c.reset(k, size);
            while (!c.completed)
            {
                unsigned mask = 0;
                for (const auto j : c.curr)
                {
                    mask |= 1u << j;
                }
                order.push_back(mask);
                c.next();
            }
        }
    }
    return order;
}
