#include "spanning_series.h"

#include <algorithm>

namespace
{
// The most alleles the subset recurrence serves. Choosing by the allele
// count alone, never by max_n, keeps each value a function of q only.
constexpr int by_subsets_max_alleles = 3;
}  // namespace

void SpanningSeries::grow(int max_n)
{
    const int have = static_cast<int>(factorial_.size());
    if (have > max_n)
    {
        return;
    }
    factorial_.resize(max_n + 1);
    reciprocal_.resize(max_n + 1);
    for (int m = have; m <= max_n; ++m)
    {
        factorial_[m] = m == 0 ? 1.0 : factorial_[m - 1] * m;
        reciprocal_[m] = m == 0 ? 0.0 : 1.0 / m;
    }
}

void SpanningSeries::operator()(std::vector<float> const &q, int max_n,
                                std::vector<double> &out)
{
    const int k = static_cast<int>(q.size());
    out.resize(max_n);
    if (k <= 1)
    {
        // One allele (or none) is carried by any lineage count.
        std::fill(out.begin(), out.end(), 1.0);
        return;
    }
    if (k <= by_subsets_max_alleles)
    {
        by_subsets(q, max_n, out);
        return;
    }
    grow(max_n);
    // series_[m] = [x^m] of the product over the alleles so far, an
    // ordinary power series: zero below m = alleles so far. Multiplying
    // by e^{p x} - 1 convolves it with kernel_[j] = p^j / j!, j >= 1; run
    // over m for each j, the convolution is a shifted multiply-add that
    // vectorizes, and every term is positive.
    series_.assign(max_n + 1, 0.0);
    next_.assign(max_n + 1, 0.0);
    kernel_.resize(max_n + 1);
    series_[0] = 1.0;
    for (int c = 0; c < k; ++c)
    {
        const double p = q[c];
        kernel_[0] = 1.0;
        for (int j = 1; j + c <= max_n; ++j)
        {
            kernel_[j] = kernel_[j - 1] * p * reciprocal_[j];
        }
        std::fill(next_.begin(), next_.end(), 0.0);
        // series_[m - j] is zero below m - j = c, so m runs from j + c.
        for (int j = 1; j + c <= max_n; ++j)
        {
            const double g = kernel_[j];
            const double *src = series_.data() + c;
            double *dst = next_.data() + c + j;
            const int len = max_n - c - j + 1;
            for (int i = 0; i < len; ++i)
            {
                dst[i] += g * src[i];
            }
        }
        series_.swap(next_);
    }
    // q sums to one only to float rounding, which can lift the probability
    // a hair above one at large n.
    for (int n = 1; n <= max_n; ++n)
    {
        out[n - 1] = std::min(1.0, series_[n] * factorial_[n]);
    }
}

void SpanningSeries::by_subsets(std::vector<float> const &q, int max_n,
                                std::vector<double> &out)
{
    // a_S(n) = n! [x^n] prod_{i in S} (e^{q_i x} - 1). Differentiating the
    // product gives a_S(n + 1) = Q_S a_S(n) + sum_{i in S} q_i a_{S - i}(n),
    // Q_S the subset's total, from a_S(0) = [S empty]: every term positive,
    // k 2^(k - 1) terms per n. S - i < S as masks, so ascending masks see
    // their subsets first.
    const int k = static_cast<int>(q.size());
    const int subsets = 1 << k;
    const std::size_t stride = static_cast<std::size_t>(max_n) + 1;
    subset_series_.assign(static_cast<std::size_t>(subsets) * stride, 0.0);
    subset_total_.assign(subsets, 0.0);
    for (int mask = 1; mask < subsets; ++mask)
    {
        const int low = __builtin_ctz(static_cast<unsigned>(mask));
        subset_total_[mask] = subset_total_[mask & (mask - 1)] + q[low];
    }
    subset_series_[0] = 1.0;
    for (int n = 0; n < max_n; ++n)
    {
        for (int mask = 1; mask < subsets; ++mask)
        {
            double next = subset_total_[mask] * subset_series_[mask * stride + n];
            for (int rest = mask; rest != 0; rest &= rest - 1)
            {
                const int i = __builtin_ctz(static_cast<unsigned>(rest));
                next += q[i] * subset_series_[(mask ^ (1 << i)) * stride + n];
            }
            subset_series_[mask * stride + n + 1] = next;
        }
    }
    const double *full = &subset_series_[(subsets - 1) * stride];
    for (int n = 1; n <= max_n; ++n)
    {
        out[n - 1] = std::min(1.0, full[n]);
    }
}
