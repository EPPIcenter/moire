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

void SpanningSeries::forward_series(std::vector<double> const &q, int max_n,
                                    std::vector<double> &series_out,
                                    std::vector<double> &spanning_out)
{
    const int k = static_cast<int>(q.size());
    const std::size_t stride = static_cast<std::size_t>(max_n) + 1;
    grow(max_n);
    if (k == 0)
    {
        series_out.assign(stride, 0.0);
        series_out[0] = 1.0;
        spanning_out.assign(max_n, 1.0);
        return;
    }
    if (k > max_n)
    {
        series_out.assign(stride, 0.0);
        spanning_out.assign(max_n, 0.0);
        return;
    }
    const std::size_t prefix_need = static_cast<std::size_t>(k + 1) * stride;
    if (prefix_.size() < prefix_need)
    {
        prefix_.resize(prefix_need);
    }
    const std::size_t kernels_need = static_cast<std::size_t>(k) * stride;
    if (kernels_.size() < kernels_need)
    {
        kernels_.resize(kernels_need);
    }

    // Any single allele can appear at most max_j = max_n - k + 1 times when
    // all k alleles must appear at least once among max_n draws.
    const int max_j = max_n - k + 1;
    prefix_[0] = 1.0;

    // c = 0: convolving the delta at m = 0 with ker_0 copies ker_0 directly.
    {
        const double p0 = q[0];
        double *ker0 = kernels_.data();
        double *row1 = prefix_.data() + stride;
        ker0[0] = 1.0;
        for (int j = 1; j <= max_j; ++j)
        {
            const double val = ker0[j - 1] * p0 * reciprocal_[j];
            ker0[j] = val;
            row1[j] = val;
        }
    }

    for (int c = 1; c < k; ++c)
    {
        const double p = q[c];
        double *ker = kernels_.data() + static_cast<std::size_t>(c) * stride;
        ker[0] = 1.0;
        for (int j = 1; j <= max_j; ++j)
        {
            ker[j] = ker[j - 1] * p * reciprocal_[j];
        }
        const double *prev =
            prefix_.data() + static_cast<std::size_t>(c) * stride;
        double *curr =
            prefix_.data() + static_cast<std::size_t>(c + 1) * stride;
        const int m_hi_next = c + max_j;
        std::fill(curr + c + 1, curr + m_hi_next + 1, 0.0);
        for (int j = 1; j <= max_j; ++j)
        {
            const double g = ker[j];
            const double *src = prev + c;
            double *dst = curr + c + j;
            const int len = max_j - j + 1;
            for (int i = 0; i < len; ++i)
            {
                dst[i] += g * src[i];
            }
        }
    }
    const double *full = prefix_.data() + static_cast<std::size_t>(k) * stride;
    series_out.resize(stride);
    std::fill(series_out.begin(), series_out.begin() + k, 0.0);
    std::copy(full + k, full + stride, series_out.begin() + k);
    spanning_out.resize(max_n);
    std::fill(spanning_out.begin(), spanning_out.begin() + (k - 1), 0.0);
    for (int n = k; n <= max_n; ++n)
    {
        spanning_out[n - 1] = full[n] * factorial_[n];
    }
}

void SpanningSeries::backward_adjoint(std::vector<double> const &q, int max_n,
                                      std::vector<double> const &u,
                                      std::vector<double> &grad_out)
{
    const int k = static_cast<int>(q.size());
    grad_out.resize(k);
    if (k == 0 || k > max_n)
    {
        std::fill(grad_out.begin(), grad_out.end(), 0.0);
        return;
    }
    const std::size_t stride = static_cast<std::size_t>(max_n) + 1;
    const double *full = prefix_.data() + static_cast<std::size_t>(k) * stride;
    double s_common = 0.0;
    for (int d = k + 1; d <= max_n; ++d)
    {
        s_common += u[d] * full[d - 1];
    }
    if (adj_.size() < static_cast<std::size_t>(max_n))
    {
        adj_.resize(max_n);
    }
    if (adj_next_.size() < static_cast<std::size_t>(max_n))
    {
        adj_next_.resize(max_n);
    }
    for (int m = k - 1; m < max_n; ++m)
    {
        adj_[m] = u[m + 1];
    }
    for (int c = k - 1; c >= 0; --c)
    {
        const int m_hi = max_n - (k - c);
        double a_c = 0.0;
        if (c == 0)
        {
            a_c = adj_[0];
        }
        else
        {
            const double *pref_c =
                prefix_.data() + static_cast<std::size_t>(c) * stride;
            for (int m = c; m <= m_hi; ++m)
            {
                a_c += adj_[m] * pref_c[m];
            }
        }
        grad_out[c] = s_common + a_c;
        if (c > 0)
        {
            const double *ker =
                kernels_.data() + static_cast<std::size_t>(c) * stride;
            const int next_hi = m_hi - 1;
            std::fill(adj_next_.begin() + (c - 1),
                      adj_next_.begin() + next_hi + 1, 0.0);
            const int max_j = m_hi - (c - 1);
            for (int j = 1; j <= max_j; ++j)
            {
                const double g = ker[j];
                for (int r = c - 1; r + j <= m_hi; ++r)
                {
                    adj_next_[r] += g * adj_[r + j];
                }
            }
            adj_.swap(adj_next_);
        }
    }
}

void SpanningSeries::value_and_grad(std::vector<double> const &q, int max_n,
                                    std::vector<double> &spanning_out,
                                    std::vector<double> const &d_spanning,
                                    std::vector<double> &grad_q)
{
    forward_series(q, max_n, series_scratch_, spanning_out);
    u_scratch_.assign(static_cast<std::size_t>(max_n) + 1, 0.0);
    for (int n = 1; n <= max_n; ++n)
    {
        u_scratch_[n] = factorial_[n] * d_spanning[n - 1];
    }
    backward_adjoint(q, max_n, u_scratch_, grad_q);
}
