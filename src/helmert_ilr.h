#pragma once

#ifndef HELMERT_ILR_H_
#define HELMERT_ILR_H_

#include <algorithm>
#include <cmath>

// Isometric log-ratio (ILR) coordinates for the (K - 1)-simplex using the
// Helmert contrast basis Q_K (K x (K - 1), Q_K^T Q_K = I_{K - 1},
// Q_K^T 1 = 0). Every forward, inverse, and VJP operation runs in O(K) with
// zero heap allocation.
namespace helmert_ilr
{

// Floor guarding std::log when mapping near-boundary simplex entries to ILR.
inline constexpr double log_prob_floor = 1e-300;

// Forward Helmert transform: v = Q_K * w, where w has length K - 1 and v has
// length K with sum(v) = 0.
inline void helmert_fwd(const double *w, int k, double *v) noexcept
{
    if (k <= 1)
    {
        if (k == 1)
        {
            v[0] = 0.0;
        }
        return;
    }
    double suffix = 0.0;
    for (int i = k - 1; i >= 0; --i)
    {
        if (i > 0)
        {
            const double di = static_cast<double>(i);
            const double ci = 1.0 / std::sqrt(di * (di + 1.0));
            const double term = ci * w[i - 1];
            v[i] = suffix - di * term;
            suffix += term;
        }
        else
        {
            v[0] = suffix;
        }
    }
}

// Adjoint / inverse Helmert transform: w = Q_K^T * v, where v has length K
// and w has length K - 1.
inline void helmert_adj(const double *v, int k, double *w) noexcept
{
    if (k <= 1)
    {
        return;
    }
    double prefix = v[0];
    for (int j = 0; j < k - 1; ++j)
    {
        const double dj = static_cast<double>(j + 1);
        const double cj = 1.0 / std::sqrt(dj * (dj + 1.0));
        w[j] = cj * (prefix - dj * v[j + 1]);
        prefix += v[j + 1];
    }
}

// Softmax mapping centered log-ratio v (length K) to simplex p (length K).
// Returns sum_{a = 0}^{K - 1} log(p_a).
inline double softmax_from_clr(const double *v, int k, double *p) noexcept
{
    if (k <= 1)
    {
        if (k == 1)
        {
            p[0] = 1.0;
        }
        return 0.0;
    }
    double mx = v[0];
    for (int a = 1; a < k; ++a)
    {
        mx = std::max(mx, v[a]);
    }
    double sum = 0.0;
    for (int a = 0; a < k; ++a)
    {
        p[a] = std::exp(v[a] - mx);
        sum += p[a];
    }
    const double inv_sum = 1.0 / sum;
    const double log_z = mx + std::log(sum);
    double sum_log_p = 0.0;
    for (int a = 0; a < k; ++a)
    {
        p[a] *= inv_sum;
        sum_log_p += v[a] - log_z;
    }
    return sum_log_p;
}

// Map centered log-ratio v (length K) to log-simplex log_p (length K) and
// optionally linear simplex p (length K, may be nullptr). Alias-safe when
// v == log_p. Returns sum_{a = 0}^{K - 1} log_p[a].
inline double log_softmax_from_clr(const double *v, int k, double *log_p,
                                   double *p = nullptr) noexcept
{
    if (k <= 1)
    {
        if (k == 1)
        {
            log_p[0] = 0.0;
            if (p != nullptr)
            {
                p[0] = 1.0;
            }
        }
        return 0.0;
    }
    double mx = v[0];
    for (int a = 1; a < k; ++a)
    {
        mx = std::max(mx, v[a]);
    }
    double sum = 0.0;
    for (int a = 0; a < k; ++a)
    {
        const double ea = std::exp(v[a] - mx);
        if (p != nullptr)
        {
            p[a] = ea;
        }
        sum += ea;
    }
    const double log_z = mx + std::log(sum);
    double sum_log_p = 0.0;
    if (p != nullptr)
    {
        const double inv_sum = 1.0 / sum;
        for (int a = 0; a < k; ++a)
        {
            p[a] *= inv_sum;
            const double lp = v[a] - log_z;
            log_p[a] = lp;
            sum_log_p += lp;
        }
    }
    else
    {
        for (int a = 0; a < k; ++a)
        {
            const double lp = v[a] - log_z;
            log_p[a] = lp;
            sum_log_p += lp;
        }
    }
    return sum_log_p;
}

// Map ILR coordinates w (length K - 1) directly to normalized log-simplex
// log_p (length K) and optionally linear simplex p (length K, may be nullptr),
// without clamping or exponentiation round-trip. Returns sum_a log_p[a].
inline double ilr_to_log_simplex(const double *w, int k, double *log_p,
                                 double *p = nullptr) noexcept
{
    helmert_fwd(w, k, log_p);
    return log_softmax_from_clr(log_p, k, log_p, p);
}

// Map log-simplex log_p (length K) directly to ILR coordinates w (length K - 1)
// in O(K) without clamping or round-tripping through exp/log. Since Q_K^T 1 = 0,
// any additive normalization constant cancels identically.
inline void log_simplex_to_ilr(const double *log_p, int k, double *w) noexcept
{
    helmert_adj(log_p, k, w);
}

// Map ILR coordinates w (length K - 1) to simplex p (length K) via
// v_scratch (length K). Returns sum_{a = 0}^{K - 1} log(p_a).
inline double ilr_to_simplex(const double *w, int k, double *v_scratch,
                             double *p) noexcept
{
    helmert_fwd(w, k, v_scratch);
    return softmax_from_clr(v_scratch, k, p);
}

// Map simplex p (length K) to ILR coordinates w (length K - 1) in O(K)
// without temporary storage.
inline void simplex_to_ilr(const double *p, int k, double *w) noexcept
{
    if (k <= 1)
    {
        return;
    }
    double prefix = std::log(std::max(p[0], log_prob_floor));
    for (int j = 0; j < k - 1; ++j)
    {
        const double lp_next = std::log(std::max(p[j + 1], log_prob_floor));
        const double dj = static_cast<double>(j + 1);
        const double cj = 1.0 / std::sqrt(dj * (dj + 1.0));
        w[j] = cj * (prefix - dj * lp_next);
        prefix += lp_next;
    }
}

// Log absolute Jacobian determinant of w -> (p_0, ..., p_{K - 2}) on the
// (K - 1)-simplex: log(sqrt(K) * prod_{a = 0}^{K - 1} p_a).
inline double ilr_log_det_jacobian(double sum_log_p, int k) noexcept
{
    if (k <= 1)
    {
        return 0.0;
    }
    return 0.5 * std::log(static_cast<double>(k)) + sum_log_p;
}

// VJP of p = softmax(v): grad_v[a] = p[a] * (grad_p[a] - sum_b p[b] grad_p[b]).
inline void softmax_vjp(const double *p, const double *grad_p, int k,
                        double *grad_v) noexcept
{
    double dot = 0.0;
    for (int a = 0; a < k; ++a)
    {
        dot += p[a] * grad_p[a];
    }
    for (int a = 0; a < k; ++a)
    {
        grad_v[a] = p[a] * (grad_p[a] - dot);
    }
}

// VJP of p = softmax(Q_K w): maps grad_p (length K) to grad_w (length K - 1)
// using grad_v_scratch (length K).
inline void ilr_vjp(const double *p, const double *grad_p, int k,
                    double *grad_v_scratch, double *grad_w) noexcept
{
    if (k <= 1)
    {
        return;
    }
    softmax_vjp(p, grad_p, k, grad_v_scratch);
    helmert_adj(grad_v_scratch, k, grad_w);
}

// Gradient of the ILR log-Jacobian term (sum_a log p_a) with respect to v
// (added into grad_v): d/dv_a (sum_b log p_b) = 1 - K * p_a.
inline void add_ilr_jacobian_grad_clr(const double *p, int k,
                                      double *grad_v) noexcept
{
    const double dk = static_cast<double>(k);
    for (int a = 0; a < k; ++a)
    {
        grad_v[a] += 1.0 - dk * p[a];
    }
}

}  // namespace helmert_ilr

#endif  // HELMERT_ILR_H_
