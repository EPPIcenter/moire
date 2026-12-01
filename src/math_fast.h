#pragma once

#ifndef MATH_FAST_H_
#define MATH_FAST_H_

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

// Full IEEE-754 double-precision lgamma and digamma for positive arguments,
// computed jointly via recurrence shift to x >= 7 followed by Stirling
// asymptotic expansions up to x^(-13).
namespace math_fast
{

inline constexpr double half_log_2pi = 0.91893853320467274178032973640562;
// Shift threshold for Stirling's asymptotic series: shifting x >= 7 with a
// 7-term Bernoulli expansion achieves ~1e-14 relative accuracy at x = 7 and
// improves rapidly for larger x.
inline constexpr double stirling_threshold = 7.0;

// Simultaneous log(Gamma(x)) and psi(x) = d/dx log(Gamma(x)) for x > 0.
inline void lgamma_digamma_pos(double x, double &lg, double &dg) noexcept
{
    double prod = 1.0;
    double dg_shift = 0.0;
    while (x < stirling_threshold)
    {
        prod *= x;
        dg_shift -= 1.0 / x;
        x += 1.0;
    }
    const double inv_x = 1.0 / x;
    const double inv_x2 = inv_x * inv_x;
    const double log_x = std::log(x);

    double b_lg = (((((1.0 / 156.0) * inv_x2 - 691.0 / 360360.0) * inv_x2 +
                    1.0 / 1188.0) *
                       inv_x2 -
                   1.0 / 1680.0) *
                      inv_x2 +
                  1.0 / 1260.0) *
                     inv_x2 -
                 1.0 / 360.0;
    b_lg = (b_lg * inv_x2 + 1.0 / 12.0) * inv_x;
    lg = half_log_2pi + (x - 0.5) * log_x - x + b_lg -
         ((prod == 1.0) ? 0.0 : std::log(prod));

    double b_dg = (((((1.0 / 12.0) * inv_x2 - 691.0 / 32760.0) * inv_x2 +
                    1.0 / 132.0) *
                       inv_x2 -
                   1.0 / 240.0) *
                      inv_x2 +
                  1.0 / 252.0) *
                     inv_x2 -
                 1.0 / 120.0;
    b_dg = (b_dg * inv_x2 + 1.0 / 12.0) * inv_x2;
    dg = dg_shift + log_x - 0.5 * inv_x - b_dg;
}

// Fast double-precision log(Gamma(x)) for x > 0.
inline double fast_lgamma_pos(double x) noexcept
{
    double prod = 1.0;
    while (x < stirling_threshold)
    {
        prod *= x;
        x += 1.0;
    }
    const double inv_x = 1.0 / x;
    const double inv_x2 = inv_x * inv_x;
    const double log_x = std::log(x);

    double b_lg = (((((1.0 / 156.0) * inv_x2 - 691.0 / 360360.0) * inv_x2 +
                    1.0 / 1188.0) *
                       inv_x2 -
                   1.0 / 1680.0) *
                      inv_x2 +
                  1.0 / 1260.0) *
                     inv_x2 -
                 1.0 / 360.0;
    b_lg = (b_lg * inv_x2 + 1.0 / 12.0) * inv_x;
    return half_log_2pi + (x - 0.5) * log_x - x + b_lg -
           ((prod == 1.0) ? 0.0 : std::log(prod));
}

// Cancellation-free Stirling residuals for x > 0:
//   stirling_rem = lgamma(x) - ((x - 0.5) * log(x) - x)
//   digamma_rem  = digamma(x) - log(x)
// Exact for all x > 0, keeping O(1) magnitude at large x so Dirichlet log
// densities and gradients avoid catastrophic cancellation when concentration
// is large (small F_k).
inline void stirling_residuals_pos(double x, double &stirling_rem,
                                   double &digamma_rem) noexcept
{
    if (x >= stirling_threshold)
    {
        const double inv_x = 1.0 / x;
        const double inv_x2 = inv_x * inv_x;
        double b_lg = (((((1.0 / 156.0) * inv_x2 - 691.0 / 360360.0) * inv_x2 +
                        1.0 / 1188.0) *
                           inv_x2 -
                       1.0 / 1680.0) *
                          inv_x2 +
                      1.0 / 1260.0) *
                         inv_x2 -
                     1.0 / 360.0;
        b_lg = (b_lg * inv_x2 + 1.0 / 12.0) * inv_x;
        stirling_rem = half_log_2pi + b_lg;

        double b_dg = (((((1.0 / 12.0) * inv_x2 - 691.0 / 32760.0) * inv_x2 +
                        1.0 / 132.0) *
                           inv_x2 -
                       1.0 / 240.0) *
                          inv_x2 +
                      1.0 / 252.0) *
                         inv_x2 -
                     1.0 / 120.0;
        b_dg = (b_dg * inv_x2 + 1.0 / 12.0) * inv_x2;
        digamma_rem = -0.5 * inv_x - b_dg;
        return;
    }
    double lg = 0.0;
    double dg = 0.0;
    lgamma_digamma_pos(x, lg, dg);
    const double log_x = std::log(x);
    stirling_rem = lg - (x - 0.5) * log_x + x;
    digamma_rem = dg - log_x;
}

// Compute log(num / den) accurately when num is close to den.
inline double log_ratio_stable(double num, double den) noexcept
{
    const double rel = (num - den) / den;
    if (std::abs(rel) < 0.5)
    {
        return std::log1p(rel);
    }
    return std::log(num) - std::log(den);
}

// Compute log(num / den) - (num - den) / den accurately for num, den > 0.
// Used in sum_a alpha_a log(alpha_sum * p_a / alpha_a) so the O(sqrt(theta))
// linear terms cancel analytically, leaving only the O(1) KL divergence.
inline double log_ratio_minus_rel(double num, double den) noexcept
{
    const double r = (num - den) / den;
    const double ar = std::abs(r);
    if (ar < 1e-3)
    {
        const double r2 = r * r;
        return r2 * (-0.5 + r * (1.0 / 3.0 + r * (-0.25 + r * (0.2 - r / 6.0))));
    }
    if (ar < 0.5)
    {
        return std::log1p(r) - r;
    }
    return std::log(num) - std::log(den) - r;
}

// Numerically stable logistic sigmoid and log-probabilities on R.
inline double sigmoid(double u) noexcept
{
    if (u >= 0.0)
    {
        const double ez = std::exp(-u);
        return 1.0 / (1.0 + ez);
    }
    const double ez = std::exp(u);
    return ez / (1.0 + ez);
}

inline double log_sigmoid(double u) noexcept
{
    if (u >= 0.0)
    {
        return -std::log1p(std::exp(-u));
    }
    return u - std::log1p(std::exp(u));
}

inline double log1m_sigmoid(double u) noexcept
{
    if (u >= 0.0)
    {
        return -u - std::log1p(std::exp(-u));
    }
    return -std::log1p(std::exp(u));
}

inline double logit(double p) noexcept
{
    return std::log(p) - std::log1p(-p);
}

// Numerically stable log-sum-exp in double precision.
inline double log_sum_exp(const double *x, std::size_t n) noexcept
{
    if (n == 0)
    {
        return -std::numeric_limits<double>::infinity();
    }
    double mx = x[0];
    for (std::size_t i = 1; i < n; ++i)
    {
        if (x[i] > mx)
        {
            mx = x[i];
        }
    }
    if (!std::isfinite(mx))
    {
        return mx;
    }
    double sum = 0.0;
    for (std::size_t i = 0; i < n; ++i)
    {
        sum += std::exp(x[i] - mx);
    }
    return mx + std::log(sum);
}

// Numerically stable log-sum-exp over all entries except `skip`.
inline double log_sum_exp_except(const double *x, std::size_t n,
                                 std::size_t skip) noexcept
{
    double mx = -std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < n; ++i)
    {
        if (i != skip && x[i] > mx)
        {
            mx = x[i];
        }
    }
    if (!std::isfinite(mx))
    {
        return mx;
    }
    double sum = 0.0;
    for (std::size_t i = 0; i < n; ++i)
    {
        if (i != skip)
        {
            sum += std::exp(x[i] - mx);
        }
    }
    return mx + std::log(sum);
}

// Normalize a log-simplex vector in place so log_sum_exp(x) == 0.
inline double normalize_log_simplex(double *x, std::size_t n) noexcept
{
    const double lse = log_sum_exp(x, n);
    if (std::isfinite(lse))
    {
        for (std::size_t i = 0; i < n; ++i)
        {
            x[i] -= lse;
        }
    }
    return lse;
}

inline double normalize_log_simplex(std::vector<double> &x) noexcept
{
    return normalize_log_simplex(x.data(), x.size());
}

// Threshold below which delta - expm1(delta) uses its 6th-order Taylor series
// (truncation error < 1e-22, below binary64 precision).
constexpr double delta_taylor_cutoff = 1e-3;
// Below -50, exp(delta) < 2e-22 contributes less than 1 ULP to delta + 1.
constexpr double delta_exp_underflow_cutoff = -50.0;
// Safely above binary64 minimum normal (~2.2e-308) so log_ratio_minus_rel keeps
// full 53-bit precision before falling back to log-space delta_minus_expm1.
constexpr double dirichlet_linear_ratio_floor = 1e-300;

// Evaluate delta - (exp(delta) - 1) without catastrophic cancellation near 0
// or underflow at large negative delta.
inline double delta_minus_expm1(double delta) noexcept
{
    const double ad = std::abs(delta);
    if (ad < delta_taylor_cutoff)
    {
        const double d2 = delta * delta;
        return -d2 *
               (0.5 + delta * (1.0 / 6.0 +
                               delta * (1.0 / 24.0 +
                                        delta * (1.0 / 120.0 + delta / 720.0))));
    }
    if (delta <= delta_exp_underflow_cutoff)
    {
        return delta + 1.0;
    }
    return delta - std::expm1(delta);
}

// Single-allele Dirichlet log-density term (with ILR Jacobian +log_p_a
// included) and its exact derivative with respect to log(alpha_a):
//   sum_a log_term_ilr + stirling_rem(alpha_sum) - 0.5 * log(alpha_sum)
//     + alpha_sum * (sum_a p_a - 1)
//     = log Dir(p | alpha) + sum_a log(p_a)
//   g_log_alpha = alpha_a * (psi(alpha_sum) - psi(alpha_a) + log(p_a)).
// Uses Stirling cancellation for alpha_a >= 1 and the exact recurrence
// Gamma(a) = Gamma(a + 1) / a, psi(a) = psi(a + 1) - 1 / a for alpha_a < 1,
// staying finite and analytic down to log_alpha_a = -1e4 (alpha_a == 0.0).
inline void dirichlet_term_and_grad_log_alpha(
    double log_alpha_a, double alpha_a, double log_p_a, double p_a,
    double alpha_sum, double log_alpha_sum, double psi_alpha_sum, double d_sum,
    double &log_term_ilr, double &g_log_alpha) noexcept
{
    if (alpha_a >= 1.0)
    {
        double r_a = 0.0;
        double d_a = 0.0;
        stirling_residuals_pos(alpha_a, r_a, d_a);
        const double u = alpha_sum * p_a;
        if (u > dirichlet_linear_ratio_floor)
        {
            log_term_ilr = alpha_a * log_ratio_minus_rel(u, alpha_a) - r_a +
                           0.5 * log_alpha_a;
            g_log_alpha = alpha_a * (d_sum - d_a + log_ratio_stable(u, alpha_a));
        }
        else
        {
            const double delta = log_alpha_sum + log_p_a - log_alpha_a;
            log_term_ilr =
                alpha_a * delta_minus_expm1(delta) - r_a + 0.5 * log_alpha_a;
            g_log_alpha = alpha_a * (d_sum - d_a + delta);
        }
    }
    else
    {
        double lg_p1 = 0.0;
        double dg_p1 = 0.0;
        lgamma_digamma_pos(alpha_a + 1.0, lg_p1, dg_p1);
        log_term_ilr =
            log_alpha_a - lg_p1 + alpha_a * (log_alpha_sum + log_p_a) -
            alpha_sum * p_a;
        g_log_alpha = 1.0 + alpha_a * (psi_alpha_sum - dg_p1 + log_p_a);
    }
}

// Single-allele Dirichlet log-density term without gradient (ILR Jacobian
// +log_p_a included).
inline double dirichlet_term_ilr(double log_alpha_a, double alpha_a,
                                 double log_p_a, double p_a, double alpha_sum,
                                 double log_alpha_sum) noexcept
{
    if (alpha_a >= 1.0)
    {
        double r_a = 0.0;
        double d_a = 0.0;
        stirling_residuals_pos(alpha_a, r_a, d_a);
        const double u = alpha_sum * p_a;
        if (u > dirichlet_linear_ratio_floor)
        {
            return alpha_a * log_ratio_minus_rel(u, alpha_a) - r_a +
                   0.5 * log_alpha_a;
        }
        const double delta = log_alpha_sum + log_p_a - log_alpha_a;
        return alpha_a * delta_minus_expm1(delta) - r_a + 0.5 * log_alpha_a;
    }
    return log_alpha_a - fast_lgamma_pos(alpha_a + 1.0) +
           alpha_a * (log_alpha_sum + log_p_a) - alpha_sum * p_a;
}

// Exact log Dirichlet(p | alpha) evaluated from log_p and positive alpha.
template <typename AlphaT>
inline double dirichlet_log_prior_from_log_p(
    std::vector<double> const &log_p, std::vector<AlphaT> const &alpha) noexcept
{
    const std::size_t k = log_p.size();
    double alpha_sum = 0.0;
    double p_sum = 0.0;
    for (std::size_t a = 0; a < k; ++a)
    {
        alpha_sum += static_cast<double>(alpha[a]);
        p_sum += std::exp(log_p[a]);
    }
    double r_sum = 0.0;
    double d_sum = 0.0;
    stirling_residuals_pos(alpha_sum, r_sum, d_sum);
    const double log_alpha_sum = std::log(alpha_sum);
    double res = r_sum - 0.5 * log_alpha_sum + alpha_sum * (p_sum - 1.0);
    for (std::size_t a = 0; a < k; ++a)
    {
        const double aa = static_cast<double>(alpha[a]);
        const double la = std::log(aa);
        const double lp = log_p[a];
        const double pa = std::exp(lp);
        res += dirichlet_term_ilr(la, aa, lp, pa, alpha_sum, log_alpha_sum) - lp;
    }
    return res;
}

// Exact F-model log Dirichlet(p | ancestral_offset + theta * p_anc) evaluated
// directly from log_p and log_p_anc. Finite and exact even when
// ancestral_offset == 0 and log_p_anc[a] < -745 (alpha_a underflows to 0.0).
inline double f_model_dirichlet_log_prior(
    std::vector<double> const &log_p, std::vector<double> const &log_p_anc,
    double theta, double ancestral_offset) noexcept
{
    const std::size_t k = log_p.size();
    const double log_theta = std::log(theta);
    double alpha_sum = 0.0;
    double p_sum = 0.0;
    for (std::size_t a = 0; a < k; ++a)
    {
        alpha_sum += ancestral_offset + theta * std::exp(log_p_anc[a]);
        p_sum += std::exp(log_p[a]);
    }
    double r_sum = 0.0;
    double d_sum = 0.0;
    stirling_residuals_pos(alpha_sum, r_sum, d_sum);
    const double log_alpha_sum = std::log(alpha_sum);
    double res = r_sum - 0.5 * log_alpha_sum + alpha_sum * (p_sum - 1.0);
    for (std::size_t a = 0; a < k; ++a)
    {
        const double lp = log_p[a];
        const double pa = std::exp(lp);
        double la = 0.0;
        double aa = 0.0;
        if (ancestral_offset == 0.0)
        {
            la = log_theta + log_p_anc[a];
            aa = std::exp(la);
        }
        else
        {
            aa = ancestral_offset + theta * std::exp(log_p_anc[a]);
            la = std::log(aa);
        }
        res += dirichlet_term_ilr(la, aa, lp, pa, alpha_sum, log_alpha_sum) - lp;
    }
    return res;
}

// Log-space single-allele logit random walk (SALT) on a normalized log-simplex
// vector `log_curr` of length k >= 2. Proposes a normal step in double on
// logit(p[idx]) = log_curr[idx] - log_sum_exp_except(log_curr, idx), rescales
// the remaining k - 1 log-probabilities by the complement shift, normalizes in
// log space to prevent drift, and returns the exact log Jacobian determinant.
// Sets `ok = false` only on non-finite arithmetic (no simplex floor).
template <typename Rng>
inline double propose_log_simplex_salt(std::vector<double> const &log_curr,
                                       int idx, float sd, Rng &rng,
                                       std::vector<double> &log_prop,
                                       bool &ok) noexcept
{
    const std::size_t k = log_curr.size();
    const std::size_t uidx = static_cast<std::size_t>(idx);
    const double log_p_idx = log_curr[uidx];
    const double log_1m_p_idx = log_sum_exp_except(log_curr.data(), k, uidx);
    const double logit_curr = log_p_idx - log_1m_p_idx;
    const double eps = static_cast<double>(rng.sample_normal(0.0f, 1.0f));
    const double logit_prop = logit_curr + static_cast<double>(sd) * eps;

    const double prop_log_p_idx = log_sigmoid(logit_prop);
    const double prop_log_1m_p_idx = log1m_sigmoid(logit_prop);
    const double shift = prop_log_1m_p_idx - log_1m_p_idx;
    const double log_adj = (prop_log_p_idx - log_p_idx) +
                           static_cast<double>(k - 1) * shift;

    log_prop.resize(k);
    bool finite = std::isfinite(logit_prop) && std::isfinite(shift) &&
                  std::isfinite(log_adj);
    for (std::size_t a = 0; a < k; ++a)
    {
        log_prop[a] = (a == uidx) ? prop_log_p_idx : (log_curr[a] + shift);
        finite = finite && std::isfinite(log_prop[a]);
    }
    if (finite)
    {
        const double lse = normalize_log_simplex(log_prop.data(), k);
        finite = std::isfinite(lse);
        for (std::size_t a = 0; finite && a < k; ++a)
        {
            finite = std::isfinite(log_prop[a]);
        }
    }
    ok = finite;
    return log_adj;
}

}  // namespace math_fast

#endif  // MATH_FAST_H_
