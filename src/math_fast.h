#pragma once

#ifndef MATH_FAST_H_
#define MATH_FAST_H_

#include <cmath>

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

}  // namespace math_fast

#endif  // MATH_FAST_H_
