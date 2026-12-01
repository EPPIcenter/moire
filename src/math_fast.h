#pragma once

#ifndef MATH_FAST_H_
#define MATH_FAST_H_

#include <cmath>

// IEEE-754 double-precision special functions and numerically stable logistic
// transforms used by gradient-based within-host samplers.
namespace math_fast
{

inline constexpr double half_log_2pi = 0.91893853320467274178032973640562;

// Recurrence threshold for Stirling's asymptotic series: shifting x >= 7 gives
// full 53-bit double precision with a 7-term Bernoulli expansion.
inline constexpr double stirling_shift_threshold = 7.0;

// Below this integer count, computing rising factorials as a direct product
// avoids two Stirling evaluations and keeps full precision.
inline constexpr int rising_direct_max_c = 14;
inline constexpr double rising_direct_max_alpha = 1e12;

// Simultaneous lgamma(x) and digamma(x) for x > 0 in full IEEE-754 double
// precision.
inline void lgamma_digamma_pos(double x, double &lg, double &dg) noexcept
{
    double prod = 1.0;
    double dg_shift = 0.0;
    while (x < stirling_shift_threshold)
    {
        prod *= x;
        dg_shift -= 1.0 / x;
        x += 1.0;
    }
    const double inv_x = 1.0 / x;
    const double inv_x2 = inv_x * inv_x;
    const double log_x = std::log(x);

    double b_lg =
        (((((1.0 / 156.0) * inv_x2 - 691.0 / 360360.0) * inv_x2 +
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

    double b_dg =
        (((((1.0 / 12.0) * inv_x2 - 691.0 / 32760.0) * inv_x2 + 1.0 / 132.0) *
              inv_x2 -
          1.0 / 240.0) *
             inv_x2 +
         1.0 / 252.0) *
            inv_x2 -
        1.0 / 120.0;
    b_dg = (b_dg * inv_x2 + 1.0 / 12.0) * inv_x2;
    dg = dg_shift + log_x - 0.5 * inv_x - b_dg;
}

inline double fast_lgamma_pos(double x) noexcept
{
    double prod = 1.0;
    while (x < stirling_shift_threshold)
    {
        prod *= x;
        x += 1.0;
    }
    const double inv_x = 1.0 / x;
    const double inv_x2 = inv_x * inv_x;
    const double log_x = std::log(x);
    double b_lg =
        (((((1.0 / 156.0) * inv_x2 - 691.0 / 360360.0) * inv_x2 +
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

// Compute val = lgamma(c + alpha) - lgamma(alpha) and
// deriv = digamma(c + alpha) - digamma(alpha) for integer c >= 1 and alpha > 0.
inline void rising_lgamma_digamma(int c, double alpha, double &val,
                                  double &deriv) noexcept
{
    if (c <= rising_direct_max_c && alpha < rising_direct_max_alpha)
    {
        double prod = alpha;
        double d = 1.0 / alpha;
        for (int j = 1; j < c; ++j)
        {
            const double aj = alpha + static_cast<double>(j);
            prod *= aj;
            d += 1.0 / aj;
        }
        val = std::log(prod);
        deriv = d;
    }
    else
    {
        double lg1 = 0.0;
        double dg1 = 0.0;
        double lg0 = 0.0;
        double dg0 = 0.0;
        lgamma_digamma_pos(alpha + static_cast<double>(c), lg1, dg1);
        lgamma_digamma_pos(alpha, lg0, dg0);
        val = lg1 - lg0;
        deriv = dg1 - dg0;
    }
}

inline double rising_lgamma_only(int c, double alpha) noexcept
{
    if (c <= rising_direct_max_c && alpha < rising_direct_max_alpha)
    {
        double prod = alpha;
        for (int j = 1; j < c; ++j)
        {
            prod *= (alpha + static_cast<double>(j));
        }
        return std::log(prod);
    }
    return fast_lgamma_pos(alpha + static_cast<double>(c)) -
           fast_lgamma_pos(alpha);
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
