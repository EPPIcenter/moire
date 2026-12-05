#ifndef BIOMASS_DROPOUT_H_
#define BIOMASS_DROPOUT_H_

#include "math_fast.h"

#include <boost/math/special_functions/beta.hpp>
#include <boost/math/special_functions/digamma.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace biomass_dropout
{

// Keep Boost special functions in IEEE double rather than 80-bit x87 long double.
using IbetaPolicy = boost::math::policies::policy<
    boost::math::policies::promote_double<false>>;

// 24-point Gauss-Legendre nodes and weights on [-1, 1] (symmetric pairs:
// positive half-nodes x_k > 0 and weights w_k, k = 0..11). Exact for
// polynomials up to degree 47; achieves ~1e-12 accuracy across the entire
// (kappa, lambda, tau, size) domain once transformed to remove endpoint
// singularities and clamped to effective support.
constexpr int gl24_half = 12;
constexpr std::array<double, gl24_half> gl24_x = {
    0.0640568928626056260850430826247450385909,
    0.1911188674736163091586398207570696318404,
    0.3150426796961633743867932913198102407864,
    0.4337935076260451384870842319133497124524,
    0.5454214713888395356583756172183723700107,
    0.6480936519369755692524957869107476266696,
    0.7401241915785543642438281030999784255232,
    0.8200019859739029219539498726697452080761,
    0.8864155270044010342131543419821967550873,
    0.9382745520027327585236490017087214496548,
    0.9747285559713094981983919930081690617411,
    0.9951872199970213601799974097007368118745};
constexpr std::array<double, gl24_half> gl24_w = {
    0.1279381953467521569740561652246953718517,
    0.1258374563468282961213753825111836887264,
    0.1216704729278033912044631534762624256070,
    0.1155056680537256013533444839067835598622,
    0.1074442701159656347825773424466062227946,
    0.0976186521041138882698806644642471544279,
    0.0861901615319532759171852029837426671850,
    0.0733464814110803057340336152531165181193,
    0.0592985849154367807463677585001085845412,
    0.0442774388174198061686027482113382288593,
    0.0285313886289336631813078159518782864491,
    0.0123412297999871995468056670700372915759};

// Small-lambda Taylor crossover (O(lambda^4) < 1e-15 at 1e-3) and high-lambda
// pruning threshold (exp(-45) < 3e-20 << IEEE double epsilon).
constexpr double lambda_taylor_cutoff = 1e-3;
constexpr double lambda_high_cutoff = 45.0;
constexpr double ibeta_fd_rel_step = 1e-5;

// Locus-level capture log-probability for an assayed locus with expected
// total input templates `lambda = B_i * eta_l > 0`:
//   observed (positive-read) locus: log(1 - exp(-lambda))
//   zero-read (failed) locus:       -lambda
// Optionally returns d/d(lambda).
inline double log_locus_survived(double lambda, bool want_grad,
                                 double &d_lambda) noexcept
{
    d_lambda = 0.0;
    if (!(lambda > 0.0))
    {
        return -std::numeric_limits<double>::infinity();
    }
    if (lambda > lambda_high_cutoff)
    {
        // 1 - exp(-lambda) == 1 in IEEE double; derivative exp(-lambda) < 3e-20.
        if (want_grad && lambda < 700.0)
        {
            d_lambda = std::exp(-lambda);
        }
        return 0.0;
    }
    double val = 0.0;
    if (lambda <= 0.69314718055994530942)
    {
        const double om = -std::expm1(-lambda);
        val = std::log(om);
        if (want_grad)
        {
            d_lambda = std::exp(-lambda) / om;
        }
    }
    else
    {
        const double e = std::exp(-lambda);
        val = std::log1p(-e);
        if (want_grad)
        {
            d_lambda = e / (1.0 - e);
        }
    }
    return val;
}

// Log probability that an assayed locus produced zero reads under the
// two-cause capture mixture (ADR-0030):
//   P(zero | lambda, pi_miss) = pi_miss + (1 - pi_miss) * exp(-lambda)
// with exact analytical derivative d/d(lambda).
// - When fail_rate == 0: reduces identically to pure Poisson (-lambda, -1).
// - When fail_rate > 0: bounds the log-likelihood at log(fail_rate) with
//   d/d(lambda) -> 0 as lambda -> +inf so a single non-biomass locus failure
//   (primer mismatch, deletion, PCR glitch) in a high-density sample cannot
//   collapse B_i.
inline double log_locus_failed(double lambda, double fail_rate, bool want_grad,
                               double &d_lambda) noexcept
{
    d_lambda = 0.0;
    if (!(lambda >= 0.0) || !(fail_rate >= 0.0) || !(fail_rate < 1.0))
    {
        return -std::numeric_limits<double>::infinity();
    }
    if (fail_rate == 0.0)
    {
        if (want_grad)
        {
            d_lambda = -1.0;
        }
        return -lambda;
    }
    const double one_m_pi = 1.0 - fail_rate;
    const double e = (lambda >= 700.0) ? 0.0 : std::exp(-lambda);
    const double term = one_m_pi * e;
    const double p = fail_rate + term;
    if (want_grad)
    {
        d_lambda = -term / p;
    }
    return std::log(p);
}

// Conditional pre-PCR dropout probability for an allele with share `pi` in
// [0, 1] given that at least one template was captured at the locus:
//   g(pi; lambda) = (exp(-lambda * pi) - exp(-lambda)) / (1 - exp(-lambda))
// Exact limits:
//   lambda -> 0+:   g -> 1 - pi, dg/dlambda -> -0.5 * pi * (1 - pi)
//   lambda -> +inf: g -> exp(-lambda * pi) (for pi > 0), 0 for pi = 1
//   pi = 1:         g = 0, dg/dlambda = 0
//   pi = 0:         g = 1, dg/dlambda = 0
inline double cond_template_dropout(double pi, double lambda, bool want_grad,
                                    double &d_lambda) noexcept
{
    d_lambda = 0.0;
    if (pi >= 1.0)
    {
        return 0.0;
    }
    if (pi <= 0.0)
    {
        return 1.0;
    }
    const double q = 1.0 - pi;
    if (lambda <= lambda_taylor_cutoff)
    {
        const double pq = pi * q;
        const double c1 = -0.5 * pq;
        const double c2 = pq * (2.0 * pi - 1.0) / 12.0;
        const double c3 = pq * pq / 24.0;
        if (want_grad)
        {
            d_lambda = c1 + lambda * (2.0 * c2 + 3.0 * c3 * lambda);
        }
        return q + lambda * (c1 + lambda * (c2 + lambda * c3));
    }
    if (lambda >= lambda_high_cutoff)
    {
        const double lp = lambda * pi;
        if (lp >= 700.0)
        {
            return 0.0;
        }
        const double e = std::exp(-lp);
        if (want_grad)
        {
            d_lambda = -pi * e;
        }
        return e;
    }
    const double denom = -std::expm1(-lambda);
    const double e_pi = std::exp(-lambda * pi);
    const double num = e_pi * (-std::expm1(-lambda * q));
    const double g = num / denom;
    if (want_grad)
    {
        const double e1 = std::exp(-lambda);
        const double one_m_epi = -std::expm1(-lambda * pi);
        d_lambda = (-pi * e_pi * denom + e1 * one_m_epi) / (denom * denom);
    }
    return g;
}

// Binary observation model conditional pre-PCR dropout for one of `size`
// equal-share alleles given locus capture (N_tot >= 1):
//   size <= 1: 0
//   size >= 2: g(1 / size; lambda)
inline double binary_mech_dropout(double lambda, int size, bool want_grad,
                                  double &d_lambda) noexcept
{
    d_lambda = 0.0;
    if (size <= 1 || !(lambda >= 0.0))
    {
        return 0.0;
    }
    return cond_template_dropout(1.0 / static_cast<double>(size), lambda,
                                 want_grad, d_lambda);
}

// Precomputed Beta(kappa, kappa * (size - 1)) quadrature nodes and weights on
// [pi_lo, pi_hi] for evaluating
//   J(kappa, lambda, size, tau) = integral g(pi; lambda) Beta(pi; a, b) d(pi)
// and its partials across one or many lambda = biomass * eta values without
// recomputing lgamma, digamma, pow, log, or Beta weights per locus efficiency.
struct BetaQuadNodes
{
    static constexpr int max_nodes = 48;
    int n = 0;
    double pi[max_nodes]{};
    double w_beta[max_nodes]{};
    double w_dk[max_nodes]{};
};

inline void build_beta_quad_nodes(double kappa, int size, double pi_lo,
                                  double pi_hi, bool want_grad,
                                  BetaQuadNodes &nodes)
{
    nodes.n = 0;
    if (size <= 1 || !(kappa > 0.0) || !(pi_lo < pi_hi))
    {
        return;
    }
    const double a = kappa;
    const double b = kappa * static_cast<double>(size - 1);
    const double s_d = static_cast<double>(size);

    // For concentrated unimodal Beta(a, b), restrict integration to the
    // effective support [mu - 14*sd, mu + 14*sd] so 24-point Gauss-Legendre
    // stays exact even at very large kappa (e.g. kappa = 1e5).
    if (a > 2.0 && b > 2.0)
    {
        const double mu = 1.0 / s_d;
        const double sd =
            std::sqrt((s_d - 1.0) / (s_d * s_d * (s_d * kappa + 1.0)));
        const double half_w = 14.0 * sd;
        pi_lo = std::max(pi_lo, mu - half_w);
        pi_hi = std::min(pi_hi, mu + half_w);
        if (!(pi_lo < pi_hi))
        {
            return;
        }
    }

    const double log_B = math_fast::fast_lgamma_pos(a) +
                         math_fast::fast_lgamma_pos(b) -
                         math_fast::fast_lgamma_pos(a + b);
    const double d_log_norm_dk =
        want_grad ? (s_d * boost::math::digamma(a + b, IbetaPolicy{}) -
                     boost::math::digamma(a, IbetaPolicy{}) -
                     (s_d - 1.0) * boost::math::digamma(b, IbetaPolicy{}))
                  : 0.0;

    auto push_node = [&](double pi, double wb, double log_pi, double log_q) {
        const int idx = nodes.n++;
        nodes.pi[idx] = pi;
        nodes.w_beta[idx] = wb;
        if (want_grad)
        {
            nodes.w_dk[idx] =
                wb * (log_pi + (s_d - 1.0) * log_q + d_log_norm_dk);
        }
    };

    auto build_left_power = [&](double lo, double hi) {
        if (!(lo < hi))
        {
            return;
        }
        const double p = a / 3.0;
        const double inv_p = 3.0 / a;
        const double u_lo = (lo <= 0.0) ? 0.0 : std::pow(lo, p);
        const double u_hi = (hi >= 1.0) ? 1.0 : std::pow(hi, p);
        const double mid = 0.5 * (u_lo + u_hi);
        const double half = 0.5 * (u_hi - u_lo);
        const double log_pref = std::log(inv_p) - log_B;

        auto eval_u = [&](double u, double wt) {
            if (!(u > 0.0))
            {
                return;
            }
            const double log_u = std::log(u);
            const double log_pi = log_u * inv_p;
            const double pi = (log_pi < -700.0) ? 0.0 : std::exp(log_pi);
            if (pi >= 1.0)
            {
                return;
            }
            const double log_1m_pi =
                (pi < 0.5) ? std::log1p(-pi) : std::log(1.0 - pi);
            const double log_w_beta =
                log_pref + 2.0 * log_u + (b - 1.0) * log_1m_pi;
            if (log_w_beta < -700.0)
            {
                return;
            }
            push_node(pi, wt * std::exp(log_w_beta), log_pi, log_1m_pi);
        };

        for (int k = 0; k < gl24_half; ++k)
        {
            const double dx = half * gl24_x[k];
            const double wt = half * gl24_w[k];
            eval_u(mid - dx, wt);
            eval_u(mid + dx, wt);
        }
    };

    auto build_right_power = [&](double lo, double hi) {
        if (!(lo < hi))
        {
            return;
        }
        const double p = b / 3.0;
        const double inv_p = 3.0 / b;
        const double v_lo = (hi >= 1.0) ? 0.0 : std::pow(1.0 - hi, p);
        const double v_hi = (lo <= 0.0) ? 1.0 : std::pow(1.0 - lo, p);
        const double mid = 0.5 * (v_lo + v_hi);
        const double half = 0.5 * (v_hi - v_lo);
        const double log_pref = std::log(inv_p) - log_B;

        auto eval_v = [&](double v, double wt) {
            if (!(v > 0.0))
            {
                return;
            }
            const double log_v = std::log(v);
            const double log_q = log_v * inv_p;
            const double q = (log_q < -700.0) ? 0.0 : std::exp(log_q);
            const double pi = 1.0 - q;
            if (pi <= 0.0 || pi >= 1.0)
            {
                return;
            }
            const double log_pi = (q < 0.5) ? std::log1p(-q) : std::log(pi);
            const double log_w_beta =
                log_pref + 2.0 * log_v + (a - 1.0) * log_pi;
            if (log_w_beta < -700.0)
            {
                return;
            }
            push_node(pi, wt * std::exp(log_w_beta), log_pi, log_q);
        };

        for (int k = 0; k < gl24_half; ++k)
        {
            const double dx = half * gl24_x[k];
            const double wt = half * gl24_w[k];
            eval_v(mid - dx, wt);
            eval_v(mid + dx, wt);
        }
    };

    const bool need_left = (a <= 2.0) && (pi_lo < 0.5);
    const bool need_right = (b <= 2.0) && (pi_hi > 0.5);

    if (need_left && need_right)
    {
        build_left_power(pi_lo, 0.5);
        build_right_power(0.5, pi_hi);
    }
    else if (need_left)
    {
        build_left_power(pi_lo, pi_hi);
    }
    else if (need_right)
    {
        build_right_power(pi_lo, pi_hi);
    }
    else
    {
        const double mid = 0.5 * (pi_lo + pi_hi);
        const double half = 0.5 * (pi_hi - pi_lo);

        auto eval_pi = [&](double pi, double wt) {
            if (pi <= 0.0 || pi >= 1.0)
            {
                return;
            }
            const double log_pi = std::log(pi);
            const double log_1m_pi =
                (pi < 0.5) ? std::log1p(-pi) : std::log(1.0 - pi);
            const double log_f =
                (a - 1.0) * log_pi + (b - 1.0) * log_1m_pi - log_B;
            if (log_f < -700.0)
            {
                return;
            }
            push_node(pi, wt * std::exp(log_f), log_pi, log_1m_pi);
        };

        for (int k = 0; k < gl24_half; ++k)
        {
            const double dx = half * gl24_x[k];
            const double wt = half * gl24_w[k];
            eval_pi(mid - dx, wt);
            eval_pi(mid + dx, wt);
        }
    }
}

// Evaluate integral_{pi_lo}^{pi_hi} g(pi; lambda) f_Beta(pi) d(pi) and
// optional exact partials using precomputed `nodes`, hoisting all lambda-only
// exponentials and divisions outside the node loop.
inline double eval_beta_quad_nodes(const BetaQuadNodes &nodes, double lambda,
                                   bool want_grad, double &d_kappa,
                                   double &d_lambda) noexcept
{
    d_kappa = 0.0;
    d_lambda = 0.0;
    const int n = nodes.n;
    if (n <= 0 || !(lambda >= 0.0))
    {
        return 0.0;
    }

    double sum_val = 0.0;
    double sum_dk = 0.0;
    double sum_dl = 0.0;

    if (lambda <= lambda_taylor_cutoff)
    {
        for (int k = 0; k < n; ++k)
        {
            const double pi = nodes.pi[k];
            const double q = 1.0 - pi;
            const double pq = pi * q;
            const double c1 = -0.5 * pq;
            const double c2 = pq * (2.0 * pi - 1.0) / 12.0;
            const double c3 = pq * pq / 24.0;
            const double g = q + lambda * (c1 + lambda * (c2 + lambda * c3));
            const double wb = nodes.w_beta[k];
            sum_val += wb * g;
            if (want_grad)
            {
                const double dg = c1 + lambda * (2.0 * c2 + 3.0 * c3 * lambda);
                sum_dl += wb * dg;
                sum_dk += nodes.w_dk[k] * g;
            }
        }
    }
    else if (lambda >= lambda_high_cutoff)
    {
        for (int k = 0; k < n; ++k)
        {
            const double pi = nodes.pi[k];
            const double lp = lambda * pi;
            if (lp >= 700.0)
            {
                continue;
            }
            const double e = std::exp(-lp);
            const double wb = nodes.w_beta[k];
            sum_val += wb * e;
            if (want_grad)
            {
                sum_dl -= wb * pi * e;
                sum_dk += nodes.w_dk[k] * e;
            }
        }
    }
    else
    {
        const double exp_m_lam = std::exp(-lambda);
        const double denom = -std::expm1(-lambda);
        const double inv_denom = 1.0 / denom;
        const double inv_denom2 = inv_denom * inv_denom;
        for (int k = 0; k < n; ++k)
        {
            const double pi = nodes.pi[k];
            const double lp = lambda * pi;
            const double e_pi = std::exp(-lp);
            const double lq = lambda * (1.0 - pi);
            const double num = (lq < 0.5) ? (e_pi * (-std::expm1(-lq)))
                                          : (e_pi - exp_m_lam);
            const double g = num * inv_denom;
            const double wb = nodes.w_beta[k];
            sum_val += wb * g;
            if (want_grad)
            {
                const double one_m_epi =
                    (lp < 0.5) ? (-std::expm1(-lp)) : (1.0 - e_pi);
                const double dg =
                    (-pi * e_pi * denom + exp_m_lam * one_m_epi) * inv_denom2;
                sum_dl += wb * dg;
                sum_dk += nodes.w_dk[k] * g;
            }
        }
    }

    d_kappa = sum_dk;
    d_lambda = sum_dl;
    return sum_val;
}

// Integral J(kappa, lambda, size, tau) =
//   integral_{tau}^{1} g(pi; lambda) * Beta(pi; kappa, kappa * (size - 1)) d(pi)
// and optional exact analytical partials wrt (kappa, lambda).
inline double beta_cond_dropout_integral(double kappa, double lambda, int size,
                                         double tau, bool want_grad,
                                         double &d_kappa, double &d_lambda)
{
    d_kappa = 0.0;
    d_lambda = 0.0;
    if (size <= 1 || !(kappa > 0.0) || !(lambda >= 0.0) || tau >= 1.0)
    {
        return 0.0;
    }
    const double pi_lo = std::max(0.0, tau);
    double pi_hi = 1.0;
    if (lambda >= lambda_high_cutoff)
    {
        pi_hi = std::min(pi_hi, lambda_high_cutoff / lambda);
    }
    if (!(pi_lo < pi_hi))
    {
        return 0.0;
    }
    BetaQuadNodes nodes;
    build_beta_quad_nodes(kappa, size, pi_lo, pi_hi, want_grad, nodes);
    return eval_beta_quad_nodes(nodes, lambda, want_grad, d_kappa, d_lambda);
}

// Combined mechanical dropout probability for CountObservationModel with pre-PCR
// template biomass:
//   p_mech(kappa, lambda, size, tau) = I_tau(a, b) + J(kappa, lambda, size, tau)
// where a = kappa, b = kappa * (size - 1).
// When `use_biomass` is false, reduces identically to I_tau(a, b) (with
// d_lambda = 0).
inline double count_mech_dropout(double kappa, double lambda, int size,
                                 double tau, bool use_biomass, bool want_grad,
                                 double &d_kappa, double &d_lambda)
{
    d_kappa = 0.0;
    d_lambda = 0.0;
    if (size <= 1)
    {
        return 0.0;
    }
    const double s_m1 = static_cast<double>(size - 1);
    double floor_val = 0.0;
    double d_floor_dk = 0.0;
    if (tau > 0.0)
    {
        if (tau >= 1.0)
        {
            return 1.0;
        }
        floor_val =
            boost::math::ibeta(kappa, kappa * s_m1, tau, IbetaPolicy{});
        if (want_grad)
        {
            const double h = std::max(1e-7, ibeta_fd_rel_step * kappa);
            const double kp = kappa + h;
            const double km = std::max(1e-9, kappa - h);
            const double fp =
                boost::math::ibeta(kp, kp * s_m1, tau, IbetaPolicy{});
            const double fm =
                boost::math::ibeta(km, km * s_m1, tau, IbetaPolicy{});
            d_floor_dk = (fp - fm) / (kp - km);
        }
    }
    if (!use_biomass)
    {
        d_kappa = d_floor_dk;
        return floor_val;
    }
    double d_int_dk = 0.0;
    double d_int_dl = 0.0;
    const double int_val = beta_cond_dropout_integral(
        kappa, lambda, size, tau, want_grad, d_int_dk, d_int_dl);
    d_kappa = d_floor_dk + d_int_dk;
    d_lambda = d_int_dl;
    return std::min(1.0, std::max(0.0, floor_val + int_val));
}

}  // namespace biomass_dropout

#endif  // BIOMASS_DROPOUT_H_
