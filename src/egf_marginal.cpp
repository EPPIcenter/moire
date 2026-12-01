#include "egf_marginal.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace
{
constexpr double neg_inf = -std::numeric_limits<double>::infinity();
const double log_two = std::log(2.0);
// Far enough above the double subnormal floor to keep full precision in linear
// sums before falling back to log-space summation.
constexpr double min_linear = 1e-250;
// Power-of-two rescaling thresholds for polynomial coefficients and adjoints.
// Multiplying by powers of two via std::ldexp introduces zero rounding error.
constexpr double rescale_lo = 1e-100;
constexpr double rescale_hi = 1e100;
// Cumulative scale range within which SaltTree serves proposals without
// rebuilding, keeping base leaf frequencies well-conditioned.
constexpr double salt_scale_lo = 1e-3;
constexpr double salt_scale_hi = 1e3;
// Maximum exponent spread across founder branches before falling back to
// per-allele direct evaluation in founder_row.
constexpr int max_founder_branch_exp_spread = 500;

inline double log_add(double a, double b)
{
    if (a == neg_inf)
    {
        return b;
    }
    if (b == neg_inf)
    {
        return a;
    }
    const double hi = std::max(a, b);
    return hi + std::log1p(std::exp(std::min(a, b) - hi));
}

inline int rescale_if_needed(double *vec, int len, bool &all_zero)
{
    double mx = 0.0;
    for (int i = 0; i < len; ++i)
    {
        if (vec[i] > mx)
        {
            mx = vec[i];
        }
    }
    if (mx == 0.0)
    {
        all_zero = true;
        return 0;
    }
    all_zero = false;
    if (mx >= rescale_lo and mx <= rescale_hi)
    {
        return 0;
    }
    int shift = 0;
    std::frexp(mx, &shift);
    const double factor = std::ldexp(1.0, -shift);
    for (int i = 0; i < len; ++i)
    {
        vec[i] *= factor;
    }
    return shift;
}

inline int draw_categorical_weights(double const *w, int n, double u01)
{
    double total = 0.0;
    for (int i = 0; i < n; ++i)
    {
        total += w[i];
    }
    const double target = u01 * total;
    double acc = 0.0;
    int last_pos = 0;
    for (int i = 0; i < n; ++i)
    {
        if (w[i] > 0.0)
        {
            last_pos = i;
            acc += w[i];
            if (acc > target)
            {
                return i;
            }
        }
    }
    return last_pos;
}

inline int draw_categorical_log(double const *lw, int n, double u01)
{
    double peak = neg_inf;
    for (int i = 0; i < n; ++i)
    {
        if (lw[i] > peak)
        {
            peak = lw[i];
        }
    }
    double total = 0.0;
    for (int i = 0; i < n; ++i)
    {
        if (lw[i] != neg_inf)
        {
            total += std::exp(lw[i] - peak);
        }
    }
    const double target = u01 * total;
    double acc = 0.0;
    int last_pos = 0;
    for (int i = 0; i < n; ++i)
    {
        if (lw[i] != neg_inf)
        {
            last_pos = i;
            acc += std::exp(lw[i] - peak);
            if (acc > target)
            {
                return i;
            }
        }
    }
    return last_pos;
}
}  // namespace

EgfMarginal::EgfMarginal(int max_coi) : max_coi_(std::max(1, max_coi))
{
    lineage_weights_.resize(max_coi_);
    weights_.assign(max_coi_ + 1, 0.0);
    factorial_.resize(max_coi_ + 1);
    log_factorial_.resize(max_coi_ + 1);
    reciprocal_.resize(max_coi_ + 1);
    factorial_[0] = 1.0;
    log_factorial_[0] = 0.0;
    reciprocal_[0] = 0.0;
    for (int m = 1; m <= max_coi_; ++m)
    {
        log_factorial_[m] = log_factorial_[m - 1] + std::log(static_cast<double>(m));
        factorial_[m] = (m <= 170) ? (factorial_[m - 1] * m)
                                   : std::numeric_limits<double>::infinity();
        reciprocal_[m] = 1.0 / static_cast<double>(m);
    }
    poly_.assign(max_coi_ + 1, 0.0);
    poly_next_.assign(max_coi_ + 1, 0.0);
    kernel_.assign(max_coi_ + 1, 0.0);
}

void EgfMarginal::clear_memos()
{
    weights_law_ = LineageLaw{0, -1, 0.0};
}

void EgfMarginal::fill_weights(LineageLaw const &law)
{
    if (law.base == weights_law_.base and law.trials == weights_law_.trials and
        law.rate == weights_law_.rate)
    {
        return;
    }
    lineage_weights_.fill(law, weights_);
    weights_law_ = law;
}

double EgfMarginal::founder_log_mass(LineageLaw const &law, int num_founders,
                                     double mismatch_rate)
{
    if (num_founders <= law.base)
    {
        return 0.0;
    }
    fill_weights(law);
    const int top = law.max_lineages();
    const double present = 1.0 - mismatch_rate;
    founder_present_.assign(num_founders + 1, 0.0);
    double choose = 1.0;
    for (int t = 0; t <= num_founders; ++t)
    {
        founder_present_[t] = choose * std::pow(present, t) *
                              std::pow(mismatch_rate, num_founders - t);
        choose = choose * (num_founders - t) / (t + 1.0);
    }
    double lost = 0.0;
    double kept = 0.0;
    for (int d = law.base; d <= top; ++d)
    {
        double above = 0.0;
        double within = 0.0;
        for (int t = 0; t <= num_founders; ++t)
        {
            (t > d ? above : within) += founder_present_[t];
        }
        lost += weights_[d - 1] * above;
        kept += weights_[d - 1] * within;
    }
    return lost < 0.5 ? std::log1p(-lost) : std::log(kept);
}

void EgfMarginal::fill_allele_poly(double *dst, int deg, double p,
                                   double psi0, double psi1,
                                   bool covered) const
{
    dst[0] = covered ? psi1 : psi0;
    if (deg == 0)
    {
        return;
    }
    if (psi1 == 0.0 or p == 0.0)
    {
        std::fill(dst + 1, dst + deg + 1, 0.0);
        return;
    }
    double term = psi1 * p;
    dst[1] = term;
    for (int j = 2; j <= deg; ++j)
    {
        term *= p * reciprocal_[j];
        dst[j] = term;
    }
}

int EgfMarginal::convolve_allele(double const *curr, double *dst, int deg,
                                 double p, double psi0, double psi1,
                                 bool covered, bool &all_zero)
{
    const double c0 = covered ? psi1 : psi0;

    if (deg == 0)
    {
        dst[0] = c0 * curr[0];
        return rescale_if_needed(dst, 1, all_zero);
    }
    if (deg == 1)
    {
        const double k1 = psi1 * p;
        dst[0] = c0 * curr[0];
        dst[1] = c0 * curr[1] + k1 * curr[0];
        return rescale_if_needed(dst, 2, all_zero);
    }
    if (deg == 2)
    {
        const double k1 = psi1 * p;
        const double k2 = 0.5 * k1 * p;
        dst[0] = c0 * curr[0];
        dst[1] = c0 * curr[1] + k1 * curr[0];
        dst[2] = c0 * curr[2] + k1 * curr[1] + k2 * curr[0];
        return rescale_if_needed(dst, 3, all_zero);
    }
    if (deg == 3)
    {
        const double k1 = psi1 * p;
        const double k2 = 0.5 * k1 * p;
        const double k3 = k2 * p * (1.0 / 3.0);
        dst[0] = c0 * curr[0];
        dst[1] = c0 * curr[1] + k1 * curr[0];
        dst[2] = c0 * curr[2] + k1 * curr[1] + k2 * curr[0];
        dst[3] = c0 * curr[3] + k1 * curr[2] + k2 * curr[1] + k3 * curr[0];
        return rescale_if_needed(dst, 4, all_zero);
    }
    if (deg == 4)
    {
        const double k1 = psi1 * p;
        const double k2 = 0.5 * k1 * p;
        const double k3 = k2 * p * (1.0 / 3.0);
        const double k4 = k3 * p * 0.25;
        dst[0] = c0 * curr[0];
        dst[1] = c0 * curr[1] + k1 * curr[0];
        dst[2] = c0 * curr[2] + k1 * curr[1] + k2 * curr[0];
        dst[3] = c0 * curr[3] + k1 * curr[2] + k2 * curr[1] + k3 * curr[0];
        dst[4] = c0 * curr[4] + k1 * curr[3] + k2 * curr[2] + k3 * curr[1] +
                 k4 * curr[0];
        return rescale_if_needed(dst, 5, all_zero);
    }

    if (c0 > 0.0)
    {
        for (int m = 0; m <= deg; ++m)
        {
            dst[m] = c0 * curr[m];
        }
    }
    else
    {
        std::fill(dst, dst + deg + 1, 0.0);
    }

    if (psi1 > 0.0 and p > 0.0)
    {
        double g = psi1 * p;
        for (int j = 1; j <= deg; ++j)
        {
            if (g == 0.0)
            {
                break;
            }
            const int len = deg - j + 1;
            double *out = dst + j;
            for (int i = 0; i < len; ++i)
            {
                out[i] += g * curr[i];
            }
            if (j < deg)
            {
                g *= p * reciprocal_[j + 1];
            }
        }
    }
    return rescale_if_needed(dst, deg + 1, all_zero);
}

int EgfMarginal::poly_mul(double const *a, double const *b, double *dst,
                          int deg, bool &all_zero)
{
    if (deg == 0)
    {
        dst[0] = a[0] * b[0];
        return rescale_if_needed(dst, 1, all_zero);
    }
    if (deg == 1)
    {
        dst[0] = a[0] * b[0];
        dst[1] = a[0] * b[1] + a[1] * b[0];
        return rescale_if_needed(dst, 2, all_zero);
    }
    if (deg == 2)
    {
        dst[0] = a[0] * b[0];
        dst[1] = a[0] * b[1] + a[1] * b[0];
        dst[2] = a[0] * b[2] + a[1] * b[1] + a[2] * b[0];
        return rescale_if_needed(dst, 3, all_zero);
    }
    if (deg == 3)
    {
        dst[0] = a[0] * b[0];
        dst[1] = a[0] * b[1] + a[1] * b[0];
        dst[2] = a[0] * b[2] + a[1] * b[1] + a[2] * b[0];
        dst[3] = a[0] * b[3] + a[1] * b[2] + a[2] * b[1] + a[3] * b[0];
        return rescale_if_needed(dst, 4, all_zero);
    }
    if (deg == 4)
    {
        dst[0] = a[0] * b[0];
        dst[1] = a[0] * b[1] + a[1] * b[0];
        dst[2] = a[0] * b[2] + a[1] * b[1] + a[2] * b[0];
        dst[3] = a[0] * b[3] + a[1] * b[2] + a[2] * b[1] + a[3] * b[0];
        dst[4] = a[0] * b[4] + a[1] * b[3] + a[2] * b[2] + a[3] * b[1] +
                 a[4] * b[0];
        return rescale_if_needed(dst, 5, all_zero);
    }
    std::fill(dst, dst + deg + 1, 0.0);
    for (int i = 0; i <= deg; ++i)
    {
        const double ai = a[i];
        if (ai == 0.0)
        {
            continue;
        }
        const int len = deg - i + 1;
        double *out = dst + i;
        for (int j = 0; j < len; ++j)
        {
            out[j] += ai * b[j];
        }
    }
    return rescale_if_needed(dst, deg + 1, all_zero);
}

int EgfMarginal::forward_plain(std::vector<int> const &obs_calls,
                               double const *frequencies,
                               int num_alleles,
                               double q_pos, double q_neg,
                               int deg,
                               bool store_layers,
                               unsigned char const *covered_mask,
                               bool &all_zero)
{
    const int stride = deg + 1;
    all_zero = false;
    int exp_total = 0;

    if (store_layers)
    {
        layers_.assign(static_cast<std::size_t>(num_alleles + 1) * stride, 0.0);
        layer_shifts_.assign(num_alleles, 0);
        layers_[0] = 1.0;
        for (int a = 0; a < num_alleles; ++a)
        {
            const bool obs_pos = (obs_calls[a] & 1) != 0;
            const double psi0 = obs_pos ? q_pos : (1.0 - q_pos);
            const double psi1 = obs_pos ? (1.0 - q_neg) : q_neg;
            const bool cov = covered_mask != nullptr and covered_mask[a] != 0;
            double const *src =
                layers_.data() + static_cast<std::size_t>(a) * stride;
            double *dst =
                layers_.data() + static_cast<std::size_t>(a + 1) * stride;
            const int sh =
                convolve_allele(src, dst, deg, frequencies[a], psi0, psi1, cov,
                                all_zero);
            layer_shifts_[a] = sh;
            exp_total += sh;
            if (all_zero)
            {
                return exp_total;
            }
        }
        return exp_total;
    }

    poly_.assign(stride, 0.0);
    poly_next_.assign(stride, 0.0);
    poly_[0] = 1.0;

    for (int a = 0; a < num_alleles; ++a)
    {
        const bool obs_pos = (obs_calls[a] & 1) != 0;
        const double psi0 = obs_pos ? q_pos : (1.0 - q_pos);
        const double psi1 = obs_pos ? (1.0 - q_neg) : q_neg;
        const bool cov = covered_mask != nullptr and covered_mask[a] != 0;
        const int sh = convolve_allele(poly_.data(), poly_next_.data(), deg,
                                       frequencies[a], psi0, psi1, cov,
                                       all_zero);
        exp_total += sh;
        poly_.swap(poly_next_);
        if (all_zero)
        {
            return exp_total;
        }
    }
    return exp_total;
}

double EgfMarginal::log_likelihood(std::vector<int> const &obs_calls,
                                   std::vector<float> const &frequencies,
                                   double q_pos, double q_neg,
                                   LineageLaw const &law)
{
    const int num_alleles = static_cast<int>(obs_calls.size());
    const int top = law.max_lineages();
    freq_buf_.resize(num_alleles);
    for (int a = 0; a < num_alleles; ++a)
    {
        freq_buf_[a] = static_cast<double>(frequencies[a]);
    }
    bool all_zero = false;
    const int exp_total = forward_plain(obs_calls, freq_buf_.data(),
                                        num_alleles, q_pos, q_neg, top, false,
                                        nullptr, all_zero);
    if (all_zero)
    {
        return neg_inf;
    }

    if (law.trials == 0)
    {
        const double c = poly_[top];
        if (!(c > 0.0))
        {
            return neg_inf;
        }
        return std::log(c) + log_factorial_[top] + exp_total * log_two;
    }

    fill_weights(law);
    if (top <= 170)
    {
        double sum = 0.0;
        for (int d = law.base; d <= top; ++d)
        {
            sum += weights_[d - 1] * factorial_[d] * poly_[d];
        }
        if (sum >= min_linear)
        {
            return std::log(sum) + exp_total * log_two;
        }
    }
    double res = neg_inf;
    for (int d = law.base; d <= top; ++d)
    {
        if (weights_[d - 1] > 0.0 and poly_[d] > 0.0)
        {
            res = log_add(res, std::log(weights_[d - 1]) + log_factorial_[d] +
                                   std::log(poly_[d]));
        }
    }
    return res == neg_inf ? neg_inf : res + exp_total * log_two;
}

bool EgfMarginal::compute_founder_factors(
    std::vector<int> const &obs_calls, double const *frequencies,
    int num_alleles, double q_pos, double q_neg,
    std::vector<int> const &founders, double mismatch_rate, int top,
    int &out_exp2)
{
    const int f = static_cast<int>(founders.size());
    const int stride = top + 1;

    // Collect distinct founder alleles (size u <= f).
    is_founder_allele_.assign(num_alleles, 0);
    uniq_founders_.clear();
    for (int j = 0; j < f; ++j)
    {
        const int a = founders[j];
        if (!is_founder_allele_[a])
        {
            is_founder_allele_[a] = 1;
            uniq_founders_.push_back(a);
        }
    }
    const int u = static_cast<int>(uniq_founders_.size());
    founder_to_uniq_.resize(f);
    for (int j = 0; j < f; ++j)
    {
        for (int r = 0; r < u; ++r)
        {
            if (uniq_founders_[r] == founders[j])
            {
                founder_to_uniq_[j] = r;
                break;
            }
        }
    }

    // Step 1: Base polynomial B(x) = prod_{a not in F_uniq} E_a(x).
    poly_.assign(stride, 0.0);
    poly_next_.assign(stride, 0.0);
    poly_[0] = 1.0;
    int base_exp = 0;
    bool base_zero = false;
    for (int a = 0; a < num_alleles; ++a)
    {
        if (is_founder_allele_[a])
        {
            continue;
        }
        const bool obs_pos = (obs_calls[a] & 1) != 0;
        const double psi0 = obs_pos ? q_pos : (1.0 - q_pos);
        const double psi1 = obs_pos ? (1.0 - q_neg) : q_neg;
        base_exp += convolve_allele(poly_.data(), poly_next_.data(), top,
                                    frequencies[a], psi0, psi1, false,
                                    base_zero);
        poly_.swap(poly_next_);
        if (base_zero)
        {
            founder_m_.assign(top, 0.0);
            founder_log_m_.assign(top, neg_inf);
            out_exp2 = 0;
            return false;
        }
    }

    // Step 2: Binary tree of depth u over F_uniq -> 2^u polynomials P_U(x).
    const int n_subsets = 1 << u;
    tree_polys_.assign(static_cast<std::size_t>(n_subsets) * stride, 0.0);
    tree_exps_.assign(n_subsets, 0);
    tree_zero_.assign(n_subsets, 0);
    std::copy(poly_.begin(), poly_.begin() + stride, tree_polys_.begin());
    tree_exps_[0] = base_exp;
    tree_zero_[0] = 0;

    for (int r = 0; r < u; ++r)
    {
        const int a = uniq_founders_[r];
        const bool obs_pos = (obs_calls[a] & 1) != 0;
        const double psi0 = obs_pos ? q_pos : (1.0 - q_pos);
        const double psi1 = obs_pos ? (1.0 - q_neg) : q_neg;
        const double pa = frequencies[a];
        const int cur_count = 1 << r;
        // Iterate downward so writing [mask | cur_count] and overwriting [mask]
        // never clobbers unread states.
        for (int mask = cur_count - 1; mask >= 0; --mask)
        {
            const int cov_mask = mask | cur_count;
            if (tree_zero_[mask])
            {
                tree_zero_[cov_mask] = 1;
                continue;
            }
            double *src = tree_polys_.data() + static_cast<std::size_t>(mask) * stride;
            double *dst_cov =
                tree_polys_.data() + static_cast<std::size_t>(cov_mask) * stride;
            bool z_cov = false;
            const int sh_cov =
                convolve_allele(src, dst_cov, top, pa, psi0, psi1, true, z_cov);
            tree_exps_[cov_mask] = tree_exps_[mask] + sh_cov;
            tree_zero_[cov_mask] = z_cov ? 1 : 0;

            bool z_uncov = false;
            const int sh_uncov = convolve_allele(src, poly_next_.data(), top,
                                                 pa, psi0, psi1, false, z_uncov);
            std::copy(poly_next_.begin(), poly_next_.begin() + stride, src);
            tree_exps_[mask] += sh_uncov;
            tree_zero_[mask] = z_uncov ? 1 : 0;
        }
    }

    // Step 3: Accumulate binomial weights W(U, t) over all 2^f present-founder
    // subsets S.
    const int t_stride = f + 1;
    subset_weights_.assign(static_cast<std::size_t>(n_subsets) * t_stride, 0.0);
    const unsigned n_present = 1u << f;
    for (unsigned s = 0; s < n_present; ++s)
    {
        int t = 0;
        int u_mask = 0;
        double w = 1.0;
        for (int j = 0; j < f; ++j)
        {
            if (s & (1u << j))
            {
                ++t;
                u_mask |= (1 << founder_to_uniq_[j]);
                w *= (1.0 - mismatch_rate);
            }
            else
            {
                w *= mismatch_rate;
            }
        }
        if (w > 0.0 and t <= top)
        {
            subset_weights_[static_cast<std::size_t>(u_mask) * t_stride + t] += w;
        }
    }

    // Check if all active subsets share a narrow exponent range so linear
    // accumulation keeps full double precision.
    bool has_active = false;
    int min_exp = 0;
    int max_exp = 0;
    for (int mask = 0; mask < n_subsets; ++mask)
    {
        if (tree_zero_[mask])
        {
            continue;
        }
        if (!has_active)
        {
            min_exp = max_exp = tree_exps_[mask];
            has_active = true;
        }
        else
        {
            min_exp = std::min(min_exp, tree_exps_[mask]);
            max_exp = std::max(max_exp, tree_exps_[mask]);
        }
    }
    if (!has_active)
    {
        founder_m_.assign(top, 0.0);
        founder_log_m_.assign(top, neg_inf);
        out_exp2 = 0;
        return false;
    }

    if (top <= 170 and (max_exp - min_exp) <= 200)
    {
        out_exp2 = max_exp;
        founder_m_.assign(top, 0.0);
        for (int mask = 0; mask < n_subsets; ++mask)
        {
            if (tree_zero_[mask])
            {
                continue;
            }
            double const *p_u =
                tree_polys_.data() + static_cast<std::size_t>(mask) * stride;
            const double exp_scale = std::ldexp(1.0, tree_exps_[mask] - out_exp2);
            for (int t = 0; t <= std::min(f, top); ++t)
            {
                const double w =
                    subset_weights_[static_cast<std::size_t>(mask) * t_stride + t];
                if (w == 0.0)
                {
                    continue;
                }
                const double w_scaled = w * exp_scale;
                for (int d = std::max(t, 1); d <= top; ++d)
                {
                    const int fresh = d - t;
                    founder_m_[d - 1] += w_scaled * p_u[fresh] * factorial_[fresh];
                }
            }
        }
        const double f_max = *std::max_element(founder_m_.begin(), founder_m_.end());
        if (f_max >= min_linear and (founder_m_[0] == 0.0 or founder_m_[0] >= min_linear))
        {
            return true;
        }
    }

    // Log-space fallback: immune to arbitrary exponent differences or underflow.
    founder_log_m_.assign(top, neg_inf);
    for (int mask = 0; mask < n_subsets; ++mask)
    {
        if (tree_zero_[mask])
        {
            continue;
        }
        double const *p_u =
            tree_polys_.data() + static_cast<std::size_t>(mask) * stride;
        const double log_shift = tree_exps_[mask] * log_two;
        for (int t = 0; t <= std::min(f, top); ++t)
        {
            const double w =
                subset_weights_[static_cast<std::size_t>(mask) * t_stride + t];
            if (w == 0.0)
            {
                continue;
            }
            const double log_w = std::log(w) + log_shift;
            for (int d = std::max(t, 1); d <= top; ++d)
            {
                const int fresh = d - t;
                if (p_u[fresh] > 0.0)
                {
                    founder_log_m_[d - 1] =
                        log_add(founder_log_m_[d - 1],
                                log_w + std::log(p_u[fresh]) + log_factorial_[fresh]);
                }
            }
        }
    }
    out_exp2 = 0;
    return false;
}

double EgfMarginal::log_likelihood(std::vector<int> const &obs_calls,
                                   std::vector<float> const &frequencies,
                                   double q_pos, double q_neg,
                                   LineageLaw const &law,
                                   std::vector<int> const &founders,
                                   double mismatch_rate)
{
    if (founders.empty())
    {
        return log_likelihood(obs_calls, frequencies, q_pos, q_neg, law);
    }
    const int num_alleles = static_cast<int>(obs_calls.size());
    const int top = law.max_lineages();
    freq_buf_.resize(num_alleles);
    for (int a = 0; a < num_alleles; ++a)
    {
        freq_buf_[a] = static_cast<double>(frequencies[a]);
    }
    const double log_mass =
        founder_log_mass(law, static_cast<int>(founders.size()), mismatch_rate);
    fill_weights(law);

    int exp2 = 0;
    if (compute_founder_factors(obs_calls, freq_buf_.data(), num_alleles,
                                q_pos, q_neg, founders, mismatch_rate, top,
                                exp2))
    {
        double sum = 0.0;
        for (int d = law.base; d <= top; ++d)
        {
            sum += weights_[d - 1] * founder_m_[d - 1];
        }
        if (sum >= min_linear)
        {
            return std::log(sum) + exp2 * log_two - log_mass;
        }
    }

    double res = neg_inf;
    for (int d = law.base; d <= top; ++d)
    {
        if (weights_[d - 1] > 0.0 and founder_log_m_[d - 1] != neg_inf)
        {
            res = log_add(res, std::log(weights_[d - 1]) + founder_log_m_[d - 1]);
        }
    }
    return res == neg_inf ? neg_inf : res - log_mass;
}

double EgfMarginal::locus_factors(std::vector<int> const &obs_calls,
                                  std::vector<float> const &frequencies,
                                  double q_pos, double q_neg,
                                  std::vector<int> const &founders,
                                  double mismatch_rate,
                                  std::vector<double> &row,
                                  double &offset)
{
    const int num_alleles = static_cast<int>(obs_calls.size());
    freq_buf_.resize(num_alleles);
    for (int a = 0; a < num_alleles; ++a)
    {
        freq_buf_[a] = static_cast<double>(frequencies[a]);
    }

    if (founders.empty())
    {
        bool all_zero = false;
        const int exp_total =
            forward_plain(obs_calls, freq_buf_.data(), num_alleles, q_pos,
                          q_neg, max_coi_, false, nullptr, all_zero);
        row.assign(max_coi_, 0.0);
        if (all_zero)
        {
            offset = neg_inf;
            return neg_inf;
        }
        if (max_coi_ <= 170)
        {
            double f_max = 0.0;
            for (int d = 1; d <= max_coi_; ++d)
            {
                const double val = poly_[d] * factorial_[d];
                row[d - 1] = val;
                if (val > f_max)
                {
                    f_max = val;
                }
            }
            if (f_max >= min_linear)
            {
                offset = std::log(f_max) + exp_total * log_two;
                const double log_one =
                    row[0] > 0.0 ? (std::log(row[0]) + exp_total * log_two)
                                 : neg_inf;
                const double inv = 1.0 / f_max;
                for (int d = 1; d <= max_coi_; ++d)
                {
                    row[d - 1] *= inv;
                }
                return log_one;
            }
        }
        offset = neg_inf;
        for (int d = 1; d <= max_coi_; ++d)
        {
            const double lf =
                poly_[d] > 0.0
                    ? (std::log(poly_[d]) + log_factorial_[d] + exp_total * log_two)
                    : neg_inf;
            row[d - 1] = lf;
            if (lf > offset)
            {
                offset = lf;
            }
        }
        if (offset == neg_inf)
        {
            std::fill(row.begin(), row.end(), 0.0);
            return neg_inf;
        }
        const double log_one = row[0];
        for (int d = 1; d <= max_coi_; ++d)
        {
            row[d - 1] = row[d - 1] == neg_inf ? 0.0 : std::exp(row[d - 1] - offset);
        }
        return log_one;
    }

    int exp2 = 0;
    row.assign(max_coi_, 0.0);
    if (compute_founder_factors(obs_calls, freq_buf_.data(), num_alleles,
                                q_pos, q_neg, founders, mismatch_rate, max_coi_,
                                exp2))
    {
        const double f_max =
            *std::max_element(founder_m_.begin(), founder_m_.end());
        offset = std::log(f_max) + exp2 * log_two;
        const double inv = 1.0 / f_max;
        for (int d = 1; d <= max_coi_; ++d)
        {
            row[d - 1] = founder_m_[d - 1] * inv;
        }
        return founder_m_[0] > 0.0
                   ? (std::log(founder_m_[0]) + exp2 * log_two)
                   : neg_inf;
    }

    offset = *std::max_element(founder_log_m_.begin(), founder_log_m_.end());
    if (offset == neg_inf)
    {
        return neg_inf;
    }
    for (int d = 1; d <= max_coi_; ++d)
    {
        row[d - 1] = founder_log_m_[d - 1] == neg_inf
                         ? 0.0
                         : std::exp(founder_log_m_[d - 1] - offset);
    }
    return founder_log_m_[0];
}

void EgfMarginal::founder_row(std::vector<int> const &obs_calls,
                              std::vector<float> const &frequencies,
                              double q_pos, double q_neg,
                              LineageLaw const &law,
                              std::vector<int> const &founders,
                              double mismatch_rate,
                              std::vector<double> &row,
                              double &base)
{
    const int num_alleles = static_cast<int>(obs_calls.size());
    const int top = law.max_lineages();
    const int f0 = static_cast<int>(founders.size());
    row.assign(num_alleles, neg_inf);

    // Direct fallback helper for edge cases (high degree, non-finite base, or
    // wide exponent spread).
    auto direct_fallback = [&]() {
        base = log_likelihood(obs_calls, frequencies, q_pos, q_neg, law,
                              founders, mismatch_rate);
        std::vector<int> ext(founders);
        ext.push_back(-1);
        for (int a = 0; a < num_alleles; ++a)
        {
            ext.back() = a;
            row[a] = log_likelihood(obs_calls, frequencies, q_pos, q_neg, law,
                                    ext, mismatch_rate);
        }
    };

    if (top > 170)
    {
        direct_fallback();
        return;
    }

    freq_buf_.resize(num_alleles);
    for (int a = 0; a < num_alleles; ++a)
    {
        freq_buf_[a] = static_cast<double>(frequencies[a]);
    }
    fill_weights(law);
    const double log_z0 = founder_log_mass(law, f0, mismatch_rate);
    const double log_z1 = founder_log_mass(law, f0 + 1, mismatch_rate);

    // Special case: eta == 1 (new founder never present).
    if (mismatch_rate >= 1.0)
    {
        base = log_likelihood(obs_calls, frequencies, q_pos, q_neg, law,
                              founders, mismatch_rate);
        std::fill(row.begin(), row.end(), base + log_z0 - log_z1);
        return;
    }

    const int deg_b = top - 1;  // degree for remaining fresh lineages after new founder
    const double log_eta = mismatch_rate > 0.0 ? std::log(mismatch_rate) : neg_inf;
    const double log_one_minus_eta = std::log1p(-mismatch_rate);

    if (f0 == 0)
    {
        bool all_zero = false;
        const int exp_total =
            forward_plain(obs_calls, freq_buf_.data(), num_alleles, q_pos,
                          q_neg, top, true, nullptr, all_zero);
        const int stride = top + 1;
        double const *L_A =
            layers_.data() + static_cast<std::size_t>(num_alleles) * stride;
        if (all_zero)
        {
            base = neg_inf;
        }
        else
        {
            double sum = 0.0;
            for (int d = law.base; d <= top; ++d)
            {
                sum += weights_[d - 1] * factorial_[d] * L_A[d];
            }
            if (sum >= min_linear)
            {
                base = std::log(sum) + exp_total * log_two;
            }
            else
            {
                base = neg_inf;
                for (int d = law.base; d <= top; ++d)
                {
                    if (weights_[d - 1] > 0.0 and L_A[d] > 0.0)
                    {
                        base = log_add(base, std::log(weights_[d - 1]) +
                                                 log_factorial_[d] +
                                                 std::log(L_A[d]));
                    }
                }
                if (base != neg_inf)
                {
                    base += exp_total * log_two;
                }
            }
        }
        if (all_zero)
        {
            // Forward pass zeroed out (e.g. q_pos == 0 and |y| > top), yet
            // adding a present founder could still fail or succeed; fall back
            // to direct evaluation for exactness.
            direct_fallback();
            return;
        }

        // Backward pass over alleles with boundary vector
        // adj[m] = weights_[m] * m! for m = max(0, law.base - 1) .. deg_b.
        const int b_len = deg_b + 1;
        adj_cur_.assign(b_len, 0.0);
        adj_prev_.assign(b_len, 0.0);
        for (int m = std::max(0, law.base - 1); m <= deg_b; ++m)
        {
            adj_cur_[m] = weights_[m] * factorial_[m];
        }
        bool adj_zero = false;
        int adj_exp = rescale_if_needed(adj_cur_.data(), b_len, adj_zero);
        int prefix_exp = exp_total;

        for (int a = num_alleles - 1; a >= 0; --a)
        {
            prefix_exp -= layer_shifts_[a];
            const bool obs_pos = (obs_calls[a] & 1) != 0;
            const double psi0 = obs_pos ? q_pos : (1.0 - q_pos);
            const double psi1 = obs_pos ? (1.0 - q_neg) : q_neg;
            const double pa = freq_buf_[a];
            double const *L_a =
                layers_.data() + static_cast<std::size_t>(a) * stride;

            // Evaluate L_present(a) = sum_{j=0}^{deg_b} e_cov[j] * sum_{m=j}^{deg_b} adj_cur[m] * L_a[m - j].
            double val = 0.0;
            if (!adj_zero and psi1 > 0.0)
            {
                double e_cov = psi1;
                for (int j = 0; j <= deg_b; ++j)
                {
                    double dot = 0.0;
                    for (int m = j; m <= deg_b; ++m)
                    {
                        dot += adj_cur_[m] * L_a[m - j];
                    }
                    val += e_cov * dot;
                    if (j < deg_b)
                    {
                        e_cov *= pa * reciprocal_[j + 1];
                    }
                }
            }
            const double log_pres =
                val > 0.0 ? (std::log(val) + (adj_exp + prefix_exp) * log_two)
                          : neg_inf;
            const double log_abs =
                (log_eta != neg_inf and base != neg_inf) ? (log_eta + base)
                                                         : neg_inf;
            const double log_p_term =
                log_pres != neg_inf ? (log_one_minus_eta + log_pres) : neg_inf;
            const double comb = log_add(log_abs, log_p_term);
            row[a] = comb == neg_inf ? neg_inf : (comb - log_z1);

            if (a > 0 and !adj_zero)
            {
                // Propagate adj backward through E_a(x).
                for (int i = 0; i <= deg_b; ++i)
                {
                    adj_prev_[i] = psi0 * adj_cur_[i];
                }
                if (psi1 > 0.0 and pa > 0.0)
                {
                    double g = psi1 * pa;
                    for (int j = 1; j <= deg_b; ++j)
                    {
                        if (g == 0.0)
                        {
                            break;
                        }
                        const int len = deg_b - j + 1;
                        for (int i = 0; i < len; ++i)
                        {
                            adj_prev_[i] += g * adj_cur_[i + j];
                        }
                        if (j < deg_b)
                        {
                            g *= pa * reciprocal_[j + 1];
                        }
                    }
                }
                adj_exp += rescale_if_needed(adj_prev_.data(), b_len, adj_zero);
                adj_cur_.swap(adj_prev_);
            }
        }
        return;
    }

    // f0 >= 1: separate unique founder alleles F_uniq from non-founder alleles.
    is_founder_allele_.assign(num_alleles, 0);
    uniq_founders_.clear();
    for (int j = 0; j < f0; ++j)
    {
        const int a = founders[j];
        if (!is_founder_allele_[a])
        {
            is_founder_allele_[a] = 1;
            uniq_founders_.push_back(a);
        }
    }
    const int u = static_cast<int>(uniq_founders_.size());
    founder_to_uniq_.resize(f0);
    for (int j = 0; j < f0; ++j)
    {
        for (int r = 0; r < u; ++r)
        {
            if (uniq_founders_[r] == founders[j])
            {
                founder_to_uniq_[j] = r;
                break;
            }
        }
    }
    non_founder_alleles_.clear();
    for (int a = 0; a < num_alleles; ++a)
    {
        if (!is_founder_allele_[a])
        {
            non_founder_alleles_.push_back(a);
        }
    }
    const int n_rem = static_cast<int>(non_founder_alleles_.size());

    base = log_likelihood(obs_calls, frequencies, q_pos, q_neg, law, founders,
                          mismatch_rate);
    const double log_L0 = base == neg_inf ? neg_inf : (base + log_z0);

    // Evaluate the u <= 4 alleles already in F_uniq directly.
    {
        std::vector<int> ext(founders);
        ext.push_back(-1);
        for (const int a : uniq_founders_)
        {
            ext.back() = a;
            row[a] = log_likelihood(obs_calls, frequencies, q_pos, q_neg, law,
                                    ext, mismatch_rate);
        }
    }
    if (n_rem == 0)
    {
        return;
    }

    // Forward pass over non-founder alleles up to deg_b (needed for present
    // new founder a not in F_uniq).
    const int b_len = deg_b + 1;
    layers_.assign(static_cast<std::size_t>(n_rem + 1) * b_len, 0.0);
    layer_shifts_.assign(n_rem, 0);
    layers_[0] = 1.0;
    int rem_exp_total = 0;
    bool rem_zero = false;
    for (int idx = 0; idx < n_rem; ++idx)
    {
        const int a = non_founder_alleles_[idx];
        const bool obs_pos = (obs_calls[a] & 1) != 0;
        const double psi0 = obs_pos ? q_pos : (1.0 - q_pos);
        const double psi1 = obs_pos ? (1.0 - q_neg) : q_neg;
        double const *src =
            layers_.data() + static_cast<std::size_t>(idx) * b_len;
        double *dst =
            layers_.data() + static_cast<std::size_t>(idx + 1) * b_len;
        const int sh = convolve_allele(src, dst, deg_b, freq_buf_[a], psi0,
                                       psi1, false, rem_zero);
        layer_shifts_[idx] = sh;
        rem_exp_total += sh;
        if (rem_zero)
        {
            direct_fallback();
            return;
        }
    }

    // Build delta_U(x) over F_uniq up to degree deg_b.
    const int n_subsets = 1 << u;
    tree_polys_.assign(static_cast<std::size_t>(n_subsets) * b_len, 0.0);
    tree_exps_.assign(n_subsets, 0);
    tree_zero_.assign(n_subsets, 0);
    tree_polys_[0] = 1.0;
    for (int r = 0; r < u; ++r)
    {
        const int a = uniq_founders_[r];
        const bool obs_pos = (obs_calls[a] & 1) != 0;
        const double psi0 = obs_pos ? q_pos : (1.0 - q_pos);
        const double psi1 = obs_pos ? (1.0 - q_neg) : q_neg;
        const double pa = freq_buf_[a];
        const int cur_count = 1 << r;
        for (int mask = cur_count - 1; mask >= 0; --mask)
        {
            const int cov_mask = mask | cur_count;
            if (tree_zero_[mask])
            {
                tree_zero_[cov_mask] = 1;
                continue;
            }
            double *src =
                tree_polys_.data() + static_cast<std::size_t>(mask) * b_len;
            double *dst_cov =
                tree_polys_.data() + static_cast<std::size_t>(cov_mask) * b_len;
            bool z_cov = false;
            const int sh_cov =
                convolve_allele(src, dst_cov, deg_b, pa, psi0, psi1, true, z_cov);
            tree_exps_[cov_mask] = tree_exps_[mask] + sh_cov;
            tree_zero_[cov_mask] = z_cov ? 1 : 0;

            bool z_uncov = false;
            const int sh_uncov = convolve_allele(src, poly_next_.data(), deg_b,
                                                 pa, psi0, psi1, false, z_uncov);
            std::copy(poly_next_.begin(), poly_next_.begin() + b_len, src);
            tree_exps_[mask] += sh_uncov;
            tree_zero_[mask] = z_uncov ? 1 : 0;
        }
    }

    // Binomial weights W(U, t) for the existing f0 founders.
    const int t_stride = f0 + 1;
    subset_weights_.assign(static_cast<std::size_t>(n_subsets) * t_stride, 0.0);
    for (unsigned s = 0; s < (1u << f0); ++s)
    {
        int t = 0;
        int u_mask = 0;
        double w = 1.0;
        for (int j = 0; j < f0; ++j)
        {
            if (s & (1u << j))
            {
                ++t;
                u_mask |= (1 << founder_to_uniq_[j]);
                w *= (1.0 - mismatch_rate);
            }
            else
            {
                w *= mismatch_rate;
            }
        }
        if (w > 0.0 and t <= deg_b)
        {
            subset_weights_[static_cast<std::size_t>(u_mask) * t_stride + t] += w;
        }
    }

    bool has_branch = false;
    int min_exp = 0;
    int max_exp = 0;
    for (int mask = 0; mask < n_subsets; ++mask)
    {
        if (tree_zero_[mask])
        {
            continue;
        }
        if (!has_branch)
        {
            min_exp = max_exp = tree_exps_[mask];
            has_branch = true;
        }
        else
        {
            min_exp = std::min(min_exp, tree_exps_[mask]);
            max_exp = std::max(max_exp, tree_exps_[mask]);
        }
    }
    if (has_branch and (max_exp - min_exp) > max_founder_branch_exp_spread)
    {
        direct_fallback();
        return;
    }

    // Combine all 2^u founder branches into a single boundary adjoint vector at
    // the top of the non-founder chain.
    adj_cur_.assign(b_len, 0.0);
    adj_prev_.assign(b_len, 0.0);
    target_w_buf_.assign(b_len, 0.0);
    int adj_exp = max_exp;
    if (has_branch)
    {
        for (int mask = 0; mask < n_subsets; ++mask)
        {
            if (tree_zero_[mask])
            {
                continue;
            }
            bool any_w = false;
            std::fill(target_w_buf_.begin(), target_w_buf_.end(), 0.0);
            for (int t = 0; t <= std::min(f0, deg_b); ++t)
            {
                const double w =
                    subset_weights_[static_cast<std::size_t>(mask) * t_stride + t];
                if (w == 0.0)
                {
                    continue;
                }
                const int m_lo = std::max(0, law.base - t - 1);
                const int m_hi = deg_b - t;
                for (int m = m_lo; m <= m_hi; ++m)
                {
                    const int d = m + t + 1;
                    target_w_buf_[m] += w * weights_[d - 1] * factorial_[m];
                    any_w = true;
                }
            }
            if (!any_w)
            {
                continue;
            }
            double const *du =
                tree_polys_.data() + static_cast<std::size_t>(mask) * b_len;
            const double scale = std::ldexp(1.0, tree_exps_[mask] - adj_exp);
            for (int i = 0; i <= deg_b; ++i)
            {
                double acc = 0.0;
                for (int j = 0; j <= deg_b - i; ++j)
                {
                    acc += target_w_buf_[i + j] * du[j];
                }
                adj_cur_[i] += scale * acc;
            }
        }
    }
    bool adj_zero = false;
    adj_exp += rescale_if_needed(adj_cur_.data(), b_len, adj_zero);
    int prefix_exp = rem_exp_total;

    for (int idx = n_rem - 1; idx >= 0; --idx)
    {
        prefix_exp -= layer_shifts_[idx];
        const int a = non_founder_alleles_[idx];
        const bool obs_pos = (obs_calls[a] & 1) != 0;
        const double psi0 = obs_pos ? q_pos : (1.0 - q_pos);
        const double psi1 = obs_pos ? (1.0 - q_neg) : q_neg;
        const double pa = freq_buf_[a];
        double const *L_a =
            layers_.data() + static_cast<std::size_t>(idx) * b_len;

        double val = 0.0;
        if (!adj_zero and psi1 > 0.0)
        {
            double e_cov = psi1;
            for (int j = 0; j <= deg_b; ++j)
            {
                double dot = 0.0;
                for (int m = j; m <= deg_b; ++m)
                {
                    dot += adj_cur_[m] * L_a[m - j];
                }
                val += e_cov * dot;
                if (j < deg_b)
                {
                    e_cov *= pa * reciprocal_[j + 1];
                }
            }
        }
        const double log_pres =
            val > 0.0 ? (std::log(val) + (adj_exp + prefix_exp) * log_two)
                      : neg_inf;
        const double log_abs =
            (log_eta != neg_inf and log_L0 != neg_inf) ? (log_eta + log_L0)
                                                       : neg_inf;
        const double log_p_term =
            log_pres != neg_inf ? (log_one_minus_eta + log_pres) : neg_inf;
        const double comb = log_add(log_abs, log_p_term);
        row[a] = comb == neg_inf ? neg_inf : (comb - log_z1);

        if (idx > 0 and !adj_zero)
        {
            for (int i = 0; i <= deg_b; ++i)
            {
                adj_prev_[i] = psi0 * adj_cur_[i];
            }
            if (psi1 > 0.0 and pa > 0.0)
            {
                double g = psi1 * pa;
                for (int j = 1; j <= deg_b; ++j)
                {
                    if (g == 0.0)
                    {
                        break;
                    }
                    const int len = deg_b - j + 1;
                    for (int i = 0; i < len; ++i)
                    {
                        adj_prev_[i] += g * adj_cur_[i + j];
                    }
                    if (j < deg_b)
                    {
                        g *= pa * reciprocal_[j + 1];
                    }
                }
            }
            adj_exp += rescale_if_needed(adj_prev_.data(), b_len, adj_zero);
            adj_cur_.swap(adj_prev_);
        }
    }
}

void EgfMarginal::backward_grad_pass(
    std::vector<int> const &obs_calls, double const *frequencies,
    int num_alleles, double q_pos, double q_neg, int deg,
    double const *target_w, unsigned char const *covered_mask,
    double outer_weight, std::vector<double> &grad_p, double &grad_q_pos,
    double &grad_q_neg)
{
    const int stride = deg + 1;
    double const *L_A =
        layers_.data() + static_cast<std::size_t>(num_alleles) * stride;

    // log S = log sum_{m=0}^{deg} target_w[m] * L_A[m].
    double log_S = neg_inf;
    for (int m = 0; m <= deg; ++m)
    {
        if (target_w[m] > 0.0 and L_A[m] > 0.0)
        {
            log_S = log_add(log_S, std::log(target_w[m]) + std::log(L_A[m]));
        }
    }
    if (log_S == neg_inf)
    {
        return;
    }

    // Initialize scaled adjoint adj_cur_[m] = 2^(-adj_exp) * target_w[m] / S.
    double max_log_adj = neg_inf;
    for (int m = 0; m <= deg; ++m)
    {
        if (target_w[m] > 0.0)
        {
            max_log_adj = std::max(max_log_adj, std::log(target_w[m]) - log_S);
        }
    }
    int adj_exp = static_cast<int>(std::floor(max_log_adj / log_two));
    adj_cur_.assign(stride, 0.0);
    adj_prev_.assign(stride, 0.0);
    e_adj_.assign(stride, 0.0);
    for (int m = 0; m <= deg; ++m)
    {
        if (target_w[m] > 0.0)
        {
            adj_cur_[m] = std::exp(std::log(target_w[m]) - log_S -
                                   adj_exp * log_two);
        }
    }

    bool adj_zero = false;
    for (int a = num_alleles - 1; a >= 0; --a)
    {
        const bool obs_pos = (obs_calls[a] & 1) != 0;
        const double psi0 = obs_pos ? q_pos : (1.0 - q_pos);
        const double psi1 = obs_pos ? (1.0 - q_neg) : q_neg;
        const bool cov = covered_mask != nullptr and covered_mask[a] != 0;
        const double c0 = cov ? psi1 : psi0;
        const double pa = frequencies[a];
        const int s_a = layer_shifts_[a];
        double const *L_a =
            layers_.data() + static_cast<std::size_t>(a) * stride;

        for (int j = 0; j <= deg; ++j)
        {
            double dot = 0.0;
            for (int m = j; m <= deg; ++m)
            {
                dot += adj_cur_[m] * L_a[m - j];
            }
            e_adj_[j] = dot;
        }

        const double scale_e = std::ldexp(outer_weight, adj_exp - s_a);
        double d_p = 0.0;
        double d_psi0 = 0.0;
        double d_psi1 = 0.0;
        if (cov)
        {
            d_psi1 += e_adj_[0];
        }
        else
        {
            d_psi0 += e_adj_[0];
        }
        if (deg >= 1)
        {
            // pow_prev = p^{j - 1} / (j - 1)!, pow_cur = p^j / j!.
            double pow_prev = 1.0;
            for (int j = 1; j <= deg; ++j)
            {
                const double pow_cur = pow_prev * pa * reciprocal_[j];
                d_p += e_adj_[j] * psi1 * pow_prev;
                d_psi1 += e_adj_[j] * pow_cur;
                pow_prev = pow_cur;
            }
        }
        grad_p[a] += scale_e * d_p;
        if (obs_pos)
        {
            grad_q_pos += scale_e * d_psi0;
            grad_q_neg -= scale_e * d_psi1;
        }
        else
        {
            grad_q_pos -= scale_e * d_psi0;
            grad_q_neg += scale_e * d_psi1;
        }

        if (a > 0)
        {
            for (int i = 0; i <= deg; ++i)
            {
                adj_prev_[i] = c0 * adj_cur_[i];
            }
            if (psi1 > 0.0 and pa > 0.0)
            {
                double g = psi1 * pa;
                for (int j = 1; j <= deg; ++j)
                {
                    if (g == 0.0)
                    {
                        break;
                    }
                    const int len = deg - j + 1;
                    for (int i = 0; i < len; ++i)
                    {
                        adj_prev_[i] += g * adj_cur_[i + j];
                    }
                    if (j < deg)
                    {
                        g *= pa * reciprocal_[j + 1];
                    }
                }
            }
            adj_exp -= s_a;
            adj_exp += rescale_if_needed(adj_prev_.data(), stride, adj_zero);
            adj_cur_.swap(adj_prev_);
            if (adj_zero)
            {
                break;
            }
        }
    }
}

double EgfMarginal::log_likelihood_and_grad(
    std::vector<int> const &obs_calls, std::vector<double> const &frequencies,
    double q_pos, double q_neg, LineageLaw const &law,
    std::vector<int> const &founders, double mismatch_rate,
    std::vector<double> &grad_p, double &grad_q_pos, double &grad_q_neg)
{
    const int num_alleles = static_cast<int>(obs_calls.size());
    const int top = law.max_lineages();
    grad_p.assign(num_alleles, 0.0);
    grad_q_pos = 0.0;
    grad_q_neg = 0.0;
    fill_weights(law);

    if (founders.empty())
    {
        bool all_zero = false;
        const int exp_total =
            forward_plain(obs_calls, frequencies.data(), num_alleles, q_pos,
                          q_neg, top, true, nullptr, all_zero);
        if (all_zero)
        {
            return neg_inf;
        }
        const int stride = top + 1;
        double const *L_A =
            layers_.data() + static_cast<std::size_t>(num_alleles) * stride;
        target_w_buf_.assign(stride, 0.0);
        double log_S = neg_inf;
        for (int d = law.base; d <= top; ++d)
        {
            if (weights_[d - 1] > 0.0)
            {
                const double tw = weights_[d - 1] * factorial_[d];
                target_w_buf_[d] = tw;
                if (L_A[d] > 0.0)
                {
                    log_S = log_add(log_S, std::log(weights_[d - 1]) +
                                               log_factorial_[d] +
                                               std::log(L_A[d]));
                }
            }
        }
        if (log_S == neg_inf)
        {
            return neg_inf;
        }
        backward_grad_pass(obs_calls, frequencies.data(), num_alleles, q_pos,
                           q_neg, top, target_w_buf_.data(), nullptr, 1.0,
                           grad_p, grad_q_pos, grad_q_neg);
        return log_S + exp_total * log_two;
    }

    // Founder-aware reverse-mode adjoint: combine posterior-weighted branches
    // over distinct covered sets U <= F_uniq.
    const int f = static_cast<int>(founders.size());
    is_founder_allele_.assign(num_alleles, 0);
    uniq_founders_.clear();
    for (int j = 0; j < f; ++j)
    {
        const int a = founders[j];
        if (!is_founder_allele_[a])
        {
            is_founder_allele_[a] = 1;
            uniq_founders_.push_back(a);
        }
    }
    const int u = static_cast<int>(uniq_founders_.size());
    founder_to_uniq_.resize(f);
    for (int j = 0; j < f; ++j)
    {
        for (int r = 0; r < u; ++r)
        {
            if (uniq_founders_[r] == founders[j])
            {
                founder_to_uniq_[j] = r;
                break;
            }
        }
    }

    const int n_subsets = 1 << u;
    const int t_stride = f + 1;
    subset_weights_.assign(static_cast<std::size_t>(n_subsets) * t_stride, 0.0);
    for (unsigned s = 0; s < (1u << f); ++s)
    {
        int t = 0;
        int u_mask = 0;
        double w = 1.0;
        for (int j = 0; j < f; ++j)
        {
            if (s & (1u << j))
            {
                ++t;
                u_mask |= (1 << founder_to_uniq_[j]);
                w *= (1.0 - mismatch_rate);
            }
            else
            {
                w *= mismatch_rate;
            }
        }
        if (w > 0.0 and t <= top)
        {
            subset_weights_[static_cast<std::size_t>(u_mask) * t_stride + t] += w;
        }
    }

    // First pass: evaluate log L_U for each U <= F_uniq.
    std::vector<double> log_L_u(n_subsets, neg_inf);
    covered_buf_.assign(num_alleles, 0);
    double log_L_total = neg_inf;
    for (int mask = 0; mask < n_subsets; ++mask)
    {
        std::fill(covered_buf_.begin(), covered_buf_.end(), 0);
        for (int r = 0; r < u; ++r)
        {
            if (mask & (1 << r))
            {
                covered_buf_[uniq_founders_[r]] = 1;
            }
        }
        bool any_w = false;
        target_w_buf_.assign(top + 1, 0.0);
        for (int t = 0; t <= std::min(f, top); ++t)
        {
            const double w =
                subset_weights_[static_cast<std::size_t>(mask) * t_stride + t];
            if (w == 0.0)
            {
                continue;
            }
            for (int d = std::max(std::max(t, 1), law.base); d <= top; ++d)
            {
                if (weights_[d - 1] > 0.0)
                {
                    const int fresh = d - t;
                    target_w_buf_[fresh] += w * weights_[d - 1] * factorial_[fresh];
                    any_w = true;
                }
            }
        }
        if (!any_w)
        {
            continue;
        }
        bool all_zero = false;
        const int exp_u =
            forward_plain(obs_calls, frequencies.data(), num_alleles, q_pos,
                          q_neg, top, false, covered_buf_.data(), all_zero);
        if (all_zero)
        {
            continue;
        }
        double log_s = neg_inf;
        for (int n = 0; n <= top; ++n)
        {
            if (target_w_buf_[n] > 0.0 and poly_[n] > 0.0)
            {
                log_s = log_add(log_s,
                                std::log(target_w_buf_[n]) + std::log(poly_[n]));
            }
        }
        if (log_s != neg_inf)
        {
            log_L_u[mask] = log_s + exp_u * log_two;
            log_L_total = log_add(log_L_total, log_L_u[mask]);
        }
    }

    if (log_L_total == neg_inf)
    {
        return neg_inf;
    }

    // Second pass: accumulate exact backward adjoints weighted by P(U | y).
    for (int mask = 0; mask < n_subsets; ++mask)
    {
        if (log_L_u[mask] == neg_inf)
        {
            continue;
        }
        const double pi_u = std::exp(log_L_u[mask] - log_L_total);
        if (pi_u == 0.0)
        {
            continue;
        }
        std::fill(covered_buf_.begin(), covered_buf_.end(), 0);
        for (int r = 0; r < u; ++r)
        {
            if (mask & (1 << r))
            {
                covered_buf_[uniq_founders_[r]] = 1;
            }
        }
        target_w_buf_.assign(top + 1, 0.0);
        for (int t = 0; t <= std::min(f, top); ++t)
        {
            const double w =
                subset_weights_[static_cast<std::size_t>(mask) * t_stride + t];
            if (w == 0.0)
            {
                continue;
            }
            for (int d = std::max(std::max(t, 1), law.base); d <= top; ++d)
            {
                if (weights_[d - 1] > 0.0)
                {
                    const int fresh = d - t;
                    target_w_buf_[fresh] += w * weights_[d - 1] * factorial_[fresh];
                }
            }
        }
        bool all_zero = false;
        forward_plain(obs_calls, frequencies.data(), num_alleles, q_pos, q_neg,
                      top, true, covered_buf_.data(), all_zero);
        backward_grad_pass(obs_calls, frequencies.data(), num_alleles, q_pos,
                           q_neg, top, target_w_buf_.data(), covered_buf_.data(),
                           pi_u, grad_p, grad_q_pos, grad_q_neg);
    }

    const double log_mass = founder_log_mass(law, f, mismatch_rate);
    return log_L_total - log_mass;
}

void EgfMarginal::sample_latent_genotype_at_d(
    std::vector<int> const &obs_calls, std::vector<float> const &frequencies,
    double q_pos, double q_neg, int d,
    std::function<double()> const &next_u01, std::vector<int> &out)
{
    sample_latent_genotype(obs_calls, frequencies, q_pos, q_neg,
                           LineageLaw::independent_strains(d), {}, 0.0,
                           next_u01, out);
}

void EgfMarginal::sample_latent_genotype(
    std::vector<int> const &obs_calls, std::vector<float> const &frequencies,
    double q_pos, double q_neg, LineageLaw const &law,
    std::vector<int> const &founders, double mismatch_rate,
    std::function<double()> const &next_u01, std::vector<int> &out)
{
    out.clear();
    const int num_alleles = static_cast<int>(obs_calls.size());
    const int top = law.max_lineages();
    freq_buf_.resize(num_alleles);
    for (int a = 0; a < num_alleles; ++a)
    {
        freq_buf_[a] = static_cast<double>(frequencies[a]);
    }
    fill_weights(law);

    int fresh_m = 0;
    covered_buf_.assign(num_alleles, 0);
    bool have_layers = false;

    if (founders.empty())
    {
        bool all_zero = false;
        forward_plain(obs_calls, freq_buf_.data(), num_alleles, q_pos, q_neg,
                      top, true, nullptr, all_zero);
        if (all_zero)
        {
            return;
        }
        have_layers = true;
        const int stride = top + 1;
        double const *L_A =
            layers_.data() + static_cast<std::size_t>(num_alleles) * stride;
        std::vector<double> lw(top + 1, neg_inf);
        for (int d = law.base; d <= top; ++d)
        {
            if (weights_[d - 1] > 0.0 and L_A[d] > 0.0)
            {
                lw[d] = std::log(weights_[d - 1]) + log_factorial_[d] +
                        std::log(L_A[d]);
            }
        }
        fresh_m = draw_categorical_log(lw.data(), top + 1, next_u01());
    }
    else
    {
        const int f = static_cast<int>(founders.size());
        is_founder_allele_.assign(num_alleles, 0);
        uniq_founders_.clear();
        for (int j = 0; j < f; ++j)
        {
            const int a = founders[j];
            if (!is_founder_allele_[a])
            {
                is_founder_allele_[a] = 1;
                uniq_founders_.push_back(a);
            }
        }
        const int u = static_cast<int>(uniq_founders_.size());
        founder_to_uniq_.resize(f);
        for (int j = 0; j < f; ++j)
        {
            for (int r = 0; r < u; ++r)
            {
                if (uniq_founders_[r] == founders[j])
                {
                    founder_to_uniq_[j] = r;
                    break;
                }
            }
        }
        const int n_subsets = 1 << u;
        const int t_stride = f + 1;
        subset_weights_.assign(static_cast<std::size_t>(n_subsets) * t_stride,
                               0.0);
        for (unsigned s = 0; s < (1u << f); ++s)
        {
            int t = 0;
            int u_mask = 0;
            double w = 1.0;
            for (int j = 0; j < f; ++j)
            {
                if (s & (1u << j))
                {
                    ++t;
                    u_mask |= (1 << founder_to_uniq_[j]);
                    w *= (1.0 - mismatch_rate);
                }
                else
                {
                    w *= mismatch_rate;
                }
            }
            if (w > 0.0 and t <= top)
            {
                subset_weights_[static_cast<std::size_t>(u_mask) * t_stride + t] +=
                    w;
            }
        }

        // Compute log weight of each (mask, fresh) pair.
        struct PairOption
        {
            int mask;
            int fresh;
        };
        std::vector<PairOption> opts;
        std::vector<double> opt_lw;
        for (int mask = 0; mask < n_subsets; ++mask)
        {
            std::fill(covered_buf_.begin(), covered_buf_.end(), 0);
            for (int r = 0; r < u; ++r)
            {
                if (mask & (1 << r))
                {
                    covered_buf_[uniq_founders_[r]] = 1;
                }
            }
            bool all_zero = false;
            const int exp_u =
                forward_plain(obs_calls, freq_buf_.data(), num_alleles, q_pos,
                              q_neg, top, false, covered_buf_.data(), all_zero);
            if (all_zero)
            {
                continue;
            }
            const double log_shift = exp_u * log_two;
            for (int fresh = 0; fresh <= top; ++fresh)
            {
                if (!(poly_[fresh] > 0.0))
                {
                    continue;
                }
                double w_pair = 0.0;
                for (int t = 0; t <= std::min(f, top - fresh); ++t)
                {
                    const int d = t + fresh;
                    if (d < std::max(1, law.base))
                    {
                        continue;
                    }
                    const double w =
                        subset_weights_[static_cast<std::size_t>(mask) *
                                            t_stride +
                                        t];
                    if (w > 0.0 and weights_[d - 1] > 0.0)
                    {
                        w_pair += w * weights_[d - 1];
                    }
                }
                if (w_pair > 0.0)
                {
                    opts.push_back({mask, fresh});
                    opt_lw.push_back(std::log(w_pair) + log_factorial_[fresh] +
                                     std::log(poly_[fresh]) + log_shift);
                }
            }
        }
        if (opts.empty())
        {
            return;
        }
        const int picked = draw_categorical_log(
            opt_lw.data(), static_cast<int>(opt_lw.size()), next_u01());
        const int chosen_mask = opts[picked].mask;
        fresh_m = opts[picked].fresh;

        std::fill(covered_buf_.begin(), covered_buf_.end(), 0);
        for (int r = 0; r < u; ++r)
        {
            if (chosen_mask & (1 << r))
            {
                covered_buf_[uniq_founders_[r]] = 1;
            }
        }
        bool all_zero = false;
        forward_plain(obs_calls, freq_buf_.data(), num_alleles, q_pos, q_neg,
                      fresh_m, true, covered_buf_.data(), all_zero);
        have_layers = !all_zero;
    }

    if (!have_layers)
    {
        return;
    }

    // Exact backward DP over alleles a = num_alleles - 1 down to 0.
    const int stride = (founders.empty() ? top : fresh_m) + 1;
    int m = fresh_m;
    std::vector<double> kw(m + 1, 0.0);
    for (int a = num_alleles - 1; a >= 0; --a)
    {
        const bool cov = covered_buf_[a] != 0;
        if (m == 0)
        {
            if (cov)
            {
                out.push_back(a);
            }
            continue;
        }
        const bool obs_pos = (obs_calls[a] & 1) != 0;
        const double psi0 = obs_pos ? q_pos : (1.0 - q_pos);
        const double psi1 = obs_pos ? (1.0 - q_neg) : q_neg;
        const double c0 = cov ? psi1 : psi0;
        const double pa = freq_buf_[a];
        double const *L_a =
            layers_.data() + static_cast<std::size_t>(a) * stride;

        kw[0] = c0 * L_a[m];
        double e_k = psi1 * pa;
        for (int k = 1; k <= m; ++k)
        {
            kw[k] = e_k * L_a[m - k];
            if (k < m)
            {
                e_k *= pa * reciprocal_[k + 1];
            }
        }
        const int drawn_k = draw_categorical_weights(kw.data(), m + 1, next_u01());
        if (cov or drawn_k >= 1)
        {
            out.push_back(a);
        }
        m -= drawn_k;
    }
    std::reverse(out.begin(), out.end());
}

void EgfMarginal::salt_tree_build(SaltTree &tree,
                                  std::vector<int> const &obs_calls,
                                  std::vector<float> const &frequencies,
                                  double q_pos, double q_neg,
                                  LineageLaw const &law)
{
    const int num_alleles = static_cast<int>(obs_calls.size());
    const int deg = law.max_lineages();
    int leaf_base = 1;
    while (leaf_base < num_alleles)
    {
        leaf_base <<= 1;
    }
    tree.num_alleles = num_alleles;
    tree.leaf_base = leaf_base;
    tree.degree = deg;
    tree.stride = deg + 1;
    tree.scale = 1.0;
    tree.q_pos = q_pos;
    tree.q_neg = q_neg;
    tree.law = law;
    tree.valid = false;
    tree.path_ready = false;

    const std::size_t num_nodes = static_cast<std::size_t>(2 * leaf_base);
    tree.poly.assign(num_nodes * tree.stride, 0.0);
    tree.exp2.assign(num_nodes, 0);
    tree.is_unit.assign(num_nodes, 0);
    tree.obs.resize(num_alleles);

    fill_weights(law);
    tree.w_fact.assign(tree.stride, 0.0);
    if (deg <= 170)
    {
        for (int d = law.base; d <= deg; ++d)
        {
            tree.w_fact[d] = weights_[d - 1] * factorial_[d];
        }
    }
    else
    {
        return;
    }

    for (int a = 0; a < num_alleles; ++a)
    {
        const bool obs_pos = (obs_calls[a] & 1) != 0;
        tree.obs[a] = obs_pos ? 1 : 0;
        const double psi0 = obs_pos ? q_pos : (1.0 - q_pos);
        const double psi1 = obs_pos ? (1.0 - q_neg) : q_neg;
        double *leaf =
            tree.poly.data() + static_cast<std::size_t>(leaf_base + a) * tree.stride;
        fill_allele_poly(leaf, deg, static_cast<double>(frequencies[a]), psi0,
                         psi1, false);
        bool z = false;
        tree.exp2[leaf_base + a] = rescale_if_needed(leaf, tree.stride, z);
        if (z)
        {
            return;
        }
    }
    for (int a = num_alleles; a < leaf_base; ++a)
    {
        const int idx = leaf_base + a;
        tree.poly[static_cast<std::size_t>(idx) * tree.stride] = 1.0;
        tree.exp2[idx] = 0;
        tree.is_unit[idx] = 1;
    }

    for (int v = leaf_base - 1; v >= 1; --v)
    {
        const int lc = v << 1;
        const int rc = lc | 1;
        double *dst = tree.poly.data() + static_cast<std::size_t>(v) * tree.stride;
        if (tree.is_unit[lc] and tree.is_unit[rc])
        {
            dst[0] = 1.0;
            tree.exp2[v] = 0;
            tree.is_unit[v] = 1;
            continue;
        }
        if (tree.is_unit[rc])
        {
            double const *src =
                tree.poly.data() + static_cast<std::size_t>(lc) * tree.stride;
            std::copy(src, src + tree.stride, dst);
            tree.exp2[v] = tree.exp2[lc];
            continue;
        }
        if (tree.is_unit[lc])
        {
            double const *src =
                tree.poly.data() + static_cast<std::size_t>(rc) * tree.stride;
            std::copy(src, src + tree.stride, dst);
            tree.exp2[v] = tree.exp2[rc];
            continue;
        }
        bool z = false;
        const int sh = poly_mul(
            tree.poly.data() + static_cast<std::size_t>(lc) * tree.stride,
            tree.poly.data() + static_cast<std::size_t>(rc) * tree.stride, dst,
            deg, z);
        if (z)
        {
            return;
        }
        tree.exp2[v] = tree.exp2[lc] + tree.exp2[rc] + sh;
    }

    // Reserve scratch for one root-to-leaf path.
    int depth = 1;
    for (int n = leaf_base; n > 1; n >>= 1)
    {
        ++depth;
    }
    tree.path_poly.resize(static_cast<std::size_t>(depth) * tree.stride);
    tree.path_exp2.resize(depth);
    tree.valid = true;
}

double EgfMarginal::salt_tree_eval(SaltTree &tree, int allele,
                                   double new_p_allele, double alpha)
{
    tree.path_ready = false;
    if (!tree.valid or !(alpha > 0.0))
    {
        return std::numeric_limits<double>::quiet_NaN();
    }
    const double new_scale = tree.scale * alpha;
    if (new_scale < salt_scale_lo or new_scale > salt_scale_hi)
    {
        return std::numeric_limits<double>::quiet_NaN();
    }

    const int deg = tree.degree;
    const int stride = tree.stride;
    const bool obs_pos = tree.obs[allele] != 0;
    const double psi0 = obs_pos ? tree.q_pos : (1.0 - tree.q_pos);
    const double psi1 = obs_pos ? (1.0 - tree.q_neg) : tree.q_neg;

    // Level 0 of path_poly is the proposed leaf in unscaled variable u = new_scale * x.
    double *cur = tree.path_poly.data();
    fill_allele_poly(cur, deg, new_p_allele / new_scale, psi0, psi1, false);
    bool z = false;
    int cur_exp = rescale_if_needed(cur, stride, z);
    if (z)
    {
        return std::numeric_limits<double>::quiet_NaN();
    }
    tree.path_exp2[0] = cur_exp;

    int v = tree.leaf_base + allele;
    int lvl = 0;
    while (v > 1)
    {
        const int sib = v ^ 1;
        double *nxt =
            tree.path_poly.data() + static_cast<std::size_t>(lvl + 1) * stride;
        if (tree.is_unit[sib])
        {
            std::copy(cur, cur + stride, nxt);
            tree.path_exp2[lvl + 1] = cur_exp;
        }
        else
        {
            const int sh = poly_mul(
                cur, tree.poly.data() + static_cast<std::size_t>(sib) * stride,
                nxt, deg, z);
            if (z)
            {
                return std::numeric_limits<double>::quiet_NaN();
            }
            cur_exp = cur_exp + tree.exp2[sib] + sh;
            tree.path_exp2[lvl + 1] = cur_exp;
        }
        cur = nxt;
        v >>= 1;
        ++lvl;
    }

    tree.path_allele = allele;
    tree.path_scale = new_scale;
    tree.path_ready = true;

    // Convert [u^d] R(u) to [x^d] P(x) = new_scale^d * R[d].
    double sum = 0.0;
    double pow_s = 1.0;
    for (int d = 1; d < tree.law.base; ++d)
    {
        pow_s *= new_scale;
    }
    for (int d = tree.law.base; d <= deg; ++d)
    {
        pow_s *= new_scale;
        sum += tree.w_fact[d] * pow_s * cur[d];
    }
    if (sum >= min_linear)
    {
        return std::log(sum) + cur_exp * log_two;
    }
    const double log_s = std::log(new_scale);
    double res = neg_inf;
    for (int d = tree.law.base; d <= deg; ++d)
    {
        if (tree.w_fact[d] > 0.0 and cur[d] > 0.0)
        {
            res = log_add(res, std::log(tree.w_fact[d]) + d * log_s +
                                   std::log(cur[d]));
        }
    }
    return res == neg_inf ? neg_inf : res + cur_exp * log_two;
}

void EgfMarginal::salt_tree_commit(SaltTree &tree)
{
    if (!tree.path_ready)
    {
        return;
    }
    const int stride = tree.stride;
    int v = tree.leaf_base + tree.path_allele;
    int lvl = 0;
    while (true)
    {
        double const *src =
            tree.path_poly.data() + static_cast<std::size_t>(lvl) * stride;
        double *dst = tree.poly.data() + static_cast<std::size_t>(v) * stride;
        std::copy(src, src + stride, dst);
        tree.exp2[v] = tree.path_exp2[lvl];
        if (v == 1)
        {
            break;
        }
        v >>= 1;
        ++lvl;
    }
    tree.scale = tree.path_scale;
    tree.path_ready = false;
}
