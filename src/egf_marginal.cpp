#include "egf_marginal.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace
{
constexpr double neg_inf = -std::numeric_limits<double>::infinity();
const double log_two = std::log(2.0);
// Largest integer m whose factorial m! fits in a finite IEEE-754 double.
constexpr int max_double_factorial_deg = 170;
// Far enough above the double subnormal floor to keep full precision in linear
// sums before falling back to log-space summation.
constexpr double min_linear = 1e-250;
// Power-of-two rescaling thresholds for polynomial coefficients and adjoints.
// Multiplying by powers of two via std::ldexp introduces zero rounding error.
constexpr double rescale_lo = 1e-100;
constexpr double rescale_hi = 1e100;
// Cumulative scale range within which PowerSumSalt serves proposals without
// rebuilding, keeping base leaf frequencies well-conditioned.
constexpr double salt_scale_lo = 1e-3;
constexpr double salt_scale_hi = 1e3;
// Maximum fraction of S_k held by the moving allele before recomputing S_k
// directly instead of subtracting old_p^k, preventing catastrophic cancellation.
constexpr double max_salt_sub_ratio = 1.0 - 1e-6;
// Maximum binary exponent spread across founder branches before switching from
// linear accumulation to log-space summation in compute_founder_factors.
constexpr int max_founder_linear_exp_spread = 200;
// Maximum exponent spread across founder branches before falling back to
// per-allele direct evaluation in founder_row.
constexpr int max_founder_branch_exp_spread = 500;
// Power-sum formal-exp tuning and precision certification thresholds:
// - min_power_sum_unobs: minimum unobserved allele count where power-sum
//   formal-exp beats direct allele convolution.
// - max_power_sum_r: upper bound on r = q_neg / (1 - q_pos) for the Bernoulli
//   cumulant power series before falling back to exact positive-term DP.
// - max_power_sum_deg: maximum polynomial degree handled by power-sum exp.
// - max_power_sum_cond: maximum ratio abs_sum / value permitted at any degree
//   in formal-exp or Horner evaluation (1e3 retains >= 11 digits in double
//   across degrees <= 64).
constexpr int min_power_sum_unobs = 4;
constexpr double max_power_sum_r = 0.5;
constexpr int max_power_sum_deg = 64;
constexpr double max_power_sum_cond = 1e3;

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
    inv_factorial_.resize(max_coi_ + 1);
    log_factorial_.resize(max_coi_ + 1);
    reciprocal_.resize(max_coi_ + 1);
    factorial_[0] = 1.0;
    inv_factorial_[0] = 1.0;
    log_factorial_[0] = 0.0;
    reciprocal_[0] = 0.0;
    for (int m = 1; m <= max_coi_; ++m)
    {
        log_factorial_[m] =
            log_factorial_[m - 1] + std::log(static_cast<double>(m));
        factorial_[m] = (m <= max_double_factorial_deg)
                            ? (factorial_[m - 1] * m)
                            : std::numeric_limits<double>::infinity();
        inv_factorial_[m] =
            (m <= max_double_factorial_deg) ? (1.0 / factorial_[m]) : 0.0;
        reciprocal_[m] = 1.0 / static_cast<double>(m);
    }
    poly_.assign(max_coi_ + 1, 0.0);
    poly_next_.assign(max_coi_ + 1, 0.0);
}

void EgfMarginal::clear_memos()
{
    weights_law_ = LineageLaw{0, -1, 0.0};
    cgf_r_cached_ = -1.0;
    cgf_deg_cached_ = -1;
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

// Compute c_k(r) = k * [y^k] log(1 + r (e^y - 1)) for k = 1..deg together with
// an upper bound cgf_abs_c_[k] on intermediate cancellation magnitudes.
// Satisfies c_1 = r, c_k = r / (k - 1)! - r * sum_{j=1}^{k-1} c_{k-j} / j!.
void EgfMarginal::fill_bernoulli_cgf(double r, int deg)
{
    if (r == cgf_r_cached_ and deg <= cgf_deg_cached_)
    {
        return;
    }
    cgf_c_.assign(deg + 1, 0.0);
    cgf_abs_c_.assign(deg + 1, 0.0);
    if (deg >= 1 and r > 0.0)
    {
        for (int k = 1; k <= deg; ++k)
        {
            double val = r * inv_factorial_[k - 1];
            double ab = std::abs(val);
            for (int j = 1; j < k; ++j)
            {
                const double term = r * inv_factorial_[j] * cgf_c_[k - j];
                val -= term;
                ab += std::abs(r * inv_factorial_[j]) * cgf_abs_c_[k - j];
            }
            cgf_c_[k] = val;
            cgf_abs_c_[k] = std::max(ab, std::abs(val));
        }
    }
    cgf_r_cached_ = r;
    cgf_deg_cached_ = deg;
}

// Compute d_k(r) = d/dr f_k(r) = [y^k] (e^y - 1) / (1 + r (e^y - 1)) for
// k = 1..deg: d_k = 1 / k! - r * sum_{j=1}^{k-1} d_{k-j} / j!.
void EgfMarginal::fill_bernoulli_cgf_deriv(double r, int deg)
{
    cgf_d_.assign(deg + 1, 0.0);
    for (int k = 1; k <= deg; ++k)
    {
        double val = inv_factorial_[k];
        for (int j = 1; j < k; ++j)
        {
            val -= r * inv_factorial_[j] * cgf_d_[k - j];
        }
        cgf_d_[k] = val;
    }
}

bool EgfMarginal::build_unobserved_poly(std::vector<int> const &obs_calls,
                                        double const *frequencies,
                                        int num_alleles,
                                        double q_pos, double q_neg,
                                        int deg,
                                        unsigned char const *exclude_mask,
                                        double *out_poly,
                                        int &out_exp2,
                                        std::vector<int> &direct_alleles,
                                        int &out_num_unobs,
                                        double *out_s_pow)
{
    if (force_direct_ or deg < 1 or deg > max_power_sum_deg)
    {
        return false;
    }
    const double one_minus_qp = 1.0 - q_pos;
    if (!(one_minus_qp > 0.0) or q_neg < 0.0)
    {
        return false;
    }
    const double r = q_neg / one_minus_qp;
    if (r > max_power_sum_r)
    {
        return false;
    }

    // Partition into unobserved uncovered alleles N and direct alleles.
    direct_alleles.clear();
    int n_unobs = 0;
    for (int a = 0; a < num_alleles; ++a)
    {
        const bool is_excluded = exclude_mask != nullptr and exclude_mask[a] != 0;
        const bool obs_pos = (obs_calls[a] & 1) != 0;
        if (is_excluded or obs_pos)
        {
            direct_alleles.push_back(a);
        }
        else
        {
            ++n_unobs;
        }
    }
    if (n_unobs < min_power_sum_unobs)
    {
        return false;
    }
    out_num_unobs = n_unobs;

    // Encode (1 - q_pos)^|N| = m_s * 2^{e_s} with m_s in [1, 2) so arbitrary
    // |N| never underflows.
    const double log_pref = static_cast<double>(n_unobs) * std::log1p(-q_pos);
    const int e_s = static_cast<int>(std::floor(log_pref / log_two));
    const double m_s = std::exp(log_pref - e_s * log_two);

    if (r == 0.0)
    {
        out_poly[0] = m_s;
        std::fill(out_poly + 1, out_poly + deg + 1, 0.0);
        if (out_s_pow != nullptr)
        {
            std::fill(out_s_pow, out_s_pow + deg + 1, 0.0);
            for (int a = 0; a < num_alleles; ++a)
            {
                const bool is_excluded =
                    exclude_mask != nullptr and exclude_mask[a] != 0;
                if (is_excluded or (obs_calls[a] & 1) != 0)
                {
                    continue;
                }
                const double pa = frequencies[a];
                if (pa == 0.0)
                {
                    continue;
                }
                double pw = pa;
                for (int k = 1; k <= deg; ++k)
                {
                    out_s_pow[k] += pw;
                    pw *= pa;
                }
            }
        }
        out_exp2 = e_s;
        return true;
    }

    // Compute per-sample power sums S_k = sum_{a in N} p_a^k directly.
    double *s_pow = out_s_pow;
    if (s_pow == nullptr)
    {
        s_pow_buf_.assign(deg + 1, 0.0);
        s_pow = s_pow_buf_.data();
    }
    else
    {
        std::fill(s_pow, s_pow + deg + 1, 0.0);
    }
    for (int a = 0; a < num_alleles; ++a)
    {
        const bool is_excluded = exclude_mask != nullptr and exclude_mask[a] != 0;
        if (is_excluded or (obs_calls[a] & 1) != 0)
        {
            continue;
        }
        const double pa = frequencies[a];
        if (pa == 0.0)
        {
            continue;
        }
        double pw = pa;
        for (int k = 1; k <= deg; ++k)
        {
            s_pow[k] += pw;
            pw *= pa;
        }
    }

    fill_bernoulli_cgf(r, deg);

    h_buf_.resize(deg + 1);
    abs_h_buf_.resize(deg + 1);
    for (int k = 1; k <= deg; ++k)
    {
        h_buf_[k] = cgf_c_[k] * s_pow[k];
        abs_h_buf_[k] = cgf_abs_c_[k] * s_pow[k];
    }

    // Formal exp: U_0 = m_s, U_m = (1 / m) * sum_{k=1}^m h_k * U_{m - k},
    // paired with the inductive majorant abs_U_0 = m_s,
    // abs_U_m = (1 / m) * sum_{k=1}^m |h_k| * abs_U_{m - k}. Certifying
    // abs_U_m <= max_power_sum_cond * U_m bounds total cancellation across
    // all recurrence depths.
    double abs_u[max_power_sum_deg + 1];
    out_poly[0] = m_s;
    abs_u[0] = m_s;
    for (int m = 1; m <= deg; ++m)
    {
        double sum = 0.0;
        double abs_sum = 0.0;
        for (int k = 1; k <= m; ++k)
        {
            sum += h_buf_[k] * out_poly[m - k];
            abs_sum += abs_h_buf_[k] * abs_u[m - k];
        }
        const double u_m = sum * reciprocal_[m];
        const double abs_u_m = abs_sum * reciprocal_[m];
        if (s_pow[1] > 0.0)
        {
            if (!(u_m > 0.0) or abs_u_m > max_power_sum_cond * u_m)
            {
                return false;
            }
        }
        else if (u_m < 0.0)
        {
            return false;
        }
        out_poly[m] = u_m;
        abs_u[m] = abs_u_m;
    }

    bool z = false;
    const int sh = rescale_if_needed(out_poly, deg + 1, z);
    if (z)
    {
        return false;
    }
    out_exp2 = e_s + sh;
    return true;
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

    int n_unobs = 0;
    if (build_unobserved_poly(obs_calls, frequencies, num_alleles, q_pos, q_neg,
                              deg, covered_mask, poly_.data(), exp_total,
                              direct_alleles_, n_unobs))
    {
        for (const int a : direct_alleles_)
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

    // Exact positive-term fallback over all alleles.
    std::fill(poly_.begin(), poly_.end(), 0.0);
    poly_[0] = 1.0;
    exp_total = 0;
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
    if (top <= max_double_factorial_deg)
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
        if (a >= 0 and !is_founder_allele_[a])
        {
            is_founder_allele_[a] = 1;
            uniq_founders_.push_back(a);
        }
    }
    const int u = static_cast<int>(uniq_founders_.size());
    founder_to_uniq_.assign(f, -1);
    for (int j = 0; j < f; ++j)
    {
        if (founders[j] < 0)
        {
            continue;
        }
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
    int base_exp = 0;
    bool base_zero = false;
    int n_unobs = 0;
    if (build_unobserved_poly(obs_calls, frequencies, num_alleles, q_pos, q_neg,
                              top, is_founder_allele_.data(), poly_.data(),
                              base_exp, direct_alleles_, n_unobs))
    {
        for (const int a : direct_alleles_)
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
    }
    else
    {
        std::fill(poly_.begin(), poly_.end(), 0.0);
        poly_[0] = 1.0;
        base_exp = 0;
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
            double *src =
                tree_polys_.data() + static_cast<std::size_t>(mask) * stride;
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
        bool possible = true;
        for (int j = 0; j < f; ++j)
        {
            if (s & (1u << j))
            {
                if (founder_to_uniq_[j] < 0)
                {
                    possible = false;
                    break;
                }
                ++t;
                u_mask |= (1 << founder_to_uniq_[j]);
                w *= (1.0 - mismatch_rate);
            }
            else
            {
                w *= mismatch_rate;
            }
        }
        if (possible and w > 0.0 and t <= top)
        {
            subset_weights_[static_cast<std::size_t>(u_mask) * t_stride + t] += w;
        }
    }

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

    if (top <= max_double_factorial_deg and
        (max_exp - min_exp) <= max_founder_linear_exp_spread)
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
                                log_w + log_factorial_[fresh] +
                                    std::log(p_u[fresh]));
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
                                   LineageLaw const &law_over_strains,
                                   std::vector<int> const &founders,
                                   double mismatch_rate)
{
    if (founders.empty())
    {
        return log_likelihood(obs_calls, frequencies, q_pos, q_neg,
                              law_over_strains);
    }

    const int num_founders = static_cast<int>(founders.size());
    const int top = law_over_strains.max_lineages();
    if (num_founders > top)
    {
        return neg_inf;
    }
    const LineageLaw law = law_over_strains.with_clone_strains(num_founders);
    const int num_alleles = static_cast<int>(obs_calls.size());
    freq_buf_.resize(num_alleles);
    for (int a = 0; a < num_alleles; ++a)
    {
        freq_buf_[a] = static_cast<double>(frequencies[a]);
    }

    int exp2 = 0;
    const bool linear = compute_founder_factors(
        obs_calls, freq_buf_.data(), num_alleles, q_pos, q_neg, founders,
        mismatch_rate, top, exp2);

    if (law.trials == 0)
    {
        if (linear)
        {
            const double m_top = founder_m_[top - 1];
            return m_top > 0.0 ? (std::log(m_top) + exp2 * log_two) : neg_inf;
        }
        return founder_log_m_[top - 1];
    }

    fill_weights(law);
    if (linear)
    {
        double sum = 0.0;
        for (int d = law.base; d <= top; ++d)
        {
            sum += weights_[d - 1] * founder_m_[d - 1];
        }
        if (sum >= min_linear)
        {
            return std::log(sum) + exp2 * log_two;
        }
        double res = neg_inf;
        for (int d = law.base; d <= top; ++d)
        {
            if (weights_[d - 1] > 0.0 and founder_m_[d - 1] > 0.0)
            {
                res = log_add(res, std::log(weights_[d - 1]) +
                                       std::log(founder_m_[d - 1]));
            }
        }
        return res == neg_inf ? neg_inf : (res + exp2 * log_two);
    }

    double res = neg_inf;
    for (int d = law.base; d <= top; ++d)
    {
        if (weights_[d - 1] > 0.0 and founder_log_m_[d - 1] != neg_inf)
        {
            res = log_add(res, std::log(weights_[d - 1]) + founder_log_m_[d - 1]);
        }
    }
    return res;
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
        const int exp_total = forward_plain(obs_calls, freq_buf_.data(),
                                            num_alleles, q_pos, q_neg, max_coi_,
                                            false, nullptr, all_zero);
        row.assign(max_coi_, 0.0);
        if (all_zero)
        {
            offset = neg_inf;
            return neg_inf;
        }
        if (max_coi_ <= max_double_factorial_deg)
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
                              LineageLaw const &law_over_strains,
                              std::vector<int> const &founders,
                              double mismatch_rate,
                              std::vector<double> &row,
                              double &base)
{
    const int num_alleles = static_cast<int>(obs_calls.size());
    const int top = law_over_strains.max_lineages();
    const int f0 = static_cast<int>(founders.size());
    row.assign(num_alleles, neg_inf);

    if (f0 > top)
    {
        base = neg_inf;
        return;
    }
    if (f0 + 1 > top)
    {
        base = log_likelihood(obs_calls, frequencies, q_pos, q_neg,
                              law_over_strains, founders, mismatch_rate);
        return;
    }

    auto direct_fallback = [&]() {
        base = log_likelihood(obs_calls, frequencies, q_pos, q_neg,
                              law_over_strains, founders, mismatch_rate);
        std::vector<int> ext(founders);
        ext.push_back(-1);
        for (int a = 0; a < num_alleles; ++a)
        {
            ext.back() = a;
            row[a] = log_likelihood(obs_calls, frequencies, q_pos, q_neg,
                                    law_over_strains, ext, mismatch_rate);
        }
    };

    if (top > max_double_factorial_deg)
    {
        direct_fallback();
        return;
    }

    const LineageLaw law0 = law_over_strains.with_clone_strains(f0);
    const LineageLaw law1 = law_over_strains.with_clone_strains(f0 + 1);
    const bool same_law = law0.base == law1.base and law0.trials == law1.trials;

    freq_buf_.resize(num_alleles);
    for (int a = 0; a < num_alleles; ++a)
    {
        freq_buf_[a] = static_cast<double>(frequencies[a]);
    }

    if (mismatch_rate >= 1.0)
    {
        base = log_likelihood(obs_calls, frequencies, q_pos, q_neg,
                              law_over_strains, founders, mismatch_rate);
        const double row_ll =
            same_law ? base
                     : log_likelihood(obs_calls, frequencies, q_pos, q_neg,
                                      law1, founders, mismatch_rate);
        std::fill(row.begin(), row.end(), row_ll);
        return;
    }

    const int deg_b = top - 1;
    const int b_len = deg_b + 1;
    const double log_eta =
        mismatch_rate > 0.0 ? std::log(mismatch_rate) : neg_inf;
    const double log_one_minus_eta = std::log1p(-mismatch_rate);

    // Helper: score all alleles not in `exclude_mask` given boundary adjoint
    // vector `adj_top[0..deg_b]` (with binary exponent `adj_top_exp`) and
    // existing unnormalized log-likelihood `log_L0`. Uses the power-sum Horner
    // identity C_a(x) / E_a(x) = sum_{j=0}^{deg_b} c_{j+1}(r) p_a^j x^j for
    // unobserved alleles (O(|N| * top)) and prefix/suffix over only observed
    // alleles (O(|O| * top^2)), falling back to direct evaluation on any
    // ill-conditioned allele.
    auto score_non_excluded_power_sum = [&](unsigned char const *exclude_mask,
                                            double const *adj_top,
                                            int adj_top_exp,
                                            double log_L0,
                                            bool compute_base_out,
                                            double &base_out) -> bool {
        const int fwd_deg = compute_base_out ? top : deg_b;
        const int fwd_stride = fwd_deg + 1;
        u_poly_buf_.assign(fwd_stride, 0.0);
        int exp_u = 0;
        int n_unobs = 0;
        if (!build_unobserved_poly(obs_calls, freq_buf_.data(), num_alleles,
                                   q_pos, q_neg, fwd_deg, exclude_mask,
                                   u_poly_buf_.data(), exp_u, direct_alleles_,
                                   n_unobs))
        {
            return false;
        }
        // Filter direct_alleles_ to non-excluded (observed non-founder) alleles.
        non_founder_alleles_.clear();
        for (const int a : direct_alleles_)
        {
            if (exclude_mask == nullptr or exclude_mask[a] == 0)
            {
                non_founder_alleles_.push_back(a);
            }
        }
        const int n_obs = static_cast<int>(non_founder_alleles_.size());

        // Forward layers over only the |O| observed non-founder alleles.
        layers_.assign(static_cast<std::size_t>(n_obs + 1) * fwd_stride, 0.0);
        layer_shifts_.assign(n_obs, 0);
        std::copy(u_poly_buf_.begin(), u_poly_buf_.begin() + fwd_stride,
                  layers_.begin());
        int full_exp = exp_u;
        bool all_zero = false;
        for (int idx = 0; idx < n_obs; ++idx)
        {
            const int a = non_founder_alleles_[idx];
            const double psi0 = q_pos;
            const double psi1 = 1.0 - q_neg;
            double const *src =
                layers_.data() + static_cast<std::size_t>(idx) * fwd_stride;
            double *dst =
                layers_.data() + static_cast<std::size_t>(idx + 1) * fwd_stride;
            const int sh = convolve_allele(src, dst, fwd_deg, freq_buf_[a],
                                           psi0, psi1, false, all_zero);
            layer_shifts_[idx] = sh;
            full_exp += sh;
            if (all_zero)
            {
                return false;
            }
        }

        double const *P_full =
            layers_.data() + static_cast<std::size_t>(n_obs) * fwd_stride;

        if (compute_base_out)
        {
            double sum = 0.0;
            for (int d = law1.base; d <= top; ++d)
            {
                sum += weights_[d - 1] * factorial_[d] * P_full[d];
            }
            if (sum >= min_linear)
            {
                base_out = std::log(sum) + full_exp * log_two;
            }
            else
            {
                base_out = neg_inf;
                for (int d = law1.base; d <= top; ++d)
                {
                    if (weights_[d - 1] > 0.0 and P_full[d] > 0.0)
                    {
                        base_out = log_add(base_out,
                                           std::log(weights_[d - 1]) +
                                               log_factorial_[d] +
                                               std::log(P_full[d]));
                    }
                }
                if (base_out != neg_inf)
                {
                    base_out += full_exp * log_two;
                }
            }
            log_L0 = base_out;
        }

        const double log_abs =
            (log_eta != neg_inf and log_L0 != neg_inf) ? (log_eta + log_L0)
                                                       : neg_inf;

        // 1. Score all unobserved non-excluded alleles via Horner polynomial
        //    M_{+a} = sum_{j=0}^{deg_b} W_j p_a^j where
        //    W_j = c_{j+1}(r) * sum_{m=j}^{deg_b} adj_top[m] * P_full[m - j].
        const double r = q_neg / (1.0 - q_pos);
        if (r > 0.0)
        {
            fill_bernoulli_cgf(r, deg_b + 1);
            horner_w_.assign(b_len, 0.0);
            horner_abs_w_.assign(b_len, 0.0);
            for (int j = 0; j <= deg_b; ++j)
            {
                double v = 0.0;
                for (int m = j; m <= deg_b; ++m)
                {
                    v += adj_top[m] * P_full[m - j];
                }
                horner_w_[j] = cgf_c_[j + 1] * v;
                horner_abs_w_[j] = cgf_abs_c_[j + 1] * v;
            }
        }

        std::vector<int> failed_unobs;
        for (int a = 0; a < num_alleles; ++a)
        {
            if ((obs_calls[a] & 1) != 0 or
                (exclude_mask != nullptr and exclude_mask[a] != 0))
            {
                continue;
            }
            double log_pres = neg_inf;
            if (r > 0.0)
            {
                const double pa = freq_buf_[a];
                double val = horner_w_[deg_b];
                double abs_val = horner_abs_w_[deg_b];
                for (int j = deg_b - 1; j >= 0; --j)
                {
                    val = val * pa + horner_w_[j];
                    abs_val = abs_val * pa + horner_abs_w_[j];
                }
                if (val >= min_linear and abs_val <= max_power_sum_cond * val)
                {
                    log_pres =
                        std::log(val) + (full_exp + adj_top_exp) * log_two;
                }
                else
                {
                    // Defer nested direct DP scoring until after the scratch-
                    // backed observed-allele pass finishes.
                    failed_unobs.push_back(a);
                    continue;
                }
            }
            const double log_p_term =
                log_pres != neg_inf ? (log_one_minus_eta + log_pres) : neg_inf;
            const double comb = log_add(log_abs, log_p_term);
            row[a] = comb;
        }

        // 2. Score the tiny set of observed non-excluded alleles via exact
        //    backward prefix/suffix over only the |O| observed layers.
        if (n_obs > 0)
        {
            adj_cur_.assign(adj_top, adj_top + b_len);
            adj_prev_.assign(b_len, 0.0);
            bool adj_zero = false;
            int adj_exp =
                adj_top_exp + rescale_if_needed(adj_cur_.data(), b_len, adj_zero);
            int prefix_exp = full_exp;

            for (int idx = n_obs - 1; idx >= 0; --idx)
            {
                const int a = non_founder_alleles_[idx];
                const double psi0 = q_pos;
                const double psi1 = 1.0 - q_neg;
                const double pa = freq_buf_[a];
                prefix_exp -= layer_shifts_[idx];
                double const *L_a =
                    layers_.data() + static_cast<std::size_t>(idx) * fwd_stride;

                double val = 0.0;
                if (!adj_zero and psi1 > 0.0)
                {
                    double e_k = psi1;
                    for (int k = 0; k <= deg_b; ++k)
                    {
                        if (e_k == 0.0)
                        {
                            break;
                        }
                        double dot = 0.0;
                        for (int m = k; m <= deg_b; ++m)
                        {
                            dot += adj_cur_[m] * L_a[m - k];
                        }
                        val += e_k * dot;
                        if (k < deg_b)
                        {
                            e_k *= pa * reciprocal_[k + 1];
                        }
                    }
                }
                const double log_pres =
                    val > 0.0 ? (std::log(val) + (adj_exp + prefix_exp) * log_two)
                              : neg_inf;
                const double log_p_term =
                    log_pres != neg_inf ? (log_one_minus_eta + log_pres) : neg_inf;
                const double comb = log_add(log_abs, log_p_term);
                row[a] = comb;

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
        if (!failed_unobs.empty())
        {
            std::vector<int> ext_fallback(founders);
            ext_fallback.push_back(-1);
            for (const int a : failed_unobs)
            {
                ext_fallback.back() = a;
                row[a] = log_likelihood(obs_calls, frequencies, q_pos, q_neg,
                                        law_over_strains, ext_fallback,
                                        mismatch_rate);
            }
        }
        return true;
    };

    if (f0 == 0)
    {
        if (!same_law)
        {
            direct_fallback();
            return;
        }
        fill_weights(law1);
        target_w_buf_.assign(b_len, 0.0);
        for (int m = 0; m <= deg_b; ++m)
        {
            const int d = m + 1;
            if (d >= law1.base)
            {
                target_w_buf_[m] = weights_[d - 1] * factorial_[m];
            }
        }
        if (score_non_excluded_power_sum(nullptr, target_w_buf_.data(), 0,
                                         neg_inf, true, base))
        {
            return;
        }

        // Exact positive-term prefix/suffix fallback over all A alleles.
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
            for (int d = law1.base; d <= top; ++d)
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
                for (int d = law1.base; d <= top; ++d)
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
            direct_fallback();
            return;
        }

        adj_cur_.assign(target_w_buf_.begin(), target_w_buf_.end());
        adj_prev_.assign(b_len, 0.0);
        bool adj_zero = false;
        int adj_exp = rescale_if_needed(adj_cur_.data(), b_len, adj_zero);
        int prefix_exp = exp_total;

        for (int a = num_alleles - 1; a >= 0; --a)
        {
            const bool obs_pos = (obs_calls[a] & 1) != 0;
            const double psi0 = obs_pos ? q_pos : (1.0 - q_pos);
            const double psi1 = obs_pos ? (1.0 - q_neg) : q_neg;
            const double pa = freq_buf_[a];
            prefix_exp -= layer_shifts_[a];
            double const *L_a =
                layers_.data() + static_cast<std::size_t>(a) * stride;

            double val = 0.0;
            if (!adj_zero and psi1 > 0.0)
            {
                double e_k = psi1;
                for (int k = 0; k <= deg_b; ++k)
                {
                    if (e_k == 0.0)
                    {
                        break;
                    }
                    double dot = 0.0;
                    for (int m = k; m <= deg_b; ++m)
                    {
                        dot += adj_cur_[m] * L_a[m - k];
                    }
                    val += e_k * dot;
                    if (k < deg_b)
                    {
                        e_k *= pa * reciprocal_[k + 1];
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
            row[a] = comb;

            if (a > 0 and !adj_zero)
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
        return;
    }

    // f0 >= 1 existing founders. Keep local copies because the nested
    // log_likelihood calls below reuse EgfMarginal's founder scratch buffers.
    for (int j = 0; j < f0; ++j)
    {
        if (founders[j] < 0)
        {
            direct_fallback();
            return;
        }
    }
    std::vector<unsigned char> local_is_founder(num_alleles, 0);
    std::vector<int> local_uniq_founders;
    local_uniq_founders.reserve(f0);
    for (int j = 0; j < f0; ++j)
    {
        const int a = founders[j];
        if (!local_is_founder[a])
        {
            local_is_founder[a] = 1;
            local_uniq_founders.push_back(a);
        }
    }
    const int u = static_cast<int>(local_uniq_founders.size());
    std::vector<int> local_founder_to_uniq(f0, 0);
    for (int j = 0; j < f0; ++j)
    {
        for (int r = 0; r < u; ++r)
        {
            if (local_uniq_founders[r] == founders[j])
            {
                local_founder_to_uniq[j] = r;
                break;
            }
        }
    }

    base = log_likelihood(obs_calls, frequencies, q_pos, q_neg,
                          law_over_strains, founders, mismatch_rate);
    const double log_L0 =
        same_law ? base
                 : log_likelihood(obs_calls, frequencies, q_pos, q_neg, law1,
                                  founders, mismatch_rate);

    // Evaluate the u <= 4 alleles already in F_uniq directly.
    {
        std::vector<int> ext(founders);
        ext.push_back(-1);
        for (const int a : local_uniq_founders)
        {
            ext.back() = a;
            row[a] = log_likelihood(obs_calls, frequencies, q_pos, q_neg,
                                    law_over_strains, ext, mismatch_rate);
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
        const int a = local_uniq_founders[r];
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
                u_mask |= (1 << local_founder_to_uniq[j]);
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
    // the top of the non-founder chain, under the raised law for f0 + 1 clones.
    fill_weights(law1);
    std::vector<double> adj_top(b_len, 0.0);
    target_w_buf_.assign(b_len, 0.0);
    int adj_top_exp = max_exp;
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
                const int m_lo = std::max(0, law1.base - t - 1);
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
            double const *delta_u =
                tree_polys_.data() + static_cast<std::size_t>(mask) * b_len;
            const double scale_u = std::ldexp(1.0, tree_exps_[mask] - max_exp);
            for (int i = 0; i <= deg_b; ++i)
            {
                double s_val = 0.0;
                for (int m = i; m <= deg_b; ++m)
                {
                    s_val += target_w_buf_[m] * delta_u[m - i];
                }
                adj_top[i] += scale_u * s_val;
            }
        }
    }

    bool adj_top_zero = false;
    adj_top_exp += rescale_if_needed(adj_top.data(), b_len, adj_top_zero);

    double dummy_base = 0.0;
    if (!adj_top_zero and
        score_non_excluded_power_sum(local_is_founder.data(), adj_top.data(),
                                     adj_top_exp, log_L0, false, dummy_base))
    {
        return;
    }

    // Exact positive-term fallback over all non-founder alleles.
    non_founder_alleles_.clear();
    for (int a = 0; a < num_alleles; ++a)
    {
        if (!local_is_founder[a])
        {
            non_founder_alleles_.push_back(a);
        }
    }
    const int n_rem = static_cast<int>(non_founder_alleles_.size());
    if (n_rem == 0)
    {
        return;
    }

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

    adj_cur_.assign(adj_top.begin(), adj_top.end());
    adj_prev_.assign(b_len, 0.0);
    bool adj_zero = adj_top_zero;
    int adj_exp = adj_top_exp;
    int prefix_exp = rem_exp_total;
    for (int idx = n_rem - 1; idx >= 0; --idx)
    {
        const int a = non_founder_alleles_[idx];
        const bool obs_pos = (obs_calls[a] & 1) != 0;
        const double psi0 = obs_pos ? q_pos : (1.0 - q_pos);
        const double psi1 = obs_pos ? (1.0 - q_neg) : q_neg;
        const double pa = freq_buf_[a];
        prefix_exp -= layer_shifts_[idx];
        double const *L_a =
            layers_.data() + static_cast<std::size_t>(idx) * b_len;

        double val = 0.0;
        if (!adj_zero and psi1 > 0.0)
        {
            double e_k = psi1;
            for (int k = 0; k <= deg_b; ++k)
            {
                if (e_k == 0.0)
                {
                    break;
                }
                double dot = 0.0;
                for (int m = k; m <= deg_b; ++m)
                {
                    dot += adj_cur_[m] * L_a[m - k];
                }
                val += e_k * dot;
                if (k < deg_b)
                {
                    e_k *= pa * reciprocal_[k + 1];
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
        row[a] = comb;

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
            adj_cur_[m] =
                std::exp(std::log(target_w[m]) - log_S - adj_exp * log_two);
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

bool EgfMarginal::grad_branch_power_sum(
    std::vector<int> const &obs_calls, double const *frequencies,
    int num_alleles, double q_pos, double q_neg, int deg,
    double const *target_w, unsigned char const *covered_mask,
    double outer_weight, std::vector<double> &grad_p, double &grad_q_pos,
    double &grad_q_neg, double &out_log_s)
{
    const int stride = deg + 1;
    u_poly_buf_.assign(stride, 0.0);
    s_pow_buf_.assign(deg + 1, 0.0);
    int exp_u = 0;
    int n_unobs = 0;
    if (!build_unobserved_poly(obs_calls, frequencies, num_alleles, q_pos,
                               q_neg, deg, covered_mask, u_poly_buf_.data(),
                               exp_u, direct_alleles_, n_unobs,
                               s_pow_buf_.data()))
    {
        return false;
    }

    const int n_dir = static_cast<int>(direct_alleles_.size());
    layers_.assign(static_cast<std::size_t>(n_dir + 1) * stride, 0.0);
    layer_shifts_.assign(n_dir, 0);
    std::copy(u_poly_buf_.begin(), u_poly_buf_.begin() + stride,
              layers_.begin());
    int exp_total = exp_u;
    bool all_zero = false;
    for (int idx = 0; idx < n_dir; ++idx)
    {
        const int a = direct_alleles_[idx];
        const bool obs_pos = (obs_calls[a] & 1) != 0;
        const double psi0 = obs_pos ? q_pos : (1.0 - q_pos);
        const double psi1 = obs_pos ? (1.0 - q_neg) : q_neg;
        const bool cov = covered_mask != nullptr and covered_mask[a] != 0;
        double const *src =
            layers_.data() + static_cast<std::size_t>(idx) * stride;
        double *dst =
            layers_.data() + static_cast<std::size_t>(idx + 1) * stride;
        const int sh = convolve_allele(src, dst, deg, frequencies[a], psi0,
                                       psi1, cov, all_zero);
        layer_shifts_[idx] = sh;
        exp_total += sh;
        if (all_zero)
        {
            out_log_s = neg_inf;
            return true;
        }
    }

    double const *L_top =
        layers_.data() + static_cast<std::size_t>(n_dir) * stride;
    double log_S = neg_inf;
    for (int m = 0; m <= deg; ++m)
    {
        if (target_w[m] > 0.0 and L_top[m] > 0.0)
        {
            log_S = log_add(log_S, std::log(target_w[m]) + std::log(L_top[m]));
        }
    }
    if (log_S == neg_inf)
    {
        out_log_s = neg_inf;
        return true;
    }
    out_log_s = log_S + exp_total * log_two;

    // Initialize adjoint at top layer L_top.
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
            adj_cur_[m] =
                std::exp(std::log(target_w[m]) - log_S - adj_exp * log_two);
        }
    }

    // Backward pass across only the |O| direct (observed / covered) alleles.
    bool adj_zero = false;
    for (int idx = n_dir - 1; idx >= 0; --idx)
    {
        const int a = direct_alleles_[idx];
        const bool obs_pos = (obs_calls[a] & 1) != 0;
        const double psi0 = obs_pos ? q_pos : (1.0 - q_pos);
        const double psi1 = obs_pos ? (1.0 - q_neg) : q_neg;
        const bool cov = covered_mask != nullptr and covered_mask[a] != 0;
        const double c0 = cov ? psi1 : psi0;
        const double pa = frequencies[a];
        const int s_a = layer_shifts_[idx];
        double const *L_a =
            layers_.data() + static_cast<std::size_t>(idx) * stride;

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

        // Propagate adjoint down to layer `idx` (including idx == 0 -> U).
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

    // Propagate adjoint through U(x) = (1 - q_pos)^|N| * exp(sum_{k=1}^deg g_k x^k).
    // Since dU(x)/dg_k = x^k U(x), g_bar[k] = sum_{m=k}^deg adj_U[m] * U[m - k],
    // and exp_u cancels identically between adj_U (2^{exp_u}) and U (2^{-exp_u}).
    const double inv_1m_qp = 1.0 / (1.0 - q_pos);
    const double r = q_neg * inv_1m_qp;
    g_bar_buf_.assign(deg + 1, 0.0);
    if (!adj_zero)
    {
        const double scale_u = std::ldexp(outer_weight, adj_exp);
        double const *U = layers_.data();
        for (int k = 1; k <= deg; ++k)
        {
            double dot = 0.0;
            for (int m = k; m <= deg; ++m)
            {
                dot += adj_cur_[m] * U[m - k];
            }
            g_bar_buf_[k] = scale_u * dot;
        }
    }

    if (r > 0.0)
    {
        fill_bernoulli_cgf(r, deg);
        horner_w_.resize(deg);
        for (int k = 1; k <= deg; ++k)
        {
            horner_w_[k - 1] = g_bar_buf_[k] * cgf_c_[k];
        }
        for (int a = 0; a < num_alleles; ++a)
        {
            const bool is_excluded =
                covered_mask != nullptr and covered_mask[a] != 0;
            if (is_excluded or (obs_calls[a] & 1) != 0)
            {
                continue;
            }
            const double pa = frequencies[a];
            double val = horner_w_[deg - 1];
            for (int j = deg - 2; j >= 0; --j)
            {
                val = val * pa + horner_w_[j];
            }
            grad_p[a] += val;
        }
    }

    fill_bernoulli_cgf_deriv(r, deg);
    double r_bar = 0.0;
    for (int k = 1; k <= deg; ++k)
    {
        r_bar += g_bar_buf_[k] * cgf_d_[k] * s_pow_buf_[k];
    }
    grad_q_neg += r_bar * inv_1m_qp;
    grad_q_pos += (r_bar * r - static_cast<double>(n_unobs) * outer_weight) *
                  inv_1m_qp;
    return true;
}

double EgfMarginal::log_likelihood_and_grad(
    std::vector<int> const &obs_calls, std::vector<double> const &frequencies,
    double q_pos, double q_neg, LineageLaw const &law_over_strains,
    std::vector<int> const &founders, double mismatch_rate,
    std::vector<double> &grad_p, double &grad_q_pos, double &grad_q_neg)
{
    const int num_alleles = static_cast<int>(obs_calls.size());
    const int top = law_over_strains.max_lineages();
    grad_p.assign(num_alleles, 0.0);
    grad_q_pos = 0.0;
    grad_q_neg = 0.0;

    if (founders.empty())
    {
        const LineageLaw &law = law_over_strains;
        fill_weights(law);
        const int stride = top + 1;
        target_w_buf_.assign(stride, 0.0);
        for (int d = law.base; d <= top; ++d)
        {
            if (weights_[d - 1] > 0.0)
            {
                target_w_buf_[d] = weights_[d - 1] * factorial_[d];
            }
        }
        double log_s_ps = neg_inf;
        if (grad_branch_power_sum(obs_calls, frequencies.data(), num_alleles,
                                  q_pos, q_neg, top, target_w_buf_.data(),
                                  nullptr, 1.0, grad_p, grad_q_pos, grad_q_neg,
                                  log_s_ps))
        {
            return log_s_ps;
        }

        // Exact positive-term fallback.
        bool all_zero = false;
        const int exp_total =
            forward_plain(obs_calls, frequencies.data(), num_alleles, q_pos,
                          q_neg, top, true, nullptr, all_zero);
        if (all_zero)
        {
            return neg_inf;
        }
        double const *L_A =
            layers_.data() + static_cast<std::size_t>(num_alleles) * stride;
        double log_S = neg_inf;
        for (int d = law.base; d <= top; ++d)
        {
            if (weights_[d - 1] > 0.0 and L_A[d] > 0.0)
            {
                log_S = log_add(log_S, std::log(weights_[d - 1]) +
                                           log_factorial_[d] +
                                           std::log(L_A[d]));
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
    // over distinct covered sets U <= F_uniq under the raised law.
    const int f = static_cast<int>(founders.size());
    if (f > top)
    {
        return neg_inf;
    }
    const LineageLaw law = law_over_strains.with_clone_strains(f);
    fill_weights(law);
    is_founder_allele_.assign(num_alleles, 0);
    uniq_founders_.clear();
    for (int j = 0; j < f; ++j)
    {
        const int a = founders[j];
        if (a >= 0 and !is_founder_allele_[a])
        {
            is_founder_allele_[a] = 1;
            uniq_founders_.push_back(a);
        }
    }
    const int u = static_cast<int>(uniq_founders_.size());
    founder_to_uniq_.assign(f, -1);
    for (int j = 0; j < f; ++j)
    {
        if (founders[j] < 0)
        {
            continue;
        }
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
        bool possible = true;
        for (int j = 0; j < f; ++j)
        {
            if (s & (1u << j))
            {
                if (founder_to_uniq_[j] < 0)
                {
                    possible = false;
                    break;
                }
                ++t;
                u_mask |= (1 << founder_to_uniq_[j]);
                w *= (1.0 - mismatch_rate);
            }
            else
            {
                w *= mismatch_rate;
            }
        }
        if (possible and w > 0.0 and t <= top)
        {
            subset_weights_[static_cast<std::size_t>(u_mask) * t_stride + t] += w;
        }
    }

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
        double branch_log_s = neg_inf;
        if (!grad_branch_power_sum(obs_calls, frequencies.data(), num_alleles,
                                   q_pos, q_neg, top, target_w_buf_.data(),
                                   covered_buf_.data(), pi_u, grad_p,
                                   grad_q_pos, grad_q_neg, branch_log_s))
        {
            bool all_zero = false;
            forward_plain(obs_calls, frequencies.data(), num_alleles, q_pos,
                          q_neg, top, true, covered_buf_.data(), all_zero);
            backward_grad_pass(obs_calls, frequencies.data(), num_alleles,
                               q_pos, q_neg, top, target_w_buf_.data(),
                               covered_buf_.data(), pi_u, grad_p, grad_q_pos,
                               grad_q_neg);
        }
    }

    return log_L_total;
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
    double q_pos, double q_neg, LineageLaw const &law_over_strains,
    std::vector<int> const &founders, double mismatch_rate,
    std::function<double()> const &next_u01, std::vector<int> &out)
{
    out.clear();
    const int num_alleles = static_cast<int>(obs_calls.size());
    const int top = law_over_strains.max_lineages();
    freq_buf_.resize(num_alleles);
    for (int a = 0; a < num_alleles; ++a)
    {
        freq_buf_[a] = static_cast<double>(frequencies[a]);
    }

    int fresh_m = 0;
    covered_buf_.assign(num_alleles, 0);
    bool have_layers = false;

    if (founders.empty())
    {
        const LineageLaw &law = law_over_strains;
        fill_weights(law);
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
        if (f > top)
        {
            return;
        }
        const LineageLaw law = law_over_strains.with_clone_strains(f);
        fill_weights(law);
        is_founder_allele_.assign(num_alleles, 0);
        uniq_founders_.clear();
        for (int j = 0; j < f; ++j)
        {
            const int a = founders[j];
            if (a >= 0 and !is_founder_allele_[a])
            {
                is_founder_allele_[a] = 1;
                uniq_founders_.push_back(a);
            }
        }
        const int u = static_cast<int>(uniq_founders_.size());
        founder_to_uniq_.assign(f, -1);
        for (int j = 0; j < f; ++j)
        {
            if (founders[j] < 0)
            {
                continue;
            }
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
            bool possible = true;
            for (int j = 0; j < f; ++j)
            {
                if (s & (1u << j))
                {
                    if (founder_to_uniq_[j] < 0)
                    {
                        possible = false;
                        break;
                    }
                    ++t;
                    u_mask |= (1 << founder_to_uniq_[j]);
                    w *= (1.0 - mismatch_rate);
                }
                else
                {
                    w *= mismatch_rate;
                }
            }
            if (possible and w > 0.0 and t <= top)
            {
                subset_weights_[static_cast<std::size_t>(u_mask) * t_stride + t] +=
                    w;
            }
        }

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

void EgfMarginal::power_sum_salt_build(PowerSumSalt &cache,
                                       std::vector<int> const &obs_calls,
                                       std::vector<float> const &frequencies,
                                       double q_pos, double q_neg,
                                       LineageLaw const &law)
{
    cache.valid = false;
    cache.prop_ready = false;

    const int num_alleles = static_cast<int>(obs_calls.size());
    const int deg = law.max_lineages();
    if (force_direct_ or deg < 1 or deg > max_power_sum_deg or
        deg > max_double_factorial_deg)
    {
        return;
    }
    const double one_minus_qp = 1.0 - q_pos;
    if (!(one_minus_qp > 0.0) or q_neg < 0.0)
    {
        return;
    }
    const double r = q_neg / one_minus_qp;
    if (r > max_power_sum_r)
    {
        return;
    }

    cache.obs.resize(num_alleles);
    cache.obs_alleles.clear();
    cache.base_p.resize(num_alleles);
    cache.s_base.assign(deg + 1, 0.0);
    int n_unobs = 0;
    for (int a = 0; a < num_alleles; ++a)
    {
        const double pa = static_cast<double>(frequencies[a]);
        cache.base_p[a] = pa;
        const bool obs_pos = (obs_calls[a] & 1) != 0;
        cache.obs[a] = obs_pos ? 1 : 0;
        if (obs_pos)
        {
            cache.obs_alleles.push_back(a);
        }
        else
        {
            ++n_unobs;
            if (pa > 0.0)
            {
                double pw = pa;
                for (int k = 1; k <= deg; ++k)
                {
                    cache.s_base[k] += pw;
                    pw *= pa;
                }
            }
        }
    }
    if (n_unobs < min_power_sum_unobs)
    {
        return;
    }

    cache.num_alleles = num_alleles;
    cache.degree = deg;
    cache.stride = deg + 1;
    cache.num_unobs = n_unobs;
    cache.scale = 1.0;
    cache.q_pos = q_pos;
    cache.q_neg = q_neg;
    cache.r = r;
    cache.log_unobs_prefactor =
        static_cast<double>(n_unobs) * std::log1p(-q_pos);
    cache.law = law;

    fill_weights(law);
    cache.w_fact.assign(cache.stride, 0.0);
    for (int d = law.base; d <= deg; ++d)
    {
        cache.w_fact[d] = weights_[d - 1] * factorial_[d];
    }

    fill_bernoulli_cgf(r, deg);
    cache.f_c.assign(cgf_c_.begin(), cgf_c_.begin() + cache.stride);
    cache.f_abs_c.assign(cgf_abs_c_.begin(), cgf_abs_c_.begin() + cache.stride);

    // Precompute observed-allele product Q(u) = prod_{b in O} E_b(u; base_p[b]).
    cache.obs_poly.assign(cache.stride, 0.0);
    cache.obs_poly[0] = 1.0;
    cache.obs_exp2 = 0;
    poly_next_.assign(cache.stride, 0.0);
    bool z = false;
    const double psi0_obs = q_pos;
    const double psi1_obs = 1.0 - q_neg;
    for (const int b : cache.obs_alleles)
    {
        cache.obs_exp2 +=
            convolve_allele(cache.obs_poly.data(), poly_next_.data(), deg,
                            cache.base_p[b], psi0_obs, psi1_obs, false, z);
        if (z)
        {
            return;
        }
        std::copy(poly_next_.begin(), poly_next_.begin() + cache.stride,
                  cache.obs_poly.begin());
    }

    cache.prop_s_base.resize(cache.stride);
    cache.prop_obs_poly.resize(cache.stride);
    cache.valid = true;
}

double EgfMarginal::power_sum_salt_eval(PowerSumSalt &cache, int allele,
                                        double new_p_allele, double alpha)
{
    cache.prop_ready = false;
    if (!cache.valid or !(alpha > 0.0))
    {
        return std::numeric_limits<double>::quiet_NaN();
    }
    const double new_scale = cache.scale * alpha;
    if (new_scale < salt_scale_lo or new_scale > salt_scale_hi)
    {
        return std::numeric_limits<double>::quiet_NaN();
    }

    const int deg = cache.degree;
    const int stride = cache.stride;
    const double new_base_p = new_p_allele / new_scale;
    const bool moving_obs = cache.obs[allele] != 0;

    double const *s_use = cache.s_base.data();
    double const *q_use = cache.obs_poly.data();
    int q_exp = cache.obs_exp2;

    if (!moving_obs)
    {
        // O(deg) power-sum update for an unobserved allele, with automatic
        // direct recomputation if old_base_p^k dominates s_base[k].
        const double old_bp = cache.base_p[allele];
        double old_pw = old_bp;
        double new_pw = new_base_p;
        int recompute_from = deg + 1;
        cache.prop_s_base[0] = 0.0;
        for (int k = 1; k <= deg; ++k)
        {
            if (old_pw > max_salt_sub_ratio * cache.s_base[k])
            {
                recompute_from = k;
                break;
            }
            cache.prop_s_base[k] = (cache.s_base[k] - old_pw) + new_pw;
            old_pw *= old_bp;
            new_pw *= new_base_p;
        }
        if (recompute_from <= deg)
        {
            std::fill(cache.prop_s_base.begin() + recompute_from,
                      cache.prop_s_base.end(), 0.0);
            for (int a = 0; a < cache.num_alleles; ++a)
            {
                if (cache.obs[a] != 0)
                {
                    continue;
                }
                const double bp = (a == allele) ? new_base_p : cache.base_p[a];
                if (bp == 0.0)
                {
                    continue;
                }
                double pw = std::pow(bp, recompute_from);
                for (int k = recompute_from; k <= deg; ++k)
                {
                    cache.prop_s_base[k] += pw;
                    pw *= bp;
                }
            }
        }
        s_use = cache.prop_s_base.data();
        cache.prop_obs_dirty = false;
    }
    else
    {
        // Only the tiny observed set O needs re-convolution (~1-4 alleles).
        std::fill(cache.prop_obs_poly.begin(), cache.prop_obs_poly.end(), 0.0);
        cache.prop_obs_poly[0] = 1.0;
        cache.prop_obs_exp2 = 0;
        poly_next_.assign(stride, 0.0);
        bool z = false;
        const double psi0_obs = cache.q_pos;
        const double psi1_obs = 1.0 - cache.q_neg;
        for (const int b : cache.obs_alleles)
        {
            const double bp = (b == allele) ? new_base_p : cache.base_p[b];
            cache.prop_obs_exp2 +=
                convolve_allele(cache.prop_obs_poly.data(), poly_next_.data(),
                                deg, bp, psi0_obs, psi1_obs, false, z);
            if (z)
            {
                return std::numeric_limits<double>::quiet_NaN();
            }
            std::copy(poly_next_.begin(), poly_next_.begin() + stride,
                      cache.prop_obs_poly.begin());
        }
        q_use = cache.prop_obs_poly.data();
        q_exp = cache.prop_obs_exp2;
        cache.prop_obs_dirty = true;
    }

    // Evaluate U(x) = exp(sum_{k=1}^deg (c_k / k) * (new_scale^k * s_use[k]) x^k)
    // and Q_x(x) = Q(new_scale * x) simultaneously.
    u_poly_buf_.resize(stride);
    q_scaled_buf_.resize(stride);
    q_scaled_buf_[0] = q_use[0];
    if (cache.r == 0.0)
    {
        u_poly_buf_[0] = 1.0;
        std::fill(u_poly_buf_.begin() + 1, u_poly_buf_.end(), 0.0);
        double pow_s = new_scale;
        for (int k = 1; k <= deg; ++k)
        {
            q_scaled_buf_[k] = q_use[k] * pow_s;
            pow_s *= new_scale;
        }
    }
    else
    {
        h_buf_.resize(stride);
        abs_h_buf_.resize(stride);
        double pow_s = new_scale;
        for (int k = 1; k <= deg; ++k)
        {
            const double sk = s_use[k] * pow_s;
            h_buf_[k] = cache.f_c[k] * sk;
            abs_h_buf_[k] = cache.f_abs_c[k] * sk;
            q_scaled_buf_[k] = q_use[k] * pow_s;
            pow_s *= new_scale;
        }
        double abs_u[max_power_sum_deg + 1];
        u_poly_buf_[0] = 1.0;
        abs_u[0] = 1.0;
        const bool has_mass = s_use[1] > 0.0;
        for (int m = 1; m <= deg; ++m)
        {
            double sum = 0.0;
            double abs_sum = 0.0;
            for (int k = 1; k <= m; ++k)
            {
                sum += h_buf_[k] * u_poly_buf_[m - k];
                abs_sum += abs_h_buf_[k] * abs_u[m - k];
            }
            const double u_m = sum * reciprocal_[m];
            const double abs_u_m = abs_sum * reciprocal_[m];
            if (has_mass)
            {
                if (!(u_m > 0.0) or abs_u_m > max_power_sum_cond * u_m)
                {
                    return std::numeric_limits<double>::quiet_NaN();
                }
            }
            else if (u_m < 0.0)
            {
                return std::numeric_limits<double>::quiet_NaN();
            }
            u_poly_buf_[m] = u_m;
            abs_u[m] = abs_u_m;
        }
    }

    // Weighted convolution sum_{d=base}^{deg} w_fact[d] * [x^d](U * Q_x).
    double total = 0.0;
    for (int d = cache.law.base; d <= deg; ++d)
    {
        const double wf = cache.w_fact[d];
        if (wf == 0.0)
        {
            continue;
        }
        double pd = 0.0;
        for (int j = 0; j <= d; ++j)
        {
            pd += u_poly_buf_[d - j] * q_scaled_buf_[j];
        }
        total += wf * pd;
    }

    if (!(total >= min_linear))
    {
        return std::numeric_limits<double>::quiet_NaN();
    }

    cache.prop_allele = allele;
    cache.prop_new_base_p = new_base_p;
    cache.prop_scale = new_scale;
    cache.prop_ready = true;
    return std::log(total) + cache.log_unobs_prefactor + q_exp * log_two;
}

void EgfMarginal::power_sum_salt_commit(PowerSumSalt &cache)
{
    if (!cache.prop_ready)
    {
        return;
    }
    cache.base_p[cache.prop_allele] = cache.prop_new_base_p;
    cache.scale = cache.prop_scale;
    if (!cache.prop_obs_dirty)
    {
        cache.s_base.swap(cache.prop_s_base);
    }
    else
    {
        cache.obs_poly.swap(cache.prop_obs_poly);
        cache.obs_exp2 = cache.prop_obs_exp2;
    }
    cache.prop_ready = false;
}
