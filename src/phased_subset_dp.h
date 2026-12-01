#ifndef MOIRE_PHASED_SUBSET_DP_H
#define MOIRE_PHASED_SUBSET_DP_H

#include "math_fast.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <vector>

#if defined(_MSC_VER)
#include <intrin.h>
#endif

namespace moire {
namespace phased {

// 0.5 * log(2 * pi) for Stirling / Gaussian normalizers.
inline constexpr double kHalfLog2Pi = math_fast::half_log_2pi;
inline constexpr double kNegInf = -std::numeric_limits<double>::infinity();

// exp(-45.0) ~= 2.86e-20 << machine epsilon; pruning smaller log-sum-exp terms
// preserves full IEEE-754 double precision.
inline constexpr double kDpExpCutoff = -45.0;

// Strains with expected template count lambda > 45 have Poisson dropout
// probability exp(-45) < 2.9e-20 and are treated as mandatory survivors.
inline constexpr double kDropoutPruneLambda = 45.0;

// Positive floor preventing log(0) or division by zero in edge evaluations.
inline constexpr double kMinPosFloor = 1e-30;

// Maximum supported COI per observation mode:
// - Classical / urn-relatedness subset DP runs in O(J * 3^m); m <= 12 keeps
//   2^m = 4,096 and 3^m = 531,441 tractable on a single sample.
// - Template-scale dropout sums over 2^m - 1 survivor masks, each running an
//   O(J * 3^|S|) DP (total O(J * 4^m)); m <= 8 keeps 4^m = 65,536 tractable.
inline constexpr int kMaxPhasedCoiClassic = 12;
inline constexpr int kMaxPhasedCoiDropout = 8;

// Maximum unconstrained parameter dimension: (m - 1) ILR coords + up to 4
// scalar nuisances (eps, log_read_disp, log_template_scale, u_r), plus pad.
inline constexpr int kMaxPhasedParamDim = kMaxPhasedCoiClassic + 4;

inline int max_supported_coi(bool dropout_enabled) noexcept {
    return dropout_enabled ? kMaxPhasedCoiDropout : kMaxPhasedCoiClassic;
}

// Portable C++17 bit operations (no C++20 <bit> dependency).
inline int popcount_u32(uint32_t x) noexcept {
#if defined(__GNUC__) || defined(__clang__)
    return __builtin_popcount(x);
#elif defined(_MSC_VER)
    return static_cast<int>(__popcnt(x));
#else
    x = x - ((x >> 1) & 0x55555555u);
    x = (x & 0x33333333u) + ((x >> 2) & 0x33333333u);
    return static_cast<int>((((x + (x >> 4)) & 0x0F0F0F0Fu) * 0x01010101u) >> 24);
#endif
}

inline int ctz_u32(uint32_t x) noexcept {
#if defined(__GNUC__) || defined(__clang__)
    return __builtin_ctz(x);
#elif defined(_MSC_VER)
    unsigned long idx = 0;
    _BitScanForward(&idx, x);
    return static_cast<int>(idx);
#else
    int n = 0;
    while ((x & 1u) == 0u) {
        x >>= 1;
        ++n;
    }
    return n;
#endif
}

// Compute val = lgamma(c + alpha) - lgamma(alpha) and
// deriv = digamma(c + alpha) - digamma(alpha) for integer c >= 1 and alpha > 0.
// Small counts with moderate alpha use a direct product to avoid lgamma overhead;
// small counts with very large alpha sum logs directly to avoid overflow and
// lgamma subtraction cancellation; larger counts with alpha >= 7 use
// cancellation-free Stirling residuals from math_fast.h.
inline void rising_lgamma_digamma(int c, double alpha, double& val, double& deriv) noexcept {
    constexpr int kDirectCountCutoff = 14;
    // (1e12)^14 = 1e168 << DBL_MAX (~1.8e308), so direct product never overflows.
    constexpr double kDirectProdAlphaCap = 1e12;
    if (c <= kDirectCountCutoff) {
        if (alpha < kDirectProdAlphaCap) {
            double prod = alpha;
            double d = 1.0 / alpha;
            for (int j = 1; j < c; ++j) {
                const double aj = alpha + static_cast<double>(j);
                prod *= aj;
                d += 1.0 / aj;
            }
            val = std::log(prod);
            deriv = d;
        } else {
            double acc_v = 0.0;
            double acc_d = 0.0;
            for (int j = 0; j < c; ++j) {
                const double aj = alpha + static_cast<double>(j);
                acc_v += std::log(aj);
                acc_d += 1.0 / aj;
            }
            val = acc_v;
            deriv = acc_d;
        }
        return;
    }
    const double cd = static_cast<double>(c);
    const double ac = alpha + cd;
    if (alpha >= math_fast::stirling_threshold) {
        double r1 = 0.0, d1 = 0.0, r0 = 0.0, d0 = 0.0;
        math_fast::stirling_residuals_pos(ac, r1, d1);
        math_fast::stirling_residuals_pos(alpha, r0, d0);
        const double log_ratio = math_fast::log_ratio_stable(ac, alpha);
        const double log_ratio_m_rel = math_fast::log_ratio_minus_rel(ac, alpha);
        val = cd * std::log(ac) + alpha * log_ratio_m_rel - 0.5 * log_ratio + (r1 - r0);
        deriv = log_ratio + (d1 - d0);
    } else {
        double lg1 = 0.0, dg1 = 0.0, lg0 = 0.0, dg0 = 0.0;
        math_fast::lgamma_digamma_pos(ac, lg1, dg1);
        math_fast::lgamma_digamma_pos(alpha, lg0, dg0);
        val = lg1 - lg0;
        deriv = dg1 - dg0;
    }
}

inline double rising_lgamma_only(int c, double alpha) noexcept {
    constexpr int kDirectCountCutoff = 14;
    constexpr double kDirectProdAlphaCap = 1e12;
    if (c <= kDirectCountCutoff) {
        if (alpha < kDirectProdAlphaCap) {
            double prod = alpha;
            for (int j = 1; j < c; ++j) {
                prod *= (alpha + static_cast<double>(j));
            }
            return std::log(prod);
        }
        double acc_v = 0.0;
        for (int j = 0; j < c; ++j) {
            acc_v += std::log(alpha + static_cast<double>(j));
        }
        return acc_v;
    }
    const double cd = static_cast<double>(c);
    const double ac = alpha + cd;
    if (alpha >= math_fast::stirling_threshold) {
        double r1 = 0.0, d1 = 0.0, r0 = 0.0, d0 = 0.0;
        math_fast::stirling_residuals_pos(ac, r1, d1);
        math_fast::stirling_residuals_pos(alpha, r0, d0);
        const double log_ratio = math_fast::log_ratio_stable(ac, alpha);
        const double log_ratio_m_rel = math_fast::log_ratio_minus_rel(ac, alpha);
        return cd * std::log(ac) + alpha * log_ratio_m_rel - 0.5 * log_ratio + (r1 - r0);
    }
    return math_fast::fast_lgamma_pos(ac) - math_fast::fast_lgamma_pos(alpha);
}

inline double dp_log_add_exp(double a, double b) noexcept {
    if (a == kNegInf) return b;
    if (b == kNegInf) return a;
    if (a < b) std::swap(a, b);
    const double diff = b - a;
    if (diff <= kDpExpCutoff) return a;
    return a + std::log1p(std::exp(diff));
}

// Stable zero-truncated Poisson (ZTP) survival statistics for expected template
// count lambda > 0:
//   log_surv   = log(1 - exp(-lambda))
//   d_log_surv = d/d(lambda) log(1 - exp(-lambda)) = exp(-lambda) / (1 - exp(-lambda))
//   w_ztp      = lambda / (1 - exp(-lambda))
//   dw_ztp     = d/d(lambda) [lambda / (1 - exp(-lambda))]
inline void dropout_slot_stats(
    double lambda,
    double& log_surv,
    double& d_log_surv,
    double& w_ztp,
    double& dw_ztp
) noexcept {
    constexpr double kSmallLambdaTaylor = 1e-3;
    constexpr double kLargeLambdaAsymp = 40.0;
    constexpr double kLog2 = 0.6931471805599453;
    const double lam = std::max(lambda, kMinPosFloor);
    if (lam < kSmallLambdaTaylor) {
        const double l2 = lam * lam;
        const double l3 = l2 * lam;
        const double l4 = l2 * l2;
        log_surv = std::log(lam) - 0.5 * lam + l2 / 24.0 - l4 / 2880.0;
        d_log_surv = (1.0 / lam) - 0.5 + lam / 12.0 - l3 / 720.0;
        w_ztp = 1.0 + 0.5 * lam + l2 / 12.0 - l4 / 720.0;
        dw_ztp = 0.5 + lam / 6.0 - l3 / 180.0;
    } else if (lam > kLargeLambdaAsymp) {
        const double e = std::exp(-lam);
        log_surv = -e;
        d_log_surv = e;
        w_ztp = lam;
        dw_ztp = 1.0;
    } else {
        const double e = std::exp(-lam);
        const double omd = -std::expm1(-lam);
        log_surv = (lam > kLog2) ? std::log1p(-e) : std::log(omd);
        d_log_surv = e / omd;
        w_ztp = lam / omd;
        dw_ztp = (omd - lam * e) / (omd * omd);
    }
}

// Build normalized allele prior h_out[0..num_alleles-1] and explicit outside-catalogue mass.
// When allele_freqs is null, assigns uniform 1 / panel_alleles to each catalogue allele.
inline void build_panel_allele_prior(
    int num_alleles,
    double panel_alleles,
    const double* allele_freqs,
    std::vector<double>& h_out,
    double& h_outside_out
) {
    constexpr double kAfSumTol = 1e-12;
    h_out.resize(num_alleles);
    if (allele_freqs == nullptr) {
        const double inv_m = 1.0 / panel_alleles;
        std::fill(h_out.begin(), h_out.end(), inv_m);
        h_outside_out = std::max(0.0, (panel_alleles - static_cast<double>(num_alleles)) * inv_m);
    } else {
        double s = 0.0;
        for (int a = 0; a < num_alleles; ++a) {
            const double h = std::max(allele_freqs[a], 0.0);
            h_out[a] = h;
            s += h;
        }
        if (s > 1.0 + kAfSumTol) {
            const double inv_s = 1.0 / s;
            for (int a = 0; a < num_alleles; ++a) h_out[a] *= inv_s;
            h_outside_out = 0.0;
        } else {
            h_outside_out = std::max(0.0, 1.0 - s);
        }
    }
}

// ===========================================================================
// 1. Classical Single-Sample Exact Allele-Subset DP: O(J_l * 3^m)
// ===========================================================================

struct SampleEmissionTable {
    int num_alleles = 0;
    int coi = 0;
    int num_pos = 0;
    uint32_t n_sub = 0;
    double read_disp = 0.0;
    double eps = 0.0;
    double one_m_eps = 1.0;
    double inv_m = 0.0;
    double eps_over_m = 0.0;
    double p_sum = 0.0;
    double sum_a_base = 0.0;
    double d_sum_a = 0.0;
    double const_base = 0.0;
    double sum_f0 = 0.0;

    std::vector<int> pos_alleles;
    std::vector<int> pos_counts;
    std::vector<int> allele_to_pos;
    std::vector<double> y_sub;      // (n_sub,)
    std::vector<double> f0_val;     // (num_pos,)
    std::vector<double> f0_der;     // (num_pos,)
    std::vector<double> tab_delta;  // (num_pos * n_sub,)
    std::vector<double> tab_der;    // (num_pos * n_sub,) when want_grad

    void build(
        const int32_t* crow,
        int total,
        int num_alleles_in,
        double panel_alleles_in,
        int coi_in,
        const double* p,
        double read_disp_in,
        double eps_in,
        double eps_stab,
        bool want_grad
    ) {
        num_alleles = num_alleles_in;
        coi = coi_in;
        read_disp = read_disp_in;
        eps = eps_in;
        one_m_eps = 1.0 - eps;
        const double m_eff = std::max(panel_alleles_in, static_cast<double>(std::max(num_alleles_in, 1)));
        inv_m = 1.0 / m_eff;
        eps_over_m = eps * inv_m;
        const double pad_eps = m_eff * eps_stab;

        pos_alleles.clear();
        pos_counts.clear();
        allele_to_pos.assign(num_alleles, -1);
        double sum_lg_c = 0.0;
        for (int a = 0; a < num_alleles; ++a) {
            if (crow[a] > 0) {
                allele_to_pos[a] = static_cast<int>(pos_alleles.size());
                pos_alleles.push_back(a);
                pos_counts.push_back(crow[a]);
                sum_lg_c += math_fast::fast_lgamma_pos(static_cast<double>(crow[a]) + 1.0);
            }
        }
        num_pos = static_cast<int>(pos_alleles.size());

        p_sum = 0.0;
        for (int k = 0; k < coi; ++k) p_sum += p[k];
        sum_a_base = one_m_eps * p_sum + eps;
        const double sum_a = read_disp * sum_a_base + pad_eps;
        double rise_v = 0.0, rise_d = 0.0;
        if (total > 0) {
            rising_lgamma_digamma(total, sum_a, rise_v, rise_d);
        }
        d_sum_a = -rise_d;
        const_base = math_fast::fast_lgamma_pos(static_cast<double>(total) + 1.0)
                     - sum_lg_c - rise_v;

        n_sub = uint32_t{1} << coi;
        y_sub.assign(n_sub, 0.0);
        for (uint32_t s = 1; s < n_sub; ++s) {
            const int lsb = ctz_u32(s);
            y_sub[s] = y_sub[s & (s - 1u)] + p[lsb];
        }

        const double alpha0 = read_disp * eps_over_m + eps_stab;
        f0_val.assign(num_pos, 0.0);
        f0_der.assign(num_pos, 0.0);
        sum_f0 = 0.0;
        for (int j = 0; j < num_pos; ++j) {
            rising_lgamma_digamma(pos_counts[j], alpha0, f0_val[j], f0_der[j]);
            sum_f0 += f0_val[j];
        }

        tab_delta.assign(static_cast<size_t>(num_pos) * n_sub, 0.0);
        if (want_grad) tab_der.assign(static_cast<size_t>(num_pos) * n_sub, 0.0);
        for (int j = 0; j < num_pos; ++j) {
            if (want_grad) tab_der[static_cast<size_t>(j) * n_sub + 0] = f0_der[j];
            for (uint32_t s = 1; s < n_sub; ++s) {
                const double conc = read_disp * (one_m_eps * y_sub[s] + eps_over_m) + eps_stab;
                if (want_grad) {
                    double v = 0.0, d = 0.0;
                    rising_lgamma_digamma(pos_counts[j], conc, v, d);
                    tab_delta[static_cast<size_t>(j) * n_sub + s] = v - f0_val[j];
                    tab_der[static_cast<size_t>(j) * n_sub + s] = d;
                } else {
                    const double v = rising_lgamma_only(pos_counts[j], conc);
                    tab_delta[static_cast<size_t>(j) * n_sub + s] = v - f0_val[j];
                }
            }
        }
    }

    void accumulate_grads(
        const std::vector<double>& w_table,
        double* grad_p,
        double* grad_read_disp,
        double* grad_eps
    ) const noexcept {
        double gk = d_sum_a * sum_a_base;
        double ge = d_sum_a * read_disp * (1.0 - p_sum);
        if (grad_p != nullptr) {
            const double base_gp = d_sum_a * read_disp * one_m_eps;
            for (int k = 0; k < coi; ++k) grad_p[k] += base_gp;
        }
        for (int j = 0; j < num_pos; ++j) {
            const size_t row_off = static_cast<size_t>(j) * n_sub;
            for (uint32_t mask = 0; mask < n_sub; ++mask) {
                const double w = w_table[row_off + mask];
                if (w == 0.0) continue;
                const double d_conc = w * tab_der[row_off + mask];
                const double ys = y_sub[mask];
                gk += d_conc * (one_m_eps * ys + eps_over_m);
                ge += d_conc * read_disp * (inv_m - ys);
                if (grad_p != nullptr && mask != 0u) {
                    const double gp_inc = d_conc * read_disp * one_m_eps;
                    uint32_t bits = mask;
                    while (bits != 0u) {
                        const int k = ctz_u32(bits);
                        grad_p[k] += gp_inc;
                        bits &= (bits - 1u);
                    }
                }
            }
        }
        if (grad_read_disp != nullptr) *grad_read_disp += gk;
        if (grad_eps != nullptr) *grad_eps += ge;
    }
};

// ===========================================================================
// 2. Template-Scale Allelic-Dropout Single-Sample Pruned Subset DP
// ===========================================================================

struct DropoutSampleCtx {
    int num_alleles = 0;
    int coi = 0;
    int num_pos = 0;
    int total = 0;
    double m_eff = 1.0;
    double inv_m = 1.0;
    double read_disp = 1.0;
    double eps = 0.0;
    double one_m_eps = 1.0;
    double eps_over_m = 0.0;
    double eps_stab = 1e-12;
    double template_scale = 1.0;
    double efficiency = 1.0;
    double const_multinom = 0.0;

    std::vector<int> pos_alleles;
    std::vector<int> pos_counts;
    std::vector<int> allele_to_pos;

    double lam[kMaxPhasedCoiClassic]{};
    double ls[kMaxPhasedCoiClassic]{};
    double dls[kMaxPhasedCoiClassic]{};
    double w_ztp[kMaxPhasedCoiClassic]{};
    double dw_ztp[kMaxPhasedCoiClassic]{};

    uint32_t mandatory_mask = 0;
    std::vector<uint32_t> surv_masks;
    std::vector<double> w_sub;
    std::vector<double> log_cap_s;
    std::vector<double> keff_s;
    std::vector<double> inv_w_s;
    std::vector<double> d_sum_a_s;
    std::vector<double> base_ll_s;
    std::vector<double> f0_val_s;
    std::vector<double> f0_der_s;

    void build(
        const int32_t* crow,
        int tot,
        int num_alleles_in,
        double panel_alleles_in,
        int coi_in,
        const double* p,
        double read_disp_in,
        double eps_in,
        double eps_stab_in,
        double template_scale_in,
        double efficiency_in,
        double prune_lam,
        bool want_grad
    ) {
        num_alleles = num_alleles_in;
        coi = coi_in;
        total = tot;
        m_eff = std::max(panel_alleles_in, static_cast<double>(std::max(num_alleles_in, 1)));
        inv_m = 1.0 / m_eff;
        read_disp = read_disp_in;
        eps = eps_in;
        one_m_eps = 1.0 - eps;
        eps_over_m = eps * inv_m;
        eps_stab = eps_stab_in;
        template_scale = std::max(template_scale_in, kMinPosFloor);
        efficiency = std::max(efficiency_in, kMinPosFloor);

        pos_alleles.clear();
        pos_counts.clear();
        allele_to_pos.assign(num_alleles, -1);
        double sum_lg_c = 0.0;
        for (int a = 0; a < num_alleles; ++a) {
            if (crow[a] > 0) {
                allele_to_pos[a] = static_cast<int>(pos_alleles.size());
                pos_alleles.push_back(a);
                pos_counts.push_back(crow[a]);
                sum_lg_c += math_fast::fast_lgamma_pos(static_cast<double>(crow[a]) + 1.0);
            }
        }
        num_pos = static_cast<int>(pos_alleles.size());
        const_multinom = (tot > 0)
            ? (math_fast::fast_lgamma_pos(static_cast<double>(tot) + 1.0) - sum_lg_c)
            : 0.0;

        mandatory_mask = 0;
        for (int k = 0; k < coi; ++k) {
            const double lk = template_scale * efficiency * std::max(p[k], kMinPosFloor);
            lam[k] = lk;
            dropout_slot_stats(lk, ls[k], dls[k], w_ztp[k], dw_ztp[k]);
            if (lk > prune_lam) mandatory_mask |= (uint32_t{1} << k);
        }

        const uint32_t n_sub = uint32_t{1} << coi;
        w_sub.assign(n_sub, 0.0);
        for (uint32_t mask = 1; mask < n_sub; ++mask) {
            const int lsb = ctz_u32(mask);
            w_sub[mask] = w_sub[mask & (mask - 1u)] + w_ztp[lsb];
        }

        surv_masks.clear();
        const uint32_t free_bits = (n_sub - 1u) ^ mandatory_mask;
        for (uint32_t sub = free_bits; ; sub = (sub - 1u) & free_bits) {
            const uint32_t sm = mandatory_mask | sub;
            if (sm != 0u) surv_masks.push_back(sm);
            if (sub == 0u) break;
        }
        std::sort(surv_masks.begin(), surv_masks.end());

        const int n_surv = static_cast<int>(surv_masks.size());
        log_cap_s.resize(n_surv);
        keff_s.resize(n_surv);
        inv_w_s.resize(n_surv);
        d_sum_a_s.resize(n_surv);
        base_ll_s.resize(n_surv);
        f0_val_s.resize(static_cast<size_t>(n_surv) * num_pos);
        if (want_grad) f0_der_s.resize(static_cast<size_t>(n_surv) * num_pos);

        const double mi_eps_stab = m_eff * eps_stab;
        for (int sid = 0; sid < n_surv; ++sid) {
            const uint32_t sm = surv_masks[sid];
            double lc = 0.0;
            for (int k = 0; k < coi; ++k) {
                if ((sm >> k) & 1u) lc += ls[k];
                else lc -= lam[k];
            }
            log_cap_s[sid] = lc;
            const double ws = w_sub[sm];
            inv_w_s[sid] = 1.0 / ws;
            // Overflow-safe computation of read_disp * ws / (read_disp + ws + 1).
            const double ke = (ws >= read_disp)
                ? (read_disp / (1.0 + (read_disp + 1.0) / ws))
                : (ws / (1.0 + (ws + 1.0) / read_disp));
            keff_s[sid] = ke;

            const double sum_a = ke + mi_eps_stab;
            double rise_v = 0.0, rise_d = 0.0;
            if (tot > 0) {
                rising_lgamma_digamma(tot, sum_a, rise_v, rise_d);
            }
            d_sum_a_s[sid] = -rise_d;

            const double alpha0 = ke * eps_over_m + eps_stab;
            double sum_f0 = 0.0;
            for (int j = 0; j < num_pos; ++j) {
                double v0 = 0.0, d0 = 0.0;
                if (want_grad) {
                    rising_lgamma_digamma(pos_counts[j], alpha0, v0, d0);
                    f0_der_s[static_cast<size_t>(sid) * num_pos + j] = d0;
                } else {
                    v0 = rising_lgamma_only(pos_counts[j], alpha0);
                }
                f0_val_s[static_cast<size_t>(sid) * num_pos + j] = v0;
                sum_f0 += v0;
            }
            base_ll_s[sid] = const_multinom - rise_v + sum_f0 + lc;
        }
    }

    void build_surv_delta_table(
        int sid,
        const std::vector<uint32_t>& compact_to_full,
        bool want_grad,
        std::vector<double>& tab_delta,
        std::vector<double>& tab_der
    ) const {
        const size_t n_csub = compact_to_full.size();
        const double ke = keff_s[sid];
        const double inv_w = inv_w_s[sid];
        tab_delta.assign(static_cast<size_t>(num_pos) * n_csub, 0.0);
        if (want_grad) tab_der.assign(static_cast<size_t>(num_pos) * n_csub, 0.0);

        for (int j = 0; j < num_pos; ++j) {
            const double f0v = f0_val_s[static_cast<size_t>(sid) * num_pos + j];
            if (want_grad) {
                tab_der[static_cast<size_t>(j) * n_csub + 0] = f0_der_s[static_cast<size_t>(sid) * num_pos + j];
            }
            for (size_t cm = 1; cm < n_csub; ++cm) {
                const double yt = w_sub[compact_to_full[cm]] * inv_w;
                const double conc = ke * (one_m_eps * yt + eps_over_m) + eps_stab;
                if (want_grad) {
                    double v = 0.0, d = 0.0;
                    rising_lgamma_digamma(pos_counts[j], conc, v, d);
                    tab_delta[static_cast<size_t>(j) * n_csub + cm] = v - f0v;
                    tab_der[static_cast<size_t>(j) * n_csub + cm] = d;
                } else {
                    tab_delta[static_cast<size_t>(j) * n_csub + cm] = rising_lgamma_only(pos_counts[j], conc) - f0v;
                }
            }
        }
    }

    void accumulate_surv_grads(
        int sid,
        double pi_s,
        const std::vector<uint32_t>& compact_to_full,
        const std::vector<double>& tab_der,
        const std::vector<double>& w_csub,
        double* acc_surv,
        double* acc_gw,
        double& g_read_disp,
        double& g_eps
    ) const noexcept {
        if (pi_s == 0.0) return;
        const size_t n_csub = compact_to_full.size();
        const uint32_t sm = surv_masks[sid];
        const double ke = keff_s[sid];
        const double inv_w = inv_w_s[sid];
        const double ws = w_sub[sm];

        double g_keff_s = pi_s * d_sum_a_s[sid];
        double g_w_s = 0.0;

        for (int j = 0; j < num_pos; ++j) {
            const size_t row = static_cast<size_t>(j) * n_csub;
            for (size_t cm = 0; cm < n_csub; ++cm) {
                const double w = w_csub[row + cm];
                if (w == 0.0) continue;
                const uint32_t fmask = compact_to_full[cm];
                const double yt = w_sub[fmask] * inv_w;
                const double ym = one_m_eps * yt + eps_over_m;
                const double d_alpha = w * tab_der[row + cm];
                g_keff_s += d_alpha * ym;
                g_eps += d_alpha * ke * (inv_m - yt);
                if (fmask != 0u) {
                    const double d_yt = d_alpha * ke * one_m_eps;
                    const double add_w = d_yt * inv_w;
                    uint32_t bits = fmask;
                    while (bits != 0u) {
                        const int k = ctz_u32(bits);
                        acc_gw[k] += add_w;
                        bits &= (bits - 1u);
                    }
                    g_w_s -= d_yt * yt * inv_w;
                }
            }
        }

        // Overflow-safe partial derivatives of keff = read_disp * ws / (read_disp + ws + 1).
        const double ds = read_disp + ws + 1.0;
        const double r_w = ws / ds;
        const double r_k = read_disp / ds;
        g_read_disp += g_keff_s * (r_w * ((ws + 1.0) / ds));
        g_w_s += g_keff_s * (r_k * ((read_disp + 1.0) / ds));

        uint32_t sbits = sm;
        while (sbits != 0u) {
            const int k = ctz_u32(sbits);
            acc_gw[k] += g_w_s;
            acc_surv[k] += pi_s;
            sbits &= (sbits - 1u);
        }
    }

    void finalize_p_scale_grads(
        const double* p,
        const double* acc_surv,
        const double* acc_gw,
        double* grad_p,
        double* grad_template_scale
    ) const noexcept {
        for (int k = 0; k < coi; ++k) {
            const double acc_drop_k = 1.0 - acc_surv[k];
            const double g_lam_k = -acc_drop_k + acc_surv[k] * dls[k] + acc_gw[k] * dw_ztp[k];
            if (grad_p != nullptr) grad_p[k] += g_lam_k * (template_scale * efficiency);
            if (grad_template_scale != nullptr) *grad_template_scale += g_lam_k * (efficiency * p[k]);
        }
    }
};

// ===========================================================================
// 3. Exchangeable Polya-Urn Relatedness Lookup & Context
// ===========================================================================

// For base allele probability h in [0, 1] and urn relatedness r in [0, 1):
//   log_psi(h, n; r) = sum_{j=0}^{n-1} log((1 - r) * h + j * r)
//   d_log_psi(h, n; r) / dr = sum_{j=0}^{n-1} (j - h) / ((1 - r) * h + j * r)
//   log_d(s; r) = sum_{u=0}^{s-1} log(1 - r + u * r)
//   d_log_d(s; r) / dr = sum_{u=0}^{s-1} (u - 1) / (1 - r + u * r)
// Note: At m = 2 this matches MOIRE's constant-r lineage law identically
// (P(A_1 = A_2) = r + (1 - r) sum p_a^2); at m >= 3 it defines an exchangeable
// Polya-urn partition with conditional sharing (k - 1)r / (1 - r + (k - 1)r).
struct UrnLookup {
    int max_n = 0;
    double r = 0.0;
    double omr = 1.0;
    int n_atoms = 0;

    std::vector<double> log_psi;
    std::vector<double> d_log_psi;
    std::vector<double> log_d;
    std::vector<double> d_log_d;

    void build(
        const std::vector<double>& atom_h,
        int max_n_in,
        double r_in,
        double omr_in,
        bool want_grad
    ) {
        max_n = std::max(0, max_n_in);
        r = r_in;
        omr = omr_in;
        n_atoms = static_cast<int>(atom_h.size());
        const size_t stride = static_cast<size_t>(max_n + 1);

        log_psi.assign(static_cast<size_t>(n_atoms) * stride, 0.0);
        if (want_grad) d_log_psi.assign(static_cast<size_t>(n_atoms) * stride, 0.0);

        for (int a = 0; a < n_atoms; ++a) {
            const double h = atom_h[a];
            double* lp = log_psi.data() + static_cast<size_t>(a) * stride;
            double* dp = want_grad ? (d_log_psi.data() + static_cast<size_t>(a) * stride) : nullptr;
            lp[0] = 0.0;
            if (dp != nullptr) dp[0] = 0.0;
            if (h <= 0.0) {
                for (int n = 1; n <= max_n; ++n) {
                    lp[n] = kNegInf;
                    if (dp != nullptr) dp[n] = 0.0;
                }
            } else {
                double acc_l = 0.0, acc_d = 0.0;
                for (int n = 1; n <= max_n; ++n) {
                    const int j = n - 1;
                    const double val = omr * h + static_cast<double>(j) * r;
                    if (val <= 0.0) {
                        for (int m2 = n; m2 <= max_n; ++m2) {
                            lp[m2] = kNegInf;
                            if (dp != nullptr) dp[m2] = 0.0;
                        }
                        break;
                    }
                    acc_l += std::log(val);
                    lp[n] = acc_l;
                    if (dp != nullptr) {
                        acc_d += (static_cast<double>(j) - h) / val;
                        dp[n] = acc_d;
                    }
                }
            }
        }

        log_d.assign(stride, 0.0);
        if (want_grad) d_log_d.assign(stride, 0.0);
        double acc_dl = 0.0, acc_dd = 0.0;
        for (int s = 1; s <= max_n; ++s) {
            const int u = s - 1;
            const double val = omr + static_cast<double>(u) * r;
            acc_dl += std::log(val);
            log_d[s] = acc_dl;
            if (want_grad) {
                acc_dd += (static_cast<double>(u) - 1.0) / val;
                d_log_d[s] = acc_dd;
            }
        }
    }

    inline double lp(int atom, int n) const noexcept {
        return log_psi[static_cast<size_t>(atom) * static_cast<size_t>(max_n + 1) + static_cast<size_t>(n)];
    }
    inline double dlp(int atom, int n) const noexcept {
        return d_log_psi[static_cast<size_t>(atom) * static_cast<size_t>(max_n + 1) + static_cast<size_t>(n)];
    }
};

struct UrnSampleCtx {
    bool dropout_enabled = false;
    DropoutSampleCtx drop;
    SampleEmissionTable classic;
    int num_alleles = 0;
    int coi = 0;
    int num_pos = 0;
    int total = 0;
    double m_eff = 1.0;

    void build(
        const int32_t* crow,
        int tot,
        int num_alleles_in,
        double panel_alleles_in,
        int coi_in,
        const double* p,
        double read_disp_in,
        double eps_in,
        double eps_stab_in,
        bool dropout_in,
        double template_scale_in,
        double efficiency_in,
        double prune_lam,
        bool want_grad
    ) {
        dropout_enabled = dropout_in;
        num_alleles = num_alleles_in;
        coi = coi_in;
        total = tot;
        m_eff = std::max(panel_alleles_in, static_cast<double>(std::max(num_alleles_in, 1)));
        if (dropout_enabled) {
            drop.build(crow, tot, num_alleles_in, m_eff, coi_in, p, read_disp_in, eps_in, eps_stab_in,
                       template_scale_in, efficiency_in, prune_lam, want_grad);
            num_pos = drop.num_pos;
        } else {
            classic.build(crow, tot, num_alleles_in, m_eff, coi_in, p, read_disp_in, eps_in, eps_stab_in, want_grad);
            num_pos = classic.num_pos;
        }
    }

    int allele_to_pos(int a) const noexcept {
        return dropout_enabled ? drop.allele_to_pos[a] : classic.allele_to_pos[a];
    }
    int n_surv() const noexcept {
        return dropout_enabled ? static_cast<int>(drop.surv_masks.size()) : 1;
    }
    uint32_t surv_mask(int sid) const noexcept {
        return dropout_enabled ? drop.surv_masks[sid] : ((uint32_t{1} << coi) - 1u);
    }
    double base_ll(int sid) const noexcept {
        return dropout_enabled ? drop.base_ll_s[sid] : (classic.const_base + classic.sum_f0);
    }
};

// Explicit caller-owned scratch workspace for all DP kernels (zero thread_local
// non-trivial objects in DLL code).
struct DpScratch {
    SampleEmissionTable vt;
    DropoutSampleCtx drop_ctx;
    UrnSampleCtx urn_ctx;
    UrnLookup urn;

    std::vector<double> h_prior;
    std::vector<double> log_h_obs;
    std::vector<double> atom_h;
    std::vector<double> f_layers;
    std::vector<double> log_phi;
    std::vector<double> b_cur;
    std::vector<double> b_prev;
    std::vector<double> w_accum;

    std::vector<double> log_g_s;
    std::vector<double> pi_s;
    std::vector<double> w_csub;
    std::vector<uint32_t> c2f_one;
    std::vector<double> td_one;
    std::vector<double> tder_one;
    std::vector<std::vector<uint32_t>> c2f_all;
    std::vector<std::vector<double>> td_all;
    std::vector<std::vector<double>> tder_all;
    std::vector<int> n_slots_all;

    // Buffers for scalar-dispersion expansion inside Folded-IS target eval.
    std::vector<double> disp_vec;
    std::vector<double> g_disp;
};

// ===========================================================================
// 4. DP Forward / Backward Engines
// ===========================================================================

inline double single_sample_subset_dp(
    const SampleEmissionTable& vt,
    const std::vector<double>& log_h_obs,
    double h_unobs,
    bool run_backward,
    std::vector<double>* w_accum,
    std::vector<double>& f_layers,
    std::vector<double>& log_phi,
    std::vector<double>& b_cur,
    std::vector<double>& b_prev
) {
    const int num_pos = vt.num_pos;
    const uint32_t n_sub = vt.n_sub;
    const uint32_t all_strains = n_sub - 1u;
    const bool has_unobs = (h_unobs > 0.0);
    const double log_h_unobs = has_unobs ? std::log(h_unobs) : kNegInf;

    const size_t n_layers = run_backward ? static_cast<size_t>(num_pos + 1) : size_t{2};
    f_layers.resize(n_layers * n_sub);
    log_phi.resize(n_sub);

    // Layer 0 assigns subset T to collapsed zero-read alleles outside the observed set.
    double* f0 = f_layers.data();
    f0[0] = 0.0;
    if (has_unobs) {
        for (uint32_t t_mask = 1; t_mask < n_sub; ++t_mask) {
            f0[t_mask] = static_cast<double>(popcount_u32(t_mask)) * log_h_unobs;
        }
    } else {
        std::fill(f0 + 1, f0 + n_sub, kNegInf);
    }

    for (int j = 0; j < num_pos; ++j) {
        const double hj = log_h_obs[j];
        const double* td_row = vt.tab_delta.data() + static_cast<size_t>(j) * n_sub;
        log_phi[0] = 0.0;
        for (uint32_t u_mask = 1; u_mask < n_sub; ++u_mask) {
            if (hj == kNegInf) {
                log_phi[u_mask] = kNegInf;
            } else {
                log_phi[u_mask] = static_cast<double>(popcount_u32(u_mask)) * hj + td_row[u_mask];
            }
        }

        const double* f_cur = f_layers.data() + static_cast<size_t>(run_backward ? j : (j & 1)) * n_sub;
        double* f_nxt = f_layers.data() + static_cast<size_t>(run_backward ? (j + 1) : ((j + 1) & 1)) * n_sub;

        for (uint32_t t_mask = 0; t_mask < n_sub; ++t_mask) {
            double mx = kNegInf;
            for (uint32_t u_mask = t_mask; ; u_mask = (u_mask - 1u) & t_mask) {
                const double fp = f_cur[t_mask ^ u_mask];
                const double lp = log_phi[u_mask];
                if (fp != kNegInf && lp != kNegInf) {
                    const double v = fp + lp;
                    if (v > mx) mx = v;
                }
                if (u_mask == 0u) break;
            }
            if (mx == kNegInf) {
                f_nxt[t_mask] = kNegInf;
                continue;
            }
            double sum = 0.0;
            for (uint32_t u_mask = t_mask; ; u_mask = (u_mask - 1u) & t_mask) {
                const double fp = f_cur[t_mask ^ u_mask];
                const double lp = log_phi[u_mask];
                if (fp != kNegInf && lp != kNegInf) {
                    const double diff = (fp + lp) - mx;
                    if (diff > kDpExpCutoff) sum += std::exp(diff);
                }
                if (u_mask == 0u) break;
            }
            f_nxt[t_mask] = mx + std::log(sum);
        }
    }

    const double* f_end = f_layers.data() + static_cast<size_t>(run_backward ? num_pos : (num_pos & 1)) * n_sub;
    const double log_z = f_end[all_strains];

    if (run_backward && log_z != kNegInf) {
        b_cur.assign(n_sub, kNegInf);
        b_prev.resize(n_sub);
        b_cur[all_strains] = 0.0;

        for (int j = num_pos - 1; j >= 0; --j) {
            const double hj = log_h_obs[j];
            const double* td_row = vt.tab_delta.data() + static_cast<size_t>(j) * n_sub;
            log_phi[0] = 0.0;
            for (uint32_t u_mask = 1; u_mask < n_sub; ++u_mask) {
                if (hj == kNegInf) {
                    log_phi[u_mask] = kNegInf;
                } else {
                    log_phi[u_mask] = static_cast<double>(popcount_u32(u_mask)) * hj + td_row[u_mask];
                }
            }

            const double* f_j = f_layers.data() + static_cast<size_t>(j) * n_sub;
            double* w_row = w_accum->data() + static_cast<size_t>(j) * n_sub;

            for (uint32_t t_prev = 0; t_prev < n_sub; ++t_prev) {
                const uint32_t rem = all_strains ^ t_prev;
                const double f_prev = f_j[t_prev];
                double mx = kNegInf;
                for (uint32_t u_mask = rem; ; u_mask = (u_mask - 1u) & rem) {
                    const double b_nxt = b_cur[t_prev | u_mask];
                    const double lp = log_phi[u_mask];
                    if (b_nxt != kNegInf && lp != kNegInf) {
                        const double v = lp + b_nxt;
                        if (v > mx) mx = v;
                        if (f_prev != kNegInf) {
                            const double l_joint = f_prev + v - log_z;
                            if (l_joint > kDpExpCutoff) {
                                w_row[u_mask] += std::exp(l_joint);
                            }
                        }
                    }
                    if (u_mask == 0u) break;
                }
                if (j > 0) {
                    if (mx == kNegInf) {
                        b_prev[t_prev] = kNegInf;
                    } else {
                        double sum = 0.0;
                        for (uint32_t u_mask = rem; ; u_mask = (u_mask - 1u) & rem) {
                            const double b_nxt = b_cur[t_prev | u_mask];
                            const double lp = log_phi[u_mask];
                            if (b_nxt != kNegInf && lp != kNegInf) {
                                const double diff = (lp + b_nxt) - mx;
                                if (diff > kDpExpCutoff) sum += std::exp(diff);
                            }
                            if (u_mask == 0u) break;
                        }
                        b_prev[t_prev] = mx + std::log(sum);
                    }
                }
            }
            if (j > 0) std::swap(b_cur, b_prev);
        }
    }

    return (log_z == kNegInf) ? kNegInf : (vt.const_base + vt.sum_f0 + log_z);
}

inline double subset_dp_single_sample_locus_val_grad(
    const int32_t* counts,
    int total,
    int num_alleles,
    double panel_alleles,
    int coi,
    const double* p,
    double read_disp_l,
    double eps,
    double eps_stab,
    const double* allele_freqs,
    double* grad_p,
    double* grad_read_disp_l,
    double* grad_eps,
    DpScratch& sc
) {
    const double m_eff = std::max(panel_alleles, static_cast<double>(std::max(num_alleles, 1)));
    if (total <= 0 || (num_alleles < 2 && m_eff <= 1.0)) return 0.0;
    const bool want_grad = (grad_p != nullptr || grad_read_disp_l != nullptr || grad_eps != nullptr);

    sc.vt.build(counts, total, num_alleles, m_eff, coi, p, read_disp_l, eps, eps_stab, want_grad);

    double h_outside = 0.0;
    build_panel_allele_prior(num_alleles, m_eff, allele_freqs, sc.h_prior, h_outside);
    sc.log_h_obs.assign(sc.vt.num_pos, kNegInf);
    for (int j = 0; j < sc.vt.num_pos; ++j) {
        const double h = sc.h_prior[sc.vt.pos_alleles[j]];
        sc.log_h_obs[j] = (h > 0.0) ? std::log(h) : kNegInf;
    }
    double h_unobs = h_outside;
    for (int a = 0; a < num_alleles; ++a) {
        if (sc.vt.allele_to_pos[a] < 0) h_unobs += sc.h_prior[a];
    }

    if (want_grad) sc.w_accum.assign(static_cast<size_t>(sc.vt.num_pos) * sc.vt.n_sub, 0.0);

    const double ll = single_sample_subset_dp(
        sc.vt, sc.log_h_obs, h_unobs, want_grad,
        want_grad ? &sc.w_accum : nullptr,
        sc.f_layers, sc.log_phi, sc.b_cur, sc.b_prev
    );
    if (want_grad) {
        sc.vt.accumulate_grads(sc.w_accum, grad_p, grad_read_disp_l, grad_eps);
    }
    return ll;
}

inline double subset_dp_single_sample_val_grad(
    const int32_t* counts,
    const int32_t* totals,
    const int32_t* locus_lengths,
    const double* panel_alleles,
    const uint8_t* obs_active,
    int num_loci,
    int max_alleles,
    int coi,
    const double* p,
    const double* read_disp,
    double eps,
    double eps_stab,
    const double* allele_freqs,
    double* grad_p,
    double* grad_read_disp,
    double* grad_eps,
    DpScratch& sc
) {
    if (grad_p != nullptr) std::memset(grad_p, 0, sizeof(double) * coi);
    if (grad_read_disp != nullptr) std::memset(grad_read_disp, 0, sizeof(double) * num_loci);
    if (grad_eps != nullptr) *grad_eps = 0.0;

    double total_ll = 0.0;
    for (int l = 0; l < num_loci; ++l) {
        if (obs_active != nullptr && !obs_active[l]) continue;
        const int a_l = locus_lengths[l];
        const double m_l = (panel_alleles != nullptr) ? panel_alleles[l] : static_cast<double>(a_l);
        const double* af_l = (allele_freqs != nullptr)
            ? (allele_freqs + static_cast<size_t>(l) * max_alleles)
            : nullptr;
        double gk_l = 0.0;
        total_ll += subset_dp_single_sample_locus_val_grad(
            counts + static_cast<size_t>(l) * max_alleles, totals[l],
            a_l, m_l, coi, p, read_disp[l], eps, eps_stab, af_l,
            grad_p, (grad_read_disp != nullptr) ? &gk_l : nullptr, grad_eps, sc
        );
        if (grad_read_disp != nullptr) grad_read_disp[l] = gk_l;
    }
    return total_ll;
}

inline void build_compact_surv_map(
    uint32_t sm,
    int coi,
    int& n_surv_slots,
    std::vector<uint32_t>& compact_to_full
) {
    int orig[kMaxPhasedCoiClassic];
    n_surv_slots = 0;
    for (int k = 0; k < coi; ++k) {
        if ((sm >> k) & 1u) orig[n_surv_slots++] = k;
    }
    const uint32_t n_csub = uint32_t{1} << n_surv_slots;
    compact_to_full.assign(n_csub, 0u);
    for (uint32_t cm = 1; cm < n_csub; ++cm) {
        const int lsb = ctz_u32(cm);
        compact_to_full[cm] = compact_to_full[cm & (cm - 1u)] | (uint32_t{1} << orig[lsb]);
    }
}

inline double dropout_dp_for_surv(
    const DropoutSampleCtx& vc,
    int sid,
    int n_surv_slots,
    const std::vector<double>& tab_delta,
    const std::vector<double>& log_h_obs,
    double h_unobs_surv,
    bool run_backward,
    double outer_weight,
    std::vector<double>* w_csub_accum,
    std::vector<double>& f_layers,
    std::vector<double>& log_phi,
    std::vector<double>& b_cur,
    std::vector<double>& b_prev
) {
    const int num_pos = vc.num_pos;
    const uint32_t n_q = uint32_t{1} << n_surv_slots;
    const uint32_t all_q = n_q - 1u;
    const bool has_unobs = (h_unobs_surv > 0.0);
    const double log_h_unobs = has_unobs ? std::log(h_unobs_surv) : kNegInf;

    const size_t n_layers = run_backward ? static_cast<size_t>(num_pos + 1) : size_t{2};
    f_layers.resize(n_layers * n_q);
    log_phi.resize(n_q);

    double* f0 = f_layers.data();
    f0[0] = 0.0;
    if (has_unobs) {
        for (uint32_t t_mask = 1; t_mask < n_q; ++t_mask) {
            f0[t_mask] = static_cast<double>(popcount_u32(t_mask)) * log_h_unobs;
        }
    } else {
        std::fill(f0 + 1, f0 + n_q, kNegInf);
    }

    for (int j = 0; j < num_pos; ++j) {
        const double hj = log_h_obs[j];
        const double* td_row = tab_delta.data() + static_cast<size_t>(j) * n_q;
        log_phi[0] = 0.0;
        for (uint32_t u_mask = 1; u_mask < n_q; ++u_mask) {
            if (hj == kNegInf) {
                log_phi[u_mask] = kNegInf;
            } else {
                log_phi[u_mask] = static_cast<double>(popcount_u32(u_mask)) * hj + td_row[u_mask];
            }
        }

        const double* f_cur = f_layers.data() + static_cast<size_t>(run_backward ? j : (j & 1)) * n_q;
        double* f_nxt = f_layers.data() + static_cast<size_t>(run_backward ? (j + 1) : ((j + 1) & 1)) * n_q;
        for (uint32_t t_mask = 0; t_mask < n_q; ++t_mask) {
            double mx = kNegInf;
            for (uint32_t u_mask = t_mask; ; u_mask = (u_mask - 1u) & t_mask) {
                const double fp = f_cur[t_mask ^ u_mask];
                const double lp = log_phi[u_mask];
                if (fp != kNegInf && lp != kNegInf) {
                    const double v = fp + lp;
                    if (v > mx) mx = v;
                }
                if (u_mask == 0u) break;
            }
            if (mx == kNegInf) {
                f_nxt[t_mask] = kNegInf;
                continue;
            }
            double sum = 0.0;
            for (uint32_t u_mask = t_mask; ; u_mask = (u_mask - 1u) & t_mask) {
                const double fp = f_cur[t_mask ^ u_mask];
                const double lp = log_phi[u_mask];
                if (fp != kNegInf && lp != kNegInf) {
                    const double diff = (fp + lp) - mx;
                    if (diff > kDpExpCutoff) sum += std::exp(diff);
                }
                if (u_mask == 0u) break;
            }
            f_nxt[t_mask] = mx + std::log(sum);
        }
    }

    const double* f_end = f_layers.data() + static_cast<size_t>(run_backward ? num_pos : (num_pos & 1)) * n_q;
    const double log_z = f_end[all_q];

    if (run_backward && outer_weight != 0.0 && log_z != kNegInf) {
        b_cur.assign(n_q, kNegInf);
        b_prev.resize(n_q);
        b_cur[all_q] = 0.0;

        for (int j = num_pos - 1; j >= 0; --j) {
            const double hj = log_h_obs[j];
            const double* td_row = tab_delta.data() + static_cast<size_t>(j) * n_q;
            log_phi[0] = 0.0;
            for (uint32_t u_mask = 1; u_mask < n_q; ++u_mask) {
                if (hj == kNegInf) {
                    log_phi[u_mask] = kNegInf;
                } else {
                    log_phi[u_mask] = static_cast<double>(popcount_u32(u_mask)) * hj + td_row[u_mask];
                }
            }
            const double* f_j = f_layers.data() + static_cast<size_t>(j) * n_q;
            double* w_row = w_csub_accum->data() + static_cast<size_t>(j) * n_q;

            for (uint32_t t_prev = 0; t_prev < n_q; ++t_prev) {
                const uint32_t rem = all_q ^ t_prev;
                const double f_prev = f_j[t_prev];
                double mx = kNegInf;
                for (uint32_t u_mask = rem; ; u_mask = (u_mask - 1u) & rem) {
                    const double b_nxt = b_cur[t_prev | u_mask];
                    const double lp = log_phi[u_mask];
                    if (b_nxt != kNegInf && lp != kNegInf) {
                        const double v = lp + b_nxt;
                        if (v > mx) mx = v;
                        if (f_prev != kNegInf) {
                            const double l_joint = f_prev + v - log_z;
                            if (l_joint > kDpExpCutoff) {
                                w_row[u_mask] += outer_weight * std::exp(l_joint);
                            }
                        }
                    }
                    if (u_mask == 0u) break;
                }
                if (j > 0) {
                    if (mx == kNegInf) {
                        b_prev[t_prev] = kNegInf;
                    } else {
                        double sum = 0.0;
                        for (uint32_t u_mask = rem; ; u_mask = (u_mask - 1u) & rem) {
                            const double b_nxt = b_cur[t_prev | u_mask];
                            const double lp = log_phi[u_mask];
                            if (b_nxt != kNegInf && lp != kNegInf) {
                                const double diff = (lp + b_nxt) - mx;
                                if (diff > kDpExpCutoff) sum += std::exp(diff);
                            }
                            if (u_mask == 0u) break;
                        }
                        b_prev[t_prev] = mx + std::log(sum);
                    }
                }
            }
            if (j > 0) std::swap(b_cur, b_prev);
        }
    }

    return (log_z == kNegInf) ? kNegInf : (vc.base_ll_s[sid] + log_z);
}

inline double dropout_dp_single_sample_locus_val_grad(
    const int32_t* counts,
    int total,
    int num_alleles,
    double panel_alleles,
    int coi,
    const double* p,
    double read_disp_l,
    double eps,
    double eps_stab,
    double template_scale,
    double efficiency_l,
    const double* allele_freqs,
    bool unobs_surv_allowed,
    double prune_lam,
    double* grad_p,
    double* grad_read_disp_l,
    double* grad_eps,
    double* grad_template_scale,
    DpScratch& sc
) {
    if (num_alleles < 1) return 0.0;
    const double b_val = std::max(template_scale, kMinPosFloor);
    const double eff = std::max(efficiency_l, kMinPosFloor);

    // Zero-read locus: exact Poisson all-dropout probability exp(-B * eff * sum p_k).
    if (total <= 0) {
        double p_sum = 0.0;
        for (int k = 0; k < coi; ++k) {
            const double pk = std::max(p[k], kMinPosFloor);
            p_sum += pk;
            if (grad_p != nullptr) grad_p[k] += -b_val * eff;
        }
        if (grad_template_scale != nullptr) *grad_template_scale += -eff * p_sum;
        return -b_val * eff * p_sum;
    }

    const bool want_grad = (
        grad_p != nullptr || grad_read_disp_l != nullptr ||
        grad_eps != nullptr || grad_template_scale != nullptr
    );

    sc.drop_ctx.build(
        counts, total, num_alleles, panel_alleles, coi, p, read_disp_l,
        eps, eps_stab, b_val, eff, prune_lam, want_grad
    );

    double h_outside = 0.0;
    build_panel_allele_prior(num_alleles, sc.drop_ctx.m_eff, allele_freqs, sc.h_prior, h_outside);
    sc.log_h_obs.assign(sc.drop_ctx.num_pos, kNegInf);
    for (int j = 0; j < sc.drop_ctx.num_pos; ++j) {
        const double h = sc.h_prior[sc.drop_ctx.pos_alleles[j]];
        sc.log_h_obs[j] = (h > 0.0) ? std::log(h) : kNegInf;
    }
    double h_unobs_surv = 0.0;
    if (unobs_surv_allowed) {
        h_unobs_surv = h_outside;
        for (int a = 0; a < num_alleles; ++a) {
            if (sc.drop_ctx.allele_to_pos[a] < 0) h_unobs_surv += sc.h_prior[a];
        }
    }

    const int n_surv = static_cast<int>(sc.drop_ctx.surv_masks.size());
    sc.log_g_s.assign(n_surv, kNegInf);
    if (want_grad) {
        if (static_cast<int>(sc.c2f_all.size()) < n_surv) {
            sc.c2f_all.resize(n_surv);
            sc.td_all.resize(n_surv);
            sc.tder_all.resize(n_surv);
        }
        sc.n_slots_all.assign(n_surv, 0);
    }

    double max_lg = kNegInf;
    for (int sid = 0; sid < n_surv; ++sid) {
        int n_slots = 0;
        if (want_grad) {
            build_compact_surv_map(sc.drop_ctx.surv_masks[sid], coi, n_slots, sc.c2f_all[sid]);
            sc.n_slots_all[sid] = n_slots;
            sc.drop_ctx.build_surv_delta_table(sid, sc.c2f_all[sid], true, sc.td_all[sid], sc.tder_all[sid]);
        } else {
            build_compact_surv_map(sc.drop_ctx.surv_masks[sid], coi, n_slots, sc.c2f_one);
            sc.drop_ctx.build_surv_delta_table(sid, sc.c2f_one, false, sc.td_one, sc.tder_one);
        }
        const auto& td_ref = want_grad ? sc.td_all[sid] : sc.td_one;
        const double lg = dropout_dp_for_surv(
            sc.drop_ctx, sid, n_slots, td_ref, sc.log_h_obs, h_unobs_surv,
            false, 0.0, nullptr, sc.f_layers, sc.log_phi, sc.b_cur, sc.b_prev
        );
        sc.log_g_s[sid] = lg;
        if (lg > max_lg) max_lg = lg;
    }

    if (max_lg == kNegInf) return kNegInf;

    double sum_e = 0.0;
    sc.pi_s.assign(n_surv, 0.0);
    for (int sid = 0; sid < n_surv; ++sid) {
        if (sc.log_g_s[sid] != kNegInf) {
            const double diff = sc.log_g_s[sid] - max_lg;
            if (diff > kDpExpCutoff) {
                const double e = std::exp(diff);
                sc.pi_s[sid] = e;
                sum_e += e;
            }
        }
    }
    const double ll = max_lg + std::log(sum_e);

    if (want_grad) {
        const double inv_sum = 1.0 / sum_e;
        double acc_surv[kMaxPhasedCoiClassic]{};
        double acc_gw[kMaxPhasedCoiClassic]{};
        double gk = 0.0, ge = 0.0;
        for (int sid = 0; sid < n_surv; ++sid) {
            const double ps = sc.pi_s[sid] * inv_sum;
            if (ps == 0.0) continue;
            sc.w_csub.assign(static_cast<size_t>(sc.drop_ctx.num_pos) * sc.c2f_all[sid].size(), 0.0);
            dropout_dp_for_surv(
                sc.drop_ctx, sid, sc.n_slots_all[sid], sc.td_all[sid], sc.log_h_obs, h_unobs_surv,
                true, ps, &sc.w_csub, sc.f_layers, sc.log_phi, sc.b_cur, sc.b_prev
            );
            sc.drop_ctx.accumulate_surv_grads(
                sid, ps, sc.c2f_all[sid], sc.tder_all[sid], sc.w_csub, acc_surv, acc_gw, gk, ge
            );
        }
        sc.drop_ctx.finalize_p_scale_grads(p, acc_surv, acc_gw, grad_p, grad_template_scale);
        if (grad_read_disp_l != nullptr) *grad_read_disp_l += gk;
        if (grad_eps != nullptr) *grad_eps += ge;
    }

    return ll;
}

inline double dropout_dp_single_sample_val_grad(
    const int32_t* counts,
    const int32_t* totals,
    const int32_t* locus_lengths,
    const double* panel_alleles,
    const uint8_t* obs_active,
    int num_loci,
    int max_alleles,
    int coi,
    const double* p,
    const double* read_disp,
    double eps,
    double eps_stab,
    double template_scale,
    const double* locus_efficiency,
    const double* allele_freqs,
    bool unobs_surv_allowed,
    double prune_lam,
    double* grad_p,
    double* grad_read_disp,
    double* grad_eps,
    double* grad_template_scale,
    DpScratch& sc
) {
    if (grad_p != nullptr) std::memset(grad_p, 0, sizeof(double) * coi);
    if (grad_read_disp != nullptr) std::memset(grad_read_disp, 0, sizeof(double) * num_loci);
    if (grad_eps != nullptr) *grad_eps = 0.0;
    if (grad_template_scale != nullptr) *grad_template_scale = 0.0;

    double total_ll = 0.0;
    for (int l = 0; l < num_loci; ++l) {
        if (obs_active != nullptr && !obs_active[l]) continue;
        const int a_l = locus_lengths[l];
        const double m_l = (panel_alleles != nullptr) ? panel_alleles[l] : static_cast<double>(a_l);
        const double eff_l = (locus_efficiency != nullptr) ? locus_efficiency[l] : 1.0;
        const double* af_l = (allele_freqs != nullptr)
            ? (allele_freqs + static_cast<size_t>(l) * max_alleles)
            : nullptr;
        double gk_l = 0.0;
        total_ll += dropout_dp_single_sample_locus_val_grad(
            counts + static_cast<size_t>(l) * max_alleles, totals[l], a_l, m_l, coi,
            p, read_disp[l], eps, eps_stab, template_scale, eff_l, af_l,
            unobs_surv_allowed, prune_lam,
            grad_p, (grad_read_disp != nullptr) ? &gk_l : nullptr, grad_eps, grad_template_scale, sc
        );
        if (grad_read_disp != nullptr) grad_read_disp[l] = gk_l;
    }
    return total_ll;
}

inline double urn_dp_for_surv(
    double base_ll,
    int num_pos,
    int n_surv_slots,
    const double* tab_delta,
    const UrnLookup& urn,
    bool has_perp_atom,
    bool allow_unobs,
    bool run_backward,
    double outer_weight,
    std::vector<double>* w_csub_accum,
    double* grad_r_accum,
    std::vector<double>& f_layers,
    std::vector<double>& log_phi,
    std::vector<double>& b_cur,
    std::vector<double>& b_prev
) {
    const uint32_t n_q = uint32_t{1} << n_surv_slots;
    const uint32_t all_q = n_q - 1u;
    const double log_d_tot = urn.log_d[n_surv_slots];

    const size_t n_layers = run_backward ? static_cast<size_t>(num_pos + 1) : size_t{2};
    f_layers.resize(n_layers * n_q);
    log_phi.resize(n_q);

    double* f0 = f_layers.data();
    f0[0] = 0.0;
    if (has_perp_atom && allow_unobs) {
        for (uint32_t t_mask = 1; t_mask < n_q; ++t_mask) {
            f0[t_mask] = urn.lp(num_pos, popcount_u32(t_mask));
        }
    } else {
        std::fill(f0 + 1, f0 + n_q, kNegInf);
    }

    for (int j = 0; j < num_pos; ++j) {
        const double* td_row = tab_delta + static_cast<size_t>(j) * n_q;
        log_phi[0] = 0.0;
        for (uint32_t u_mask = 1; u_mask < n_q; ++u_mask) {
            const double lpu = urn.lp(j, popcount_u32(u_mask));
            log_phi[u_mask] = (lpu == kNegInf) ? kNegInf : (lpu + td_row[u_mask]);
        }

        const double* f_cur = f_layers.data() + static_cast<size_t>(run_backward ? j : (j & 1)) * n_q;
        double* f_nxt = f_layers.data() + static_cast<size_t>(run_backward ? (j + 1) : ((j + 1) & 1)) * n_q;
        for (uint32_t t_mask = 0; t_mask < n_q; ++t_mask) {
            double mx = kNegInf;
            for (uint32_t u_mask = t_mask; ; u_mask = (u_mask - 1u) & t_mask) {
                const double fp = f_cur[t_mask ^ u_mask];
                const double lp = log_phi[u_mask];
                if (fp != kNegInf && lp != kNegInf) {
                    const double v = fp + lp;
                    if (v > mx) mx = v;
                }
                if (u_mask == 0u) break;
            }
            if (mx == kNegInf) {
                f_nxt[t_mask] = kNegInf;
                continue;
            }
            double sum = 0.0;
            for (uint32_t u_mask = t_mask; ; u_mask = (u_mask - 1u) & t_mask) {
                const double fp = f_cur[t_mask ^ u_mask];
                const double lp = log_phi[u_mask];
                if (fp != kNegInf && lp != kNegInf) {
                    const double diff = (fp + lp) - mx;
                    if (diff > kDpExpCutoff) sum += std::exp(diff);
                }
                if (u_mask == 0u) break;
            }
            f_nxt[t_mask] = mx + std::log(sum);
        }
    }

    const double* f_end = f_layers.data() + static_cast<size_t>(run_backward ? num_pos : (num_pos & 1)) * n_q;
    const double log_z = f_end[all_q];

    if (run_backward && outer_weight != 0.0 && log_z != kNegInf) {
        b_cur.assign(n_q, kNegInf);
        b_prev.resize(n_q);
        b_cur[all_q] = 0.0;

        for (int j = num_pos - 1; j >= 0; --j) {
            const double* td_row = tab_delta + static_cast<size_t>(j) * n_q;
            log_phi[0] = 0.0;
            for (uint32_t u_mask = 1; u_mask < n_q; ++u_mask) {
                const double lpu = urn.lp(j, popcount_u32(u_mask));
                log_phi[u_mask] = (lpu == kNegInf) ? kNegInf : (lpu + td_row[u_mask]);
            }
            const double* f_j = f_layers.data() + static_cast<size_t>(j) * n_q;
            double* w_row = (w_csub_accum != nullptr) ? (w_csub_accum->data() + static_cast<size_t>(j) * n_q) : nullptr;

            for (uint32_t t_prev = 0; t_prev < n_q; ++t_prev) {
                const uint32_t rem = all_q ^ t_prev;
                const double f_prev = f_j[t_prev];
                double mx = kNegInf;
                for (uint32_t u_mask = rem; ; u_mask = (u_mask - 1u) & rem) {
                    const double b_nxt = b_cur[t_prev | u_mask];
                    const double lp = log_phi[u_mask];
                    if (b_nxt != kNegInf && lp != kNegInf) {
                        const double v = lp + b_nxt;
                        if (v > mx) mx = v;
                        if (f_prev != kNegInf) {
                            const double lj = f_prev + v - log_z;
                            if (lj > kDpExpCutoff) {
                                const double w = outer_weight * std::exp(lj);
                                if (w_row != nullptr) w_row[u_mask] += w;
                                if (grad_r_accum != nullptr && u_mask != 0u) {
                                    *grad_r_accum += w * urn.dlp(j, popcount_u32(u_mask));
                                }
                            }
                        }
                    }
                    if (u_mask == 0u) break;
                }
                if (mx == kNegInf) {
                    b_prev[t_prev] = kNegInf;
                } else {
                    double sum = 0.0;
                    for (uint32_t u_mask = rem; ; u_mask = (u_mask - 1u) & rem) {
                        const double b_nxt = b_cur[t_prev | u_mask];
                        const double lp = log_phi[u_mask];
                        if (b_nxt != kNegInf && lp != kNegInf) {
                            const double diff = (lp + b_nxt) - mx;
                            if (diff > kDpExpCutoff) sum += std::exp(diff);
                        }
                        if (u_mask == 0u) break;
                    }
                    b_prev[t_prev] = mx + std::log(sum);
                }
            }
            std::swap(b_cur, b_prev);
        }

        if (grad_r_accum != nullptr) {
            if (has_perp_atom && allow_unobs) {
                const double* f0_ptr = f_layers.data();
                for (uint32_t t_mask = 1; t_mask < n_q; ++t_mask) {
                    if (f0_ptr[t_mask] != kNegInf && b_cur[t_mask] != kNegInf) {
                        const double lj = f0_ptr[t_mask] + b_cur[t_mask] - log_z;
                        if (lj > kDpExpCutoff) {
                            *grad_r_accum += outer_weight * std::exp(lj) * urn.dlp(num_pos, popcount_u32(t_mask));
                        }
                    }
                }
            }
            *grad_r_accum -= outer_weight * urn.d_log_d[n_surv_slots];
        }
    }

    return (log_z == kNegInf) ? kNegInf : (base_ll + log_z - log_d_tot);
}

inline double relatedness_dp_single_sample_locus_val_grad(
    const int32_t* counts,
    int total,
    int num_alleles,
    double panel_alleles,
    int coi,
    const double* p,
    double read_disp_l,
    double eps,
    double eps_stab,
    bool dropout_enabled,
    double template_scale,
    double efficiency_l,
    double urn_r,
    double one_minus_urn_r,
    const double* allele_freqs,
    bool unobs_surv_allowed,
    double prune_lam,
    double* grad_p,
    double* grad_read_disp_l,
    double* grad_eps,
    double* grad_template_scale,
    double* grad_r,
    DpScratch& sc
) {
    if (num_alleles < 1) return 0.0;
    const double m_eff = std::max(panel_alleles, static_cast<double>(std::max(num_alleles, 1)));
    if (!dropout_enabled && (total <= 0 || (num_alleles < 2 && m_eff <= 1.0))) return 0.0;

    if (dropout_enabled && total <= 0) {
        const double b_val = std::max(template_scale, kMinPosFloor);
        const double eff = std::max(efficiency_l, kMinPosFloor);
        double p_sum = 0.0;
        for (int k = 0; k < coi; ++k) {
            const double pk = std::max(p[k], kMinPosFloor);
            p_sum += pk;
            if (grad_p != nullptr) grad_p[k] += -b_val * eff;
        }
        if (grad_template_scale != nullptr) *grad_template_scale += -eff * p_sum;
        return -b_val * eff * p_sum;
    }

    const bool want_grad = (
        grad_p != nullptr || grad_read_disp_l != nullptr ||
        grad_eps != nullptr || grad_template_scale != nullptr || grad_r != nullptr
    );

    sc.urn_ctx.build(
        counts, total, num_alleles, m_eff, coi, p, read_disp_l, eps, eps_stab,
        dropout_enabled, template_scale, efficiency_l, prune_lam, want_grad
    );

    double h_outside = 0.0;
    build_panel_allele_prior(num_alleles, sc.urn_ctx.m_eff, allele_freqs, sc.h_prior, h_outside);

    sc.atom_h.resize(sc.urn_ctx.num_pos);
    for (int j = 0; j < sc.urn_ctx.num_pos; ++j) {
        const int a = dropout_enabled ? sc.urn_ctx.drop.pos_alleles[j] : sc.urn_ctx.classic.pos_alleles[j];
        sc.atom_h[j] = sc.h_prior[a];
    }
    double h_unobs = h_outside;
    for (int a = 0; a < num_alleles; ++a) {
        if (sc.urn_ctx.allele_to_pos(a) < 0) h_unobs += sc.h_prior[a];
    }
    // Without dropout, unobserved alleles always collapse into layer 0 to match classical DP.
    const bool allow_unobs = dropout_enabled ? unobs_surv_allowed : true;
    const bool has_perp = allow_unobs && (h_unobs > 0.0);
    if (has_perp) sc.atom_h.push_back(h_unobs);

    sc.urn.build(sc.atom_h, coi, urn_r, one_minus_urn_r, want_grad && grad_r != nullptr);

    const int n_surv = sc.urn_ctx.n_surv();
    sc.log_g_s.assign(n_surv, kNegInf);
    if (want_grad) {
        if (dropout_enabled && static_cast<int>(sc.c2f_all.size()) < n_surv) {
            sc.c2f_all.resize(n_surv);
            sc.td_all.resize(n_surv);
            sc.tder_all.resize(n_surv);
        }
        sc.n_slots_all.assign(n_surv, 0);
    }

    double max_lg = kNegInf;
    for (int sid = 0; sid < n_surv; ++sid) {
        int n_slots = coi;
        const double* td_ptr = sc.urn_ctx.classic.tab_delta.data();
        if (dropout_enabled) {
            if (want_grad) {
                build_compact_surv_map(sc.urn_ctx.surv_mask(sid), coi, n_slots, sc.c2f_all[sid]);
                sc.urn_ctx.drop.build_surv_delta_table(sid, sc.c2f_all[sid], true, sc.td_all[sid], sc.tder_all[sid]);
                td_ptr = sc.td_all[sid].data();
            } else {
                build_compact_surv_map(sc.urn_ctx.surv_mask(sid), coi, n_slots, sc.c2f_one);
                sc.urn_ctx.drop.build_surv_delta_table(sid, sc.c2f_one, false, sc.td_one, sc.tder_one);
                td_ptr = sc.td_one.data();
            }
        }
        if (want_grad) sc.n_slots_all[sid] = n_slots;
        const double lg = urn_dp_for_surv(
            sc.urn_ctx.base_ll(sid), sc.urn_ctx.num_pos, n_slots, td_ptr, sc.urn,
            has_perp, allow_unobs, false, 0.0, nullptr, nullptr,
            sc.f_layers, sc.log_phi, sc.b_cur, sc.b_prev
        );
        sc.log_g_s[sid] = lg;
        if (lg > max_lg) max_lg = lg;
    }

    if (max_lg == kNegInf) return kNegInf;

    double sum_e = 0.0;
    sc.pi_s.assign(n_surv, 0.0);
    for (int sid = 0; sid < n_surv; ++sid) {
        if (sc.log_g_s[sid] != kNegInf) {
            const double diff = sc.log_g_s[sid] - max_lg;
            if (diff > kDpExpCutoff) {
                const double e = std::exp(diff);
                sc.pi_s[sid] = e;
                sum_e += e;
            }
        }
    }
    const double ll = max_lg + std::log(sum_e);

    if (want_grad) {
        const double inv_sum = 1.0 / sum_e;
        double acc_surv[kMaxPhasedCoiClassic]{};
        double acc_gw[kMaxPhasedCoiClassic]{};
        double gk = 0.0, ge = 0.0, gr = 0.0;
        for (int sid = 0; sid < n_surv; ++sid) {
            const double ps = sc.pi_s[sid] * inv_sum;
            if (ps == 0.0) continue;
            const double* td_ptr = dropout_enabled ? sc.td_all[sid].data() : sc.urn_ctx.classic.tab_delta.data();
            const size_t n_csub = dropout_enabled ? sc.c2f_all[sid].size() : sc.urn_ctx.classic.n_sub;
            sc.w_csub.assign(static_cast<size_t>(sc.urn_ctx.num_pos) * n_csub, 0.0);
            urn_dp_for_surv(
                sc.urn_ctx.base_ll(sid), sc.urn_ctx.num_pos, sc.n_slots_all[sid], td_ptr, sc.urn,
                has_perp, allow_unobs, true, ps, &sc.w_csub,
                (grad_r != nullptr) ? &gr : nullptr,
                sc.f_layers, sc.log_phi, sc.b_cur, sc.b_prev
            );
            if (dropout_enabled) {
                sc.urn_ctx.drop.accumulate_surv_grads(
                    sid, ps, sc.c2f_all[sid], sc.tder_all[sid], sc.w_csub, acc_surv, acc_gw, gk, ge
                );
            } else {
                sc.urn_ctx.classic.accumulate_grads(sc.w_csub, grad_p, grad_read_disp_l, grad_eps);
            }
        }
        if (dropout_enabled) {
            sc.urn_ctx.drop.finalize_p_scale_grads(p, acc_surv, acc_gw, grad_p, grad_template_scale);
            if (grad_read_disp_l != nullptr) *grad_read_disp_l += gk;
            if (grad_eps != nullptr) *grad_eps += ge;
        }
        if (grad_r != nullptr) *grad_r += gr;
    }

    return ll;
}

inline double relatedness_dp_single_sample_val_grad(
    const int32_t* counts,
    const int32_t* totals,
    const int32_t* locus_lengths,
    const double* panel_alleles,
    const uint8_t* obs_active,
    int num_loci,
    int max_alleles,
    int coi,
    const double* p,
    const double* read_disp,
    double eps,
    double eps_stab,
    bool dropout_enabled,
    double template_scale,
    const double* locus_efficiency,
    double urn_r,
    double one_minus_urn_r,
    const double* allele_freqs,
    bool unobs_surv_allowed,
    double prune_lam,
    double* grad_p,
    double* grad_read_disp,
    double* grad_eps,
    double* grad_template_scale,
    double* grad_r,
    DpScratch& sc
) {
    if (grad_p != nullptr) std::memset(grad_p, 0, sizeof(double) * coi);
    if (grad_read_disp != nullptr) std::memset(grad_read_disp, 0, sizeof(double) * num_loci);
    if (grad_eps != nullptr) *grad_eps = 0.0;
    if (grad_template_scale != nullptr) *grad_template_scale = 0.0;
    if (grad_r != nullptr) *grad_r = 0.0;

    double total_ll = 0.0;
    for (int l = 0; l < num_loci; ++l) {
        if (obs_active != nullptr && !obs_active[l]) continue;
        const int a_l = locus_lengths[l];
        const double m_l = (panel_alleles != nullptr) ? panel_alleles[l] : static_cast<double>(a_l);
        const double eff_l = (locus_efficiency != nullptr) ? locus_efficiency[l] : 1.0;
        const double* af_l = (allele_freqs != nullptr)
            ? (allele_freqs + static_cast<size_t>(l) * max_alleles)
            : nullptr;
        double gk_l = 0.0;
        total_ll += relatedness_dp_single_sample_locus_val_grad(
            counts + static_cast<size_t>(l) * max_alleles, totals[l], a_l, m_l, coi,
            p, read_disp[l], eps, eps_stab, dropout_enabled, template_scale, eff_l,
            urn_r, one_minus_urn_r, af_l, unobs_surv_allowed, prune_lam,
            grad_p, (grad_read_disp != nullptr) ? &gk_l : nullptr, grad_eps, grad_template_scale, grad_r, sc
        );
        if (grad_read_disp != nullptr) grad_read_disp[l] = gk_l;
    }
    return total_ll;
}

}  // namespace phased
}  // namespace moire

#endif  // MOIRE_PHASED_SUBSET_DP_H
