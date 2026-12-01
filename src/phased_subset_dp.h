#ifndef MOIRE_PHASED_SUBSET_DP_H
#define MOIRE_PHASED_SUBSET_DP_H

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <vector>

namespace moire {
namespace phased {

// 0.5 * log(2 * pi) for Stirling / Gaussian normalizers.
inline constexpr double kHalfLog2Pi = 0.91893853320467274178032973640562;
inline constexpr double kNegInf = -std::numeric_limits<double>::infinity();

// exp(-45.0) ~= 2.86e-20 << machine epsilon; pruning smaller log-sum-exp terms
// preserves full IEEE-754 double precision.
inline constexpr double kDpExpCutoff = -45.0;

// Clones with expected template count lambda > 45 have Poisson dropout
// probability exp(-45) < 2.9e-20 and are treated as mandatory survivors.
inline constexpr double kDropoutPruneLambda = 45.0;

// Positive floor preventing log(0) or division by zero in edge evaluations.
inline constexpr double kMinPosFloor = 1e-30;

// Upper bound on stack-allocated per-strain buffers (subset DP is used for m <= 12).
inline constexpr int kMaxPhasedCoi = 32;

// Simultaneous lgamma(x) and digamma(x) for x > 0 in full IEEE-754 double precision
// via argument recurrence to x >= 7 followed by the 7-term Stirling asymptotic series.
inline void lgamma_digamma_pos(double x, double& lg, double& dg) noexcept {
    double prod = 1.0;
    double dg_shift = 0.0;
    while (x < 7.0) {
        prod *= x;
        dg_shift -= 1.0 / x;
        x += 1.0;
    }
    const double inv_x = 1.0 / x;
    const double inv_x2 = inv_x * inv_x;
    const double log_x = std::log(x);

    double b_lg = (((((1.0 / 156.0) * inv_x2 - 691.0 / 360360.0) * inv_x2 + 1.0 / 1188.0) * inv_x2
                    - 1.0 / 1680.0) * inv_x2 + 1.0 / 1260.0) * inv_x2 - 1.0 / 360.0;
    b_lg = (b_lg * inv_x2 + 1.0 / 12.0) * inv_x;
    lg = kHalfLog2Pi + (x - 0.5) * log_x - x + b_lg - ((prod == 1.0) ? 0.0 : std::log(prod));

    double b_dg = (((((1.0 / 12.0) * inv_x2 - 691.0 / 32760.0) * inv_x2 + 1.0 / 132.0) * inv_x2
                    - 1.0 / 240.0) * inv_x2 + 1.0 / 252.0) * inv_x2 - 1.0 / 120.0;
    b_dg = (b_dg * inv_x2 + 1.0 / 12.0) * inv_x2;
    dg = dg_shift + log_x - 0.5 * inv_x - b_dg;
}

inline double fast_lgamma_pos(double x) noexcept {
    double prod = 1.0;
    while (x < 7.0) {
        prod *= x;
        x += 1.0;
    }
    const double inv_x = 1.0 / x;
    const double inv_x2 = inv_x * inv_x;
    const double log_x = std::log(x);
    double b_lg = (((((1.0 / 156.0) * inv_x2 - 691.0 / 360360.0) * inv_x2 + 1.0 / 1188.0) * inv_x2
                    - 1.0 / 1680.0) * inv_x2 + 1.0 / 1260.0) * inv_x2 - 1.0 / 360.0;
    b_lg = (b_lg * inv_x2 + 1.0 / 12.0) * inv_x;
    return kHalfLog2Pi + (x - 0.5) * log_x - x + b_lg - ((prod == 1.0) ? 0.0 : std::log(prod));
}

// Compute val = lgamma(c + alpha) - lgamma(alpha) and deriv = digamma(c + alpha) - digamma(alpha)
// for integer c >= 1 and alpha > 0. Small counts use direct product/sum to avoid lgamma overhead.
inline void rising_lgamma_digamma(int c, double alpha, double& val, double& deriv) noexcept {
    constexpr int kDirectCountCutoff = 14;
    constexpr double kDirectAlphaCap = 1e12;
    if (c <= kDirectCountCutoff && alpha < kDirectAlphaCap) {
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
        double lg1 = 0.0, dg1 = 0.0, lg0 = 0.0, dg0 = 0.0;
        lgamma_digamma_pos(alpha + static_cast<double>(c), lg1, dg1);
        lgamma_digamma_pos(alpha, lg0, dg0);
        val = lg1 - lg0;
        deriv = dg1 - dg0;
    }
}

inline double rising_lgamma_only(int c, double alpha) noexcept {
    constexpr int kDirectCountCutoff = 14;
    constexpr double kDirectAlphaCap = 1e12;
    if (c <= kDirectCountCutoff && alpha < kDirectAlphaCap) {
        double prod = alpha;
        for (int j = 1; j < c; ++j) {
            prod *= (alpha + static_cast<double>(j));
        }
        return std::log(prod);
    }
    return fast_lgamma_pos(alpha + static_cast<double>(c)) - fast_lgamma_pos(alpha);
}

inline double dp_log_add_exp(double a, double b) noexcept {
    if (a == kNegInf) return b;
    if (b == kNegInf) return a;
    if (a < b) std::swap(a, b);
    const double diff = b - a;
    if (diff <= kDpExpCutoff) return a;
    return a + std::log1p(std::exp(diff));
}

// Stable zero-truncated Poisson (ZTP) survival statistics for expected template count lambda > 0:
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
        if (s > 1.0 + 1e-12) {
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
    double kappa = 0.0;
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
        double kappa_in,
        double eps_in,
        double eps_stab,
        bool want_grad
    ) {
        num_alleles = num_alleles_in;
        coi = coi_in;
        kappa = kappa_in;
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
                sum_lg_c += fast_lgamma_pos(static_cast<double>(crow[a]) + 1.0);
            }
        }
        num_pos = static_cast<int>(pos_alleles.size());

        p_sum = 0.0;
        for (int k = 0; k < coi; ++k) p_sum += p[k];
        sum_a_base = one_m_eps * p_sum + eps;
        const double sum_a = kappa * sum_a_base + pad_eps;
        double lg_sa = 0.0, dg_sa = 0.0, lg_tsa = 0.0, dg_tsa = 0.0;
        lgamma_digamma_pos(sum_a, lg_sa, dg_sa);
        lgamma_digamma_pos(static_cast<double>(total) + sum_a, lg_tsa, dg_tsa);
        d_sum_a = dg_sa - dg_tsa;
        const_base = fast_lgamma_pos(static_cast<double>(total) + 1.0)
                     - sum_lg_c + (lg_sa - lg_tsa);

        n_sub = uint32_t{1} << coi;
        y_sub.assign(n_sub, 0.0);
        for (uint32_t s = 1; s < n_sub; ++s) {
            const int lsb = std::countr_zero(s);
            y_sub[s] = y_sub[s & (s - 1u)] + p[lsb];
        }

        const double alpha0 = kappa * eps_over_m + eps_stab;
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
                const double conc = kappa * (one_m_eps * y_sub[s] + eps_over_m) + eps_stab;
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
        double* grad_kappa,
        double* grad_eps
    ) const noexcept {
        double gk = d_sum_a * sum_a_base;
        double ge = d_sum_a * kappa * (1.0 - p_sum);
        if (grad_p != nullptr) {
            const double base_gp = d_sum_a * kappa * one_m_eps;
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
                ge += d_conc * kappa * (inv_m - ys);
                if (grad_p != nullptr && mask != 0u) {
                    const double gp_inc = d_conc * kappa * one_m_eps;
                    uint32_t bits = mask;
                    while (bits != 0u) {
                        const int k = std::countr_zero(bits);
                        grad_p[k] += gp_inc;
                        bits &= (bits - 1u);
                    }
                }
            }
        }
        if (grad_kappa != nullptr) *grad_kappa += gk;
        if (grad_eps != nullptr) *grad_eps += ge;
    }
};

// Forward (and optional reverse-mode backward) single-sample subset DP over m strains.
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
            f0[t_mask] = static_cast<double>(std::popcount(t_mask)) * log_h_unobs;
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
                log_phi[u_mask] = static_cast<double>(std::popcount(u_mask)) * hj + td_row[u_mask];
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
                    log_phi[u_mask] = static_cast<double>(std::popcount(u_mask)) * hj + td_row[u_mask];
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
    double kappa_l,
    double eps,
    double eps_stab,
    const double* allele_freqs,
    double* grad_p,
    double* grad_kappa_l,
    double* grad_eps
) {
    const double m_eff = std::max(panel_alleles, static_cast<double>(std::max(num_alleles, 1)));
    if (total <= 0 || (num_alleles < 2 && m_eff <= 1.0)) return 0.0;
    const bool want_grad = (grad_p != nullptr || grad_kappa_l != nullptr || grad_eps != nullptr);

    thread_local SampleEmissionTable vt;
    vt.build(counts, total, num_alleles, m_eff, coi, p, kappa_l, eps, eps_stab, want_grad);

    thread_local std::vector<double> h_prior, log_h_obs;
    double h_outside = 0.0;
    build_panel_allele_prior(num_alleles, m_eff, allele_freqs, h_prior, h_outside);
    log_h_obs.assign(vt.num_pos, kNegInf);
    for (int j = 0; j < vt.num_pos; ++j) {
        const double h = h_prior[vt.pos_alleles[j]];
        log_h_obs[j] = (h > 0.0) ? std::log(h) : kNegInf;
    }
    double h_unobs = h_outside;
    for (int a = 0; a < num_alleles; ++a) {
        if (vt.allele_to_pos[a] < 0) h_unobs += h_prior[a];
    }

    thread_local std::vector<double> f_layers, log_phi, b_cur, b_prev, w_accum;
    if (want_grad) w_accum.assign(static_cast<size_t>(vt.num_pos) * vt.n_sub, 0.0);

    const double ll = single_sample_subset_dp(
        vt, log_h_obs, h_unobs, want_grad,
        want_grad ? &w_accum : nullptr,
        f_layers, log_phi, b_cur, b_prev
    );
    if (want_grad) {
        vt.accumulate_grads(w_accum, grad_p, grad_kappa_l, grad_eps);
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
    const double* kappa,
    double eps,
    double eps_stab,
    const double* allele_freqs,
    double* grad_p,
    double* grad_kappa,
    double* grad_eps
) {
    if (grad_p != nullptr) std::memset(grad_p, 0, sizeof(double) * coi);
    if (grad_kappa != nullptr) std::memset(grad_kappa, 0, sizeof(double) * num_loci);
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
            a_l, m_l, coi, p, kappa[l], eps, eps_stab, af_l,
            grad_p, (grad_kappa != nullptr) ? &gk_l : nullptr, grad_eps
        );
        if (grad_kappa != nullptr) grad_kappa[l] = gk_l;
    }
    return total_ll;
}

// ===========================================================================
// 2. Biomass Allelic-Dropout Single-Sample Pruned Subset DP
// ===========================================================================

struct DropoutSampleCtx {
    int num_alleles = 0;
    int coi = 0;
    int num_pos = 0;
    int total = 0;
    double m_eff = 1.0;
    double inv_m = 1.0;
    double kappa = 1.0;
    double eps = 0.0;
    double one_m_eps = 1.0;
    double eps_over_m = 0.0;
    double eps_stab = 1e-12;
    double biomass = 1.0;
    double eta = 1.0;
    double const_multinom = 0.0;

    std::vector<int> pos_alleles;
    std::vector<int> pos_counts;
    std::vector<int> allele_to_pos;

    double lam[kMaxPhasedCoi]{};
    double ls[kMaxPhasedCoi]{};
    double dls[kMaxPhasedCoi]{};
    double w_ztp[kMaxPhasedCoi]{};
    double dw_ztp[kMaxPhasedCoi]{};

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
        double kappa_in,
        double eps_in,
        double eps_stab_in,
        double biomass_in,
        double eta_in,
        double prune_lam,
        bool want_grad
    ) {
        num_alleles = num_alleles_in;
        coi = coi_in;
        total = tot;
        m_eff = std::max(panel_alleles_in, static_cast<double>(std::max(num_alleles_in, 1)));
        inv_m = 1.0 / m_eff;
        kappa = kappa_in;
        eps = eps_in;
        one_m_eps = 1.0 - eps;
        eps_over_m = eps * inv_m;
        eps_stab = eps_stab_in;
        biomass = std::max(biomass_in, kMinPosFloor);
        eta = std::max(eta_in, kMinPosFloor);

        pos_alleles.clear();
        pos_counts.clear();
        allele_to_pos.assign(num_alleles, -1);
        double sum_lg_c = 0.0;
        for (int a = 0; a < num_alleles; ++a) {
            if (crow[a] > 0) {
                allele_to_pos[a] = static_cast<int>(pos_alleles.size());
                pos_alleles.push_back(a);
                pos_counts.push_back(crow[a]);
                sum_lg_c += fast_lgamma_pos(static_cast<double>(crow[a]) + 1.0);
            }
        }
        num_pos = static_cast<int>(pos_alleles.size());
        const_multinom = (tot > 0) ? (fast_lgamma_pos(static_cast<double>(tot) + 1.0) - sum_lg_c) : 0.0;

        mandatory_mask = 0;
        for (int k = 0; k < coi; ++k) {
            const double lk = biomass * eta * std::max(p[k], kMinPosFloor);
            lam[k] = lk;
            dropout_slot_stats(lk, ls[k], dls[k], w_ztp[k], dw_ztp[k]);
            if (lk > prune_lam) mandatory_mask |= (uint32_t{1} << k);
        }

        const uint32_t n_sub = uint32_t{1} << coi;
        w_sub.assign(n_sub, 0.0);
        for (uint32_t mask = 1; mask < n_sub; ++mask) {
            const int lsb = std::countr_zero(mask);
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
            const double ke = (kappa * ws) / (kappa + ws + 1.0);
            keff_s[sid] = ke;

            const double sum_a = ke + mi_eps_stab;
            double lg_sa = 0.0, dg_sa = 0.0, lg_tsa = 0.0, dg_tsa = 0.0;
            lgamma_digamma_pos(sum_a, lg_sa, dg_sa);
            lgamma_digamma_pos(static_cast<double>(tot) + sum_a, lg_tsa, dg_tsa);
            d_sum_a_s[sid] = dg_sa - dg_tsa;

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
            base_ll_s[sid] = const_multinom + (lg_sa - lg_tsa) + sum_f0 + lc;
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
            if (want_grad) tab_der[static_cast<size_t>(j) * n_csub + 0] = f0_der_s[static_cast<size_t>(sid) * num_pos + j];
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
        double& g_kappa,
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
                        const int k = std::countr_zero(bits);
                        acc_gw[k] += add_w;
                        bits &= (bits - 1u);
                    }
                    g_w_s -= d_yt * yt * inv_w;
                }
            }
        }

        const double ds = kappa + ws + 1.0;
        const double inv_d2 = 1.0 / (ds * ds);
        g_kappa += g_keff_s * (ws * (ws + 1.0) * inv_d2);
        g_w_s += g_keff_s * (kappa * (kappa + 1.0) * inv_d2);

        uint32_t sbits = sm;
        while (sbits != 0u) {
            const int k = std::countr_zero(sbits);
            acc_gw[k] += g_w_s;
            acc_surv[k] += pi_s;
            sbits &= (sbits - 1u);
        }
    }

    void finalize_p_biomass_grads(
        const double* p,
        const double* acc_surv,
        const double* acc_gw,
        double* grad_p,
        double* grad_biomass
    ) const noexcept {
        for (int k = 0; k < coi; ++k) {
            const double acc_drop_k = 1.0 - acc_surv[k];
            const double g_lam_k = -acc_drop_k + acc_surv[k] * dls[k] + acc_gw[k] * dw_ztp[k];
            if (grad_p != nullptr) grad_p[k] += g_lam_k * (biomass * eta);
            if (grad_biomass != nullptr) *grad_biomass += g_lam_k * (eta * p[k]);
        }
    }
};

inline void build_compact_surv_map(
    uint32_t sm,
    int coi,
    int& n_surv_slots,
    std::vector<uint32_t>& compact_to_full
) {
    int orig[kMaxPhasedCoi];
    n_surv_slots = 0;
    for (int k = 0; k < coi; ++k) {
        if ((sm >> k) & 1u) orig[n_surv_slots++] = k;
    }
    const size_t n_csub = size_t{1} << n_surv_slots;
    compact_to_full.assign(n_csub, 0u);
    for (size_t cm = 1; cm < n_csub; ++cm) {
        const int lsb = std::countr_zero(cm);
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
            f0[t_mask] = static_cast<double>(std::popcount(t_mask)) * log_h_unobs;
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
                log_phi[u_mask] = static_cast<double>(std::popcount(u_mask)) * hj + td_row[u_mask];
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
                    log_phi[u_mask] = static_cast<double>(std::popcount(u_mask)) * hj + td_row[u_mask];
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
    double kappa_l,
    double eps,
    double eps_stab,
    double biomass,
    double eta_l,
    const double* allele_freqs,
    bool unobs_surv_allowed,
    double prune_lam,
    double* grad_p,
    double* grad_kappa_l,
    double* grad_eps,
    double* grad_biomass
) {
    if (num_alleles < 1) return 0.0;
    const double b_val = std::max(biomass, kMinPosFloor);
    const double eta = std::max(eta_l, kMinPosFloor);

    // Zero-read locus: exact Poisson all-dropout probability exp(-B * eta * sum p_k).
    if (total <= 0) {
        double p_sum = 0.0;
        for (int k = 0; k < coi; ++k) {
            const double pk = std::max(p[k], kMinPosFloor);
            p_sum += pk;
            if (grad_p != nullptr) grad_p[k] += -b_val * eta;
        }
        if (grad_biomass != nullptr) *grad_biomass += -eta * p_sum;
        return -b_val * eta * p_sum;
    }

    const bool want_grad = (
        grad_p != nullptr || grad_kappa_l != nullptr ||
        grad_eps != nullptr || grad_biomass != nullptr
    );

    thread_local DropoutSampleCtx vc;
    vc.build(counts, total, num_alleles, panel_alleles, coi, p, kappa_l, eps, eps_stab, b_val, eta, prune_lam, want_grad);

    thread_local std::vector<double> h_prior, log_h_obs;
    double h_outside = 0.0;
    build_panel_allele_prior(num_alleles, vc.m_eff, allele_freqs, h_prior, h_outside);
    log_h_obs.assign(vc.num_pos, kNegInf);
    for (int j = 0; j < vc.num_pos; ++j) {
        const double h = h_prior[vc.pos_alleles[j]];
        log_h_obs[j] = (h > 0.0) ? std::log(h) : kNegInf;
    }
    double h_unobs_surv = 0.0;
    if (unobs_surv_allowed) {
        h_unobs_surv = h_outside;
        for (int a = 0; a < num_alleles; ++a) {
            if (vc.allele_to_pos[a] < 0) h_unobs_surv += h_prior[a];
        }
    }

    const int n_surv = static_cast<int>(vc.surv_masks.size());
    thread_local std::vector<double> log_g_s, pi_s, w_csub;
    thread_local std::vector<uint32_t> c2f_one;
    thread_local std::vector<double> td_one, tder_one;
    thread_local std::vector<std::vector<uint32_t>> c2f_all;
    thread_local std::vector<std::vector<double>> td_all, tder_all;
    thread_local std::vector<int> n_slots_all;
    thread_local std::vector<double> f_layers, log_phi, b_cur, b_prev;

    log_g_s.assign(n_surv, kNegInf);
    if (want_grad) {
        if (static_cast<int>(c2f_all.size()) < n_surv) {
            c2f_all.resize(n_surv);
            td_all.resize(n_surv);
            tder_all.resize(n_surv);
        }
        n_slots_all.assign(n_surv, 0);
    }

    double max_lg = kNegInf;
    for (int sid = 0; sid < n_surv; ++sid) {
        int n_slots = 0;
        if (want_grad) {
            build_compact_surv_map(vc.surv_masks[sid], coi, n_slots, c2f_all[sid]);
            n_slots_all[sid] = n_slots;
            vc.build_surv_delta_table(sid, c2f_all[sid], true, td_all[sid], tder_all[sid]);
        } else {
            build_compact_surv_map(vc.surv_masks[sid], coi, n_slots, c2f_one);
            vc.build_surv_delta_table(sid, c2f_one, false, td_one, tder_one);
        }
        const auto& td_ref = want_grad ? td_all[sid] : td_one;
        const double lg = dropout_dp_for_surv(
            vc, sid, n_slots, td_ref, log_h_obs, h_unobs_surv,
            false, 0.0, nullptr, f_layers, log_phi, b_cur, b_prev
        );
        log_g_s[sid] = lg;
        if (lg > max_lg) max_lg = lg;
    }

    if (max_lg == kNegInf) return kNegInf;

    double sum_e = 0.0;
    pi_s.assign(n_surv, 0.0);
    for (int sid = 0; sid < n_surv; ++sid) {
        if (log_g_s[sid] != kNegInf) {
            const double diff = log_g_s[sid] - max_lg;
            if (diff > kDpExpCutoff) {
                const double e = std::exp(diff);
                pi_s[sid] = e;
                sum_e += e;
            }
        }
    }
    const double ll = max_lg + std::log(sum_e);

    if (want_grad) {
        const double inv_sum = 1.0 / sum_e;
        double acc_surv[kMaxPhasedCoi]{};
        double acc_gw[kMaxPhasedCoi]{};
        double gk = 0.0, ge = 0.0;
        for (int sid = 0; sid < n_surv; ++sid) {
            const double ps = pi_s[sid] * inv_sum;
            if (ps == 0.0) continue;
            w_csub.assign(static_cast<size_t>(vc.num_pos) * c2f_all[sid].size(), 0.0);
            dropout_dp_for_surv(
                vc, sid, n_slots_all[sid], td_all[sid], log_h_obs, h_unobs_surv,
                true, ps, &w_csub, f_layers, log_phi, b_cur, b_prev
            );
            vc.accumulate_surv_grads(sid, ps, c2f_all[sid], tder_all[sid], w_csub, acc_surv, acc_gw, gk, ge);
        }
        vc.finalize_p_biomass_grads(p, acc_surv, acc_gw, grad_p, grad_biomass);
        if (grad_kappa_l != nullptr) *grad_kappa_l += gk;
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
    const double* kappa,
    double eps,
    double eps_stab,
    double biomass,
    const double* locus_eta,
    const double* allele_freqs,
    bool unobs_surv_allowed,
    double prune_lam,
    double* grad_p,
    double* grad_kappa,
    double* grad_eps,
    double* grad_biomass
) {
    if (grad_p != nullptr) std::memset(grad_p, 0, sizeof(double) * coi);
    if (grad_kappa != nullptr) std::memset(grad_kappa, 0, sizeof(double) * num_loci);
    if (grad_eps != nullptr) *grad_eps = 0.0;
    if (grad_biomass != nullptr) *grad_biomass = 0.0;

    double total_ll = 0.0;
    for (int l = 0; l < num_loci; ++l) {
        if (obs_active != nullptr && !obs_active[l]) continue;
        const int a_l = locus_lengths[l];
        const double m_l = (panel_alleles != nullptr) ? panel_alleles[l] : static_cast<double>(a_l);
        const double eta_l = (locus_eta != nullptr) ? locus_eta[l] : 1.0;
        const double* af_l = (allele_freqs != nullptr)
            ? (allele_freqs + static_cast<size_t>(l) * max_alleles)
            : nullptr;
        double gk_l = 0.0;
        total_ll += dropout_dp_single_sample_locus_val_grad(
            counts + static_cast<size_t>(l) * max_alleles, totals[l], a_l, m_l, coi,
            p, kappa[l], eps, eps_stab, biomass, eta_l, af_l,
            unobs_surv_allowed, prune_lam,
            grad_p, (grad_kappa != nullptr) ? &gk_l : nullptr, grad_eps, grad_biomass
        );
        if (grad_kappa != nullptr) grad_kappa[l] = gk_l;
    }
    return total_ll;
}

// ===========================================================================
// 3. Exchangeable Balding-Nichols / Polya-Urn Relatedness Exact Subset DP
// ===========================================================================

// For base allele probability h in [0, 1] and within-sample relatedness r in [0, 1):
//   log_psi(h, n; r) = sum_{j=0}^{n-1} log((1 - r) * h + j * r)
//   d_log_psi(h, n; r) / dr = sum_{j=0}^{n-1} (j - h) / ((1 - r) * h + j * r)
//   log_d(s; r) = sum_{u=0}^{s-1} log(1 - r + u * r)
//   d_log_d(s; r) / dr = sum_{u=0}^{s-1} (u - 1) / (1 - r + u * r)
struct UrnLookup {
    int max_n = 0;
    double r = 0.0;
    double omr = 1.0;
    int n_atoms = 0;

    std::vector<double> log_psi;
    std::vector<double> d_log_psi;
    std::vector<double> log_d;
    std::vector<double> d_log_d;

    void build(const std::vector<double>& atom_h, int max_n_in, double r_in, bool want_grad) {
        max_n = std::max(0, max_n_in);
        r = std::clamp(r_in, 0.0, 1.0 - 1e-12);
        omr = 1.0 - r;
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
        double kappa_in,
        double eps_in,
        double eps_stab_in,
        bool dropout_in,
        double biomass_in,
        double eta_in,
        double prune_lam,
        bool want_grad
    ) {
        dropout_enabled = dropout_in;
        num_alleles = num_alleles_in;
        coi = coi_in;
        total = tot;
        m_eff = std::max(panel_alleles_in, static_cast<double>(std::max(num_alleles_in, 1)));
        if (dropout_enabled) {
            drop.build(crow, tot, num_alleles_in, m_eff, coi_in, p, kappa_in, eps_in, eps_stab_in, biomass_in, eta_in, prune_lam, want_grad);
            num_pos = drop.num_pos;
        } else {
            classic.build(crow, tot, num_alleles_in, m_eff, coi_in, p, kappa_in, eps_in, eps_stab_in, want_grad);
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

inline double urn_dp_for_surv(
    double base_ll,
    int num_pos,
    int n_surv_slots,
    const double* tab_delta,
    const UrnLookup& urn,
    bool has_perp_atom,
    bool unobs_surv_allowed,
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
    if (has_perp_atom && unobs_surv_allowed) {
        for (uint32_t t_mask = 1; t_mask < n_q; ++t_mask) {
            f0[t_mask] = urn.lp(num_pos, std::popcount(t_mask));
        }
    } else {
        std::fill(f0 + 1, f0 + n_q, kNegInf);
    }

    for (int j = 0; j < num_pos; ++j) {
        const double* td_row = tab_delta + static_cast<size_t>(j) * n_q;
        log_phi[0] = 0.0;
        for (uint32_t u_mask = 1; u_mask < n_q; ++u_mask) {
            const double lpu = urn.lp(j, std::popcount(u_mask));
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
                const double lpu = urn.lp(j, std::popcount(u_mask));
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
                                    *grad_r_accum += w * urn.dlp(j, std::popcount(u_mask));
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
            if (has_perp_atom && unobs_surv_allowed) {
                const double* f0_ptr = f_layers.data();
                for (uint32_t t_mask = 1; t_mask < n_q; ++t_mask) {
                    if (f0_ptr[t_mask] != kNegInf && b_cur[t_mask] != kNegInf) {
                        const double lj = f0_ptr[t_mask] + b_cur[t_mask] - log_z;
                        if (lj > kDpExpCutoff) {
                            *grad_r_accum += outer_weight * std::exp(lj) * urn.dlp(num_pos, std::popcount(t_mask));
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
    double kappa_l,
    double eps,
    double eps_stab,
    bool dropout_enabled,
    double biomass,
    double eta_l,
    double r_ibd,
    const double* allele_freqs,
    bool unobs_surv_allowed,
    double prune_lam,
    double* grad_p,
    double* grad_kappa_l,
    double* grad_eps,
    double* grad_biomass,
    double* grad_r
) {
    if (num_alleles < 1) return 0.0;
    const double m_eff = std::max(panel_alleles, static_cast<double>(std::max(num_alleles, 1)));
    if (!dropout_enabled && (total <= 0 || (num_alleles < 2 && m_eff <= 1.0))) return 0.0;

    if (dropout_enabled && total <= 0) {
        const double b_val = std::max(biomass, kMinPosFloor);
        const double eta = std::max(eta_l, kMinPosFloor);
        double p_sum = 0.0;
        for (int k = 0; k < coi; ++k) {
            const double pk = std::max(p[k], kMinPosFloor);
            p_sum += pk;
            if (grad_p != nullptr) grad_p[k] += -b_val * eta;
        }
        if (grad_biomass != nullptr) *grad_biomass += -eta * p_sum;
        return -b_val * eta * p_sum;
    }

    const bool want_grad = (
        grad_p != nullptr || grad_kappa_l != nullptr ||
        grad_eps != nullptr || grad_biomass != nullptr || grad_r != nullptr
    );

    thread_local UrnSampleCtx vc;
    vc.build(counts, total, num_alleles, m_eff, coi, p, kappa_l, eps, eps_stab,
             dropout_enabled, biomass, eta_l, prune_lam, want_grad);

    thread_local std::vector<double> h_prior;
    double h_outside = 0.0;
    build_panel_allele_prior(num_alleles, vc.m_eff, allele_freqs, h_prior, h_outside);

    thread_local std::vector<double> atom_h;
    atom_h.resize(vc.num_pos);
    for (int j = 0; j < vc.num_pos; ++j) {
        const int a = dropout_enabled ? vc.drop.pos_alleles[j] : vc.classic.pos_alleles[j];
        atom_h[j] = h_prior[a];
    }
    double h_unobs = h_outside;
    for (int a = 0; a < num_alleles; ++a) {
        if (vc.allele_to_pos(a) < 0) h_unobs += h_prior[a];
    }
    const bool has_perp = unobs_surv_allowed && (h_unobs > 0.0);
    if (has_perp) atom_h.push_back(h_unobs);

    thread_local UrnLookup urn;
    urn.build(atom_h, coi, r_ibd, want_grad && grad_r != nullptr);

    const int n_surv = vc.n_surv();
    thread_local std::vector<double> log_g_s, pi_s, w_csub;
    thread_local std::vector<uint32_t> c2f_one;
    thread_local std::vector<double> td_one, tder_one;
    thread_local std::vector<std::vector<uint32_t>> c2f_all;
    thread_local std::vector<std::vector<double>> td_all, tder_all;
    thread_local std::vector<int> n_slots_all;
    thread_local std::vector<double> f_layers, log_phi, b_cur, b_prev;

    log_g_s.assign(n_surv, kNegInf);
    if (want_grad) {
        if (dropout_enabled && static_cast<int>(c2f_all.size()) < n_surv) {
            c2f_all.resize(n_surv);
            td_all.resize(n_surv);
            tder_all.resize(n_surv);
        }
        n_slots_all.assign(n_surv, 0);
    }

    double max_lg = kNegInf;
    for (int sid = 0; sid < n_surv; ++sid) {
        int n_slots = coi;
        const double* td_ptr = vc.classic.tab_delta.data();
        if (dropout_enabled) {
            if (want_grad) {
                build_compact_surv_map(vc.surv_mask(sid), coi, n_slots, c2f_all[sid]);
                vc.drop.build_surv_delta_table(sid, c2f_all[sid], true, td_all[sid], tder_all[sid]);
                td_ptr = td_all[sid].data();
            } else {
                build_compact_surv_map(vc.surv_mask(sid), coi, n_slots, c2f_one);
                vc.drop.build_surv_delta_table(sid, c2f_one, false, td_one, tder_one);
                td_ptr = td_one.data();
            }
        }
        if (want_grad) n_slots_all[sid] = n_slots;
        const double lg = urn_dp_for_surv(
            vc.base_ll(sid), vc.num_pos, n_slots, td_ptr, urn,
            has_perp, unobs_surv_allowed, false, 0.0, nullptr, nullptr,
            f_layers, log_phi, b_cur, b_prev
        );
        log_g_s[sid] = lg;
        if (lg > max_lg) max_lg = lg;
    }

    if (max_lg == kNegInf) return kNegInf;

    double sum_e = 0.0;
    pi_s.assign(n_surv, 0.0);
    for (int sid = 0; sid < n_surv; ++sid) {
        if (log_g_s[sid] != kNegInf) {
            const double diff = log_g_s[sid] - max_lg;
            if (diff > kDpExpCutoff) {
                const double e = std::exp(diff);
                pi_s[sid] = e;
                sum_e += e;
            }
        }
    }
    const double ll = max_lg + std::log(sum_e);

    if (want_grad) {
        const double inv_sum = 1.0 / sum_e;
        double acc_surv[kMaxPhasedCoi]{};
        double acc_gw[kMaxPhasedCoi]{};
        double gk = 0.0, ge = 0.0, gr = 0.0;
        for (int sid = 0; sid < n_surv; ++sid) {
            const double ps = pi_s[sid] * inv_sum;
            if (ps == 0.0) continue;
            const double* td_ptr = dropout_enabled ? td_all[sid].data() : vc.classic.tab_delta.data();
            const size_t n_csub = dropout_enabled ? c2f_all[sid].size() : vc.classic.n_sub;
            w_csub.assign(static_cast<size_t>(vc.num_pos) * n_csub, 0.0);
            urn_dp_for_surv(
                vc.base_ll(sid), vc.num_pos, n_slots_all[sid], td_ptr, urn,
                has_perp, unobs_surv_allowed, true, ps, &w_csub,
                (grad_r != nullptr) ? &gr : nullptr,
                f_layers, log_phi, b_cur, b_prev
            );
            if (dropout_enabled) {
                vc.drop.accumulate_surv_grads(sid, ps, c2f_all[sid], tder_all[sid], w_csub, acc_surv, acc_gw, gk, ge);
            } else {
                vc.classic.accumulate_grads(w_csub, grad_p, grad_kappa_l, grad_eps);
            }
        }
        if (dropout_enabled) {
            vc.drop.finalize_p_biomass_grads(p, acc_surv, acc_gw, grad_p, grad_biomass);
            if (grad_kappa_l != nullptr) *grad_kappa_l += gk;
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
    const double* kappa,
    double eps,
    double eps_stab,
    bool dropout_enabled,
    double biomass,
    const double* locus_eta,
    double r_ibd,
    const double* allele_freqs,
    bool unobs_surv_allowed,
    double prune_lam,
    double* grad_p,
    double* grad_kappa,
    double* grad_eps,
    double* grad_biomass,
    double* grad_r
) {
    if (grad_p != nullptr) std::memset(grad_p, 0, sizeof(double) * coi);
    if (grad_kappa != nullptr) std::memset(grad_kappa, 0, sizeof(double) * num_loci);
    if (grad_eps != nullptr) *grad_eps = 0.0;
    if (grad_biomass != nullptr) *grad_biomass = 0.0;
    if (grad_r != nullptr) *grad_r = 0.0;

    double total_ll = 0.0;
    for (int l = 0; l < num_loci; ++l) {
        if (obs_active != nullptr && !obs_active[l]) continue;
        const int a_l = locus_lengths[l];
        const double m_l = (panel_alleles != nullptr) ? panel_alleles[l] : static_cast<double>(a_l);
        const double eta_l = (locus_eta != nullptr) ? locus_eta[l] : 1.0;
        const double* af_l = (allele_freqs != nullptr)
            ? (allele_freqs + static_cast<size_t>(l) * max_alleles)
            : nullptr;
        double gk_l = 0.0;
        total_ll += relatedness_dp_single_sample_locus_val_grad(
            counts + static_cast<size_t>(l) * max_alleles, totals[l], a_l, m_l, coi,
            p, kappa[l], eps, eps_stab, dropout_enabled, biomass, eta_l, r_ibd,
            af_l, unobs_surv_allowed, prune_lam,
            grad_p, (grad_kappa != nullptr) ? &gk_l : nullptr, grad_eps, grad_biomass, grad_r
        );
        if (grad_kappa != nullptr) grad_kappa[l] = gk_l;
    }
    return total_ll;
}

}  // namespace phased
}  // namespace moire

#endif  // MOIRE_PHASED_SUBSET_DP_H
