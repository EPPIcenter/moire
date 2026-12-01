#pragma once

#ifndef BLOCK_NUTS_H_
#define BLOCK_NUTS_H_

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

// Standalone dynamic multinomial No-U-Turn Sampler (NUTS) for inner Gibbs
// blocks, with Hoffman-Gelman dual averaging and three-phase expanding
// Welford block-dense mass matrix adaptation.
//
// Adaptation runs strictly while iteration < burnin; at iteration >= burnin
// every adaptive quantity (step size, mass matrix, Welford and dual-averaging
// accumulators) is frozen so the kernel is time-homogeneous and exact window
// resumption holds across checkpoints.
namespace block_nuts
{

// Dual-averaging hyperparameters (Hoffman & Gelman 2014).
inline constexpr double da_gamma = 0.05;
inline constexpr double da_t0 = 10.0;
inline constexpr double da_kappa = 0.75;

// Warmup schedule fractions and minimum sizes: initial step-size buffer,
// expanding mass-adaptation windows, and terminal step-size buffer.
inline constexpr int min_burnin_for_windows = 50;
inline constexpr double init_buffer_fraction = 0.15;
inline constexpr double term_buffer_fraction = 0.15;
inline constexpr int min_init_buffer = 15;
inline constexpr int min_term_buffer = 20;
inline constexpr int initial_mass_window = 25;
inline constexpr int min_welford_samples = 5;

// Shrinkage and bounds for Welford inverse-mass estimates so every metric
// stays strictly positive definite across iterations.
inline constexpr double var_shrink_prior_weight = 5.0;
inline constexpr double var_shrink_prior_value = 1e-3;
inline constexpr double min_inv_mass = 1e-5;
inline constexpr double max_inv_mass = 1e4;
inline constexpr double max_abs_block_corr = 0.95;
inline constexpr double chol_diag_floor = 1e-12;
inline constexpr double var_denom_floor = 1e-18;
// Minimum window draws before enabling off-diagonal correlations in an
// m-dimensional dense block, and correlation shrinkage toward diagonal.
inline constexpr int min_dense_block_samples = 25;
inline constexpr int dense_block_samples_per_dim = 4;
inline constexpr double dense_block_corr_shrink_per_dim = 2.0;

// Leapfrog and energy guards.
inline constexpr double default_min_step_size = 1e-5;
inline constexpr double default_max_step_size = 5.0;
inline constexpr double default_divergence_threshold = 1000.0;
inline constexpr double max_exp_delta_h = 700.0;
inline constexpr int max_step_search_iters = 30;
inline constexpr double step_search_accept_target = 0.5;
// Cap on the initial step-size heuristic so early warmup starts at a moderate
// leapfrog scale before dual averaging settles.
inline constexpr double step_search_max_step = 2.0;

inline double log_add_exp(double a, double b) noexcept
{
    const double neg_inf = -std::numeric_limits<double>::infinity();
    if (a == neg_inf)
    {
        return b;
    }
    if (b == neg_inf)
    {
        return a;
    }
    const double hi = std::max(a, b);
    const double lo = std::min(a, b);
    return hi + std::log1p(std::exp(lo - hi));
}

struct DenseMassBlock
{
    std::vector<int> idx{};       // coordinate indices in q (size m)
    std::vector<double> inv_m{};  // m x m symmetric SPD inverse mass M_b^{-1}
    std::vector<double> chol{};   // m x m lower Cholesky L: L L^T = M_b^{-1}
    std::vector<double> w_mean{}; // Welford mean (size m)
    std::vector<double> w_cmat{}; // Welford unnormalized covariance (m x m)
    bool is_dense{false};
};

struct BlockMassMatrix
{
    int dim{0};
    std::vector<int> diag_idx{};
    std::vector<double> inv_mass_diag{};
    std::vector<double> sqrt_mass_diag{};
    std::vector<DenseMassBlock> blocks{};

    void init(int d, const std::vector<std::vector<int>> &block_defs)
    {
        dim = d;
        inv_mass_diag.assign(d, 1.0);
        sqrt_mass_diag.assign(d, 1.0);
        blocks.clear();
        std::vector<char> in_block(d, 0);
        for (const auto &bdef : block_defs)
        {
            if (bdef.size() < 2)
            {
                continue;
            }
            bool valid = true;
            for (const int c : bdef)
            {
                if (c < 0 || c >= d || in_block[c])
                {
                    valid = false;
                    break;
                }
            }
            if (!valid)
            {
                continue;
            }
            DenseMassBlock blk;
            blk.idx = bdef;
            const std::size_t m = bdef.size();
            blk.inv_m.assign(m * m, 0.0);
            blk.chol.assign(m * m, 0.0);
            for (std::size_t i = 0; i < m; ++i)
            {
                blk.inv_m[i * m + i] = 1.0;
                blk.chol[i * m + i] = 1.0;
                in_block[bdef[i]] = 1;
            }
            blk.w_mean.assign(m, 0.0);
            blk.w_cmat.assign(m * m, 0.0);
            blk.is_dense = false;
            blocks.push_back(std::move(blk));
        }
        diag_idx.clear();
        for (int c = 0; c < d; ++c)
        {
            if (!in_block[c])
            {
                diag_idx.push_back(c);
            }
        }
    }

    static bool cholesky_lower(const double *a, double *l, int m) noexcept
    {
        std::fill(l, l + static_cast<std::size_t>(m) * m, 0.0);
        for (int i = 0; i < m; ++i)
        {
            for (int j = 0; j <= i; ++j)
            {
                double s = a[static_cast<std::size_t>(i) * m + j];
                for (int k = 0; k < j; ++k)
                {
                    s -= l[static_cast<std::size_t>(i) * m + k] *
                         l[static_cast<std::size_t>(j) * m + k];
                }
                if (i == j)
                {
                    if (!(s > chol_diag_floor))
                    {
                        return false;
                    }
                    l[static_cast<std::size_t>(i) * m + i] = std::sqrt(s);
                }
                else
                {
                    l[static_cast<std::size_t>(i) * m + j] =
                        s / l[static_cast<std::size_t>(j) * m + j];
                }
            }
        }
        return true;
    }

    void reset_block_welford() noexcept
    {
        for (auto &blk : blocks)
        {
            std::fill(blk.w_mean.begin(), blk.w_mean.end(), 0.0);
            std::fill(blk.w_cmat.begin(), blk.w_cmat.end(), 0.0);
        }
    }

    void update_block_welford(const double *q, int n,
                              std::vector<double> &buf1,
                              std::vector<double> &buf2) noexcept
    {
        const double inv_n = 1.0 / static_cast<double>(n);
        for (auto &blk : blocks)
        {
            const int m = static_cast<int>(blk.idx.size());
            if (static_cast<int>(buf1.size()) < m)
            {
                buf1.resize(m);
                buf2.resize(m);
            }
            for (int i = 0; i < m; ++i)
            {
                const double qi = q[blk.idx[i]];
                buf1[i] = qi - blk.w_mean[i];
                blk.w_mean[i] += buf1[i] * inv_n;
                buf2[i] = qi - blk.w_mean[i];
            }
            for (int i = 0; i < m; ++i)
            {
                const double di = buf1[i];
                double *row =
                    blk.w_cmat.data() + static_cast<std::size_t>(i) * m;
                for (int j = 0; j < m; ++j)
                {
                    row[j] += di * buf2[j];
                }
            }
        }
    }

    void adapt_from_welford(int n, const double *diag_m2,
                            std::vector<double> &vars,
                            std::vector<double> &sds) noexcept
    {
        const double nd = static_cast<double>(n);
        const double shrink_v = nd / (nd + var_shrink_prior_weight);
        const double prior_v = (var_shrink_prior_weight /
                                (nd + var_shrink_prior_weight)) *
                               var_shrink_prior_value;

        for (const int d : diag_idx)
        {
            double var_d = diag_m2[d] / static_cast<double>(n - 1);
            var_d = std::clamp(shrink_v * var_d + prior_v, min_inv_mass,
                               max_inv_mass);
            inv_mass_diag[d] = var_d;
            sqrt_mass_diag[d] = std::sqrt(1.0 / var_d);
        }

        for (auto &blk : blocks)
        {
            const int m = static_cast<int>(blk.idx.size());
            if (static_cast<int>(vars.size()) < m)
            {
                vars.resize(m);
                sds.resize(m);
            }
            for (int i = 0; i < m; ++i)
            {
                const double s_ii =
                    blk.w_cmat[static_cast<std::size_t>(i) * m + i] /
                    static_cast<double>(n - 1);
                const double v_i = std::clamp(shrink_v * s_ii + prior_v,
                                              min_inv_mass, max_inv_mass);
                vars[i] = v_i;
                sds[i] = std::sqrt(v_i);
            }
            // Enable dense off-diagonals once the window holds enough draws
            // to estimate m * (m - 1) / 2 correlations reliably.
            const bool enable_dense =
                (n >= std::max(min_dense_block_samples,
                               dense_block_samples_per_dim * m));
            bool chol_ok = false;
            if (enable_dense)
            {
                const double corr_shrink =
                    nd / (nd + dense_block_corr_shrink_per_dim *
                                   static_cast<double>(m));
                for (int i = 0; i < m; ++i)
                {
                    blk.inv_m[static_cast<std::size_t>(i) * m + i] = vars[i];
                    const double raw_ii =
                        blk.w_cmat[static_cast<std::size_t>(i) * m + i];
                    for (int j = i + 1; j < m; ++j)
                    {
                        const double raw_jj =
                            blk.w_cmat[static_cast<std::size_t>(j) * m + j];
                        double r_ij = 0.0;
                        if (raw_ii > var_denom_floor &&
                            raw_jj > var_denom_floor)
                        {
                            const double raw_ij =
                                0.5 *
                                (blk.w_cmat[static_cast<std::size_t>(i) * m +
                                            j] +
                                 blk.w_cmat[static_cast<std::size_t>(j) * m +
                                            i]);
                            r_ij = std::clamp(
                                raw_ij / std::sqrt(raw_ii * raw_jj),
                                -max_abs_block_corr, max_abs_block_corr);
                        }
                        const double cov_ij =
                            corr_shrink * r_ij * sds[i] * sds[j];
                        blk.inv_m[static_cast<std::size_t>(i) * m + j] = cov_ij;
                        blk.inv_m[static_cast<std::size_t>(j) * m + i] = cov_ij;
                    }
                }
                chol_ok = cholesky_lower(blk.inv_m.data(), blk.chol.data(), m);
            }
            if (chol_ok)
            {
                blk.is_dense = true;
            }
            else
            {
                std::fill(blk.inv_m.begin(), blk.inv_m.end(), 0.0);
                std::fill(blk.chol.begin(), blk.chol.end(), 0.0);
                for (int i = 0; i < m; ++i)
                {
                    blk.inv_m[static_cast<std::size_t>(i) * m + i] = vars[i];
                    blk.chol[static_cast<std::size_t>(i) * m + i] = sds[i];
                }
                blk.is_dense = false;
            }
        }
    }

    // Draw p ~ N(0, M) and return kinetic energy K = 0.5 * p^T M^{-1} p.
    template <typename NormalFn>
    double sample_momentum(double *p_out, NormalFn &&normal01,
                           std::vector<double> &z_blk,
                           std::vector<double> &pb) const
    {
        double k0 = 0.0;
        for (const int d : diag_idx)
        {
            const double z = normal01();
            p_out[d] = sqrt_mass_diag[d] * z;
            k0 += 0.5 * z * z;
        }
        for (const auto &blk : blocks)
        {
            const int m = static_cast<int>(blk.idx.size());
            if (static_cast<int>(z_blk.size()) < m)
            {
                z_blk.resize(m);
                pb.resize(m);
            }
            for (int i = 0; i < m; ++i)
            {
                z_blk[i] = normal01();
                k0 += 0.5 * z_blk[i] * z_blk[i];
            }
            if (!blk.is_dense)
            {
                for (int i = 0; i < m; ++i)
                {
                    p_out[blk.idx[i]] =
                        z_blk[i] / blk.chol[static_cast<std::size_t>(i) * m + i];
                }
            }
            else
            {
                // Solve L^T pb = z_blk so Cov(pb) = L^{-T} L^{-1} = M_b.
                for (int i = m - 1; i >= 0; --i)
                {
                    double s = z_blk[i];
                    for (int j = i + 1; j < m; ++j)
                    {
                        s -= blk.chol[static_cast<std::size_t>(j) * m + i] *
                             pb[j];
                    }
                    pb[i] = s / blk.chol[static_cast<std::size_t>(i) * m + i];
                }
                for (int i = 0; i < m; ++i)
                {
                    p_out[blk.idx[i]] = pb[i];
                }
            }
        }
        return k0;
    }

    // Leapfrog position update: q_out = q_in + eps * (M^{-1} p_half).
    void apply_inv_mass_step(const double *q_in, const double *p_half,
                             double eps, double *q_out,
                             std::vector<double> &pb) const noexcept
    {
        for (const int d : diag_idx)
        {
            q_out[d] = q_in[d] + eps * inv_mass_diag[d] * p_half[d];
        }
        for (const auto &blk : blocks)
        {
            const int m = static_cast<int>(blk.idx.size());
            if (!blk.is_dense)
            {
                for (int i = 0; i < m; ++i)
                {
                    const int d = blk.idx[i];
                    q_out[d] =
                        q_in[d] +
                        eps * blk.inv_m[static_cast<std::size_t>(i) * m + i] *
                            p_half[d];
                }
            }
            else
            {
                if (static_cast<int>(pb.size()) < m)
                {
                    pb.resize(m);
                }
                for (int i = 0; i < m; ++i)
                {
                    pb[i] = p_half[blk.idx[i]];
                }
                for (int i = 0; i < m; ++i)
                {
                    const double *row =
                        blk.inv_m.data() + static_cast<std::size_t>(i) * m;
                    double v = 0.0;
                    for (int j = 0; j < m; ++j)
                    {
                        v += row[j] * pb[j];
                    }
                    const int d = blk.idx[i];
                    q_out[d] = q_in[d] + eps * v;
                }
            }
        }
    }

    // Kinetic energy K(p) = 0.5 * p^T M^{-1} p = 0.5 * ||L^T p||^2.
    double kinetic_energy(const double *p,
                          std::vector<double> &pb) const noexcept
    {
        double ke = 0.0;
        for (const int d : diag_idx)
        {
            ke += 0.5 * inv_mass_diag[d] * p[d] * p[d];
        }
        for (const auto &blk : blocks)
        {
            const int m = static_cast<int>(blk.idx.size());
            if (!blk.is_dense)
            {
                for (int i = 0; i < m; ++i)
                {
                    const double pi = p[blk.idx[i]];
                    ke += 0.5 *
                          blk.inv_m[static_cast<std::size_t>(i) * m + i] * pi *
                          pi;
                }
            }
            else
            {
                if (static_cast<int>(pb.size()) < m)
                {
                    pb.resize(m);
                }
                for (int i = 0; i < m; ++i)
                {
                    pb[i] = p[blk.idx[i]];
                }
                for (int i = 0; i < m; ++i)
                {
                    double acc = 0.0;
                    for (int j = i; j < m; ++j)
                    {
                        acc += blk.chol[static_cast<std::size_t>(j) * m + i] *
                               pb[j];
                    }
                    ke += 0.5 * acc * acc;
                }
            }
        }
        return ke;
    }

    // Generalized NUTS U-turn check:
    // (M^{-1} rho) . p_plus <= 0 || (M^{-1} rho) . p_minus <= 0.
    bool check_uturn(const double *rho, const double *p_minus,
                     const double *p_plus,
                     std::vector<double> &rb) const noexcept
    {
        double dot_plus = 0.0;
        double dot_minus = 0.0;
        for (const int d : diag_idx)
        {
            const double v_rho = inv_mass_diag[d] * rho[d];
            dot_plus += v_rho * p_plus[d];
            dot_minus += v_rho * p_minus[d];
        }
        for (const auto &blk : blocks)
        {
            const int m = static_cast<int>(blk.idx.size());
            if (!blk.is_dense)
            {
                for (int i = 0; i < m; ++i)
                {
                    const int d = blk.idx[i];
                    const double v_rho =
                        blk.inv_m[static_cast<std::size_t>(i) * m + i] * rho[d];
                    dot_plus += v_rho * p_plus[d];
                    dot_minus += v_rho * p_minus[d];
                }
            }
            else
            {
                if (static_cast<int>(rb.size()) < m)
                {
                    rb.resize(m);
                }
                for (int i = 0; i < m; ++i)
                {
                    rb[i] = rho[blk.idx[i]];
                }
                for (int i = 0; i < m; ++i)
                {
                    const double *row =
                        blk.inv_m.data() + static_cast<std::size_t>(i) * m;
                    double v_rho = 0.0;
                    for (int j = 0; j < m; ++j)
                    {
                        v_rho += row[j] * rb[j];
                    }
                    const int d = blk.idx[i];
                    dot_plus += v_rho * p_plus[d];
                    dot_minus += v_rho * p_minus[d];
                }
            }
        }
        return (dot_plus <= 0.0) || (dot_minus <= 0.0);
    }

    // Generalized NUTS U-turn check for momentum sum (rho_a + p_b), used for
    // cross-boundary subtree checks without allocating a summed momentum buffer.
    bool check_uturn_sum(const double *rho_a, const double *p_b,
                         const double *p_minus, const double *p_plus,
                         std::vector<double> &rb) const noexcept
    {
        double dot_plus = 0.0;
        double dot_minus = 0.0;
        for (const int d : diag_idx)
        {
            const double v_rho = inv_mass_diag[d] * (rho_a[d] + p_b[d]);
            dot_plus += v_rho * p_plus[d];
            dot_minus += v_rho * p_minus[d];
        }
        for (const auto &blk : blocks)
        {
            const int m = static_cast<int>(blk.idx.size());
            if (!blk.is_dense)
            {
                for (int i = 0; i < m; ++i)
                {
                    const int d = blk.idx[i];
                    const double v_rho =
                        blk.inv_m[static_cast<std::size_t>(i) * m + i] *
                        (rho_a[d] + p_b[d]);
                    dot_plus += v_rho * p_plus[d];
                    dot_minus += v_rho * p_minus[d];
                }
            }
            else
            {
                if (static_cast<int>(rb.size()) < m)
                {
                    rb.resize(m);
                }
                for (int i = 0; i < m; ++i)
                {
                    const int d = blk.idx[i];
                    rb[i] = rho_a[d] + p_b[d];
                }
                for (int i = 0; i < m; ++i)
                {
                    const double *row =
                        blk.inv_m.data() + static_cast<std::size_t>(i) * m;
                    double v_rho = 0.0;
                    for (int j = 0; j < m; ++j)
                    {
                        v_rho += row[j] * rb[j];
                    }
                    const int d = blk.idx[i];
                    dot_plus += v_rho * p_plus[d];
                    dot_minus += v_rho * p_minus[d];
                }
            }
        }
        return (dot_plus <= 0.0) || (dot_minus <= 0.0);
    }
};

struct BlockNutsConfig
{
    int max_tree_depth{4};
    double target_accept_prob{0.8};
    double initial_step_size{0.1};
    double min_step_size{1e-5};
    double max_step_size{5.0};
    double divergence_threshold{default_divergence_threshold};
};

// Persistent primary state of one NUTS block, serialized in checkpoints.
struct BlockNutsState
{
    int dim{0};
    int burnin_steps{0};
    bool initialized{false};
    bool frozen{false};

    double step_size{0.1};
    double mu_da{0.0};
    double log_step_bar{0.0};
    double h_bar{0.0};
    int da_iter{0};

    int init_buffer{0};
    std::vector<int> window_ends{};
    int win_ptr{0};
    int welford_n{0};
    std::vector<double> welford_mean{};
    std::vector<double> welford_m2{};
    BlockMassMatrix metric{};

    // Sampling & burn-in diagnostics.
    int attempts{0};
    int accepts{0};
    double accept_stat_sum{0.0};
    int divergences{0};
    int burnin_divergences{0};
    int infeasible_starts{0};
    long long total_leapfrog_steps{0};
    int max_depth_hits{0};

    void init(int d, int burnin,
              const std::vector<std::vector<int>> &block_defs,
              double initial_step = 0.1)
    {
        dim = d;
        burnin_steps = std::max(0, burnin);
        initialized = false;
        frozen = (burnin_steps == 0);

        step_size = initial_step;
        mu_da = std::log(10.0 * initial_step);
        log_step_bar = std::log(initial_step);
        h_bar = 0.0;
        da_iter = 0;

        init_buffer = 0;
        window_ends.clear();
        if (burnin_steps >= min_burnin_for_windows)
        {
            init_buffer = std::max(
                min_init_buffer,
                static_cast<int>(init_buffer_fraction * burnin_steps));
            const int term_buffer = std::max(
                min_term_buffer,
                static_cast<int>(term_buffer_fraction * burnin_steps));
            const int mass_end =
                std::max(init_buffer + 10, burnin_steps - term_buffer);
            int cur = init_buffer;
            int win = initial_mass_window;
            while (cur < mass_end)
            {
                const int nxt = cur + win;
                if (nxt + win > mass_end)
                {
                    window_ends.push_back(mass_end);
                    break;
                }
                window_ends.push_back(nxt);
                cur = nxt;
                win *= 2;
            }
        }
        win_ptr = 0;
        welford_n = 0;
        welford_mean.assign(d, 0.0);
        welford_m2.assign(d, 0.0);
        metric.init(d, block_defs);

        attempts = 0;
        accepts = 0;
        accept_stat_sum = 0.0;
        divergences = 0;
        burnin_divergences = 0;
        infeasible_starts = 0;
        total_leapfrog_steps = 0;
        max_depth_hits = 0;
    }
};

struct TreeState
{
    std::vector<double> q_minus, p_minus, g_minus;
    std::vector<double> q_plus, p_plus, g_plus;
    std::vector<double> q_prop;
    double u_prop{0.0};
    std::vector<double> rho;
    double log_sum_weight{-std::numeric_limits<double>::infinity()};
    double accept_stat_sum{0.0};
    int n_proposals{0};
    bool stop{false};
    bool diverging{false};

    void ensure_size(int d)
    {
        q_minus.resize(d);
        p_minus.resize(d);
        g_minus.resize(d);
        q_plus.resize(d);
        p_plus.resize(d);
        g_plus.resize(d);
        q_prop.resize(d);
        rho.resize(d);
    }
};

// Reusable scratch buffers for BlockNuts::step (non-state, never serialized).
// tree_stack holds max_tree_depth + 1 preallocated TreeState slots so
// build_tree and step perform zero heap allocations during leapfrog integration.
struct BlockNutsScratch
{
    std::vector<double> g0, p0;
    std::vector<double> q_minus, p_minus, g_minus;
    std::vector<double> q_plus, p_plus, g_plus;
    std::vector<double> rho;
    std::vector<double> search_p0, search_q1, search_p1, search_g1;
    std::vector<double> blk_buf1, blk_buf2;
    std::vector<TreeState> tree_stack{};

    void ensure_buffers(int max_depth, int d)
    {
        g0.resize(d);
        p0.resize(d);
        q_minus.resize(d);
        p_minus.resize(d);
        g_minus.resize(d);
        q_plus.resize(d);
        p_plus.resize(d);
        g_plus.resize(d);
        rho.resize(d);
        const std::size_t needed =
            static_cast<std::size_t>(std::max(0, max_depth)) + 1;
        if (tree_stack.size() < needed)
        {
            tree_stack.resize(needed);
        }
        for (std::size_t level = 0; level < needed; ++level)
        {
            tree_stack[level].ensure_size(d);
        }
    }
};

template <typename EvalFn, typename NormalFn>
inline double find_reasonable_step_size(const double *q, const double *g,
                                        double u0,
                                        const BlockMassMatrix &metric,
                                        EvalFn &&eval_fn, NormalFn &&normal01,
                                        const BlockNutsConfig &cfg,
                                        BlockNutsScratch &sc)
{
    const int d = metric.dim;
    if (d <= 0)
    {
        return cfg.initial_step_size;
    }
    sc.search_p0.resize(d);
    sc.search_q1.resize(d);
    sc.search_p1.resize(d);
    sc.search_g1.resize(d);

    const double k0 = metric.sample_momentum(sc.search_p0.data(), normal01,
                                             sc.blk_buf1, sc.blk_buf2);
    const double h0 = u0 + k0;

    auto leapfrog_dh = [&](double eps) -> double {
        for (int i = 0; i < d; ++i)
        {
            sc.search_p1[i] = sc.search_p0[i] - 0.5 * eps * g[i];
        }
        metric.apply_inv_mass_step(q, sc.search_p1.data(), eps,
                                   sc.search_q1.data(), sc.blk_buf1);
        const double u1 = eval_fn(sc.search_q1.data(), sc.search_g1.data());
        if (!std::isfinite(u1))
        {
            return std::numeric_limits<double>::infinity();
        }
        for (int i = 0; i < d; ++i)
        {
            if (!std::isfinite(sc.search_g1[i]))
            {
                return std::numeric_limits<double>::infinity();
            }
            sc.search_p1[i] -= 0.5 * eps * sc.search_g1[i];
        }
        const double k1 =
            metric.kinetic_energy(sc.search_p1.data(), sc.blk_buf1);
        return (u1 + k1) - h0;
    };

    const double log_target = std::log(step_search_accept_target);
    double eps = cfg.initial_step_size;
    double dh = leapfrog_dh(eps);
    const int dir = (std::isfinite(dh) && (-dh > log_target)) ? 1 : -1;
    for (int iter = 0; iter < max_step_search_iters; ++iter)
    {
        const bool above = std::isfinite(dh) && (-dh > log_target);
        if ((dir == 1 && !above) || (dir == -1 && above))
        {
            break;
        }
        eps = (dir == 1) ? (eps * 2.0) : (eps * 0.5);
        if (eps < cfg.min_step_size || eps > cfg.max_step_size)
        {
            break;
        }
        dh = leapfrog_dh(eps);
    }
    return std::clamp(eps, cfg.min_step_size,
                      std::min(cfg.max_step_size, step_search_max_step));
}

// Recursive binary subtree builder using depth-indexed scratch slots:
// build_tree(depth, out) writes only to `out` and `sc.tree_stack[0..depth-1]`.
// The caller passes `out` outside that range, so every recursive call operates
// on disjoint preallocated buffers with zero heap allocations.
template <typename EvalFn, typename UniformFn>
inline void build_tree(EvalFn &&eval_fn, UniformFn &&uniform01,
                       const double *q_in, const double *p_in,
                       const double *g_in, int dir, int depth, double step_size,
                       double h0, const BlockMassMatrix &metric,
                       const BlockNutsConfig &cfg, BlockNutsScratch &sc,
                       int &step_counter, TreeState &out)
{
    const int d = metric.dim;
    if (depth == 0)
    {
        const double eps = dir * step_size;
        const double half_eps = 0.5 * eps;
        for (int i = 0; i < d; ++i)
        {
            out.p_minus[i] = p_in[i] - half_eps * g_in[i];
        }
        metric.apply_inv_mass_step(q_in, out.p_minus.data(), eps,
                                   out.q_minus.data(), sc.blk_buf1);
        const double u_new = eval_fn(out.q_minus.data(), out.g_minus.data());
        ++step_counter;

        bool grad_finite = std::isfinite(u_new);
        for (int i = 0; i < d; ++i)
        {
            if (!std::isfinite(out.g_minus[i]))
            {
                grad_finite = false;
            }
            out.p_minus[i] -= half_eps * out.g_minus[i];
        }
        const double k_new =
            grad_finite ? metric.kinetic_energy(out.p_minus.data(), sc.blk_buf1)
                        : std::numeric_limits<double>::infinity();
        std::copy_n(out.q_minus.data(), d, out.q_plus.data());
        std::copy_n(out.p_minus.data(), d, out.p_plus.data());
        std::copy_n(out.g_minus.data(), d, out.g_plus.data());
        std::copy_n(out.q_minus.data(), d, out.q_prop.data());
        out.u_prop = u_new;
        std::copy_n(out.p_minus.data(), d, out.rho.data());

        const double h_new = u_new + k_new;
        const double delta_h = h_new - h0;
        out.diverging = (!grad_finite) || (!std::isfinite(h_new)) ||
                        (delta_h > cfg.divergence_threshold);
        out.stop = out.diverging;
        out.log_sum_weight = out.diverging
                                 ? -std::numeric_limits<double>::infinity()
                                 : (-delta_h);
        out.accept_stat_sum =
            (!std::isfinite(delta_h) || !grad_finite)
                ? 0.0
                : ((delta_h <= 0.0)
                       ? 1.0
                       : std::exp(-std::min(delta_h, max_exp_delta_h)));
        out.n_proposals = 1;
        return;
    }

    build_tree(eval_fn, uniform01, q_in, p_in, g_in, dir, depth - 1, step_size,
               h0, metric, cfg, sc, step_counter, out);
    if (out.stop)
    {
        return;
    }

    TreeState &sub = sc.tree_stack[static_cast<std::size_t>(depth - 1)];
    if (dir == -1)
    {
        build_tree(eval_fn, uniform01, out.q_minus.data(), out.p_minus.data(),
                   out.g_minus.data(), dir, depth - 1, step_size, h0, metric,
                   cfg, sc, step_counter, sub);
    }
    else
    {
        build_tree(eval_fn, uniform01, out.q_plus.data(), out.p_plus.data(),
                   out.g_plus.data(), dir, depth - 1, step_size, h0, metric,
                   cfg, sc, step_counter, sub);
    }

    const double combined_log_w =
        log_add_exp(out.log_sum_weight, sub.log_sum_weight);
    if (!sub.stop && std::isfinite(sub.log_sum_weight))
    {
        const double p_take = std::exp(sub.log_sum_weight - combined_log_w);
        if (uniform01() < p_take)
        {
            std::swap(out.q_prop, sub.q_prop);
            out.u_prop = sub.u_prop;
        }
    }

    bool cross_uturn = false;
    if (depth >= 2 && !out.diverging && !sub.diverging && !sub.stop)
    {
        TreeState const &left = (dir == 1) ? out : sub;
        TreeState const &right = (dir == 1) ? sub : out;
        cross_uturn =
            metric.check_uturn_sum(left.rho.data(), right.p_minus.data(),
                                   left.p_minus.data(), right.p_minus.data(),
                                   sc.blk_buf1) ||
            metric.check_uturn_sum(right.rho.data(), left.p_plus.data(),
                                   left.p_plus.data(), right.p_plus.data(),
                                   sc.blk_buf1);
    }

    for (int i = 0; i < d; ++i)
    {
        out.rho[i] += sub.rho[i];
    }
    if (dir == -1)
    {
        std::swap(out.q_minus, sub.q_minus);
        std::swap(out.p_minus, sub.p_minus);
        std::swap(out.g_minus, sub.g_minus);
    }
    else
    {
        std::swap(out.q_plus, sub.q_plus);
        std::swap(out.p_plus, sub.p_plus);
        std::swap(out.g_plus, sub.g_plus);
    }
    out.log_sum_weight = combined_log_w;
    out.accept_stat_sum += sub.accept_stat_sum;
    out.n_proposals += sub.n_proposals;
    out.diverging = out.diverging || sub.diverging;
    out.stop = out.diverging || sub.stop || cross_uturn ||
               metric.check_uturn(out.rho.data(), out.p_minus.data(),
                                  out.p_plus.data(), sc.blk_buf1);
}

// Run one dynamic multinomial NUTS transition on q (in-place, length state.dim).
// eval_fn(const double* q, double* grad_u) must return the potential energy
// U(q) = -log_target(q) and write its gradient dU/dq into grad_u.
// Returns true if q moved to a newly proposed point, false if q stayed put.
template <typename EvalFn, typename NormalFn, typename UniformFn>
inline bool step(BlockNutsState &state, std::vector<double> &q,
                 EvalFn &&eval_fn, NormalFn &&normal01, UniformFn &&uniform01,
                 int iteration, int burnin, const BlockNutsConfig &cfg,
                 BlockNutsScratch &sc)
{
    const int d = state.dim;
    if (d <= 0)
    {
        return false;
    }

    // Enforce strict adaptation freeze at iteration >= burnin.
    if (iteration >= burnin && !state.frozen)
    {
        if (state.da_iter > 0)
        {
            state.step_size = std::clamp(std::exp(state.log_step_bar),
                                         cfg.min_step_size, cfg.max_step_size);
        }
        state.frozen = true;
    }

    sc.ensure_buffers(cfg.max_tree_depth, d);
    double u = eval_fn(q.data(), sc.g0.data());
    bool feasible = std::isfinite(u);
    if (feasible)
    {
        for (int i = 0; i < d; ++i)
        {
            if (!std::isfinite(sc.g0[i]))
            {
                feasible = false;
                break;
            }
        }
    }
    if (!feasible)
    {
        ++state.infeasible_starts;
        return false;
    }

    if (!state.initialized)
    {
        if (iteration < burnin)
        {
            state.step_size = find_reasonable_step_size(
                q.data(), sc.g0.data(), u, state.metric, eval_fn, normal01, cfg,
                sc);
            state.mu_da = std::log(10.0 * state.step_size);
            state.log_step_bar = std::log(state.step_size);
            state.h_bar = 0.0;
            state.da_iter = 0;
        }
        state.initialized = true;
    }

    const double k0 = state.metric.sample_momentum(sc.p0.data(), normal01,
                                                   sc.blk_buf1, sc.blk_buf2);
    const double h0 = u + k0;

    std::copy_n(q.data(), d, sc.q_minus.data());
    std::copy_n(sc.p0.data(), d, sc.p_minus.data());
    std::copy_n(sc.g0.data(), d, sc.g_minus.data());
    std::copy_n(q.data(), d, sc.q_plus.data());
    std::copy_n(sc.p0.data(), d, sc.p_plus.data());
    std::copy_n(sc.g0.data(), d, sc.g_plus.data());
    std::copy_n(sc.p0.data(), d, sc.rho.data());

    double log_sum_w = 0.0;
    double accept_sum = 0.0;
    int n_prop = 0;
    int n_steps = 0;
    bool div = false;
    bool moved = false;
    bool stopped_early = false;

    TreeState &sub =
        sc.tree_stack[static_cast<std::size_t>(std::max(0, cfg.max_tree_depth))];
    for (int depth = 0; depth < cfg.max_tree_depth; ++depth)
    {
        const int dir = (uniform01() < 0.5) ? -1 : 1;
        if (dir == -1)
        {
            build_tree(eval_fn, uniform01, sc.q_minus.data(), sc.p_minus.data(),
                       sc.g_minus.data(), dir, depth, state.step_size, h0,
                       state.metric, cfg, sc, n_steps, sub);
        }
        else
        {
            build_tree(eval_fn, uniform01, sc.q_plus.data(), sc.p_plus.data(),
                       sc.g_plus.data(), dir, depth, state.step_size, h0,
                       state.metric, cfg, sc, n_steps, sub);
        }
        div = div || sub.diverging;
        accept_sum += sub.accept_stat_sum;
        n_prop += sub.n_proposals;

        if (!sub.stop && std::isfinite(sub.log_sum_weight))
        {
            const double p_accept_tree =
                (sub.log_sum_weight >= log_sum_w)
                    ? 1.0
                    : std::exp(sub.log_sum_weight - log_sum_w);
            if (uniform01() < p_accept_tree)
            {
                std::copy_n(sub.q_prop.data(), d, q.data());
                u = sub.u_prop;
                moved = true;
            }
        }
        log_sum_w = log_add_exp(log_sum_w, sub.log_sum_weight);

        bool cross_uturn = false;
        if (depth >= 1 && !sub.stop && !div)
        {
            const double *left_rho =
                (dir == 1) ? sc.rho.data() : sub.rho.data();
            const double *left_p_minus =
                (dir == 1) ? sc.p_minus.data() : sub.p_minus.data();
            const double *left_p_plus =
                (dir == 1) ? sc.p_plus.data() : sub.p_plus.data();
            const double *right_rho =
                (dir == 1) ? sub.rho.data() : sc.rho.data();
            const double *right_p_minus =
                (dir == 1) ? sub.p_minus.data() : sc.p_minus.data();
            const double *right_p_plus =
                (dir == 1) ? sub.p_plus.data() : sc.p_plus.data();
            cross_uturn =
                state.metric.check_uturn_sum(left_rho, right_p_minus,
                                             left_p_minus, right_p_minus,
                                             sc.blk_buf1) ||
                state.metric.check_uturn_sum(right_rho, left_p_plus,
                                             left_p_plus, right_p_plus,
                                             sc.blk_buf1);
        }

        for (int i = 0; i < d; ++i)
        {
            sc.rho[i] += sub.rho[i];
        }
        if (dir == -1)
        {
            std::swap(sc.q_minus, sub.q_minus);
            std::swap(sc.p_minus, sub.p_minus);
            std::swap(sc.g_minus, sub.g_minus);
        }
        else
        {
            std::swap(sc.q_plus, sub.q_plus);
            std::swap(sc.p_plus, sub.p_plus);
            std::swap(sc.g_plus, sub.g_plus);
        }
        if (sub.stop || cross_uturn ||
            state.metric.check_uturn(sc.rho.data(), sc.p_minus.data(),
                                     sc.p_plus.data(), sc.blk_buf1))
        {
            stopped_early = true;
            break;
        }
    }

    const double mean_accept =
        (n_prop > 0) ? (accept_sum / static_cast<double>(n_prop)) : 0.0;

    if (iteration < burnin)
    {
        if (div)
        {
            ++state.burnin_divergences;
        }
        ++state.da_iter;
        const double eta = 1.0 / (static_cast<double>(state.da_iter) + da_t0);
        state.h_bar =
            (1.0 - eta) * state.h_bar + eta * (cfg.target_accept_prob - mean_accept);
        const double log_step =
            state.mu_da -
            (std::sqrt(static_cast<double>(state.da_iter)) / da_gamma) *
                state.h_bar;
        const double m_eta =
            std::pow(static_cast<double>(state.da_iter), -da_kappa);
        state.log_step_bar =
            m_eta * log_step + (1.0 - m_eta) * state.log_step_bar;
        state.step_size =
            std::clamp(std::exp(log_step), cfg.min_step_size, cfg.max_step_size);

        if (state.win_ptr < static_cast<int>(state.window_ends.size()) &&
            iteration >= state.init_buffer)
        {
            ++state.welford_n;
            for (const int idx : state.metric.diag_idx)
            {
                const double delta = q[idx] - state.welford_mean[idx];
                state.welford_mean[idx] +=
                    delta / static_cast<double>(state.welford_n);
                state.welford_m2[idx] +=
                    delta * (q[idx] - state.welford_mean[idx]);
            }
            state.metric.update_block_welford(q.data(), state.welford_n,
                                              sc.blk_buf1, sc.blk_buf2);
            if (iteration + 1 == state.window_ends[state.win_ptr])
            {
                if (state.welford_n >= min_welford_samples)
                {
                    state.metric.adapt_from_welford(
                        state.welford_n, state.welford_m2.data(), sc.blk_buf1,
                        sc.blk_buf2);
                    if (moved)
                    {
                        u = eval_fn(q.data(), sc.g0.data());
                    }
                    state.step_size = find_reasonable_step_size(
                        q.data(), sc.g0.data(), u, state.metric, eval_fn,
                        normal01, cfg, sc);
                    state.da_iter = 0;
                    state.h_bar = 0.0;
                    state.log_step_bar = std::log(state.step_size);
                    state.mu_da = std::log(10.0 * state.step_size);
                }
                state.welford_n = 0;
                std::fill(state.welford_mean.begin(), state.welford_mean.end(),
                          0.0);
                std::fill(state.welford_m2.begin(), state.welford_m2.end(),
                          0.0);
                state.metric.reset_block_welford();
                ++state.win_ptr;
            }
        }
        if (iteration + 1 == burnin)
        {
            state.step_size = std::clamp(std::exp(state.log_step_bar),
                                         cfg.min_step_size, cfg.max_step_size);
            state.frozen = true;
        }
    }
    else
    {
        ++state.attempts;
        if (moved)
        {
            ++state.accepts;
        }
        state.accept_stat_sum += mean_accept;
        if (div)
        {
            ++state.divergences;
        }
        state.total_leapfrog_steps += n_steps;
        if (cfg.max_tree_depth > 0 && !stopped_early && !div)
        {
            ++state.max_depth_hits;
        }
    }
    return moved;
}

}  // namespace block_nuts

#endif  // BLOCK_NUTS_H_
