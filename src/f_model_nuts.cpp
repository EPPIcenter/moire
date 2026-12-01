// Helmert-ILR and dense-mass NUTS moves for allele frequencies and the F-model
// drift hierarchy (`freq_sampler = "nuts"`):
//   update_p_nuts            per-(population, locus) Helmert ILR NUTS, or joint
//                            per-locus (p_anc, p[0..K-1]) block-dense NUTS
//                            under known sites with sampled ancestral tables
//   update_p_anc_nuts        per-locus ancestral table Helmert ILR NUTS
//   update_drift_nuts        centered + non-centered dense-mass NUTS on
//                            (drift[0..K-1], [drift_mean, drift_conc])
//   update_drift_hyper_nuts  centered 2D dense-mass NUTS on
//                            (drift_mean, drift_conc)
//
// Support bounds (freq_table_floor_nuts_f = 9.9e-13f on float-stored simplex
// entries, [min_drift, max_population_drift] on drifts, (drift_mean_min,
// drift_mean_max) on drift mean, and drift_conc > drift_conc_min) are enforced
// by returning +inf potential energy rather than clamping before prior
// evaluation.

#include "chain.h"
#include "helmert_ilr.h"
#include "math_fast.h"

#include <Rmath.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace
{
// Floor on simplex entries enforced by NUTS in binary32 storage precision.
// sample_dirichlet(..., 1e-12f) clamps to float(1e-12) = 9.99999996e-13f and
// divides by a float sum near 1.0f, so its draws stay above 9.99e-13f; checking
// static_cast<float>(p[a]) >= freq_table_floor_nuts_f (9.9e-13f) guarantees
// that (1) every sample_dirichlet(..., 1e-12f) draw is strictly interior, and
// (2) any accepted NUTS proposal committed as float survives double-precision
// simplex_to_ilr -> ilr_to_simplex round-tripping on the next sweep without
// falling below the floor (a half float-ULP margin of ~6e-8 relative vs ~1e-14
// ILR round-trip error).
constexpr float freq_table_floor_nuts_f = 9.9e-13f;
// Double-precision aliases for F-model bounds and hyperpriors from chain.h.
constexpr double freq_min_drift = static_cast<double>(min_drift);
constexpr double freq_drift_mean_min = static_cast<double>(drift_mean_min);
constexpr double freq_drift_mean_max = static_cast<double>(drift_mean_max);
constexpr double freq_drift_conc_min = static_cast<double>(drift_conc_min);
constexpr double freq_drift_conc_shape = static_cast<double>(drift_conc_shape);
constexpr double freq_drift_conc_scale = static_cast<double>(drift_conc_scale);
// Upper guard on z_kappa = log(kappa - drift_conc_min) preventing exp overflow
// (exp(18) ~ 6.6e7, where Gamma(2, 10) log-density is below -6e6).
constexpr double max_log_drift_conc = 18.0;
// Minimum retained Beta truncation mass before returning +inf potential.
constexpr double min_trunc_beta_mass = 1e-25;
// Relative central-difference step and maximum parameter fraction for d/da and
// d/db of log Beta truncation mass.
constexpr double trunc_beta_fd_rel_step = 1e-5;
constexpr double trunc_beta_fd_max_frac = 0.25;
// Margin when inverting bounded-logit coordinates at the start of a NUTS step.
constexpr double bounded_logit_margin = 1e-12;

// NUTS tree depths, target acceptance probabilities, and dense-mass caps.
constexpr int nuts_p_max_depth = 4;
constexpr double nuts_p_target_accept = 0.80;
constexpr int nuts_p_dense_max_dim = 12;

constexpr int nuts_joint_max_depth = 4;
constexpr double nuts_joint_target_accept = 0.85;
constexpr int nuts_joint_full_dense_max_dim = 16;
// Cap joint (p_anc, p_0..p_{K-1}) dimension so high-allele / high-K loci use
// per-(pop, locus) + p_anc blocked NUTS instead of a single throttled step size.
constexpr int nuts_joint_max_dim = 48;
constexpr int nuts_joint_block_max_pops = 12;

constexpr int nuts_anc_max_depth = 4;
constexpr double nuts_anc_target_accept = 0.85;
constexpr int nuts_anc_dense_max_dim = 12;

constexpr int nuts_drift_centered_max_depth = 5;
constexpr double nuts_drift_centered_target_accept = 0.85;
constexpr int nuts_drift_nc_max_depth = 4;
constexpr double nuts_drift_nc_target_accept = 0.85;
// Run the full-dataset non-centered drift-and-table move every 4th sweep so it
// breaks small-F funnels at a quarter of the per-sweep likelihood cost.
constexpr int nuts_drift_nc_stride = 4;
constexpr int nuts_drift_dense_max_dim = 16;

constexpr int nuts_hyper_max_depth = 5;
constexpr double nuts_hyper_target_accept = 0.85;

constexpr double pos_inf = std::numeric_limits<double>::infinity();
constexpr double neg_inf = -std::numeric_limits<double>::infinity();

inline double sigmoid(double z) noexcept
{
    if (z >= 0.0)
    {
        return 1.0 / (1.0 + std::exp(-z));
    }
    const double ez = std::exp(z);
    return ez / (1.0 + ez);
}

inline double log_sigmoid(double z) noexcept
{
    if (z >= 0.0)
    {
        return -std::log1p(std::exp(-z));
    }
    return z - std::log1p(std::exp(z));
}

inline double bounded_logit(double x, double lo, double hi) noexcept
{
    const double frac = std::clamp((x - lo) / (hi - lo), bounded_logit_margin,
                                   1.0 - bounded_logit_margin);
    return std::log(frac) - std::log1p(-frac);
}

inline bool simplex_in_support(const double *p, int k) noexcept
{
    for (int a = 0; a < k; ++a)
    {
        if (!std::isfinite(p[a]) ||
            !(static_cast<float>(p[a]) >= freq_table_floor_nuts_f))
        {
            return false;
        }
    }
    return true;
}

// Compute log(I_hi(a, b) - I_lo(a, b)) and its partial derivatives with respect
// to a and b. Returns false if the retained mass falls below the floor.
inline bool log_beta_trunc_norm_and_grad(double a, double b, double lo,
                                         double hi, double &log_z,
                                         double &d_da, double &d_db) noexcept
{
    auto eval_log_mass = [&](double aa, double bb, double &out) -> bool {
        if (!(aa > 0.0) || !(bb > 0.0) || !std::isfinite(aa) ||
            !std::isfinite(bb))
        {
            return false;
        }
        const double mass =
            R::pbeta(hi, aa, bb, 1, 0) - R::pbeta(lo, aa, bb, 1, 0);
        if (!(mass > min_trunc_beta_mass) || !std::isfinite(mass))
        {
            return false;
        }
        out = std::log(mass);
        return std::isfinite(out);
    };
    if (!eval_log_mass(a, b, log_z))
    {
        return false;
    }
    const double ha = std::min(trunc_beta_fd_rel_step * std::max(1.0, a),
                               trunc_beta_fd_max_frac * a);
    const double hb = std::min(trunc_beta_fd_rel_step * std::max(1.0, b),
                               trunc_beta_fd_max_frac * b);
    double lp = 0.0;
    double lm = 0.0;
    if (!eval_log_mass(a + ha, b, lp) || !eval_log_mass(a - ha, b, lm))
    {
        return false;
    }
    d_da = (lp - lm) / (2.0 * ha);
    if (!eval_log_mass(a, b + hb, lp) || !eval_log_mass(a, b - hb, lm))
    {
        return false;
    }
    d_db = (lp - lm) / (2.0 * hb);
    return std::isfinite(d_da) && std::isfinite(d_db);
}

inline std::vector<std::vector<int>> dense_block_if_small(int dim, int max_dim)
{
    std::vector<std::vector<int>> blocks;
    if (dim >= 2 && dim <= max_dim)
    {
        std::vector<int> blk(dim);
        std::iota(blk.begin(), blk.end(), 0);
        blocks.push_back(std::move(blk));
    }
    return blocks;
}
}  // namespace

bool Chain::freq_nuts_uses_joint_locus(int locus) const
{
    if (!params.freq_use_nuts || !uses_f_model() || !params.sample_ancestral ||
        !params.fixed_labels || !params.freq_nuts_joint_locus)
    {
        return false;
    }
    const int k_alleles = genotyping_data.num_alleles[locus];
    const int joint_dim = (1 + params.num_populations) * (k_alleles - 1);
    return k_alleles >= 2 && params.num_populations <= nuts_joint_block_max_pops &&
           joint_dim <= nuts_joint_max_dim;
}

bool Chain::pop_is_empty_for_f_model(int pop) const
{
    if (!samples_by_population_[pop].empty())
    {
        return false;
    }
    if (params.free_origin && params.clone_sharing)
    {
        for (int c = 0; c < static_cast<int>(clones_.size()); ++c)
        {
            if (!clones_[c].is_live())
            {
                continue;
            }
            if (clones_[c].population == pop ||
                clones_[c].outsider == pop)
            {
                return false;
            }
        }
    }
    return true;
}

void Chain::initialize_freq_nuts()
{
    if (!params.freq_use_nuts)
    {
        return;
    }
    const int num_pops = params.num_populations;
    const int num_loci = static_cast<int>(genotyping_data.num_loci);

    freq_nuts_.nuts_p.assign(num_pops,
                             std::vector<block_nuts::BlockNutsState>(num_loci));
    for (int pop = 0; pop < num_pops; ++pop)
    {
        for (int l = 0; l < num_loci; ++l)
        {
            const int d = genotyping_data.num_alleles[l] - 1;
            freq_nuts_.nuts_p[pop][l].init(
                d, params.burnin,
                dense_block_if_small(d, nuts_p_dense_max_dim));
        }
    }

    freq_nuts_.nuts_p_anc.clear();
    freq_nuts_.nuts_joint_locus.clear();
    if (uses_f_model())
    {
        if (params.sample_ancestral)
        {
            freq_nuts_.nuts_p_anc.resize(num_loci);
            freq_nuts_.nuts_joint_locus.resize(num_loci);
            for (int l = 0; l < num_loci; ++l)
            {
                const int d = genotyping_data.num_alleles[l] - 1;
                freq_nuts_.nuts_p_anc[l].init(
                    d, params.burnin,
                    dense_block_if_small(d, nuts_anc_dense_max_dim));
                if (freq_nuts_uses_joint_locus(l))
                {
                    const int joint_dim = (1 + num_pops) * d;
                    std::vector<std::vector<int>> blocks;
                    if (joint_dim <= nuts_joint_full_dense_max_dim)
                    {
                        blocks = dense_block_if_small(
                            joint_dim, nuts_joint_full_dense_max_dim);
                    }
                    else
                    {
                        // Group each ILR coordinate across (p_anc, p_0..p_{K-1})
                        // to capture the F-model cross-population ridge in O(K^2).
                        blocks.reserve(d);
                        for (int j = 0; j < d; ++j)
                        {
                            std::vector<int> blk(1 + num_pops);
                            for (int slot = 0; slot <= num_pops; ++slot)
                            {
                                blk[slot] = slot * d + j;
                            }
                            blocks.push_back(std::move(blk));
                        }
                    }
                    freq_nuts_.nuts_joint_locus[l].init(joint_dim,
                                                        params.burnin, blocks);
                }
            }
        }

        const int drift_dim = num_pops + (params.hierarchical_drift ? 2 : 0);
        std::vector<std::vector<int>> drift_blocks;
        if (drift_dim <= nuts_drift_dense_max_dim)
        {
            drift_blocks =
                dense_block_if_small(drift_dim, nuts_drift_dense_max_dim);
        }
        else if (params.hierarchical_drift)
        {
            drift_blocks.push_back({num_pops, num_pops + 1});
        }
        freq_nuts_.nuts_drift_centered.init(drift_dim, params.burnin,
                                            drift_blocks);
        if (params.freq_nuts_noncentered)
        {
            const int nc_burnin = (params.burnin + nuts_drift_nc_stride - 1) /
                                  nuts_drift_nc_stride;
            freq_nuts_.nuts_drift_nc.init(drift_dim, nc_burnin, drift_blocks);
        }
        if (params.hierarchical_drift)
        {
            freq_nuts_.nuts_drift_hyper.init(2, params.burnin, {{0, 1}});
        }
    }
}

void Chain::build_pop_locus_summary(
    int pop, int locus, FModelNutsScratch::PopLocusSummary &out,
    bool collect_families) const
{
    const int k_alleles = genotyping_data.num_alleles[locus];
    out.mono_base_weight.assign(k_alleles, 0.0);
    out.mono_trials.clear();
    out.multi_samples.clear();
    out.clone_samples.clear();
    out.clone_founders_flat.clear();
    out.families.clear();

    const auto &members = samples_by_population_[pop];
    for (const int ii : members)
    {
        if (genotyping_data.is_missing(locus, ii))
        {
            continue;
        }
        const double w = static_cast<double>(sample_temp(ii));
        if (w == 0.0)
        {
            continue;
        }
        const LineageLaw law = sample_law(ii);
        if (params.clone_sharing && !carried_clones[ii].empty())
        {
            const int off = static_cast<int>(out.clone_founders_flat.size());
            for (const int c : carried_clones[ii])
            {
                out.clone_founders_flat.push_back(clone_founders[c][locus]);
            }
            out.clone_samples.push_back(
                {ii, law, w, off, static_cast<int>(carried_clones[ii].size())});
            continue;
        }
        const auto &latent = latent_genotypes_new[locus][ii];
        if (latent.size() == 1 && law.max_lineages() >= 1)
        {
            if (law.trials == 0)
            {
                out.mono_base_weight[latent[0]] += w * law.base;
            }
            else
            {
                out.mono_trials.push_back(
                    {latent[0], law.base, law.trials, law.rate, w});
            }
        }
        else
        {
            out.multi_samples.push_back({ii, law, w});
        }
    }

    if (params.clone_sharing)
    {
        // Live clones outside any family contribute log p[origin][a], identical
        // to a unit-weight mono_base_weight entry.
        for (std::size_t c = 0; c < clone_founders.size(); ++c)
        {
            if (clones_[c].is_live() && !in_family(static_cast<int>(c)) &&
                clones_[c].population == pop)
            {
                out.mono_base_weight[clone_founders[c][locus]] += 1.0;
            }
        }
        if (collect_families && params.clone_families)
        {
            for (int fam = 0; fam < static_cast<int>(family_members_.size());
                 ++fam)
            {
                auto const &fmembers = family_members_[fam];
                if (fmembers.empty())
                {
                    continue;
                }
                const int origin = clones_[fmembers[0]].population;
                bool reads_pop = (origin == pop);
                if (!reads_pop && two_origins())
                {
                    for (const int c : fmembers)
                    {
                        if (clones_[c].is_partial() &&
                            clones_[c].outsider == pop)
                        {
                            reads_pop = true;
                            break;
                        }
                    }
                }
                if (reads_pop)
                {
                    out.families.push_back(fam);
                }
            }
        }
    }
}

void Chain::collect_locus_families(std::vector<int> &out) const
{
    out.clear();
    if (!params.clone_sharing || !params.clone_families)
    {
        return;
    }
    for (int fam = 0; fam < static_cast<int>(family_members_.size()); ++fam)
    {
        if (!family_members_[fam].empty())
        {
            out.push_back(fam);
        }
    }
}

double Chain::eval_pop_summary_samples(
    int locus, FModelNutsScratch::PopLocusSummary const &summary,
    std::vector<double> const &table, std::vector<double> &grad_table,
    bool count_tx)
{
    const int k_alleles = static_cast<int>(table.size());
    double log_val = 0.0;

    for (int a = 0; a < k_alleles; ++a)
    {
        const double cw = summary.mono_base_weight[a];
        if (cw > 0.0)
        {
            log_val += cw * std::log(table[a]);
            grad_table[a] += cw / table[a];
        }
    }

    for (const auto &s : summary.mono_trials)
    {
        const double t = table[s.allele];
        const double delta = -s.rate * (1.0 - t);
        const double denom = 1.0 + delta;
        if (!(denom > 0.0))
        {
            return neg_inf;
        }
        log_val +=
            s.weight * (s.base * std::log(t) + s.trials * std::log1p(delta));
        grad_table[s.allele] +=
            s.weight * (s.base / t + s.trials * s.rate / denom);
    }

    for (const auto &s : summary.multi_samples)
    {
        if (count_tx)
        {
            ++tx_evals_;
        }
        const double ll = transmission_.log_likelihood_and_grad(
            latent_genotypes_new[locus][s.sample_idx], table, s.law, grad_table,
            s.weight);
        if (!std::isfinite(ll))
        {
            return neg_inf;
        }
        log_val += s.weight * ll;
    }

    auto &ftmp = freq_nuts_scratch_.founder_tmp;
    for (const auto &s : summary.clone_samples)
    {
        if (count_tx)
        {
            ++tx_evals_;
        }
        ftmp.assign(
            summary.clone_founders_flat.begin() + s.founders_offset,
            summary.clone_founders_flat.begin() + s.founders_offset +
                s.founders_len);
        const double ll = transmission_.log_likelihood_and_grad(
            latent_genotypes_new[locus][s.sample_idx], table, s.law, ftmp,
            static_cast<double>(founder_mismatch_rate), grad_table, s.weight);
        if (!std::isfinite(ll))
        {
            return neg_inf;
        }
        log_val += s.weight * ll;
    }

    if (count_tx && (!summary.mono_trials.empty()))
    {
        tx_evals_ += static_cast<long long>(summary.mono_trials.size());
    }

    return log_val;
}

double Chain::eval_family_founder_grad(
    int fam, int locus, std::vector<std::vector<double>> const &tables,
    std::vector<std::vector<double>> &grad_tables, int restrict_pop)
{
    auto const &members = family_members_[fam];
    if (members.empty())
    {
        return 0.0;
    }
    const int origin = clones_[members[0]].population;
    family_founders_.clear();
    family_shares_.clear();
    family_fresh_.clear();
    family_sides_.clear();
    bool partial = false;
    bool crossed = false;
    bool sided = false;
    if (outcross_active())
    {
        family_outcross_.clear();
    }
    for (const int c : members)
    {
        const int a = clone_founders[c][locus];
        family_founders_.push_back(a);
        if (descent_active())
        {
            family_shares_.push_back(descent_share_of(c));
            const int src_site =
                (two_origins() && clones_[c].is_partial()) ? clones_[c].outsider
                                                           : origin;
            family_fresh_.push_back(tables[src_site][a]);
            partial = partial || clones_[c].is_partial();
        }
        if (outcross_active())
        {
            family_outcross_.push_back(clones_[c].outcross);
            crossed = crossed || clones_[c].in_outcross();
        }
        if (sides_active())
        {
            family_sides_.push_back(side_index(clones_[c].side));
            sided = sided || clones_[c].has_side();
        }
    }
    if (crossed)
    {
        crossed = keep_outcross_blocks(family_outcross_);
    }
    auto &grad_fresh = freq_nuts_scratch_.grad_fresh;
    if (partial)
    {
        grad_fresh.assign(members.size(), 0.0);
    }
    auto &origin_grad = (restrict_pop < 0 || restrict_pop == origin)
                            ? grad_tables[origin]
                            : freq_nuts_scratch_.dummy_grad;
    if (restrict_pop >= 0 && restrict_pop != origin)
    {
        origin_grad.assign(tables[origin].size(), 0.0);
    }
    const double fm = family_law().collapsed_log_mass_and_grad(
        tables[origin], family_founders_, origin_grad,
        partial ? &family_shares_ : nullptr, partial ? &family_fresh_ : nullptr,
        partial ? &grad_fresh : nullptr, crossed ? &family_outcross_ : nullptr,
        likeness_of(fam), sided ? &family_sides_ : nullptr);
    if (!std::isfinite(fm))
    {
        return neg_inf;
    }
    if (partial)
    {
        for (std::size_t idx = 0; idx < members.size(); ++idx)
        {
            const int c = members[idx];
            const int a = family_founders_[idx];
            const int src_site =
                (two_origins() && clones_[c].is_partial()) ? clones_[c].outsider
                                                           : origin;
            if (restrict_pop < 0 || restrict_pop == src_site)
            {
                grad_tables[src_site][a] += grad_fresh[idx];
            }
        }
    }
    return fm;
}

double Chain::freq_nuts_p_potential(int pop, int locus, const double *w,
                                    double *grad_u, bool count_tx)
{
    auto &sc = freq_nuts_scratch_;
    const int k = genotyping_data.num_alleles[locus];
    sc.v_tmp.resize(k);
    sc.tables_d[pop].resize(k);
    const double sum_log_p = helmert_ilr::ilr_to_simplex(
        w, k, sc.v_tmp.data(), sc.tables_d[pop].data());
    if (!simplex_in_support(sc.tables_d[pop].data(), k))
    {
        return pos_inf;
    }

    auto &grad_p = sc.grad_tables_d[pop];
    grad_p.assign(k, 0.0);

    double log_post = eval_pop_summary_samples(locus, sc.single_summary,
                                               sc.tables_d[pop], grad_p,
                                               count_tx);
    if (!std::isfinite(log_post))
    {
        return pos_inf;
    }

    for (const int fam : sc.single_summary.families)
    {
        const double fm = eval_family_founder_grad(fam, locus, sc.tables_d,
                                                   sc.grad_tables_d, pop);
        if (!std::isfinite(fm))
        {
            return pos_inf;
        }
        log_post += fm;
    }

    // Dirichlet prior + ILR Jacobian:
    //   log Dir(p | alpha) + log|det J_ilr| = const + sum_a alpha_a log(p_a)
    //   d/dv_a (sum_b alpha_b log(p_b)) = alpha_a - alpha_sum * p_a.
    sc.grad_v.resize(k);
    helmert_ilr::softmax_vjp(sc.tables_d[pop].data(), grad_p.data(), k,
                             sc.grad_v.data());

    if (uses_f_model())
    {
        const double theta =
            (1.0 - static_cast<double>(drift[pop])) / static_cast<double>(drift[pop]);
        const double offset = static_cast<double>(params.ancestral_offset);
        double alpha_sum = 0.0;
        for (int a = 0; a < k; ++a)
        {
            alpha_sum += offset + theta * static_cast<double>(p_anc[locus][a]);
        }
        double log_prior_ilr = 0.0;
        for (int a = 0; a < k; ++a)
        {
            const double alpha_a =
                offset + theta * static_cast<double>(p_anc[locus][a]);
            // Cancellation-free Dirichlet KL form (sum p_a = 1 from softmax):
            // sum_a alpha_a [log(alpha_sum p_a / alpha_a) - (alpha_sum p_a / alpha_a - 1)].
            log_prior_ilr += alpha_a * math_fast::log_ratio_minus_rel(
                                           alpha_sum * sc.tables_d[pop][a],
                                           alpha_a);
            sc.grad_v[a] += alpha_a - alpha_sum * sc.tables_d[pop][a];
        }
        log_post += log_prior_ilr;
    }
    else
    {
        // Single population: flat Dir(1, ..., 1), so alpha_a = 1, alpha_sum = k.
        log_post += sum_log_p;
        helmert_ilr::add_ilr_jacobian_grad_clr(sc.tables_d[pop].data(), k,
                                               sc.grad_v.data());
    }

    // Negate grad_v for potential U = -log_post, then project with Q_k^T.
    for (int a = 0; a < k; ++a)
    {
        sc.grad_v[a] = -sc.grad_v[a];
    }
    helmert_ilr::helmert_adj(sc.grad_v.data(), k, grad_u);
    return -log_post;
}

double Chain::freq_nuts_joint_locus_potential(int locus, const double *q,
                                              double *grad_u, bool count_tx)
{
    auto &sc = freq_nuts_scratch_;
    const int num_pops = params.num_populations;
    const int k = genotyping_data.num_alleles[locus];
    const int d = k - 1;
    const double offset = static_cast<double>(params.ancestral_offset);

    // Unpack ancestral frequencies at offset 0.
    sc.v_anc_tmp.resize(k);
    sc.p_anc_d.resize(k);
    const double sum_log_anc =
        helmert_ilr::ilr_to_simplex(q, k, sc.v_anc_tmp.data(), sc.p_anc_d.data());
    if (!simplex_in_support(sc.p_anc_d.data(), k))
    {
        return pos_inf;
    }

    // Unpack each population's frequencies at offset (pop + 1) * d.
    sc.v_tmp.resize(k);
    for (int pop = 0; pop < num_pops; ++pop)
    {
        sc.tables_d[pop].resize(k);
        helmert_ilr::ilr_to_simplex(q + static_cast<std::size_t>(pop + 1) * d, k,
                                    sc.v_tmp.data(), sc.tables_d[pop].data());
        if (!simplex_in_support(sc.tables_d[pop].data(), k))
        {
            return pos_inf;
        }
        sc.grad_tables_d[pop].assign(k, 0.0);
    }

    double log_post = sum_log_anc;
    for (int pop = 0; pop < num_pops; ++pop)
    {
        const double ll = eval_pop_summary_samples(
            locus, sc.all_summaries[0][pop], sc.tables_d[pop],
            sc.grad_tables_d[pop], count_tx);
        if (!std::isfinite(ll))
        {
            return pos_inf;
        }
        log_post += ll;
    }
    for (const int fam : sc.locus_families)
    {
        const double fm = eval_family_founder_grad(fam, locus, sc.tables_d,
                                                   sc.grad_tables_d, -1);
        if (!std::isfinite(fm))
        {
            return pos_inf;
        }
        log_post += fm;
    }

    sc.grad_p_anc_d.assign(k, 0.0);
    sc.grad_v.resize(k);

    for (int pop = 0; pop < num_pops; ++pop)
    {
        const double theta =
            (1.0 - static_cast<double>(drift[pop])) / static_cast<double>(drift[pop]);
        double alpha_sum = 0.0;
        for (int a = 0; a < k; ++a)
        {
            alpha_sum += offset + theta * sc.p_anc_d[a];
        }
        double r_sum = 0.0;
        double d_sum = 0.0;
        math_fast::stirling_residuals_pos(alpha_sum, r_sum, d_sum);
        log_post += r_sum - 0.5 * std::log(alpha_sum);

        helmert_ilr::softmax_vjp(sc.tables_d[pop].data(),
                                 sc.grad_tables_d[pop].data(), k,
                                 sc.grad_v.data());
        for (int a = 0; a < k; ++a)
        {
            const double alpha_a = offset + theta * sc.p_anc_d[a];
            double r_a = 0.0;
            double d_a = 0.0;
            math_fast::stirling_residuals_pos(alpha_a, r_a, d_a);
            const double lr = math_fast::log_ratio_stable(
                alpha_sum * sc.tables_d[pop][a], alpha_a);
            const double kl = math_fast::log_ratio_minus_rel(
                alpha_sum * sc.tables_d[pop][a], alpha_a);
            // Cancellation-free Dir(p | alpha) + ILR Jacobian (sum p_a = 1).
            log_post += alpha_a * kl - r_a + 0.5 * std::log(alpha_a);
            sc.grad_v[a] += alpha_a - alpha_sum * sc.tables_d[pop][a];
            sc.grad_p_anc_d[a] += theta * (d_sum - d_a + lr);
        }
        for (int a = 0; a < k; ++a)
        {
            sc.grad_v[a] = -sc.grad_v[a];
        }
        helmert_ilr::helmert_adj(
            sc.grad_v.data(), k,
            grad_u + static_cast<std::size_t>(pop + 1) * d);
    }

    // Ancestral gradient in ILR coordinates (flat Dir(1..1) + ILR Jacobian).
    sc.grad_v_anc_tmp.resize(k);
    helmert_ilr::softmax_vjp(sc.p_anc_d.data(), sc.grad_p_anc_d.data(), k,
                             sc.grad_v_anc_tmp.data());
    helmert_ilr::add_ilr_jacobian_grad_clr(sc.p_anc_d.data(), k,
                                           sc.grad_v_anc_tmp.data());
    for (int a = 0; a < k; ++a)
    {
        sc.grad_v_anc_tmp[a] = -sc.grad_v_anc_tmp[a];
    }
    helmert_ilr::helmert_adj(sc.grad_v_anc_tmp.data(), k, grad_u);

    return -log_post;
}

double Chain::freq_nuts_p_anc_potential(int locus, const double *w_anc,
                                        double *grad_u, bool include_empty)
{
    auto &sc = freq_nuts_scratch_;
    const int num_pops = params.num_populations;
    const int k = genotyping_data.num_alleles[locus];
    const double offset = static_cast<double>(params.ancestral_offset);

    sc.v_anc_tmp.resize(k);
    sc.p_anc_d.resize(k);
    const double sum_log_anc = helmert_ilr::ilr_to_simplex(
        w_anc, k, sc.v_anc_tmp.data(), sc.p_anc_d.data());
    if (!simplex_in_support(sc.p_anc_d.data(), k))
    {
        return pos_inf;
    }

    double log_post = sum_log_anc;
    sc.grad_p_anc_d.assign(k, 0.0);

    for (int pop = 0; pop < num_pops; ++pop)
    {
        if (!include_empty && pop_is_empty_for_f_model(pop))
        {
            continue;
        }
        const double theta =
            (1.0 - static_cast<double>(drift[pop])) / static_cast<double>(drift[pop]);
        double alpha_sum = 0.0;
        for (int a = 0; a < k; ++a)
        {
            alpha_sum += offset + theta * sc.p_anc_d[a];
        }
        double r_sum = 0.0;
        double d_sum = 0.0;
        math_fast::stirling_residuals_pos(alpha_sum, r_sum, d_sum);
        double p_sum = 0.0;
        for (int a = 0; a < k; ++a)
        {
            p_sum += sc.all_tables_d[pop][locus][a];
        }
        log_post += r_sum - 0.5 * std::log(alpha_sum) + alpha_sum * (p_sum - 1.0);
        for (int a = 0; a < k; ++a)
        {
            const double alpha_a = offset + theta * sc.p_anc_d[a];
            double r_a = 0.0;
            double d_a = 0.0;
            math_fast::stirling_residuals_pos(alpha_a, r_a, d_a);
            const double p_a = sc.all_tables_d[pop][locus][a];
            const double lr = math_fast::log_ratio_stable(alpha_sum * p_a, alpha_a);
            const double kl = math_fast::log_ratio_minus_rel(alpha_sum * p_a, alpha_a);
            log_post += alpha_a * kl - std::log(p_a) - r_a + 0.5 * std::log(alpha_a);
            sc.grad_p_anc_d[a] += theta * (d_sum - d_a + lr);
        }
    }

    sc.grad_v_anc_tmp.resize(k);
    helmert_ilr::softmax_vjp(sc.p_anc_d.data(), sc.grad_p_anc_d.data(), k,
                             sc.grad_v_anc_tmp.data());
    helmert_ilr::add_ilr_jacobian_grad_clr(sc.p_anc_d.data(), k,
                                           sc.grad_v_anc_tmp.data());
    for (int a = 0; a < k; ++a)
    {
        sc.grad_v_anc_tmp[a] = -sc.grad_v_anc_tmp[a];
    }
    helmert_ilr::helmert_adj(sc.grad_v_anc_tmp.data(), k, grad_u);
    return -log_post;
}

double Chain::freq_nuts_drift_centered_potential(const double *q,
                                                 double *grad_u,
                                                 bool include_hyper)
{
    auto &sc = freq_nuts_scratch_;
    const int num_pops = params.num_populations;
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const double lo_f = freq_min_drift;
    const double hi_f = static_cast<double>(params.max_population_drift);
    const double span_f = hi_f - lo_f;
    const double offset = static_cast<double>(params.ancestral_offset);

    double a = static_cast<double>(drift_a);
    double b = static_cast<double>(drift_b);
    double mu = a / (a + b);
    double kappa = a + b;
    double s_mu = 0.5;
    double exp_zk = 0.0;
    double log_post = 0.0;

    if (include_hyper)
    {
        const double z_mu = q[num_pops];
        const double z_kappa = q[num_pops + 1];
        if (!std::isfinite(z_mu) || !std::isfinite(z_kappa) ||
            z_kappa > max_log_drift_conc)
        {
            return pos_inf;
        }
        s_mu = sigmoid(z_mu);
        const double span_mu = freq_drift_mean_max - freq_drift_mean_min;
        mu = freq_drift_mean_min + span_mu * s_mu;
        exp_zk = std::exp(z_kappa);
        kappa = freq_drift_conc_min + exp_zk;
        if (!(mu > freq_drift_mean_min && mu < freq_drift_mean_max) ||
            !(kappa > freq_drift_conc_min && std::isfinite(kappa)) ||
            !(static_cast<float>(kappa) >= drift_conc_min))
        {
            return pos_inf;
        }
        a = mu * kappa;
        b = (1.0 - mu) * kappa;
        if (!(a > 0.0) || !(b > 0.0))
        {
            return pos_inf;
        }
        // Hyperprior: mu ~ Uniform, kappa ~ Gamma(shape 2, scale 10), plus
        // bounded-logit Jacobian on mu and shifted-log Jacobian on kappa.
        log_post += (freq_drift_conc_shape - 1.0) * std::log(kappa) -
                    kappa / freq_drift_conc_scale -
                    std::lgamma(freq_drift_conc_shape) -
                    freq_drift_conc_shape * std::log(freq_drift_conc_scale);
        log_post += std::log(span_mu) + log_sigmoid(z_mu) + log_sigmoid(-z_mu);
        log_post += z_kappa;
    }

    double log_z_trunc = 0.0;
    double d_trunc_da = 0.0;
    double d_trunc_db = 0.0;
    if (!log_beta_trunc_norm_and_grad(a, b, lo_f, hi_f, log_z_trunc, d_trunc_da,
                                      d_trunc_db))
    {
        return pos_inf;
    }
    double lg_a = 0.0, dg_a = 0.0;
    double lg_b = 0.0, dg_b = 0.0;
    double lg_ab = 0.0, dg_ab = 0.0;
    math_fast::lgamma_digamma_pos(a, lg_a, dg_a);
    math_fast::lgamma_digamma_pos(b, lg_b, dg_b);
    math_fast::lgamma_digamma_pos(a + b, lg_ab, dg_ab);
    const double log_beta_norm = lg_ab - lg_a - lg_b - log_z_trunc;

    double d_a = 0.0;
    double d_b = 0.0;

    for (int pop = 0; pop < num_pops; ++pop)
    {
        if (!sc.pop_occupied[pop])
        {
            // Independent standard normal auxiliary coordinate for empty pop.
            log_post += -0.5 * q[pop] * q[pop];
            grad_u[pop] = q[pop];
            continue;
        }
        const double zk = q[pop];
        if (!std::isfinite(zk))
        {
            return pos_inf;
        }
        const double sk = sigmoid(zk);
        const double fk = lo_f + span_f * sk;
        const float fk_f = static_cast<float>(fk);
        if (!(fk > lo_f && fk < hi_f) ||
            !(fk_f < 1.0f &&
              fk_f >= static_cast<float>(lo_f) &&
              fk_f <= static_cast<float>(hi_f)))
        {
            return pos_inf;
        }

        const double log_fk = std::log(fk);
        const double log_1m_fk = std::log1p(-fk);
        log_post += (a - 1.0) * log_fk + (b - 1.0) * log_1m_fk + log_beta_norm;
        log_post += std::log(span_f) + log_sigmoid(zk) + log_sigmoid(-zk);

        double d_fk = (a - 1.0) / fk - (b - 1.0) / (1.0 - fk);
        if (include_hyper)
        {
            d_a += log_fk + dg_ab - dg_a - d_trunc_da;
            d_b += log_1m_fk + dg_ab - dg_b - d_trunc_db;
        }

        const double theta = (1.0 - fk) / fk;
        double d_theta = 0.0;
        for (int l = 0; l < num_loci; ++l)
        {
            const int k_alleles = genotyping_data.num_alleles[l];
            auto const &anc_l = sc.all_p_anc_d[l];
            auto const &tab_l = sc.all_tables_d[pop][l];
            double alpha_sum = 0.0;
            double anc_sum = 0.0;
            for (int aa = 0; aa < k_alleles; ++aa)
            {
                anc_sum += anc_l[aa];
                alpha_sum += offset + theta * anc_l[aa];
            }
            double r_sum = 0.0;
            double d_sum = 0.0;
            math_fast::stirling_residuals_pos(alpha_sum, r_sum, d_sum);
            double p_sum = 0.0;
            for (int aa = 0; aa < k_alleles; ++aa)
            {
                p_sum += tab_l[aa];
            }
            log_post +=
                r_sum - 0.5 * std::log(alpha_sum) + alpha_sum * (p_sum - 1.0);
            d_theta += anc_sum * d_sum;
            for (int aa = 0; aa < k_alleles; ++aa)
            {
                const double alpha_aa = offset + theta * anc_l[aa];
                double r_aa = 0.0;
                double d_aa = 0.0;
                math_fast::stirling_residuals_pos(alpha_aa, r_aa, d_aa);
                const double lr =
                    math_fast::log_ratio_stable(alpha_sum * tab_l[aa], alpha_aa);
                const double kl = math_fast::log_ratio_minus_rel(
                    alpha_sum * tab_l[aa], alpha_aa);
                log_post += alpha_aa * kl - std::log(tab_l[aa]) - r_aa +
                            0.5 * std::log(alpha_aa);
                d_theta += anc_l[aa] * (lr - d_aa);
            }
        }
        d_fk += (-1.0 / (fk * fk)) * d_theta;

        const double d_log_post_dz =
            d_fk * span_f * sk * (1.0 - sk) + (1.0 - 2.0 * sk);
        grad_u[pop] = -d_log_post_dz;
    }

    if (include_hyper)
    {
        const double span_mu = freq_drift_mean_max - freq_drift_mean_min;
        const double d_mu = kappa * (d_a - d_b);
        const double d_kappa = mu * d_a + (1.0 - mu) * d_b +
                               (freq_drift_conc_shape - 1.0) / kappa -
                               1.0 / freq_drift_conc_scale;
        const double d_log_post_dz_mu =
            d_mu * span_mu * s_mu * (1.0 - s_mu) + (1.0 - 2.0 * s_mu);
        const double d_log_post_dz_kappa = d_kappa * exp_zk + 1.0;
        grad_u[num_pops] = -d_log_post_dz_mu;
        grad_u[num_pops + 1] = -d_log_post_dz_kappa;
    }

    return -log_post;
}

double Chain::freq_nuts_drift_nc_potential(const double *q, double *grad_u,
                                           bool include_hyper, bool count_tx)
{
    auto &sc = freq_nuts_scratch_;
    const int num_pops = params.num_populations;
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const double lo_f = freq_min_drift;
    const double hi_f = static_cast<double>(params.max_population_drift);
    const double span_f = hi_f - lo_f;
    const double offset = static_cast<double>(params.ancestral_offset);

    double a = static_cast<double>(drift_a);
    double b = static_cast<double>(drift_b);
    double mu = a / (a + b);
    double kappa = a + b;
    double s_mu = 0.5;
    double exp_zk = 0.0;
    double log_post = 0.0;

    if (include_hyper)
    {
        const double z_mu = q[num_pops];
        const double z_kappa = q[num_pops + 1];
        if (!std::isfinite(z_mu) || !std::isfinite(z_kappa) ||
            z_kappa > max_log_drift_conc)
        {
            return pos_inf;
        }
        s_mu = sigmoid(z_mu);
        const double span_mu = freq_drift_mean_max - freq_drift_mean_min;
        mu = freq_drift_mean_min + span_mu * s_mu;
        exp_zk = std::exp(z_kappa);
        kappa = freq_drift_conc_min + exp_zk;
        if (!(mu > freq_drift_mean_min && mu < freq_drift_mean_max) ||
            !(kappa > freq_drift_conc_min && std::isfinite(kappa)) ||
            !(static_cast<float>(kappa) >= drift_conc_min))
        {
            return pos_inf;
        }
        a = mu * kappa;
        b = (1.0 - mu) * kappa;
        if (!(a > 0.0) || !(b > 0.0))
        {
            return pos_inf;
        }
        log_post += (freq_drift_conc_shape - 1.0) * std::log(kappa) -
                    kappa / freq_drift_conc_scale -
                    std::lgamma(freq_drift_conc_shape) -
                    freq_drift_conc_shape * std::log(freq_drift_conc_scale);
        log_post += std::log(span_mu) + log_sigmoid(z_mu) + log_sigmoid(-z_mu);
        log_post += z_kappa;
    }

    double log_z_trunc = 0.0;
    double d_trunc_da = 0.0;
    double d_trunc_db = 0.0;
    if (!log_beta_trunc_norm_and_grad(a, b, lo_f, hi_f, log_z_trunc, d_trunc_da,
                                      d_trunc_db))
    {
        return pos_inf;
    }
    double lg_a = 0.0, dg_a = 0.0;
    double lg_b = 0.0, dg_b = 0.0;
    double lg_ab = 0.0, dg_ab = 0.0;
    math_fast::lgamma_digamma_pos(a, lg_a, dg_a);
    math_fast::lgamma_digamma_pos(b, lg_b, dg_b);
    math_fast::lgamma_digamma_pos(a + b, lg_ab, dg_ab);
    const double log_beta_norm = lg_ab - lg_a - lg_b - log_z_trunc;

    sc.nc_drift.resize(num_pops);
    sc.nc_sqrt_drift.resize(num_pops);
    sc.nc_d_drift.assign(num_pops, 0.0);

    int total_ilr_dim = 0;
    for (int l = 0; l < num_loci; ++l)
    {
        total_ilr_dim += genotyping_data.num_alleles[l] - 1;
    }

    double d_a = 0.0;
    double d_b = 0.0;

    for (int pop = 0; pop < num_pops; ++pop)
    {
        if (!sc.pop_occupied[pop])
        {
            sc.nc_drift[pop] = static_cast<double>(drift[pop]);
            sc.nc_sqrt_drift[pop] = std::sqrt(sc.nc_drift[pop]);
            log_post += -0.5 * q[pop] * q[pop];
            grad_u[pop] = q[pop];
            continue;
        }
        const double zk = q[pop];
        if (!std::isfinite(zk))
        {
            return pos_inf;
        }
        const double sk = sigmoid(zk);
        const double fk = lo_f + span_f * sk;
        const float fk_f = static_cast<float>(fk);
        if (!(fk > lo_f && fk < hi_f) ||
            !(fk_f < 1.0f &&
              fk_f >= static_cast<float>(lo_f) &&
              fk_f <= static_cast<float>(hi_f)))
        {
            return pos_inf;
        }
        sc.nc_drift[pop] = fk;
        sc.nc_sqrt_drift[pop] = std::sqrt(fk);

        const double log_fk = std::log(fk);
        const double log_1m_fk = std::log1p(-fk);
        // Truncated Beta prior on F_k + logit Jacobian + scaling Jacobian
        // (D_k / 2) * log(F_k) for w_{kl} = w_anc_l + sqrt(F_k) * u_{kl}.
        log_post += (a - 1.0) * log_fk + (b - 1.0) * log_1m_fk + log_beta_norm;
        log_post += std::log(span_f) + log_sigmoid(zk) + log_sigmoid(-zk);
        log_post += 0.5 * static_cast<double>(total_ilr_dim) * log_fk;

        sc.nc_d_drift[pop] = (a - 1.0) / fk - (b - 1.0) / (1.0 - fk) +
                             0.5 * static_cast<double>(total_ilr_dim) / fk;
        if (include_hyper)
        {
            d_a += log_fk + dg_ab - dg_a - d_trunc_da;
            d_b += log_1m_fk + dg_ab - dg_b - d_trunc_db;
        }
    }

    // Evaluate all loci with w_{kl} = w_anc_l + sqrt(F_k) * u_{kl}.
    for (int l = 0; l < num_loci; ++l)
    {
        const int k_alleles = genotyping_data.num_alleles[l];
        const int d_l = k_alleles - 1;
        sc.v_tmp.resize(k_alleles);
        sc.grad_w.resize(d_l);
        for (int pop = 0; pop < num_pops; ++pop)
        {
            sc.tables_d[pop].resize(k_alleles);
            sc.grad_tables_d[pop].assign(k_alleles, 0.0);
            if (!sc.pop_occupied[pop])
            {
                for (int aa = 0; aa < k_alleles; ++aa)
                {
                    sc.tables_d[pop][aa] = sc.all_tables_d[pop][l][aa];
                }
                continue;
            }
            const double sf = sc.nc_sqrt_drift[pop];
            auto const &w_anc_l = sc.nc_w_anc[l];
            auto const &u_kl = sc.nc_u[pop][l];
            for (int j = 0; j < d_l; ++j)
            {
                sc.grad_w[j] = w_anc_l[j] + sf * u_kl[j];
            }
            helmert_ilr::ilr_to_simplex(sc.grad_w.data(), k_alleles,
                                        sc.v_tmp.data(),
                                        sc.tables_d[pop].data());
            if (!simplex_in_support(sc.tables_d[pop].data(), k_alleles))
            {
                return pos_inf;
            }
        }

        // Sample likelihoods & lone clones per occupied population.
        for (int pop = 0; pop < num_pops; ++pop)
        {
            if (!sc.pop_occupied[pop])
            {
                continue;
            }
            const double ll = eval_pop_summary_samples(
                l, sc.all_summaries[l][pop], sc.tables_d[pop],
                sc.grad_tables_d[pop], count_tx);
            if (!std::isfinite(ll))
            {
                return pos_inf;
            }
            log_post += ll;
        }

        // Family founder priors at locus l (once across all sites).
        for (const int fam : sc.locus_families)
        {
            const double fm = eval_family_founder_grad(fam, l, sc.tables_d,
                                                       sc.grad_tables_d, -1);
            if (!std::isfinite(fm))
            {
                return pos_inf;
            }
            log_post += fm;
        }

        // Dirichlet prior + ILR Jacobian + chain rule into dF_k.
        sc.grad_v.resize(k_alleles);
        auto const &anc_l = sc.all_p_anc_d[l];
        double anc_sum = 0.0;
        for (int aa = 0; aa < k_alleles; ++aa)
        {
            anc_sum += anc_l[aa];
        }
        for (int pop = 0; pop < num_pops; ++pop)
        {
            if (!sc.pop_occupied[pop])
            {
                continue;
            }
            const double fk = sc.nc_drift[pop];
            const double sf = sc.nc_sqrt_drift[pop];
            const double theta = (1.0 - fk) / fk;
            const double alpha_sum = offset * k_alleles + theta * anc_sum;
            double r_sum = 0.0;
            double d_sum = 0.0;
            math_fast::stirling_residuals_pos(alpha_sum, r_sum, d_sum);
            log_post += r_sum - 0.5 * std::log(alpha_sum);
            double d_theta = anc_sum * d_sum;

            helmert_ilr::softmax_vjp(sc.tables_d[pop].data(),
                                     sc.grad_tables_d[pop].data(), k_alleles,
                                     sc.grad_v.data());
            for (int aa = 0; aa < k_alleles; ++aa)
            {
                const double alpha_aa = offset + theta * anc_l[aa];
                double r_aa = 0.0;
                double d_aa = 0.0;
                math_fast::stirling_residuals_pos(alpha_aa, r_aa, d_aa);
                const double lr = math_fast::log_ratio_stable(
                    alpha_sum * sc.tables_d[pop][aa], alpha_aa);
                const double kl = math_fast::log_ratio_minus_rel(
                    alpha_sum * sc.tables_d[pop][aa], alpha_aa);
                log_post += alpha_aa * kl - r_aa + 0.5 * std::log(alpha_aa);
                sc.grad_v[aa] += alpha_aa - alpha_sum * sc.tables_d[pop][aa];
                d_theta += anc_l[aa] * (lr - d_aa);
            }
            helmert_ilr::helmert_adj(sc.grad_v.data(), k_alleles,
                                     sc.grad_w.data());
            double dot_u = 0.0;
            auto const &u_kl = sc.nc_u[pop][l];
            for (int j = 0; j < d_l; ++j)
            {
                dot_u += sc.grad_w[j] * u_kl[j];
            }
            sc.nc_d_drift[pop] +=
                (-1.0 / (fk * fk)) * d_theta + dot_u / (2.0 * sf);
        }
    }

    for (int pop = 0; pop < num_pops; ++pop)
    {
        if (!sc.pop_occupied[pop])
        {
            continue;
        }
        const double sk = sigmoid(q[pop]);
        const double d_log_post_dz =
            sc.nc_d_drift[pop] * span_f * sk * (1.0 - sk) + (1.0 - 2.0 * sk);
        grad_u[pop] = -d_log_post_dz;
    }

    if (include_hyper)
    {
        const double span_mu = freq_drift_mean_max - freq_drift_mean_min;
        const double d_mu = kappa * (d_a - d_b);
        const double d_kappa = mu * d_a + (1.0 - mu) * d_b +
                               (freq_drift_conc_shape - 1.0) / kappa -
                               1.0 / freq_drift_conc_scale;
        const double d_log_post_dz_mu =
            d_mu * span_mu * s_mu * (1.0 - s_mu) + (1.0 - 2.0 * s_mu);
        const double d_log_post_dz_kappa = d_kappa * exp_zk + 1.0;
        grad_u[num_pops] = -d_log_post_dz_mu;
        grad_u[num_pops + 1] = -d_log_post_dz_kappa;
    }

    return -log_post;
}

double Chain::freq_nuts_drift_hyper_potential(const double *z, double *grad_u)
{
    auto &sc = freq_nuts_scratch_;
    const int num_pops = params.num_populations;
    const double lo_f = freq_min_drift;
    const double hi_f = static_cast<double>(params.max_population_drift);
    const double z_mu = z[0];
    const double z_kappa = z[1];
    if (!std::isfinite(z_mu) || !std::isfinite(z_kappa) ||
        z_kappa > max_log_drift_conc)
    {
        return pos_inf;
    }
    const double s_mu = sigmoid(z_mu);
    const double span_mu = freq_drift_mean_max - freq_drift_mean_min;
    const double mu = freq_drift_mean_min + span_mu * s_mu;
    const double exp_zk = std::exp(z_kappa);
    const double kappa = freq_drift_conc_min + exp_zk;
    if (!(mu > freq_drift_mean_min && mu < freq_drift_mean_max) ||
        !(kappa > freq_drift_conc_min && std::isfinite(kappa)) ||
        !(static_cast<float>(kappa) >= drift_conc_min))
    {
        return pos_inf;
    }
    const double a = mu * kappa;
    const double b = (1.0 - mu) * kappa;
    if (!(a > 0.0) || !(b > 0.0))
    {
        return pos_inf;
    }

    double log_z_trunc = 0.0;
    double d_trunc_da = 0.0;
    double d_trunc_db = 0.0;
    if (!log_beta_trunc_norm_and_grad(a, b, lo_f, hi_f, log_z_trunc, d_trunc_da,
                                      d_trunc_db))
    {
        return pos_inf;
    }
    double lg_a = 0.0, dg_a = 0.0;
    double lg_b = 0.0, dg_b = 0.0;
    double lg_ab = 0.0, dg_ab = 0.0;
    math_fast::lgamma_digamma_pos(a, lg_a, dg_a);
    math_fast::lgamma_digamma_pos(b, lg_b, dg_b);
    math_fast::lgamma_digamma_pos(a + b, lg_ab, dg_ab);
    const double log_beta_norm = lg_ab - lg_a - lg_b - log_z_trunc;

    double log_post = (freq_drift_conc_shape - 1.0) * std::log(kappa) -
                      kappa / freq_drift_conc_scale -
                      std::lgamma(freq_drift_conc_shape) -
                      freq_drift_conc_shape * std::log(freq_drift_conc_scale);
    log_post += std::log(span_mu) + log_sigmoid(z_mu) + log_sigmoid(-z_mu);
    log_post += z_kappa;

    double d_a = 0.0;
    double d_b = 0.0;
    for (int pop = 0; pop < num_pops; ++pop)
    {
        if (!sc.pop_occupied[pop])
        {
            continue;
        }
        const double fk = static_cast<double>(drift[pop]);
        const double log_fk = std::log(fk);
        const double log_1m_fk = std::log1p(-fk);
        log_post += (a - 1.0) * log_fk + (b - 1.0) * log_1m_fk + log_beta_norm;
        d_a += log_fk + dg_ab - dg_a - d_trunc_da;
        d_b += log_1m_fk + dg_ab - dg_b - d_trunc_db;
    }

    const double d_mu = kappa * (d_a - d_b);
    const double d_kappa = mu * d_a + (1.0 - mu) * d_b +
                           (freq_drift_conc_shape - 1.0) / kappa -
                           1.0 / freq_drift_conc_scale;
    grad_u[0] = -(d_mu * span_mu * s_mu * (1.0 - s_mu) + (1.0 - 2.0 * s_mu));
    grad_u[1] = -(d_kappa * exp_zk + 1.0);
    return -log_post;
}

void Chain::update_p_nuts(int iteration)
{
    auto &sc = freq_nuts_scratch_;
    const int num_pops = params.num_populations;
    const int num_loci = static_cast<int>(genotyping_data.num_loci);

    if (params.clone_sharing && params.clone_families)
    {
        collect_family_members();
    }

    if (uses_f_model())
    {
        for (int pop = 0; pop < num_pops; ++pop)
        {
            if (pop_is_empty_for_f_model(pop))
            {
                draw_empty_population_from_prior(pop);
            }
        }
    }

    auto normal01 = [&]() -> double {
        return static_cast<double>(sampler.sample_normal(0.0f, 1.0f));
    };
    auto uniform01 = [&]() -> double {
        return static_cast<double>(sampler.sample_unif());
    };

    sc.tables_d.resize(num_pops);
    sc.grad_tables_d.resize(num_pops);

    // Joint per-locus (p_anc, p[0..K-1]) mode when known sites sample p_anc.
    if (uses_f_model() && params.sample_ancestral && params.fixed_labels &&
        params.freq_nuts_joint_locus)
    {
        collect_locus_families(sc.locus_families);
        sc.all_summaries.resize(1);
        sc.all_summaries[0].resize(num_pops);

        block_nuts::BlockNutsConfig cfg;
        cfg.max_tree_depth = nuts_joint_max_depth;
        cfg.target_accept_prob = nuts_joint_target_accept;

        for (int l = 0; l < num_loci; ++l)
        {
            if (!freq_nuts_uses_joint_locus(l))
            {
                continue;
            }
            const int k = genotyping_data.num_alleles[l];
            const int d = k - 1;
            for (int pop = 0; pop < num_pops; ++pop)
            {
                build_pop_locus_summary(pop, l, sc.all_summaries[0][pop], false);
            }
            sc.q.resize(static_cast<std::size_t>(1 + num_pops) * d);
            sc.p_anc_d.resize(k);
            for (int a = 0; a < k; ++a)
            {
                sc.p_anc_d[a] = static_cast<double>(p_anc[l][a]);
            }
            helmert_ilr::simplex_to_ilr(sc.p_anc_d.data(), k, sc.q.data());
            for (int pop = 0; pop < num_pops; ++pop)
            {
                sc.tables_d[pop].resize(k);
                for (int a = 0; a < k; ++a)
                {
                    sc.tables_d[pop][a] = static_cast<double>(p[pop][l][a]);
                }
                helmert_ilr::simplex_to_ilr(
                    sc.tables_d[pop].data(), k,
                    sc.q.data() + static_cast<std::size_t>(pop + 1) * d);
            }

            for (int a = 0; a < k; ++a)
            {
                ++p_anc_attempt[l][a];
                for (int pop = 0; pop < num_pops; ++pop)
                {
                    ++p_attempt[pop][l][a];
                }
            }

            auto eval_fn = [&](const double *q, double *grad_u) -> double {
                return freq_nuts_joint_locus_potential(l, q, grad_u, true);
            };
            const bool moved = block_nuts::step(
                freq_nuts_.nuts_joint_locus[l], sc.q, eval_fn, normal01,
                uniform01, iteration, params.burnin, cfg, sc.nuts_scratch);
            if (!moved)
            {
                continue;
            }

            sc.v_anc_tmp.resize(k);
            sc.p_anc_d.resize(k);
            helmert_ilr::ilr_to_simplex(sc.q.data(), k, sc.v_anc_tmp.data(),
                                        sc.p_anc_d.data());
            for (int a = 0; a < k; ++a)
            {
                p_anc[l][a] = static_cast<float>(sc.p_anc_d[a]);
                ++p_anc_accept[l][a];
            }
            sc.v_tmp.resize(k);
            for (int pop = 0; pop < num_pops; ++pop)
            {
                sc.tables_d[pop].resize(k);
                helmert_ilr::ilr_to_simplex(
                    sc.q.data() + static_cast<std::size_t>(pop + 1) * d, k,
                    sc.v_tmp.data(), sc.tables_d[pop].data());
                for (int a = 0; a < k; ++a)
                {
                    p[pop][l][a] = static_cast<float>(sc.tables_d[pop][a]);
                    ++p_accept[pop][l][a];
                }
                for (const int ii : samples_by_population_[pop])
                {
                    rescore_transmission(ii, l);
                    save_genotype_likelihood(ii, l);
                }
                calculate_p_prior(pop, l);
                save_p_prior(pop, l);
            }
            calculate_founder_prior(l);
            save_founder_prior(l);
            accept_llik(calc_new_likelihood());
            prior = calc_new_prior();
        }
        // Any loci not eligible for joint mode fall through to per-(pop, locus).
        bool all_joint = true;
        for (int l = 0; l < num_loci; ++l)
        {
            if (!freq_nuts_uses_joint_locus(l))
            {
                all_joint = false;
                break;
            }
        }
        if (all_joint)
        {
            return;
        }
    }

    // Per-(population, locus) Helmert ILR NUTS.
    block_nuts::BlockNutsConfig cfg;
    cfg.max_tree_depth = nuts_p_max_depth;
    cfg.target_accept_prob = nuts_p_target_accept;

    for (int pop = 0; pop < num_pops; ++pop)
    {
        if (pop_is_empty_for_f_model(pop))
        {
            continue;
        }
        for (int l = 0; l < num_loci; ++l)
        {
            if (freq_nuts_uses_joint_locus(l))
            {
                continue;
            }
            const int k = genotyping_data.num_alleles[l];
            const int d = k - 1;
            build_pop_locus_summary(pop, l, sc.single_summary, true);

            // Populate tables_d for every population so multi-site families
            // reading outsider tables see current frequencies.
            for (int other = 0; other < num_pops; ++other)
            {
                sc.tables_d[other].resize(k);
                for (int a = 0; a < k; ++a)
                {
                    sc.tables_d[other][a] = static_cast<double>(p[other][l][a]);
                }
            }
            sc.q.resize(d);
            helmert_ilr::simplex_to_ilr(sc.tables_d[pop].data(), k, sc.q.data());

            for (int a = 0; a < k; ++a)
            {
                ++p_attempt[pop][l][a];
            }

            auto eval_fn = [&](const double *w, double *grad_u) -> double {
                return freq_nuts_p_potential(pop, l, w, grad_u, true);
            };
            const bool moved = block_nuts::step(
                freq_nuts_.nuts_p[pop][l], sc.q, eval_fn, normal01, uniform01,
                iteration, params.burnin, cfg, sc.nuts_scratch);
            if (!moved)
            {
                continue;
            }

            sc.v_tmp.resize(k);
            sc.p_tmp.resize(k);
            helmert_ilr::ilr_to_simplex(sc.q.data(), k, sc.v_tmp.data(),
                                        sc.p_tmp.data());
            for (int a = 0; a < k; ++a)
            {
                p[pop][l][a] = static_cast<float>(sc.p_tmp[a]);
                ++p_accept[pop][l][a];
            }
            for (const int ii : samples_by_population_[pop])
            {
                rescore_transmission(ii, l);
                save_genotype_likelihood(ii, l);
            }
            calculate_p_prior(pop, l);
            save_p_prior(pop, l);
            calculate_founder_prior(l);
            save_founder_prior(l);
            accept_llik(calc_new_likelihood());
            prior = calc_new_prior();
        }
    }
}

void Chain::update_p_anc_nuts(int iteration)
{
    if (!uses_f_model() || !params.sample_ancestral)
    {
        return;
    }
    auto &sc = freq_nuts_scratch_;
    const int num_pops = params.num_populations;
    const int num_loci = static_cast<int>(genotyping_data.num_loci);

    sc.all_tables_d.resize(num_pops);
    bool any_empty = false;
    for (int pop = 0; pop < num_pops; ++pop)
    {
        if (pop_is_empty_for_f_model(pop))
        {
            any_empty = true;
            continue;
        }
        sc.all_tables_d[pop].resize(num_loci);
        for (int l = 0; l < num_loci; ++l)
        {
            const int k = genotyping_data.num_alleles[l];
            sc.all_tables_d[pop][l].resize(k);
            for (int a = 0; a < k; ++a)
            {
                sc.all_tables_d[pop][l][a] = static_cast<double>(p[pop][l][a]);
            }
        }
    }

    auto normal01 = [&]() -> double {
        return static_cast<double>(sampler.sample_normal(0.0f, 1.0f));
    };
    auto uniform01 = [&]() -> double {
        return static_cast<double>(sampler.sample_unif());
    };

    block_nuts::BlockNutsConfig cfg;
    cfg.max_tree_depth = nuts_anc_max_depth;
    cfg.target_accept_prob = nuts_anc_target_accept;

    bool any_moved = false;
    for (int l = 0; l < num_loci; ++l)
    {
        if (freq_nuts_uses_joint_locus(l))
        {
            continue;
        }
        const int k = genotyping_data.num_alleles[l];
        const int d = k - 1;
        sc.p_anc_d.resize(k);
        for (int a = 0; a < k; ++a)
        {
            sc.p_anc_d[a] = static_cast<double>(p_anc[l][a]);
            ++p_anc_attempt[l][a];
        }
        sc.q.resize(d);
        helmert_ilr::simplex_to_ilr(sc.p_anc_d.data(), k, sc.q.data());

        // Marginalize empty populations out of p_anc's target and redraw them
        // from the updated prior afterward (exact partially collapsed Gibbs).
        auto eval_fn = [&](const double *w, double *grad_u) -> double {
            return freq_nuts_p_anc_potential(l, w, grad_u, false);
        };
        const bool moved = block_nuts::step(
            freq_nuts_.nuts_p_anc[l], sc.q, eval_fn, normal01, uniform01,
            iteration, params.burnin, cfg, sc.nuts_scratch);
        if (!moved)
        {
            continue;
        }
        any_moved = true;
        sc.v_anc_tmp.resize(k);
        sc.p_anc_d.resize(k);
        helmert_ilr::ilr_to_simplex(sc.q.data(), k, sc.v_anc_tmp.data(),
                                    sc.p_anc_d.data());
        for (int a = 0; a < k; ++a)
        {
            p_anc[l][a] = static_cast<float>(sc.p_anc_d[a]);
            ++p_anc_accept[l][a];
        }
        for (int pop = 0; pop < num_pops; ++pop)
        {
            if (!pop_is_empty_for_f_model(pop))
            {
                calculate_p_prior(pop, l);
                save_p_prior(pop, l);
            }
        }
    }

    if (any_moved)
    {
        if (any_empty)
        {
            for (int pop = 0; pop < num_pops; ++pop)
            {
                if (pop_is_empty_for_f_model(pop))
                {
                    draw_empty_population_from_prior(pop);
                }
            }
        }
        prior = calc_new_prior();
    }
}

void Chain::update_drift_nuts(int iteration)
{
    if (!uses_f_model())
    {
        return;
    }
    auto &sc = freq_nuts_scratch_;
    const int num_pops = params.num_populations;
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const bool include_hyper = params.hierarchical_drift;
    const int dim = num_pops + (include_hyper ? 2 : 0);
    const double lo_f = freq_min_drift;
    const double hi_f = static_cast<double>(params.max_population_drift);

    sc.pop_occupied.assign(num_pops, 0);
    bool any_occupied = false;
    bool any_empty = false;
    for (int pop = 0; pop < num_pops; ++pop)
    {
        if (pop_is_empty_for_f_model(pop))
        {
            any_empty = true;
        }
        else
        {
            sc.pop_occupied[pop] = 1;
            any_occupied = true;
        }
    }
    if (!any_occupied)
    {
        return;
    }

    // Cache double copies of p_anc and p for centered drift evaluation.
    sc.all_p_anc_d.resize(num_loci);
    for (int l = 0; l < num_loci; ++l)
    {
        const int k = genotyping_data.num_alleles[l];
        sc.all_p_anc_d[l].resize(k);
        for (int a = 0; a < k; ++a)
        {
            sc.all_p_anc_d[l][a] = static_cast<double>(p_anc[l][a]);
        }
    }
    sc.all_tables_d.resize(num_pops);
    for (int pop = 0; pop < num_pops; ++pop)
    {
        sc.all_tables_d[pop].resize(num_loci);
        for (int l = 0; l < num_loci; ++l)
        {
            const int k = genotyping_data.num_alleles[l];
            sc.all_tables_d[pop][l].resize(k);
            for (int a = 0; a < k; ++a)
            {
                sc.all_tables_d[pop][l][a] = static_cast<double>(p[pop][l][a]);
            }
        }
    }

    auto normal01 = [&]() -> double {
        return static_cast<double>(sampler.sample_normal(0.0f, 1.0f));
    };
    auto uniform01 = [&]() -> double {
        return static_cast<double>(sampler.sample_unif());
    };

    auto pack_drift_q = [&]() {
        sc.q.resize(dim);
        for (int pop = 0; pop < num_pops; ++pop)
        {
            sc.q[pop] = sc.pop_occupied[pop]
                            ? bounded_logit(static_cast<double>(drift[pop]),
                                            lo_f, hi_f)
                            : normal01();
        }
        if (include_hyper)
        {
            const double kappa =
                static_cast<double>(drift_a) + static_cast<double>(drift_b);
            const double mu = static_cast<double>(drift_a) / kappa;
            sc.q[num_pops] =
                bounded_logit(mu, freq_drift_mean_min, freq_drift_mean_max);
            sc.q[num_pops + 1] = std::log(
                std::max(kappa - freq_drift_conc_min, bounded_logit_margin));
        }
    };

    // 1. Centered dense-mass NUTS on (drift[0..K-1], [mu, kappa]) holding p fixed.
    {
        pack_drift_q();
        block_nuts::BlockNutsConfig cfg;
        cfg.max_tree_depth = nuts_drift_centered_max_depth;
        cfg.target_accept_prob = nuts_drift_centered_target_accept;

        auto eval_fn = [&](const double *q, double *grad_u) -> double {
            return freq_nuts_drift_centered_potential(q, grad_u, include_hyper);
        };
        const bool moved = block_nuts::step(
            freq_nuts_.nuts_drift_centered, sc.q, eval_fn, normal01, uniform01,
            iteration, params.burnin, cfg, sc.nuts_scratch);
        if (moved)
        {
            if (include_hyper)
            {
                const double mu =
                    freq_drift_mean_min +
                    (freq_drift_mean_max - freq_drift_mean_min) *
                        sigmoid(sc.q[num_pops]);
                const double kappa =
                    freq_drift_conc_min + std::exp(sc.q[num_pops + 1]);
                drift_a = static_cast<float>(mu * kappa);
                drift_b = static_cast<float>((1.0 - mu) * kappa);
                ++drift_mean_accept;
                ++drift_conc_accept;
                calculate_drift_hyper_prior();
            }
            for (int pop = 0; pop < num_pops; ++pop)
            {
                if (!sc.pop_occupied[pop])
                {
                    continue;
                }
                const double fk = lo_f + (hi_f - lo_f) * sigmoid(sc.q[pop]);
                drift[pop] = static_cast<float>(fk);
                ++drift_accept[pop];
                calculate_drift_prior(pop);
                drift_prior_old[pop] = drift_prior_new[pop];
                for (int l = 0; l < num_loci; ++l)
                {
                    calculate_p_prior(pop, l);
                    save_p_prior(pop, l);
                }
            }
            if (any_empty && include_hyper)
            {
                for (int pop = 0; pop < num_pops; ++pop)
                {
                    if (!sc.pop_occupied[pop])
                    {
                        draw_empty_population_from_prior(pop);
                    }
                }
            }
            prior = calc_new_prior();
        }
    }

    // 2. Non-centered dense-mass NUTS moving (drift, p, [mu, kappa]) jointly
    //    with standardized ILR residuals u_{kl} = (w_{kl} - w_anc_l) / sqrt(F_k)
    //    held fixed, eliminating the small-F_k funnel.
    if (!params.freq_nuts_noncentered ||
        (iteration % nuts_drift_nc_stride != 0))
    {
        return;
    }

    if (params.clone_sharing && params.clone_families)
    {
        collect_family_members();
    }
    collect_locus_families(sc.locus_families);

    sc.all_summaries.resize(num_loci);
    sc.nc_w_anc.resize(num_loci);
    sc.nc_u.resize(num_pops);
    for (int pop = 0; pop < num_pops; ++pop)
    {
        sc.nc_u[pop].resize(num_loci);
    }
    sc.tables_d.resize(num_pops);
    sc.grad_tables_d.resize(num_pops);

    for (int l = 0; l < num_loci; ++l)
    {
        const int k = genotyping_data.num_alleles[l];
        const int d = k - 1;
        sc.all_summaries[l].resize(num_pops);
        sc.nc_w_anc[l].resize(d);
        helmert_ilr::simplex_to_ilr(sc.all_p_anc_d[l].data(), k,
                                    sc.nc_w_anc[l].data());
        for (int pop = 0; pop < num_pops; ++pop)
        {
            if (!sc.pop_occupied[pop])
            {
                continue;
            }
            build_pop_locus_summary(pop, l, sc.all_summaries[l][pop], false);
            sc.nc_u[pop][l].resize(d);
            helmert_ilr::simplex_to_ilr(sc.all_tables_d[pop][l].data(), k,
                                        sc.nc_u[pop][l].data());
            const double inv_sqrt_f =
                1.0 / std::sqrt(static_cast<double>(drift[pop]));
            for (int j = 0; j < d; ++j)
            {
                sc.nc_u[pop][l][j] =
                    (sc.nc_u[pop][l][j] - sc.nc_w_anc[l][j]) * inv_sqrt_f;
            }
        }
    }

    pack_drift_q();
    block_nuts::BlockNutsConfig nc_cfg;
    nc_cfg.max_tree_depth = nuts_drift_nc_max_depth;
    nc_cfg.target_accept_prob = nuts_drift_nc_target_accept;

    auto nc_eval_fn = [&](const double *q, double *grad_u) -> double {
        return freq_nuts_drift_nc_potential(q, grad_u, include_hyper, true);
    };
    const int nc_iter = iteration / nuts_drift_nc_stride;
    const int nc_burnin =
        (params.burnin + nuts_drift_nc_stride - 1) / nuts_drift_nc_stride;
    const bool nc_moved = block_nuts::step(
        freq_nuts_.nuts_drift_nc, sc.q, nc_eval_fn, normal01, uniform01,
        nc_iter, nc_burnin, nc_cfg, sc.nuts_scratch);
    if (!nc_moved)
    {
        return;
    }

    if (include_hyper)
    {
        const double mu =
            freq_drift_mean_min +
            (freq_drift_mean_max - freq_drift_mean_min) *
                sigmoid(sc.q[num_pops]);
        const double kappa = freq_drift_conc_min + std::exp(sc.q[num_pops + 1]);
        drift_a = static_cast<float>(mu * kappa);
        drift_b = static_cast<float>((1.0 - mu) * kappa);
        ++drift_mean_accept;
        ++drift_conc_accept;
        calculate_drift_hyper_prior();
    }

    for (int pop = 0; pop < num_pops; ++pop)
    {
        if (!sc.pop_occupied[pop])
        {
            continue;
        }
        const double fk = lo_f + (hi_f - lo_f) * sigmoid(sc.q[pop]);
        const double sf = std::sqrt(fk);
        drift[pop] = static_cast<float>(fk);
        ++drift_accept[pop];
        calculate_drift_prior(pop);
        drift_prior_old[pop] = drift_prior_new[pop];

        for (int l = 0; l < num_loci; ++l)
        {
            const int k = genotyping_data.num_alleles[l];
            const int d = k - 1;
            sc.v_tmp.resize(k);
            sc.p_tmp.resize(k);
            sc.grad_w.resize(d);
            for (int j = 0; j < d; ++j)
            {
                sc.grad_w[j] = sc.nc_w_anc[l][j] + sf * sc.nc_u[pop][l][j];
            }
            helmert_ilr::ilr_to_simplex(sc.grad_w.data(), k, sc.v_tmp.data(),
                                        sc.p_tmp.data());
            for (int a = 0; a < k; ++a)
            {
                p[pop][l][a] = static_cast<float>(sc.p_tmp[a]);
            }
            for (const int ii : samples_by_population_[pop])
            {
                rescore_transmission(ii, l);
                save_genotype_likelihood(ii, l);
            }
            calculate_p_prior(pop, l);
            save_p_prior(pop, l);
        }
    }

    for (int l = 0; l < num_loci; ++l)
    {
        calculate_founder_prior(l);
        save_founder_prior(l);
    }

    if (any_empty && include_hyper)
    {
        for (int pop = 0; pop < num_pops; ++pop)
        {
            if (!sc.pop_occupied[pop])
            {
                draw_empty_population_from_prior(pop);
            }
        }
    }

    accept_llik(calc_new_likelihood());
    prior = calc_new_prior();
}

void Chain::update_drift_hyper_nuts(int iteration)
{
    if (!uses_f_model() || !params.hierarchical_drift)
    {
        return;
    }
    auto &sc = freq_nuts_scratch_;
    const int num_pops = params.num_populations;
    sc.pop_occupied.assign(num_pops, 0);
    bool any_occupied = false;
    for (int pop = 0; pop < num_pops; ++pop)
    {
        if (!pop_is_empty_for_f_model(pop))
        {
            sc.pop_occupied[pop] = 1;
            any_occupied = true;
        }
    }
    if (!any_occupied)
    {
        return;
    }

    const double kappa =
        static_cast<double>(drift_a) + static_cast<double>(drift_b);
    const double mu = static_cast<double>(drift_a) / kappa;
    sc.q.resize(2);
    sc.q[0] = bounded_logit(mu, freq_drift_mean_min, freq_drift_mean_max);
    sc.q[1] =
        std::log(std::max(kappa - freq_drift_conc_min, bounded_logit_margin));

    auto normal01 = [&]() -> double {
        return static_cast<double>(sampler.sample_normal(0.0f, 1.0f));
    };
    auto uniform01 = [&]() -> double {
        return static_cast<double>(sampler.sample_unif());
    };

    block_nuts::BlockNutsConfig cfg;
    cfg.max_tree_depth = nuts_hyper_max_depth;
    cfg.target_accept_prob = nuts_hyper_target_accept;

    auto eval_fn = [&](const double *z, double *grad_u) -> double {
        return freq_nuts_drift_hyper_potential(z, grad_u);
    };
    const bool moved = block_nuts::step(
        freq_nuts_.nuts_drift_hyper, sc.q, eval_fn, normal01, uniform01,
        iteration, params.burnin, cfg, sc.nuts_scratch);
    if (!moved)
    {
        return;
    }

    const double new_mu =
        freq_drift_mean_min +
        (freq_drift_mean_max - freq_drift_mean_min) * sigmoid(sc.q[0]);
    const double new_kappa = freq_drift_conc_min + std::exp(sc.q[1]);
    drift_a = static_cast<float>(new_mu * new_kappa);
    drift_b = static_cast<float>((1.0 - new_mu) * new_kappa);
    ++drift_mean_accept;
    ++drift_conc_accept;

    for (int pop = 0; pop < num_pops; ++pop)
    {
        if (!sc.pop_occupied[pop])
        {
            draw_empty_population_from_prior(pop);
        }
        else
        {
            calculate_drift_prior(pop);
            drift_prior_old[pop] = drift_prior_new[pop];
        }
    }
    calculate_drift_hyper_prior();
    prior = calc_new_prior();
}
