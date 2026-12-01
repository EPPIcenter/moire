// The site field (ADR-0017, step 4): see site_field.h for the model.
// Under site_field_sampler = "rw" (default), update_site_field runs:
//   site_field_sites      a random walk on g at one site, locus and allele;
//                         rescored in O(sites) from the cached R^{-1} g
//   site_field_pcn        a Crank-Nicolson step on one locus and allele's
//                         whole field, which keeps its prior, so the ratio
//                         is the likelihood's (and the founders')
//   site_field_hyper      each hyperparameter, once with g held (prior
//                         only) and once with the whitened field held, which
//                         moves the tables with it
//   site_field_ancestor   the ancestral table, once with the tables held
//                         (prior only) and once with g held
// Under site_field_sampler = "nuts", update_site_field dispatches to
// update_site_field_nuts, running three dynamic multinomial NUTS blocks:
//   site_field_nuts_joint           joint non-centered (u, w_anc, z_var,
//                                   z_len, z_nugget) with a 3x3 dense
//                                   hyperparameter mass block
//   site_field_nuts_anc_held        per-locus tables-held ancestral ILR
//                                   block (prior only, curvature-rescaled)
//   site_field_nuts_hyper_centered  3D dense-mass (z_var, z_len, z_nugget)
//                                   with g held via S_G (prior only)
// Implementation notes for the NUTS path:
//   - Chain stores p_anc and site tables p in single-precision float while
//     NUTS integrates in double; writing p_anc back introduces ~1e-7 rounding
//     relative to the double proposal, so both double and cast-to-float
//     values are checked against table_floor inside the potentials.
//   - site_field_locus_llik_and_grad evaluates TransmissionProcess directly
//     in double without incrementing Chain::tx_evals_ (which counts
//     calculate_genotype_likelihood calls).
// A table with an entry below table_floor is outside the support: every
// move that changes a table rejects it.

#include "chain.h"
#include "dense_linalg.h"
#include "helmert_ilr.h"
#include "mcmc_utils.h"
#include "site_field.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace
{
constexpr double table_floor = 1e-12;
constexpr double log_two_pi = 1.8378770664093453;
// Added to R's diagonal, so that two sites at one point keep R positive
// definite as the nugget goes to 0.
constexpr double kernel_jitter = 1e-8;
// NUTS block depths and acceptance targets for inner site-field Gibbs blocks.
// Target accept 0.90 for the joint block keeps divergences < 1% in the tight
// small-variance GP funnel when clones absorb between-site clustering.
constexpr int nuts_joint_max_depth = 5;
constexpr int nuts_anc_held_max_depth = 4;
constexpr int nuts_hyper_centered_max_depth = 5;
constexpr double nuts_joint_target_accept = 0.90;
constexpr double nuts_hyper_target_accept = 0.85;
// Dense mass matrix cap for held-tables ancestral ILR blocks; larger loci use
// diagonal adaptation so warmup stays well-conditioned within standard burn-in.
constexpr int nuts_anc_dense_max_dim = 8;
// Clamping margin when inverting the bounded-logit length transform.
constexpr double bounded_logit_margin = 1e-12;
// Floors on variance and 1' R^{-1} 1 when rescaling held-tables ancestral
// ILR coordinates to O(1) conditional curvature.
constexpr double anc_cond_var_floor = 1e-12;
constexpr double anc_cond_quad_floor = 1e-6;

double sigmoid(double z) noexcept
{
    if (z >= 0.0)
    {
        return 1.0 / (1.0 + std::exp(-z));
    }
    const double ez = std::exp(z);
    return ez / (1.0 + ez);
}

double log_sigmoid(double z) noexcept
{
    if (z >= 0.0)
    {
        return -std::log1p(std::exp(-z));
    }
    return z - std::log1p(std::exp(z));
}

double bounded_logit(double x, double lo, double hi) noexcept
{
    const double frac = std::clamp((x - lo) / (hi - lo), bounded_logit_margin,
                                   1.0 - bounded_logit_margin);
    return std::log(frac) - std::log1p(-frac);
}

void adapt(float &sd, int accept, int attempt, int iteration, int burnin,
           float cap)
{
    if (iteration >= burnin or attempt <= 15)
    {
        return;
    }
    const float rate = (accept + 1.0f) / (attempt + 1.0f);
    sd += (rate - 0.23f) / std::sqrt(static_cast<float>(attempt + 1));
    sd = std::min(std::max(sd, 0.01f), cap);
}

double logit(double x) { return std::log(x) - std::log1p(-x); }
double expit(double x) { return 1.0 / (1.0 + std::exp(-x)); }

// A logit random walk on entry idx of a simplex, the other entries rescaled
// to fill the rest (as update_p_anc): writes the proposal into `out` and
// returns the log Jacobian term, or false in `ok` if an entry falls below
// the floor.
double propose_simplex_entry(std::vector<float> const &table, int idx, float sd,
                             Sampler &sampler, std::vector<float> &out, bool &ok)
{
    const int k = static_cast<int>(table.size());
    auto logit_prop = UtilFunctions::logitVec(table);
    const float logit_curr = logit_prop[idx];
    const float logit_new = sampler.sample_epsilon(logit_curr, sd);
    const auto curr_pq = UtilFunctions::log_pq(logit_curr);
    const auto prop_pq = UtilFunctions::log_pq(logit_new);
    logit_prop.erase(logit_prop.begin() + idx);
    const float ls = prop_pq.second - UtilFunctions::logitSum(logit_prop);
    logit_prop = UtilFunctions::logitScale(logit_prop, ls);
    logit_prop.insert(logit_prop.begin() + idx, logit_new);
    out = UtilFunctions::expitVec(logit_prop);
    ok = std::all_of(out.begin(), out.end(),
                     [](float v) { return v >= table_floor; });
    return (prop_pq.first - curr_pq.first) +
           (k - 1) * (prop_pq.second - curr_pq.second);
}
}  // namespace

bool SiteField::build_kernel(double new_length, double new_nugget)
{
    const int n = num_sites;
    std::vector<double> r(n * n, 0.0);
    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j <= i; ++j)
        {
            double v = (1.0 - new_nugget) * std::exp(-dist[i * n + j] / new_length);
            if (i == j)
            {
                v += new_nugget + kernel_jitter;
            }
            r[i * n + j] = v;
            r[j * n + i] = v;
        }
    }
    if (!dense::cholesky(r, n))
    {
        return false;
    }
    lower = std::move(r);
    precision = dense::chol_inverse(lower, n);
    log_det = 2.0 * dense::log_det_chol(lower, n);
    precision_ones.assign(n, 0.0);
    ones_quad = 0.0;
    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j < n; ++j)
        {
            precision_ones[i] += precision[i * n + j];
        }
        ones_quad += precision_ones[i];
    }
    length = new_length;
    nugget = new_nugget;
    return true;
}

double SiteField::scale(double anc) const
{
    const double a = std::max(anc, scale_floor);
    return variance / a;
}

double SiteField::log_density(double q, double s) const
{
    return -0.5 * (num_sites * (log_two_pi + std::log(s)) + log_det + q / s);
}

void SiteField::refresh(int locus, int allele)
{
    const int n = num_sites;
    auto const &x = g[locus][allele];
    auto &out = precision_g[locus][allele];
    out.assign(n, 0.0);
    double q = 0.0;
    for (int i = 0; i < n; ++i)
    {
        double sum = 0.0;
        for (int j = 0; j < n; ++j)
        {
            sum += precision[i * n + j] * x[j];
        }
        out[i] = sum;
        q += sum * x[i];
    }
    quad[locus][allele] = q;
}

double SiteField::hyper_log_prior() const { return -std::log(length); }

// ---------------------------------------------------------------------------

void Chain::initialize_site_field()
{
    auto &f = site_field_;
    const int n = params.num_populations;
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    f.num_sites = n;
    f.dist.assign(n * n, 0.0);
    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j < n; ++j)
        {
            const double dx = params.site_x[i] - params.site_x[j];
            const double dy = params.site_y[i] - params.site_y[j];
            f.dist[i * n + j] = std::sqrt(dx * dx + dy * dy);
        }
    }
    f.length_min = params.site_field_length_min;
    f.length_max = params.site_field_length_max;
    f.variance = 0.05;
    if (!f.build_kernel(std::sqrt(f.length_min * f.length_max), 0.5))
    {
        throw std::runtime_error("the site field's kernel is not positive definite");
    }

    std::vector<int> all_samples(genotyping_data.num_samples);
    std::iota(all_samples.begin(), all_samples.end(), 0);
    p_anc.assign(num_loci, {});
    for (int mode = 0; mode < 2; ++mode)
    {
        f.anc_sd[mode].assign(num_loci, {});
        f.anc_accept[mode].assign(num_loci, {});
        f.anc_attempt[mode].assign(num_loci, {});
    }
    f.g.assign(num_loci, {});
    f.precision_g.assign(num_loci, {});
    f.quad.assign(num_loci, {});
    f.term.assign(num_loci, {});
    f.pcn_beta.assign(num_loci, {});
    f.pcn_accept.assign(num_loci, {});
    f.pcn_attempt.assign(num_loci, {});
    for (int l = 0; l < num_loci; ++l)
    {
        auto anc = empirical_allele_frequencies(l, all_samples);
        double total = 0.0;
        for (float &a : anc)
        {
            a = std::max(a, 1e-3f);
            total += a;
        }
        for (float &a : anc)
        {
            a = static_cast<float>(a / total);
        }
        p_anc[l] = anc;
        const int k = static_cast<int>(anc.size());
        for (int mode = 0; mode < 2; ++mode)
        {
            f.anc_sd[mode][l].assign(k, 1.0f);
            f.anc_accept[mode][l].assign(k, 0);
            f.anc_attempt[mode][l].assign(k, 0);
        }
        f.g[l].assign(k, std::vector<double>(n, 0.0));
        f.precision_g[l].assign(k, std::vector<double>(n, 0.0));
        f.quad[l].assign(k, 0.0);
        f.term[l].assign(k, 0.0);
        f.pcn_beta[l].assign(k, 0.3f);
        f.pcn_accept[l].assign(k, 0);
        f.pcn_attempt[l].assign(k, 0);
        for (int d = 0; d < n; ++d)
        {
            p_prop_var[d][l].assign(k, 0.3f);
        }
    }
    if (params.site_field_use_nuts)
    {
        int joint_off = 0;
        f.nuts_anc_held.resize(num_loci);
        for (int l = 0; l < num_loci; ++l)
        {
            const int k = static_cast<int>(p_anc[l].size());
            joint_off += n * k + (k - 1);
            std::vector<std::vector<int>> anc_blocks;
            if (k - 1 >= 2 && k - 1 <= nuts_anc_dense_max_dim)
            {
                std::vector<int> blk(k - 1);
                std::iota(blk.begin(), blk.end(), 0);
                anc_blocks.push_back(std::move(blk));
            }
            f.nuts_anc_held[l].init(k - 1, params.burnin, anc_blocks);
        }
        const std::vector<std::vector<int>> joint_blocks = {
            {joint_off, joint_off + 1, joint_off + 2}};
        f.nuts_joint.init(joint_off + 3, params.burnin, joint_blocks);
        const std::vector<std::vector<int>> hyper_blocks = {{0, 1, 2}};
        f.nuts_hyper_centered.init(3, params.burnin, hyper_blocks);
    }
    refresh_site_field();
}

void Chain::refresh_site_field()
{
    auto &f = site_field_;
    if (!f.build_kernel(f.length, f.nugget))
    {
        throw std::runtime_error("the site field's kernel is not positive definite");
    }
    double total = f.hyper_log_prior();
    for (std::size_t l = 0; l < f.g.size(); ++l)
    {
        for (std::size_t a = 0; a < f.g[l].size(); ++a)
        {
            f.refresh(l, a);
            f.term[l][a] = f.log_density(f.quad[l][a], f.scale(p_anc[l][a]));
            total += f.term[l][a];
        }
        for (int d = 0; d < f.num_sites; ++d)
        {
            site_field_table(d, l, p[d][l]);
        }
    }
    site_field_prior_ = total;
}

bool Chain::site_field_table(int site, int locus, std::vector<float> &out) const
{
    auto const &f = site_field_;
    auto const &anc = p_anc[locus];
    const int k = static_cast<int>(anc.size());
    double top = -std::numeric_limits<double>::infinity();
    std::vector<double> x(k);
    for (int a = 0; a < k; ++a)
    {
        x[a] = std::log(static_cast<double>(anc[a])) + f.g[locus][a][site];
        top = std::max(top, x[a]);
    }
    double total = 0.0;
    for (int a = 0; a < k; ++a)
    {
        x[a] = std::exp(x[a] - top);
        total += x[a];
    }
    out.resize(k);
    bool ok = true;
    for (int a = 0; a < k; ++a)
    {
        const double v = x[a] / total;
        ok = ok and v >= table_floor;
        out[a] = static_cast<float>(v);
    }
    return ok;
}

bool Chain::site_field_locus_tables(int locus)
{
    bool ok = true;
    for (int d = 0; d < site_field_.num_sites; ++d)
    {
        ok = site_field_table(d, locus, p[d][locus]) and ok;
    }
    return ok;
}

void Chain::update_site_field(int iteration)
{
    if (params.site_field_use_nuts)
    {
        update_site_field_nuts(iteration);
        return;
    }
    site_field_sites(iteration);
    site_field_pcn(iteration);
    for (int which = 0; which < 3; ++which)
    {
        site_field_hyper(iteration, which, false);
        site_field_hyper(iteration, which, true);
    }
    site_field_ancestor(iteration, true);
    site_field_ancestor(iteration, false);
}

void Chain::site_field_sites(int iteration)
{
    auto &f = site_field_;
    const int n = f.num_sites;
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    std::vector<int> loci(num_loci);
    std::iota(loci.begin(), loci.end(), 0);
    // The founder prior's terms, indexed once for the move: each site's
    // proposals rescore and keep their own.
    index_all_founder_terms();
    for (int d = 0; d < n; ++d)
    {
        const auto &members = samples_by_population_[d];
        sampler.shuffle_vec(loci);
        for (const int l : loci)
        {
            if (params.marginalize_latents)
            {
                prepare_member_terms(d, l);
            }
            const int k = static_cast<int>(p[d][l].size());
            for (int rep = 0; rep < k; ++rep)
            {
                const int a = sampler.sample_random_int(0, k - 1);
                float &sd = p_prop_var[d][l][a];
                ++p_attempt[d][l][a];
                const double eps = sampler.sample_epsilon(0.0f, sd);
                auto &x = f.g[l][a];
                const double q_new = f.quad[l][a] + 2.0 * eps * f.precision_g[l][a][d] +
                                     eps * eps * f.precision[d * n + d];
                const double term_new = f.log_density(q_new, f.scale(p_anc[l][a]));
                const double term_old = f.term[l][a];

                p_prev_ = p[d][l];
                x[d] += eps;
                if (!site_field_table(d, l, p[d][l]))
                {
                    x[d] -= eps;
                    p[d][l] = p_prev_;
                    continue;
                }
                // Moving one entry g[l][a][d] rescales every other allele in
                // p[d][l] by a common softmax factor, matching SALT's
                // structure. Under marginalize_latents, score via PowerSumSalt
                // and leave live terms untouched on rejection.
                bool written = false;
                double new_llik = 0.0;
                if (params.marginalize_latents)
                {
                    const double change = score_member_terms(d, l, a);
                    written = std::isnan(change);
                    new_llik = calc_new_likelihood() + change;
                    if (written)
                    {
                        write_member_terms(d, l);
                        new_llik = calc_new_likelihood();
                    }
                }
                else
                {
                    for (const int i : members)
                    {
                        calculate_genotype_likelihood(i, l);
                    }
                    written = true;
                    new_llik = calc_new_likelihood();
                }
                calculate_founder_prior(l, d);
                site_field_prior_ += term_new - term_old;
                const double new_prior = calc_new_prior();
                if (mh_reject(tempered_llik_change(new_llik) + new_prior - prior))
                {
                    x[d] -= eps;
                    p[d][l] = p_prev_;
                    site_field_prior_ -= term_new - term_old;
                    if (written)
                    {
                        for (const int i : members)
                        {
                            restore_genotype_likelihood(i, l);
                        }
                    }
                    restore_founder_prior(l);
                }
                else
                {
                    if (!written)
                    {
                        write_member_terms(d, l);
                    }
                    accept_llik(calc_new_likelihood());
                    prior = new_prior;
                    for (const int i : members)
                    {
                        save_genotype_likelihood(i, l);
                    }
                    if (params.marginalize_latents)
                    {
                        refresh_member_terms(d, l, a);
                    }
                    save_founder_prior(l);
                    keep_founder_terms(l);
                    f.quad[l][a] = q_new;
                    f.term[l][a] = term_new;
                    auto &pg = f.precision_g[l][a];
                    for (int e = 0; e < n; ++e)
                    {
                        pg[e] += eps * f.precision[e * n + d];
                    }
                    ++p_accept[d][l][a];
                }
                adapt(sd, p_accept[d][l][a], p_attempt[d][l][a], iteration,
                      params.burnin, 5.0f);
            }
        }
    }
}

void Chain::site_field_pcn(int iteration)
{
    auto &f = site_field_;
    const int n = f.num_sites;
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const int num_samples = static_cast<int>(genotyping_data.num_samples);
    std::vector<std::vector<float>> saved_tables(n);
    std::vector<double> z(n);
    for (int l = 0; l < num_loci; ++l)
    {
        const int k = static_cast<int>(p_anc[l].size());
        for (int a = 0; a < k; ++a)
        {
            float &beta = f.pcn_beta[l][a];
            ++f.pcn_attempt[l][a];
            const double b = std::min(0.99, static_cast<double>(beta));
            const double keep = std::sqrt(1.0 - b * b);
            const double root_s = std::sqrt(f.scale(p_anc[l][a]));
            for (double &zi : z)
            {
                zi = sampler.sample_epsilon(0.0f, 1.0f);
            }
            const auto u = dense::chol_multiply(f.lower, z);
            auto &x = f.g[l][a];
            const auto saved_x = x;
            for (int d = 0; d < n; ++d)
            {
                x[d] = keep * x[d] + b * root_s * u[d];
                saved_tables[d] = p[d][l];
            }
            const auto restore_tables = [&] {
                x = saved_x;
                for (int d = 0; d < n; ++d)
                {
                    p[d][l] = saved_tables[d];
                }
            };
            if (!site_field_locus_tables(l))
            {
                restore_tables();
                continue;
            }
            for (int i = 0; i < num_samples; ++i)
            {
                calculate_genotype_likelihood(i, l);
            }
            calculate_founder_prior(l);
            const double new_llik = calc_new_likelihood();
            // The field's prior term is unchanged here: the step keeps it.
            const double new_prior = calc_new_prior();
            if (mh_reject(tempered_llik_change(new_llik) + new_prior - prior))
            {
                restore_tables();
                for (int i = 0; i < num_samples; ++i)
                {
                    restore_genotype_likelihood(i, l);
                }
                restore_founder_prior(l);
            }
            else
            {
                accept_llik(new_llik);
                for (int i = 0; i < num_samples; ++i)
                {
                    save_genotype_likelihood(i, l);
                }
                save_founder_prior(l);
                f.refresh(l, a);
                const double term_new = f.log_density(f.quad[l][a], f.scale(p_anc[l][a]));
                site_field_prior_ += term_new - f.term[l][a];
                f.term[l][a] = term_new;
                prior = calc_new_prior();
                ++f.pcn_accept[l][a];
            }
            adapt(beta, f.pcn_accept[l][a], f.pcn_attempt[l][a], iteration,
                  params.burnin, 0.99f);
        }
    }
}

// which: 0 variance, 1 length, 2 nugget. Held: g stays, and only the
// field's prior changes. Transported: the whitened field w, with
// g = sqrt(s) L w, stays, so the tables move and the ratio is the
// likelihood's, the founders' and the hyperparameter's own; the field's
// prior on w does not change. Each is on the logit scale (variance,
// nugget) or the log scale (length), with its Jacobian.
void Chain::site_field_hyper(int iteration, int which, bool transported)
{
    auto &f = site_field_;
    const int n = f.num_sites;
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const int num_samples = static_cast<int>(genotyping_data.num_samples);
    const int mode = transported ? 1 : 0;
    float &sd = f.hyper_sd[mode][which];
    ++f.hyper_attempt[mode][which];

    const double current = which == 0 ? f.variance : which == 1 ? f.length : f.nugget;
    double proposed;
    double log_jacobian;
    if (which == 1)
    {
        proposed = std::exp(std::log(current) + sampler.sample_epsilon(0.0f, sd));
        if (proposed < f.length_min or proposed > f.length_max)
        {
            adapt(sd, f.hyper_accept[mode][which], f.hyper_attempt[mode][which],
                  iteration, params.burnin, 5.0f);
            return;
        }
        log_jacobian = std::log(proposed) - std::log(current);
    }
    else
    {
        proposed = expit(logit(current) + sampler.sample_epsilon(0.0f, sd));
        if (!(proposed > 0.0 and proposed < 1.0))
        {
            return;
        }
        log_jacobian = std::log(proposed) + std::log1p(-proposed) -
                       std::log(current) - std::log1p(-current);
    }

    // The state as it was, to restore on rejection.
    const SiteField saved = f;
    const double saved_field_prior = site_field_prior_;
    const double old_hyper = f.hyper_log_prior();
    if (which == 0)
    {
        f.variance = proposed;
    }
    else if (!f.build_kernel(which == 1 ? proposed : f.length,
                             which == 2 ? proposed : f.nugget))
    {
        f = saved;
        return;
    }
    const double hyper_change = f.hyper_log_prior() - old_hyper;

    if (!transported)
    {
        double total = f.hyper_log_prior();
        for (int l = 0; l < num_loci; ++l)
        {
            for (std::size_t a = 0; a < f.g[l].size(); ++a)
            {
                if (which != 0)
                {
                    f.refresh(l, a);
                }
                f.term[l][a] = f.log_density(f.quad[l][a], f.scale(p_anc[l][a]));
                total += f.term[l][a];
            }
        }
        site_field_prior_ = total;
        const double new_prior = calc_new_prior();
        if (mh_reject(new_prior - prior + log_jacobian))
        {
            f = saved;
            site_field_prior_ = saved_field_prior;
        }
        else
        {
            prior = new_prior;
            ++f.hyper_accept[mode][which];
        }
        adapt(sd, f.hyper_accept[mode][which], f.hyper_attempt[mode][which],
              iteration, params.burnin, 5.0f);
        return;
    }

    // Transported: move g with its hyperparameter.
    const double root_ratio = which == 0 ? std::sqrt(proposed / current) : 1.0;
    std::vector<std::vector<std::vector<float>>> saved_tables(n);
    bool ok = true;
    for (int l = 0; l < num_loci; ++l)
    {
        for (std::size_t a = 0; a < f.g[l].size(); ++a)
        {
            auto &x = f.g[l][a];
            if (which == 0)
            {
                for (double &v : x)
                {
                    v *= root_ratio;
                }
            }
            else
            {
                x = dense::chol_multiply(f.lower,
                                         dense::chol_solve_lower(saved.lower, x));
            }
        }
    }
    for (int d = 0; d < n; ++d)
    {
        saved_tables[d] = p[d];
    }
    for (int l = 0; l < num_loci; ++l)
    {
        ok = site_field_locus_tables(l) and ok;
    }
    const auto restore = [&] {
        f = saved;
        site_field_prior_ = saved_field_prior;
        for (int d = 0; d < n; ++d)
        {
            p[d] = saved_tables[d];
        }
    };
    if (!ok)
    {
        restore();
        return;
    }
    for (int l = 0; l < num_loci; ++l)
    {
        for (int i = 0; i < num_samples; ++i)
        {
            calculate_genotype_likelihood(i, l);
        }
        calculate_founder_prior(l);
    }
    const double new_llik = calc_new_likelihood();
    // site_field_prior_ is still the old one: the founders' change only.
    const double new_prior = calc_new_prior();
    if (mh_reject(tempered_llik_change(new_llik) + new_prior - prior +
                  hyper_change + log_jacobian))
    {
        restore();
        for (int l = 0; l < num_loci; ++l)
        {
            for (int i = 0; i < num_samples; ++i)
            {
                restore_genotype_likelihood(i, l);
            }
            restore_founder_prior(l);
        }
    }
    else
    {
        accept_llik(new_llik);
        for (int l = 0; l < num_loci; ++l)
        {
            for (int i = 0; i < num_samples; ++i)
            {
                save_genotype_likelihood(i, l);
            }
            save_founder_prior(l);
        }
        double total = f.hyper_log_prior();
        for (int l = 0; l < num_loci; ++l)
        {
            for (std::size_t a = 0; a < f.g[l].size(); ++a)
            {
                f.refresh(l, a);
                f.term[l][a] = f.log_density(f.quad[l][a], f.scale(p_anc[l][a]));
                total += f.term[l][a];
            }
        }
        site_field_prior_ = total;
        prior = calc_new_prior();
        ++f.hyper_accept[mode][which];
    }
    adapt(sd, f.hyper_accept[mode][which], f.hyper_attempt[mode][which],
          iteration, params.burnin, 5.0f);
}

// A logit random walk on one entry of a locus's ancestral table. With the
// tables held, log anc + g stays at every site, so g shifts by the change
// in log anc and only the field's prior changes. With g held, the tables
// move. Either way each allele's scale follows its new ancestral frequency.
// The flat Dirichlet prior on the table adds nothing.
void Chain::site_field_ancestor(int iteration, bool hold_tables)
{
    auto &f = site_field_;
    const int n = f.num_sites;
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const int num_samples = static_cast<int>(genotyping_data.num_samples);
    std::vector<float> proposal;
    std::vector<std::vector<float>> saved_tables(n);
    for (int l = 0; l < num_loci; ++l)
    {
        const int k = static_cast<int>(p_anc[l].size());
        for (int rep = 0; rep < k; ++rep)
        {
            const int idx = sampler.sample_random_int(0, k - 1);
            // The held and moving variants adapt apart.
            const int mode = hold_tables ? 0 : 1;
            float &sd = f.anc_sd[mode][l][idx];
            int &accepted = f.anc_accept[mode][l][idx];
            ++f.anc_attempt[mode][l][idx];
            bool ok = true;
            const double log_adj =
                propose_simplex_entry(p_anc[l], idx, sd, sampler, proposal, ok);
            if (!ok)
            {
                continue;
            }
            const auto saved_anc = p_anc[l];
            const auto saved_g = f.g[l];
            const auto saved_pg = f.precision_g[l];
            const auto saved_quad = f.quad[l];
            const auto saved_term = f.term[l];
            const double saved_field_prior = site_field_prior_;

            double change = 0.0;
            for (int a = 0; a < k; ++a)
            {
                const double s_new = f.scale(proposal[a]);
                if (hold_tables)
                {
                    const double shift = std::log(static_cast<double>(proposal[a])) -
                                         std::log(static_cast<double>(p_anc[l][a]));
                    auto &x = f.g[l][a];
                    auto &pg = f.precision_g[l][a];
                    double ones_pg = 0.0;
                    for (int d = 0; d < n; ++d)
                    {
                        ones_pg += pg[d];
                    }
                    f.quad[l][a] += -2.0 * shift * ones_pg + shift * shift * f.ones_quad;
                    for (int d = 0; d < n; ++d)
                    {
                        x[d] -= shift;
                        pg[d] -= shift * f.precision_ones[d];
                    }
                }
                const double term_new = f.log_density(f.quad[l][a], s_new);
                change += term_new - f.term[l][a];
                f.term[l][a] = term_new;
            }
            p_anc[l] = proposal;
            site_field_prior_ += change;

            const auto restore_field = [&] {
                p_anc[l] = saved_anc;
                f.g[l] = saved_g;
                f.precision_g[l] = saved_pg;
                f.quad[l] = saved_quad;
                f.term[l] = saved_term;
                site_field_prior_ = saved_field_prior;
            };

            if (hold_tables)
            {
                const double new_prior = calc_new_prior();
                if (mh_reject(new_prior - prior + log_adj))
                {
                    restore_field();
                }
                else
                {
                    prior = new_prior;
                    ++accepted;
                }
            }
            else
            {
                for (int d = 0; d < n; ++d)
                {
                    saved_tables[d] = p[d][l];
                }
                if (!site_field_locus_tables(l))
                {
                    restore_field();
                    for (int d = 0; d < n; ++d)
                    {
                        p[d][l] = saved_tables[d];
                    }
                    continue;
                }
                for (int i = 0; i < num_samples; ++i)
                {
                    calculate_genotype_likelihood(i, l);
                }
                calculate_founder_prior(l);
                const double new_llik = calc_new_likelihood();
                const double new_prior = calc_new_prior();
                if (mh_reject(tempered_llik_change(new_llik) + new_prior - prior + log_adj))
                {
                    restore_field();
                    for (int d = 0; d < n; ++d)
                    {
                        p[d][l] = saved_tables[d];
                    }
                    for (int i = 0; i < num_samples; ++i)
                    {
                        restore_genotype_likelihood(i, l);
                    }
                    restore_founder_prior(l);
                }
                else
                {
                    accept_llik(new_llik);
                    prior = new_prior;
                    for (int i = 0; i < num_samples; ++i)
                    {
                        save_genotype_likelihood(i, l);
                    }
                    save_founder_prior(l);
                    ++accepted;
                }
            }
            adapt(sd, accepted, f.anc_attempt[mode][l][idx], iteration,
                  params.burnin, 5.0f);
        }
    }
}

// ---------------------------------------------------------------------------
// NUTS updates for the site field (site_field_sampler = "nuts")
// ---------------------------------------------------------------------------

double Chain::site_field_locus_llik_and_grad(
    int locus, std::vector<std::vector<double>> const &tables,
    std::vector<std::vector<double>> &grad_tables)
{
    constexpr double neg_inf = -std::numeric_limits<double>::infinity();
    const int n = site_field_.num_sites;
    const int k = static_cast<int>(p_anc[locus].size());
    const int num_samples = static_cast<int>(genotyping_data.num_samples);
    grad_tables.resize(n);
    for (int d = 0; d < n; ++d)
    {
        grad_tables[d].assign(k, 0.0);
    }

    double log_val = 0.0;
    for (int i = 0; i < num_samples; ++i)
    {
        if (genotyping_data.is_missing(locus, i))
        {
            continue;
        }
        const double w = static_cast<double>(sample_temp(i));
        if (w == 0.0)
        {
            continue;
        }
        const int site = z[i];
        const LineageLaw law = sample_law(i);
        double ll = 0.0;
        if (!params.clone_sharing || carried_clones[i].empty())
        {
            ll = transmission_.log_likelihood_and_grad(
                latent_genotypes_new[locus][i], tables[site], law,
                grad_tables[site], w);
        }
        else
        {
            carrier_founders_.clear();
            for (const int c : carried_clones[i])
            {
                carrier_founders_.push_back(clone_founders[c][locus]);
            }
            ll = transmission_.log_likelihood_and_grad(
                latent_genotypes_new[locus][i], tables[site], law,
                carrier_founders_, static_cast<double>(founder_mismatch_rate),
                grad_tables[site], w);
        }
        if (!std::isfinite(ll))
        {
            return neg_inf;
        }
        log_val += w * ll;
    }

    if (params.clone_sharing)
    {
        if (params.clone_families)
        {
            auto &grad_fresh = site_field_.nuts_grad_fresh;
            for (int fam = 0; fam < static_cast<int>(family_members_.size());
                 ++fam)
            {
                auto const &members = family_members_[fam];
                if (members.empty())
                {
                    continue;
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
                            (two_origins() && clones_[c].is_partial())
                                ? clones_[c].outsider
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
                if (partial)
                {
                    grad_fresh.assign(members.size(), 0.0);
                }
                const double fm = family_law().collapsed_log_mass_and_grad(
                    tables[origin], family_founders_, grad_tables[origin],
                    partial ? &family_shares_ : nullptr,
                    partial ? &family_fresh_ : nullptr,
                    partial ? &grad_fresh : nullptr,
                    crossed ? &family_outcross_ : nullptr, likeness_of(fam),
                    sided ? &family_sides_ : nullptr);
                if (!std::isfinite(fm))
                {
                    return neg_inf;
                }
                log_val += fm;
                if (partial)
                {
                    for (std::size_t idx = 0; idx < members.size(); ++idx)
                    {
                        const int c = members[idx];
                        const int a = family_founders_[idx];
                        const int src_site =
                            (two_origins() && clones_[c].is_partial())
                                ? clones_[c].outsider
                                : origin;
                        grad_tables[src_site][a] += grad_fresh[idx];
                    }
                }
            }
        }
        for (std::size_t c = 0; c < clone_founders.size(); ++c)
        {
            if (clones_[c].is_live() && !in_family(static_cast<int>(c)))
            {
                const int origin = clones_[c].population;
                const int a = clone_founders[c][locus];
                const double pa = tables[origin][a];
                if (!(pa > 0.0))
                {
                    return neg_inf;
                }
                log_val += std::log(pa);
                grad_tables[origin][a] += 1.0 / pa;
            }
        }
    }
    return log_val;
}

double Chain::site_field_anc_held_potential(int locus,
                                            std::vector<double> const &ones_pg,
                                            std::vector<double> const &log_anc0,
                                            const double *w, double *grad_u)
{
    constexpr double pos_inf = std::numeric_limits<double>::infinity();
    auto &f = site_field_;
    const int n = f.num_sites;
    const int k = static_cast<int>(p_anc[locus].size());

    f.nuts_v_anc.resize(k);
    f.nuts_p_anc.resize(k);
    const double sum_log_anc = helmert_ilr::ilr_to_simplex(
        w, k, f.nuts_v_anc.data(), f.nuts_p_anc.data());
    for (int a = 0; a < k; ++a)
    {
        if (!(f.nuts_p_anc[a] >= table_floor) ||
            !(static_cast<float>(f.nuts_p_anc[a]) >= table_floor))
        {
            return pos_inf;
        }
    }

    double log_post = sum_log_anc;
    f.nuts_grad_v_anc.assign(k, 0.0);
    helmert_ilr::add_ilr_jacobian_grad_clr(f.nuts_p_anc.data(), k,
                                           f.nuts_grad_v_anc.data());
    f.nuts_d_log_p.assign(k, 0.0);
    double sum_d_log_p = 0.0;
    for (int a = 0; a < k; ++a)
    {
        const double pa = f.nuts_p_anc[a];
        const double delta = std::log(pa) - log_anc0[a];
        const double q_a = f.quad[locus][a] - 2.0 * delta * ones_pg[a] +
                           delta * delta * f.ones_quad;
        const double s_a = f.scale(pa);
        log_post += f.log_density(q_a, s_a);

        const double ones_pg_new = ones_pg[a] - delta * f.ones_quad;
        double dlp = ones_pg_new / s_a;
        if (pa > SiteField::scale_floor)
        {
            dlp += 0.5 * n - 0.5 * q_a / s_a;
        }
        f.nuts_d_log_p[a] = dlp;
        sum_d_log_p += dlp;
    }
    for (int a = 0; a < k; ++a)
    {
        f.nuts_grad_v_anc[a] +=
            f.nuts_d_log_p[a] - f.nuts_p_anc[a] * sum_d_log_p;
    }
    f.nuts_grad_w_anc.resize(k - 1);
    helmert_ilr::helmert_adj(f.nuts_grad_v_anc.data(), k,
                             f.nuts_grad_w_anc.data());
    for (int j = 0; j < k - 1; ++j)
    {
        grad_u[j] = -f.nuts_grad_w_anc[j];
    }
    return -log_post;
}

double Chain::site_field_hyper_centered_potential(std::vector<double> const &sg,
                                                  int total_alleles,
                                                  const double *z,
                                                  double *grad_u) const
{
    constexpr double pos_inf = std::numeric_limits<double>::infinity();
    auto const &f = site_field_;
    const int n = f.num_sites;

    const double v = sigmoid(z[0]);
    const double s_len = sigmoid(z[1]);
    const double nu = sigmoid(z[2]);
    if (!(v > 0.0 && v < 1.0 && s_len > 0.0 && s_len < 1.0 && nu > 0.0 &&
          nu < 1.0))
    {
        return pos_inf;
    }
    const double log_lmin = std::log(f.length_min);
    const double log_lmax = std::log(f.length_max);
    const double span_log_l = log_lmax - log_lmin;
    const double len = std::exp(log_lmin + s_len * span_log_l);
    if (!(len >= f.length_min && len <= f.length_max))
    {
        return pos_inf;
    }

    const std::size_t nn = static_cast<std::size_t>(n) * n;
    std::vector<double> r(nn, 0.0);
    std::vector<double> exp_d(nn, 1.0);
    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j <= i; ++j)
        {
            const double e = std::exp(-f.dist[static_cast<std::size_t>(i) * n + j] / len);
            exp_d[static_cast<std::size_t>(i) * n + j] = e;
            exp_d[static_cast<std::size_t>(j) * n + i] = e;
            double val = (1.0 - nu) * e;
            if (i == j)
            {
                val += nu + kernel_jitter;
            }
            r[static_cast<std::size_t>(i) * n + j] = val;
            r[static_cast<std::size_t>(j) * n + i] = val;
        }
    }
    if (!dense::cholesky(r, n))
    {
        return pos_inf;
    }
    const double log_det_r = 2.0 * dense::log_det_chol(r, n);
    const std::vector<double> prec = dense::chol_inverse(r, n);

    double q_tot = 0.0;
    for (std::size_t idx = 0; idx < nn; ++idx)
    {
        q_tot += prec[idx] * sg[idx];
    }

    const double m = static_cast<double>(total_alleles);
    const double log_jac = (log_sigmoid(z[0]) + log_sigmoid(-z[0])) +
                           (log_sigmoid(z[1]) + log_sigmoid(-z[1])) +
                           (log_sigmoid(z[2]) + log_sigmoid(-z[2]));
    const double log_post = -0.5 * m * n * std::log(v) - 0.5 * m * log_det_r -
                            0.5 * q_tot / v + log_jac;

    // P * S_G * P for d(log_post)/dR = -0.5 * M * P + 0.5 / v * P * S_G * P.
    std::vector<double> ps(nn, 0.0);
    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j < n; ++j)
        {
            double acc = 0.0;
            for (int c = 0; c < n; ++c)
            {
                acc += prec[static_cast<std::size_t>(i) * n + c] *
                       sg[static_cast<std::size_t>(c) * n + j];
            }
            ps[static_cast<std::size_t>(i) * n + j] = acc;
        }
    }
    double d_len = 0.0;
    double d_nu = 0.0;
    const double inv_len2 = 1.0 / (len * len);
    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j < i; ++j)
        {
            double psp_ij = 0.0;
            for (int c = 0; c < n; ++c)
            {
                psp_ij += ps[static_cast<std::size_t>(i) * n + c] *
                          prec[static_cast<std::size_t>(c) * n + j];
            }
            const double gr_ij =
                -0.5 * m * prec[static_cast<std::size_t>(i) * n + j] +
                (0.5 / v) * psp_ij;
            const double e_ij = exp_d[static_cast<std::size_t>(i) * n + j];
            const double d_ij = f.dist[static_cast<std::size_t>(i) * n + j];
            // Both (i, j) and (j, i) contribute equally; diagonal dR = 0.
            d_len += 2.0 * gr_ij * (1.0 - nu) * e_ij * d_ij * inv_len2;
            d_nu += 2.0 * gr_ij * (-e_ij);
        }
    }

    const double g_zv = (-0.5 * m * n + 0.5 * q_tot / v) * (1.0 - v) + (1.0 - 2.0 * v);
    const double g_zl =
        d_len * len * span_log_l * s_len * (1.0 - s_len) + (1.0 - 2.0 * s_len);
    const double g_zn = d_nu * nu * (1.0 - nu) + (1.0 - 2.0 * nu);

    grad_u[0] = -g_zv;
    grad_u[1] = -g_zl;
    grad_u[2] = -g_zn;
    return -log_post;
}

double Chain::site_field_joint_potential(const double *q, double *grad_u)
{
    constexpr double pos_inf = std::numeric_limits<double>::infinity();
    auto &f = site_field_;
    const int n = f.num_sites;
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const int hyper_off = f.nuts_joint.dim - 3;
    const double *z = q + hyper_off;

    const double v = sigmoid(z[0]);
    const double s_len = sigmoid(z[1]);
    const double nu = sigmoid(z[2]);
    if (!(v > 0.0 && v < 1.0 && s_len > 0.0 && s_len < 1.0 && nu > 0.0 &&
          nu < 1.0))
    {
        return pos_inf;
    }
    const double log_lmin = std::log(f.length_min);
    const double log_lmax = std::log(f.length_max);
    const double span_log_l = log_lmax - log_lmin;
    const double len = std::exp(log_lmin + s_len * span_log_l);
    if (!(len >= f.length_min && len <= f.length_max))
    {
        return pos_inf;
    }

    const std::size_t nn = static_cast<std::size_t>(n) * n;
    f.nuts_lower.assign(nn, 0.0);
    f.nuts_exp_d.assign(nn, 1.0);
    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j <= i; ++j)
        {
            const double e =
                std::exp(-f.dist[static_cast<std::size_t>(i) * n + j] / len);
            f.nuts_exp_d[static_cast<std::size_t>(i) * n + j] = e;
            f.nuts_exp_d[static_cast<std::size_t>(j) * n + i] = e;
            double val = (1.0 - nu) * e;
            if (i == j)
            {
                val += nu + kernel_jitter;
            }
            f.nuts_lower[static_cast<std::size_t>(i) * n + j] = val;
            f.nuts_lower[static_cast<std::size_t>(j) * n + i] = val;
        }
    }
    if (!dense::cholesky(f.nuts_lower, n))
    {
        return pos_inf;
    }

    double total_log_post = 0.0;
    double dot_gx_g_all = 0.0;
    f.nuts_grad_lower.assign(nn, 0.0);
    f.nuts_tables.resize(n);
    f.nuts_grad_x.resize(n);
    f.nuts_gx_buf.resize(n);
    f.nuts_gu_buf.resize(n);

    int off = 0;
    for (int l = 0; l < num_loci; ++l)
    {
        const int k = static_cast<int>(p_anc[l].size());
        const int u_dim = n * k;
        const double *q_u = q + off;
        const double *q_w = q_u + u_dim;
        double *gu_u = grad_u + off;
        double *gu_w = gu_u + u_dim;
        off += u_dim + (k - 1);

        f.nuts_v_anc.resize(k);
        f.nuts_p_anc.resize(k);
        const double sum_log_anc = helmert_ilr::ilr_to_simplex(
            q_w, k, f.nuts_v_anc.data(), f.nuts_p_anc.data());
        for (int a = 0; a < k; ++a)
        {
            if (!(f.nuts_p_anc[a] >= table_floor) ||
                !(static_cast<float>(f.nuts_p_anc[a]) >= table_floor))
            {
                return pos_inf;
            }
        }

        for (int d = 0; d < n; ++d)
        {
            f.nuts_tables[d].resize(k);
        }
        f.nuts_g_buf.resize(static_cast<std::size_t>(k) * n);
        double u_prior_quad = 0.0;
        for (int a = 0; a < k; ++a)
        {
            const double anc_a = f.nuts_p_anc[a];
            const double root_s =
                std::sqrt(v / std::max(anc_a, SiteField::scale_floor));
            const double log_anc_a = std::log(anc_a);
            const double *u_a = q_u + static_cast<std::size_t>(a) * n;
            double *g_a =
                f.nuts_g_buf.data() + static_cast<std::size_t>(a) * n;
            for (int d = 0; d < n; ++d)
            {
                u_prior_quad += u_a[d] * u_a[d];
                double lv = 0.0;
                for (int c = 0; c <= d; ++c)
                {
                    lv += f.nuts_lower[static_cast<std::size_t>(d) * n + c] *
                          u_a[c];
                }
                const double ga_d = root_s * lv;
                g_a[d] = ga_d;
                f.nuts_tables[d][a] = log_anc_a + ga_d;
            }
        }
        for (int d = 0; d < n; ++d)
        {
            auto &row = f.nuts_tables[d];
            double top = row[0];
            for (int a = 1; a < k; ++a)
            {
                top = std::max(top, row[a]);
            }
            double sum = 0.0;
            for (int a = 0; a < k; ++a)
            {
                row[a] = std::exp(row[a] - top);
                sum += row[a];
            }
            const double inv_sum = 1.0 / sum;
            for (int a = 0; a < k; ++a)
            {
                row[a] *= inv_sum;
                if (!(row[a] >= table_floor) ||
                    !(static_cast<float>(row[a]) >= table_floor))
                {
                    return pos_inf;
                }
            }
        }

        const double ll = site_field_locus_llik_and_grad(l, f.nuts_tables,
                                                         f.nuts_grad_tables);
        if (!std::isfinite(ll))
        {
            return pos_inf;
        }
        total_log_post += sum_log_anc - 0.5 * u_prior_quad + ll;

        for (int d = 0; d < n; ++d)
        {
            f.nuts_grad_x[d].resize(k);
            helmert_ilr::softmax_vjp(f.nuts_tables[d].data(),
                                     f.nuts_grad_tables[d].data(), k,
                                     f.nuts_grad_x[d].data());
        }

        f.nuts_grad_v_anc.assign(k, 0.0);
        helmert_ilr::add_ilr_jacobian_grad_clr(f.nuts_p_anc.data(), k,
                                               f.nuts_grad_v_anc.data());
        f.nuts_h_vals.assign(k, 0.0);
        double sum_h = 0.0;
        for (int a = 0; a < k; ++a)
        {
            const double anc_a = f.nuts_p_anc[a];
            const double root_s =
                std::sqrt(v / std::max(anc_a, SiteField::scale_floor));
            const double *g_a =
                f.nuts_g_buf.data() + static_cast<std::size_t>(a) * n;
            const double *u_a = q_u + static_cast<std::size_t>(a) * n;
            double sum_gx = 0.0;
            double dot_gx_g = 0.0;
            for (int i = 0; i < n; ++i)
            {
                const double gx_i = f.nuts_grad_x[i][a];
                f.nuts_gx_buf[i] = gx_i;
                sum_gx += gx_i;
                dot_gx_g += gx_i * g_a[i];
                const double scaled_gx = root_s * gx_i;
                double *gl_row =
                    f.nuts_grad_lower.data() + static_cast<std::size_t>(i) * n;
                for (int j = 0; j <= i; ++j)
                {
                    gl_row[j] += scaled_gx * u_a[j];
                }
            }
            dot_gx_g_all += dot_gx_g;
            dense::chol_transpose_multiply(f.nuts_lower, f.nuts_gx_buf.data(),
                                           n, f.nuts_gu_buf.data());
            double *gu_out = gu_u + static_cast<std::size_t>(a) * n;
            for (int d = 0; d < n; ++d)
            {
                gu_out[d] = u_a[d] - root_s * f.nuts_gu_buf[d];
            }
            // For each site d, x_{d,a} = g_{d,a} + v_a - logsumexp(v), so
            // d(log L)/dv_a = sum_d (gx_{d,a} - p_anc_a * sum_b gx_{d,b}).
            // softmax_vjp produces zero-sum rows (sum_b gx_{d,b} == 0), so
            // the -p_anc_a * sum_b gx_{d,b} term vanishes identically.
            f.nuts_grad_v_anc[a] += sum_gx;
            if (anc_a > SiteField::scale_floor)
            {
                f.nuts_h_vals[a] = -0.5 * dot_gx_g;
                sum_h += f.nuts_h_vals[a];
            }
        }
        for (int a = 0; a < k; ++a)
        {
            f.nuts_grad_v_anc[a] +=
                f.nuts_h_vals[a] - f.nuts_p_anc[a] * sum_h;
        }
        f.nuts_grad_w_anc.resize(k - 1);
        helmert_ilr::helmert_adj(f.nuts_grad_v_anc.data(), k,
                                 f.nuts_grad_w_anc.data());
        for (int j = 0; j < k - 1; ++j)
        {
            gu_w[j] = -f.nuts_grad_w_anc[j];
        }
    }

    dense::chol_vjp(f.nuts_lower, f.nuts_grad_lower, n, f.nuts_grad_r);
    double d_len = 0.0;
    double d_nu = 0.0;
    const double inv_len2 = 1.0 / (len * len);
    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j < i; ++j)
        {
            const double gr_ij =
                f.nuts_grad_r[static_cast<std::size_t>(i) * n + j];
            const double e_ij =
                f.nuts_exp_d[static_cast<std::size_t>(i) * n + j];
            const double d_ij = f.dist[static_cast<std::size_t>(i) * n + j];
            d_len += 2.0 * gr_ij * (1.0 - nu) * e_ij * d_ij * inv_len2;
            d_nu += 2.0 * gr_ij * (-e_ij);
        }
    }

    const double log_jac = (log_sigmoid(z[0]) + log_sigmoid(-z[0])) +
                           (log_sigmoid(z[1]) + log_sigmoid(-z[1])) +
                           (log_sigmoid(z[2]) + log_sigmoid(-z[2]));
    total_log_post += log_jac;

    const double g_zv = 0.5 * (1.0 - v) * dot_gx_g_all + (1.0 - 2.0 * v);
    const double g_zl =
        d_len * len * span_log_l * s_len * (1.0 - s_len) + (1.0 - 2.0 * s_len);
    const double g_zn = d_nu * nu * (1.0 - nu) + (1.0 - 2.0 * nu);

    grad_u[hyper_off] = -g_zv;
    grad_u[hyper_off + 1] = -g_zl;
    grad_u[hyper_off + 2] = -g_zn;
    return -total_log_post;
}

void Chain::site_field_nuts_joint(int iteration)
{
    auto &f = site_field_;
    const int n = f.num_sites;
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const int num_samples = static_cast<int>(genotyping_data.num_samples);
    const int hyper_off = f.nuts_joint.dim - 3;

    f.nuts_q.resize(f.nuts_joint.dim);
    std::vector<double> anc_d;
    int off = 0;
    for (int l = 0; l < num_loci; ++l)
    {
        const int k = static_cast<int>(p_anc[l].size());
        const int u_dim = n * k;
        anc_d.resize(k);
        double anc_sum = 0.0;
        for (int a = 0; a < k; ++a)
        {
            anc_d[a] = static_cast<double>(p_anc[l][a]);
            anc_sum += anc_d[a];
        }
        for (int a = 0; a < k; ++a)
        {
            anc_d[a] /= anc_sum;
            const double inv_root_s = 1.0 / std::sqrt(f.scale(anc_d[a]));
            const auto u = dense::chol_solve_lower(f.lower, f.g[l][a]);
            for (int d = 0; d < n; ++d)
            {
                f.nuts_q[off + static_cast<std::size_t>(a) * n + d] =
                    u[d] * inv_root_s;
            }
        }
        helmert_ilr::simplex_to_ilr(anc_d.data(), k,
                                    f.nuts_q.data() + off + u_dim);
        off += u_dim + (k - 1);
    }
    const double log_lmin = std::log(f.length_min);
    const double log_lmax = std::log(f.length_max);
    f.nuts_q[hyper_off] = logit(f.variance);
    f.nuts_q[hyper_off + 1] =
        bounded_logit(std::log(f.length), log_lmin, log_lmax);
    f.nuts_q[hyper_off + 2] = logit(f.nugget);

    block_nuts::BlockNutsConfig cfg;
    cfg.max_tree_depth = nuts_joint_max_depth;
    cfg.target_accept_prob = nuts_joint_target_accept;
    auto normal01 = [&]() -> double {
        return static_cast<double>(sampler.sample_normal(0.0f, 1.0f));
    };
    auto uniform01 = [&]() -> double {
        return static_cast<double>(sampler.sample_unif());
    };
    auto eval_fn = [&](const double *q, double *grad_u) -> double {
        return site_field_joint_potential(q, grad_u);
    };

    const bool moved = block_nuts::step(
        f.nuts_joint, f.nuts_q, eval_fn, normal01, uniform01, iteration,
        params.burnin, cfg, f.nuts_scratch);
    if (!moved)
    {
        return;
    }

    const double v_new = sigmoid(f.nuts_q[hyper_off]);
    const double s_len = sigmoid(f.nuts_q[hyper_off + 1]);
    const double len_new =
        std::exp(log_lmin + s_len * (log_lmax - log_lmin));
    const double nu_new = sigmoid(f.nuts_q[hyper_off + 2]);

    const double old_var = f.variance;
    const double old_len = f.length;
    const double old_nug = f.nugget;
    const auto saved_anc = p_anc;
    const auto saved_g = f.g;
    std::vector<std::vector<std::vector<float>>> saved_tables(n);
    for (int d = 0; d < n; ++d)
    {
        saved_tables[d] = p[d];
    }

    if (!f.build_kernel(len_new, nu_new))
    {
        return;
    }
    f.variance = v_new;

    bool ok = true;
    off = 0;
    for (int l = 0; l < num_loci && ok; ++l)
    {
        const int k = static_cast<int>(p_anc[l].size());
        const int u_dim = n * k;
        const double *q_u = f.nuts_q.data() + off;
        const double *q_w = q_u + u_dim;
        off += u_dim + (k - 1);

        f.nuts_v_anc.resize(k);
        f.nuts_p_anc.resize(k);
        helmert_ilr::ilr_to_simplex(q_w, k, f.nuts_v_anc.data(),
                                    f.nuts_p_anc.data());
        for (int a = 0; a < k; ++a)
        {
            p_anc[l][a] = static_cast<float>(f.nuts_p_anc[a]);
            ok = ok && (p_anc[l][a] >= table_floor);
        }
        if (!ok)
        {
            break;
        }
        for (int a = 0; a < k; ++a)
        {
            const double root_s = std::sqrt(f.scale(p_anc[l][a]));
            const double *u_a = q_u + static_cast<std::size_t>(a) * n;
            for (int d = 0; d < n; ++d)
            {
                double lv = 0.0;
                for (int c = 0; c <= d; ++c)
                {
                    lv += f.lower[static_cast<std::size_t>(d) * n + c] * u_a[c];
                }
                f.g[l][a][d] = root_s * lv;
            }
        }
        ok = site_field_locus_tables(l);
    }

    if (!ok)
    {
        f.variance = old_var;
        f.g = saved_g;
        p_anc = saved_anc;
        f.build_kernel(old_len, old_nug);
        for (int d = 0; d < n; ++d)
        {
            p[d] = saved_tables[d];
        }
        return;
    }

    double total = f.hyper_log_prior();
    for (int l = 0; l < num_loci; ++l)
    {
        for (std::size_t a = 0; a < f.g[l].size(); ++a)
        {
            f.refresh(l, a);
            f.term[l][a] = f.log_density(f.quad[l][a], f.scale(p_anc[l][a]));
            total += f.term[l][a];
        }
        for (int i = 0; i < num_samples; ++i)
        {
            calculate_genotype_likelihood(i, l);
            save_genotype_likelihood(i, l);
        }
        calculate_founder_prior(l);
        save_founder_prior(l);
    }
    site_field_prior_ = total;
    accept_llik(calc_new_likelihood());
    prior = calc_new_prior();
}

void Chain::update_site_field_nuts(int iteration)
{
    if (params.clone_sharing && params.clone_families)
    {
        collect_family_members();
    }
    site_field_nuts_joint(iteration);
    site_field_nuts_anc_held(iteration);
    site_field_nuts_hyper_centered(iteration);
}

void Chain::site_field_nuts_anc_held(int iteration)
{
    auto &f = site_field_;
    const int n = f.num_sites;
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    block_nuts::BlockNutsConfig cfg;
    cfg.max_tree_depth = nuts_anc_held_max_depth;
    cfg.target_accept_prob = nuts_hyper_target_accept;

    // Rescale ILR coordinates by sqrt(variance / (1' R^{-1} 1)) so the
    // conditional curvature stays O(1) as (variance, length, nugget) move.
    const double cond_scale =
        std::sqrt(std::max(f.variance, anc_cond_var_floor) /
                  std::max(f.ones_quad, anc_cond_quad_floor));
    const double inv_cond_scale = 1.0 / cond_scale;

    auto normal01 = [&]() -> double {
        return static_cast<double>(sampler.sample_normal(0.0f, 1.0f));
    };
    auto uniform01 = [&]() -> double {
        return static_cast<double>(sampler.sample_unif());
    };

    std::vector<double> ones_pg;
    std::vector<double> log_anc0;
    std::vector<double> anc_d;
    std::vector<double> w_raw;
    for (int l = 0; l < num_loci; ++l)
    {
        const int k = static_cast<int>(p_anc[l].size());
        ones_pg.assign(k, 0.0);
        log_anc0.resize(k);
        anc_d.resize(k);
        double anc_sum = 0.0;
        for (int a = 0; a < k; ++a)
        {
            anc_d[a] = static_cast<double>(p_anc[l][a]);
            anc_sum += anc_d[a];
            log_anc0[a] = std::log(anc_d[a]);
            double s = 0.0;
            for (int d = 0; d < n; ++d)
            {
                s += f.precision_g[l][a][d];
            }
            ones_pg[a] = s;
        }
        for (int a = 0; a < k; ++a)
        {
            anc_d[a] /= anc_sum;
        }
        f.nuts_q.resize(k - 1);
        w_raw.resize(k - 1);
        helmert_ilr::simplex_to_ilr(anc_d.data(), k, w_raw.data());
        for (int j = 0; j < k - 1; ++j)
        {
            f.nuts_q[j] = w_raw[j] * inv_cond_scale;
        }

        auto eval_fn = [&](const double *w_scaled, double *grad_u) -> double {
            for (int j = 0; j < k - 1; ++j)
            {
                w_raw[j] = w_scaled[j] * cond_scale;
            }
            const double u_val = site_field_anc_held_potential(
                l, ones_pg, log_anc0, w_raw.data(), grad_u);
            if (std::isfinite(u_val))
            {
                for (int j = 0; j < k - 1; ++j)
                {
                    grad_u[j] *= cond_scale;
                }
            }
            return u_val;
        };
        const bool moved = block_nuts::step(
            f.nuts_anc_held[l], f.nuts_q, eval_fn, normal01, uniform01,
            iteration, params.burnin, cfg, f.nuts_scratch);
        if (!moved)
        {
            continue;
        }

        for (int j = 0; j < k - 1; ++j)
        {
            w_raw[j] = f.nuts_q[j] * cond_scale;
        }
        f.nuts_v_anc.resize(k);
        f.nuts_p_anc.resize(k);
        helmert_ilr::ilr_to_simplex(w_raw.data(), k, f.nuts_v_anc.data(),
                                    f.nuts_p_anc.data());
        bool ok = true;
        for (int a = 0; a < k; ++a)
        {
            ok = ok && (static_cast<float>(f.nuts_p_anc[a]) >= table_floor);
        }
        if (!ok)
        {
            continue;
        }

        double prior_delta = 0.0;
        for (int a = 0; a < k; ++a)
        {
            const float new_anc = static_cast<float>(f.nuts_p_anc[a]);
            const double shift =
                std::log(static_cast<double>(new_anc)) - log_anc0[a];
            p_anc[l][a] = new_anc;
            for (int d = 0; d < n; ++d)
            {
                f.g[l][a][d] -= shift;
            }
            f.refresh(l, a);
            const double term_new =
                f.log_density(f.quad[l][a], f.scale(p_anc[l][a]));
            prior_delta += term_new - f.term[l][a];
            f.term[l][a] = term_new;
        }
        site_field_prior_ += prior_delta;
        prior = calc_new_prior();
    }
}

void Chain::site_field_nuts_hyper_centered(int iteration)
{
    auto &f = site_field_;
    const int n = f.num_sites;
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    std::vector<double> sg(static_cast<std::size_t>(n) * n, 0.0);
    int total_alleles = 0;
    for (int l = 0; l < num_loci; ++l)
    {
        const int k = static_cast<int>(p_anc[l].size());
        total_alleles += k;
        for (int a = 0; a < k; ++a)
        {
            const double wt = std::max(static_cast<double>(p_anc[l][a]),
                                       SiteField::scale_floor);
            auto const &x = f.g[l][a];
            for (int i = 0; i < n; ++i)
            {
                const double wxi = wt * x[i];
                for (int j = 0; j < n; ++j)
                {
                    sg[static_cast<std::size_t>(i) * n + j] += wxi * x[j];
                }
            }
        }
    }

    const double log_lmin = std::log(f.length_min);
    const double log_lmax = std::log(f.length_max);
    f.nuts_q.resize(3);
    f.nuts_q[0] = logit(f.variance);
    f.nuts_q[1] = bounded_logit(std::log(f.length), log_lmin, log_lmax);
    f.nuts_q[2] = logit(f.nugget);

    block_nuts::BlockNutsConfig cfg;
    cfg.max_tree_depth = nuts_hyper_centered_max_depth;
    cfg.target_accept_prob = nuts_hyper_target_accept;
    auto normal01 = [&]() -> double {
        return static_cast<double>(sampler.sample_normal(0.0f, 1.0f));
    };
    auto uniform01 = [&]() -> double {
        return static_cast<double>(sampler.sample_unif());
    };
    auto eval_fn = [&](const double *z, double *grad_u) -> double {
        return site_field_hyper_centered_potential(sg, total_alleles, z,
                                                   grad_u);
    };

    const bool moved = block_nuts::step(
        f.nuts_hyper_centered, f.nuts_q, eval_fn, normal01, uniform01,
        iteration, params.burnin, cfg, f.nuts_scratch);
    if (!moved)
    {
        return;
    }

    const double v_new = sigmoid(f.nuts_q[0]);
    const double s_len = sigmoid(f.nuts_q[1]);
    const double len_new =
        std::exp(log_lmin + s_len * (log_lmax - log_lmin));
    const double nu_new = sigmoid(f.nuts_q[2]);
    if (!f.build_kernel(len_new, nu_new))
    {
        return;
    }
    f.variance = v_new;
    double total = f.hyper_log_prior();
    for (int l = 0; l < num_loci; ++l)
    {
        for (std::size_t a = 0; a < f.g[l].size(); ++a)
        {
            f.refresh(l, a);
            f.term[l][a] = f.log_density(f.quad[l][a], f.scale(p_anc[l][a]));
            total += f.term[l][a];
        }
    }
    site_field_prior_ = total;
    prior = calc_new_prior();
}
