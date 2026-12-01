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
template <typename Rng>
double propose_simplex_entry(std::vector<float> const &table, int idx, float sd,
                             Rng &rng, std::vector<float> &out, bool &ok)
{
    const int k = static_cast<int>(table.size());
    auto logit_prop = UtilFunctions::logitVec(table);
    const float logit_curr = logit_prop[idx];
    const float logit_new = rng.sample_epsilon(logit_curr, sd);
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

template <typename Rng, bool Parallel>
void Chain::site_field_site_locus(
    int d, int l, int iteration, Rng &rng, std::vector<float> &p_prev,
    std::vector<LocusMemberTerms> &member_terms,
    std::vector<EgfMarginal::PowerSumSalt> &egf_salt, TransmissionProcess &tp,
    EgfMarginal &egf, UrnFounderLaw &law, FamilyLawInputScratch &fi,
    std::vector<int> &founder_buf, long long &tx_counter,
    double &field_prior_delta)
{
    auto &f = site_field_;
    const int n = f.num_sites;
    const auto &members = samples_by_population_[d];
    const std::size_t num_loci = genotyping_data.num_loci;

    if (params.marginalize_latents)
    {
        prepare_member_terms_with(d, l, member_terms, egf_salt, tp, egf);
    }
    const int k = static_cast<int>(p[d][l].size());
    for (int rep = 0; rep < k; ++rep)
    {
        const int a = rng.sample_random_int(0, k - 1);
        float &sd = p_prop_var[d][l][a];
        ++p_attempt[d][l][a];
        const double eps = rng.sample_epsilon(0.0f, sd);
        auto &x = f.g[l][a];
        const double q_new = f.quad[l][a] + 2.0 * eps * f.precision_g[l][a][d] +
                             eps * eps * f.precision[d * n + d];
        const double term_new = f.log_density(q_new, f.scale(p_anc[l][a]));
        const double term_old = f.term[l][a];

        p_prev = p[d][l];
        x[d] += eps;
        if (!site_field_table(d, l, p[d][l]))
        {
            x[d] -= eps;
            p[d][l] = p_prev;
            continue;
        }
        // Moving one entry g[l][a][d] rescales every other allele in
        // p[d][l] by a common softmax factor, matching SALT's
        // structure. Under marginalize_latents, score via PowerSumSalt
        // and leave live terms untouched on rejection.
        bool written = false;
        double log_ratio = 0.0;
        double new_llik = 0.0;
        double new_prior = 0.0;

        if constexpr (!Parallel)
        {
            if (params.marginalize_latents)
            {
                const double change = score_member_terms_with(
                    d, l, a, p_prev, member_terms, egf_salt, tp, egf,
                    founder_buf, tx_counter);
                written = std::isnan(change);
                new_llik = calc_new_likelihood() + change;
                if (written)
                {
                    write_member_terms_with<false>(d, l, member_terms);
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
            new_prior = calc_new_prior();
            log_ratio = tempered_llik_change(new_llik) + new_prior - prior;
        }
        else
        {
            LocalDelta prior_d;
            double d_llik = 0.0;
            if (params.marginalize_latents)
            {
                const double change = score_member_terms_with(
                    d, l, a, p_prev, member_terms, egf_salt, tp, egf,
                    founder_buf, tx_counter);
                if (!std::isnan(change))
                {
                    d_llik = static_cast<double>(tx_temp()) * change;
                }
                else
                {
                    written = true;
                    write_member_terms_with<true>(d, l, member_terms);
                    LocalDelta llik_d;
                    for (std::size_t m_i = 0; m_i < members.size(); ++m_i)
                    {
                        if (member_terms[m_i].missing)
                        {
                            continue;
                        }
                        const std::size_t gidx =
                            static_cast<std::size_t>(members[m_i]) * num_loci +
                            static_cast<std::size_t>(l);
                        llik_d.add_term(genotyping_llik_old[gidx],
                                        genotyping_llik_new[gidx]);
                    }
                    d_llik = llik_d.delta(static_cast<double>(tx_temp()));
                }
            }
            else
            {
                written = true;
                LocalDelta tx_d;
                LocalDelta obs_d;
                LocalDelta llik_d;
                for (const int i : members)
                {
                    const std::size_t gidx =
                        static_cast<std::size_t>(i) * num_loci +
                        static_cast<std::size_t>(l);
                    if (genotyping_data.is_missing(l, i))
                    {
                        write_genotype_term_local(gidx, 0.0f, 0.0f);
                        continue;
                    }
                    const float new_tx = sample_transmission_with(
                        i, l, frequency_table(i, l), tp, egf, founder_buf,
                        tx_counter);
                    const float new_obs =
                        obs_log_likelihood(i, l, latent_genotypes_new[l][i]);
                    write_genotype_term_local(gidx, new_tx, new_obs);
                    if (temper_obs_only_)
                    {
                        tx_d.add_term(genotyping_tx_part_old[gidx], new_tx);
                        obs_d.add_term(genotyping_obs_part_old[gidx], new_obs);
                    }
                    else
                    {
                        llik_d.add_term(genotyping_llik_old[gidx],
                                        new_tx + new_obs);
                    }
                }
                d_llik =
                    temper_obs_only_
                        ? combine_local_deltas(
                              tx_d.delta(1.0),
                              obs_d.delta(temp == 0.0f
                                              ? 0.0
                                              : static_cast<double>(temp)))
                        : llik_d.delta(static_cast<double>(tx_temp()));
            }
            if (params.clone_sharing)
            {
                const float new_fp = static_cast<float>(
                    founder_prior_for_pop_with(l, d, law, fi));
                prior_d.add_term(founder_prior_old[l], new_fp);
                founder_prior_new[l] = new_fp;
            }
            log_ratio = combine_local_deltas(
                combine_local_deltas(d_llik, prior_d.delta(1.0)),
                term_new - term_old);
        }

        if (mh_reject_rng(rng, log_ratio))
        {
            x[d] -= eps;
            p[d][l] = p_prev;
            if constexpr (!Parallel)
            {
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
                if (written)
                {
                    for (const int i : members)
                    {
                        restore_genotype_term_local(
                            static_cast<std::size_t>(i) * num_loci +
                            static_cast<std::size_t>(l));
                    }
                }
                if (params.clone_sharing)
                {
                    founder_prior_new[l] = founder_prior_old[l];
                }
            }
        }
        else
        {
            if constexpr (!Parallel)
            {
                if (!written)
                {
                    write_member_terms_with<false>(d, l, member_terms);
                }
                accept_llik(calc_new_likelihood());
                prior = new_prior;
                for (const int i : members)
                {
                    save_genotype_likelihood(i, l);
                }
                if (params.marginalize_latents)
                {
                    refresh_member_terms_with(d, l, a, member_terms, egf_salt,
                                              tp, egf);
                }
                save_founder_prior(l);
                keep_founder_terms(l);
            }
            else
            {
                if (!written)
                {
                    write_member_terms_with<true>(d, l, member_terms);
                }
                for (const int i : members)
                {
                    save_genotype_term_local(
                        static_cast<std::size_t>(i) * num_loci +
                        static_cast<std::size_t>(l));
                }
                if (params.marginalize_latents)
                {
                    refresh_member_terms_with(d, l, a, member_terms, egf_salt,
                                              tp, egf);
                }
                if (params.clone_sharing)
                {
                    founder_prior_old[l] = founder_prior_new[l];
                    keep_founder_terms(l);
                }
                field_prior_delta += term_new - term_old;
            }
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

void Chain::site_field_sites(int iteration)
{
    auto &f = site_field_;
    const int n = f.num_sites;
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    // The founder prior's terms, indexed once for the move: each site's
    // proposals rescore and keep their own.
    index_all_founder_terms();
    if (!use_parallel_kernels())
    {
        std::vector<int> loci(num_loci);
        std::iota(loci.begin(), loci.end(), 0);
        double unused_delta = 0.0;
        for (int d = 0; d < n; ++d)
        {
            sampler.shuffle_vec(loci);
            for (const int l : loci)
            {
                site_field_site_locus<Sampler, false>(
                    d, l, iteration, sampler, p_prev_, p_member_terms_,
                    p_egf_salt_, transmission_, egf_marginal_, family_law(),
                    serial_family_inputs_, founder_scratch_, tx_evals_,
                    unused_delta);
            }
        }
    }
    else
    {
        std::vector<double> delta_l(num_loci, 0.0);
        ensure_worker_scratch();
        for (int d = 0; d < n; ++d)
        {
            std::fill(delta_l.begin(), delta_l.end(), 0.0);
            dispatch_parallel_for(
                static_cast<std::size_t>(num_loci),
                [&](std::size_t l_sz, std::size_t tid) {
                    const int l = static_cast<int>(l_sz);
                    auto &ws = worker_scratch_.slots[tid];
                    moire_parallel::DetRng rng(
                        chain_seed_, static_cast<std::uint64_t>(iteration),
                        moire_parallel::DetMoveTag::SiteFieldSites,
                        static_cast<std::uint32_t>(d * num_loci + l));
                    site_field_site_locus<moire_parallel::DetRng, true>(
                        d, l, iteration, rng, ws.p_prev, ws.p_member_terms,
                        ws.p_egf_salt, ws.transmission, ws.egf_marginal,
                        ws.urn_law, ws.family_inputs, ws.founder_scratch,
                        ws.tx_evals, delta_l[l]);
                });
            for (int l = 0; l < num_loci; ++l)
            {
                site_field_prior_ += delta_l[l];
            }
        }
        flush_worker_tx_evals();
        resync_totals();
    }
}

template <typename Rng, bool Parallel>
void Chain::site_field_pcn_locus(
    int l, int iteration, Rng &rng,
    std::vector<std::vector<float>> &saved_tables, std::vector<double> &z_buf,
    TransmissionProcess &tp, EgfMarginal &egf, UrnFounderLaw &law,
    FamilyLawInputScratch &fi, std::vector<int> &founder_buf,
    long long &tx_counter, double &field_prior_delta)
{
    auto &f = site_field_;
    const int n = f.num_sites;
    const std::size_t num_loci = genotyping_data.num_loci;
    const int num_samples = static_cast<int>(genotyping_data.num_samples);
    saved_tables.resize(n);
    z_buf.resize(n);

    const int k = static_cast<int>(p_anc[l].size());
    for (int a = 0; a < k; ++a)
    {
        float &beta = f.pcn_beta[l][a];
        ++f.pcn_attempt[l][a];
        const double b = std::min(0.99, static_cast<double>(beta));
        const double keep = std::sqrt(1.0 - b * b);
        const double root_s = std::sqrt(f.scale(p_anc[l][a]));
        for (double &zi : z_buf)
        {
            zi = rng.sample_epsilon(0.0f, 1.0f);
        }
        const auto u = dense::chol_multiply(f.lower, z_buf);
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

        double log_ratio = 0.0;
        double new_llik = 0.0;
        if constexpr (!Parallel)
        {
            for (int i = 0; i < num_samples; ++i)
            {
                calculate_genotype_likelihood(i, l);
            }
            calculate_founder_prior(l);
            new_llik = calc_new_likelihood();
            // The field's prior term is unchanged here: the step keeps it.
            const double new_prior = calc_new_prior();
            log_ratio = tempered_llik_change(new_llik) + new_prior - prior;
        }
        else
        {
            LocalDelta tx_d;
            LocalDelta obs_d;
            LocalDelta llik_d;
            LocalDelta prior_d;
            for (int i = 0; i < num_samples; ++i)
            {
                const std::size_t gidx =
                    static_cast<std::size_t>(i) * num_loci +
                    static_cast<std::size_t>(l);
                if (genotyping_data.is_missing(l, i))
                {
                    write_genotype_term_local(gidx, 0.0f, 0.0f);
                    continue;
                }
                const float new_tx = sample_transmission_with(
                    i, l, frequency_table(i, l), tp, egf, founder_buf,
                    tx_counter);
                const float new_obs =
                    obs_log_likelihood(i, l, latent_genotypes_new[l][i]);
                write_genotype_term_local(gidx, new_tx, new_obs);
                if (temper_obs_only_)
                {
                    tx_d.add_term(genotyping_tx_part_old[gidx], new_tx);
                    obs_d.add_term(genotyping_obs_part_old[gidx], new_obs);
                }
                else
                {
                    llik_d.add_term(genotyping_llik_old[gidx],
                                    new_tx + new_obs);
                }
            }
            const double d_llik =
                temper_obs_only_
                    ? combine_local_deltas(
                          tx_d.delta(1.0),
                          obs_d.delta(temp == 0.0f ? 0.0
                                                   : static_cast<double>(temp)))
                    : llik_d.delta(static_cast<double>(tx_temp()));
            if (params.clone_sharing)
            {
                const float new_fp =
                    static_cast<float>(founder_prior_sum_with(l, law, fi));
                prior_d.add_term(founder_prior_old[l], new_fp);
                founder_prior_new[l] = new_fp;
            }
            log_ratio = combine_local_deltas(d_llik, prior_d.delta(1.0));
        }

        if (mh_reject_rng(rng, log_ratio))
        {
            restore_tables();
            if constexpr (!Parallel)
            {
                for (int i = 0; i < num_samples; ++i)
                {
                    restore_genotype_likelihood(i, l);
                }
                restore_founder_prior(l);
            }
            else
            {
                for (int i = 0; i < num_samples; ++i)
                {
                    restore_genotype_term_local(
                        static_cast<std::size_t>(i) * num_loci +
                        static_cast<std::size_t>(l));
                }
                if (params.clone_sharing)
                {
                    founder_prior_new[l] = founder_prior_old[l];
                }
            }
        }
        else
        {
            f.refresh(l, a);
            const double term_new =
                f.log_density(f.quad[l][a], f.scale(p_anc[l][a]));
            if constexpr (!Parallel)
            {
                accept_llik(new_llik);
                for (int i = 0; i < num_samples; ++i)
                {
                    save_genotype_likelihood(i, l);
                }
                save_founder_prior(l);
                site_field_prior_ += term_new - f.term[l][a];
                f.term[l][a] = term_new;
                prior = calc_new_prior();
            }
            else
            {
                for (int i = 0; i < num_samples; ++i)
                {
                    save_genotype_term_local(
                        static_cast<std::size_t>(i) * num_loci +
                        static_cast<std::size_t>(l));
                }
                if (params.clone_sharing)
                {
                    founder_prior_old[l] = founder_prior_new[l];
                }
                field_prior_delta += term_new - f.term[l][a];
                f.term[l][a] = term_new;
            }
            ++f.pcn_accept[l][a];
        }
        adapt(beta, f.pcn_accept[l][a], f.pcn_attempt[l][a], iteration,
              params.burnin, 0.99f);
    }
}

void Chain::site_field_pcn(int iteration)
{
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    if (!use_parallel_kernels())
    {
        std::vector<std::vector<float>> saved_tables(site_field_.num_sites);
        std::vector<double> z(site_field_.num_sites);
        double unused_delta = 0.0;
        for (int l = 0; l < num_loci; ++l)
        {
            site_field_pcn_locus<Sampler, false>(
                l, iteration, sampler, saved_tables, z, transmission_,
                egf_marginal_, family_law(), serial_family_inputs_,
                founder_scratch_, tx_evals_, unused_delta);
        }
    }
    else
    {
        std::vector<double> delta_l(num_loci, 0.0);
        ensure_worker_scratch();
        dispatch_parallel_for(
            static_cast<std::size_t>(num_loci),
            [&](std::size_t l_sz, std::size_t tid) {
                const int l = static_cast<int>(l_sz);
                auto &ws = worker_scratch_.slots[tid];
                moire_parallel::DetRng rng(
                    chain_seed_, static_cast<std::uint64_t>(iteration),
                    moire_parallel::DetMoveTag::SiteFieldPcn,
                    static_cast<std::uint32_t>(l));
                site_field_pcn_locus<moire_parallel::DetRng, true>(
                    l, iteration, rng, ws.site_field_nuts.saved_tables,
                    ws.site_field_nuts.gx_buf, ws.transmission, ws.egf_marginal,
                    ws.urn_law, ws.family_inputs, ws.founder_scratch,
                    ws.tx_evals, delta_l[l]);
            });
        for (int l = 0; l < num_loci; ++l)
        {
            site_field_prior_ += delta_l[l];
        }
        flush_worker_tx_evals();
        resync_totals();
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
    if (!use_parallel_kernels())
    {
        for (int l = 0; l < num_loci; ++l)
        {
            for (int i = 0; i < num_samples; ++i)
            {
                calculate_genotype_likelihood(i, l);
            }
            calculate_founder_prior(l);
        }
    }
    else
    {
        ensure_worker_scratch();
        dispatch_parallel_for(
            static_cast<std::size_t>(num_loci),
            [&](std::size_t l_sz, std::size_t tid) {
                const int l = static_cast<int>(l_sz);
                auto &ws = worker_scratch_.slots[tid];
                for (int i = 0; i < num_samples; ++i)
                {
                    const std::size_t gidx =
                        static_cast<std::size_t>(i) *
                            static_cast<std::size_t>(num_loci) +
                        static_cast<std::size_t>(l);
                    if (genotyping_data.is_missing(l, i))
                    {
                        write_genotype_term_local(gidx, 0.0f, 0.0f);
                        continue;
                    }
                    const float new_tx = sample_transmission_with(
                        i, l, frequency_table(i, l), ws.transmission,
                        ws.egf_marginal, ws.founder_scratch, ws.tx_evals);
                    const float new_obs =
                        obs_log_likelihood(i, l, latent_genotypes_new[l][i]);
                    write_genotype_term_local(gidx, new_tx, new_obs);
                }
                if (params.clone_sharing)
                {
                    founder_prior_new[l] = static_cast<float>(
                        founder_prior_sum_with(l, ws.urn_law, ws.family_inputs));
                }
            });
        flush_worker_tx_evals();
        genotyping_llik_total_.reset(genotyping_llik_new);
        if (temper_obs_only_)
        {
            genotyping_tx_total_.reset(genotyping_tx_part_new);
            genotyping_obs_total_.reset(genotyping_obs_part_new);
        }
        founder_prior_total_.reset(founder_prior_new);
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
template <typename Rng, bool Parallel>
void Chain::site_field_ancestor_locus(
    int l, int iteration, bool hold_tables, Rng &rng,
    std::vector<float> &proposal, std::vector<std::vector<float>> &saved_tables,
    TransmissionProcess &tp, EgfMarginal &egf, UrnFounderLaw &law,
    FamilyLawInputScratch &fi, std::vector<int> &founder_buf,
    long long &tx_counter, double &field_prior_delta)
{
    auto &f = site_field_;
    const int n = f.num_sites;
    const std::size_t num_loci = genotyping_data.num_loci;
    const int num_samples = static_cast<int>(genotyping_data.num_samples);
    saved_tables.resize(n);

    const int k = static_cast<int>(p_anc[l].size());
    for (int rep = 0; rep < k; ++rep)
    {
        const int idx = rng.sample_random_int(0, k - 1);
        // The held and moving variants adapt apart.
        const int mode = hold_tables ? 0 : 1;
        float &sd = f.anc_sd[mode][l][idx];
        int &accepted = f.anc_accept[mode][l][idx];
        ++f.anc_attempt[mode][l][idx];
        bool ok = true;
        const double log_adj =
            propose_simplex_entry(p_anc[l], idx, sd, rng, proposal, ok);
        if (!ok)
        {
            continue;
        }
        const auto saved_anc = p_anc[l];
        const auto saved_g = f.g[l];
        const auto saved_pg = f.precision_g[l];
        const auto saved_quad = f.quad[l];
        const auto saved_term = f.term[l];
        double saved_field_prior = 0.0;
        if constexpr (!Parallel)
        {
            saved_field_prior = site_field_prior_;
        }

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
                f.quad[l][a] +=
                    -2.0 * shift * ones_pg + shift * shift * f.ones_quad;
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
        if constexpr (!Parallel)
        {
            site_field_prior_ += change;
        }

        const auto restore_field = [&] {
            p_anc[l] = saved_anc;
            f.g[l] = saved_g;
            f.precision_g[l] = saved_pg;
            f.quad[l] = saved_quad;
            f.term[l] = saved_term;
            if constexpr (!Parallel)
            {
                site_field_prior_ = saved_field_prior;
            }
        };

        if (hold_tables)
        {
            double log_ratio = 0.0;
            double new_prior = 0.0;
            if constexpr (!Parallel)
            {
                new_prior = calc_new_prior();
                log_ratio = new_prior - prior + log_adj;
            }
            else
            {
                log_ratio = change + log_adj;
            }
            if (mh_reject_rng(rng, log_ratio))
            {
                restore_field();
            }
            else
            {
                if constexpr (!Parallel)
                {
                    prior = new_prior;
                }
                else
                {
                    field_prior_delta += change;
                }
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
            double log_ratio = 0.0;
            double new_llik = 0.0;
            double new_prior = 0.0;
            if constexpr (!Parallel)
            {
                for (int i = 0; i < num_samples; ++i)
                {
                    calculate_genotype_likelihood(i, l);
                }
                calculate_founder_prior(l);
                new_llik = calc_new_likelihood();
                new_prior = calc_new_prior();
                log_ratio =
                    tempered_llik_change(new_llik) + new_prior - prior + log_adj;
            }
            else
            {
                LocalDelta tx_d;
                LocalDelta obs_d;
                LocalDelta llik_d;
                LocalDelta prior_d;
                for (int i = 0; i < num_samples; ++i)
                {
                    const std::size_t gidx =
                        static_cast<std::size_t>(i) * num_loci +
                        static_cast<std::size_t>(l);
                    if (genotyping_data.is_missing(l, i))
                    {
                        write_genotype_term_local(gidx, 0.0f, 0.0f);
                        continue;
                    }
                    const float new_tx = sample_transmission_with(
                        i, l, frequency_table(i, l), tp, egf, founder_buf,
                        tx_counter);
                    const float new_obs =
                        obs_log_likelihood(i, l, latent_genotypes_new[l][i]);
                    write_genotype_term_local(gidx, new_tx, new_obs);
                    if (temper_obs_only_)
                    {
                        tx_d.add_term(genotyping_tx_part_old[gidx], new_tx);
                        obs_d.add_term(genotyping_obs_part_old[gidx], new_obs);
                    }
                    else
                    {
                        llik_d.add_term(genotyping_llik_old[gidx],
                                        new_tx + new_obs);
                    }
                }
                const double d_llik =
                    temper_obs_only_
                        ? combine_local_deltas(
                              tx_d.delta(1.0),
                              obs_d.delta(temp == 0.0f
                                              ? 0.0
                                              : static_cast<double>(temp)))
                        : llik_d.delta(static_cast<double>(tx_temp()));
                if (params.clone_sharing)
                {
                    const float new_fp =
                        static_cast<float>(founder_prior_sum_with(l, law, fi));
                    prior_d.add_term(founder_prior_old[l], new_fp);
                    founder_prior_new[l] = new_fp;
                }
                log_ratio = combine_local_deltas(
                                combine_local_deltas(d_llik, prior_d.delta(1.0)),
                                change) +
                            log_adj;
            }

            if (mh_reject_rng(rng, log_ratio))
            {
                restore_field();
                for (int d = 0; d < n; ++d)
                {
                    p[d][l] = saved_tables[d];
                }
                if constexpr (!Parallel)
                {
                    for (int i = 0; i < num_samples; ++i)
                    {
                        restore_genotype_likelihood(i, l);
                    }
                    restore_founder_prior(l);
                }
                else
                {
                    for (int i = 0; i < num_samples; ++i)
                    {
                        restore_genotype_term_local(
                            static_cast<std::size_t>(i) * num_loci +
                            static_cast<std::size_t>(l));
                    }
                    if (params.clone_sharing)
                    {
                        founder_prior_new[l] = founder_prior_old[l];
                    }
                }
            }
            else
            {
                if constexpr (!Parallel)
                {
                    accept_llik(new_llik);
                    prior = new_prior;
                    for (int i = 0; i < num_samples; ++i)
                    {
                        save_genotype_likelihood(i, l);
                    }
                    save_founder_prior(l);
                }
                else
                {
                    for (int i = 0; i < num_samples; ++i)
                    {
                        save_genotype_term_local(
                            static_cast<std::size_t>(i) * num_loci +
                            static_cast<std::size_t>(l));
                    }
                    if (params.clone_sharing)
                    {
                        founder_prior_old[l] = founder_prior_new[l];
                    }
                    field_prior_delta += change;
                }
                ++accepted;
            }
        }
        adapt(sd, accepted, f.anc_attempt[mode][l][idx], iteration,
              params.burnin, 5.0f);
    }
}

void Chain::site_field_ancestor(int iteration, bool hold_tables)
{
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    if (!use_parallel_kernels())
    {
        std::vector<float> proposal;
        std::vector<std::vector<float>> saved_tables(site_field_.num_sites);
        double unused_delta = 0.0;
        for (int l = 0; l < num_loci; ++l)
        {
            site_field_ancestor_locus<Sampler, false>(
                l, iteration, hold_tables, sampler, proposal, saved_tables,
                transmission_, egf_marginal_, family_law(),
                serial_family_inputs_, founder_scratch_, tx_evals_,
                unused_delta);
        }
    }
    else
    {
        std::vector<double> delta_l(num_loci, 0.0);
        ensure_worker_scratch();
        const auto tag = hold_tables
                             ? moire_parallel::DetMoveTag::SiteFieldAncHeld
                             : moire_parallel::DetMoveTag::SiteFieldAncMove;
        dispatch_parallel_for(
            static_cast<std::size_t>(num_loci),
            [&](std::size_t l_sz, std::size_t tid) {
                const int l = static_cast<int>(l_sz);
                auto &ws = worker_scratch_.slots[tid];
                moire_parallel::DetRng rng(
                    chain_seed_, static_cast<std::uint64_t>(iteration), tag,
                    static_cast<std::uint32_t>(l));
                site_field_ancestor_locus<moire_parallel::DetRng, true>(
                    l, iteration, hold_tables, rng, ws.site_field_nuts.proposal,
                    ws.site_field_nuts.saved_tables, ws.transmission,
                    ws.egf_marginal, ws.urn_law, ws.family_inputs,
                    ws.founder_scratch, ws.tx_evals, delta_l[l]);
            });
        for (int l = 0; l < num_loci; ++l)
        {
            site_field_prior_ += delta_l[l];
        }
        flush_worker_tx_evals();
        resync_totals();
    }
}

// ---------------------------------------------------------------------------
// NUTS updates for the site field (site_field_sampler = "nuts")
// ---------------------------------------------------------------------------

double Chain::site_field_locus_llik_and_grad_with(
    int locus, std::vector<std::vector<double>> const &tables,
    std::vector<std::vector<double>> &grad_tables, TransmissionProcess &tp,
    UrnFounderLaw &law, FamilyLawInputScratch &fi,
    std::vector<double> &grad_fresh, std::vector<int> &founder_buf,
    long long & /*tx_counter*/) const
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
        const LineageLaw llaw = sample_law(i);
        double ll = 0.0;
        if (!params.clone_sharing || carried_clones[i].empty())
        {
            ll = tp.log_likelihood_and_grad(latent_genotypes_new[locus][i],
                                            tables[site], llaw,
                                            grad_tables[site], w);
        }
        else
        {
            founder_buf.clear();
            for (const int c : carried_clones[i])
            {
                founder_buf.push_back(clone_founders[c][locus]);
            }
            ll = tp.log_likelihood_and_grad(
                latent_genotypes_new[locus][i], tables[site], llaw, founder_buf,
                static_cast<double>(founder_mismatch_rate), grad_tables[site],
                w);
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
            for (int fam = 0; fam < static_cast<int>(family_members_.size());
                 ++fam)
            {
                auto const &members = family_members_[fam];
                if (members.empty())
                {
                    continue;
                }
                const int origin = clones_[members[0]].population;
                bool partial = false;
                bool crossed = false;
                bool sided = false;
                fill_family_law_inputs_double(fi, tables, members, origin,
                                              locus, partial, crossed, sided);
                if (partial)
                {
                    grad_fresh.assign(members.size(), 0.0);
                }
                const double fm = law.collapsed_log_mass_and_grad(
                    tables[origin], fi.founders, grad_tables[origin],
                    partial ? &fi.shares : nullptr,
                    partial ? &fi.fresh : nullptr,
                    partial ? &grad_fresh : nullptr,
                    crossed ? &fi.outcross : nullptr, likeness_of(fam),
                    sided ? &fi.sides : nullptr);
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
                        const int a = fi.founders[idx];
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

double Chain::site_field_locus_llik_and_grad(
    int locus, std::vector<std::vector<double>> const &tables,
    std::vector<std::vector<double>> &grad_tables)
{
    return site_field_locus_llik_and_grad_with(
        locus, tables, grad_tables, transmission_, family_law(),
        serial_family_inputs_, site_field_.nuts_grad_fresh, carrier_founders_,
        tx_evals_);
}

double Chain::site_field_anc_held_potential_with(
    int locus, std::vector<double> const &ones_pg,
    std::vector<double> const &log_anc0, const double *w, double *grad_u,
    SiteFieldNutsWorkerScratch &sc) const
{
    constexpr double pos_inf = std::numeric_limits<double>::infinity();
    auto const &f = site_field_;
    const int n = f.num_sites;
    const int k = static_cast<int>(p_anc[locus].size());

    sc.v_anc.resize(k);
    sc.p_anc.resize(k);
    const double sum_log_anc =
        helmert_ilr::ilr_to_simplex(w, k, sc.v_anc.data(), sc.p_anc.data());
    for (int a = 0; a < k; ++a)
    {
        if (!(sc.p_anc[a] >= table_floor) ||
            !(static_cast<float>(sc.p_anc[a]) >= table_floor))
        {
            return pos_inf;
        }
    }

    double log_post = sum_log_anc;
    sc.grad_v_anc.assign(k, 0.0);
    helmert_ilr::add_ilr_jacobian_grad_clr(sc.p_anc.data(), k,
                                           sc.grad_v_anc.data());
    sc.d_log_p.assign(k, 0.0);
    double sum_d_log_p = 0.0;
    for (int a = 0; a < k; ++a)
    {
        const double pa = sc.p_anc[a];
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
        sc.d_log_p[a] = dlp;
        sum_d_log_p += dlp;
    }
    for (int a = 0; a < k; ++a)
    {
        sc.grad_v_anc[a] += sc.d_log_p[a] - sc.p_anc[a] * sum_d_log_p;
    }
    sc.grad_w_anc.resize(k - 1);
    helmert_ilr::helmert_adj(sc.grad_v_anc.data(), k, sc.grad_w_anc.data());
    for (int j = 0; j < k - 1; ++j)
    {
        grad_u[j] = -sc.grad_w_anc[j];
    }
    return -log_post;
}

double Chain::site_field_anc_held_potential(int locus,
                                            std::vector<double> const &ones_pg,
                                            std::vector<double> const &log_anc0,
                                            const double *w, double *grad_u)
{
    return site_field_anc_held_potential_with(
        locus, ones_pg, log_anc0, w, grad_u, serial_sf_nuts_scratch_);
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

    auto eval_joint_locus = [&](int l, int off_l,
                                SiteFieldNutsWorkerScratch &lsc,
                                TransmissionProcess &tp, UrnFounderLaw &law,
                                FamilyLawInputScratch &fi,
                                std::vector<int> &founder_buf,
                                long long &tx_counter, double &l_log_post,
                                double &l_dot_gx_g,
                                double *l_grad_lower) -> bool {
        const int k = static_cast<int>(p_anc[l].size());
        const int u_dim = n * k;
        const double *q_u = q + off_l;
        const double *q_w = q_u + u_dim;
        double *gu_u = grad_u + off_l;
        double *gu_w = gu_u + u_dim;

        lsc.v_anc.resize(k);
        lsc.p_anc.resize(k);
        const double sum_log_anc = helmert_ilr::ilr_to_simplex(
            q_w, k, lsc.v_anc.data(), lsc.p_anc.data());
        for (int a = 0; a < k; ++a)
        {
            if (!(lsc.p_anc[a] >= table_floor) ||
                !(static_cast<float>(lsc.p_anc[a]) >= table_floor))
            {
                return false;
            }
        }

        lsc.tables.resize(n);
        for (int d = 0; d < n; ++d)
        {
            lsc.tables[d].resize(k);
        }
        lsc.g_buf.resize(static_cast<std::size_t>(k) * n);
        double u_prior_quad = 0.0;
        for (int a = 0; a < k; ++a)
        {
            const double anc_a = lsc.p_anc[a];
            const double root_s =
                std::sqrt(v / std::max(anc_a, SiteField::scale_floor));
            const double log_anc_a = std::log(anc_a);
            const double *u_a = q_u + static_cast<std::size_t>(a) * n;
            double *g_a = lsc.g_buf.data() + static_cast<std::size_t>(a) * n;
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
                lsc.tables[d][a] = log_anc_a + ga_d;
            }
        }
        for (int d = 0; d < n; ++d)
        {
            auto &row = lsc.tables[d];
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
                    return false;
                }
            }
        }

        const double ll = site_field_locus_llik_and_grad_with(
            l, lsc.tables, lsc.grad_tables, tp, law, fi, lsc.grad_fresh,
            founder_buf, tx_counter);
        if (!std::isfinite(ll))
        {
            return false;
        }
        l_log_post += sum_log_anc - 0.5 * u_prior_quad + ll;

        lsc.grad_x.resize(n);
        for (int d = 0; d < n; ++d)
        {
            lsc.grad_x[d].resize(k);
            helmert_ilr::softmax_vjp(lsc.tables[d].data(),
                                     lsc.grad_tables[d].data(), k,
                                     lsc.grad_x[d].data());
        }

        lsc.grad_v_anc.assign(k, 0.0);
        helmert_ilr::add_ilr_jacobian_grad_clr(lsc.p_anc.data(), k,
                                               lsc.grad_v_anc.data());
        lsc.h_vals.assign(k, 0.0);
        lsc.gx_buf.resize(n);
        lsc.gu_buf.resize(n);
        double sum_h = 0.0;
        for (int a = 0; a < k; ++a)
        {
            const double anc_a = lsc.p_anc[a];
            const double root_s =
                std::sqrt(v / std::max(anc_a, SiteField::scale_floor));
            const double *g_a =
                lsc.g_buf.data() + static_cast<std::size_t>(a) * n;
            const double *u_a = q_u + static_cast<std::size_t>(a) * n;
            double sum_gx = 0.0;
            double dot_gx_g = 0.0;
            for (int i = 0; i < n; ++i)
            {
                const double gx_i = lsc.grad_x[i][a];
                lsc.gx_buf[i] = gx_i;
                sum_gx += gx_i;
                dot_gx_g += gx_i * g_a[i];
                const double scaled_gx = root_s * gx_i;
                double *gl_row =
                    l_grad_lower + static_cast<std::size_t>(i) * n;
                for (int j = 0; j <= i; ++j)
                {
                    gl_row[j] += scaled_gx * u_a[j];
                }
            }
            l_dot_gx_g += dot_gx_g;
            dense::chol_transpose_multiply(f.nuts_lower, lsc.gx_buf.data(), n,
                                           lsc.gu_buf.data());
            double *gu_out = gu_u + static_cast<std::size_t>(a) * n;
            for (int d = 0; d < n; ++d)
            {
                gu_out[d] = u_a[d] - root_s * lsc.gu_buf[d];
            }
            // For each site d, x_{d,a} = g_{d,a} + v_a - logsumexp(v), so
            // d(log L)/dv_a = sum_d (gx_{d,a} - p_anc_a * sum_b gx_{d,b}).
            // softmax_vjp produces zero-sum rows (sum_b gx_{d,b} == 0), so
            // the -p_anc_a * sum_b gx_{d,b} term vanishes identically.
            lsc.grad_v_anc[a] += sum_gx;
            if (anc_a > SiteField::scale_floor)
            {
                lsc.h_vals[a] = -0.5 * dot_gx_g;
                sum_h += lsc.h_vals[a];
            }
        }
        for (int a = 0; a < k; ++a)
        {
            lsc.grad_v_anc[a] += lsc.h_vals[a] - lsc.p_anc[a] * sum_h;
        }
        lsc.grad_w_anc.resize(k - 1);
        helmert_ilr::helmert_adj(lsc.grad_v_anc.data(), k,
                                 lsc.grad_w_anc.data());
        for (int j = 0; j < k - 1; ++j)
        {
            gu_w[j] = -lsc.grad_w_anc[j];
        }
        return true;
    };

    if (!use_parallel_kernels())
    {
        int off = 0;
        for (int l = 0; l < num_loci; ++l)
        {
            const int k = static_cast<int>(p_anc[l].size());
            const int off_l = off;
            off += n * k + (k - 1);
            if (!eval_joint_locus(l, off_l, serial_sf_nuts_scratch_,
                                  transmission_, family_law(),
                                  serial_family_inputs_, carrier_founders_,
                                  tx_evals_, total_log_post, dot_gx_g_all,
                                  f.nuts_grad_lower.data()))
            {
                return pos_inf;
            }
        }
    }
    else
    {
        f.nuts_locus_off.resize(num_loci);
        int off = 0;
        for (int l = 0; l < num_loci; ++l)
        {
            f.nuts_locus_off[l] = off;
            const int k = static_cast<int>(p_anc[l].size());
            off += n * k + (k - 1);
        }
        f.nuts_valid_l.assign(num_loci, 1);
        f.nuts_log_post_l.assign(num_loci, 0.0);
        f.nuts_dot_gx_g_l.assign(num_loci, 0.0);
        f.nuts_grad_lower_l.assign(
            static_cast<std::size_t>(num_loci) * nn, 0.0);
        ensure_worker_scratch();
        dispatch_parallel_for(
            static_cast<std::size_t>(num_loci),
            [&](std::size_t l_sz, std::size_t tid) {
                const int l = static_cast<int>(l_sz);
                auto &ws = worker_scratch_.slots[tid];
                double l_lp = 0.0;
                double l_dot = 0.0;
                double *l_gl = f.nuts_grad_lower_l.data() +
                               static_cast<std::size_t>(l) * nn;
                if (!eval_joint_locus(l, f.nuts_locus_off[l],
                                      ws.site_field_nuts, ws.transmission,
                                      ws.urn_law, ws.family_inputs,
                                      ws.founder_scratch, ws.tx_evals, l_lp,
                                      l_dot, l_gl))
                {
                    f.nuts_valid_l[l] = 0;
                    return;
                }
                f.nuts_log_post_l[l] = l_lp;
                f.nuts_dot_gx_g_l[l] = l_dot;
            });
        for (int l = 0; l < num_loci; ++l)
        {
            if (!f.nuts_valid_l[l])
            {
                return pos_inf;
            }
            total_log_post += f.nuts_log_post_l[l];
            dot_gx_g_all += f.nuts_dot_gx_g_l[l];
            const double *l_gl = f.nuts_grad_lower_l.data() +
                                 static_cast<std::size_t>(l) * nn;
            for (int i = 0; i < n; ++i)
            {
                const std::size_t row = static_cast<std::size_t>(i) * n;
                for (int j = 0; j <= i; ++j)
                {
                    f.nuts_grad_lower[row + j] += l_gl[row + j];
                }
            }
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
    if (!use_parallel_kernels())
    {
        for (int l = 0; l < num_loci; ++l)
        {
            for (std::size_t a = 0; a < f.g[l].size(); ++a)
            {
                f.refresh(l, a);
                f.term[l][a] =
                    f.log_density(f.quad[l][a], f.scale(p_anc[l][a]));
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
    else
    {
        std::vector<double> total_l(num_loci, 0.0);
        ensure_worker_scratch();
        dispatch_parallel_for(
            static_cast<std::size_t>(num_loci),
            [&](std::size_t l_sz, std::size_t tid) {
                const int l = static_cast<int>(l_sz);
                auto &ws = worker_scratch_.slots[tid];
                double lt = 0.0;
                for (std::size_t a = 0; a < f.g[l].size(); ++a)
                {
                    f.refresh(l, static_cast<int>(a));
                    f.term[l][a] =
                        f.log_density(f.quad[l][a], f.scale(p_anc[l][a]));
                    lt += f.term[l][a];
                }
                total_l[l] = lt;
                for (int i = 0; i < num_samples; ++i)
                {
                    const std::size_t gidx =
                        static_cast<std::size_t>(i) *
                            static_cast<std::size_t>(num_loci) +
                        static_cast<std::size_t>(l);
                    if (genotyping_data.is_missing(l, i))
                    {
                        write_genotype_term_local(gidx, 0.0f, 0.0f);
                        save_genotype_term_local(gidx);
                        continue;
                    }
                    const float new_tx = sample_transmission_with(
                        i, l, frequency_table(i, l), ws.transmission,
                        ws.egf_marginal, ws.founder_scratch, ws.tx_evals);
                    const float new_obs =
                        obs_log_likelihood(i, l, latent_genotypes_new[l][i]);
                    write_genotype_term_local(gidx, new_tx, new_obs);
                    save_genotype_term_local(gidx);
                }
                if (params.clone_sharing)
                {
                    const float fp = static_cast<float>(founder_prior_sum_with(
                        l, ws.urn_law, ws.family_inputs));
                    founder_prior_new[l] = fp;
                    founder_prior_old[l] = fp;
                }
            });
        for (int l = 0; l < num_loci; ++l)
        {
            total += total_l[l];
        }
        site_field_prior_ = total;
        flush_worker_tx_evals();
        resync_totals();
    }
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

template <typename Rng, bool Parallel>
void Chain::site_field_nuts_anc_held_locus(int l, int iteration,
                                           double cond_scale,
                                           double inv_cond_scale, Rng &rng,
                                           SiteFieldNutsWorkerScratch &sc,
                                           double &field_prior_delta)
{
    auto &f = site_field_;
    const int n = f.num_sites;
    const int k = static_cast<int>(p_anc[l].size());
    block_nuts::BlockNutsConfig cfg;
    cfg.max_tree_depth = nuts_anc_held_max_depth;
    cfg.target_accept_prob = nuts_hyper_target_accept;

    sc.ones_pg.assign(k, 0.0);
    sc.log_anc0.resize(k);
    sc.anc_d.resize(k);
    double anc_sum = 0.0;
    for (int a = 0; a < k; ++a)
    {
        sc.anc_d[a] = static_cast<double>(p_anc[l][a]);
        anc_sum += sc.anc_d[a];
        sc.log_anc0[a] = std::log(sc.anc_d[a]);
        double s = 0.0;
        for (int d = 0; d < n; ++d)
        {
            s += f.precision_g[l][a][d];
        }
        sc.ones_pg[a] = s;
    }
    for (int a = 0; a < k; ++a)
    {
        sc.anc_d[a] /= anc_sum;
    }
    sc.q.resize(k - 1);
    sc.w_raw.resize(k - 1);
    helmert_ilr::simplex_to_ilr(sc.anc_d.data(), k, sc.w_raw.data());
    for (int j = 0; j < k - 1; ++j)
    {
        sc.q[j] = sc.w_raw[j] * inv_cond_scale;
    }

    auto normal01 = [&]() -> double {
        return static_cast<double>(rng.sample_normal(0.0f, 1.0f));
    };
    auto uniform01 = [&]() -> double {
        return static_cast<double>(rng.sample_unif());
    };

    auto eval_fn = [&](const double *w_scaled, double *grad_u) -> double {
        for (int j = 0; j < k - 1; ++j)
        {
            sc.w_raw[j] = w_scaled[j] * cond_scale;
        }
        const double u_val = site_field_anc_held_potential_with(
            l, sc.ones_pg, sc.log_anc0, sc.w_raw.data(), grad_u, sc);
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
        f.nuts_anc_held[l], sc.q, eval_fn, normal01, uniform01, iteration,
        params.burnin, cfg, sc.nuts_scratch);
    if (!moved)
    {
        return;
    }

    for (int j = 0; j < k - 1; ++j)
    {
        sc.w_raw[j] = sc.q[j] * cond_scale;
    }
    sc.v_anc.resize(k);
    sc.p_anc.resize(k);
    helmert_ilr::ilr_to_simplex(sc.w_raw.data(), k, sc.v_anc.data(),
                                sc.p_anc.data());
    bool ok = true;
    for (int a = 0; a < k; ++a)
    {
        ok = ok && (static_cast<float>(sc.p_anc[a]) >= table_floor);
    }
    if (!ok)
    {
        return;
    }

    double prior_delta = 0.0;
    for (int a = 0; a < k; ++a)
    {
        const float new_anc = static_cast<float>(sc.p_anc[a]);
        const double shift =
            std::log(static_cast<double>(new_anc)) - sc.log_anc0[a];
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
    if constexpr (!Parallel)
    {
        site_field_prior_ += prior_delta;
        prior = calc_new_prior();
    }
    else
    {
        field_prior_delta += prior_delta;
    }
}

void Chain::site_field_nuts_anc_held(int iteration)
{
    auto &f = site_field_;
    const int num_loci = static_cast<int>(genotyping_data.num_loci);

    // Rescale ILR coordinates by sqrt(variance / (1' R^{-1} 1)) so the
    // conditional curvature stays O(1) as (variance, length, nugget) move.
    const double cond_scale =
        std::sqrt(std::max(f.variance, anc_cond_var_floor) /
                  std::max(f.ones_quad, anc_cond_quad_floor));
    const double inv_cond_scale = 1.0 / cond_scale;

    if (!use_parallel_kernels())
    {
        double unused_delta = 0.0;
        for (int l = 0; l < num_loci; ++l)
        {
            site_field_nuts_anc_held_locus<Sampler, false>(
                l, iteration, cond_scale, inv_cond_scale, sampler,
                serial_sf_nuts_scratch_, unused_delta);
        }
    }
    else
    {
        std::vector<double> delta_l(num_loci, 0.0);
        ensure_worker_scratch();
        dispatch_parallel_for(
            static_cast<std::size_t>(num_loci),
            [&](std::size_t l_sz, std::size_t tid) {
                const int l = static_cast<int>(l_sz);
                auto &ws = worker_scratch_.slots[tid];
                moire_parallel::DetRng rng(
                    chain_seed_, static_cast<std::uint64_t>(iteration),
                    moire_parallel::DetMoveTag::SiteFieldAncHeldNuts,
                    static_cast<std::uint32_t>(l));
                site_field_nuts_anc_held_locus<moire_parallel::DetRng, true>(
                    l, iteration, cond_scale, inv_cond_scale, rng,
                    ws.site_field_nuts, delta_l[l]);
            });
        for (int l = 0; l < num_loci; ++l)
        {
            site_field_prior_ += delta_l[l];
        }
        prior = calc_new_prior();
    }
}

void Chain::site_field_nuts_hyper_centered(int iteration)
{
    auto &f = site_field_;
    const int n = f.num_sites;
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    const std::size_t nn = static_cast<std::size_t>(n) * n;
    std::vector<double> sg(nn, 0.0);
    int total_alleles = 0;
    if (!use_parallel_kernels())
    {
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
    }
    else
    {
        std::vector<double> sg_l(static_cast<std::size_t>(num_loci) * nn, 0.0);
        for (int l = 0; l < num_loci; ++l)
        {
            total_alleles += static_cast<int>(p_anc[l].size());
        }
        dispatch_parallel_for(
            static_cast<std::size_t>(num_loci),
            [&](std::size_t l_sz, std::size_t /*tid*/) {
                const int l = static_cast<int>(l_sz);
                const int k = static_cast<int>(p_anc[l].size());
                double *dst = sg_l.data() + static_cast<std::size_t>(l) * nn;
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
                            dst[static_cast<std::size_t>(i) * n + j] +=
                                wxi * x[j];
                        }
                    }
                }
            });
        for (int l = 0; l < num_loci; ++l)
        {
            const double *src = sg_l.data() + static_cast<std::size_t>(l) * nn;
            for (std::size_t idx = 0; idx < nn; ++idx)
            {
                sg[idx] += src[idx];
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
    if (!use_parallel_kernels())
    {
        for (int l = 0; l < num_loci; ++l)
        {
            for (std::size_t a = 0; a < f.g[l].size(); ++a)
            {
                f.refresh(l, a);
                f.term[l][a] =
                    f.log_density(f.quad[l][a], f.scale(p_anc[l][a]));
                total += f.term[l][a];
            }
        }
    }
    else
    {
        std::vector<double> total_l(num_loci, 0.0);
        dispatch_parallel_for(
            static_cast<std::size_t>(num_loci),
            [&](std::size_t l_sz, std::size_t /*tid*/) {
                const int l = static_cast<int>(l_sz);
                double lt = 0.0;
                for (std::size_t a = 0; a < f.g[l].size(); ++a)
                {
                    f.refresh(l, static_cast<int>(a));
                    f.term[l][a] =
                        f.log_density(f.quad[l][a], f.scale(p_anc[l][a]));
                    lt += f.term[l][a];
                }
                total_l[l] = lt;
            });
        for (int l = 0; l < num_loci; ++l)
        {
            total += total_l[l];
        }
    }
    site_field_prior_ = total;
    prior = calc_new_prior();
}
