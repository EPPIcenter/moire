// The site field (ADR-0017, step 4): see site_field.h for the model. The
// moves, each run every sweep by update_site_field:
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
// A table with an entry below table_floor is outside the support: every
// move that changes a table rejects it.

#include "chain.h"
#include "dense_linalg.h"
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
