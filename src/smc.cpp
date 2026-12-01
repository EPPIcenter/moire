#include "smc.h"

#include "math_fast.h"
#include "mcmc.h"
#include "seed.h"

#include <Rcpp.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace
{
// Numerical constants for adaptive-tempering SMC.
constexpr double smc_neg_inf = -std::numeric_limits<double>::infinity();
// Floor on population drift F_k matching Chain's drift prior truncation.
constexpr float smc_min_drift = 1e-6f;
// Bounds on hierarchical drift prior mean and concentration matching
// Chain::update_drift_hyper().
constexpr float smc_drift_mean_margin = 1e-3f;
constexpr float smc_drift_conc_floor = 1e-3f;
constexpr float smc_drift_conc_shape = 2.0f;
constexpr float smc_drift_conc_scale = 10.0f;
// Bounds on within-host evenness kappa_i (Chain::update_kappa) and lognormal
// scale sigma (WithinHostEvenness::update_hyper).
constexpr float smc_min_kappa = 1e-6f;
constexpr float smc_max_kappa = 1e6f;
constexpr float smc_min_kappa_sigma = 1e-3f;
constexpr float smc_max_kappa_sigma = 10.0f;
constexpr float smc_min_kappa_precision = 1e-12f;
// Bisection precision: 48 halvings resolves delta_beta to < 1e-14.
constexpr int smc_bisection_iters = 48;
// Floor on delta_beta so adaptive stepping always advances to beta = 1.
constexpr double smc_min_delta_beta = 1e-7;
// Stopping tolerance at beta = 1.
constexpr double smc_beta_tol = 1e-12;
// Safety cap on exact-prior rejection attempts for constrained states.
constexpr int smc_prior_rejection_cap = 50000;
// Safety cap on site-field prior draws staying above the frequency floor.
constexpr int smc_site_field_draw_cap = 2000;
// Deterministic seed-mixing salts (32-bit MurmurHash3 finalizer).
constexpr std::uint32_t smc_salt_particle = 0x9E3779B9u;
constexpr std::uint32_t smc_salt_resample = 0x85EBCA6Bu;
constexpr std::uint32_t smc_salt_replicate = 0xC2B2AE35u;

std::uint32_t mix32(std::uint32_t x)
{
    x ^= x >> 16;
    x *= 0x7FEB352Du;
    x ^= x >> 15;
    x *= 0x846CA68Bu;
    x ^= x >> 16;
    return x == 0u ? 1u : x;
}

std::uint32_t smc_particle_seed(std::uint32_t base_seed, int stage,
                                int particle)
{
    std::uint32_t h = mix32(base_seed ^ smc_salt_particle);
    h = mix32(h ^ (static_cast<std::uint32_t>(stage + 1) * 0x9E3779B9u));
    h = mix32(h ^ (static_cast<std::uint32_t>(particle + 1) * 0x85EBCA6Bu));
    return h;
}

std::uint32_t smc_resample_seed(std::uint32_t base_seed, int stage)
{
    std::uint32_t h = mix32(base_seed ^ smc_salt_resample);
    h = mix32(h ^ (static_cast<std::uint32_t>(stage + 1) * 0xC2B2AE35u));
    return h;
}

std::uint32_t smc_replicate_seed(std::uint32_t base_seed, int replicate)
{
    std::uint32_t h = mix32(base_seed ^ smc_salt_replicate);
    h = mix32(h ^ (static_cast<std::uint32_t>(replicate + 1) * 0x9E3779B9u));
    return h;
}

// Convert a linear float simplex vector to a normalized double log-simplex.
std::vector<double> linear_to_log_simplex(std::vector<float> const &lin)
{
    std::vector<double> out(lin.size());
    for (std::size_t i = 0; i < lin.size(); ++i)
    {
        out[i] = lin[i] > 0.0f ? std::log(static_cast<double>(lin[i]))
                               : smc_neg_inf;
    }
    math_fast::normalize_log_simplex(out);
    return out;
}

// Exact draw from Poisson(lambda) truncated to 1..max_coi.
int sample_ztpois(Sampler &sampler, float lambda, int max_coi)
{
    const auto logs = sampler.ztpois_logs(lambda);
    std::vector<double> probs(static_cast<std::size_t>(max_coi));
    double total = 0.0;
    for (int k = 1; k <= max_coi; ++k)
    {
        probs[static_cast<std::size_t>(k - 1)] =
            std::exp(static_cast<double>(sampler.dztpois(k, logs)));
        total += probs[static_cast<std::size_t>(k - 1)];
    }
    const double u = static_cast<double>(sampler.sample_unif()) * total;
    double acc = 0.0;
    for (int k = 1; k <= max_coi; ++k)
    {
        acc += probs[static_cast<std::size_t>(k - 1)];
        if (u < acc)
        {
            return k;
        }
    }
    return max_coi;
}

// Exact draw from Binomial(n, p).
int sample_binomial(Sampler &sampler, int n, double prob)
{
    if (n <= 0 or prob <= 0.0)
    {
        return 0;
    }
    if (prob >= 1.0)
    {
        return n;
    }
    int count = 0;
    for (int i = 0; i < n; ++i)
    {
        count += (static_cast<double>(sampler.sample_unif()) < prob) ? 1 : 0;
    }
    return count;
}

// Exact draw from a categorical distribution with double weights.
int sample_categorical_double(Sampler &sampler,
                              std::vector<double> const &weights)
{
    double total = 0.0;
    for (const double w : weights)
    {
        total += w;
    }
    const double u = static_cast<double>(sampler.sample_unif()) * total;
    double acc = 0.0;
    for (std::size_t i = 0; i < weights.size(); ++i)
    {
        acc += weights[i];
        if (u < acc)
        {
            return static_cast<int>(i);
        }
    }
    return static_cast<int>(weights.size()) - 1;
}

// Seat `n` items by a Chinese restaurant process with concentration `alpha`,
// returning 0-based table labels in [0, num_tables).
std::vector<int> sample_crp(Sampler &sampler, int n, double alpha,
                            int &num_tables)
{
    std::vector<int> labels(static_cast<std::size_t>(n), 0);
    std::vector<int> counts;
    num_tables = 0;
    for (int i = 0; i < n; ++i)
    {
        const double total = static_cast<double>(i) + alpha;
        const double u = static_cast<double>(sampler.sample_unif()) * total;
        double acc = 0.0;
        int chosen = num_tables;
        for (int t = 0; t < num_tables; ++t)
        {
            acc += static_cast<double>(counts[static_cast<std::size_t>(t)]);
            if (u < acc)
            {
                chosen = t;
                break;
            }
        }
        if (chosen == num_tables)
        {
            counts.push_back(1);
            ++num_tables;
        }
        else
        {
            ++counts[static_cast<std::size_t>(chosen)];
        }
        labels[static_cast<std::size_t>(i)] = chosen;
    }
    return labels;
}

bool move_is_skipped(std::vector<std::string> const &skipped, const char *move)
{
    return !skipped.empty() and
           std::find(skipped.begin(), skipped.end(), move) != skipped.end();
}

SmcFixedScenario parse_fixed_scenario(Rcpp::List const &sc,
                                      Parameters const &params,
                                      GenotypingData const &data)
{
    SmcFixedScenario out;
    out.active = true;
    Rcpp::List p_list = sc["p"];
    out.p.resize(static_cast<std::size_t>(params.num_populations));
    for (int k = 0; k < params.num_populations; ++k)
    {
        Rcpp::List by_locus = p_list[k];
        out.p[static_cast<std::size_t>(k)].resize(data.num_loci);
        for (std::size_t l = 0; l < data.num_loci; ++l)
        {
            out.p[static_cast<std::size_t>(k)][l] =
                Rcpp::as<std::vector<float>>(by_locus[l]);
        }
    }
    out.eps_pos = Rcpp::as<std::vector<float>>(sc["eps_pos"]);
    out.eps_neg = Rcpp::as<std::vector<float>>(sc["eps_neg"]);
    out.z = Rcpp::as<std::vector<int>>(sc["z"]);
    out.mean_coi = Rcpp::as<std::vector<float>>(sc["mean_coi"]);
    if (sc.containsElementNamed("rho"))
    {
        out.rho = static_cast<float>(Rcpp::as<double>(sc["rho"]));
    }
    if (sc.containsElementNamed("gamma"))
    {
        out.gamma = static_cast<float>(Rcpp::as<double>(sc["gamma"]));
    }
    if (sc.containsElementNamed("eta"))
    {
        out.eta = static_cast<float>(Rcpp::as<double>(sc["eta"]));
    }
    if (sc.containsElementNamed("xi"))
    {
        out.xi = static_cast<float>(Rcpp::as<double>(sc["xi"]));
    }
    if (sc.containsElementNamed("group_drift"))
    {
        out.group_drift =
            static_cast<float>(Rcpp::as<double>(sc["group_drift"]));
    }
    if (sc.containsElementNamed("likeness_point"))
    {
        out.likeness_point = Rcpp::as<double>(sc["likeness_point"]);
    }
    return out;
}
}  // namespace

void SmcEngine::sample_latent_from_prior(Chain &chain, int sample, int locus,
                                         std::vector<int> &out)
{
    out.clear();
    if (chain.genotyping_data.is_missing(locus, sample))
    {
        return;
    }
    const auto &table = chain.frequency_table(sample, locus);
    const auto &founders = chain.founders_at(sample, locus);
    const double eta =
        chain.params.clone_sharing
            ? static_cast<double>(chain.founder_mismatch_rate)
            : 0.0;

    std::vector<int> present;
    present.reserve(founders.size());
    int lineages = 1;
    // Draw (d, present founders) jointly given |present| <= d, matching
    // TransmissionProcess::log_likelihood's exact divisor founder_log_mass.
    for (;;)
    {
        if (chain.params.co_transmission)
        {
            lineages = chain.m[sample] +
                       sample_binomial(chain.sampler, chain.b[sample],
                                       static_cast<double>(chain.psi));
        }
        else if (chain.params.allow_relatedness)
        {
            lineages =
                1 + sample_binomial(chain.sampler, chain.m[sample] - 1,
                                    1.0 - static_cast<double>(chain.r[sample]));
        }
        else
        {
            lineages = chain.m[sample];
        }
        present.clear();
        for (const int f : founders)
        {
            if (static_cast<double>(chain.sampler.sample_unif()) >= eta)
            {
                present.push_back(f);
            }
        }
        if (static_cast<int>(present.size()) <= lineages)
        {
            break;
        }
    }

    out = present;
    const int fresh_draws = lineages - static_cast<int>(present.size());
    for (int d = 0; d < fresh_draws; ++d)
    {
        out.push_back(chain.sampler.sample_categorical(table));
    }
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
}

void SmcEngine::update_latent_genotypes_from_prior(Chain &chain)
{
    const std::size_t num_samples = chain.genotyping_data.num_samples;
    const std::size_t num_loci = chain.genotyping_data.num_loci;
    const double beta = static_cast<double>(chain.obs_temp());
    std::vector<int> prop;
    for (std::size_t i = 0; i < num_samples; ++i)
    {
        for (std::size_t l = 0; l < num_loci; ++l)
        {
            if (chain.genotyping_data.is_missing(l, i))
            {
                continue;
            }
            const std::size_t idx = i * num_loci + l;
            sample_latent_from_prior(chain, static_cast<int>(i),
                                     static_cast<int>(l), prop);
            const float obs_prop = chain.obs_log_likelihood(
                static_cast<int>(i), static_cast<int>(l), prop);
            const float obs_curr = chain.genotyping_obs_part_new[idx];
            const double log_ratio =
                (beta == 0.0)
                    ? 0.0
                    : beta * (static_cast<double>(obs_prop) -
                              static_cast<double>(obs_curr));
            if (!chain.mh_reject(log_ratio))
            {
                chain.latent_genotypes_new[l][i] = prop;
                chain.latent_genotypes_old[l][i] = prop;
                const float tx_prop = chain.sample_transmission(
                    static_cast<int>(i), static_cast<int>(l),
                    chain.frequency_table(static_cast<int>(i),
                                          static_cast<int>(l)));
                chain.set_genotype_term(idx, tx_prop, obs_prop);
                chain.save_genotype_likelihood(static_cast<int>(i),
                                               static_cast<int>(l));
            }
        }
    }
    chain.accept_llik(chain.calc_new_likelihood());
}

bool SmcEngine::draw_from_exact_prior(Chain &chain, bool strict_exact,
                                      SmcFixedScenario const *fixed)
{
    const Parameters &params = chain.params;
    const GenotypingData &data = chain.genotyping_data;
    const int num_samples = static_cast<int>(data.num_samples);
    const int num_loci = static_cast<int>(data.num_loci);
    const int num_pops = params.num_populations;
    Sampler &sampler = chain.sampler;

    // 1. Continuous and discrete parameters that are either fixed (validation
    //    scenario) or drawn from their exact priors.
    if (fixed != nullptr and fixed->active)
    {
        chain.log_p.resize(fixed->p.size());
        for (std::size_t k = 0; k < fixed->p.size(); ++k)
        {
            chain.log_p[k].resize(fixed->p[k].size());
            for (std::size_t l = 0; l < fixed->p[k].size(); ++l)
            {
                chain.log_p[k][l] = linear_to_log_simplex(fixed->p[k][l]);
            }
        }
        chain.sync_p_from_log_p();
        chain.eps_pos = fixed->eps_pos;
        chain.eps_neg = fixed->eps_neg;
        chain.z = fixed->z;
        chain.mean_coi = fixed->mean_coi;
        chain.index_samples_by_population();
        if (params.clone_sharing)
        {
            chain.clone_fill_rate = fixed->rho;
            chain.clone_concentration = fixed->gamma;
            chain.founder_mismatch_rate = fixed->eta;
        }
        if (params.clone_families)
        {
            chain.family_joining_rate = fixed->xi;
            chain.urn_law.drift = fixed->group_drift;
            if (chain.likeness_active())
            {
                chain.likeness_points_ = {fixed->likeness_point};
                chain.likeness_point_log_prior_ = {0.0};
            }
        }
    }
    else
    {
        // Error rates.
        for (int i = 0; i < num_samples; ++i)
        {
            chain.eps_pos[i] = sampler.sample_beta(
                params.eps_pos_alpha, params.eps_pos_beta, min_sampled,
                max_fraction);
            chain.eps_neg[i] = sampler.sample_beta(
                params.eps_neg_alpha, params.eps_neg_beta, min_sampled,
                max_fraction);
        }

        // Within-host evenness under the count observation model: reject the
        // whole (mu, sigma, kappa) draw if any kappa_i leaves Chain's open
        // support (1e-6, 1e6), without clamping kappa.
        if (chain.obs_.has_evenness())
        {
            auto &ev = chain.obs_.evenness();
            ev.kappa.resize(static_cast<std::size_t>(num_samples));
            bool kappa_ok = false;
            for (int attempt = 0;
                 attempt < smc_prior_rejection_cap and !kappa_ok; ++attempt)
            {
                ev.mu = sampler.sample_normal(params.kappa_mu_mean,
                                              params.kappa_mu_sd);
                const float prec = sampler.sample_gamma(
                    params.kappa_sigma_shape, 1.0f / params.kappa_sigma_scale);
                // Matches WithinHostEvenness::update_hyper's [1e-3, 10] clamp.
                ev.sigma = std::clamp(
                    std::sqrt(1.0f / std::max(prec, smc_min_kappa_precision)),
                    smc_min_kappa_sigma, smc_max_kappa_sigma);
                kappa_ok = true;
                for (int i = 0; i < num_samples; ++i)
                {
                    const float lk = sampler.sample_normal(ev.mu, ev.sigma);
                    const float k_val = std::exp(lk);
                    if (!(k_val > smc_min_kappa and k_val < smc_max_kappa))
                    {
                        kappa_ok = false;
                        break;
                    }
                    ev.kappa[static_cast<std::size_t>(i)] = k_val;
                }
            }
            if (!kappa_ok)
            {
                throw std::runtime_error(
                    "exact prior rejection sampling for within-host evenness "
                    "exceeded limit");
            }
        }

        // Allele frequency tables, F-model drift and ancestral table, or site
        // field.
        if (params.fixed_site_freqs)
        {
            for (int k = 0; k < num_pops; ++k)
            {
                for (int l = 0; l < num_loci; ++l)
                {
                    chain.log_p[k][l] =
                        linear_to_log_simplex(params.site_freqs[k][l]);
                    chain.sync_p_locus_from_log_p(k, l);
                }
            }
        }
        else if (params.site_field)
        {
            const int n_sites = chain.site_field_.num_sites;
            std::vector<double> z_std(static_cast<std::size_t>(n_sites));
            bool sf_ok = false;
            for (int attempt = 0;
                 attempt < smc_site_field_draw_cap and !sf_ok; ++attempt)
            {
                double var_u = static_cast<double>(sampler.sample_unif());
                while (!(var_u > 0.0 and var_u < 1.0))
                {
                    var_u = static_cast<double>(sampler.sample_unif());
                }
                double nug_u = static_cast<double>(sampler.sample_unif());
                while (!(nug_u > 0.0 and nug_u < 1.0))
                {
                    nug_u = static_cast<double>(sampler.sample_unif());
                }
                const double log_len =
                    std::log(chain.site_field_.length_min) +
                    static_cast<double>(sampler.sample_unif()) *
                        (std::log(chain.site_field_.length_max) -
                         std::log(chain.site_field_.length_min));
                chain.site_field_.variance = var_u;
                if (!chain.site_field_.build_kernel(std::exp(log_len), nug_u))
                {
                    continue;
                }
                sf_ok = true;
                for (int l = 0; l < num_loci and sf_ok; ++l)
                {
                    std::vector<double> ones(data.num_alleles[l], 1.0);
                    sampler.sample_log_dirichlet(ones, chain.log_p_anc[l]);
                    chain.sync_p_anc_locus_from_log_p_anc(l);
                    const int n_alleles = data.num_alleles[l];
                    for (int a = 0; a < n_alleles; ++a)
                    {
                        const double sd = std::sqrt(chain.site_field_.scale(
                            std::exp(chain.log_p_anc[l][a])));
                        for (int s = 0; s < n_sites; ++s)
                        {
                            z_std[static_cast<std::size_t>(s)] =
                                static_cast<double>(
                                    sampler.sample_normal(0.0f, 1.0f));
                        }
                        auto &g_vec = chain.site_field_.g[l][a];
                        g_vec.assign(static_cast<std::size_t>(n_sites), 0.0);
                        for (int s = 0; s < n_sites; ++s)
                        {
                            double acc = 0.0;
                            for (int j = 0; j <= s; ++j)
                            {
                                acc += chain.site_field_.lower[s * n_sites + j] *
                                       z_std[static_cast<std::size_t>(j)];
                            }
                            g_vec[static_cast<std::size_t>(s)] = sd * acc;
                        }
                    }
                    if (!chain.site_field_locus_tables(l))
                    {
                        sf_ok = false;
                    }
                }
            }
            if (!sf_ok)
            {
                if (strict_exact)
                {
                    throw std::runtime_error(
                        "exact prior rejection sampling for site field "
                        "exceeded limit");
                }
                for (int l = 0; l < num_loci; ++l)
                {
                    for (int a = 0; a < data.num_alleles[l]; ++a)
                    {
                        std::fill(chain.site_field_.g[l][a].begin(),
                                  chain.site_field_.g[l][a].end(), 0.0);
                    }
                    chain.site_field_locus_tables(l);
                }
            }
        }
        else if (chain.uses_f_model())
        {
            if (params.hierarchical_drift)
            {
                const float mu =
                    smc_drift_mean_margin +
                    sampler.sample_unif() *
                        (1.0f - 2.0f * smc_drift_mean_margin);
                float kappa = sampler.sample_gamma(smc_drift_conc_shape,
                                                   smc_drift_conc_scale);
                while (kappa <= smc_drift_conc_floor)
                {
                    kappa = sampler.sample_gamma(smc_drift_conc_shape,
                                                 smc_drift_conc_scale);
                }
                chain.drift_a = mu * kappa;
                chain.drift_b = (1.0f - mu) * kappa;
            }
            else
            {
                chain.drift_a = params.drift_alpha;
                chain.drift_b = params.drift_beta;
            }
            for (int l = 0; l < num_loci; ++l)
            {
                if (params.sample_ancestral)
                {
                    std::vector<double> ones(data.num_alleles[l], 1.0);
                    sampler.sample_log_dirichlet(ones, chain.log_p_anc[l]);
                }
                else
                {
                    chain.log_p_anc[l] = linear_to_log_simplex(
                        chain.empirical_allele_frequencies(l,
                                                           chain.all_samples_));
                }
                chain.sync_p_anc_locus_from_log_p_anc(l);
            }
            for (int k = 0; k < num_pops; ++k)
            {
                chain.drift[k] = sampler.sample_beta_truncated(
                    chain.drift_a, chain.drift_b, smc_min_drift,
                    params.max_population_drift);
                const double theta =
                    (1.0 - static_cast<double>(chain.drift[k])) /
                    static_cast<double>(chain.drift[k]);
                for (int l = 0; l < num_loci; ++l)
                {
                    chain.sample_f_model_log_p_locus(theta, l,
                                                     chain.log_p[k][l],
                                                     sampler);
                    chain.sync_p_locus_from_log_p(k, l);
                }
            }
        }
        else
        {
            for (int l = 0; l < num_loci; ++l)
            {
                std::vector<double> ones(data.num_alleles[l], 1.0);
                sampler.sample_log_dirichlet(ones, chain.log_p[0][l]);
                chain.sync_p_locus_from_log_p(0, l);
            }
        }
    }

    // 2. Populations, COI rate, COI, relatedness / co-transmission, and
    //    constrained clone + family seating (exact rejection sampling for the
    //    no-repeat-slot and single-population-per-clone/family restrictions).
    const bool need_clone_rejection = params.clone_sharing;
    const bool fix_scenario = (fixed != nullptr and fixed->active);
    const int rejection_limit = smc_prior_rejection_cap;

    std::vector<std::vector<int>> carried_draw(
        static_cast<std::size_t>(num_samples));
    std::vector<int> family_draw;
    int num_clones = 0;
    int num_families = 0;
    bool accepted_draw = false;

    for (int attempt = 0; attempt < rejection_limit; ++attempt)
    {
        if (!fix_scenario)
        {
            if (num_pops > 1 and !params.fixed_labels)
            {
                sampler.sample_log_dirichlet(params.population_concentration,
                                             chain.log_pi);
                chain.sync_pi_from_log_pi();
                for (int i = 0; i < num_samples; ++i)
                {
                    chain.z[i] = sampler.sample_categorical(chain.pi);
                }
                chain.index_samples_by_population();
                for (int i = 0; i < num_samples; ++i)
                {
                    chain.membership[i] = chain.pi;
                }
            }
            for (int g = 0; g < chain.num_coi_groups(); ++g)
            {
                chain.mean_coi[g] = sampler.sample_gamma_truncated(
                    params.mean_coi_shape, params.mean_coi_scale, min_mean_coi,
                    static_cast<float>(params.max_coi));
            }
        }

        if (params.co_transmission)
        {
            chain.psi =
                params.fixed_psi
                    ? params.psi_alpha / (params.psi_alpha + params.psi_beta)
                    : sampler.sample_beta(params.psi_alpha, params.psi_beta,
                                          min_sampled, max_fraction);
            for (int k = 0; k < chain.num_omega_groups(); ++k)
            {
                chain.omega[k] = sampler.sample_beta(
                    params.omega_alpha, params.omega_beta, min_sampled,
                    max_fraction);
            }
            bool cotx_ok = true;
            for (int i = 0; i < num_samples; ++i)
            {
                const int j_draw = sample_ztpois(sampler, chain.coi_mean(i),
                                                 params.max_coi);
                const int b_draw = sample_binomial(
                    sampler, j_draw,
                    static_cast<double>(chain.omega[chain.omega_group(i)]));
                if (j_draw + b_draw > params.max_coi)
                {
                    cotx_ok = false;
                    break;
                }
                chain.m[i] = j_draw;
                chain.b[i] = b_draw;
                chain.r[i] = chain.implied_relatedness(i);
            }
            if (!cotx_ok)
            {
                continue;
            }
            accepted_draw = true;
            break;
        }

        for (int i = 0; i < num_samples; ++i)
        {
            chain.m[i] =
                sample_ztpois(sampler, chain.coi_mean(i), params.max_coi);
            chain.r[i] = params.allow_relatedness
                             ? sampler.sample_beta(params.r_alpha,
                                                   params.r_beta, min_sampled,
                                                   max_fraction)
                             : 0.0f;
        }

        if (!need_clone_rejection)
        {
            accepted_draw = true;
            break;
        }

        if (!fix_scenario)
        {
            chain.clone_fill_rate = sampler.sample_beta(
                params.clone_fill_alpha, params.clone_fill_beta, min_sampled,
                max_fraction);
            chain.clone_concentration = sampler.sample_gamma(
                params.clone_concentration_shape,
                1.0f / params.clone_concentration_rate);
            chain.founder_mismatch_rate = sampler.sample_beta(
                params.founder_mismatch_alpha, params.founder_mismatch_beta,
                min_sampled, max_fraction);
            if (params.clone_families)
            {
                chain.family_joining_rate = sampler.sample_beta(
                    params.family_join_alpha, params.family_join_beta,
                    min_sampled, max_fraction);
            }
        }

        std::vector<int> filled(static_cast<std::size_t>(num_samples), 0);
        int total_filled = 0;
        for (int i = 0; i < num_samples; ++i)
        {
            const int slots = std::min(chain.m[i], params.max_shared_clones);
            filled[static_cast<std::size_t>(i)] = sample_binomial(
                sampler, slots, static_cast<double>(chain.clone_fill_rate));
            total_filled += filled[static_cast<std::size_t>(i)];
        }

        num_clones = 0;
        const std::vector<int> seats = sample_crp(
            sampler, total_filled,
            static_cast<double>(chain.clone_concentration), num_clones);

        bool duplicate_slot = false;
        int cursor = 0;
        for (int i = 0; i < num_samples; ++i)
        {
            auto &held = carried_draw[static_cast<std::size_t>(i)];
            held.clear();
            const int f = filled[static_cast<std::size_t>(i)];
            for (int s = 0; s < f; ++s)
            {
                held.push_back(seats[static_cast<std::size_t>(cursor++)]);
            }
            std::sort(held.begin(), held.end());
            if (std::adjacent_find(held.begin(), held.end()) != held.end())
            {
                duplicate_slot = true;
                break;
            }
        }
        if (duplicate_slot)
        {
            continue;
        }

        // Check single-population restriction for clones when K > 1 and
        // origins are tied to carriers' populations.
        std::vector<int> clone_pop(static_cast<std::size_t>(num_clones),
                                   Chain::no_population);
        bool pop_ok = true;
        if (num_pops > 1 and !params.free_origin)
        {
            for (int i = 0; i < num_samples and pop_ok; ++i)
            {
                for (const int cl : carried_draw[static_cast<std::size_t>(i)])
                {
                    int &cp = clone_pop[static_cast<std::size_t>(cl)];
                    if (cp == Chain::no_population)
                    {
                        cp = chain.z[i];
                    }
                    else if (cp != chain.z[i])
                    {
                        pop_ok = false;
                        break;
                    }
                }
            }
            if (!pop_ok)
            {
                continue;
            }
        }
        else if (num_pops == 1)
        {
            std::fill(clone_pop.begin(), clone_pop.end(), 0);
        }

        // Draw family partition over the live clones.
        family_draw.clear();
        num_families = 0;
        if (params.clone_families)
        {
            if (num_clones <= 1)
            {
                family_draw.assign(static_cast<std::size_t>(num_clones), 0);
                num_families = num_clones;
            }
            else
            {
                const double delta = chain.family_concentration_at(
                    num_clones,
                    static_cast<double>(chain.family_joining_rate));
                family_draw = sample_crp(sampler, num_clones, delta,
                                         num_families);
            }
            if (num_pops > 1 and !params.free_origin)
            {
                std::vector<int> fam_pop(static_cast<std::size_t>(num_families),
                                         Chain::no_population);
                for (int cl = 0; cl < num_clones and pop_ok; ++cl)
                {
                    const int g = family_draw[static_cast<std::size_t>(cl)];
                    int &fp = fam_pop[static_cast<std::size_t>(g)];
                    if (fp == Chain::no_population)
                    {
                        fp = clone_pop[static_cast<std::size_t>(cl)];
                    }
                    else if (fp != clone_pop[static_cast<std::size_t>(cl)])
                    {
                        pop_ok = false;
                        break;
                    }
                }
                if (!pop_ok)
                {
                    continue;
                }
            }
        }

        accepted_draw = true;
        break;
    }

    if (!accepted_draw)
    {
        if (strict_exact)
        {
            throw std::runtime_error(
                "exact prior rejection sampling exceeded limit (" +
                std::to_string(rejection_limit) + " attempts)");
        }
        for (auto &held : carried_draw)
        {
            held.clear();
        }
        family_draw.clear();
        num_clones = 0;
        num_families = 0;
    }

    // 3. Populate clone metadata, family metadata, and exact founders.
    if (params.clone_sharing)
    {
        chain.families_held_ = false;
        chain.carried_clones = carried_draw;
        chain.clones_.assign(static_cast<std::size_t>(num_clones),
                             Chain::CloneMeta{});
        chain.clone_founders.assign(
            static_cast<std::size_t>(num_clones),
            std::vector<int>(static_cast<std::size_t>(num_loci), 0));
        chain.families_.clear();
        chain.family_members_.clear();

        for (int i = 0; i < num_samples; ++i)
        {
            for (const int cl : chain.carried_clones[i])
            {
                ++chain.clones_[static_cast<std::size_t>(cl)].carriers;
                if (!params.free_origin)
                {
                    chain.clones_[static_cast<std::size_t>(cl)].population =
                        chain.z[i];
                }
            }
        }

        if (params.clone_families)
        {
            if (!fix_scenario and params.group_parents == 0)
            {
                const float u = sampler.sample_beta(params.group_drift_alpha,
                                                    params.group_drift_beta,
                                                    min_sampled, max_fraction);
                chain.urn_law.drift =
                    params.group_drift_min +
                    (params.group_drift_max - params.group_drift_min) * u;
            }
            chain.families_.assign(static_cast<std::size_t>(num_families),
                                   Chain::FamilyMeta{});
            for (int g = 0; g < num_families; ++g)
            {
                if (params.free_origin)
                {
                    chain.families_[static_cast<std::size_t>(g)].population =
                        sampler.sample_random_int(0, num_pops - 1);
                }
                if (chain.likeness_active())
                {
                    if (!chain.likeness_points_.empty())
                    {
                        std::vector<double> probs(
                            chain.likeness_point_log_prior_.size());
                        for (std::size_t j = 0; j < probs.size(); ++j)
                        {
                            probs[j] =
                                std::exp(chain.likeness_point_log_prior_[j]);
                        }
                        const int pick =
                            sample_categorical_double(sampler, probs);
                        chain.families_[static_cast<std::size_t>(g)].likeness =
                            chain.likeness_points_[static_cast<std::size_t>(
                                pick)];
                    }
                    else
                    {
                        chain.families_[static_cast<std::size_t>(g)].likeness =
                            static_cast<double>(sampler.sample_beta(
                                params.parent_likeness_alpha,
                                params.parent_likeness_beta, min_sampled,
                                max_fraction));
                    }
                }
            }
            for (int cl = 0; cl < num_clones; ++cl)
            {
                const int g = family_draw[static_cast<std::size_t>(cl)];
                chain.clones_[static_cast<std::size_t>(cl)].family = g;
                ++chain.families_[static_cast<std::size_t>(g)].clones;
                if (params.free_origin)
                {
                    chain.clones_[static_cast<std::size_t>(cl)].population =
                        chain.families_[static_cast<std::size_t>(g)].population;
                }
                else
                {
                    chain.families_[static_cast<std::size_t>(g)].population =
                        chain.clones_[static_cast<std::size_t>(cl)].population;
                }
            }

            // Descent shares.
            if (chain.descent_active())
            {
                chain.partial_member_rate = sampler.sample_beta(
                    params.descent_share_alpha, params.descent_share_beta,
                    min_sampled, max_fraction);
                for (int cl = 0; cl < num_clones; ++cl)
                {
                    if (sampler.sample_unif() < chain.partial_member_rate)
                    {
                        chain.clones_[static_cast<std::size_t>(cl)].descent =
                            sampler.sample_random_int(1, params.descent_levels);
                    }
                    else
                    {
                        chain.clones_[static_cast<std::size_t>(cl)].descent =
                            Chain::full_member_descent;
                    }
                }
            }

            // Outcross blocks among partial members of each family.
            if (chain.outcross_active())
            {
                int next_outcross = 1;
                for (int g = 0; g < num_families; ++g)
                {
                    std::vector<int> partial;
                    for (int cl = 0; cl < num_clones; ++cl)
                    {
                        if (chain.clones_[static_cast<std::size_t>(cl)]
                                    .family == g and
                            chain.clones_[static_cast<std::size_t>(cl)]
                                .is_partial())
                        {
                            partial.push_back(cl);
                        }
                    }
                    if (partial.size() < 2)
                    {
                        continue;
                    }
                    int n_blocks = 0;
                    const auto blocks = sample_crp(
                        sampler, static_cast<int>(partial.size()),
                        static_cast<double>(params.outcross_concentration),
                        n_blocks);
                    std::vector<int> block_counts(
                        static_cast<std::size_t>(n_blocks), 0);
                    for (const int b : blocks)
                    {
                        ++block_counts[static_cast<std::size_t>(b)];
                    }
                    std::vector<int> block_id(
                        static_cast<std::size_t>(n_blocks), Chain::no_outcross);
                    for (int b = 0; b < n_blocks; ++b)
                    {
                        if (block_counts[static_cast<std::size_t>(b)] >= 2)
                        {
                            block_id[static_cast<std::size_t>(b)] =
                                next_outcross++;
                        }
                    }
                    for (std::size_t j = 0; j < partial.size(); ++j)
                    {
                        chain.clones_[static_cast<std::size_t>(partial[j])]
                            .outcross =
                            block_id[static_cast<std::size_t>(blocks[j])];
                    }
                }
            }

            // Outsider origins under two_origins.
            if (chain.two_origins())
            {
                chain.outsider_local_rate = sampler.sample_beta(
                    params.outsider_local_alpha, params.outsider_local_beta,
                    min_sampled, max_fraction);
                auto pick_outsider = [&](int origin) {
                    if (sampler.sample_unif() < chain.outsider_local_rate)
                    {
                        return origin;
                    }
                    int other = sampler.sample_random_int(0, num_pops - 2);
                    if (other >= origin)
                    {
                        ++other;
                    }
                    return other;
                };
                std::map<int, int> outcross_outsider;
                for (int cl = 0; cl < num_clones; ++cl)
                {
                    auto &meta = chain.clones_[static_cast<std::size_t>(cl)];
                    if (meta.in_outcross())
                    {
                        auto it = outcross_outsider.find(meta.outcross);
                        if (it == outcross_outsider.end())
                        {
                            const int site = pick_outsider(meta.population);
                            outcross_outsider[meta.outcross] = site;
                            meta.outsider = site;
                        }
                        else
                        {
                            meta.outsider = it->second;
                        }
                    }
                    else
                    {
                        meta.outsider = pick_outsider(meta.population);
                    }
                }
            }

            // Parent sides under two parents.
            if (chain.sides_active())
            {
                chain.member_side_rate = sampler.sample_beta(
                    params.member_side_alpha, params.member_side_beta,
                    min_sampled, max_fraction);
                chain.partial_side_rate = sampler.sample_beta(
                    params.partial_side_alpha, params.partial_side_beta,
                    min_sampled, max_fraction);
                const double zeta = static_cast<double>(chain.member_side_rate);
                std::map<int, Chain::ParentSide> outcross_side;
                for (int g = 0; g < num_families; ++g)
                {
                    std::vector<int> members;
                    for (int cl = 0; cl < num_clones; ++cl)
                    {
                        auto const &meta =
                            chain.clones_[static_cast<std::size_t>(cl)];
                        if (meta.family == g and !meta.is_partial())
                        {
                            members.push_back(cl);
                        }
                    }
                    const int n = static_cast<int>(members.size());
                    if (n > 0)
                    {
                        std::vector<double> w(3, 0.0);
                        w[0] = std::pow(1.0 - zeta, n);
                        w[1] = n * zeta * std::pow(1.0 - zeta, n - 1);
                        w[2] =
                            n >= 2
                                ? n * (n - 1) * (0.25 * zeta * zeta) *
                                      std::pow(1.0 - zeta, n - 2)
                                : 0.0;
                        const int config = sample_categorical_double(sampler, w);
                        sampler.shuffle_vec(members);
                        if (config == 1)
                        {
                            const int s = sampler.sample_random_int(1, 2);
                            chain.clones_[static_cast<std::size_t>(members[0])]
                                .side = Chain::parent_side(s);
                        }
                        else if (config == 2)
                        {
                            chain.clones_[static_cast<std::size_t>(members[0])]
                                .side = Chain::ParentSide::Parent1;
                            chain.clones_[static_cast<std::size_t>(members[1])]
                                .side = Chain::ParentSide::Parent2;
                        }
                    }
                    for (int cl = 0; cl < num_clones; ++cl)
                    {
                        auto &meta =
                            chain.clones_[static_cast<std::size_t>(cl)];
                        if (meta.family != g or !meta.is_partial())
                        {
                            continue;
                        }
                        if (meta.in_outcross())
                        {
                            auto it = outcross_side.find(meta.outcross);
                            if (it == outcross_side.end())
                            {
                                const Chain::ParentSide s =
                                    (sampler.sample_unif() <
                                     chain.partial_side_rate)
                                        ? Chain::parent_side(
                                              sampler.sample_random_int(1, 2))
                                        : Chain::ParentSide::Any;
                                outcross_side[meta.outcross] = s;
                                meta.side = s;
                            }
                            else
                            {
                                meta.side = it->second;
                            }
                        }
                        else
                        {
                            meta.side =
                                (sampler.sample_unif() <
                                 chain.partial_side_rate)
                                    ? Chain::parent_side(
                                          sampler.sample_random_int(1, 2))
                                    : Chain::ParentSide::Any;
                        }
                    }
                }
            }

            // Draw founders at every locus under each family's founder law.
            std::vector<std::vector<int>> fam_members(
                static_cast<std::size_t>(num_families));
            for (int cl = 0; cl < num_clones; ++cl)
            {
                fam_members[static_cast<std::size_t>(
                                chain.clones_[static_cast<std::size_t>(cl)]
                                    .family)]
                    .push_back(cl);
            }
            for (int l = 0; l < num_loci; ++l)
            {
                for (int g = 0; g < num_families; ++g)
                {
                    auto const &members =
                        fam_members[static_cast<std::size_t>(g)];
                    if (members.empty())
                    {
                        continue;
                    }
                    const int pop =
                        chain.families_[static_cast<std::size_t>(g)].population;
                    auto const &table = chain.p[pop][l];
                    if (members.size() == 1 and !chain.two_origins())
                    {
                        chain.clone_founders[static_cast<std::size_t>(
                            members[0])][l] = sampler.sample_categorical(table);
                        continue;
                    }
                    if (params.group_parents == 0)
                    {
                        if (members.size() == 1)
                        {
                            chain.clone_founders[static_cast<std::size_t>(
                                members[0])][l] =
                                sampler.sample_categorical(table);
                        }
                        else
                        {
                            constexpr double min_urn_alpha = 1e-100;
                            const double theta =
                                static_cast<double>(chain.urn_law.theta());
                            auto const &log_table = chain.log_p[pop][l];
                            std::vector<double> alpha(log_table.size());
                            for (std::size_t a = 0; a < log_table.size(); ++a)
                            {
                                alpha[a] = std::max(
                                    theta * std::exp(log_table[a]),
                                    min_urn_alpha);
                            }
                            std::vector<double> log_q;
                            sampler.sample_log_dirichlet(alpha, log_q);
                            std::vector<float> q_lin(log_q.size());
                            for (std::size_t a = 0; a < log_q.size(); ++a)
                            {
                                q_lin[a] =
                                    static_cast<float>(std::exp(log_q[a]));
                            }
                            for (const int cl : members)
                            {
                                chain.clone_founders[static_cast<std::size_t>(
                                    cl)][l] = sampler.sample_categorical(q_lin);
                            }
                        }
                        continue;
                    }
                    // Parent law (group_parents = 2 or 3).
                    const int n_parents = params.group_parents;
                    std::vector<int> parents(
                        static_cast<std::size_t>(n_parents));
                    for (int m_i = 0; m_i < n_parents; ++m_i)
                    {
                        parents[static_cast<std::size_t>(m_i)] =
                            sampler.sample_categorical(table);
                    }
                    if (n_parents == 2 and
                        static_cast<double>(sampler.sample_unif()) <
                            chain.families_[static_cast<std::size_t>(g)]
                                .likeness)
                    {
                        parents[1] = parents[0];
                    }
                    // Outcross shared alleles per outcross block at this locus.
                    std::map<int, std::pair<int, int>> outcross_alleles;
                    for (const int cl : members)
                    {
                        auto const &meta =
                            chain.clones_[static_cast<std::size_t>(cl)];
                        const int fresh_site =
                            chain.two_origins() ? meta.outsider : pop;
                        auto const &fresh_table = chain.p[fresh_site][l];
                        if (meta.in_outcross())
                        {
                            auto it = outcross_alleles.find(meta.outcross);
                            if (it == outcross_alleles.end())
                            {
                                const int p_idx =
                                    meta.side == Chain::ParentSide::Any
                                        ? sampler.sample_random_int(
                                              0, n_parents - 1)
                                        : (Chain::side_index(meta.side) - 1);
                                const int u_allele =
                                    parents[static_cast<std::size_t>(p_idx)];
                                const int x_allele =
                                    sampler.sample_categorical(fresh_table);
                                it = outcross_alleles
                                         .emplace(meta.outcross,
                                                  std::make_pair(u_allele,
                                                                 x_allele))
                                         .first;
                            }
                            const int inherited =
                                sampler.sample_unif() < 0.5f
                                    ? it->second.first
                                    : it->second.second;
                            chain.clone_founders[static_cast<std::size_t>(cl)]
                                                [l] =
                                (static_cast<double>(sampler.sample_unif()) <
                                 params.parent_mismatch_rate)
                                    ? sampler.sample_categorical(table)
                                    : inherited;
                        }
                        else
                        {
                            const double share =
                                chain.descent_active()
                                    ? chain.descent_share_of(cl)
                                    : (1.0 - params.parent_mismatch_rate);
                            if (static_cast<double>(sampler.sample_unif()) >
                                share)
                            {
                                chain.clone_founders[static_cast<std::size_t>(
                                    cl)][l] =
                                    sampler.sample_categorical(fresh_table);
                            }
                            else
                            {
                                const int p_idx =
                                    meta.side == Chain::ParentSide::Any
                                        ? sampler.sample_random_int(
                                              0, n_parents - 1)
                                        : (Chain::side_index(meta.side) - 1);
                                chain.clone_founders[static_cast<std::size_t>(
                                    cl)][l] =
                                    parents[static_cast<std::size_t>(p_idx)];
                            }
                        }
                    }
                }
            }
        }
        else
        {
            // Clone sharing without families: independent founders from each
            // clone's population table.
            for (int cl = 0; cl < num_clones; ++cl)
            {
                const int pop =
                    params.free_origin
                        ? sampler.sample_random_int(0, num_pops - 1)
                        : chain.clones_[static_cast<std::size_t>(cl)]
                              .population;
                chain.clones_[static_cast<std::size_t>(cl)].population = pop;
                for (int l = 0; l < num_loci; ++l)
                {
                    chain.clone_founders[static_cast<std::size_t>(cl)][l] =
                        sampler.sample_categorical(chain.p[pop][l]);
                }
            }
        }
    }

    // 4. Draw latent genotypes from the exact forward transmission process
    //    P(g | theta) at every observed cell.
    for (int l = 0; l < num_loci; ++l)
    {
        for (int i = 0; i < num_samples; ++i)
        {
            sample_latent_from_prior(chain, i, l,
                                     chain.latent_genotypes_new[l][i]);
            chain.latent_genotypes_old[l][i] =
                chain.latent_genotypes_new[l][i];
        }
    }

    // 5. Rebuild all caches and totals cleanly.
    chain.canonicalize();
    return accepted_draw;
}

SmcSingleResult SmcEngine::run_single(GenotypingData const &genotyping_data,
                                      Parameters const &params,
                                      SmcConfig const &cfg,
                                      std::uint32_t replicate_seed)
{
    const auto t0 = std::chrono::steady_clock::now();
    const int n_particles = std::max(2, cfg.num_particles);
    const double alpha_ess =
        std::clamp(cfg.ess_fraction, SmcConfig::min_ess_fraction,
                   SmcConfig::max_ess_fraction);
    const int rejuv_sweeps = std::max(1, cfg.rejuv_sweeps);
    const int max_stages = std::max(1, cfg.max_stages);
    const int n_threads = std::max(1, cfg.num_threads);
    const bool skip_latents =
        move_is_skipped(cfg.skipped_moves, "latent_genotypes");
    const bool do_split_merge =
        params.num_populations > 1 and !params.fixed_labels and
        params.split_merge_interval > 0 and
        !move_is_skipped(cfg.skipped_moves, "split_merge");

    // Step 0: initialize P particles at beta = 0 from exact prior draws.
    std::vector<std::unique_ptr<Chain>> built(
        static_cast<std::size_t>(n_particles));
    std::vector<double> obs_llik(static_cast<std::size_t>(n_particles),
                                 smc_neg_inf);
    std::string init_error;

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(n_threads) if (n_threads > 1)
#endif
    for (int p = 0; p < n_particles; ++p)
    {
        try
        {
            auto ch = std::make_unique<Chain>(
                genotyping_data, params, 0.0f,
                smc_particle_seed(replicate_seed, 0, p));
            ch->set_temper_obs_only(true);
            if (!cfg.heuristic_init)
            {
                draw_from_exact_prior(
                    *ch, cfg.strict_exact_prior,
                    cfg.fixed_scenario.active ? &cfg.fixed_scenario : nullptr);
            }
            else
            {
                ch->families_held_ = false;
                ch->canonicalize();
            }
            obs_llik[static_cast<std::size_t>(p)] = ch->accepted_obs_llik();
            built[static_cast<std::size_t>(p)] = std::move(ch);
        }
        catch (std::exception const &e)
        {
#ifdef _OPENMP
#pragma omp critical
#endif
            if (init_error.empty())
            {
                init_error = e.what();
            }
        }
    }
    if (!init_error.empty())
    {
        Rcpp::stop("%s", init_error.c_str());
    }

    std::vector<Chain> particles;
    particles.reserve(static_cast<std::size_t>(n_particles));
    for (int p = 0; p < n_particles; ++p)
    {
        particles.push_back(std::move(*built[static_cast<std::size_t>(p)]));
    }

    SmcSingleResult res;
    res.log_z = 0.0;
    double beta = 0.0;
    std::vector<double> weights(static_cast<std::size_t>(n_particles), 0.0);
    std::vector<int> parents(static_cast<std::size_t>(n_particles), 0);
    std::vector<int> root_ancestors(static_cast<std::size_t>(n_particles));
    std::iota(root_ancestors.begin(), root_ancestors.end(), 0);

    for (int stage = 1; stage <= max_stages and beta < 1.0 - smc_beta_tol;
         ++stage)
    {
        double ll_max = smc_neg_inf;
        for (int p = 0; p < n_particles; ++p)
        {
            const double v = obs_llik[static_cast<std::size_t>(p)];
            if (std::isfinite(v) and v > ll_max)
            {
                ll_max = v;
            }
        }
        if (ll_max == smc_neg_inf)
        {
            res.log_z = smc_neg_inf;
            res.nonfinite_exit = true;
            break;
        }

        auto calc_ess = [&](double db) -> double {
            double sw = 0.0;
            double sw2 = 0.0;
            for (int p = 0; p < n_particles; ++p)
            {
                const double v = obs_llik[static_cast<std::size_t>(p)];
                if (!std::isfinite(v))
                {
                    continue;
                }
                const double w = std::exp(db * (v - ll_max));
                sw += w;
                sw2 += w * w;
            }
            return sw2 > 0.0 ? (sw * sw) / sw2 : 0.0;
        };

        const double rem = 1.0 - beta;
        double dbeta = rem;
        const double target_ess = alpha_ess * static_cast<double>(n_particles);
        if (calc_ess(rem) < target_ess)
        {
            if (stage < max_stages)
            {
                double lo = 0.0;
                double hi = rem;
                for (int it = 0; it < smc_bisection_iters; ++it)
                {
                    const double mid = 0.5 * (lo + hi);
                    if (calc_ess(mid) >= target_ess)
                    {
                        lo = mid;
                    }
                    else
                    {
                        hi = mid;
                    }
                }
                dbeta = std::max(lo, smc_min_delta_beta);
                if (beta + dbeta > 1.0)
                {
                    dbeta = rem;
                }
            }
            else
            {
                res.hit_max_stages = true;
            }
        }

        // Round the next temperature to float before forming dbeta so the
        // incremental log-weight and rejuvenation kernel target agree exactly.
        float beta_next_f = static_cast<float>(std::min(1.0, beta + dbeta));
        if (beta_next_f <= static_cast<float>(beta))
        {
            beta_next_f = std::nextafter(static_cast<float>(beta), 1.0f);
        }
        if (1.0 - static_cast<double>(beta_next_f) <= smc_beta_tol)
        {
            beta_next_f = 1.0f;
        }
        dbeta = static_cast<double>(beta_next_f) - beta;

        // Exact incremental marginal log-likelihood.
        double sum_w = 0.0;
        double sum_w2 = 0.0;
        for (int p = 0; p < n_particles; ++p)
        {
            const double v = obs_llik[static_cast<std::size_t>(p)];
            const double w =
                std::isfinite(v) ? std::exp(dbeta * (v - ll_max)) : 0.0;
            weights[static_cast<std::size_t>(p)] = w;
            sum_w += w;
            sum_w2 += w * w;
        }
        const double stage_ess = sum_w2 > 0.0 ? (sum_w * sum_w) / sum_w2 : 0.0;
        res.log_z += dbeta * ll_max + std::log(sum_w) -
                     std::log(static_cast<double>(n_particles));
        beta = static_cast<double>(beta_next_f);
        res.n_stages = stage;
        res.betas.push_back(beta);
        res.ess_trace.push_back(stage_ess);

        // Systematic resampling.
        const double inv_sw = 1.0 / sum_w;
        Sampler resampler(smc_resample_seed(replicate_seed, stage));
        const double u0 = static_cast<double>(resampler.sample_unif()) /
                          static_cast<double>(n_particles);
        double cdf = weights[0] * inv_sw;
        int idx = 0;
        std::vector<char> seen_parent(static_cast<std::size_t>(n_particles), 0);
        int unique_parents = 0;
        for (int k = 0; k < n_particles; ++k)
        {
            const double target =
                u0 +
                static_cast<double>(k) / static_cast<double>(n_particles);
            while (cdf < target and idx < n_particles - 1)
            {
                ++idx;
                cdf += weights[static_cast<std::size_t>(idx)] * inv_sw;
            }
            parents[static_cast<std::size_t>(k)] = idx;
            if (!seen_parent[static_cast<std::size_t>(idx)])
            {
                seen_parent[static_cast<std::size_t>(idx)] = 1;
                ++unique_parents;
            }
        }
        res.unique_ancestors_trace.push_back(unique_parents);

        std::vector<int> next_roots(static_cast<std::size_t>(n_particles));
        std::vector<Chain> next_particles;
        next_particles.reserve(static_cast<std::size_t>(n_particles));
        for (int k = 0; k < n_particles; ++k)
        {
            const int src = parents[static_cast<std::size_t>(k)];
            next_roots[static_cast<std::size_t>(k)] =
                root_ancestors[static_cast<std::size_t>(src)];
            next_particles.push_back(
                particles[static_cast<std::size_t>(src)]);
        }
        particles.swap(next_particles);
        root_ancestors.swap(next_roots);

        // Rejuvenate every particle at temperature beta with independent
        // deterministic RNG streams and frozen proposal scales.
        const float rejuv_beta =
            (cfg.rejuv_temp_scale == 1.0)
                ? beta_next_f
                : static_cast<float>(std::max(0.0, beta * cfg.rejuv_temp_scale));
        const int base_step = params.burnin + (stage - 1) * rejuv_sweeps;
        const bool run_prior_latent = !skip_latents and beta < 1.0 - smc_beta_tol;

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(n_threads) if (n_threads > 1)
#endif
        for (int p = 0; p < n_particles; ++p)
        {
            Chain &ch = particles[static_cast<std::size_t>(p)];
            ch.reseed(smc_particle_seed(replicate_seed, stage, p));
            ch.set_temp(rejuv_beta);
            ch.resync_totals();
            for (int r = 0; r < rejuv_sweeps; ++r)
            {
                if (run_prior_latent)
                {
                    update_latent_genotypes_from_prior(ch);
                }
                MCMC::sweep_chain(ch, params, cfg.skipped_moves, base_step + r,
                                  MCMC::SweepPhase::Sampling, do_split_merge);
            }
            obs_llik[static_cast<std::size_t>(p)] = ch.accepted_obs_llik();
        }
        res.total_sweeps += n_particles * rejuv_sweeps;
    }

    if (!res.nonfinite_exit and beta < 1.0 - smc_beta_tol)
    {
        res.hit_max_stages = true;
    }
    res.unique_ancestors_final = res.unique_ancestors_trace.empty()
                                     ? n_particles
                                     : res.unique_ancestors_trace.back();
    res.particles = std::move(particles);
    res.runtime_seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - t0)
            .count();
    return res;
}

/// Adaptive-tempering SMC validation oracle.
/// Initializes `num_particles` Chain particles from exact generative prior
/// draws at beta = 0, adapts the observation temperature beta: 0 -> 1 by ESS
/// bisection, resamples systematically, and rejuvenates each particle with
/// `rejuv_sweeps` strictly invariant MOIRE sweeps. Returns marginal
/// log-likelihood `log_z`, SE, schedule traces, and posterior summaries.
// [[Rcpp::export]]
Rcpp::List smc_oracle_probe(
    Rcpp::List args, int num_particles = 256, int rejuv_sweeps = 5,
    double ess_fraction = 0.5, int replicates = 1, int num_threads = 1,
    Rcpp::CharacterVector skip = Rcpp::CharacterVector::create(),
    double rejuv_temp_scale = 1.0, std::string init_mode = "exact_prior",
    Rcpp::Nullable<Rcpp::List> fixed_scenario = R_NilValue,
    int max_stages = 250)
{
    if (num_particles < 2)
    {
        Rcpp::stop("`num_particles` must be at least 2");
    }
    if (rejuv_sweeps < 1)
    {
        Rcpp::stop("`rejuv_sweeps` must be at least 1");
    }
    if (replicates < 1)
    {
        Rcpp::stop("`replicates` must be at least 1");
    }
    if (init_mode != "exact_prior" and init_mode != "heuristic")
    {
        Rcpp::stop("`init_mode` must be \"exact_prior\" or \"heuristic\"");
    }

    Parameters params(args);
    if (params.marginalize_latents or params.freq_use_nuts or
        params.site_field_use_nuts or params.within_host_use_nuts)
    {
        Rcpp::stop("SMC observation-only tempering does not support "
                   "`marginalize_latents`, `freq_sampler = \"nuts\"`, "
                   "`site_field_sampler = \"nuts\"`, or "
                   "`within_host_sampler = \"nuts\"`");
    }
    GenotypingData genotyping_data(args);

    SmcConfig cfg;
    cfg.num_particles = num_particles;
    cfg.rejuv_sweeps = rejuv_sweeps;
    cfg.ess_fraction = ess_fraction;
    cfg.max_stages = max_stages;
    cfg.num_threads = std::max(1, num_threads);
    cfg.strict_exact_prior = true;
    cfg.heuristic_init = (init_mode == "heuristic");
    cfg.rejuv_temp_scale = rejuv_temp_scale;
    cfg.skipped_moves = Rcpp::as<std::vector<std::string>>(skip);
    if (fixed_scenario.isNotNull())
    {
        cfg.fixed_scenario = parse_fixed_scenario(Rcpp::List(fixed_scenario),
                                                  params, genotyping_data);
    }

    std::vector<double> lz_reps(static_cast<std::size_t>(replicates));
    SmcSingleResult last_res;
    double total_runtime = 0.0;
    int total_sweeps_all = 0;
    bool any_hit_max_stages = false;
    bool any_nonfinite_exit = false;

    for (int r = 0; r < replicates; ++r)
    {
        const std::uint32_t rep_seed =
            (replicates == 1) ? params.seed
                              : smc_replicate_seed(params.seed, r);
        last_res =
            SmcEngine::run_single(genotyping_data, params, cfg, rep_seed);
        lz_reps[static_cast<std::size_t>(r)] = last_res.log_z;
        total_runtime += last_res.runtime_seconds;
        total_sweeps_all += last_res.total_sweeps;
        any_hit_max_stages = any_hit_max_stages or last_res.hit_max_stages;
        any_nonfinite_exit = any_nonfinite_exit or last_res.nonfinite_exit;
    }

    // Pool log_z across replicates via log-mean-exp (unbiased for Z).
    double log_z = smc_neg_inf;
    const double peak = *std::max_element(lz_reps.begin(), lz_reps.end());
    if (std::isfinite(peak))
    {
        double sum_exp = 0.0;
        for (const double v : lz_reps)
        {
            if (std::isfinite(v))
            {
                sum_exp += std::exp(v - peak);
            }
        }
        log_z = peak + std::log(sum_exp) -
                std::log(static_cast<double>(replicates));
    }

    double log_z_se = NA_REAL;
    if (replicates >= 2)
    {
        double mean_lz = 0.0;
        for (const double v : lz_reps)
        {
            mean_lz += v;
        }
        mean_lz /= static_cast<double>(replicates);
        double var_lz = 0.0;
        for (const double v : lz_reps)
        {
            const double d = v - mean_lz;
            var_lz += d * d;
        }
        var_lz /= static_cast<double>(replicates - 1);
        log_z_se = std::sqrt(var_lz / static_cast<double>(replicates));
    }
    else
    {
        // Stepping-stone asymptotic variance approximation from per-stage ESS.
        double var_acc = 0.0;
        const double inv_p = 1.0 / static_cast<double>(num_particles);
        for (const double ess : last_res.ess_trace)
        {
            if (ess > 0.0)
            {
                var_acc += std::max(0.0, 1.0 / ess - inv_p);
            }
        }
        log_z_se = std::sqrt(var_acc);
    }

    // Posterior particle summaries from the final unweighted particle cloud.
    const auto &parts = last_res.particles;
    const int n_p = static_cast<int>(parts.size());
    const int num_samples = static_cast<int>(genotyping_data.num_samples);
    const int num_coi_groups =
        params.population_coi ? params.num_populations : 1;

    Rcpp::NumericVector final_llik(n_p);
    Rcpp::NumericVector final_prior(n_p);
    Rcpp::NumericVector final_obs_llik(n_p);
    Rcpp::NumericVector mean_coi(num_samples, 0.0);
    Rcpp::NumericVector var_coi(num_samples, 0.0);
    Rcpp::NumericVector mean_relatedness(num_samples, 0.0);
    Rcpp::NumericVector mean_lam_coi(num_coi_groups, 0.0);

    double mean_llik = 0.0;
    double mean_prior = 0.0;
    double mean_posterior = 0.0;

    for (int p = 0; p < n_p; ++p)
    {
        const Chain &ch = parts[static_cast<std::size_t>(p)];
        final_llik[p] = ch.llik;
        final_prior[p] = ch.prior;
        final_obs_llik[p] = ch.accepted_obs_llik();
        mean_llik += ch.llik;
        mean_prior += ch.prior;
        mean_posterior += ch.llik + ch.prior;
        for (int i = 0; i < num_samples; ++i)
        {
            mean_coi[i] += static_cast<double>(ch.m[i]);
            mean_relatedness[i] += static_cast<double>(ch.r[i]);
        }
        for (int g = 0; g < num_coi_groups; ++g)
        {
            mean_lam_coi[g] += static_cast<double>(ch.mean_coi[g]);
        }
    }
    const double inv_n = 1.0 / static_cast<double>(n_p);
    mean_llik *= inv_n;
    mean_prior *= inv_n;
    mean_posterior *= inv_n;
    for (int i = 0; i < num_samples; ++i)
    {
        mean_coi[i] *= inv_n;
        mean_relatedness[i] *= inv_n;
    }
    for (int g = 0; g < num_coi_groups; ++g)
    {
        mean_lam_coi[g] *= inv_n;
    }
    Rcpp::NumericVector mean_coi_se(num_samples, 0.0);
    for (int p = 0; p < n_p; ++p)
    {
        const Chain &ch = parts[static_cast<std::size_t>(p)];
        for (int i = 0; i < num_samples; ++i)
        {
            const double d = static_cast<double>(ch.m[i]) - mean_coi[i];
            var_coi[i] += d * d;
        }
    }
    for (int i = 0; i < num_samples; ++i)
    {
        mean_coi_se[i] =
            std::sqrt(var_coi[i] / std::max(1.0, static_cast<double>(n_p - 1)) *
                      inv_n);
    }

    Rcpp::List pop_summary = Rcpp::List::create();
    if (params.num_populations > 1)
    {
        double occupied_mean = 0.0;
        double largest_mean = 0.0;
        Rcpp::NumericMatrix co_assign(num_samples, num_samples);
        for (int p = 0; p < n_p; ++p)
        {
            const Chain &ch = parts[static_cast<std::size_t>(p)];
            std::vector<int> counts(
                static_cast<std::size_t>(params.num_populations), 0);
            for (int i = 0; i < num_samples; ++i)
            {
                ++counts[static_cast<std::size_t>(ch.z[i])];
                for (int j = 0; j < num_samples; ++j)
                {
                    if (ch.z[i] == ch.z[j])
                    {
                        co_assign(i, j) += inv_n;
                    }
                }
            }
            int occ = 0;
            int big = 0;
            for (const int cnt : counts)
            {
                occ += (cnt > 0);
                big = std::max(big, cnt);
            }
            occupied_mean += occ * inv_n;
            largest_mean += big * inv_n;
        }
        pop_summary = Rcpp::List::create(
            Rcpp::Named("occupied_populations_mean") = occupied_mean,
            Rcpp::Named("largest_population_mean") = largest_mean,
            Rcpp::Named("co_assignment") = co_assign);
    }

    Rcpp::List clone_summary = Rcpp::List::create();
    if (params.clone_sharing)
    {
        double mean_clones = 0.0;
        double mean_shared = 0.0;
        double mean_filled = 0.0;
        double mean_families_2plus = 0.0;
        double mean_in_families_2plus = 0.0;
        Rcpp::NumericMatrix co_clone(num_samples, num_samples);
        Rcpp::NumericMatrix co_family(num_samples, num_samples);

        for (int p = 0; p < n_p; ++p)
        {
            const Chain &ch = parts[static_cast<std::size_t>(p)];
            int n_cl = 0;
            int n_sh = 0;
            int n_fi = 0;
            for (std::size_t c = 0; c < ch.clones_.size(); ++c)
            {
                if (ch.clones_[c].is_live())
                {
                    ++n_cl;
                    n_fi += ch.clones_[c].carriers;
                    n_sh += ch.clones_[c].is_shared();
                }
            }
            mean_clones += n_cl * inv_n;
            mean_shared += n_sh * inv_n;
            mean_filled += n_fi * inv_n;
            if (params.clone_families)
            {
                int f2 = 0;
                int in_f2 = 0;
                for (auto const &fam : ch.families_)
                {
                    if (fam.clones >= 2)
                    {
                        ++f2;
                        in_f2 += fam.clones;
                    }
                }
                mean_families_2plus += f2 * inv_n;
                mean_in_families_2plus += in_f2 * inv_n;
            }
            for (int i = 0; i < num_samples; ++i)
            {
                auto const &ci = ch.carried_clones[i];
                for (int j = i; j < num_samples; ++j)
                {
                    auto const &cj = ch.carried_clones[j];
                    bool share_cl = false;
                    bool share_fam = false;
                    for (const int a : ci)
                    {
                        for (const int b : cj)
                        {
                            if (a == b)
                            {
                                share_cl = true;
                            }
                            if (params.clone_families and
                                ch.in_family(a) and ch.in_family(b) and
                                ch.clones_[a].family == ch.clones_[b].family)
                            {
                                share_fam = true;
                            }
                        }
                    }
                    if (share_cl)
                    {
                        co_clone(i, j) += inv_n;
                        if (i != j)
                        {
                            co_clone(j, i) += inv_n;
                        }
                    }
                    if (share_fam)
                    {
                        co_family(i, j) += inv_n;
                        if (i != j)
                        {
                            co_family(j, i) += inv_n;
                        }
                    }
                }
            }
        }
        clone_summary = Rcpp::List::create(
            Rcpp::Named("mean_clones") = mean_clones,
            Rcpp::Named("mean_shared_clones") = mean_shared,
            Rcpp::Named("mean_filled_slots") = mean_filled,
            Rcpp::Named("mean_families_2plus") = mean_families_2plus,
            Rcpp::Named("mean_clones_in_families_2plus") =
                mean_in_families_2plus,
            Rcpp::Named("co_clone") = co_clone,
            Rcpp::Named("co_family") = co_family);
    }

    Rcpp::List out = Rcpp::List::create(
        Rcpp::Named("log_z") = log_z, Rcpp::Named("log_z_se") = log_z_se,
        Rcpp::Named("log_z_replicates") = lz_reps,
        Rcpp::Named("n_stages") = last_res.n_stages,
        Rcpp::Named("betas") = last_res.betas,
        Rcpp::Named("ess_trace") = last_res.ess_trace,
        Rcpp::Named("unique_ancestors_trace") = last_res.unique_ancestors_trace,
        Rcpp::Named("total_sweeps") = total_sweeps_all,
        Rcpp::Named("runtime_seconds") = total_runtime,
        Rcpp::Named("mean_coi") = mean_coi,
        Rcpp::Named("mean_coi_se") = mean_coi_se,
        Rcpp::Named("mean_relatedness") = mean_relatedness,
        Rcpp::Named("mean_lam_coi") = mean_lam_coi,
        Rcpp::Named("mean_llik") = mean_llik,
        Rcpp::Named("mean_prior") = mean_prior,
        Rcpp::Named("mean_posterior") = mean_posterior,
        Rcpp::Named("final_llik") = final_llik,
        Rcpp::Named("final_prior") = final_prior,
        Rcpp::Named("final_obs_llik") = final_obs_llik,
        Rcpp::Named("population_summary") = pop_summary);
    out["clone_summary"] = clone_summary;
    out["hit_max_stages"] = any_hit_max_stages;
    out["nonfinite_exit"] = any_nonfinite_exit;
    return out;
}

Rcpp::List SmcEngine::run_prior_invariance(
    GenotypingData const &genotyping_data, Parameters const &params,
    int num_particles, int sweeps, int num_threads)
{
    constexpr int prior_summary_cols = 28;
    const auto fill_row = [&](Chain const &ch,
                              std::array<double, prior_summary_cols> &row) {
        row.fill(0.0);
        const int n_s = static_cast<int>(genotyping_data.num_samples);
        const double inv_s = 1.0 / static_cast<double>(std::max(1, n_s));

        double mean_m = 0.0;
        double mean_r = 0.0;
        double mean_b = 0.0;
        double mean_ep = 0.0;
        double mean_en = 0.0;
        for (int i = 0; i < n_s; ++i)
        {
            mean_m += ch.m[i];
            mean_r += ch.r[i];
            mean_b += params.co_transmission ? ch.b[i] : 0.0;
            mean_ep += ch.eps_pos[i];
            mean_en += ch.eps_neg[i];
        }
        row[0] = mean_m * inv_s;
        row[1] = ch.mean_coi[0];
        row[2] = mean_r * inv_s;
        row[3] = mean_b * inv_s;
        row[4] = params.co_transmission ? ch.psi : 0.0;
        row[5] = params.co_transmission ? ch.omega[0] : 0.0;
        row[6] = mean_ep * inv_s;
        row[7] = mean_en * inv_s;

        if (ch.obs_.has_evenness())
        {
            auto const &ev = ch.obs_.evenness();
            double log_k = 0.0;
            for (int i = 0; i < n_s; ++i)
            {
                log_k += std::log(static_cast<double>(ev.kappa[i]));
            }
            row[8] = log_k * inv_s;
            row[9] = ev.mu;
            row[10] = ev.sigma;
        }

        if (params.num_populations > 1)
        {
            std::vector<int> cnt(
                static_cast<std::size_t>(params.num_populations), 0);
            for (int i = 0; i < n_s; ++i)
            {
                ++cnt[static_cast<std::size_t>(ch.z[i])];
            }
            int occ = 0;
            for (const int c : cnt)
            {
                occ += (c > 0);
            }
            row[11] = occ;
            if (!params.site_field)
            {
                double dm = 0.0;
                for (int k = 0; k < params.num_populations; ++k)
                {
                    dm += ch.drift[k];
                }
                row[12] = dm / static_cast<double>(params.num_populations);
            }
        }

        if (params.site_field)
        {
            row[13] = ch.site_field_.variance;
            row[14] = std::log(ch.site_field_.length);
            row[15] = ch.site_field_.nugget;
        }

        if (params.clone_sharing)
        {
            int n_cl = 0;
            int n_sh = 0;
            int n_fi = 0;
            int n_part = 0;
            int n_oc = 0;
            int n_side = 0;
            for (std::size_t c = 0; c < ch.clones_.size(); ++c)
            {
                if (ch.clones_[c].is_live())
                {
                    ++n_cl;
                    n_fi += ch.clones_[c].carriers;
                    n_sh += ch.clones_[c].is_shared();
                    n_part += ch.clones_[c].is_partial();
                    n_oc += ch.clones_[c].in_outcross();
                    n_side += (ch.clones_[c].side != Chain::ParentSide::Any);
                }
            }
            row[16] = n_cl;
            row[17] = n_sh;
            row[18] = n_fi;
            row[19] = ch.clone_fill_rate;
            row[20] = ch.clone_concentration;
            row[21] = ch.founder_mismatch_rate;
            if (params.clone_families)
            {
                int f2 = 0;
                double like_sum = 0.0;
                int live_fam = 0;
                for (auto const &fam : ch.families_)
                {
                    if (fam.is_live())
                    {
                        ++live_fam;
                        like_sum += fam.likeness;
                        f2 += (fam.clones >= 2);
                    }
                }
                row[22] = f2;
                row[23] = n_part;
                row[24] = n_oc;
                row[25] = n_side;
                row[26] = live_fam > 0
                              ? like_sum / static_cast<double>(live_fam)
                              : 0.0;
            }
        }

        row[27] = ch.accepted_tx_llik();
    };

    const int n_threads = std::max(1, num_threads);
    const bool do_split_merge =
        params.num_populations > 1 and !params.fixed_labels and
        params.split_merge_interval > 0;
    const std::vector<std::string> no_skip;

    std::vector<std::array<double, prior_summary_cols>> before_rows(
        static_cast<std::size_t>(num_particles));
    std::vector<std::array<double, prior_summary_cols>> after_rows(
        static_cast<std::size_t>(num_particles));
    std::vector<char> finite_ok(static_cast<std::size_t>(num_particles), 1);
    std::string run_error;

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(n_threads) if (n_threads > 1)
#endif
    for (int p = 0; p < num_particles; ++p)
    {
        try
        {
            Chain ch(genotyping_data, params, 0.0f,
                     smc_particle_seed(params.seed, 0, p));
            ch.set_temper_obs_only(true);
            draw_from_exact_prior(ch, true, nullptr);
            fill_row(ch, before_rows[static_cast<std::size_t>(p)]);
            if (!std::isfinite(ch.accepted_tx_llik()) or
                !std::isfinite(ch.prior))
            {
                finite_ok[static_cast<std::size_t>(p)] = 0;
            }
            for (int s = 0; s < sweeps; ++s)
            {
                update_latent_genotypes_from_prior(ch);
                MCMC::sweep_chain(ch, params, no_skip, params.burnin + s,
                                  MCMC::SweepPhase::Sampling, do_split_merge);
            }
            fill_row(ch, after_rows[static_cast<std::size_t>(p)]);
            if (!std::isfinite(ch.accepted_tx_llik()) or
                !std::isfinite(ch.prior))
            {
                finite_ok[static_cast<std::size_t>(p)] = 0;
            }
        }
        catch (std::exception const &e)
        {
#ifdef _OPENMP
#pragma omp critical
#endif
            if (run_error.empty())
            {
                run_error = e.what();
            }
        }
    }
    if (!run_error.empty())
    {
        Rcpp::stop("%s", run_error.c_str());
    }

    const std::vector<std::string> col_names = {
        "mean_coi", "lam_coi", "mean_r", "mean_b", "psi", "omega",
        "mean_eps_pos", "mean_eps_neg", "mean_log_kappa", "kappa_mu",
        "kappa_sigma", "occupied_pops", "mean_drift", "sf_var", "sf_log_len",
        "sf_nugget", "n_clones", "n_shared", "n_filled", "clone_fill",
        "clone_conc", "founder_mismatch", "n_families_2plus", "n_partial",
        "n_outcross", "n_sided", "mean_likeness", "tx_llik"};

    Rcpp::NumericMatrix mat_before(num_particles, prior_summary_cols);
    Rcpp::NumericMatrix mat_after(num_particles, prior_summary_cols);
    bool all_finite = true;
    for (int p = 0; p < num_particles; ++p)
    {
        all_finite =
            all_finite and (finite_ok[static_cast<std::size_t>(p)] != 0);
        for (int c = 0; c < prior_summary_cols; ++c)
        {
            mat_before(p, c) = before_rows[static_cast<std::size_t>(p)][c];
            mat_after(p, c) = after_rows[static_cast<std::size_t>(p)][c];
        }
    }
    Rcpp::colnames(mat_before) = Rcpp::wrap(col_names);
    Rcpp::colnames(mat_after) = Rcpp::wrap(col_names);

    return Rcpp::List::create(Rcpp::Named("before") = mat_before,
                              Rcpp::Named("after") = mat_after,
                              Rcpp::Named("all_finite") = all_finite);
}

/// Prior-invariance probe at beta = 0 under observation-only tempering.
/// Draws `num_particles` independent states from SmcEngine::draw_from_exact_prior,
/// records parameter summaries before and after `sweeps` observation-only sweeps
/// at temp = 0 (frozen proposal scales). If the exact prior matches the kernel's
/// stationary distribution at beta = 0, `before` and `after` have identical
/// marginal distributions.
// [[Rcpp::export]]
Rcpp::List smc_prior_invariance_probe(Rcpp::List args, int num_particles = 256,
                                      int sweeps = 5, int num_threads = 1)
{
    if (num_particles < 2)
    {
        Rcpp::stop("`num_particles` must be at least 2");
    }
    if (sweeps < 1)
    {
        Rcpp::stop("`sweeps` must be at least 1");
    }
    Parameters params(args);
    if (params.marginalize_latents or params.freq_use_nuts or
        params.site_field_use_nuts or params.within_host_use_nuts)
    {
        Rcpp::stop("SMC observation-only tempering does not support "
                   "`marginalize_latents`, `freq_sampler = \"nuts\"`, "
                   "`site_field_sampler = \"nuts\"`, or "
                   "`within_host_sampler = \"nuts\"`");
    }
    GenotypingData genotyping_data(args);
    return SmcEngine::run_prior_invariance(genotyping_data, params,
                                           num_particles, sweeps, num_threads);
}
