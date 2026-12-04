#include "observation_state.h"

#include "genotyping_data.h"
#include "math_fast.h"
#include "parameters.h"
#include "sampler.h"

#include <algorithm>
#include <cmath>
#include <limits>

void ObservationState::reset(int num_samples, int num_loci)
{
    SampleObservation empty;
    empty.terms.assign(num_loci, ObservationErrorTerms{});
    live_.assign(num_samples, empty);
    saved_ = live_;
}

void ObservationState::compute(int sample, const SampleErrorState &state,
                               const GenotypingData &data)
{
    compute(sample, state, data, row_);
}

void ObservationState::compute(int sample, const SampleErrorState &state,
                               const GenotypingData &data,
                               std::vector<Observation> &row_scratch)
{
    SampleObservation &s = live_[sample];
    const std::size_t num_loci = data.num_loci;
    if (model_->uses_cache())
    {
        row_scratch.assign(num_loci, Observation{});
        for (std::size_t l = 0; l < num_loci; ++l)
        {
            if (data.is_missing(l, sample))
            {
                continue;
            }
            row_scratch[l] = data.get_observation(l, sample);
            row_scratch[l].locus = static_cast<int>(l);
        }
        model_->compute_sample_cache(state, GenotypingData::bucket_depths,
                                     row_scratch, s.cache);
    }
    for (std::size_t l = 0; l < num_loci; ++l)
    {
        Observation obs = data.get_observation(l, sample);
        obs.locus = static_cast<int>(l);
        s.terms[l] = model_->error_terms(state, obs, s.cache);
    }
}

// The scale that matters is around 1: below it a host is dominated by one
// strain, above it the strains are near equal.
void WithinHostEvenness::initialize(int num_samples, const Parameters &params,
                                    Sampler &sampler)
{
    mu = params.kappa_mu_mean;
    sigma = std::sqrt(params.kappa_sigma_scale /
                      std::max(1.0f, params.kappa_sigma_shape));
    kappa.clear();
    kappa.reserve(num_samples);
    for (int i = 0; i < num_samples; ++i)
    {
        kappa.push_back(std::exp(mu + sigma * (sampler.sample_unif() - .5f)));
    }
    accept.assign(num_samples, 0);
    proposal_var.assign(num_samples, .25f);
}

float WithinHostEvenness::log_prior(int sample) const
{
    const float k = kappa[sample];
    const float z = (std::log(k) - mu) / sigma;
    return -0.5f * z * z - std::log(sigma) - std::log(k);
}

// Both conjugate given log kappa: a normal mean under a normal prior and an
// inverse-gamma variance.
void WithinHostEvenness::update_hyper(const Parameters &params, Sampler &sampler)
{
    const int n = static_cast<int>(kappa.size());
    if (n == 0)
    {
        return;
    }
    double sum = 0.0;
    for (const float k : kappa)
    {
        sum += std::log(k);
    }

    const double prior_prec =
        1.0 / (params.kappa_mu_sd * params.kappa_mu_sd);
    const double data_prec = n / (sigma * sigma);
    const double post_var = 1.0 / (prior_prec + data_prec);
    const double post_mean =
        post_var * (prior_prec * params.kappa_mu_mean + sum / (sigma * sigma));
    mu = sampler.sample_normal(static_cast<float>(post_mean),
                               static_cast<float>(std::sqrt(post_var)));

    double ss = 0.0;
    for (const float k : kappa)
    {
        const double d = std::log(k) - mu;
        ss += d * d;
    }
    const double shape = params.kappa_sigma_shape + 0.5 * n;
    const double scale = params.kappa_sigma_scale + 0.5 * ss;
    // sigma^2 ~ InvGamma(shape, scale), drawn as the reciprocal of a gamma.
    const float precision =
        sampler.sample_gamma(static_cast<float>(shape),
                             static_cast<float>(1.0 / scale));
    sigma = std::sqrt(1.0f / std::max(precision, 1e-12f));
    sigma = std::min(std::max(sigma, 1e-3f), 10.0f);
}

namespace
{
inline int batch_of(int sample, const Parameters &params) noexcept
{
    if (params.num_batches <= 1 or
        static_cast<std::size_t>(sample) >= params.sample_batch.size())
    {
        return 0;
    }
    return std::clamp(params.sample_batch[sample], 0, params.num_batches - 1);
}

inline bool sample_has_density(int sample, const Parameters &params,
                               double &log_d) noexcept
{
    if (!params.has_parasite_density or
        static_cast<std::size_t>(sample) >= params.log_parasite_density.size())
    {
        return false;
    }
    const float v = params.log_parasite_density[sample];
    if (!std::isfinite(v))
    {
        return false;
    }
    log_d = static_cast<double>(v);
    return true;
}

constexpr float biomass_init_min = 1e-3f;
constexpr float biomass_init_max = 1e6f;
constexpr float eps_pos_hier_sigma_min = 1e-3f;
constexpr float eps_pos_hier_sigma_max = 10.0f;
}  // namespace

void TemplateBiomass::initialize(int num_samples, const Parameters &params,
                                 Sampler &sampler)
{
    const int n_batches = std::max(1, params.num_batches);
    log_alpha.assign(n_batches, params.biomass_calibration_mean);
    biomass.clear();
    biomass.reserve(num_samples);
    for (int i = 0; i < num_samples; ++i)
    {
        double log_d = 0.0;
        double center = static_cast<double>(params.biomass_prior_mean);
        double jitter = 0.5 * static_cast<double>(params.biomass_prior_sd);
        if (sample_has_density(i, params, log_d))
        {
            const int b = batch_of(i, params);
            center = static_cast<double>(log_alpha[b]) + log_d;
            jitter = 0.5 * static_cast<double>(params.biomass_residual_sd);
        }
        const double log_b =
            center + jitter * (static_cast<double>(sampler.sample_unif()) - 0.5);
        const float b_val = std::clamp(static_cast<float>(std::exp(log_b)),
                                       biomass_init_min, biomass_init_max);
        biomass.push_back(b_val);
    }
    accept.assign(num_samples, 0);
    proposal_var.assign(num_samples, 0.25f);
}

double TemplateBiomass::log_prior_log_scale(int sample, double log_b,
                                            const Parameters &params,
                                            double &d_log_b) const noexcept
{
    double log_d = 0.0;
    double mean = static_cast<double>(params.biomass_prior_mean);
    double sd = static_cast<double>(params.biomass_prior_sd);
    if (sample_has_density(sample, params, log_d))
    {
        const int b = batch_of(sample, params);
        mean = static_cast<double>(log_alpha[b]) + log_d;
        sd = static_cast<double>(params.biomass_residual_sd);
    }
    const double inv_s2 = 1.0 / (sd * sd);
    const double diff = log_b - mean;
    d_log_b = -diff * inv_s2;
    return -0.5 * diff * diff * inv_s2 - std::log(sd) - math_fast::half_log_2pi;
}

float TemplateBiomass::log_prior(int sample, const Parameters &params) const
{
    const double b = static_cast<double>(biomass[sample]);
    if (!(b > 0.0) or !std::isfinite(b))
    {
        return -std::numeric_limits<float>::infinity();
    }
    const double log_b = std::log(b);
    double d_unused = 0.0;
    return static_cast<float>(
        log_prior_log_scale(sample, log_b, params, d_unused) - log_b);
}

void TemplateBiomass::update_hyper(const Parameters &params, Sampler &sampler)
{
    if (!params.has_parasite_density)
    {
        return;
    }
    const int n_batches = std::max(1, params.num_batches);
    if (static_cast<int>(log_alpha.size()) != n_batches)
    {
        log_alpha.assign(n_batches, params.biomass_calibration_mean);
    }
    std::vector<double> sum_diff(n_batches, 0.0);
    std::vector<int> counts(n_batches, 0);
    const int n = static_cast<int>(biomass.size());
    for (int i = 0; i < n; ++i)
    {
        double log_d = 0.0;
        if (!sample_has_density(i, params, log_d))
        {
            continue;
        }
        const int b = batch_of(i, params);
        sum_diff[b] += std::log(static_cast<double>(biomass[i])) - log_d;
        ++counts[b];
    }
    const double prior_prec =
        1.0 / (static_cast<double>(params.biomass_calibration_sd) *
               static_cast<double>(params.biomass_calibration_sd));
    const double resid_prec =
        1.0 / (static_cast<double>(params.biomass_residual_sd) *
               static_cast<double>(params.biomass_residual_sd));
    const double mu0 = static_cast<double>(params.biomass_calibration_mean);
    for (int b = 0; b < n_batches; ++b)
    {
        const double post_prec =
            prior_prec + static_cast<double>(counts[b]) * resid_prec;
        const double post_var = 1.0 / post_prec;
        const double post_mean =
            post_var * (prior_prec * mu0 + resid_prec * sum_diff[b]);
        log_alpha[b] = sampler.sample_normal(
            static_cast<float>(post_mean),
            static_cast<float>(std::sqrt(post_var)));
    }
}

void EpsPosHierarchy::initialize(const Parameters &params, Sampler &sampler)
{
    const int n_batches = std::max(1, params.num_batches);
    mu.assign(n_batches, params.eps_pos_hier_mu0);
    beta = 0.0f;
    sigma = std::sqrt(params.eps_pos_hier_sigma_scale /
                      std::max(1.0f, params.eps_pos_hier_sigma_shape));
    sigma = std::clamp(sigma, eps_pos_hier_sigma_min, eps_pos_hier_sigma_max);
    (void)sampler;
}

double EpsPosHierarchy::mean_for(int sample,
                                 const Parameters &params) const noexcept
{
    const int b = batch_of(sample, params);
    const double mu_b =
        (static_cast<std::size_t>(b) < mu.size())
            ? static_cast<double>(mu[b])
            : static_cast<double>(params.eps_pos_hier_mu0);
    const double x =
        (static_cast<std::size_t>(sample) < params.centered_log_density.size())
            ? static_cast<double>(params.centered_log_density[sample])
            : 0.0;
    return mu_b + static_cast<double>(beta) * x;
}

double EpsPosHierarchy::log_prior_logit_scale(int sample, double u_ep,
                                              const Parameters &params,
                                              double &d_u_ep) const noexcept
{
    const double m = mean_for(sample, params);
    const double sd = static_cast<double>(sigma);
    const double inv_s2 = 1.0 / (sd * sd);
    const double diff = u_ep - m;
    d_u_ep = -diff * inv_s2;
    return -0.5 * diff * diff * inv_s2 - std::log(sd) - math_fast::half_log_2pi;
}

float EpsPosHierarchy::log_prior(int sample, float ep,
                                 const Parameters &params) const
{
    if (!(ep > 0.0f) or !(ep < 1.0f) or !std::isfinite(ep))
    {
        return -std::numeric_limits<float>::infinity();
    }
    const double ep_d = static_cast<double>(ep);
    const double u_ep = math_fast::logit(ep_d);
    double d_unused = 0.0;
    const double lp_u = log_prior_logit_scale(sample, u_ep, params, d_unused);
    // Change-of-variables Jacobian from u = logit(ep) to ep: -log(ep * (1 - ep)).
    return static_cast<float>(lp_u - std::log(ep_d) - std::log1p(-ep_d));
}

void EpsPosHierarchy::update_hyper(const std::vector<float> &eps_pos,
                                   const Parameters &params, Sampler &sampler)
{
    const int n = static_cast<int>(eps_pos.size());
    if (n == 0)
    {
        return;
    }
    const int n_batches = std::max(1, params.num_batches);
    if (static_cast<int>(mu.size()) != n_batches)
    {
        mu.assign(n_batches, params.eps_pos_hier_mu0);
    }

    const double inv_s2 =
        1.0 / (static_cast<double>(sigma) * static_cast<double>(sigma));
    const double prior_mu_prec =
        1.0 / (static_cast<double>(params.eps_pos_hier_sd0) *
               static_cast<double>(params.eps_pos_hier_sd0));
    const double prior_beta_prec =
        1.0 / (static_cast<double>(params.eps_pos_density_slope_sd) *
               static_cast<double>(params.eps_pos_density_slope_sd));
    const double mu0 = static_cast<double>(params.eps_pos_hier_mu0);

    std::vector<double> u_vals(n, 0.0);
    std::vector<double> A(n_batches, prior_mu_prec);
    std::vector<double> c(n_batches, 0.0);
    std::vector<double> rhs_mu(n_batches, prior_mu_prec * mu0);
    double d_beta = prior_beta_prec;
    double rhs_beta = 0.0;

    for (int i = 0; i < n; ++i)
    {
        const double ep_d = std::clamp(static_cast<double>(eps_pos[i]),
                                       1e-32, 1.0 - 1e-16);
        const double u = math_fast::logit(ep_d);
        u_vals[i] = u;
        const int b = batch_of(i, params);
        const double x =
            (static_cast<std::size_t>(i) < params.centered_log_density.size())
                ? static_cast<double>(params.centered_log_density[i])
                : 0.0;
        A[b] += inv_s2;
        c[b] += x * inv_s2;
        rhs_mu[b] += u * inv_s2;
        d_beta += x * x * inv_s2;
        rhs_beta += x * u * inv_s2;
    }

    // Exact Schur-complement joint Gaussian draw: sample beta marginally,
    // then each batch intercept mu_b | beta independently.
    double d_eff = d_beta;
    double rhs_eff = rhs_beta;
    for (int b = 0; b < n_batches; ++b)
    {
        const double cb_over_Ab = c[b] / A[b];
        d_eff -= cb_over_Ab * c[b];
        rhs_eff -= cb_over_Ab * rhs_mu[b];
    }
    const double beta_var = 1.0 / std::max(d_eff, 1e-12);
    const double beta_mean = beta_var * rhs_eff;
    beta = sampler.sample_normal(static_cast<float>(beta_mean),
                                 static_cast<float>(std::sqrt(beta_var)));

    for (int b = 0; b < n_batches; ++b)
    {
        const double mu_var = 1.0 / A[b];
        const double mu_mean = mu_var * (rhs_mu[b] - c[b] * static_cast<double>(beta));
        mu[b] = sampler.sample_normal(static_cast<float>(mu_mean),
                                      static_cast<float>(std::sqrt(mu_var)));
    }

    // Exact conjugate Inverse-Gamma draw for sigma^2.
    double ss = 0.0;
    for (int i = 0; i < n; ++i)
    {
        const double diff = u_vals[i] - mean_for(i, params);
        ss += diff * diff;
    }
    const double shape =
        static_cast<double>(params.eps_pos_hier_sigma_shape) + 0.5 * n;
    const double scale =
        static_cast<double>(params.eps_pos_hier_sigma_scale) + 0.5 * ss;
    const float precision =
        sampler.sample_gamma(static_cast<float>(shape),
                             static_cast<float>(1.0 / scale));
    sigma = std::sqrt(1.0f / std::max(precision, 1e-12f));
    sigma = std::clamp(sigma, eps_pos_hier_sigma_min, eps_pos_hier_sigma_max);
}
