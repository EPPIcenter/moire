#include "observation_state.h"

#include "genotyping_data.h"
#include "parameters.h"
#include "sampler.h"

#include <algorithm>
#include <cmath>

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
    if (model_->uses_reads())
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
