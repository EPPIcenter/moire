#include "founder_latent_proposal.h"

#include "det_rng.h"
#include "sampler.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace
{
template <typename Rng>
float sample_founder_latent_impl(ObservationModel const &model, Rng &sampler,
                                 Observation const &obs, int max_lineages,
                                 SampleErrorState const &state,
                                 std::vector<int> const &founders,
                                 double mismatch_rate, std::vector<int> &latent,
                                 ObservationSampleCache const *cache)
{
    if (founders.empty())
    {
        return model.sample_latent_genotype(sampler, obs, max_lineages, state,
                                            latent, cache);
    }
    std::vector<int> kept;
    for (const int f : founders)
    {
        if (!(sampler.sample_unif() < mismatch_rate))
        {
            kept.push_back(f);
        }
    }
    model.sample_latent_genotype(sampler, obs, max_lineages, state, latent,
                                 cache);
    latent.insert(latent.end(), kept.begin(), kept.end());
    std::sort(latent.begin(), latent.end());
    latent.erase(std::unique(latent.begin(), latent.end()), latent.end());
    return founder_latent_genotype_log_density(model, obs, max_lineages, state,
                                               founders, mismatch_rate, latent,
                                               cache);
}
}  // namespace

float sample_founder_latent_genotype(ObservationModel const &model,
                                     Sampler &sampler, Observation const &obs,
                                     int max_lineages,
                                     SampleErrorState const &state,
                                     std::vector<int> const &founders,
                                     double mismatch_rate,
                                     std::vector<int> &latent,
                                     ObservationSampleCache const *cache)
{
    return sample_founder_latent_impl(model, sampler, obs, max_lineages, state,
                                      founders, mismatch_rate, latent, cache);
}

float sample_founder_latent_genotype(ObservationModel const &model,
                                     moire_parallel::DetRng &rng,
                                     Observation const &obs, int max_lineages,
                                     SampleErrorState const &state,
                                     std::vector<int> const &founders,
                                     double mismatch_rate,
                                     std::vector<int> &latent,
                                     ObservationSampleCache const *cache)
{
    return sample_founder_latent_impl(model, rng, obs, max_lineages, state,
                                      founders, mismatch_rate, latent, cache);
}

float founder_latent_genotype_log_density(ObservationModel const &model,
                                          Observation const &obs,
                                          int max_lineages,
                                          SampleErrorState const &state,
                                          std::vector<int> const &founders,
                                          double mismatch_rate,
                                          std::vector<int> const &latent,
                                          ObservationSampleCache const *cache)
{
    if (founders.empty())
    {
        return model.latent_genotype_log_density(obs, max_lineages, state,
                                                 latent, cache);
    }
    // Distinct founders and the chance each is kept: all its copies must be
    // dropped for it to be left out.
    std::vector<int> distinct = founders;
    std::sort(distinct.begin(), distinct.end());
    distinct.erase(std::unique(distinct.begin(), distinct.end()),
                   distinct.end());
    const int num_distinct = static_cast<int>(distinct.size());
    std::vector<double> dropped(num_distinct);
    std::vector<bool> in_latent(num_distinct);
    for (int j = 0; j < num_distinct; ++j)
    {
        const auto copies =
            std::count(founders.begin(), founders.end(), distinct[j]);
        dropped[j] = std::pow(mismatch_rate, static_cast<double>(copies));
        in_latent[j] =
            std::binary_search(latent.begin(), latent.end(), distinct[j]);
    }

    std::vector<double> terms;
    std::vector<int> rest;
    std::vector<int> draw;
    for (int kept = 0; kept < (1 << num_distinct); ++kept)
    {
        double weight = 1.0;
        bool possible = true;
        for (int j = 0; j < num_distinct; ++j)
        {
            if (kept & (1 << j))
            {
                possible = possible and in_latent[j];
                weight *= 1.0 - dropped[j];
            }
            else
            {
                weight *= dropped[j];
            }
        }
        if (!possible or weight <= 0.0)
        {
            continue;
        }
        rest.clear();
        for (const int a : latent)
        {
            const int j = static_cast<int>(
                std::lower_bound(distinct.begin(), distinct.end(), a) -
                distinct.begin());
            if (!(j < num_distinct and distinct[j] == a and (kept & (1 << j))))
            {
                rest.push_back(a);
            }
        }
        // The observation model's draw is `rest` plus any subset of the kept
        // founders.
        for (int also = kept;; also = (also - 1) & kept)
        {
            draw = rest;
            for (int j = 0; j < num_distinct; ++j)
            {
                if (also & (1 << j))
                {
                    draw.push_back(distinct[j]);
                }
            }
            // The observation model never draws these.
            if (!draw.empty() and
                static_cast<int>(draw.size()) <= max_lineages)
            {
                std::sort(draw.begin(), draw.end());
                terms.push_back(std::log(weight) +
                                model.latent_genotype_log_density(
                                    obs, max_lineages, state, draw, cache));
            }
            if (also == 0)
            {
                break;
            }
        }
    }

    double peak = -std::numeric_limits<double>::infinity();
    for (const double t : terms)
    {
        peak = std::max(peak, t);
    }
    if (!std::isfinite(peak))
    {
        return -std::numeric_limits<float>::infinity();
    }
    double sum = 0.0;
    for (const double t : terms)
    {
        sum += std::exp(t - peak);
    }
    return static_cast<float>(peak + std::log(sum));
}
