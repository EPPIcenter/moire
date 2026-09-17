#include "binary_observation_model.h"

#include "parameters.h"
#include "sampler.h"

#include <boost/math/special_functions/binomial.hpp>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <limits>

std::shared_ptr<const ObservationModel> make_observation_model(
    const Parameters &params)
{
    return std::make_shared<BinaryObservationModel>(params.max_eps_neg,
                                                    params.max_eps_pos);
}

ObservationErrorTerms BinaryObservationModel::error_terms(
    float epsilon_neg, float epsilon_pos, int num_alleles) const
{
    const float norm_factor = 1.0f / num_alleles;
    ObservationErrorTerms terms;
    terms.log_true_positive =
        std::log(1 - (epsilon_neg * max_eps_neg * norm_factor));
    terms.log_false_negative = std::log(epsilon_neg * max_eps_neg * norm_factor);
    terms.log_true_negative =
        std::log(1 - (epsilon_pos * max_eps_pos * norm_factor));
    terms.log_false_positive = std::log(epsilon_pos * max_eps_pos * norm_factor);
    return terms;
}

float BinaryObservationModel::log_likelihood(
    const std::vector<int> &latent_alleles, const std::vector<int> &observed,
    const ObservationErrorTerms &terms) const
{
    // Confusion counts from the latent alleles alone: every latent allele
    // is a true positive or a false negative according to its observation,
    // and the remaining observed positives are false positives.
    unsigned int observed_positives = 0;
    for (const auto &e : observed)
    {
        observed_positives += (e & 1);
    }
    unsigned int tp = 0;
    for (const int a : latent_alleles)
    {
        tp += (observed[a] & 1);
    }
    const unsigned int fn = latent_alleles.size() - tp;
    const unsigned int fp = observed_positives - tp;
    const unsigned int tn = observed.size() - observed_positives - fn;

    float res = 0;
    res += terms.log_true_positive * tp;
    res += terms.log_false_negative * fn;
    res += terms.log_true_negative * tn;
    res += terms.log_false_positive * fp;

    return res;
}

float BinaryObservationModel::sample_latent_genotype(
    Sampler &sampler, const std::vector<int> &obs_genotype, int max_lineages,
    float epsilon_pos, float epsilon_neg, std::vector<int> &latent) const
{
    const int total_alleles = obs_genotype.size();

    // `latent` doubles as the workspace: the observed-positive allele
    // indices first, then the observed-negative ones. A random prefix of
    // each segment is kept (a partial shuffle, since only the prefix is
    // read), which draws the same uniform subsets as shuffling two separate
    // lists would.
    latent.clear();
    for (int ii = 0; ii < total_alleles; ++ii)
    {
        if (obs_genotype[ii] == 1)
        {
            latent.push_back(ii);
        }
    }
    const int total_obs_positives = latent.size();
    for (int ii = 0; ii < total_alleles; ++ii)
    {
        if (obs_genotype[ii] != 1)
        {
            latent.push_back(ii);
        }
    }
    const int total_obs_negatives = total_alleles - total_obs_positives;

    // there must be at least one allele, so if all obs_positives are considered
    // false positives then there must be at least one false negative
    int min_false_negatives = total_obs_positives == 0;

    int max_false_negatives =
        std::max(min_false_negatives, std::min(max_lineages, total_obs_negatives));

    int total_false_negatives = min_false_negatives;
    for (int ii = total_false_negatives; ii < max_false_negatives; ++ii)
    {
        total_false_negatives +=
            (sampler.sample_unif() < (epsilon_neg / obs_genotype.size()));
    }
    int total_true_negatives = total_obs_negatives - total_false_negatives;

    float log_prob_total_false_negatives =
        std::log(boost::math::binomial_coefficient<float>(
            total_obs_negatives, total_false_negatives - min_false_negatives)) +
        (total_false_negatives - min_false_negatives) *
            std::log(epsilon_neg / obs_genotype.size()) +
        total_true_negatives *
            std::log(1 - (epsilon_neg / obs_genotype.size()));

    // Latent genotype size is (obs_pos - fp) + fn. Enforce
    // 1 <= |latent| <= max_lineages, which implies:
    //   min_fp = max(0, obs_pos + fn - max_lineages)
    //   max_fp = min(obs_pos, obs_pos + fn - 1)
    // The old max_fp = fn/2 bound was stricter than this and left an empty
    // feasible region when m ≈ obs_pos and fn >= 1, producing non-finite llik.
    int min_false_positives =
        std::max(0, (total_obs_positives + total_false_negatives) - max_lineages);

    int max_false_positives = std::min(
        total_obs_positives, total_obs_positives + total_false_negatives - 1);

    if (max_false_positives < min_false_positives)
    {
        // Unreachable when fn <= max_lineages and max_lineages >= 1; avoid NaN.
        latent.clear();
        return -std::numeric_limits<float>::infinity();
    }

    int total_false_positives = min_false_positives;
    for (int ii = total_false_positives; ii < max_false_positives; ++ii)
    {
        total_false_positives +=
            (sampler.sample_unif() < (epsilon_pos / obs_genotype.size()));
    }
    int total_true_positives = total_obs_positives - total_false_positives;

    float log_prob_total_false_positives =
        std::log(boost::math::binomial_coefficient<float>(
            total_obs_positives, total_false_positives - min_false_positives)) +
        (total_false_positives - min_false_positives) *
            std::log(epsilon_pos / obs_genotype.size()) +
        total_true_positives *
            std::log(1 - (epsilon_pos / obs_genotype.size()));

    sampler.shuffle_prefix(latent, 0, total_obs_positives,
                           total_true_positives);
    sampler.shuffle_prefix(latent, total_obs_positives, total_alleles,
                           total_false_negatives);

    // Keep the first total_true_positives of the positives and the first
    // total_false_negatives of the negatives.
    std::copy(latent.begin() + total_obs_positives,
              latent.begin() + total_obs_positives + total_false_negatives,
              latent.begin() + total_true_positives);
    latent.resize(total_true_positives + total_false_negatives);
    std::sort(latent.begin(), latent.end());

    float log_prob_positive_indices =
        -std::log(boost::math::binomial_coefficient<float>(
            total_obs_positives, total_true_positives));
    float log_prob_negative_indices =
        -std::log(boost::math::binomial_coefficient<float>(
            total_obs_negatives, total_false_negatives));

    float log_prob = log_prob_positive_indices + log_prob_negative_indices +
                     log_prob_total_false_positives +
                     log_prob_total_false_negatives;

    assert(latent.size() > 0);

    return log_prob;
}
