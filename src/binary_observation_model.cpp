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

float BinaryObservationModel::log_likelihood(
    const std::vector<int> &latent_alleles, const std::vector<int> &observed,
    float epsilon_neg, float epsilon_pos) const
{
    float res = 0;
    unsigned int fp = 0;
    unsigned int tp = 0;
    unsigned int fn = 0;
    unsigned int tn = 0;

    unsigned int total_alleles = latent_alleles.size();
    unsigned int vec_pointer = 0;
    int j = 0;
    for (const auto &e : observed)
    {
        auto next_allele_index = -1;
        if (vec_pointer < total_alleles)
        {
            next_allele_index = latent_alleles[vec_pointer];
        }

        const auto mask = (j == next_allele_index);
        fp += (e & 1) & !mask;
        tp += (e & 1) & mask;
        fn += !(e & 1) & mask;
        tn += !(e & 1) & !mask;
        vec_pointer += mask;

        ++j;
    }

    const float norm_factor = 1.0f / observed.size();
    res += std::log(1 - (epsilon_neg * max_eps_neg * norm_factor)) * tp;
    res += std::log(epsilon_neg * max_eps_neg * norm_factor) * fn;
    res += std::log(1 - (epsilon_pos * max_eps_pos * norm_factor)) * tn;
    res += std::log(epsilon_pos * max_eps_pos * norm_factor) * fp;

    return res;
}

LatentGenotype BinaryObservationModel::sample_latent_genotype(
    Sampler &sampler, const std::vector<int> &obs_genotype, int coi,
    float epsilon_pos, float epsilon_neg) const
{
    int total_alleles = obs_genotype.size();
    int total_obs_positives = 0;
    int total_obs_negatives = 0;
    std::vector<int> obs_positive_indices{};
    std::vector<int> obs_negative_indices{};

    for (int ii = 0; ii < total_alleles; ++ii)
    {
        if (obs_genotype[ii] == 1)
        {
            total_obs_positives++;
            obs_positive_indices.push_back(ii);
        }
        else
        {
            total_obs_negatives++;
            obs_negative_indices.push_back(ii);
        }
    }

    // there must be at least one allele, so if all obs_positives are considered
    // false positives then there must be at least one false negative
    int min_false_negatives = total_obs_positives == 0;

    int max_false_negatives =
        std::max(min_false_negatives, std::min(coi, total_obs_negatives));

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
    // 1 <= |latent| <= coi, which implies:
    //   min_fp = max(0, obs_pos + fn - coi)
    //   max_fp = min(obs_pos, obs_pos + fn - 1)
    // The old max_fp = fn/2 bound was stricter than this and left an empty
    // feasible region when m ≈ obs_pos and fn >= 1, producing non-finite llik.
    int min_false_positives =
        std::max(0, (total_obs_positives + total_false_negatives) - coi);

    int max_false_positives = std::min(
        total_obs_positives, total_obs_positives + total_false_negatives - 1);

    if (max_false_positives < min_false_positives)
    {
        // Should be unreachable when fn <= coi and coi >= 1; avoid NaN.
        return LatentGenotype{
            {}, -std::numeric_limits<float>::infinity()};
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

    sampler.shuffle_vec(obs_positive_indices);
    sampler.shuffle_vec(obs_negative_indices);

    std::vector<int> allele_index_vec{};
    allele_index_vec.insert(
        allele_index_vec.end(), obs_positive_indices.begin(),
        obs_positive_indices.begin() + total_true_positives);

    allele_index_vec.insert(
        allele_index_vec.end(), obs_negative_indices.begin(),
        obs_negative_indices.begin() + total_false_negatives);

    std::sort(allele_index_vec.begin(), allele_index_vec.end());

    float log_prob_positive_indices =
        -std::log(boost::math::binomial_coefficient<float>(
            total_obs_positives, total_true_positives));
    float log_prob_negative_indices =
        -std::log(boost::math::binomial_coefficient<float>(
            total_obs_negatives, total_false_negatives));

    float log_prob = log_prob_positive_indices + log_prob_negative_indices +
                     log_prob_total_false_positives +
                     log_prob_total_false_negatives;

    assert(allele_index_vec.size() > 0);

    return LatentGenotype{allele_index_vec, log_prob};
}
