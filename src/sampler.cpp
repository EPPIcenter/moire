
#include "sampler.h"

#include "mcmc_utils.h"

#include <Rcpp.h>
#include <Rmath.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <random>
#include <tuple>

Sampler::Sampler(std::uint32_t seed) : eng(seed)
{
    init_distributions();
}

void Sampler::init_distributions()
{
    unif_distr = std::uniform_real_distribution<float>(0, 1);
    ber_distr = std::bernoulli_distribution(.5);

    for (int i = 0; i < 128; i++)
    {
        lgamma_lut[i] = std::lgamma(i + 1);
    }
}

float Sampler::dbeta(float x, float alpha, float beta, bool return_log)
{
    return R::dbeta(x, alpha, beta, return_log);
}

float Sampler::dpois(int x, float mean, bool return_log)
{
    return R::dpois(x, mean, return_log);
}

float Sampler::dztpois(int x, float lambda)
{
    return x * std::log(lambda) - std::log(std::exp(lambda) - 1) -
           lgamma_lut[x];
}

float Sampler::dbinom(int x, int size, float prob)
{
    float log_p = x * std::log(prob) + (size - x) * std::log(1 - prob);
    float log_coef = lgamma_lut[size] - lgamma_lut[x] - lgamma_lut[size - x];

    return log_p + log_coef;
}

float Sampler::dgamma(float x, float shape, float scale, bool return_log)
{
    return R::dgamma(x, shape, scale, return_log);
}

float Sampler::rgamma(float alpha, float beta)
{
    gamma_distr.param(std::gamma_distribution<float>::param_type(alpha, beta));
    float x = gamma_distr(eng);

    if (x < UNDERFLO)
    {
        x = UNDERFLO;
    }
    else if (x > OVERFLO)
    {
        x = OVERFLO;
    }

    return x;
};

std::vector<float> Sampler::rdirichlet(std::vector<float> const &shape_vec)
{
    int n = shape_vec.size();
    std::vector<float> res(n);

    float res_sum = 0;
    for (int i = 0; i < n; i++)
    {
        res[i] = rgamma(shape_vec[i], 1.0);
        res_sum += res[i];
    }

    if (!(res_sum > 0.0f))
    {
        // Every gamma draw underflowed (all shapes tiny). The limit of the
        // Dirichlet is a vertex chosen with probability proportional to the
        // shapes; return that rather than 0 / 0.
        std::fill(res.begin(), res.end(), 0.0f);
        float shape_sum = 0.0f;
        for (const float a : shape_vec)
        {
            shape_sum += a;
        }
        float u = sample_unif() * shape_sum;
        int idx = 0;
        while (idx < n - 1 and (u -= shape_vec[idx]) > 0.0f)
        {
            ++idx;
        }
        res[idx] = 1.0f;
        return res;
    }

    float res_sum_inv = 1.0 / res_sum;
    for (size_t i = 0; i < res.size(); i++)
    {
        res[i] *= res_sum_inv;
    }

    return res;
};

float Sampler::sample_beta(float alpha, float beta, float min_value,
                           float max_value)
{
    const float x = rgamma(alpha, 1.0);
    const float y = rgamma(beta, 1.0);
    return std::min(std::max(x / (x + y), min_value), max_value);
}

float Sampler::sample_beta_truncated(float alpha, float beta, float lower,
                                     float upper)
{
    const double p_lower = R::pbeta(lower, alpha, beta, 1, 0);
    const double p_upper = R::pbeta(upper, alpha, beta, 1, 0);
    const double p = p_lower + sample_unif() * (p_upper - p_lower);
    const double q = R::qbeta(p, alpha, beta, 1, 0);
    return std::min(std::max(float(q), lower), upper);
}

float Sampler::dbeta_truncated(float x, float alpha, float beta, float lower,
                               float upper)
{
    const double mass = R::pbeta(upper, alpha, beta, 1, 0) -
                        R::pbeta(lower, alpha, beta, 1, 0);
    return R::dbeta(x, alpha, beta, 1) - std::log(std::max(mass, 1e-30));
}

std::vector<float> Sampler::sample_dirichlet(std::vector<float> const &shape_vec,
                                             float min_value)
{
    std::vector<float> res = rdirichlet(shape_vec);
    float total = 0.0f;
    for (float &v : res)
    {
        v = std::max(v, min_value);
        total += v;
    }
    for (float &v : res)
    {
        v /= total;
    }
    return res;
}

float Sampler::get_dirichlet_log_prior(std::vector<float> const &x,
                                       std::vector<float> const &alpha)
{
    float res = 0.0f;
    float alpha_sum = 0.0f;
    for (std::size_t i = 0; i < x.size(); ++i)
    {
        res += (alpha[i] - 1.0f) * std::log(x[i]) - std::lgamma(alpha[i]);
        alpha_sum += alpha[i];
    }
    return res + std::lgamma(alpha_sum);
}

int Sampler::sample_categorical_log(std::vector<float> const &log_weights,
                                    std::vector<float> &probs_out)
{
    const std::size_t n = log_weights.size();
    probs_out.resize(n);
    float max_lw = -std::numeric_limits<float>::infinity();
    for (float lw : log_weights)
    {
        if (std::isfinite(lw) && lw > max_lw)
        {
            max_lw = lw;
        }
    }
    float total = 0.0f;
    for (std::size_t i = 0; i < n; ++i)
    {
        probs_out[i] = std::isfinite(log_weights[i])
                           ? std::exp(log_weights[i] - max_lw)
                           : 0.0f;
        total += probs_out[i];
    }
    for (float &p : probs_out)
    {
        p /= total;
    }
    const float u = unif_distr(eng);
    float cum = 0.0f;
    for (std::size_t i = 0; i < n; ++i)
    {
        cum += probs_out[i];
        if (u < cum)
        {
            return static_cast<int>(i);
        }
    }
    return static_cast<int>(n - 1);
}

float Sampler::sample_mean_coi(float mean_shape, float mean_scale)
{
    return rgamma(mean_shape, mean_scale);
}

int Sampler::sample_random_int(int lower, int upper)
{
    unif_int_distr.param(
        std::uniform_int_distribution<>::param_type(lower, upper));
    return unif_int_distr(eng);
}

float Sampler::get_coi_log_prior(int coi, float mean)
{
    return dztpois(coi, mean);
}

float Sampler::get_coi_mean_log_hyper_prior(float mean, float shape,
                                            float scale)
{
    return dgamma(mean, shape, scale, true);
}

int Sampler::sample_coi_delta() { return (2 * ber_distr(eng) - 1); }

int Sampler::sample_coi_delta(float coi_prop_mean)
{
    geom_distr.param(std::geometric_distribution<int>::param_type(1.0 / (1.0 + coi_prop_mean)));
    return (2 * ber_distr(eng) - 1) * (geom_distr(eng));
}

float Sampler::get_epsilon_log_prior(float x, float alpha, float beta)
{
    return dbeta(x, alpha, beta, true);
}

float Sampler::get_relatedness_log_prior(float x, float alpha, float beta)
{
    return dbeta(x, alpha, beta, true);
}

float Sampler::sample_epsilon(float curr_epsilon, float variance)
{
    norm_distr.param(
        std::normal_distribution<float>::param_type(curr_epsilon, variance));
    float prop = norm_distr(eng);
    return prop;
};

std::tuple<float, float> Sampler::sample_constrained(float curr, float var,
                                                     float lower, float upper)
{
    norm_distr.param(std::normal_distribution<float>::param_type(0, var));
    float eps = norm_distr(eng);
    float unconstrained = std::log(curr - lower) - std::log(upper - curr);
    float exp_prop = std::exp(eps + unconstrained);
    float prop = (upper * exp_prop + lower) / (exp_prop + 1);
    prop = UtilFunctions::clamp(prop, lower, upper);

    float adj = std::log(prop - lower) + std::log(upper - prop) -
                std::log(curr - lower) - std::log(upper - curr);

    return std::make_tuple(prop, adj);
}

float Sampler::sample_epsilon_pos(float curr_epsilon_pos, float variance)
{
    return sample_epsilon(curr_epsilon_pos, variance);
};

float Sampler::sample_epsilon_neg(float curr_epsilon_neg, float variance)
{
    return sample_epsilon(curr_epsilon_neg, variance);
};

std::vector<float> Sampler::sample_allele_frequencies(
    std::vector<float> const &curr_allele_frequencies, float alpha)
{
    std::vector<float> shape_vec(curr_allele_frequencies.size());

    for (size_t i = 0; i < shape_vec.size(); i++)
    {
        shape_vec[i] = curr_allele_frequencies[i] * alpha;
    }

    return rdirichlet(shape_vec);
};

void Sampler::shuffle_vec(std::vector<int> &vec)
{
    std::shuffle(vec.begin(), vec.end(), eng);
}

float Sampler::sample_unif() { return unif_distr(eng); };

float Sampler::sample_log_mh_acceptance() { return std::log(unif_distr(eng)); };

LatentGenotype Sampler::sample_latent_genotype(
    const std::vector<int> &obs_genotype, int coi, float epsilon_pos,
    float epsilon_neg)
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
            (sample_unif() < (epsilon_neg / obs_genotype.size()));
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
            (sample_unif() < (epsilon_pos / obs_genotype.size()));
    }
    int total_true_positives = total_obs_positives - total_false_positives;

    float log_prob_total_false_positives =
        std::log(boost::math::binomial_coefficient<float>(
            total_obs_positives, total_false_positives - min_false_positives)) +
        (total_false_positives - min_false_positives) *
            std::log(epsilon_pos / obs_genotype.size()) +
        total_true_positives *
            std::log(1 - (epsilon_pos / obs_genotype.size()));

    shuffle_vec(obs_positive_indices);
    shuffle_vec(obs_negative_indices);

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
