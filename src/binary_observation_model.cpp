#include "binary_observation_model.h"

#include "det_rng.h"
#include "parameters.h"
#include "sampler.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <limits>

namespace
{
// log(n!) for the binomial coefficients of the latent proposal's density,
// whose arguments are allele counts at a locus: 512 is past any panel's,
// and std::lgamma serves beyond it.
constexpr int log_factorial_size = 512;
const std::array<double, log_factorial_size> log_factorial = [] {
    std::array<double, log_factorial_size> t{};
    for (int n = 1; n < log_factorial_size; ++n)
    {
        t[n] = t[n - 1] + std::log(static_cast<double>(n));
    }
    return t;
}();

double log_factorial_of(int n)
{
    return n < log_factorial_size ? log_factorial[n] : std::lgamma(n + 1.0);
}

double log_choose(int n, int k)
{
    return log_factorial_of(n) - log_factorial_of(k) - log_factorial_of(n - k);
}

// Binomial(n, q) by inverting its CDF from one uniform. The latent
// proposal's success chances are an error rate over the allele count, so
// the walk rarely passes k = 1: one uniform, not one per trial.
template <typename Rng>
int sample_binomial(Rng &sampler, int n, float q)
{
    if (n <= 0)
    {
        return 0;
    }
    if (q >= 1.0f)
    {
        return n;
    }
    const double u = sampler.sample_unif();
    const double odds = q / (1.0 - q);
    double pmf = std::pow(1.0 - q, n);
    double cdf = pmf;
    int k = 0;
    while (u > cdf and k < n)
    {
        pmf *= odds * (n - k) / (k + 1);
        ++k;
        cdf += pmf;
    }
    return k;
}
}  // namespace

ObservationErrorTerms BinaryObservationModel::error_terms(
    const SampleErrorState &state, const Observation &obs,
    const ObservationSampleCache &cache) const
{
    (void)cache;
    const float epsilon_neg = state.eps_neg;
    const float epsilon_pos = state.eps_pos;
    const float norm_factor = 1.0f / obs.num_alleles();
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
    const std::vector<int> &latent_alleles, const Observation &obs,
    const ObservationErrorTerms &terms, const ObservationSampleCache &cache) const
{
    (void)cache;
    const std::vector<int> &observed = *obs.calls;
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

BinaryObservationModel::CountBounds
BinaryObservationModel::false_negative_bounds(int obs_positives,
                                              int obs_negatives,
                                              int max_lineages)
{
    // There must be at least one allele, so if every observed positive is
    // taken as false then at least one false negative is needed.
    const int min_fn = obs_positives == 0;
    const int max_fn =
        std::max(min_fn, std::min(max_lineages, obs_negatives));
    return {min_fn, max_fn};
}

BinaryObservationModel::CountBounds
BinaryObservationModel::false_positive_bounds(int obs_positives,
                                              int false_negatives,
                                              int max_lineages)
{
    // Latent genotype size is (obs_pos - fp) + fn. Enforce
    // 1 <= |latent| <= max_lineages, which implies:
    //   min_fp = max(0, obs_pos + fn - max_lineages)
    //   max_fp = min(obs_pos, obs_pos + fn - 1)
    const int min_fp = std::max(0, obs_positives + false_negatives - max_lineages);
    const int max_fp =
        std::min(obs_positives, obs_positives + false_negatives - 1);
    return {min_fp, max_fp};
}

float BinaryObservationModel::log_density_of_counts(
    int obs_positives, int obs_negatives, int max_lineages,
    int false_negatives, int false_positives, float q_pos, float q_neg)
{
    constexpr float neg_inf = -std::numeric_limits<float>::infinity();
    const auto fn = false_negative_bounds(obs_positives, obs_negatives,
                                          max_lineages);
    if (false_negatives < fn.lo or false_negatives > fn.hi)
    {
        return neg_inf;
    }
    const auto fp = false_positive_bounds(obs_positives, false_negatives,
                                          max_lineages);
    if (fp.hi < fp.lo or false_positives < fp.lo or
        false_positives > fp.hi)
    {
        return neg_inf;
    }

    // Each count is its floor plus a Binomial over the trials actually run,
    // and the alleles the counts fall on are uniform subsets. Writing the
    // Binomial over every observed allele instead, as versions through
    // 3.7.0 did, overstated the density of high counts whenever the bound
    // cut the trials short, and the MH correction then pushed the chain
    // toward latents with fewer false negatives.
    const int fn_trials = fn.hi - fn.lo;
    const int fn_extra = false_negatives - fn.lo;
    const int fp_trials = fp.hi - fp.lo;
    const int fp_extra = false_positives - fp.lo;
    const int true_positives = obs_positives - false_positives;

    // A count of zero contributes nothing, even at a rate of zero.
    double log_prob = log_choose(fn_trials, fn_extra) -
                      log_choose(obs_positives, true_positives) -
                      log_choose(obs_negatives, false_negatives) +
                      log_choose(fp_trials, fp_extra);
    if (fn_extra > 0)
    {
        log_prob += fn_extra * std::log(static_cast<double>(q_neg));
    }
    if (fn_trials - fn_extra > 0)
    {
        log_prob += (fn_trials - fn_extra) * std::log1p(-static_cast<double>(q_neg));
    }
    if (fp_extra > 0)
    {
        log_prob += fp_extra * std::log(static_cast<double>(q_pos));
    }
    if (fp_trials - fp_extra > 0)
    {
        log_prob += (fp_trials - fp_extra) * std::log1p(-static_cast<double>(q_pos));
    }
    return static_cast<float>(log_prob);
}

namespace
{
template <typename Rng>
float sample_binary_latent_impl(Rng &sampler, const Observation &obs,
                                int max_lineages,
                                const SampleErrorState &state,
                                std::vector<int> &latent,
                                float (*log_density_fn)(int, int, int, int, int,
                                                        float, float),
                                std::pair<int, int> (*fn_bounds_fn)(int, int,
                                                                    int),
                                std::pair<int, int> (*fp_bounds_fn)(int, int,
                                                                    int))
{
    const std::vector<int> &obs_genotype = *obs.calls;
    const float epsilon_pos = state.eps_pos;
    const float epsilon_neg = state.eps_neg;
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
    const float q_neg = epsilon_neg / total_alleles;
    const float q_pos = epsilon_pos / total_alleles;

    const auto fn =
        fn_bounds_fn(total_obs_positives, total_obs_negatives, max_lineages);
    const int total_false_negatives =
        fn.first + sample_binomial(sampler, fn.second - fn.first, q_neg);

    const auto fp = fp_bounds_fn(total_obs_positives, total_false_negatives,
                                 max_lineages);
    if (fp.second < fp.first)
    {
        // Unreachable when fn <= max_lineages and max_lineages >= 1; avoid NaN.
        latent.clear();
        return -std::numeric_limits<float>::infinity();
    }
    const int total_false_positives =
        fp.first + sample_binomial(sampler, fp.second - fp.first, q_pos);
    const int total_true_positives = total_obs_positives - total_false_positives;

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

    assert(latent.size() > 0);

    return log_density_fn(total_obs_positives, total_obs_negatives,
                          max_lineages, total_false_negatives,
                          total_false_positives, q_pos, q_neg);
}
}  // namespace

float BinaryObservationModel::sample_latent_genotype(
    Sampler &sampler, const Observation &obs, int max_lineages,
    const SampleErrorState &state, std::vector<int> &latent,
    const ObservationSampleCache *cache) const
{
    (void)cache;
    auto fn_b = [](int p, int n, int m) {
        auto b = BinaryObservationModel::false_negative_bounds(p, n, m);
        return std::make_pair(b.lo, b.hi);
    };
    auto fp_b = [](int p, int f, int m) {
        auto b = BinaryObservationModel::false_positive_bounds(p, f, m);
        return std::make_pair(b.lo, b.hi);
    };
    return sample_binary_latent_impl(sampler, obs, max_lineages, state, latent,
                                     &BinaryObservationModel::log_density_of_counts,
                                     fn_b, fp_b);
}

float BinaryObservationModel::sample_latent_genotype(
    moire_parallel::DetRng &rng, const Observation &obs, int max_lineages,
    const SampleErrorState &state, std::vector<int> &latent,
    const ObservationSampleCache *cache) const
{
    (void)cache;
    auto fn_b = [](int p, int n, int m) {
        auto b = BinaryObservationModel::false_negative_bounds(p, n, m);
        return std::make_pair(b.lo, b.hi);
    };
    auto fp_b = [](int p, int f, int m) {
        auto b = BinaryObservationModel::false_positive_bounds(p, f, m);
        return std::make_pair(b.lo, b.hi);
    };
    return sample_binary_latent_impl(rng, obs, max_lineages, state, latent,
                                     &BinaryObservationModel::log_density_of_counts,
                                     fn_b, fp_b);
}

float BinaryObservationModel::latent_genotype_log_density(
    const Observation &obs, int max_lineages, const SampleErrorState &state,
    const std::vector<int> &latent, const ObservationSampleCache *cache) const
{
    (void)cache;
    const std::vector<int> &obs_genotype = *obs.calls;
    const float epsilon_pos = state.eps_pos;
    const float epsilon_neg = state.eps_neg;
    const int total_alleles = obs_genotype.size();
    int obs_positives = 0;
    for (const auto &e : obs_genotype)
    {
        obs_positives += (e == 1);
    }
    int true_positives = 0;
    for (const int a : latent)
    {
        true_positives += (obs_genotype[a] == 1);
    }
    const int false_negatives = static_cast<int>(latent.size()) - true_positives;
    const int false_positives = obs_positives - true_positives;
    return log_density_of_counts(obs_positives, total_alleles - obs_positives,
                                 max_lineages, false_negatives, false_positives,
                                 epsilon_pos / total_alleles,
                                 epsilon_neg / total_alleles);
}
