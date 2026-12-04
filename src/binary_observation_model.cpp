#include "binary_observation_model.h"

#include "biomass_dropout.h"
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
constexpr double bin_dropout_prob_min = 1e-7;
constexpr double bin_dropout_prob_max = 1.0 - 1e-7;
}  // namespace

void BinaryObservationModel::compute_sample_cache(
    const SampleErrorState &state, const std::vector<float> &bucket_depths,
    const std::vector<Observation> &observations,
    ObservationSampleCache &cache) const
{
    (void)bucket_depths;
    if (!use_biomass_)
    {
        cache.values.clear();
        cache.offsets.clear();
        cache.dropout_offsets.clear();
        cache.num_eff_buckets = 1;
        return;
    }

    const int max_size = std::max(1, state.max_latent);
    int max_alleles = 2;
    int max_eff_bucket = 0;
    for (const Observation &obs : observations)
    {
        if (obs.calls != nullptr)
        {
            max_alleles = std::max(max_alleles, obs.num_alleles());
            max_eff_bucket = std::max(max_eff_bucket, obs.eff_bucket);
        }
    }
    const int num_eff_buckets = max_eff_bucket + 1;
    std::vector<double> eff_vals(static_cast<std::size_t>(num_eff_buckets), 1.0);
    for (const Observation &obs : observations)
    {
        if (obs.calls != nullptr and obs.eff_bucket >= 0 and
            obs.eff_bucket < num_eff_buckets)
        {
            eff_vals[obs.eff_bucket] = static_cast<double>(obs.locus_eff);
        }
    }

    const int block_len = num_eff_buckets * max_size * 2;
    cache.dropout_offsets.assign(max_alleles + 1, -1);
    cache.num_eff_buckets = num_eff_buckets;
    int total = 0;
    for (const Observation &obs : observations)
    {
        if (obs.calls != nullptr and cache.dropout_offsets[obs.num_alleles()] < 0)
        {
            cache.dropout_offsets[obs.num_alleles()] = total;
            total += block_len;
        }
    }
    if (total == 0)
    {
        cache.dropout_offsets[2] = 0;
        total = block_len;
    }
    cache.offsets.clear();
    cache.values.assign(total, 0.0f);

    const double biomass =
        state.use_biomass ? static_cast<double>(state.biomass) : 0.0;
    std::vector<double> mech_table(
        static_cast<std::size_t>(num_eff_buckets) * max_size, 0.0);
    if (state.use_biomass and biomass > 0.0)
    {
        double d_unused = 0.0;
        for (int e = 0; e < num_eff_buckets; ++e)
        {
            const double lam = biomass * eff_vals[e];
            for (int s = 1; s <= max_size; ++s)
            {
                mech_table[e * max_size + (s - 1)] =
                    biomass_dropout::binary_mech_dropout(lam, s, false,
                                                         d_unused);
            }
        }
    }

    for (int n = 0; n < static_cast<int>(cache.dropout_offsets.size()); ++n)
    {
        const int start = cache.dropout_offsets[n];
        if (start < 0)
        {
            continue;
        }
        const double q_neg = std::clamp(
            static_cast<double>(state.eps_neg) * static_cast<double>(max_eps_neg) /
                static_cast<double>(std::max(1, n)),
            bin_dropout_prob_min, bin_dropout_prob_max);
        for (int e = 0; e < num_eff_buckets; ++e)
        {
            for (int s = 1; s <= max_size; ++s)
            {
                const double mech = mech_table[e * max_size + (s - 1)];
                const double raw =
                    (s <= 1) ? q_neg : (mech + (1.0 - mech) * q_neg);
                const double delta =
                    std::clamp(raw, bin_dropout_prob_min, bin_dropout_prob_max);
                const int at = start + (e * max_size + (s - 1)) * 2;
                cache.values[at] = static_cast<float>(std::log1p(-delta));
                cache.values[at + 1] = static_cast<float>(std::log(delta));
            }
        }
    }
}

ObservationErrorTerms BinaryObservationModel::error_terms(
    const SampleErrorState &state, const Observation &obs,
    const ObservationSampleCache &cache) const
{
    const float epsilon_neg = state.eps_neg;
    const float epsilon_pos = state.eps_pos;
    const int n = obs.num_alleles();
    const float norm_factor = 1.0f / static_cast<float>(n);
    ObservationErrorTerms terms;
    terms.log_true_positive =
        std::log(1 - (epsilon_neg * max_eps_neg * norm_factor));
    terms.log_false_negative = std::log(epsilon_neg * max_eps_neg * norm_factor);
    terms.log_true_negative =
        std::log(1 - (epsilon_pos * max_eps_pos * norm_factor));
    terms.log_false_positive = std::log(epsilon_pos * max_eps_pos * norm_factor);
    if (use_biomass_ and !cache.values.empty())
    {
        const int max_size = std::max(1, state.max_latent);
        const int block = (n < static_cast<int>(cache.dropout_offsets.size()) and
                           cache.dropout_offsets[n] >= 0)
                              ? cache.dropout_offsets[n]
                              : 0;
        const int eb = std::clamp(obs.eff_bucket, 0,
                                  std::max(0, cache.num_eff_buckets - 1));
        terms.by_size = block + (eb * max_size) * 2;
        terms.max_size = max_size;
    }
    return terms;
}

float BinaryObservationModel::log_likelihood(
    const std::vector<int> &latent_alleles, const Observation &obs,
    const ObservationErrorTerms &terms, const ObservationSampleCache &cache) const
{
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

    if (terms.by_size >= 0)
    {
        if (latent_alleles.empty())
        {
            return -std::numeric_limits<float>::infinity();
        }
        const float *by_size = &cache.values[terms.by_size];
        const int idx =
            std::min(static_cast<int>(latent_alleles.size()), terms.max_size) - 1;
        float res = 0.0f;
        if (tp > 0) res += by_size[idx * 2] * tp;
        if (fn > 0) res += by_size[idx * 2 + 1] * fn;
        if (tn > 0) res += terms.log_true_negative * tn;
        if (fp > 0) res += terms.log_false_positive * fp;
        return res;
    }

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
                                float q_neg,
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

float BinaryObservationModel::proposal_q_neg(
    const Observation &obs, const SampleErrorState &state) const
{
    const int total_alleles = obs.num_alleles();
    const float base = state.eps_neg / static_cast<float>(total_alleles);
    if (!use_biomass_ or !state.use_biomass or !(state.biomass > 0.0f))
    {
        return base;
    }
    const int prop_size =
        std::max(2, state.proposal_latent > 0 ? state.proposal_latent
                                              : state.max_latent);
    double d_unused = 0.0;
    const double mech = biomass_dropout::binary_mech_dropout(
        static_cast<double>(state.biomass) * static_cast<double>(obs.locus_eff),
        prop_size, false, d_unused);
    const double comb =
        static_cast<double>(base) + (1.0 - static_cast<double>(base)) * 0.5 * mech;
    return static_cast<float>(std::clamp(comb, 1e-6, 0.95));
}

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
    return sample_binary_latent_impl(
        sampler, obs, max_lineages, state, proposal_q_neg(obs, state), latent,
        &BinaryObservationModel::log_density_of_counts, fn_b, fp_b);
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
    return sample_binary_latent_impl(
        rng, obs, max_lineages, state, proposal_q_neg(obs, state), latent,
        &BinaryObservationModel::log_density_of_counts, fn_b, fp_b);
}

float BinaryObservationModel::latent_genotype_log_density(
    const Observation &obs, int max_lineages, const SampleErrorState &state,
    const std::vector<int> &latent, const ObservationSampleCache *cache) const
{
    (void)cache;
    const std::vector<int> &obs_genotype = *obs.calls;
    const float epsilon_pos = state.eps_pos;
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
                                 proposal_q_neg(obs, state));
}

void BinaryObservationModel::prepare_eval_cache(
    const std::vector<Observation> &observations,
    const std::vector<const std::vector<int> *> &latents, int max_latent,
    BinarySampleEvalCache &cache) const
{
    cache.has_empty_latent = false;
    cache.loci.clear();
    const int max_size = std::max(1, max_latent);
    for (std::size_t l = 0; l < observations.size(); ++l)
    {
        const Observation &obs = observations[l];
        if (obs.calls == nullptr)
        {
            continue;
        }
        const std::vector<int> &latent = *latents[l];
        if (latent.empty())
        {
            cache.has_empty_latent = true;
            return;
        }
        const std::vector<int> &observed = *obs.calls;
        const int n = obs.num_alleles();
        const int size = static_cast<int>(latent.size());
        int reported = 0;
        for (const int e : observed)
        {
            reported += (e & 1);
        }
        int tp = 0;
        for (const int a : latent)
        {
            tp += (observed[a] & 1);
        }
        const int fn = size - tp;
        const int fp = reported - tp;
        const int tn = n - reported - fn;
        BinaryLocusSummary s;
        s.num_alleles = n;
        s.s_eff = std::min(size, max_size);
        s.tp = tp;
        s.fn = fn;
        s.fp = fp;
        s.tn = tn;
        s.locus_eff = static_cast<double>(obs.locus_eff);
        cache.loci.push_back(s);
    }
}

double BinaryObservationModel::log_likelihood_and_grad(
    const BinarySampleEvalCache &cache, double eps_pos, double eps_neg,
    double biomass, double &d_eps_pos, double &d_eps_neg,
    double &d_biomass) const
{
    d_eps_pos = 0.0;
    d_eps_neg = 0.0;
    d_biomass = 0.0;
    const double neg_inf_d = -std::numeric_limits<double>::infinity();
    if (cache.has_empty_latent or !(eps_pos > 0.0) or !(eps_pos < 1.0) or
        !(eps_neg > 0.0) or !(eps_neg < 1.0) or
        (use_biomass_ and !(biomass > 0.0)))
    {
        return neg_inf_d;
    }

    const double max_ep = static_cast<double>(max_eps_pos);
    const double max_en = static_cast<double>(max_eps_neg);
    double ll = 0.0;

    for (const BinaryLocusSummary &loc : cache.loci)
    {
        const double inv_n = 1.0 / static_cast<double>(loc.num_alleles);
        const double scale_pos = max_ep * inv_n;
        const double q_pos = eps_pos * scale_pos;
        if (loc.tn > 0)
        {
            if (!(q_pos < 1.0))
            {
                return neg_inf_d;
            }
            ll += loc.tn * std::log1p(-q_pos);
            d_eps_pos -= loc.tn * scale_pos / (1.0 - q_pos);
        }
        if (loc.fp > 0)
        {
            ll += loc.fp * std::log(q_pos);
            d_eps_pos += static_cast<double>(loc.fp) / eps_pos;
        }

        const double scale_neg = max_en * inv_n;
        const double q_neg_raw = eps_neg * scale_neg;
        const bool q_neg_clamped =
            (q_neg_raw <= bin_dropout_prob_min or q_neg_raw >= bin_dropout_prob_max);
        const double q_neg =
            std::clamp(q_neg_raw, bin_dropout_prob_min, bin_dropout_prob_max);
        const double dq_neg_deps_neg = q_neg_clamped ? 0.0 : scale_neg;

        double mech = 0.0;
        double d_mech_dlam = 0.0;
        if (use_biomass_ and loc.s_eff >= 2)
        {
            mech = biomass_dropout::binary_mech_dropout(
                biomass * loc.locus_eff, loc.s_eff, true, d_mech_dlam);
        }
        const double delta_raw =
            (loc.s_eff <= 1) ? q_neg : (mech + (1.0 - mech) * q_neg);
        const bool delta_clamped =
            (delta_raw <= bin_dropout_prob_min or delta_raw >= bin_dropout_prob_max);
        const double delta =
            std::clamp(delta_raw, bin_dropout_prob_min, bin_dropout_prob_max);
        double d_ll_ddelta = 0.0;
        if (loc.tp > 0)
        {
            ll += loc.tp * std::log1p(-delta);
            d_ll_ddelta -= static_cast<double>(loc.tp) / (1.0 - delta);
        }
        if (loc.fn > 0)
        {
            ll += loc.fn * std::log(delta);
            d_ll_ddelta += static_cast<double>(loc.fn) / delta;
        }
        if (!delta_clamped)
        {
            if (loc.s_eff <= 1)
            {
                d_eps_neg += d_ll_ddelta * dq_neg_deps_neg;
            }
            else
            {
                d_eps_neg += d_ll_ddelta * (1.0 - mech) * dq_neg_deps_neg;
                if (use_biomass_)
                {
                    d_biomass +=
                        d_ll_ddelta * (1.0 - q_neg) * d_mech_dlam * loc.locus_eff;
                }
            }
        }
    }
    return ll;
}
