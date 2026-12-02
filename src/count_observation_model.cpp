#include "count_observation_model.h"

#include "binary_observation_model.h"
#include "det_rng.h"
#include "math_fast.h"
#include "parameters.h"
#include "sampler.h"

#include <boost/math/special_functions/beta.hpp>

#include <algorithm>
#include <cmath>
#include <limits>

namespace
{
constexpr float neg_inf = -std::numeric_limits<float>::infinity();

// The proposal's per-allele inclusion probabilities are kept away from 0
// and 1 so that every non-empty latent genotype stays reachable and no
// reverse density is -inf.
constexpr float min_p = 1e-3f;
// Stack rather than scratch, because the model is shared across the
// tempering ladder and must stay stateless.
constexpr int max_alleles_supported = 256;
constexpr float max_p = 1.0f - 1e-3f;

// Keep Boost's incomplete beta in IEEE double rather than promoting to
// long double (80-bit x87 on x86_64 Linux).
using IbetaPolicy = boost::math::policies::policy<
    boost::math::policies::promote_double<false>>;

// Relative step for central finite-difference derivatives of the incomplete
// beta tail I_tau(a, b): balances O(h^2) truncation (~1e-10) against double
// rounding (~1e-15 / h ~ 1e-10).
constexpr double ibeta_fd_rel_step = 1e-5;
// Bounds matching combine_dropout(), assay_rate(), and compute_sample_cache().
constexpr double dropout_prob_min = 1e-7;
constexpr double dropout_prob_max = 1.0 - 1e-7;
constexpr double assay_rate_max = 0.5;
constexpr double dm_error_rho_min = 1e-6;

float clamp_p(float p) { return std::min(max_p, std::max(min_p, p)); }

// The layout of one locus's block in the sample cache. `diff` holds, per
// allele, how much the Dirichlet-multinomial likelihood of its count
// improves when the latent genotype carries it rather than not; `sum_err`
// the value with the latent carrying none of them; `norm` the normaliser
// indexed by the number of reported alleles the latent carries (`tp`,
// with `fp = reported - tp`).
int block_size(int num_alleles, int num_reported)
{
    return num_alleles + 1 + (num_reported + 1);
}
}  // namespace

std::shared_ptr<const ObservationModel> make_observation_model(
    const Parameters &params, bool have_reads)
{
    if (have_reads and params.count_observation)
    {
        return std::make_shared<CountObservationModel>(
            params.max_eps_neg, params.max_eps_pos, params.floor_fraction,
            params.floor_reads, params.detection_reads);
    }
    return std::make_shared<BinaryObservationModel>(params.max_eps_neg,
                                                    params.max_eps_pos);
}

// P(a present allele goes unreported), which has two sources the reads can
// tell apart. One is the floor: among `size` alleles at concentration
// kappa each, one allele's share is Beta(kappa, kappa(size - 1)), so it is
// dropped when that Beta falls under tau. tau is the more demanding of the
// pipeline's fraction filter (false-positive control) and (T - 0.5) / depth,
// the assay's expected-read threshold -- a 4% allele at depth 150 is six
// expected reads; the same allele at depth 8000 is 320, and the fraction
// filter barely distinguishes them. The other source is the assay missing
// the allele outright, at the presence/absence model's rate, which is what
// a lone lineage taking every read is still subject to. Keeping both is
// what stops a single-allele genotype from being impossible whenever its
// allele is unreported, and it is why eps_neg goes on meaning something
// here: the reads identify the proportion-driven half, leaving eps_neg
// the half they cannot see.
float CountObservationModel::reporting_floor(float depth) const
{
    float tau = floor_fraction;
    const float reads_floor = std::max(floor_reads, detection_reads);
    if (depth > 0.0f and reads_floor > 0.0f)
    {
        tau = std::max(tau, (reads_floor - 0.5f) / depth);
    }
    return std::min(std::max(tau, 1e-6f), 0.5f);
}

double CountObservationModel::clear_probability(double a, double b,
                                               double tau)
{
    // 1 - I_tau(a, b), the upper tail, which keeps its precision for the
    // tiny a of a spurious allele, where it is of order a.
    const double p = boost::math::ibetac(a, b, tau, IbetaPolicy{});
    return std::max(p, std::numeric_limits<double>::min());
}

double CountObservationModel::floor_probability(float kappa, int size,
                                                float depth) const
{
    if (size <= 1)
    {
        // The only allele present takes every read, so only the assay can
        // lose it. Expected reads are the depth, well above T.
        return 0.0;
    }
    const float tau = reporting_floor(depth);
    return boost::math::ibeta(static_cast<double>(kappa),
                              static_cast<double>(kappa) * (size - 1),
                              static_cast<double>(tau), IbetaPolicy{});
}

float CountObservationModel::combine_dropout(double floor, int size,
                                             float q_neg)
{
    if (size <= 1)
    {
        return std::min(1.0f - 1e-7f, std::max(1e-7f, q_neg));
    }
    const double both = floor + (1.0 - floor) * q_neg;
    return static_cast<float>(std::min(1.0 - 1e-7, std::max(1e-7, both)));
}

float CountObservationModel::assay_rate(const SampleErrorState &state,
                                        int num_alleles) const
{
    return std::min(0.5f, state.eps_neg * max_eps_neg /
                              static_cast<float>(std::max(1, num_alleles)));
}

float CountObservationModel::dropout_probability(float kappa, int size,
                                                 float depth,
                                                 float q_neg) const
{
    return combine_dropout(floor_probability(kappa, size, depth), size, q_neg);
}

void CountObservationModel::compute_sample_cache(
    const SampleErrorState &state, const std::vector<float> &bucket_depths,
    const std::vector<Observation> &observations,
    ObservationSampleCache &cache) const
{
    const int num_buckets = static_cast<int>(bucket_depths.size());
    const int max_size = std::max(1, state.max_latent);
    const int block_len = num_buckets * max_size * 2;
    // The assay's own dropout rate is scaled per allele by the locus's
    // allele count, exactly as the presence/absence model scales it, so the
    // table holds one block per allele count the sample's observed loci
    // have (model review, A5: one count for every locus made a locus's rate
    // depend on which locus the sample happened to observe first). The
    // floor's tail does not depend on the count and is computed once.
    int max_alleles = 2;
    for (const Observation &obs : observations)
    {
        if (obs.calls != nullptr)
        {
            max_alleles = std::max(max_alleles, obs.num_alleles());
        }
    }
    cache.dropout_offsets.assign(max_alleles + 1, -1);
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
        // No observed locus: one block, which nothing reads.
        cache.dropout_offsets[2] = 0;
        total = block_len;
    }

    cache.offsets.assign(observations.size(), -1);
    for (std::size_t l = 0; l < observations.size(); ++l)
    {
        const Observation &obs = observations[l];
        if (obs.calls == nullptr or obs.reads == nullptr)
        {
            continue;
        }
        int reported = 0;
        for (const int e : *obs.calls)
        {
            reported += (e == 1);
        }
        // A locus reporting one allele fixes its count at the depth, so the
        // Dirichlet-multinomial term is zero however the latent falls.
        if (reported < 2)
        {
            continue;
        }
        cache.offsets[l] = total;
        total += block_size(obs.num_alleles(), reported);
    }
    cache.values.assign(total, 0.0f);

    // Dropout, per (allele count, depth bucket, latent genotype size).
    std::vector<double> floor_tail(static_cast<std::size_t>(num_buckets) * max_size, 0.0);
    for (int b = 0; b < num_buckets; ++b)
    {
        for (int s = 1; s <= max_size; ++s)
        {
            floor_tail[b * max_size + (s - 1)] =
                floor_probability(state.kappa, s, bucket_depths[b]);
        }
    }
    // Proposal floor tail per depth bucket at s_prop = max(2, state.max_latent).
    const int prop_size = std::max(2, state.max_latent);
    cache.proposal_floor.resize(static_cast<std::size_t>(num_buckets));
    for (int b = 0; b < num_buckets; ++b)
    {
        cache.proposal_floor[b] =
            prop_size <= max_size
                ? floor_tail[b * max_size + (prop_size - 1)]
                : floor_probability(state.kappa, prop_size, bucket_depths[b]);
    }
    cache.proposal_floor_kappa = state.kappa;
    cache.proposal_floor_max_latent = state.max_latent;
    for (int n = 0; n < static_cast<int>(cache.dropout_offsets.size()); ++n)
    {
        const int start = cache.dropout_offsets[n];
        if (start < 0)
        {
            continue;
        }
        const float q_neg = assay_rate(state, n);
        for (int b = 0; b < num_buckets; ++b)
        {
            for (int s = 1; s <= max_size; ++s)
            {
                const float delta =
                    combine_dropout(floor_tail[b * max_size + (s - 1)], s, q_neg);
                const int at = start + (b * max_size + (s - 1)) * 2;
                cache.values[at] = std::log1p(-delta);
                cache.values[at + 1] = std::log(delta);
            }
        }
    }
    // Read counts, per locus that reported more than one allele.
    const float kappa = state.kappa;
    for (std::size_t l = 0; l < observations.size(); ++l)
    {
        const int off = cache.offsets[l];
        if (off < 0)
        {
            continue;
        }
        const Observation &obs = observations[l];
        const int n = obs.num_alleles();
        const float rho =
            std::max(1e-6f, state.eps_pos * max_eps_pos / static_cast<float>(n));
        const float alpha_err = kappa * rho;
        const double lg_kappa = std::lgamma(static_cast<double>(kappa));
        const double lg_err = std::lgamma(static_cast<double>(alpha_err));

        float *diff = &cache.values[off];
        // The multinomial coefficient. It depends on the counts alone, so
        // it cancels from every acceptance ratio, but leaving it out would
        // put the reported log likelihood on a scale of its own and shift
        // the tempered posteriors against each other by a chain-dependent
        // amount, which the ladder's swaps would feel.
        float sum_err = static_cast<float>(
            std::lgamma(static_cast<double>(obs.depth) + 1.0));
        int reported = 0;
        for (int j = 0; j < n; ++j)
        {
            if ((*obs.calls)[j] != 1)
            {
                continue;
            }
            ++reported;
            const double y = (*obs.reads)[j];
            sum_err -= static_cast<float>(std::lgamma(y + 1.0));
            const double as_latent =
                std::lgamma(y + static_cast<double>(kappa)) - lg_kappa;
            const double as_error =
                std::lgamma(y + static_cast<double>(alpha_err)) - lg_err;
            diff[j] = static_cast<float>(as_latent - as_error);
            sum_err += static_cast<float>(as_error);
        }
        cache.values[off + n] = sum_err;

        float *norm = &cache.values[off + n + 1];
        const double depth = static_cast<double>(obs.depth);
        // The reads are those of alleles that cleared the floor, so the
        // Dirichlet-multinomial over the reported alleles is conditioned on
        // each clearing it: divided by each one's chance, under its
        // Beta(alpha_a, alpha_0 - alpha_a) share among the reported alleles,
        // of a share of at least tau (independence across alleles, as for
        // the dropout). For a true allele this is the subset's normaliser;
        // the reporting probability (1 - delta at the latent genotype's
        // size) is charged in log_likelihood, and the two cancel only when
        // the floor hid nothing. For a spurious allele, at concentration
        // kappa rho, it cancels the order-rho mass the untruncated term puts
        // on its reads, so it pays e+ once, in the reporting factor, and its
        // reads above the floor are about log-uniform (model review, A1
        // and A2). Only tp + fp = reported is ever read.
        const int depth_b = std::min(obs.depth_bucket, num_buckets - 1);
        const double tau =
            static_cast<double>(reporting_floor(bucket_depths[depth_b]));
        const double k = static_cast<double>(kappa);
        const double e = static_cast<double>(alpha_err);
        for (int tp = 0; tp <= reported; ++tp)
        {
            const int fp = reported - tp;
            const double a0 = k * tp + e * fp;
            if (!(a0 > 0.0))
            {
                norm[tp] = neg_inf;
                continue;
            }
            double value = std::lgamma(a0) - std::lgamma(depth + a0);
            if (tp > 0)
            {
                double clear_tp = 0.0;
                if (fp == 0 and reported <= max_size and
                    floor_tail[depth_b * max_size + (reported - 1)] <= 0.5)
                {
                    clear_tp =
                        1.0 - floor_tail[depth_b * max_size + (reported - 1)];
                }
                else
                {
                    clear_tp = clear_probability(k, a0 - k, tau);
                }
                value -= tp * std::log(clear_tp);
            }
            if (fp > 0)
            {
                value -= fp * std::log(clear_probability(e, a0 - e, tau));
            }
            norm[tp] = static_cast<float>(value);
        }
    }
}

ObservationErrorTerms CountObservationModel::error_terms(
    const SampleErrorState &state, const Observation &obs,
    const ObservationSampleCache &cache) const
{
    const int n = obs.num_alleles();
    const float q_pos = state.eps_pos * max_eps_pos / static_cast<float>(n);
    ObservationErrorTerms terms;
    // Absent alleles keep the presence/absence false-positive process: a
    // spurious call is a sequencing or contamination artefact, and nothing
    // in the read counts identifies its rate better than the calls do.
    terms.log_true_negative = std::log1p(-q_pos);
    terms.log_false_positive = std::log(q_pos);

    const int max_size = std::max(1, state.max_latent);
    // The block for this locus's allele count; a locus the sample misses
    // may have a count no observed locus has, and nothing reads its terms.
    const int block = n < static_cast<int>(cache.dropout_offsets.size()) and
                              cache.dropout_offsets[n] >= 0
                          ? cache.dropout_offsets[n]
                          : 0;
    const int at = block + (obs.depth_bucket * max_size) * 2;
    terms.by_size = at;
    terms.max_size = max_size;
    // The scalar is the assay's half of the reporting probability alone.
    // Where the counts are informative only that half survives into the
    // likelihood; see log_likelihood.
    const float q_neg = assay_rate(state, n);
    terms.log_true_positive = std::log1p(-q_neg);
    terms.log_false_negative = cache.values[at + 1];

    const int off = obs.locus < static_cast<int>(cache.offsets.size())
                        ? cache.offsets[obs.locus]
                        : -1;
    if (off >= 0)
    {
        terms.dm_alleles = off;
        terms.dm_norm = off + n + 1;
        int reported = 0;
        for (const int e : *obs.calls)
        {
            reported += (e == 1);
        }
        terms.num_reported = reported;
    }
    return terms;
}

float CountObservationModel::log_likelihood(
    const std::vector<int> &latent_alleles, const Observation &obs,
    const ObservationErrorTerms &terms, const ObservationSampleCache &cache) const
{
    const std::vector<int> &observed = *obs.calls;
    const float *by_size = &cache.values[terms.by_size];
    const float *dm_alleles =
        terms.dm_alleles >= 0 ? &cache.values[terms.dm_alleles] : nullptr;
    const int size = static_cast<int>(latent_alleles.size());
    if (size == 0)
    {
        return neg_inf;
    }

    int observed_positives = 0;
    for (const int e : observed)
    {
        observed_positives += (e & 1);
    }
    int tp = 0;
    float dm = 0.0f;
    if (dm_alleles != nullptr)
    {
        for (const int a : latent_alleles)
        {
            tp += (observed[a] & 1);
            dm += dm_alleles[a];
        }
    }
    else
    {
        for (const int a : latent_alleles)
        {
            tp += (observed[a] & 1);
        }
    }
    const int fn = size - tp;
    const int fp = observed_positives - tp;
    const int tn = static_cast<int>(observed.size()) - observed_positives - fn;

    // Dropout saturates in the latent genotype's size, so sizes past the
    // table's end take its last entry rather than a fresh Beta tail.
    const int idx = std::min(size, terms.max_size) - 1;
    const int stride = 2;
    // Guarded because a log term can legitimately be -inf and multiplying
    // it by a zero count would give NaN rather than nothing.
    //
    // A present allele goes unreported for two reasons: the assay loses
    // it outright, or its reads fall under the floor. Each reported true
    // allele pays the chance of neither, 1 - delta at the latent
    // genotype's size, and the reads are those of alleles that cleared,
    // so their density is divided by the chance of clearing among the
    // reported alleles (the normaliser in the cache). The floor's factor
    // and that normaliser cancel when the floor hid no latent allele;
    // when it hid some they do not, and the difference is what charges a
    // latent genotype for the alleles it says the floor hid (model
    // review, A1). Cancelling them always, as the term once did, favoured
    // one more latent allele by about 1.6 a locus at depth 100.
    float res = 0.0f;
    if (tp > 0)
    {
        res += by_size[idx * stride] * tp;
    }
    if (fn > 0) res += by_size[idx * stride + 1] * fn;
    if (tn > 0) res += terms.log_true_negative * tn;
    if (fp > 0) res += terms.log_false_positive * fp;

    if (dm_alleles != nullptr)
    {
        const int n = static_cast<int>(observed.size());
        res += dm + dm_alleles[n] + cache.values[terms.dm_norm + tp];
    }
    return res;
}

// The proposal weighs each allele by what its reads say. A reported allele
// at a large fraction of the locus is a lineage; one just over the floor
// could be either, and the comparison is against the fraction a spurious
// call would reach. An unreported allele is a candidate only in as much as
// the floor could have hidden it, which is one Beta tail for the whole
// locus rather than one per allele.
float CountObservationModel::proposal_probability(
    const Observation &obs, int allele, const SampleErrorState &state) const
{
    return proposal_probability(obs, allele, state,
                                hidden_probability(obs, state));
}

float CountObservationModel::hidden_probability(
    const Observation &obs, const SampleErrorState &state,
    const ObservationSampleCache *cache) const
{
    const float q_neg = assay_rate(state, obs.num_alleles());
    const int prop_size = std::max(2, state.max_latent);
    if (cache != nullptr and !cache->proposal_floor.empty() and
        cache->proposal_floor_kappa == state.kappa and
        cache->proposal_floor_max_latent == state.max_latent)
    {
        const int b = std::max(
            0, std::min(obs.depth_bucket,
                        static_cast<int>(cache->proposal_floor.size()) - 1));
        return clamp_p(0.5f *
                       combine_dropout(cache->proposal_floor[b], prop_size,
                                       q_neg));
    }
    return clamp_p(0.5f * dropout_probability(state.kappa, prop_size,
                                              obs.depth, q_neg));
}

float CountObservationModel::proposal_probability(
    const Observation &obs, int allele, const SampleErrorState &state,
    float hidden) const
{
    if ((*obs.calls)[allele] != 1)
    {
        return hidden;
    }
    const int n = obs.num_alleles();
    const float f = (obs.depth > 0.0f and obs.reads != nullptr)
                        ? (*obs.reads)[allele] / obs.depth
                        : 0.5f;
    const float rho = std::max(floor_fraction,
                               state.eps_pos * max_eps_pos / (2.0f * n));
    return clamp_p(f / (f + rho));
}

// The proposal is the independent inclusions above, conditioned on the
// genotype being non-empty and no larger than the lineage bound -- the two
// things the target admits. All unreported alleles share the same inclusion
// probability `hidden`, so their count is Binomial(num_unrep, hidden) and
// their subset given that count is uniform. Collapsing them leaves a backward
// DP over only the reported alleles (typically 1-4) plus a prefix sum over the
// Binomial tail, giving the exact same proposal distribution with an order of
// magnitude fewer DP transitions, logs, and RNG draws.
namespace
{
constexpr int max_table = 4096;
constexpr double binom_log_underflow_guard = -500.0;

// Fill pmf[0..k_max] and cumulative sum cum[0..k_max] for Binomial(num_unrep,
// hidden), scaled by exp(-log_shift) when (1 - hidden)^num_unrep would
// underflow IEEE double.
void build_unrep_binom(int num_unrep, double hidden, int k_max, double *pmf,
                       double *cum, double &log_shift)
{
    log_shift = 0.0;
    if (num_unrep == 0)
    {
        pmf[0] = 1.0;
        cum[0] = 1.0;
        return;
    }
    const double log1m_h = std::log1p(-hidden);
    const double log_b0 = static_cast<double>(num_unrep) * log1m_h;
    if (log_b0 > binom_log_underflow_guard)
    {
        const double odds = hidden / (1.0 - hidden);
        pmf[0] = std::exp(log_b0);
        cum[0] = pmf[0];
        for (int k = 1; k <= k_max; ++k)
        {
            pmf[k] = pmf[k - 1] *
                     (static_cast<double>(num_unrep - k + 1) /
                      static_cast<double>(k)) *
                     odds;
            cum[k] = cum[k - 1] + pmf[k];
        }
        return;
    }
    const double log_h = std::log(hidden);
    const double lg_u1 = std::lgamma(static_cast<double>(num_unrep) + 1.0);
    double peak = -std::numeric_limits<double>::infinity();
    for (int k = 0; k <= k_max; ++k)
    {
        const double lp =
            lg_u1 - std::lgamma(static_cast<double>(k) + 1.0) -
            std::lgamma(static_cast<double>(num_unrep - k) + 1.0) +
            static_cast<double>(k) * log_h +
            static_cast<double>(num_unrep - k) * log1m_h;
        pmf[k] = lp;
        if (lp > peak)
        {
            peak = lp;
        }
    }
    log_shift = peak;
    double acc = 0.0;
    for (int k = 0; k <= k_max; ++k)
    {
        pmf[k] = std::exp(pmf[k] - peak);
        acc += pmf[k];
        cum[k] = acc;
    }
}

// Fill the backward feasibility table over the `num_rep` reported alleles,
// where `feasible[j * cols + c]` is the probability (times exp(-log_shift))
// that choosing `c` of the first `j` reported alleles finishes with total
// genotype size in [1, bound].
void fill_reported_feasible(const float *p_rep, int num_rep, int num_unrep,
                            int bound, int c_max, const double *bin_cum,
                            double *feasible)
{
    const int cols = c_max + 1;
    for (int c = 0; c <= c_max; ++c)
    {
        const int lo = (c == 0) ? 1 : 0;
        const int hi = std::min(num_unrep, bound - c);
        feasible[num_rep * cols + c] =
            (lo <= hi) ? (bin_cum[hi] - (lo > 0 ? bin_cum[lo - 1] : 0.0)) : 0.0;
    }
    for (int j = num_rep - 1; j >= 0; --j)
    {
        const double pj = static_cast<double>(p_rep[j]);
        const double qj = 1.0 - pj;
        const double *next_row = &feasible[(j + 1) * cols];
        double *row = &feasible[j * cols];
        for (int c = 0; c < c_max; ++c)
        {
            row[c] = pj * next_row[c + 1] + qj * next_row[c];
        }
        row[c_max] = qj * next_row[c_max];
    }
}
}  // namespace

template <typename Rng>
float CountObservationModel::sample_latent_genotype_impl(
    Rng &sampler, const Observation &obs, int max_lineages,
    const SampleErrorState &state, std::vector<int> &latent,
    const ObservationSampleCache *cache) const
{
    const std::vector<int> &calls = *obs.calls;
    const int n = static_cast<int>(calls.size());
    const int bound = std::min(max_lineages, n);
    latent.clear();
    if (bound <= 0 or n <= 0)
    {
        return neg_inf;
    }

    const float hidden = hidden_probability(obs, state, cache);
    const float rho = std::max(floor_fraction,
                               state.eps_pos * max_eps_pos / (2.0f * n));
    const bool have_reads = (obs.depth > 0.0f and obs.reads != nullptr);
    const float inv_depth = have_reads ? (1.0f / obs.depth) : 0.0f;

    int rep_idx_stack[max_alleles_supported];
    float p_rep_stack[max_alleles_supported];
    std::vector<int> rep_idx_heap;
    std::vector<float> p_rep_heap;
    int *rep_idx = rep_idx_stack;
    float *p_rep = p_rep_stack;
    if (n > max_alleles_supported)
    {
        rep_idx_heap.resize(static_cast<std::size_t>(n));
        p_rep_heap.resize(static_cast<std::size_t>(n));
        rep_idx = rep_idx_heap.data();
        p_rep = p_rep_heap.data();
    }

    int num_rep = 0;
    for (int j = 0; j < n; ++j)
    {
        if (calls[j] == 1)
        {
            const float f = have_reads ? ((*obs.reads)[j] * inv_depth) : 0.5f;
            rep_idx[num_rep] = j;
            p_rep[num_rep] = clamp_p(f / (f + rho));
            ++num_rep;
        }
    }
    const int num_unrep = n - num_rep;
    const int k_max = std::min(num_unrep, bound);
    const int c_max = std::min(num_rep, bound);
    const int cols = c_max + 1;

    double bin_pmf_stack[max_alleles_supported + 1];
    double bin_cum_stack[max_alleles_supported + 1];
    std::vector<double> bin_pmf_heap;
    std::vector<double> bin_cum_heap;
    double *bin_pmf = bin_pmf_stack;
    double *bin_cum = bin_cum_stack;
    if (k_max > max_alleles_supported)
    {
        bin_pmf_heap.resize(static_cast<std::size_t>(k_max + 1));
        bin_cum_heap.resize(static_cast<std::size_t>(k_max + 1));
        bin_pmf = bin_pmf_heap.data();
        bin_cum = bin_cum_heap.data();
    }

    double log_shift = 0.0;
    build_unrep_binom(num_unrep, static_cast<double>(hidden), k_max, bin_pmf,
                      bin_cum, log_shift);

    double feasible_stack[max_table];
    std::vector<double> feasible_heap;
    double *feasible = feasible_stack;
    const int table_len = (num_rep + 1) * cols;
    if (table_len > max_table)
    {
        feasible_heap.resize(static_cast<std::size_t>(table_len));
        feasible = feasible_heap.data();
    }

    fill_reported_feasible(p_rep, num_rep, num_unrep, bound, c_max, bin_cum,
                           feasible);

    if (!(feasible[0] > 0.0))
    {
        // Nothing the bounds admit is reachable; hand back the allele with
        // the most reads and let the ratio reject it.
        int best = 0;
        for (int j = 1; j < n; ++j)
        {
            if (obs.reads != nullptr and (*obs.reads)[j] > (*obs.reads)[best])
            {
                best = j;
            }
        }
        latent.push_back(best);
        return neg_inf;
    }

    double log_unnorm = 0.0;
    int c = 0;
    for (int j = 0; j < num_rep; ++j)
    {
        const double pj = static_cast<double>(p_rep[j]);
        const double f_up =
            (c + 1 <= c_max) ? feasible[(j + 1) * cols + (c + 1)] : 0.0;
        const double include = pj * f_up / feasible[j * cols + c];
        if (sampler.sample_unif() < include)
        {
            latent.push_back(rep_idx[j]);
            log_unnorm += std::log(pj);
            ++c;
        }
        else
        {
            log_unnorm += std::log1p(-pj);
        }
    }

    const int lo = (c == 0) ? 1 : 0;
    const int hi = std::min(num_unrep, bound - c);
    int k_unrep = lo;
    if (lo < hi)
    {
        const double w_total = feasible[num_rep * cols + c];
        const double u = static_cast<double>(sampler.sample_unif()) * w_total;
        double acc = 0.0;
        for (int k = lo; k <= hi; ++k)
        {
            acc += bin_pmf[k];
            if (u < acc or k == hi)
            {
                k_unrep = k;
                break;
            }
        }
    }

    if (num_unrep > 0)
    {
        const double h = static_cast<double>(hidden);
        if (k_unrep > 0)
        {
            log_unnorm += static_cast<double>(k_unrep) * std::log(h);
        }
        if (num_unrep - k_unrep > 0)
        {
            log_unnorm +=
                static_cast<double>(num_unrep - k_unrep) * std::log1p(-h);
        }
    }

    if (k_unrep > 0)
    {
        int unrep_stack[max_alleles_supported];
        std::vector<int> unrep_heap;
        int *unrep_idx = unrep_stack;
        if (num_unrep > max_alleles_supported)
        {
            unrep_heap.resize(static_cast<std::size_t>(num_unrep));
            unrep_idx = unrep_heap.data();
        }
        int u_pos = 0;
        for (int j = 0; j < n; ++j)
        {
            if (calls[j] != 1)
            {
                unrep_idx[u_pos++] = j;
            }
        }
        for (int t = 0; t < k_unrep; ++t)
        {
            const int pick =
                t + sampler.sample_random_int(0, num_unrep - 1 - t);
            std::swap(unrep_idx[t], unrep_idx[pick]);
            latent.push_back(unrep_idx[t]);
        }
        std::sort(latent.begin(), latent.end());
    }

    return static_cast<float>(log_unnorm - (log_shift + std::log(feasible[0])));
}

float CountObservationModel::sample_latent_genotype(
    Sampler &sampler, const Observation &obs, int max_lineages,
    const SampleErrorState &state, std::vector<int> &latent,
    const ObservationSampleCache *cache) const
{
    return sample_latent_genotype_impl(sampler, obs, max_lineages, state,
                                       latent, cache);
}

float CountObservationModel::sample_latent_genotype(
    moire_parallel::DetRng &rng, const Observation &obs, int max_lineages,
    const SampleErrorState &state, std::vector<int> &latent,
    const ObservationSampleCache *cache) const
{
    return sample_latent_genotype_impl(rng, obs, max_lineages, state, latent,
                                       cache);
}

float CountObservationModel::latent_genotype_log_density(
    const Observation &obs, int max_lineages, const SampleErrorState &state,
    const std::vector<int> &latent, const ObservationSampleCache *cache) const
{
    const std::vector<int> &calls = *obs.calls;
    const int n = static_cast<int>(calls.size());
    const int bound = std::min(max_lineages, n);
    if (latent.empty() or static_cast<int>(latent.size()) > max_lineages or
        bound <= 0)
    {
        return neg_inf;
    }

    const float hidden = hidden_probability(obs, state, cache);
    const float rho = std::max(floor_fraction,
                               state.eps_pos * max_eps_pos / (2.0f * n));
    const bool have_reads = (obs.depth > 0.0f and obs.reads != nullptr);
    const float inv_depth = have_reads ? (1.0f / obs.depth) : 0.0f;

    float p_rep_stack[max_alleles_supported];
    std::vector<float> p_rep_heap;
    float *p_rep = p_rep_stack;
    if (n > max_alleles_supported)
    {
        p_rep_heap.resize(static_cast<std::size_t>(n));
        p_rep = p_rep_heap.data();
    }

    double log_unnorm = 0.0;
    int num_rep = 0;
    int k_unrep = 0;
    std::size_t lat_pos = 0;
    const std::size_t lat_size = latent.size();
    for (int j = 0; j < n; ++j)
    {
        const bool in_latent = (lat_pos < lat_size and latent[lat_pos] == j);
        if (in_latent)
        {
            ++lat_pos;
        }
        if (calls[j] == 1)
        {
            const float f = have_reads ? ((*obs.reads)[j] * inv_depth) : 0.5f;
            const float pj = clamp_p(f / (f + rho));
            p_rep[num_rep++] = pj;
            log_unnorm += in_latent ? std::log(static_cast<double>(pj))
                                    : std::log1p(-static_cast<double>(pj));
        }
        else if (in_latent)
        {
            ++k_unrep;
        }
    }
    const int num_unrep = n - num_rep;
    if (num_unrep > 0)
    {
        const double h = static_cast<double>(hidden);
        if (k_unrep > 0)
        {
            log_unnorm += static_cast<double>(k_unrep) * std::log(h);
        }
        if (num_unrep - k_unrep > 0)
        {
            log_unnorm +=
                static_cast<double>(num_unrep - k_unrep) * std::log1p(-h);
        }
    }

    const int k_max = std::min(num_unrep, bound);
    const int c_max = std::min(num_rep, bound);

    double bin_pmf_stack[max_alleles_supported + 1];
    double bin_cum_stack[max_alleles_supported + 1];
    double f_stack[max_alleles_supported + 1];
    std::vector<double> bin_pmf_heap;
    std::vector<double> bin_cum_heap;
    std::vector<double> f_heap;
    double *bin_pmf = bin_pmf_stack;
    double *bin_cum = bin_cum_stack;
    double *f = f_stack;
    if (k_max > max_alleles_supported)
    {
        bin_pmf_heap.resize(static_cast<std::size_t>(k_max + 1));
        bin_cum_heap.resize(static_cast<std::size_t>(k_max + 1));
        bin_pmf = bin_pmf_heap.data();
        bin_cum = bin_cum_heap.data();
    }
    if (c_max > max_alleles_supported)
    {
        f_heap.resize(static_cast<std::size_t>(c_max + 1));
        f = f_heap.data();
    }

    double log_shift = 0.0;
    build_unrep_binom(num_unrep, static_cast<double>(hidden), k_max, bin_pmf,
                      bin_cum, log_shift);

    for (int c = 0; c <= c_max; ++c)
    {
        const int lo = (c == 0) ? 1 : 0;
        const int hi = std::min(num_unrep, bound - c);
        f[c] = (lo <= hi) ? (bin_cum[hi] - (lo > 0 ? bin_cum[lo - 1] : 0.0))
                          : 0.0;
    }
    for (int j = num_rep - 1; j >= 0; --j)
    {
        const double pj = static_cast<double>(p_rep[j]);
        const double qj = 1.0 - pj;
        for (int c = 0; c < c_max; ++c)
        {
            f[c] = pj * f[c + 1] + qj * f[c];
        }
        f[c_max] = qj * f[c_max];
    }

    if (!(f[0] > 0.0))
    {
        return neg_inf;
    }
    return static_cast<float>(log_unnorm - (log_shift + std::log(f[0])));
}

namespace
{
double log_clear_and_grad(double a, double b, double tau, double &d_a,
                          double &d_b)
{
    const double c = CountObservationModel::clear_probability(a, b, tau);
    const double lc = std::log(c);
    const double floor_min = std::numeric_limits<double>::min();
    const double da = ibeta_fd_rel_step * a;
    const double db = ibeta_fd_rel_step * b;

    const double ca_hi =
        CountObservationModel::clear_probability(a + da, b, tau);
    const double ca_lo =
        CountObservationModel::clear_probability(a - da, b, tau);
    d_a = (ca_hi <= floor_min and ca_lo <= floor_min)
              ? 0.0
              : (std::log(ca_hi) - std::log(ca_lo)) / (2.0 * da);

    const double cb_hi =
        CountObservationModel::clear_probability(a, b + db, tau);
    const double cb_lo =
        CountObservationModel::clear_probability(a, b - db, tau);
    d_b = (cb_hi <= floor_min and cb_lo <= floor_min)
              ? 0.0
              : (std::log(cb_hi) - std::log(cb_lo)) / (2.0 * db);
    return lc;
}
}  // namespace

void CountObservationModel::prepare_eval_cache(
    const std::vector<Observation> &observations,
    const std::vector<const std::vector<int> *> &latents,
    const std::vector<float> &bucket_depths, int max_latent,
    CountSampleEvalCache &cache) const
{
    cache.has_empty_latent = false;
    cache.loci.clear();
    cache.unique_floors.clear();
    cache.tp_reads.clear();
    cache.tp_lgamma_p1.clear();
    cache.fp_reads.clear();
    cache.fp_lgamma_p1.clear();

    const int max_size = std::max(1, max_latent);
    const int num_buckets = static_cast<int>(bucket_depths.size());

    auto add_floor = [&](double tau, int size) -> int {
        if (size <= 1)
        {
            return -1;
        }
        for (std::size_t idx = 0; idx < cache.unique_floors.size(); ++idx)
        {
            if (cache.unique_floors[idx].size == size and
                cache.unique_floors[idx].tau == tau)
            {
                return static_cast<int>(idx);
            }
        }
        cache.unique_floors.push_back({tau, size});
        return static_cast<int>(cache.unique_floors.size() - 1);
    };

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
        const int s_eff = std::min(size, max_size);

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

        const float bucket_depth =
            num_buckets > 0
                ? bucket_depths[std::min(obs.depth_bucket, num_buckets - 1)]
                : obs.depth;
        const double tau = static_cast<double>(reporting_floor(bucket_depth));

        CountLocusSummary sum;
        sum.num_alleles = n;
        sum.s_eff = s_eff;
        sum.floor_slot = (s_eff >= 2 and (tp > 0 or fn > 0))
                             ? add_floor(tau, s_eff)
                             : -1;
        sum.tp = tp;
        sum.fn = fn;
        sum.fp = fp;
        sum.tn = tn;
        sum.reported = reported;
        sum.tau = tau;
        sum.depth = static_cast<double>(obs.depth);
        sum.has_dm = (obs.reads != nullptr and reported >= 2);
        if (sum.has_dm)
        {
            sum.lgamma_depth_p1 = math_fast::fast_lgamma_pos(sum.depth + 1.0);
            sum.tp_reads_begin = static_cast<int>(cache.tp_reads.size());
            sum.fp_reads_begin = static_cast<int>(cache.fp_reads.size());
            for (int j = 0; j < n; ++j)
            {
                if (observed[j] != 1)
                {
                    continue;
                }
                const double y = static_cast<double>((*obs.reads)[j]);
                const double lg_yp1 = math_fast::fast_lgamma_pos(y + 1.0);
                const bool in_latent =
                    std::find(latent.begin(), latent.end(), j) != latent.end();
                if (in_latent)
                {
                    cache.tp_reads.push_back(y);
                    cache.tp_lgamma_p1.push_back(lg_yp1);
                }
                else
                {
                    cache.fp_reads.push_back(y);
                    cache.fp_lgamma_p1.push_back(lg_yp1);
                }
            }
            sum.tp_reads_end = static_cast<int>(cache.tp_reads.size());
            sum.fp_reads_end = static_cast<int>(cache.fp_reads.size());
            if (fp == 0 and tp >= 2)
            {
                sum.clear_tp_slot = add_floor(tau, tp);
            }
        }
        cache.loci.push_back(sum);
    }
}

double CountObservationModel::log_likelihood_and_grad(
    CountSampleEvalCache &cache, double eps_pos, double eps_neg, double kappa,
    double &d_eps_pos, double &d_eps_neg, double &d_kappa) const
{
    d_eps_pos = 0.0;
    d_eps_neg = 0.0;
    d_kappa = 0.0;
    const double neg_inf_d = -std::numeric_limits<double>::infinity();
    if (cache.has_empty_latent or !(kappa > 0.0) or !(eps_pos > 0.0) or
        !(eps_pos < 1.0) or !(eps_neg > 0.0) or !(eps_neg < 1.0))
    {
        return neg_inf_d;
    }

    const std::size_t n_floors = cache.unique_floors.size();
    cache.floor_val.resize(n_floors);
    cache.floor_dk.resize(n_floors);
    cache.clear_val.resize(n_floors);
    cache.log_clear_dk.resize(n_floors);

    const double floor_min = std::numeric_limits<double>::min();
    const double dk = ibeta_fd_rel_step * kappa;
    const double kp = kappa + dk;
    const double km = kappa - dk;
    const double inv_2dk = 1.0 / (2.0 * dk);
    for (std::size_t idx = 0; idx < n_floors; ++idx)
    {
        const double tau = cache.unique_floors[idx].tau;
        const double sm1 = static_cast<double>(cache.unique_floors[idx].size - 1);
        const double f = boost::math::ibeta(kappa, kappa * sm1, tau, IbetaPolicy{});
        const double c = clear_probability(kappa, kappa * sm1, tau);
        double df = 0.0;
        double d_log_c = 0.0;
        if (f <= 0.5)
        {
            if (f > floor_min)
            {
                const double f_hi =
                    boost::math::ibeta(kp, kp * sm1, tau, IbetaPolicy{});
                const double f_lo =
                    boost::math::ibeta(km, km * sm1, tau, IbetaPolicy{});
                df = (f_hi - f_lo) * inv_2dk;
                d_log_c = -df / c;
            }
        }
        else
        {
            const double c_hi = clear_probability(kp, kp * sm1, tau);
            const double c_lo = clear_probability(km, km * sm1, tau);
            if (c_hi > floor_min or c_lo > floor_min)
            {
                d_log_c = (std::log(c_hi) - std::log(c_lo)) * inv_2dk;
                df = -c * d_log_c;
            }
        }
        cache.floor_val[idx] = f;
        cache.floor_dk[idx] = df;
        cache.clear_val[idx] = c;
        cache.log_clear_dk[idx] = d_log_c;
    }

    double lg_kappa = 0.0;
    double dg_kappa = 0.0;
    math_fast::lgamma_digamma_pos(kappa, lg_kappa, dg_kappa);

    const double max_ep = static_cast<double>(max_eps_pos);
    const double max_en = static_cast<double>(max_eps_neg);
    double ll = 0.0;

    for (const CountLocusSummary &loc : cache.loci)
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
        const bool q_neg_clamped = (q_neg_raw >= assay_rate_max);
        const double q_neg = q_neg_clamped ? assay_rate_max : q_neg_raw;
        const double dq_neg_deps_neg = q_neg_clamped ? 0.0 : scale_neg;

        double floor = 0.0;
        double d_floor_dk = 0.0;
        if (loc.floor_slot >= 0)
        {
            floor = cache.floor_val[loc.floor_slot];
            d_floor_dk = cache.floor_dk[loc.floor_slot];
        }
        const double delta_raw =
            (loc.s_eff <= 1) ? q_neg : (floor + (1.0 - floor) * q_neg);
        const bool delta_clamped =
            (delta_raw <= dropout_prob_min or delta_raw >= dropout_prob_max);
        const double delta =
            std::clamp(delta_raw, dropout_prob_min, dropout_prob_max);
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
                d_kappa += d_ll_ddelta * (1.0 - q_neg) * d_floor_dk;
                d_eps_neg += d_ll_ddelta * (1.0 - floor) * dq_neg_deps_neg;
            }
        }

        if (!loc.has_dm)
        {
            continue;
        }

        const bool rho_clamped = (q_pos <= dm_error_rho_min);
        const double rho = rho_clamped ? dm_error_rho_min : q_pos;
        const double drho_deps_pos = rho_clamped ? 0.0 : scale_pos;
        const double alpha_err = kappa * rho;

        double bar_k = 0.0;
        double bar_e = 0.0;

        // Pair each lgamma(y + alpha) with -lgamma(y + 1) and lgamma(depth + 1)
        // with -lgamma(depth + a0) to prevent catastrophic cancellation when
        // read depths are large.
        for (int idx = loc.tp_reads_begin; idx < loc.tp_reads_end; ++idx)
        {
            double lg_yk = 0.0;
            double dg_yk = 0.0;
            math_fast::lgamma_digamma_pos(cache.tp_reads[idx] + kappa, lg_yk,
                                          dg_yk);
            ll += (lg_yk - cache.tp_lgamma_p1[idx]) - lg_kappa;
            bar_k += dg_yk - dg_kappa;
        }
        if (loc.fp > 0)
        {
            double lg_e = 0.0;
            double dg_e = 0.0;
            math_fast::lgamma_digamma_pos(alpha_err, lg_e, dg_e);
            for (int idx = loc.fp_reads_begin; idx < loc.fp_reads_end; ++idx)
            {
                double lg_ye = 0.0;
                double dg_ye = 0.0;
                math_fast::lgamma_digamma_pos(cache.fp_reads[idx] + alpha_err,
                                              lg_ye, dg_ye);
                ll += (lg_ye - cache.fp_lgamma_p1[idx]) - lg_e;
                bar_e += dg_ye - dg_e;
            }
        }

        const double a0 = kappa * loc.tp + alpha_err * loc.fp;
        if (!(a0 > 0.0))
        {
            return neg_inf_d;
        }
        double lg_a0 = 0.0;
        double dg_a0 = 0.0;
        double lg_da0 = 0.0;
        double dg_da0 = 0.0;
        math_fast::lgamma_digamma_pos(a0, lg_a0, dg_a0);
        math_fast::lgamma_digamma_pos(loc.depth + a0, lg_da0, dg_da0);
        ll += lg_a0 + (loc.lgamma_depth_p1 - lg_da0);
        const double bar_a0 = dg_a0 - dg_da0;
        bar_k += bar_a0 * loc.tp;
        bar_e += bar_a0 * loc.fp;

        if (loc.fp == 0)
        {
            ll -= loc.tp * std::log(cache.clear_val[loc.clear_tp_slot]);
            bar_k -= loc.tp * cache.log_clear_dk[loc.clear_tp_slot];
        }
        else
        {
            if (loc.tp > 0)
            {
                double da = 0.0;
                double db = 0.0;
                ll -= loc.tp *
                      log_clear_and_grad(kappa, a0 - kappa, loc.tau, da, db);
                bar_k -= loc.tp * (da + db * (loc.tp - 1));
                bar_e -= loc.tp * (db * loc.fp);
            }
            double da = 0.0;
            double db = 0.0;
            ll -= loc.fp *
                  log_clear_and_grad(alpha_err, a0 - alpha_err, loc.tau, da, db);
            bar_e -= loc.fp * (da + db * (loc.fp - 1));
            bar_k -= loc.fp * (db * loc.tp);
        }

        d_kappa += bar_k + rho * bar_e;
        d_eps_pos += kappa * drho_deps_pos * bar_e;
    }

    return ll;
}
