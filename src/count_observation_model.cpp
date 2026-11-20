#include "count_observation_model.h"

#include "binary_observation_model.h"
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

float clamp_p(float p) { return std::min(max_p, std::max(min_p, p)); }

// The layout of one locus's block in the sample cache. `diff` holds, per
// allele, how much the Dirichlet-multinomial likelihood of its count
// improves when the latent genotype carries it rather than not; `sum_err`
// the value with the latent carrying none of them; `norm` the normaliser
// indexed by the number of reported alleles the latent does and does not
// carry.
int block_size(int num_alleles, int num_reported)
{
    return num_alleles + 1 + (num_reported + 1) * (num_reported + 1);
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
    const double p = boost::math::ibetac(a, b, tau);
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
                              static_cast<double>(tau));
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
        const double tau = static_cast<double>(
            reporting_floor(bucket_depths[std::min(obs.depth_bucket, num_buckets - 1)]));
        const double k = static_cast<double>(kappa);
        const double e = static_cast<double>(alpha_err);
        for (int tp = 0; tp <= reported; ++tp)
        {
            for (int fp = 0; fp <= reported; ++fp)
            {
                const double a0 = k * tp + e * fp;
                if (!(a0 > 0.0))
                {
                    norm[tp * (reported + 1) + fp] = neg_inf;
                    continue;
                }
                double value = std::lgamma(a0) - std::lgamma(depth + a0);
                if (tp + fp == reported)
                {
                    if (tp > 0)
                    {
                        value -= tp * std::log(clear_probability(k, a0 - k, tau));
                    }
                    if (fp > 0)
                    {
                        value -= fp * std::log(clear_probability(e, a0 - e, tau));
                    }
                }
                norm[tp * (reported + 1) + fp] = static_cast<float>(value);
            }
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
        const int reported = terms.num_reported;
        res += dm + dm_alleles[n] +
               cache.values[terms.dm_norm + tp * (reported + 1) + (reported - tp)];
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
    const Observation &obs, const SampleErrorState &state) const
{
    const float q_neg = assay_rate(state, obs.num_alleles());
    return clamp_p(0.5f * dropout_probability(
        state.kappa, std::max(2, state.max_latent), obs.depth, q_neg));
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
// things the target admits. Both the draw and its density come from one
// backward pass: `feasible[j][c]` is the probability that a genotype with
// `c` alleles chosen among the first `j` ends up inside the bounds, which
// gives the forward inclusion probabilities and, at its root, the
// normaliser. Rejection sampling would do the same job, but the bound bites
// exactly when the sample's lineage count is low and the reads are rich,
// which is where the chain spends its time.
namespace
{
constexpr int max_table = 4096;

// Fills `feasible` and returns the number of columns, or 0 if the bounds
// admit nothing.
int build_feasible(const float *p, int n, int bound, double *feasible)
{
    const int cols = std::min(bound, n) + 2;
    if (cols < 2 or (n + 1) * cols > max_table)
    {
        return 0;
    }
    const int cap = cols - 1;  // the absorbing "too many" column
    for (int c = 0; c <= cap; ++c)
    {
        feasible[n * cols + c] = (c >= 1 and c <= bound) ? 1.0 : 0.0;
    }
    for (int j = n - 1; j >= 0; --j)
    {
        for (int c = 0; c <= cap; ++c)
        {
            const int up = std::min(c + 1, cap);
            feasible[j * cols + c] =
                p[j] * feasible[(j + 1) * cols + up] +
                (1.0 - p[j]) * feasible[(j + 1) * cols + c];
        }
    }
    return cols;
}
}  // namespace

float CountObservationModel::sample_latent_genotype(
    Sampler &sampler, const Observation &obs, int max_lineages,
    const SampleErrorState &state, std::vector<int> &latent) const
{
    const int n = obs.num_alleles();
    const float hidden = hidden_probability(obs, state);
    float p[max_alleles_supported];
    for (int j = 0; j < n and j < max_alleles_supported; ++j)
    {
        p[j] = proposal_probability(obs, j, state, hidden);
    }

    double feasible[max_table];
    const int cols = build_feasible(p, n, max_lineages, feasible);
    latent.clear();
    if (cols == 0 or feasible[0] <= 0.0)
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

    const int cap = cols - 1;
    int c = 0;
    for (int j = 0; j < n; ++j)
    {
        const int up = std::min(c + 1, cap);
        const double include =
            p[j] * feasible[(j + 1) * cols + up] / feasible[j * cols + c];
        if (sampler.sample_unif() < include)
        {
            latent.push_back(j);
            c = up;
        }
    }

    return latent_genotype_log_density(obs, max_lineages, state, latent);
}

float CountObservationModel::latent_genotype_log_density(
    const Observation &obs, int max_lineages, const SampleErrorState &state,
    const std::vector<int> &latent) const
{
    const int n = obs.num_alleles();
    if (latent.empty() or static_cast<int>(latent.size()) > max_lineages)
    {
        return neg_inf;
    }
    const float hidden = hidden_probability(obs, state);
    float p[max_alleles_supported];
    for (int j = 0; j < n and j < max_alleles_supported; ++j)
    {
        p[j] = proposal_probability(obs, j, state, hidden);
    }

    double res = 0.0;
    std::size_t k = 0;
    for (int j = 0; j < n; ++j)
    {
        if (k < latent.size() and latent[k] == j)
        {
            ++k;
            res += std::log(p[j]);
        }
        else
        {
            res += std::log1p(-p[j]);
        }
    }

    double feasible[max_table];
    const int cols = build_feasible(p, n, max_lineages, feasible);
    if (cols == 0 or feasible[0] <= 0.0)
    {
        return neg_inf;
    }
    res -= std::log(feasible[0]);
    return static_cast<float>(res);
}
