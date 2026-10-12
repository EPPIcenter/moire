#include "transmission_process.h"

#include "mcmc_utils.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace
{
// Inclusion-exclusion in float can slightly overshoot 1 for large latent
// genotypes (pam = 1 + 1e-5). Clamp so log1p(-pam) stays finite.
float clamp_pam(float x)
{
    constexpr float max_pam = 1.f - std::numeric_limits<float>::epsilon();
    return std::min(max_pam, std::max(0.f, x));
}

// Far enough from the double floor that every term of a linear sum kept
// its precision.
constexpr double min_linear = 1e-250;
}  // namespace

TransmissionProcess::TransmissionProcess(int max_coi, bool point_mass_shortcut)
    : max_coi_(max_coi), point_mass_shortcut_(point_mass_shortcut)
{
    lineage_weights_.resize(max_coi);
    for (int i = 0; i < static_cast<int>(log_factorial_.size()); ++i)
    {
        log_factorial_[i] = std::lgamma(i + 1);
    }
    log_terms_.assign(max_coi + 1, 0.0f);
    weights_.assign(max_coi + 1, 0.0);
    pow_total_.assign(max_coi + 1, 0.0);
}

float TransmissionProcess::log_binom(int x, int size, float log_prob,
                                     float log_not_prob) const
{
    // A count of zero contributes nothing, even against a log of zero
    // (a rate of exactly 0 or 1), where the product would be NaN.
    float log_p = 0.0f;
    if (x > 0)
    {
        log_p += x * log_prob;
    }
    if (size - x > 0)
    {
        log_p += (size - x) * log_not_prob;
    }
    const float log_coef =
        log_factorial_[size] - log_factorial_[x] - log_factorial_[size - x];
    return log_p + log_coef;
}

float TransmissionProcess::log_likelihood(std::vector<int> const &latent,
                                          std::vector<float> const &frequencies,
                                          LineageLaw const &law)
{
    float total_mass = 0;
    const size_t total_alleles = latent.size();

    renormalised_.resize(total_alleles);
    for (size_t j = 0; j < total_alleles; j++)
    {
        renormalised_[j] = frequencies[latent[j]];
        total_mass += renormalised_[j];
    }
    const float log_total = std::log(total_mass);
    for (float &k : renormalised_)
    {
        k = k / total_mass;
    }

    const int top = law.max_lineages();
    // More latent alleles than lineages that could have carried them: a
    // joint move that lowered the bound and kept this locus's latents.
    if (static_cast<int>(total_alleles) > top)
    {
        return -std::numeric_limits<float>::infinity();
    }
    if (law.trials == 0 and point_mass_shortcut_)
    {
        const float pam = clamp_pam(prob_any_missing_(renormalised_, top));
        return std::log1p(-pam) + log_total * top;
    }

    // pam(d) for every lineage count the sum below reaches.
    prob_any_missing_.vectorized(renormalised_, 1, top, pam_);

    // Sum over the lineage count d, in linear space in double:
    // P(d) * (1 - pam(d)) * total^d, then one log. This is the quantity the
    // log-space form computes, without a log and an exp per term.
    const double total = total_mass;
    pow_total_[0] = 1.0;
    for (int i = 1; i <= top; ++i)
    {
        pow_total_[i] = pow_total_[i - 1] * total;
    }
    lineage_weights_.fill(law, weights_);
    // Descending d, the order the weights were summed in before the law was
    // factored out. Stops at the larger of the law's floor and
    // total_alleles: below the first the weights are not written, and below
    // the second there are too few lineages to cover the latent genotype.
    const int floor_d = std::max(law.base, static_cast<int>(total_alleles));
    double sum = 0.0;
    for (int d = top; d >= floor_d; --d)
    {
        const double covered = 1.0 - clamp_pam(pam_[d - 1]);
        sum += weights_[d - 1] * covered * pow_total_[d];
    }
    if (sum >= min_linear)
    {
        return static_cast<float>(std::log(sum));
    }
    return log_space(law, log_total);
}

float TransmissionProcess::log_space(LineageLaw const &law, float log_total)
{
    const size_t total_alleles = renormalised_.size();
    // The weight of d = top - i is Binom(i | trials, 1 - rate): i of the
    // trials failed to add a lineage. Under relatedness that reads as i
    // strains duplicating another, which is the form this had before the
    // law was factored out.
    const int top = law.max_lineages();
    const float log_fail = std::log(static_cast<float>(1.0 - law.rate));
    const float log_hit = std::log(static_cast<float>(law.rate));
    const size_t terms =
        top - std::max(law.base, static_cast<int>(total_alleles));
    for (size_t i = 0; i <= terms; ++i)
    {
        const float pr = log_binom(i, law.trials, log_fail, log_hit);
        const float pam = clamp_pam(pam_[top - i - 1]);
        const float i_res = std::log1p(-pam) + log_total * (top - i);
        log_terms_[i] = pr + i_res;
    }
    return UtilFunctions::logSumExp(log_terms_.begin(),
                                    log_terms_.begin() + (terms + 1));
}

double TransmissionProcess::locus_factors(std::vector<int> const &latent,
                                          std::vector<float> const &frequencies,
                                          std::vector<double> &row,
                                          double &offset)
{
    const int num_alleles = static_cast<int>(latent.size());
    constexpr float max_pam = 1.f - std::numeric_limits<float>::epsilon();

    renormalised_.clear();
    float total = 0.0f;
    for (const int a : latent)
    {
        renormalised_.push_back(frequencies[a]);
        total += frequencies[a];
    }
    for (float &v : renormalised_)
    {
        v /= total;
    }
    prob_any_missing_.vectorized(renormalised_, 1, max_coi_, pam_);

    // f(d) for d = num_alleles..max_coi in linear space, then scaled by its
    // maximum; the offset is the log of that maximum. One log per locus
    // instead of a log1p and an exp per d. Falls back to log space if the
    // maximum is near the double floor.
    row.assign(max_coi_, 0.0);
    double pow_total = 1.0;
    for (int d = 1; d < num_alleles; ++d)
    {
        pow_total *= total;
    }
    double f_max = 0.0;
    for (int d = num_alleles; d <= max_coi_; ++d)
    {
        pow_total *= total;
        const float pam = std::min(max_pam, std::max(0.f, pam_[d - 1]));
        const double f = (1.0 - static_cast<double>(pam)) * pow_total;
        row[d - 1] = f;
        f_max = std::max(f_max, f);
    }
    double log_one_lineage = -std::numeric_limits<double>::infinity();
    if (f_max >= min_linear)
    {
        offset = std::log(f_max);
        if (num_alleles == 1)
        {
            log_one_lineage = std::log(row[0]);
        }
        const double scale = 1.0 / f_max;
        for (int d = num_alleles; d <= max_coi_; ++d)
        {
            row[d - 1] *= scale;
        }
        return log_one_lineage;
    }
    const double log_total = std::log(static_cast<double>(total));
    offset = -std::numeric_limits<double>::infinity();
    for (int d = num_alleles; d <= max_coi_; ++d)
    {
        const float pam = std::min(max_pam, std::max(0.f, pam_[d - 1]));
        const double logf = std::log1p(-static_cast<double>(pam)) + d * log_total;
        row[d - 1] = logf;
        offset = std::max(offset, logf);
    }
    if (num_alleles == 1)
    {
        log_one_lineage = row[0];
    }
    for (int d = num_alleles; d <= max_coi_; ++d)
    {
        row[d - 1] = std::exp(row[d - 1] - offset);
    }
    return log_one_lineage;
}
