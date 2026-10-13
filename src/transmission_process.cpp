#include "transmission_process.h"

#include "mcmc_utils.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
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

void TransmissionProcess::fill_coverage(unsigned present, int max_n)
{
    const int num_alleles = static_cast<int>(latent_share_.size());
    covered_.assign(num_alleles, 0);
    for (size_t f = 0; f < founder_position_.size(); ++f)
    {
        if (present & (1u << f))
        {
            covered_[founder_position_[f]] = 1;
        }
    }
    // The series depends only on the renormalised frequencies and which
    // positions are covered, and each term only on lower ones, so a longer
    // series computed before serves this call exactly.
    const bool cacheable = num_alleles <= 64;
    std::uint64_t mask = 0;
    if (cacheable)
    {
        for (int j = 0; j < num_alleles; ++j)
        {
            if (covered_[j])
            {
                mask |= std::uint64_t{1} << j;
            }
        }
        if (coverage_key_ != latent_share_)
        {
            coverage_key_.assign(latent_share_.begin(), latent_share_.end());
            coverage_used_ = 0;
        }
        for (std::size_t e = 0; e < coverage_used_; ++e)
        {
            auto const &entry = coverage_cache_[e];
            if (entry.covered == mask and entry.max_n >= max_n)
            {
                coverage_.assign(entry.series.begin(),
                                 entry.series.begin() + max_n + 1);
                return;
            }
        }
    }
    compute_coverage(max_n);
    if (cacheable)
    {
        // Entries past coverage_used_ keep their storage for reuse.
        std::size_t e = 0;
        while (e < coverage_used_ and coverage_cache_[e].covered != mask)
        {
            ++e;
        }
        if (e == coverage_used_)
        {
            if (coverage_used_ == max_coverage_entries)
            {
                coverage_used_ = 0;
                e = 0;
            }
            ++coverage_used_;
            if (coverage_cache_.size() < coverage_used_)
            {
                coverage_cache_.emplace_back();
            }
        }
        auto &entry = coverage_cache_[e];
        entry.covered = mask;
        entry.max_n = max_n;
        entry.series.assign(coverage_.begin(), coverage_.end());
    }
}

void TransmissionProcess::compute_coverage(int max_n)
{
    // n! [x^n] e^{r x} prod_{i uncovered} (e^{q_i x} - 1), q the renormalised
    // latent frequencies and r the share of the alleles the present
    // founders cover (covered_): n draws stay in the latent genotype (mass
    // 1) and hit every uncovered allele. Every term is positive, so unlike
    // inclusion-exclusion it keeps its precision for large genotypes.
    const int num_alleles = static_cast<int>(latent_share_.size());
    double covered_share = 0.0;
    for (int j = 0; j < num_alleles; ++j)
    {
        if (covered_[j])
        {
            covered_share += latent_share_[j];
        }
    }
    coverage_.assign(max_n + 1, 0.0);
    coverage_next_.assign(max_n + 1, 0.0);
    coverage_[0] = 1.0;
    for (int n = 1; n <= max_n; ++n)
    {
        coverage_[n] = coverage_[n - 1] * covered_share;
    }
    for (int j = 0; j < num_alleles; ++j)
    {
        if (covered_[j])
        {
            continue;
        }
        const double q = latent_share_[j];
        coverage_next_[0] = 0.0;
        for (int m = 1; m <= max_n; ++m)
        {
            // sum_{i=1..m} C(m, i) a[m - i] q^i, C and q^i carried along.
            double comb_pow = m * q;
            double sum = 0.0;
            for (int i = 1; i <= m; ++i)
            {
                sum += comb_pow * coverage_[m - i];
                comb_pow *= q * (m - i) / (i + 1);
            }
            coverage_next_[m] = sum;
        }
        coverage_.swap(coverage_next_);
    }
}

double TransmissionProcess::prepare_founders(std::vector<int> const &latent,
                                             std::vector<float> const &frequencies,
                                             std::vector<int> const &founders)
{
    const int num_alleles = static_cast<int>(latent.size());
    const int num_founders = static_cast<int>(founders.size());
    double latent_mass = 0.0;
    latent_share_.resize(num_alleles);
    for (int j = 0; j < num_alleles; ++j)
    {
        latent_share_[j] = frequencies[latent[j]];
        latent_mass += latent_share_[j];
    }
    for (double &q : latent_share_)
    {
        q /= latent_mass;
    }
    founder_position_.assign(num_founders, -1);
    for (int f = 0; f < num_founders; ++f)
    {
        for (int j = 0; j < num_alleles; ++j)
        {
            if (latent[j] == founders[f])
            {
                founder_position_[f] = j;
            }
        }
    }
    return latent_mass;
}

bool TransmissionProcess::founder_linear_factors(
    std::vector<int> const &latent, std::vector<float> const &frequencies,
    std::vector<int> const &founders, double mismatch_rate, int top)
{
    const int num_founders = static_cast<int>(founders.size());
    const double latent_mass = prepare_founders(latent, frequencies, founders);
    pow_mass_.resize(top + 1);
    pow_mass_[0] = 1.0;
    for (int n = 1; n <= top; ++n)
    {
        pow_mass_[n] = pow_mass_[n - 1] * latent_mass;
    }
    // Every term is positive, so the linear sum keeps its precision until
    // it nears the floor.
    founder_f_.assign(top, 0.0);
    for (unsigned present = 0; present < (1u << num_founders); ++present)
    {
        int num_present = 0;
        bool possible = true;
        double weight = 1.0;
        for (int f = 0; f < num_founders; ++f)
        {
            if (present & (1u << f))
            {
                ++num_present;
                possible = possible and founder_position_[f] >= 0;
                weight *= 1.0 - mismatch_rate;
            }
            else
            {
                weight *= mismatch_rate;
            }
        }
        if (not possible or weight == 0.0 or num_present > top)
        {
            continue;
        }
        fill_coverage(present, top - num_present);
        for (int d = std::max(num_present, 1); d <= top; ++d)
        {
            const int fresh = d - num_present;
            founder_f_[d - 1] += weight * coverage_[fresh] * pow_mass_[fresh];
        }
    }
    const double f_max = *std::max_element(founder_f_.begin(), founder_f_.end());
    if (f_max < min_linear)
    {
        return false;
    }
    return latent.size() != 1 or founder_f_[0] >= min_linear;
}

void TransmissionProcess::founder_log_factors(
    std::vector<int> const &latent, std::vector<float> const &frequencies,
    std::vector<int> const &founders, double mismatch_rate, int top)
{
    constexpr double neg_inf = -std::numeric_limits<double>::infinity();
    const int num_founders = static_cast<int>(founders.size());
    const double log_latent_mass =
        std::log(prepare_founders(latent, frequencies, founders));

    // One log f_F(d) per d, summed over the present founders T in log
    // space: a present founder takes a lineage, the d - |T| fresh draws
    // carry total^(d - |T|) of the mass.
    founder_log_f_.assign(top, neg_inf);
    founder_max_.assign(top, neg_inf);
    founder_terms_.assign(static_cast<size_t>(top) << num_founders, neg_inf);
    for (unsigned present = 0; present < (1u << num_founders); ++present)
    {
        int num_present = 0;
        bool possible = true;
        for (int f = 0; f < num_founders; ++f)
        {
            if (present & (1u << f))
            {
                ++num_present;
                possible = possible and founder_position_[f] >= 0;
            }
        }
        const double weight = std::pow(1.0 - mismatch_rate, num_present) *
                              std::pow(mismatch_rate, num_founders - num_present);
        if (not possible or weight == 0.0 or num_present > top)
        {
            continue;
        }
        fill_coverage(present, top - num_present);
        const double log_weight = std::log(weight);
        for (int d = std::max(num_present, 1); d <= top; ++d)
        {
            const int fresh = d - num_present;
            if (coverage_[fresh] <= 0.0)
            {
                continue;
            }
            const double term = log_weight + std::log(coverage_[fresh]) +
                                fresh * log_latent_mass;
            founder_terms_[(static_cast<size_t>(d - 1) << num_founders) + present] =
                term;
            founder_max_[d - 1] = std::max(founder_max_[d - 1], term);
        }
    }
    const size_t per_d = size_t{1} << num_founders;
    for (int d = 1; d <= top; ++d)
    {
        const double peak = founder_max_[d - 1];
        if (peak == neg_inf)
        {
            continue;
        }
        double sum = 0.0;
        for (size_t t = 0; t < per_d; ++t)
        {
            sum += std::exp(founder_terms_[(d - 1) * per_d + t] - peak);
        }
        founder_log_f_[d - 1] = peak + std::log(sum);
    }
}

float TransmissionProcess::log_likelihood(std::vector<int> const &latent,
                                          std::vector<float> const &frequencies,
                                          LineageLaw const &law,
                                          std::vector<int> const &founders,
                                          double mismatch_rate)
{
    if (founders.empty())
    {
        return log_likelihood(latent, frequencies, law);
    }
    const int top = law.max_lineages();
    if (static_cast<int>(latent.size()) > top)
    {
        return -std::numeric_limits<float>::infinity();
    }
    lineage_weights_.fill(law, weights_);
    if (founder_linear_factors(latent, frequencies, founders, mismatch_rate, top))
    {
        double sum = 0.0;
        for (int d = law.base; d <= top; ++d)
        {
            sum += weights_[d - 1] * founder_f_[d - 1];
        }
        if (sum >= min_linear)
        {
            return static_cast<float>(std::log(sum));
        }
    }
    founder_log_factors(latent, frequencies, founders, mismatch_rate, top);
    // log P(d) f_F(d) per d, -inf where the law puts no weight.
    lineage_terms_.assign(top, -std::numeric_limits<double>::infinity());
    double peak = -std::numeric_limits<double>::infinity();
    for (int d = law.base; d <= top; ++d)
    {
        if (weights_[d - 1] > 0.0)
        {
            lineage_terms_[d - 1] = std::log(weights_[d - 1]) + founder_log_f_[d - 1];
            peak = std::max(peak, lineage_terms_[d - 1]);
        }
    }
    if (peak == -std::numeric_limits<double>::infinity())
    {
        return -std::numeric_limits<float>::infinity();
    }
    double sum = 0.0;
    for (int d = law.base; d <= top; ++d)
    {
        if (weights_[d - 1] > 0.0)
        {
            sum += std::exp(lineage_terms_[d - 1] - peak);
        }
    }
    return static_cast<float>(peak + std::log(sum));
}

double TransmissionProcess::locus_factors(std::vector<int> const &latent,
                                          std::vector<float> const &frequencies,
                                          std::vector<int> const &founders,
                                          double mismatch_rate,
                                          std::vector<double> &row,
                                          double &offset)
{
    if (founders.empty())
    {
        return locus_factors(latent, frequencies, row, offset);
    }
    if (founder_linear_factors(latent, frequencies, founders, mismatch_rate,
                               max_coi_))
    {
        const double f_max =
            *std::max_element(founder_f_.begin(), founder_f_.end());
        offset = std::log(f_max);
        row.resize(max_coi_);
        const double scale = 1.0 / f_max;
        for (int d = 1; d <= max_coi_; ++d)
        {
            row[d - 1] = founder_f_[d - 1] * scale;
        }
        return founder_f_[0] > 0.0 ? std::log(founder_f_[0])
                                   : -std::numeric_limits<double>::infinity();
    }
    founder_log_factors(latent, frequencies, founders, mismatch_rate, max_coi_);
    offset = *std::max_element(founder_log_f_.begin(), founder_log_f_.end());
    row.assign(max_coi_, 0.0);
    if (offset == -std::numeric_limits<double>::infinity())
    {
        return offset;
    }
    for (int d = 1; d <= max_coi_; ++d)
    {
        row[d - 1] = std::exp(founder_log_f_[d - 1] - offset);
    }
    return founder_log_f_[0];
}
