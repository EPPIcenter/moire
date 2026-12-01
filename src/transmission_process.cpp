#include "transmission_process.h"

#include "mcmc_utils.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>

namespace
{
// Far enough from the double floor that every term of a linear sum kept
// its precision.
constexpr double min_linear = 1e-250;

// The 64-bit FNV-1a parameters, and how far its high bits are folded down
// before the low ones pick a memo slot.
constexpr std::uint64_t fnv_offset_basis = 14695981039346656037ull;
constexpr std::uint64_t fnv_prime = 1099511628211ull;
constexpr int fnv_fold_shift = 29;
}  // namespace

TransmissionProcess::TransmissionProcess(int max_coi, bool point_mass_shortcut)
    : max_coi_(max_coi), point_mass_shortcut_(point_mass_shortcut)
{
    lineage_weights_.resize(max_coi);
    for (int i = 0; i < static_cast<int>(log_factorial_.size()); ++i)
    {
        log_factorial_[i] = std::lgamma(i + 1);
    }
    log_fact_double_.resize(max_coi + 1);
    recip_double_.resize(max_coi + 1);
    for (int i = 0; i <= max_coi; ++i)
    {
        log_fact_double_[i] = std::lgamma(static_cast<double>(i + 1));
        recip_double_[i] = i == 0 ? 0.0 : 1.0 / static_cast<double>(i);
    }
    log_terms_.assign(max_coi + 1, 0.0f);
    weights_.assign(max_coi + 1, 0.0);
    pow_total_.assign(max_coi + 1, 0.0);
}

void TransmissionProcess::clear_memos()
{
    spanning_memo_.slots.clear();
    coverage_key_.clear();
    coverage_cache_.clear();
    coverage_used_ = 0;
    weights_law_ = LineageLaw{0, -1, 0.0};
}

std::vector<double> const &TransmissionProcess::spanning_of(int top)
{
    // FNV-1a over the bits of the renormalised frequencies, its high bits
    // folded into the low ones that pick the slot.
    const std::size_t k = renormalised_.size();
    spanning_key_bits_.resize(k);
    std::uint64_t hash = fnv_offset_basis;
    for (std::size_t j = 0; j < k; ++j)
    {
        std::uint32_t bits;
        std::memcpy(&bits, &renormalised_[j], sizeof bits);
        spanning_key_bits_[j] = bits;
        hash = (hash ^ bits) * fnv_prime;
    }
    hash ^= hash >> fnv_fold_shift;
    if (spanning_memo_.slots.empty())
    {
        spanning_memo_.slots.resize(spanning_memo_slots);
    }
    SpanningMemoEntry &entry =
        spanning_memo_.slots[hash & (spanning_memo_slots - 1)];
    if (entry.key == spanning_key_bits_)
    {
        if (entry.max_n >= top)
        {
            return entry.spanning;
        }
    }
    else
    {
        entry.key = spanning_key_bits_;
    }
    // spanning(n) for each n does not depend on how far the series runs, so
    // an entry extended here, or one serving a shorter call, holds the
    // values a fresh call would compute.
    spanning_series_(renormalised_, top, entry.spanning);
    entry.max_n = top;
    return entry.spanning;
}

bool TransmissionProcess::lineage_coefficients(
    std::vector<int> const &latent, std::vector<float> const &frequencies,
    LineageLaw const &law, std::vector<double> &coef, int &floor_d, int &top)
{
    const int total_alleles = static_cast<int>(latent.size());
    top = law.max_lineages();
    if (total_alleles > top or (law.trials == 0 and point_mass_shortcut_))
    {
        return false;
    }
    float total_mass = 0;
    renormalised_.resize(total_alleles);
    for (int j = 0; j < total_alleles; j++)
    {
        const float fj = frequencies[latent[j]];
        if (!(fj >= std::numeric_limits<float>::min()))
        {
            return false;
        }
        renormalised_[j] = fj;
        total_mass += fj;
    }
    if (!(total_mass > 0.0f))
    {
        return false;
    }
    for (float &k : renormalised_)
    {
        k = k / total_mass;
    }
    const std::vector<double> &cov = spanning_of(top);
    fill_weights(law);
    floor_d = std::max(law.base, total_alleles);
    coef.resize(top);
    for (int d = top; d >= floor_d; --d)
    {
        coef[d - 1] = weights_[d - 1] * cov[d - 1];
    }
    return true;
}

float TransmissionProcess::log_from_coefficients(
    std::vector<double> const &coef, int floor_d, int top, float total_mass)
{
    // The powers and the descending sum exactly as log_likelihood forms
    // them.
    const double total = total_mass;
    pow_total_[0] = 1.0;
    for (int i = 1; i <= top; ++i)
    {
        pow_total_[i] = pow_total_[i - 1] * total;
    }
    double sum = 0.0;
    for (int d = top; d >= floor_d; --d)
    {
        sum += coef[d - 1] * pow_total_[d];
    }
    if (sum >= min_linear)
    {
        return static_cast<float>(std::log(sum));
    }
    return std::numeric_limits<float>::quiet_NaN();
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

float TransmissionProcess::log_likelihood(
    std::vector<int> const &latent, std::vector<float> const &frequencies,
    LineageLaw const &law, std::vector<double> const *log_frequencies)
{
    if (latent.size() == 1 and law.max_lineages() >= 1)
    {
        // Every lineage count covers one allele, so the sum over d is the
        // law's generating function at the allele's frequency t: with
        // d = base + Binom(trials, rate), E[t^d] = t^base (1 - rate (1 - t))^trials.
        const int a = latent[0];
        const double log_t =
            (log_frequencies != nullptr)
                ? (*log_frequencies)[a]
                : (frequencies[a] > 0.0f
                       ? std::log(static_cast<double>(frequencies[a]))
                       : -std::numeric_limits<double>::infinity());
        if (!std::isfinite(log_t))
        {
            return -std::numeric_limits<float>::infinity();
        }
        double log_lik = law.base * log_t;
        if (law.trials > 0)
        {
            const double t = (log_frequencies != nullptr)
                                 ? std::exp(log_t)
                                 : static_cast<double>(frequencies[a]);
            log_lik += law.trials * std::log1p(-law.rate * (1.0 - t));
        }
        return static_cast<float>(log_lik);
    }

    const int top = law.max_lineages();
    const size_t total_alleles = latent.size();
    // More latent alleles than lineages that could have carried them: a
    // joint move that lowered the bound and kept this locus's latents.
    if (static_cast<int>(total_alleles) > top)
    {
        return -std::numeric_limits<float>::infinity();
    }

    float total_mass = 0.0f;
    bool all_pos = true;
    renormalised_.resize(total_alleles);
    for (size_t j = 0; j < total_alleles; j++)
    {
        const float fj = frequencies[latent[j]];
        if (!(fj >= std::numeric_limits<float>::min()))
        {
            all_pos = false;
        }
        renormalised_[j] = fj;
        total_mass += fj;
    }

    if (!all_pos)
    {
        if (log_frequencies == nullptr)
        {
            return -std::numeric_limits<float>::infinity();
        }
        double max_lp = -std::numeric_limits<double>::infinity();
        for (size_t j = 0; j < total_alleles; ++j)
        {
            max_lp = std::max(max_lp, (*log_frequencies)[latent[j]]);
        }
        if (!std::isfinite(max_lp))
        {
            return -std::numeric_limits<float>::infinity();
        }
        double sum_exp = 0.0;
        for (size_t j = 0; j < total_alleles; ++j)
        {
            sum_exp += std::exp((*log_frequencies)[latent[j]] - max_lp);
        }
        const double log_total_d = max_lp + std::log(sum_exp);
        q_double_.resize(total_alleles);
        for (size_t j = 0; j < total_alleles; ++j)
        {
            q_double_[j] = std::exp((*log_frequencies)[latent[j]] - log_total_d);
            if (!(q_double_[j] > 0.0))
            {
                return -std::numeric_limits<float>::infinity();
            }
        }
        spanning_series_.forward_series(q_double_, top, series_double_,
                                        spanning_double_);
        if (law.trials == 0 and point_mass_shortcut_)
        {
            return spanning_double_[top - 1] > 0.0
                       ? static_cast<float>(std::log(spanning_double_[top - 1]) +
                                            log_total_d * top)
                       : -std::numeric_limits<float>::infinity();
        }
        return log_space(law, static_cast<float>(log_total_d), spanning_double_);
    }

    const float log_total = std::log(total_mass);
    for (float &k : renormalised_)
    {
        k = k / total_mass;
    }

    if (law.trials == 0 and point_mass_shortcut_)
    {
        const std::vector<double> &cov = spanning_of(top);
        return cov[top - 1] > 0.0
                   ? static_cast<float>(std::log(cov[top - 1])) +
                         log_total * top
                   : -std::numeric_limits<float>::infinity();
    }

    // The spanning probability at every lineage count the sum below
    // reaches.
    const std::vector<double> &cov = spanning_of(top);

    // Sum over the lineage count d, in linear space in double:
    // P(d) * spanning(d) * total^d, then one log. This is the quantity the
    // log-space form computes, without a log and an exp per term.
    const double total = total_mass;
    pow_total_[0] = 1.0;
    for (int i = 1; i <= top; ++i)
    {
        pow_total_[i] = pow_total_[i - 1] * total;
    }
    fill_weights(law);
    // Descending d, the order the weights were summed in before the law was
    // factored out. Stops at the larger of the law's floor and
    // total_alleles: below the first the weights are not written, and below
    // the second there are too few lineages to cover the latent genotype.
    const int floor_d = std::max(law.base, static_cast<int>(total_alleles));
    double sum = 0.0;
    for (int d = top; d >= floor_d; --d)
    {
        const double covered = cov[d - 1];
        sum += weights_[d - 1] * covered * pow_total_[d];
    }
    if (sum >= min_linear)
    {
        return static_cast<float>(std::log(sum));
    }
    return log_space(law, log_total, cov);
}

float TransmissionProcess::log_space(LineageLaw const &law, float log_total,
                                     std::vector<double> const &cov)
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
        const double c = cov[top - i - 1];
        if (!(c > 0.0))
        {
            log_terms_[i] = -std::numeric_limits<float>::infinity();
            continue;
        }
        const float pr = log_binom(i, law.trials, log_fail, log_hit);
        const float i_res =
            static_cast<float>(std::log(c)) + log_total * (top - i);
        log_terms_[i] = pr + i_res;
    }
    return UtilFunctions::logSumExp(log_terms_.begin(),
                                    log_terms_.begin() + (terms + 1));
}

double TransmissionProcess::locus_factors(
    std::vector<int> const &latent, std::vector<float> const &frequencies,
    std::vector<double> &row, double &offset,
    std::vector<double> const *log_frequencies)
{
    constexpr double neg_inf = -std::numeric_limits<double>::infinity();
    const int num_alleles = static_cast<int>(latent.size());
    if (num_alleles == 1)
    {
        // One allele of frequency t: every lineage count spans it, f(d) =
        // t^d is largest at d = 1, and the scaled factors are t^(d - 1).
        // The same products the general path forms, without the series or
        // the scan for the largest.
        const int a = latent[0];
        if (log_frequencies != nullptr)
        {
            const double log_t = (*log_frequencies)[a];
            if (!std::isfinite(log_t))
            {
                row.assign(max_coi_, 0.0);
                offset = neg_inf;
                return neg_inf;
            }
            const double t = std::exp(log_t);
            row.resize(max_coi_);
            row[0] = 1.0;
            for (int d = 2; d <= max_coi_; ++d)
            {
                row[d - 1] = row[d - 2] * t;
            }
            offset = log_t;
            return offset;
        }
        const float t = frequencies[a];
        if (t >= min_linear)
        {
            row.resize(max_coi_);
            const double total = t;
            const double scale = 1.0 / total;
            double pow_total = 1.0;
            for (int d = 1; d <= max_coi_; ++d)
            {
                pow_total *= total;
                row[d - 1] = pow_total * scale;
            }
            offset = std::log(total);
            return offset;
        }
        if (!(t > 0.0f))
        {
            row.assign(max_coi_, 0.0);
            offset = neg_inf;
            return neg_inf;
        }
    }

    renormalised_.clear();
    float total = 0.0f;
    bool all_pos = true;
    for (const int a : latent)
    {
        const float fa = frequencies[a];
        if (!(fa > 0.0f))
        {
            all_pos = false;
        }
        renormalised_.push_back(fa);
        total += fa;
    }
    if (!all_pos)
    {
        if (log_frequencies == nullptr)
        {
            row.assign(max_coi_, 0.0);
            offset = neg_inf;
            return neg_inf;
        }
        double max_lp = neg_inf;
        for (const int a : latent)
        {
            max_lp = std::max(max_lp, (*log_frequencies)[a]);
        }
        if (!std::isfinite(max_lp))
        {
            row.assign(max_coi_, 0.0);
            offset = neg_inf;
            return neg_inf;
        }
        double sum_exp = 0.0;
        for (const int a : latent)
        {
            sum_exp += std::exp((*log_frequencies)[a] - max_lp);
        }
        const double log_total = max_lp + std::log(sum_exp);
        q_double_.resize(num_alleles);
        for (int j = 0; j < num_alleles; ++j)
        {
            q_double_[j] = std::exp((*log_frequencies)[latent[j]] - log_total);
            if (!(q_double_[j] > 0.0))
            {
                row.assign(max_coi_, 0.0);
                offset = neg_inf;
                return neg_inf;
            }
        }
        spanning_series_.forward_series(q_double_, max_coi_, series_double_,
                                        spanning_double_);
        row.assign(max_coi_, 0.0);
        offset = neg_inf;
        for (int d = num_alleles; d <= max_coi_; ++d)
        {
            const double logf =
                spanning_double_[d - 1] > 0.0
                    ? (std::log(spanning_double_[d - 1]) + d * log_total)
                    : neg_inf;
            row[d - 1] = logf;
            offset = std::max(offset, logf);
        }
        if (offset == neg_inf)
        {
            row.assign(max_coi_, 0.0);
            return neg_inf;
        }
        const double log_one = (num_alleles == 1) ? row[0] : neg_inf;
        for (int d = num_alleles; d <= max_coi_; ++d)
        {
            row[d - 1] = std::exp(row[d - 1] - offset);
        }
        return log_one;
    }

    for (float &v : renormalised_)
    {
        v /= total;
    }
    const std::vector<double> &cov = spanning_of(max_coi_);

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
        const double f = cov[d - 1] * pow_total;
        row[d - 1] = f;
        f_max = std::max(f_max, f);
    }
    double log_one_lineage = neg_inf;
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
    offset = neg_inf;
    for (int d = num_alleles; d <= max_coi_; ++d)
    {
        const double logf =
            cov[d - 1] > 0.0 ? (std::log(cov[d - 1]) + d * log_total) : neg_inf;
        row[d - 1] = logf;
        offset = std::max(offset, logf);
    }
    if (offset == neg_inf)
    {
        row.assign(max_coi_, 0.0);
        return neg_inf;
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

void TransmissionProcess::fill_weights(LineageLaw const &law)
{
    if (law.base == weights_law_.base and law.trials == weights_law_.trials and
        law.rate == weights_law_.rate)
    {
        return;
    }
    lineage_weights_.fill(law, weights_);
    weights_law_ = law;
}

const double *TransmissionProcess::fill_coverage(unsigned present, int max_n)
{
    const int num_alleles = static_cast<int>(latent_share_.size());
    // The series depends only on the renormalised frequencies and which
    // positions are covered, and each term only on lower ones, so a longer
    // series computed before serves this call exactly.
    const bool cacheable = num_alleles <= max_cached_alleles;
    std::uint64_t mask = 0;
    if (cacheable)
    {
        for (size_t f = 0; f < founder_position_.size(); ++f)
        {
            if (present & (1u << f))
            {
                mask |= std::uint64_t{1} << founder_position_[f];
            }
        }
        for (std::size_t e = 0; e < coverage_used_; ++e)
        {
            auto const &entry = coverage_cache_[e];
            if (entry.covered == mask and entry.max_n >= max_n)
            {
                return entry.series.data();
            }
        }
    }
    covered_.assign(num_alleles, 0);
    for (size_t f = 0; f < founder_position_.size(); ++f)
    {
        if (present & (1u << f))
        {
            covered_[founder_position_[f]] = 1;
        }
    }
    compute_coverage(max_n);
    if (!cacheable)
    {
        return coverage_.data();
    }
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
    entry.series.swap(coverage_);
    return entry.series.data();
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

double TransmissionProcess::prepare_founders(
    std::vector<int> const &latent, std::vector<float> const &frequencies,
    std::vector<int> const &founders,
    std::vector<double> const *log_frequencies, double &log_mass_out)
{
    constexpr double neg_inf = -std::numeric_limits<double>::infinity();
    const int num_alleles = static_cast<int>(latent.size());
    const int num_founders = static_cast<int>(founders.size());
    double latent_mass = 0.0;
    bool all_pos = true;
    latent_share_.resize(num_alleles);
    for (int j = 0; j < num_alleles; ++j)
    {
        const float fj = frequencies[latent[j]];
        if (!(fj >= std::numeric_limits<float>::min()))
        {
            all_pos = false;
        }
        latent_share_[j] = fj;
        latent_mass += latent_share_[j];
    }
    if (all_pos && latent_mass > 0.0)
    {
        log_mass_out = std::log(latent_mass);
        for (double &q : latent_share_)
        {
            q /= latent_mass;
        }
    }
    else if (log_frequencies != nullptr)
    {
        latent_mass = 0.0;
        double max_lp = neg_inf;
        for (int j = 0; j < num_alleles; ++j)
        {
            max_lp = std::max(max_lp, (*log_frequencies)[latent[j]]);
        }
        if (std::isfinite(max_lp))
        {
            double sum_exp = 0.0;
            for (int j = 0; j < num_alleles; ++j)
            {
                sum_exp += std::exp((*log_frequencies)[latent[j]] - max_lp);
            }
            log_mass_out = max_lp + std::log(sum_exp);
            for (int j = 0; j < num_alleles; ++j)
            {
                latent_share_[j] =
                    std::exp((*log_frequencies)[latent[j]] - log_mass_out);
            }
        }
        else
        {
            log_mass_out = neg_inf;
            std::fill(latent_share_.begin(), latent_share_.end(), 0.0);
        }
    }
    else
    {
        log_mass_out = neg_inf;
        std::fill(latent_share_.begin(), latent_share_.end(), 0.0);
    }
    // The cached coverage series are for one set of renormalised
    // frequencies.
    if (num_alleles <= max_cached_alleles and coverage_key_ != latent_share_)
    {
        coverage_key_.assign(latent_share_.begin(), latent_share_.end());
        coverage_used_ = 0;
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
    std::vector<int> const &founders, double mismatch_rate, int top,
    std::vector<double> const *log_frequencies)
{
    const int num_founders = static_cast<int>(founders.size());
    // Every term is positive, so the linear sum keeps its precision until
    // it nears the floor.
    founder_f_.assign(top, 0.0);
    pow_mass_.resize(top + 1);
    pow_mass_[0] = 1.0;
    if (latent.size() == 1)
    {
        // One latent allele: a fresh draw is it with its frequency, and a
        // present founder must be it, so with n of the founders at the
        // allele, t of them present,
        //   f_F(d) = sum_t C(n, t) (1 - eta)^t eta^(|F| - t) mass^(d - t).
        const double mass =
            (log_frequencies != nullptr)
                ? std::exp((*log_frequencies)[latent[0]])
                : static_cast<double>(frequencies[latent[0]]);
        for (int n = 1; n <= top; ++n)
        {
            pow_mass_[n] = pow_mass_[n - 1] * mass;
        }
        const int at_allele =
            static_cast<int>(std::count(founders.begin(), founders.end(), latent[0]));
        double choose = 1.0;
        for (int t = 0; t <= std::min(at_allele, top); ++t)
        {
            double weight = choose;
            for (int f = 0; f < num_founders; ++f)
            {
                weight *= f < t ? 1.0 - mismatch_rate : mismatch_rate;
            }
            for (int d = std::max(t, 1); d <= top; ++d)
            {
                founder_f_[d - 1] += weight * pow_mass_[d - t];
            }
            choose = choose * (at_allele - t) / (t + 1);
        }
        const double f_max = *std::max_element(founder_f_.begin(), founder_f_.end());
        return f_max >= min_linear and founder_f_[0] >= min_linear;
    }
    double log_mass_unused = 0.0;
    const double latent_mass = prepare_founders(
        latent, frequencies, founders, log_frequencies, log_mass_unused);
    if (!(latent_mass > 0.0))
    {
        return false;
    }
    for (int n = 1; n <= top; ++n)
    {
        pow_mass_[n] = pow_mass_[n - 1] * latent_mass;
    }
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
        const double *const coverage = fill_coverage(present, top - num_present);
        for (int d = std::max(num_present, 1); d <= top; ++d)
        {
            const int fresh = d - num_present;
            founder_f_[d - 1] += weight * coverage[fresh] * pow_mass_[fresh];
        }
    }
    const double f_max = *std::max_element(founder_f_.begin(), founder_f_.end());
    return f_max >= min_linear;
}

void TransmissionProcess::founder_log_factors(
    std::vector<int> const &latent, std::vector<float> const &frequencies,
    std::vector<int> const &founders, double mismatch_rate, int top,
    std::vector<double> const *log_frequencies)
{
    constexpr double neg_inf = -std::numeric_limits<double>::infinity();
    const int num_founders = static_cast<int>(founders.size());
    double log_latent_mass = neg_inf;
    (void)prepare_founders(latent, frequencies, founders, log_frequencies,
                           log_latent_mass);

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
        const double *const coverage = fill_coverage(present, top - num_present);
        const double log_weight = std::log(weight);
        for (int d = std::max(num_present, 1); d <= top; ++d)
        {
            const int fresh = d - num_present;
            if (coverage[fresh] <= 0.0)
            {
                continue;
            }
            if (fresh > 0 && !std::isfinite(log_latent_mass))
            {
                continue;
            }
            const double term = log_weight + std::log(coverage[fresh]) +
                                (fresh > 0 ? fresh * log_latent_mass : 0.0);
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

double TransmissionProcess::founder_log_mass(LineageLaw const &law,
                                            int num_founders,
                                            double mismatch_rate)
{
    // Every d of the law holds every founder: nothing is lost, and the
    // term is left bit for bit as it was.
    if (num_founders <= law.base)
    {
        return 0.0;
    }
    fill_weights(law);
    const int top = law.max_lineages();
    // P(t) for t ~ Binom(num_founders, 1 - eta), the present founders.
    const double present = 1.0 - mismatch_rate;
    founder_present_.assign(num_founders + 1, 0.0);
    double choose = 1.0;
    for (int t = 0; t <= num_founders; ++t)
    {
        founder_present_[t] = choose * std::pow(present, t) *
                              std::pow(mismatch_rate, num_founders - t);
        // C(n, t + 1) = C(n, t) (n - t) / (t + 1).
        choose = choose * (num_founders - t) / (t + 1.0);
    }
    // The mass lost, sum over d < num_founders of P(d) P(t > d), and the
    // mass kept; log1p of the loss while it is small, log of what is kept
    // otherwise, so neither end loses its precision.
    double lost = 0.0;
    double kept = 0.0;
    for (int d = law.base; d <= top; ++d)
    {
        double above = 0.0;
        double within = 0.0;
        for (int t = 0; t <= num_founders; ++t)
        {
            (t > d ? above : within) += founder_present_[t];
        }
        lost += weights_[d - 1] * above;
        kept += weights_[d - 1] * within;
    }
    return lost < 0.5 ? std::log1p(-lost) : std::log(kept);
}

float TransmissionProcess::log_likelihood(
    std::vector<int> const &latent, std::vector<float> const &frequencies,
    LineageLaw const &law, std::vector<int> const &founders,
    double mismatch_rate, std::vector<double> const *log_frequencies)
{
    if (founders.empty())
    {
        return log_likelihood(latent, frequencies, law, log_frequencies);
    }
    const int top = law.max_lineages();
    if (static_cast<int>(latent.size()) > top)
    {
        return -std::numeric_limits<float>::infinity();
    }
    const double log_mass =
        founder_log_mass(law, static_cast<int>(founders.size()), mismatch_rate);
    fill_weights(law);
    if (founder_linear_factors(latent, frequencies, founders, mismatch_rate,
                               top, log_frequencies))
    {
        double sum = 0.0;
        for (int d = law.base; d <= top; ++d)
        {
            sum += weights_[d - 1] * founder_f_[d - 1];
        }
        if (sum >= min_linear)
        {
            return static_cast<float>(std::log(sum) - log_mass);
        }
    }
    founder_log_factors(latent, frequencies, founders, mismatch_rate, top,
                        log_frequencies);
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
    return static_cast<float>(peak + std::log(sum) - log_mass);
}

double TransmissionProcess::locus_factors(
    std::vector<int> const &latent, std::vector<float> const &frequencies,
    std::vector<int> const &founders, double mismatch_rate,
    std::vector<double> &row, double &offset,
    std::vector<double> const *log_frequencies)
{
    if (founders.empty())
    {
        return locus_factors(latent, frequencies, row, offset, log_frequencies);
    }
    if (founder_linear_factors(latent, frequencies, founders, mismatch_rate,
                               max_coi_, log_frequencies))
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
    founder_log_factors(latent, frequencies, founders, mismatch_rate, max_coi_,
                        log_frequencies);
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

double TransmissionProcess::log_likelihood_and_grad(
    std::vector<int> const &latent, std::vector<double> const &frequencies,
    LineageLaw const &law, std::vector<double> &grad_frequencies, double weight)
{
    constexpr double neg_inf = -std::numeric_limits<double>::infinity();
    const int k = static_cast<int>(latent.size());
    const int top = law.max_lineages();
    if (k > top || k == 0)
    {
        return k == 0 ? 0.0 : neg_inf;
    }
    if (k == 1)
    {
        const int a = latent[0];
        const double t = frequencies[a];
        if (!(t > 0.0))
        {
            return neg_inf;
        }
        double log_lik = law.base * std::log(t);
        double d_t = law.base / t;
        if (law.trials > 0)
        {
            const double delta = -law.rate * (1.0 - t);
            const double denom = 1.0 + delta;
            if (!(denom > 0.0))
            {
                return neg_inf;
            }
            log_lik += law.trials * std::log1p(delta);
            d_t += law.trials * law.rate / denom;
        }
        grad_frequencies[a] += weight * d_t;
        return log_lik;
    }

    double total = 0.0;
    q_double_.resize(k);
    for (int j = 0; j < k; ++j)
    {
        const double p_j = frequencies[latent[j]];
        if (!(p_j > 0.0))
        {
            return neg_inf;
        }
        q_double_[j] = p_j;
        total += p_j;
    }
    for (double &q : q_double_)
    {
        q /= total;
    }

    spanning_series_.forward_series(q_double_, top, series_double_,
                                    spanning_double_);
    fill_weights(law);

    const int floor_d = std::max(law.base, k);
    if (static_cast<int>(pow_total_.size()) <= top)
    {
        pow_total_.resize(top + 1);
    }
    pow_total_[0] = 1.0;
    for (int i = 1; i <= top; ++i)
    {
        pow_total_[i] = pow_total_[i - 1] * total;
    }
    term_double_.assign(top + 1, 0.0);
    double sum = 0.0;
    for (int d = top; d >= floor_d; --d)
    {
        term_double_[d] =
            weights_[d - 1] * spanning_double_[d - 1] * pow_total_[d];
        sum += term_double_[d];
    }

    double log_lik = neg_inf;
    u_double_.assign(top + 1, 0.0);
    if (sum >= min_linear)
    {
        log_lik = std::log(sum);
        const double inv_sum = 1.0 / sum;
        for (int d = floor_d; d <= top; ++d)
        {
            if (term_double_[d] > 0.0 && series_double_[d] > 0.0)
            {
                u_double_[d] = (term_double_[d] * inv_sum) / series_double_[d];
            }
        }
    }
    else
    {
        const double log_total = std::log(total);
        double peak = neg_inf;
        for (int d = floor_d; d <= top; ++d)
        {
            if (weights_[d - 1] > 0.0 && spanning_double_[d - 1] > 0.0)
            {
                term_double_[d] = std::log(weights_[d - 1]) +
                                  std::log(spanning_double_[d - 1]) +
                                  d * log_total;
                peak = std::max(peak, term_double_[d]);
            }
            else
            {
                term_double_[d] = neg_inf;
            }
        }
        if (peak == neg_inf)
        {
            return neg_inf;
        }
        double sum_exp = 0.0;
        for (int d = floor_d; d <= top; ++d)
        {
            if (term_double_[d] != neg_inf)
            {
                term_double_[d] = std::exp(term_double_[d] - peak);
                sum_exp += term_double_[d];
            }
            else
            {
                term_double_[d] = 0.0;
            }
        }
        log_lik = peak + std::log(sum_exp);
        const double inv_sum = 1.0 / sum_exp;
        for (int d = floor_d; d <= top; ++d)
        {
            if (term_double_[d] > 0.0 && series_double_[d] > 0.0)
            {
                u_double_[d] = (term_double_[d] * inv_sum) / series_double_[d];
            }
        }
    }

    spanning_series_.backward_adjoint(q_double_, top, u_double_,
                                      grad_q_double_);
    const double scale = weight / total;
    for (int j = 0; j < k; ++j)
    {
        grad_frequencies[latent[j]] += scale * grad_q_double_[j];
    }
    return log_lik;
}

double TransmissionProcess::log_likelihood_and_grad(
    std::vector<int> const &latent, std::vector<double> const &frequencies,
    LineageLaw const &law, std::vector<int> const &founders,
    double mismatch_rate, std::vector<double> &grad_frequencies, double weight)
{
    if (founders.empty())
    {
        return log_likelihood_and_grad(latent, frequencies, law,
                                       grad_frequencies, weight);
    }
    constexpr double neg_inf = -std::numeric_limits<double>::infinity();
    const int k = static_cast<int>(latent.size());
    const int top = law.max_lineages();
    if (k > top || k == 0)
    {
        return k == 0 ? 0.0 : neg_inf;
    }
    if (top >= static_cast<int>(log_fact_double_.size()))
    {
        const int old_sz = static_cast<int>(log_fact_double_.size());
        log_fact_double_.resize(top + 1);
        recip_double_.resize(top + 1);
        for (int i = old_sz; i <= top; ++i)
        {
            log_fact_double_[i] = std::lgamma(static_cast<double>(i + 1));
            recip_double_[i] = i == 0 ? 0.0 : 1.0 / static_cast<double>(i);
        }
    }

    const int num_founders = static_cast<int>(founders.size());
    const double log_z_norm = founder_log_mass(law, num_founders, mismatch_rate);
    fill_weights(law);

    if (k == 1)
    {
        const int a = latent[0];
        const double mass = frequencies[a];
        if (!(mass > 0.0))
        {
            return neg_inf;
        }
        const double log_mass = std::log(mass);
        const int at_allele = static_cast<int>(
            std::count(founders.begin(), founders.end(), a));
        const int max_t = std::min(at_allele, top);
        double peak = neg_inf;
        mono_grad_terms_.clear();
        double choose = 1.0;
        for (int t = 0; t <= max_t; ++t)
        {
            double w_mask = choose;
            for (int f = 0; f < num_founders; ++f)
            {
                w_mask *= f < t ? (1.0 - mismatch_rate) : mismatch_rate;
            }
            choose = choose * (at_allele - t) / (t + 1);
            if (!(w_mask > 0.0))
            {
                continue;
            }
            const double log_w_mask = std::log(w_mask);
            for (int d = std::max(law.base, std::max(t, 1)); d <= top; ++d)
            {
                if (!(weights_[d - 1] > 0.0))
                {
                    continue;
                }
                const int fresh = d - t;
                const double lt =
                    std::log(weights_[d - 1]) + log_w_mask + fresh * log_mass;
                mono_grad_terms_.push_back({fresh, lt});
                peak = std::max(peak, lt);
            }
        }
        if (peak == neg_inf)
        {
            return neg_inf;
        }
        double sum_exp = 0.0;
        double fresh_num = 0.0;
        for (const auto &mt : mono_grad_terms_)
        {
            const double e = std::exp(mt.log_val - peak);
            sum_exp += e;
            fresh_num += mt.fresh * e;
        }
        const double log_lik = peak + std::log(sum_exp) - log_z_norm;
        grad_frequencies[a] += weight * (fresh_num / (sum_exp * mass));
        return log_lik;
    }

    double total = 0.0;
    q_double_.resize(k);
    for (int j = 0; j < k; ++j)
    {
        const double p_j = frequencies[latent[j]];
        if (!(p_j > 0.0))
        {
            return neg_inf;
        }
        q_double_[j] = p_j;
        total += p_j;
    }
    for (double &q : q_double_)
    {
        q /= total;
    }
    const double log_total = std::log(total);

    founder_position_.assign(num_founders, -1);
    for (int f = 0; f < num_founders; ++f)
    {
        for (int j = 0; j < k; ++j)
        {
            if (latent[j] == founders[f])
            {
                founder_position_[f] = j;
                break;
            }
        }
    }

    mask_grad_entries_.clear();
    cov_grad_used_ = 0;
    const unsigned num_masks = 1u << num_founders;
    cov_grad_tmp_.assign(k, 0);
    for (unsigned present = 0; present < num_masks; ++present)
    {
        int num_present = 0;
        bool possible = true;
        double w_mask = 1.0;
        for (int f = 0; f < num_founders; ++f)
        {
            if (present & (1u << f))
            {
                ++num_present;
                possible = possible && founder_position_[f] >= 0;
                w_mask *= (1.0 - mismatch_rate);
            }
            else
            {
                w_mask *= mismatch_rate;
            }
        }
        if (!possible || !(w_mask > 0.0) || num_present > top)
        {
            continue;
        }
        std::fill(cov_grad_tmp_.begin(), cov_grad_tmp_.end(), 0);
        for (int f = 0; f < num_founders; ++f)
        {
            if (present & (1u << f))
            {
                cov_grad_tmp_[founder_position_[f]] = 1;
            }
        }
        int g_idx = -1;
        for (std::size_t g = 0; g < cov_grad_used_; ++g)
        {
            if (cov_grad_groups_[g].covered == cov_grad_tmp_)
            {
                g_idx = static_cast<int>(g);
                break;
            }
        }
        const int max_fresh = top - num_present;
        if (g_idx < 0)
        {
            g_idx = static_cast<int>(cov_grad_used_);
            if (cov_grad_used_ == cov_grad_groups_.size())
            {
                cov_grad_groups_.emplace_back();
            }
            auto &cg = cov_grad_groups_[cov_grad_used_++];
            cg.covered = cov_grad_tmp_;
            cg.uncov.clear();
            cg.max_fresh = max_fresh;
            for (int j = 0; j < k; ++j)
            {
                if (!cov_grad_tmp_[j])
                {
                    cg.uncov.push_back(j);
                }
            }
        }
        else if (max_fresh > cov_grad_groups_[g_idx].max_fresh)
        {
            cov_grad_groups_[g_idx].max_fresh = max_fresh;
        }
        mask_grad_entries_.push_back({g_idx, num_present, std::log(w_mask)});
    }

    if (mask_grad_entries_.empty())
    {
        return neg_inf;
    }

    // Build forward ordinary power series Q_g(x) = e^{r x} prod_{j in uncov}
    // (e^{q_j x} - 1) for each distinct covered set.
    for (std::size_t gi = 0; gi < cov_grad_used_; ++gi)
    {
        auto &cg = cov_grad_groups_[gi];
        const int n_max = cg.max_fresh;
        const int u_cnt = static_cast<int>(cg.uncov.size());
        const std::size_t stride = static_cast<std::size_t>(n_max) + 1;
        cg.prefix.assign(static_cast<std::size_t>(u_cnt + 1) * stride, 0.0);
        cg.kernels.assign(static_cast<std::size_t>(u_cnt) * stride, 0.0);
        double r = 0.0;
        for (int j = 0; j < k; ++j)
        {
            if (cg.covered[j])
            {
                r += q_double_[j];
            }
        }
        cg.prefix[0] = 1.0;
        for (int m = 1; m <= n_max; ++m)
        {
            cg.prefix[m] = cg.prefix[m - 1] * r * recip_double_[m];
        }
        for (int c = 0; c < u_cnt; ++c)
        {
            const double qc = q_double_[cg.uncov[c]];
            double *ker =
                cg.kernels.data() + static_cast<std::size_t>(c) * stride;
            ker[0] = 1.0;
            for (int j = 1; j + c <= n_max; ++j)
            {
                ker[j] = ker[j - 1] * qc * recip_double_[j];
            }
            const double *prev =
                cg.prefix.data() + static_cast<std::size_t>(c) * stride;
            double *curr =
                cg.prefix.data() + static_cast<std::size_t>(c + 1) * stride;
            for (int j = 1; j + c <= n_max; ++j)
            {
                const double g_val = ker[j];
                const int len = n_max - c - j + 1;
                const double *src = prev + c;
                double *dst = curr + c + j;
                for (int i = 0; i < len; ++i)
                {
                    dst[i] += g_val * src[i];
                }
            }
        }
        cg.u.assign(stride, 0.0);
    }

    eval_grad_terms_.clear();
    double peak = neg_inf;
    for (const auto &me : mask_grad_entries_)
    {
        const auto &cg = cov_grad_groups_[me.cov_idx];
        const int u_cnt = static_cast<int>(cg.uncov.size());
        const std::size_t stride = static_cast<std::size_t>(cg.max_fresh) + 1;
        const double *q_full =
            cg.prefix.data() + static_cast<std::size_t>(u_cnt) * stride;
        for (int d = std::max(law.base, std::max(me.num_present, 1)); d <= top;
             ++d)
        {
            if (!(weights_[d - 1] > 0.0))
            {
                continue;
            }
            const int fresh = d - me.num_present;
            const double q_n = q_full[fresh];
            if (!(q_n > 0.0))
            {
                continue;
            }
            const double lt = std::log(weights_[d - 1]) + me.log_weight +
                              log_fact_double_[fresh] + std::log(q_n) +
                              fresh * log_total;
            eval_grad_terms_.push_back({me.cov_idx, fresh, lt});
            peak = std::max(peak, lt);
        }
    }
    if (peak == neg_inf)
    {
        return neg_inf;
    }

    double sum_exp = 0.0;
    for (const auto &et : eval_grad_terms_)
    {
        sum_exp += std::exp(et.log_val - peak);
    }
    const double log_lik = peak + std::log(sum_exp) - log_z_norm;
    const double inv_sum = 1.0 / sum_exp;

    for (const auto &et : eval_grad_terms_)
    {
        if (et.fresh >= 1)
        {
            auto &cg = cov_grad_groups_[et.cov_idx];
            const int u_cnt = static_cast<int>(cg.uncov.size());
            const std::size_t stride =
                static_cast<std::size_t>(cg.max_fresh) + 1;
            const double q_n =
                cg.prefix[static_cast<std::size_t>(u_cnt) * stride + et.fresh];
            cg.u[et.fresh] += (std::exp(et.log_val - peak) * inv_sum) / q_n;
        }
    }

    const double scale = weight / total;
    for (std::size_t gi = 0; gi < cov_grad_used_; ++gi)
    {
        const auto &cg = cov_grad_groups_[gi];
        const int n_max = cg.max_fresh;
        if (n_max < 1)
        {
            continue;
        }
        const int u_cnt = static_cast<int>(cg.uncov.size());
        const std::size_t stride = static_cast<std::size_t>(n_max) + 1;
        const double *q_full =
            cg.prefix.data() + static_cast<std::size_t>(u_cnt) * stride;
        double s_common = 0.0;
        for (int n = std::max(1, u_cnt); n <= n_max; ++n)
        {
            s_common += cg.u[n] * q_full[n - 1];
        }
        if (s_common != 0.0)
        {
            for (int j = 0; j < k; ++j)
            {
                if (cg.covered[j])
                {
                    grad_frequencies[latent[j]] += scale * s_common;
                }
            }
        }
        if (u_cnt == 0 || n_max < u_cnt)
        {
            continue;
        }
        adj_double_.assign(n_max, 0.0);
        adj_next_double_.assign(n_max, 0.0);
        for (int m = u_cnt - 1; m < n_max; ++m)
        {
            adj_double_[m] = cg.u[m + 1];
        }
        for (int c = u_cnt - 1; c >= 0; --c)
        {
            const double *pref_c =
                cg.prefix.data() + static_cast<std::size_t>(c) * stride;
            const int m_hi = n_max - (u_cnt - c);
            double a_c = 0.0;
            for (int m = c; m <= m_hi; ++m)
            {
                a_c += adj_double_[m] * pref_c[m];
            }
            grad_frequencies[latent[cg.uncov[c]]] += scale * (s_common + a_c);
            if (c > 0)
            {
                const double *ker =
                    cg.kernels.data() + static_cast<std::size_t>(c) * stride;
                const int next_hi = m_hi - 1;
                std::fill(adj_next_double_.begin() + (c - 1),
                          adj_next_double_.begin() + next_hi + 1, 0.0);
                const int max_j = m_hi - (c - 1);
                for (int j = 1; j <= max_j; ++j)
                {
                    const double g_val = ker[j];
                    for (int r = c - 1; r + j <= m_hi; ++r)
                    {
                        adj_next_double_[r] += g_val * adj_double_[r + j];
                    }
                }
                adj_double_.swap(adj_next_double_);
            }
        }
    }
    return log_lik;
}
