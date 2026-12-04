
#include "genotyping_data.h"

#include "mcmc_utils.h"

#include <algorithm>
#include <cmath>

std::vector<std::vector<std::vector<int>>> GenotypingData::observed_alleles;
std::vector<std::vector<bool>> GenotypingData::is_missing_;
std::vector<int> GenotypingData::observed_coi;
std::vector<int> GenotypingData::num_alleles;
size_t GenotypingData::num_samples;
size_t GenotypingData::num_loci;
int GenotypingData::max_alleles;
std::vector<std::vector<std::vector<float>>> GenotypingData::read_counts;
std::vector<std::vector<float>> GenotypingData::depth;
bool GenotypingData::has_reads;
float GenotypingData::floor_fraction;
float GenotypingData::floor_reads;
std::vector<std::vector<int>> GenotypingData::depth_bucket;
std::vector<float> GenotypingData::bucket_depths;
std::vector<int> GenotypingData::max_reported;
std::vector<std::vector<bool>> GenotypingData::zero_read_loci_;
bool GenotypingData::has_zero_read_loci = false;
std::vector<float> GenotypingData::locus_efficiency_;
bool GenotypingData::uniform_locus_efficiency = true;
std::vector<int> GenotypingData::eff_bucket;
std::vector<float> GenotypingData::bucket_effs;
std::vector<double> GenotypingData::zero_read_eta_sum;
std::vector<int> GenotypingData::observed_locus_count;
std::vector<std::vector<float>> GenotypingData::sample_observed_etas;
std::uint64_t GenotypingData::generation_ = 0;

std::uint64_t GenotypingData::generation() { return generation_; }

GenotypingData::GenotypingData(const Rcpp::List &args)
{
    ++generation_;
    observed_alleles = UtilFunctions::r_to_array_int(args["data"]);
    is_missing_ = UtilFunctions::r_to_mat_bool(args["is_missing"]);

    num_loci = observed_alleles.size();
    num_samples = observed_alleles[0].size();

    num_alleles = std::vector<int>(num_loci);
    observed_coi = std::vector<int>(num_samples, 0);
    max_alleles = 0;

    for (size_t i = 0; i < num_loci; i++)
    {
        num_alleles[i] = observed_alleles[i][0].size();
        if (num_alleles[i] > max_alleles)
        {
            max_alleles = num_alleles[i];
        }

        for (size_t j = 0; j < num_samples; j++)
        {
            int total_alleles = 0;
            for (size_t k = 0; k < observed_alleles[i][j].size(); k++)
            {
                total_alleles += observed_alleles[i][j][k];
            }

            if (total_alleles > observed_coi[j])
            {
                observed_coi[j] = total_alleles;
            }
        }
    }

    build_read_counts(args);
    build_biomass_data(args);
}

// Read counts, the depth they imply, and the depth buckets a count model
// caches against. Absent `read_counts`, everything here stays empty and
// `has_reads` is false, which is what keeps the presence/absence path
// exactly as it was.
void GenotypingData::build_read_counts(const Rcpp::List &args)
{
    read_counts.clear();
    depth.clear();
    depth_bucket.clear();
    bucket_depths.clear();
    has_reads = false;
    floor_fraction = 0.0f;
    floor_reads = 0.0f;

    max_reported = std::vector<int>(num_samples, 1);
    for (size_t i = 0; i < num_loci; i++)
    {
        for (size_t j = 0; j < num_samples; j++)
        {
            if (is_missing_[i][j])
            {
                continue;
            }
            int reported = 0;
            for (const int e : observed_alleles[i][j])
            {
                reported += (e == 1);
            }
            if (reported > max_reported[j])
            {
                max_reported[j] = reported;
            }
        }
    }

    if (!args.containsElementNamed("read_counts") ||
        Rf_isNull(args["read_counts"]))
    {
        return;
    }

    read_counts = UtilFunctions::r_to_array_float(args["read_counts"]);
    floor_fraction = UtilFunctions::r_to_float(args["floor_fraction"]);
    floor_reads = UtilFunctions::r_to_float(args["floor_reads"]);
    has_reads = true;

    depth = std::vector<std::vector<float>>(
        num_loci, std::vector<float>(num_samples, 0.0f));
    depth_bucket = std::vector<std::vector<int>>(
        num_loci, std::vector<int>(num_samples, 0));

    // Buckets are octaves of depth from the shallowest observation up. What
    // matters to a count model is where the floor sits in the read
    // distribution, and that moves with log depth, so a factor of two is
    // finer than the quantity it approximates.
    float min_depth = 0.0f;
    float max_depth = 0.0f;
    for (size_t i = 0; i < num_loci; i++)
    {
        for (size_t j = 0; j < num_samples; j++)
        {
            if (is_missing_[i][j])
            {
                continue;
            }
            float total = 0.0f;
            for (const float y : read_counts[i][j])
            {
                total += y;
            }
            depth[i][j] = total;
            if (total <= 0.0f)
            {
                continue;
            }
            if (min_depth == 0.0f or total < min_depth)
            {
                min_depth = total;
            }
            if (total > max_depth)
            {
                max_depth = total;
            }
        }
    }

    if (min_depth <= 0.0f)
    {
        Rcpp::stop("Read counts are present but every depth is zero.");
    }
    const int num_buckets =
        1 + static_cast<int>(std::floor(std::log2(max_depth / min_depth)));
    bucket_depths = std::vector<float>(num_buckets, 0.0f);
    std::vector<double> bucket_sum(num_buckets, 0.0);
    std::vector<long> bucket_n(num_buckets, 0);
    for (size_t i = 0; i < num_loci; i++)
    {
        for (size_t j = 0; j < num_samples; j++)
        {
            if (is_missing_[i][j] or depth[i][j] <= 0.0f)
            {
                continue;
            }
            int b = static_cast<int>(std::floor(std::log2(depth[i][j] / min_depth)));
            b = std::min(std::max(b, 0), num_buckets - 1);
            depth_bucket[i][j] = b;
            bucket_sum[b] += depth[i][j];
            bucket_n[b] += 1;
        }
    }
    // The representative is the bucket's mean depth, so that a bucket that
    // happens to hold one straggler is represented by that straggler
    // rather than by the octave's midpoint.
    for (int b = 0; b < num_buckets; ++b)
    {
        bucket_depths[b] = bucket_n[b] > 0
                               ? static_cast<float>(bucket_sum[b] / bucket_n[b])
                               : min_depth * std::pow(2.0f, b);
    }
}

void GenotypingData::build_biomass_data(const Rcpp::List &args)
{
    zero_read_loci_.clear();
    has_zero_read_loci = false;
    locus_efficiency_.assign(num_loci, 1.0f);
    uniform_locus_efficiency = true;
    eff_bucket.assign(num_loci, 0);
    bucket_effs.assign(1, 1.0f);
    zero_read_eta_sum.assign(num_samples, 0.0);
    observed_locus_count.assign(num_samples, 0);
    sample_observed_etas.clear();

    if (args.containsElementNamed("locus_efficiency") and
        !Rf_isNull(args["locus_efficiency"]))
    {
        locus_efficiency_ =
            UtilFunctions::r_to_vector_float(args["locus_efficiency"]);
        uniform_locus_efficiency = true;
        for (std::size_t l = 0; l < num_loci; ++l)
        {
            if (std::abs(locus_efficiency_[l] - 1.0f) > 1e-6f)
            {
                uniform_locus_efficiency = false;
                break;
            }
        }
        if (!uniform_locus_efficiency)
        {
            bucket_effs.clear();
            for (std::size_t l = 0; l < num_loci; ++l)
            {
                const float e = locus_efficiency_[l];
                int found = -1;
                for (int b = 0; b < static_cast<int>(bucket_effs.size()); ++b)
                {
                    if (std::abs(bucket_effs[b] - e) <= 1e-6f * std::max(1.0f, e))
                    {
                        found = b;
                        break;
                    }
                }
                if (found < 0)
                {
                    found = static_cast<int>(bucket_effs.size());
                    bucket_effs.push_back(e);
                }
                eff_bucket[l] = found;
            }
        }
    }

    if (args.containsElementNamed("zero_read_loci") and
        !Rf_isNull(args["zero_read_loci"]))
    {
        zero_read_loci_ = UtilFunctions::r_to_mat_bool(args["zero_read_loci"]);
        has_zero_read_loci = true;
    }

    if (!uniform_locus_efficiency)
    {
        sample_observed_etas.resize(num_samples);
    }
    for (std::size_t l = 0; l < num_loci; ++l)
    {
        const float eta_l = locus_efficiency_[l];
        for (std::size_t i = 0; i < num_samples; ++i)
        {
            if (!is_missing_[l][i])
            {
                ++observed_locus_count[i];
                if (!uniform_locus_efficiency)
                {
                    sample_observed_etas[i].push_back(eta_l);
                }
            }
            else if (has_zero_read_loci and zero_read_loci_[l][i])
            {
                zero_read_eta_sum[i] += static_cast<double>(eta_l);
            }
        }
    }
}

const std::vector<int> &GenotypingData::get_observed_alleles(int locus,
                                                             int sample) const
{
    return observed_alleles.at(locus).at(sample);
}

Observation GenotypingData::get_observation(int locus, int sample) const
{
    Observation obs;
    obs.calls = &observed_alleles[locus][sample];
    if (has_reads)
    {
        obs.reads = &read_counts[locus][sample];
        obs.depth = depth[locus][sample];
        obs.depth_bucket = depth_bucket[locus][sample];
    }
    if (locus >= 0 and static_cast<std::size_t>(locus) < eff_bucket.size())
    {
        obs.eff_bucket = eff_bucket[locus];
        obs.locus_eff = locus_efficiency_[locus];
    }
    return obs;
}

bool GenotypingData::is_missing(int locus, int sample) const
{
    return is_missing_.at(locus).at(sample);
}

bool GenotypingData::is_zero_read(int locus, int sample) const
{
    return has_zero_read_loci and zero_read_loci_.at(locus).at(sample);
}
