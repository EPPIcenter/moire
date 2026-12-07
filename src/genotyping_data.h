#pragma once

#ifndef DATA_H_
#define DATA_H_

#include "observation_model.h"

#include <Rcpp.h>
#include <cstdint>
#include <vector>

//------------------------------------------------
// class containing multi allelic genotyping data
class GenotypingData
{
   public:
    // Data are ordered by Locus, then Sample
    static std::vector<std::vector<std::vector<int>>> observed_alleles;
    static std::vector<std::vector<bool>> is_missing_;
    static std::vector<int> num_alleles;
    static std::vector<int> observed_coi;
    static std::size_t num_samples;
    static std::size_t num_loci;
    static int max_alleles;

    // Per-allele read counts, shaped like observed_alleles, and the depth
    // per (locus, sample). Empty for data loaded without counts, which is
    // what `has_reads` reports.
    static std::vector<std::vector<std::vector<float>>> read_counts;
    static std::vector<std::vector<float>> depth;
    static bool has_reads;
    // The fraction below which the upstream filter dropped an allele, and
    // the smallest read count it kept. A count model needs both: an allele
    // under the floor was removed, not absent.
    static float floor_fraction;
    static float floor_reads;
    // Depth bucket per (locus, sample), and one representative depth per
    // bucket. Dropout depends on depth only through the floor's position
    // in the read distribution, which moves slowly, so a model caches its
    // depth-dependent quantities per bucket rather than per locus.
    static std::vector<std::vector<int>> depth_bucket;
    static std::vector<float> bucket_depths;
    // Largest number of alleles reported at any one locus, per sample. The
    // latent genotype rarely runs far above it, so it sizes the per-size
    // tables a count model fills.
    static std::vector<int> max_reported;

    // Pre-PCR biomass dropout auxiliary data (ADR-0030): optional zero-read
    // locus failure matrix and per-locus capture efficiencies eta_l.
    static std::vector<std::vector<bool>> zero_read_loci_;
    static bool has_zero_read_loci;
    static std::vector<float> locus_efficiency_;
    static bool uniform_locus_efficiency;
    static std::vector<int> eff_bucket;
    static std::vector<float> bucket_effs;
    static std::vector<int> zero_read_locus_count;
    static std::vector<std::vector<float>> sample_zero_etas;
    static std::vector<int> observed_locus_count;
    static std::vector<std::vector<float>> sample_observed_etas;

    // constructors
    GenotypingData(){};
    GenotypingData(const Rcpp::List &args);

    // Monotonically incremented only by GenotypingData(const Rcpp::List &)
    // when the process-wide static dataset is replaced (never by default or
    // copy constructors, which run inside OpenMP loops).
    static std::uint64_t generation();

    const std::vector<int> &get_observed_alleles(int locus, int sample) const;
    Observation get_observation(int locus, int sample) const;
    bool is_missing(int locus, int sample) const;
    bool is_zero_read(int locus, int sample) const;

   private:
    static std::uint64_t generation_;
    void build_read_counts(const Rcpp::List &args);
    void build_biomass_data(const Rcpp::List &args);
};

#endif  // DATA_H_
