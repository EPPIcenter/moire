#pragma once

#include "lineage_law.h"
#include "spanning_series.h"

#include <array>
#include <cstdint>
#include <vector>

/// The transmission process at one locus: how likely a latent genotype is,
/// given a population's allele frequencies and how many lineages carried
/// it. A lineage draws one allele from the frequencies; d lineages give the
/// latent genotype when every draw lands in it and every allele of it is
/// drawn, which has probability
///
///   f(d) = spanning(d) total^d,
///
/// total the frequency mass of the latent alleles and spanning(d) the
/// spanning probability: the chance that d lineages, each carrying one
/// of the latent alleles at their renormalised frequencies, carry every
/// one (src/spanning_series.h). A within-host model enters
/// only as the lineage-count law that weights f(d) (ADR-0009).
///
/// A sample carrying shared clones (ADR-0014) brings their founders F at
/// the locus. Each founder is present with probability 1 - eta, eta the
/// founder mismatch rate, and then takes one of the d lineages; the other
/// lineages are fresh draws. With T the present founders,
///
///   f_F(d) = sum_T (1 - eta)^|T| eta^(|F| - |T|) P(L | T, d),
///
/// P(L | T, d) zero unless T is in L, and otherwise the chance that
/// d - |T| fresh draws stay in L and cover L \ T. With no founders f_F = f.
///
/// Holds its own scratch, so one instance serves one chain and the calls
/// below do not allocate once warm.
class TransmissionProcess
{
  public:
    /// `max_coi` bounds d. With `point_mass_shortcut`, a law with no trials
    /// (a point mass at its base) is scored as the single term f(base).
    /// Independent strains and co-transmission take it; the relatedness
    /// model reaches a point mass at m = 1 but keeps the general sum,
    /// whose draws are the reference its tests compare against (the two
    /// agree only to rounding).
    TransmissionProcess(int max_coi, bool point_mass_shortcut);

    /// log sum_d P(d | law) f(d). -inf when the latent genotype has more
    /// alleles than the law has lineages.
    float log_likelihood(std::vector<int> const &latent,
                         std::vector<float> const &frequencies,
                         LineageLaw const &law);

    /// As above, log sum_d P(d | law) f_F(d) with the founders the sample
    /// carries at the locus (allele indices, repeats allowed) and the
    /// founder mismatch rate. With no founders, exactly the call above.
    float log_likelihood(std::vector<int> const &latent,
                         std::vector<float> const &frequencies,
                         LineageLaw const &law,
                         std::vector<int> const &founders,
                         double mismatch_rate);

    /// f(d) for d = 1..max_coi into `row`, as exp(log f(d) - offset), zero
    /// below the latent genotype's size, and `offset` the largest log f(d).
    /// Returns log f(1): the latent genotype under a single lineage, -inf
    /// unless it has one allele.
    double locus_factors(std::vector<int> const &latent,
                         std::vector<float> const &frequencies,
                         std::vector<double> &row, double &offset);

    /// As above, f_F(d) with the founders the sample carries at the locus
    /// and the founder mismatch rate. With no founders, exactly the call
    /// above.
    double locus_factors(std::vector<int> const &latent,
                         std::vector<float> const &frequencies,
                         std::vector<int> const &founders,
                         double mismatch_rate, std::vector<double> &row,
                         double &offset);

  private:
    /// f_F(d) for d = 1..top into founder_f_[d - 1], summed in linear
    /// space. Returns false, and the caller takes founder_log_factors,
    /// when a value it needs may have lost its precision near the double
    /// floor: the largest below min_linear, or f_F(1) there when it is
    /// possible (a one-allele latent genotype).
    bool founder_linear_factors(std::vector<int> const &latent,
                                std::vector<float> const &frequencies,
                                std::vector<int> const &founders,
                                double mismatch_rate, int top);
    /// The latent genotype's renormalised frequencies, its log mass and
    /// each founder's position in it, for both of the above.
    double prepare_founders(std::vector<int> const &latent,
                            std::vector<float> const &frequencies,
                            std::vector<int> const &founders);
    /// log f_F(d) for d = 1..top into founder_log_f_[d - 1].
    void founder_log_factors(std::vector<int> const &latent,
                             std::vector<float> const &frequencies,
                             std::vector<int> const &founders,
                             double mismatch_rate, int top);
    /// For n = 0..max_n into coverage_[n]: the chance that n draws from the
    /// latent alleles, renormalised, cover those not in `covered` (a mask
    /// over the latent genotype's positions).
    void fill_coverage(unsigned covered, int max_n);
    /// The series itself, for the positions covered_ marks.
    void compute_coverage(int max_n);

    /// The lineage sum of log_likelihood in log space, for when the linear
    /// sum underflows.
    float log_space(LineageLaw const &law, float log_total);
    /// log Binom(x | size, p) from log p and log(1 - p).
    float log_binom(int x, int size, float log_prob, float log_not_prob) const;

    int max_coi_;
    bool point_mass_shortcut_;
    SpanningSeries spanning_series_;
    LineageWeights lineage_weights_;
    // log(i!) for the binomial coefficients, as Sampler keeps them.
    std::array<float, 128> log_factorial_{};
    std::vector<float> renormalised_{};
    std::vector<double> latent_spanning_{};
    std::vector<float> log_terms_{};
    std::vector<double> weights_{};
    std::vector<double> pow_total_{};
    // Founder-aware scratch: log f_F(d), the log terms of each d by present
    // founders and their largest, each founder's position in the latent
    // genotype (-1 if absent), the latent frequencies renormalised, which
    // latent alleles the present founders cover, and the coverage series
    // with its working copy.
    std::vector<double> founder_log_f_{};
    std::vector<double> founder_terms_{};
    std::vector<double> founder_max_{};
    std::vector<int> founder_position_{};
    std::vector<double> latent_share_{};
    std::vector<char> covered_{};
    std::vector<double> coverage_{};
    std::vector<double> coverage_next_{};
    // Coverage series already computed for the renormalised frequencies in
    // coverage_key_, by covered positions (a mask), each as far as max_n.
    // Cleared when the frequencies change: within a group or slot move a
    // carrier's genotype is scored under one table for many founder sets.
    struct CoverageEntry
    {
        std::uint64_t covered;
        int max_n;
        std::vector<double> series;
    };
    static constexpr std::size_t max_coverage_entries = 64;
    std::vector<double> coverage_key_{};
    std::vector<CoverageEntry> coverage_cache_{};
    std::size_t coverage_used_ = 0;
    // f_F(d) in linear space, and the latent mass's powers.
    std::vector<double> founder_f_{};
    std::vector<double> pow_mass_{};
    // log P(d) f_F(d) per d, for the founder-aware likelihood's sum.
    std::vector<double> lineage_terms_{};
};
