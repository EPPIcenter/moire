#pragma once

#include "lineage_law.h"
#include "prob_any_missing.h"

#include <array>
#include <vector>

/// The transmission process at one locus: how likely a latent genotype is,
/// given a population's allele frequencies and how many lineages carried
/// it. A lineage draws one allele from the frequencies; d lineages give the
/// latent genotype when every draw lands in it and every allele of it is
/// drawn, which has probability
///
///   f(d) = (1 - pam(d)) total^d,
///
/// total the frequency mass of the latent alleles and pam(d) the chance
/// that d draws renormalised to them miss one. A within-host model enters
/// only as the lineage-count law that weights f(d) (ADR-0009).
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

    /// f(d) for d = 1..max_coi into `row`, as exp(log f(d) - offset), zero
    /// below the latent genotype's size, and `offset` the largest log f(d).
    /// Returns log f(1): the latent genotype under a single lineage, -inf
    /// unless it has one allele.
    double locus_factors(std::vector<int> const &latent,
                         std::vector<float> const &frequencies,
                         std::vector<double> &row, double &offset);

  private:
    /// The lineage sum of log_likelihood in log space, for when the linear
    /// sum underflows.
    float log_space(LineageLaw const &law, float log_total);
    /// log Binom(x | size, p) from log p and log(1 - p).
    float log_binom(int x, int size, float log_prob, float log_not_prob) const;

    int max_coi_;
    bool point_mass_shortcut_;
    probAnyMissingFunctor prob_any_missing_;
    LineageWeights lineage_weights_;
    // log(i!) for the binomial coefficients, as Sampler keeps them.
    std::array<float, 128> log_factorial_{};
    std::vector<float> renormalised_{};
    std::vector<float> pam_{};
    std::vector<float> log_terms_{};
    std::vector<double> weights_{};
    std::vector<double> pow_total_{};
};
