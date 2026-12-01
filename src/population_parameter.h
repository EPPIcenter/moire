#pragma once

#ifndef POPULATION_PARAMETER_H_
#define POPULATION_PARAMETER_H_

#include <vector>

class Chain;

/// A population's own parameter that enters each member's prior: the mean
/// COI under population_coi (ADR-0008) and the co-transmission fraction
/// under co_transmission (ADR-0009). The label conditional reads each
/// member's term under it; split-merge draws it for the population a split
/// fills, from its conditional given the proposed members, and for the one
/// a merge empties, from its prior, which is the conditional given no
/// members. Adding such a parameter is one more adapter, listed in
/// Chain::population_parameters_.
///
/// The adapters are stateless and take the chain they act on, so a copied
/// chain shares them.
class PopulationParameter
{
   public:
    virtual ~PopulationParameter() = default;

    virtual float value(Chain const &chain, int pop) const = 0;
    virtual void set(Chain &chain, int pop, float value) const = 0;

    /// Log prior of sample i's state were its population's value `value`.
    virtual double member_log_prior(Chain &chain, int i, float value) const = 0;
    /// Prepare any read-only lookup tables before parallel per-sample label
    /// scoring.
    virtual void prepare_member_prior(Chain &chain) const { (void)chain; }
    /// Thread-safe log prior of sample i's state under population `pop`
    /// (requires prepare_member_prior() to have run on the main thread).
    virtual double member_log_prior_const(Chain const &chain, int i,
                                          int pop) const = 0;
    /// Thread-safe write of sample i's prior slot (without touching shared
    /// running totals; caller resyncs totals after the parallel pass).
    virtual void commit_member_local(Chain &chain, int i) const = 0;

    /// Draw from the conditional given `members`; the prior with none.
    virtual float draw(Chain &chain, std::vector<int> const &members) const = 0;
    /// Log density of that draw at `x`.
    virtual float log_density(Chain &chain, float x,
                              std::vector<int> const &members) const = 0;

    /// Sample i's prior slot under its current population's value: rewrite,
    /// save to the accepted state, restore from it.
    virtual void rescore_member(Chain &chain, int i) const = 0;
    virtual void save_member(Chain &chain, int i) const = 0;
    virtual void restore_member(Chain &chain, int i) const = 0;

    /// The parameter's own prior term for population `pop`, likewise.
    virtual void rescore_hyper(Chain &chain, int pop) const = 0;
    virtual void save_hyper(Chain &chain, int pop) const = 0;
    virtual void restore_hyper(Chain &chain, int pop) const = 0;
};

/// Mean COI per population, Gamma hyperprior truncated to
/// (min_mean_coi, max_coi); a member's term is ZTPois(m_i | lambda_k).
class MeanCoiParameter : public PopulationParameter
{
   public:
    float value(Chain const &chain, int pop) const override;
    void set(Chain &chain, int pop, float value) const override;
    double member_log_prior(Chain &chain, int i, float value) const override;
    void prepare_member_prior(Chain &chain) const override;
    double member_log_prior_const(Chain const &chain, int i,
                                  int pop) const override;
    void commit_member_local(Chain &chain, int i) const override;
    float draw(Chain &chain, std::vector<int> const &members) const override;
    float log_density(Chain &chain, float x,
                      std::vector<int> const &members) const override;
    void rescore_member(Chain &chain, int i) const override;
    void save_member(Chain &chain, int i) const override;
    void restore_member(Chain &chain, int i) const override;
    void rescore_hyper(Chain &chain, int pop) const override;
    void save_hyper(Chain &chain, int pop) const override;
    void restore_hyper(Chain &chain, int pop) const override;
};

/// Co-transmission fraction per population, Beta prior; a member's term is
/// Binom(B_i | J_i, omega_k).
class CoTransmissionFractionParameter : public PopulationParameter
{
   public:
    float value(Chain const &chain, int pop) const override;
    void set(Chain &chain, int pop, float value) const override;
    double member_log_prior(Chain &chain, int i, float value) const override;
    void prepare_member_prior(Chain &chain) const override;
    double member_log_prior_const(Chain const &chain, int i,
                                  int pop) const override;
    void commit_member_local(Chain &chain, int i) const override;
    float draw(Chain &chain, std::vector<int> const &members) const override;
    float log_density(Chain &chain, float x,
                      std::vector<int> const &members) const override;
    void rescore_member(Chain &chain, int i) const override;
    void save_member(Chain &chain, int i) const override;
    void restore_member(Chain &chain, int i) const override;
    void rescore_hyper(Chain &chain, int pop) const override;
    void save_hyper(Chain &chain, int pop) const override;
    void restore_hyper(Chain &chain, int pop) const override;
};

#endif  // POPULATION_PARAMETER_H_
