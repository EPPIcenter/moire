#include "population_parameter.h"

#include "chain.h"

// --- Mean COI ---------------------------------------------------------------

float MeanCoiParameter::value(Chain const &chain, int pop) const
{
    return chain.mean_coi[pop];
}

void MeanCoiParameter::set(Chain &chain, int pop, float value) const
{
    chain.mean_coi[pop] = value;
}

double MeanCoiParameter::member_log_prior(Chain &chain, int i, float value) const
{
    return chain.sampler.get_coi_log_prior(chain.m[i], value);
}

void MeanCoiParameter::prepare_member_prior(Chain &chain) const
{
    chain.prepare_coi_prior_logs();
}

double MeanCoiParameter::member_log_prior_const(Chain const &chain, int i,
                                                int pop) const
{
    return chain.sampler.dztpois(chain.m[i], chain.coi_prior_logs_[pop]);
}

void MeanCoiParameter::commit_member_local(Chain &chain, int i) const
{
    const float val = chain.sampler.dztpois(
        chain.m[i], chain.coi_prior_logs_[chain.coi_group(i)]);
    chain.coi_prior_new[i] = val;
    chain.coi_prior_old[i] = val;
}

float MeanCoiParameter::draw(Chain &chain, std::vector<int> const &members) const
{
    if (members.empty())
    {
        return chain.sampler.sample_gamma_truncated(
            chain.params.mean_coi_shape, chain.params.mean_coi_scale,
            min_mean_coi, chain.params.max_coi);
    }
    return chain.sampler.sample_gamma_truncated(
        chain.split_mean_coi_shape(members), chain.split_mean_coi_scale(members),
        min_mean_coi, chain.params.max_coi);
}

float MeanCoiParameter::log_density(Chain &chain, float x,
                                    std::vector<int> const &members) const
{
    if (members.empty())
    {
        return chain.log_mean_coi_prior_density(x);
    }
    return chain.sampler.dgamma_truncated(
        x, chain.split_mean_coi_shape(members), chain.split_mean_coi_scale(members),
        min_mean_coi, chain.params.max_coi);
}

void MeanCoiParameter::rescore_member(Chain &chain, int i) const
{
    chain.calculate_coi_likelihood(i);
}

void MeanCoiParameter::save_member(Chain &chain, int i) const
{
    chain.save_coi_likelihood(i);
}

void MeanCoiParameter::restore_member(Chain &chain, int i) const
{
    chain.restore_coi_likelihood(i);
}

void MeanCoiParameter::rescore_hyper(Chain &chain, int pop) const
{
    chain.calculate_mean_coi_likelihood(pop);
}

void MeanCoiParameter::save_hyper(Chain &chain, int pop) const
{
    chain.save_mean_coi_likelihood(pop);
}

void MeanCoiParameter::restore_hyper(Chain &chain, int pop) const
{
    chain.restore_mean_coi_likelihood(pop);
}

// --- Co-transmission fraction -----------------------------------------------

float CoTransmissionFractionParameter::value(Chain const &chain, int pop) const
{
    return chain.omega[pop];
}

void CoTransmissionFractionParameter::set(Chain &chain, int pop, float value) const
{
    chain.omega[pop] = value;
}

double CoTransmissionFractionParameter::member_log_prior(Chain &chain, int i,
                                                         float value) const
{
    return chain.log_b_prior(chain.m[i], chain.b[i], value);
}

void CoTransmissionFractionParameter::prepare_member_prior(Chain &) const {}

double CoTransmissionFractionParameter::member_log_prior_const(
    Chain const &chain, int i, int pop) const
{
    return chain.log_b_prior(chain.m[i], chain.b[i], chain.omega[pop]);
}

void CoTransmissionFractionParameter::commit_member_local(Chain &chain,
                                                          int i) const
{
    const float val = static_cast<float>(chain.log_b_prior(
        chain.m[i], chain.b[i], chain.omega[chain.omega_group(i)]));
    chain.relatedness_prior_new[i] = val;
    chain.relatedness_prior_old[i] = val;
}

float CoTransmissionFractionParameter::draw(Chain &chain,
                                            std::vector<int> const &members) const
{
    const auto shape = chain.omega_shape(members);
    return chain.sampler.sample_beta(shape.first, shape.second, min_sampled,
                                     max_fraction);
}

float CoTransmissionFractionParameter::log_density(
    Chain &chain, float x, std::vector<int> const &members) const
{
    return chain.log_omega_density(x, chain.omega_shape(members));
}

void CoTransmissionFractionParameter::rescore_member(Chain &chain, int i) const
{
    chain.calculate_relatedness_likelihood(i);
}

void CoTransmissionFractionParameter::save_member(Chain &chain, int i) const
{
    chain.save_relatedness_likelihood(i);
}

void CoTransmissionFractionParameter::restore_member(Chain &chain, int i) const
{
    chain.restore_relatedness_likelihood(i);
}

// The fractions' Beta priors are one term, summed over populations, so a
// population's share is rewritten by recomputing the sum from the values,
// and restored the same way once the value is.
void CoTransmissionFractionParameter::rescore_hyper(Chain &chain, int) const
{
    chain.calculate_co_transmission_hyper_prior();
}

void CoTransmissionFractionParameter::save_hyper(Chain &, int) const {}

void CoTransmissionFractionParameter::restore_hyper(Chain &chain, int) const
{
    chain.calculate_co_transmission_hyper_prior();
}
