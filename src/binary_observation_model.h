#ifndef BINARY_OBSERVATION_MODEL_H_
#define BINARY_OBSERVATION_MODEL_H_

#include "observation_model.h"

// Presence/absence calls with per-allele false-negative and false-positive
// rates. A sample's error rates epsilon_neg and epsilon_pos are on (0, 1)
// and scaled by max_eps_neg / max_eps_pos and by 1 / (number of alleles at
// the locus), so that the per-allele rates are bounded whatever the locus.
class BinaryObservationModel : public ObservationModel
{
   public:
    BinaryObservationModel(float max_eps_neg, float max_eps_pos)
        : max_eps_neg(max_eps_neg), max_eps_pos(max_eps_pos)
    {
    }

    ObservationErrorTerms error_terms(
        const SampleErrorState &state, const Observation &obs,
        const ObservationSampleCache &cache) const override;
    float log_likelihood(const std::vector<int> &latent_alleles,
                         const Observation &obs,
                         const ObservationErrorTerms &terms,
                         const ObservationSampleCache &cache) const override;
    using ObservationModel::log_likelihood;

    // Draws the number of false negatives and false positives allele by
    // allele, then which alleles they are uniformly. The proposal uses the
    // unscaled rates epsilon / (number of alleles); the chain corrects for
    // the mismatch with log_likelihood through the returned log probability.
    float sample_latent_genotype(Sampler &sampler, const Observation &obs,
                                 int max_lineages,
                                 const SampleErrorState &state,
                                 std::vector<int> &latent) const override;
    float sample_latent_genotype(moire_parallel::DetRng &rng,
                                 const Observation &obs, int max_lineages,
                                 const SampleErrorState &state,
                                 std::vector<int> &latent) const override;

    float latent_genotype_log_density(
        const Observation &obs, int max_lineages,
        const SampleErrorState &state,
        const std::vector<int> &latent) const override;

   private:
    // The feasible range of false-negative and false-positive counts for a
    // proposal, and the log probability of a particular pair of counts
    // together with the uniform choice of which alleles they fall on.
    struct CountBounds
    {
        int lo;
        int hi;
    };
    static CountBounds false_negative_bounds(int obs_positives,
                                             int obs_negatives,
                                             int max_lineages);
    static CountBounds false_positive_bounds(int obs_positives,
                                             int false_negatives,
                                             int max_lineages);
    static float log_density_of_counts(int obs_positives, int obs_negatives,
                                       int max_lineages, int false_negatives,
                                       int false_positives, float q_pos,
                                       float q_neg);

    float max_eps_neg;
    float max_eps_pos;
};

#endif  // BINARY_OBSERVATION_MODEL_H_
