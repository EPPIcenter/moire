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

    ObservationErrorTerms error_terms(float epsilon_neg, float epsilon_pos,
                                      int num_alleles) const override;
    float log_likelihood(const std::vector<int> &latent_alleles,
                         const std::vector<int> &observed,
                         const ObservationErrorTerms &terms) const override;
    using ObservationModel::log_likelihood;

    // Draws the number of false negatives and false positives allele by
    // allele, then which alleles they are uniformly. The proposal uses the
    // unscaled rates epsilon / (number of alleles); the chain corrects for
    // the mismatch with log_likelihood through the returned log probability.
    float sample_latent_genotype(Sampler &sampler,
                                 const std::vector<int> &observed,
                                 int max_lineages, float epsilon_pos,
                                 float epsilon_neg,
                                 std::vector<int> &latent) const override;

   private:
    float max_eps_neg;
    float max_eps_pos;
};

#endif  // BINARY_OBSERVATION_MODEL_H_
