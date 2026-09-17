#ifndef OBSERVATION_MODEL_H_
#define OBSERVATION_MODEL_H_

#include <memory>
#include <vector>

class Parameters;
class Sampler;

// The error process linking a sample's latent genotype at a locus (the set
// of alleles it carries) to what the assay reported there. The transmission
// process, which gives the latent genotype's probability under a
// population's allele frequencies, is separate and shared by every
// observation model.
// The per-outcome log terms of an observation model at one sample's error
// rates and one locus's allele count. They depend on nothing else, so the
// chain caches them per (sample, locus) and refreshes them only when an
// error rate changes.
struct ObservationErrorTerms
{
    float log_true_positive = 0.0f;
    float log_false_negative = 0.0f;
    float log_true_negative = 0.0f;
    float log_false_positive = 0.0f;
};

class ObservationModel
{
   public:
    virtual ~ObservationModel() = default;

    // The log terms for a locus with `num_alleles` alleles at these rates.
    virtual ObservationErrorTerms error_terms(float epsilon_neg,
                                              float epsilon_pos,
                                              int num_alleles) const = 0;

    // log P(observed | latent alleles) given the terms for this sample and
    // locus.
    virtual float log_likelihood(const std::vector<int> &latent_alleles,
                                 const std::vector<int> &observed,
                                 const ObservationErrorTerms &terms) const = 0;

    // log P(observed | latent alleles, sample error rates).
    float log_likelihood(const std::vector<int> &latent_alleles,
                         const std::vector<int> &observed, float epsilon_neg,
                         float epsilon_pos) const
    {
        return log_likelihood(
            latent_alleles, observed,
            error_terms(epsilon_neg, epsilon_pos,
                        static_cast<int>(observed.size())));
    }

    // Draw a latent genotype of at most `max_lineages` alleles given the
    // observation into `latent` (sorted allele indices; previous contents
    // are discarded and the storage reused) and return the log probability
    // of the draw. This is a proposal: the chain corrects for it in the MH
    // ratio, so it need not match log_likelihood.
    //
    // The bound is the top of the lineage law's support (LineageLaw::
    // max_lineages), which is the COI under both models that have one but
    // is J + B under the co-transmission model, not J.
    virtual float sample_latent_genotype(Sampler &sampler,
                                         const std::vector<int> &observed,
                                         int max_lineages, float epsilon_pos,
                                         float epsilon_neg,
                                         std::vector<int> &latent) const = 0;

    // The log probability that sample_latent_genotype, called with these
    // arguments, would draw exactly `latent`; -inf if it could not. The
    // reverse-proposal density in the MH ratio, evaluated at the current
    // bound and error rates rather than the ones in force when `latent`
    // was drawn, which other moves may since have changed.
    virtual float latent_genotype_log_density(
        const std::vector<int> &observed, int max_lineages, float epsilon_pos,
        float epsilon_neg, const std::vector<int> &latent) const = 0;
};

std::shared_ptr<const ObservationModel> make_observation_model(
    const Parameters &params);

#endif  // OBSERVATION_MODEL_H_
