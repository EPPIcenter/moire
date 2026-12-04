#ifndef BINARY_OBSERVATION_MODEL_H_
#define BINARY_OBSERVATION_MODEL_H_

#include "observation_model.h"

#include <vector>

// Precomputed per-sample binary-with-biomass summary for fixed latent
// genotypes, reused across leapfrog steps of the 3D within-host NUTS block
// (logit(eps_pos), logit(eps_neg), log(biomass)) (ADR-0030).
struct BinaryLocusSummary
{
    int num_alleles{0};
    int s_eff{1};
    int tp{0};
    int fn{0};
    int fp{0};
    int tn{0};
    double locus_eff{1.0};
};

struct BinarySampleEvalCache
{
    bool has_empty_latent{false};
    std::vector<BinaryLocusSummary> loci{};
};

// Presence/absence calls with per-allele false-negative and false-positive
// rates, and optional pre-PCR template biomass dropout (ADR-0030). A sample's
// error rates epsilon_neg and epsilon_pos are on (0, 1) and scaled by
// max_eps_neg / max_eps_pos and by 1 / (number of alleles at the locus), so
// that the per-allele rates are bounded whatever the locus.
class BinaryObservationModel : public ObservationModel
{
   public:
    BinaryObservationModel(float max_eps_neg, float max_eps_pos,
                           bool use_biomass = false)
        : max_eps_neg(max_eps_neg),
          max_eps_pos(max_eps_pos),
          use_biomass_(use_biomass)
    {
    }

    bool uses_cache() const override { return use_biomass_; }
    bool uses_biomass() const override { return use_biomass_; }

    void compute_sample_cache(const SampleErrorState &state,
                              const std::vector<float> &bucket_depths,
                              const std::vector<Observation> &observations,
                              ObservationSampleCache &cache) const override;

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
    float sample_latent_genotype(
        Sampler &sampler, const Observation &obs, int max_lineages,
        const SampleErrorState &state, std::vector<int> &latent,
        const ObservationSampleCache *cache = nullptr) const override;
    float sample_latent_genotype(
        moire_parallel::DetRng &rng, const Observation &obs, int max_lineages,
        const SampleErrorState &state, std::vector<int> &latent,
        const ObservationSampleCache *cache = nullptr) const override;

    float latent_genotype_log_density(
        const Observation &obs, int max_lineages,
        const SampleErrorState &state, const std::vector<int> &latent,
        const ObservationSampleCache *cache = nullptr) const override;

    // Exact log-likelihood and analytical derivatives wrt (eps_pos, eps_neg,
    // biomass) for binary + biomass within-host NUTS (ADR-0030).
    void prepare_eval_cache(
        const std::vector<Observation> &observations,
        const std::vector<const std::vector<int> *> &latents, int max_latent,
        BinarySampleEvalCache &cache) const;
    double log_likelihood_and_grad(const BinarySampleEvalCache &cache,
                                   double eps_pos, double eps_neg,
                                   double biomass, double &d_eps_pos,
                                   double &d_eps_neg, double &d_biomass) const;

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
    float proposal_q_neg(const Observation &obs,
                         const SampleErrorState &state) const;

    float max_eps_neg;
    float max_eps_pos;
    bool use_biomass_{false};
};

#endif  // BINARY_OBSERVATION_MODEL_H_
