#ifndef COUNT_OBSERVATION_MODEL_H_
#define COUNT_OBSERVATION_MODEL_H_

#include "observation_model.h"

// Read counts from a host whose strains are present in unequal proportions.
//
// The presence/absence model gives a sample one false-negative rate and
// treats every unreported allele alike, which leaves the dropout rate free
// to absorb real lineages; bounding it is the third precondition ADR-0009
// had to impose before omega could be reported at all. Here dropout is not
// a parameter but a consequence: a host's strain proportions are
// Dirichlet(kappa_i) and an allele goes unreported when its read fraction
// falls under the floor the upstream filter applied. One latent per sample,
// kappa_i, sets how uneven the host is, and the reads say what it is.
//
// The observation is the pair (which alleles were reported, their counts)
// and the model factorises along it, which is what keeps the existing seam:
//
//   P(reported set | latent) -- per allele, the same four terms as the
//     presence/absence model, except that a present allele's dropout
//     probability is P(Beta(kappa, kappa(a-1)) < tau). tau is the more
//     demanding of the pipeline fraction filter (false-positive control)
//     and (T - 0.5) / depth, the assay's expected-read threshold. Absent
//     alleles keep the presence/absence false-positive rate.
//
//   P(counts | reported set, latent) -- Dirichlet-multinomial over the
//     reported alleles at the observed depth, with concentration kappa for
//     the ones the latent carries and kappa * rho for the ones it does not.
//     This is what separates a reported allele at 40% from one at 1.2%.
//
// Both factors are proper, so their product is a distribution over
// observations, and the presence/absence model is the case where the first
// factor's dropout is a constant and the second is dropped. A locus
// reporting a single allele contributes nothing through the second factor,
// which is why the counts cost little: it is the polyallelic loci that
// carry the information, and they are the minority.
class CountObservationModel : public ObservationModel
{
   public:
    CountObservationModel(float max_eps_neg, float max_eps_pos,
                          float floor_fraction, float floor_reads,
                          float detection_reads)
        : max_eps_neg(max_eps_neg),
          max_eps_pos(max_eps_pos),
          floor_fraction(floor_fraction),
          floor_reads(floor_reads),
          detection_reads(detection_reads)
    {
    }

    bool uses_reads() const override { return true; }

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

    // Proposes from the read fractions rather than from a flat error rate:
    // a reported allele at 40% of the reads is a lineage, one at 1.2% might
    // be either, and an unreported allele is a candidate only in as much as
    // the floor could have hidden it. The chain corrects for the mismatch
    // with log_likelihood through the returned log probability.
    float sample_latent_genotype(Sampler &sampler, const Observation &obs,
                                 int max_lineages,
                                 const SampleErrorState &state,
                                 std::vector<int> &latent) const override;

    float latent_genotype_log_density(
        const Observation &obs, int max_lineages,
        const SampleErrorState &state,
        const std::vector<int> &latent) const override;

    // The dropout probability of one of `size` equally concentrated
    // alleles at this depth, from the pipeline floor, the assay's
    // expected-read threshold, and `q_neg`.
    float dropout_probability(float kappa, int size, float depth,
                              float q_neg) const;
    // Its two parts: the chance the floor hides one of `size` alleles
    // (0 for one allele), and that combined with the assay's rate.
    double floor_probability(float kappa, int size, float depth) const;
    static float combine_dropout(double floor, int size, float q_neg);
    // The assay's per-allele dropout rate at a locus of `num_alleles`.
    float assay_rate(const SampleErrorState &state, int num_alleles) const;

    // tau at this depth: the read fraction below which an allele goes
    // unreported. summarize_recovered_mass() reads it through
    // count_reporting_floor() (src/observation_model_probe.cpp), so that
    // the summary and the sampler use one definition.
    float reporting_floor(float depth) const;

    // 1 - I_tau(a, b): the chance that a share Beta(a, b) clears tau.
    static double clear_probability(double a, double b, double tau);

   private:
    // Per-allele inclusion probability of the proposal, which both the draw
    // and its density are built from. Written once so the two cannot drift.
    // The overload taking `hidden` is the one the loops call: the Beta tail
    // it stands for is the same at every allele of a locus and costs more
    // than everything else here put together.
    float proposal_probability(const Observation &obs, int allele,
                               const SampleErrorState &state) const;
    float proposal_probability(const Observation &obs, int allele,
                               const SampleErrorState &state,
                               float hidden) const;
    float hidden_probability(const Observation &obs,
                             const SampleErrorState &state) const;

    float max_eps_neg;
    float max_eps_pos;
    // Pipeline false-positive filter: fraction and read count, from the
    // loader. The assay threshold is detection_reads expected reads.
    // tau is the more demanding of the fraction and (max of the two
    // read floors - 0.5) / depth.
    float floor_fraction;
    float floor_reads;
    float detection_reads;
};

#endif  // COUNT_OBSERVATION_MODEL_H_
