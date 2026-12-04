#ifndef COUNT_OBSERVATION_MODEL_H_
#define COUNT_OBSERVATION_MODEL_H_

#include "observation_model.h"

// Precomputed per-sample read-count summary for fixed latent genotypes, reused
// across leapfrog steps of the within-host NUTS block.
struct CountLocusSummary
{
    int num_alleles{0};
    int s_eff{1};
    int floor_slot{-1};
    int tp{0};
    int fn{0};
    int fp{0};
    int tn{0};
    int reported{0};
    int depth_i{0};
    int y_min{0};
    double depth{0.0};
    double lgamma_depth_p1{0.0};
    bool has_dm{false};
    int tp_reads_begin{0};
    int tp_reads_end{0};
    int fp_reads_begin{0};
    int fp_reads_end{0};
};

struct CountFloorKey
{
    double tau{0.0};
    double eta{1.0};
    int size{2};
    int beta_slot{0};
};

struct CountBetaKey
{
    double tau{0.0};
    int size{2};
    int floor_begin{0};
    int floor_end{0};
};

struct CountSampleEvalCache
{
    bool has_empty_latent{false};
    std::vector<CountLocusSummary> loci{};
    std::vector<CountFloorKey> unique_floors{};
    std::vector<CountBetaKey> unique_betas{};
    // Indices into unique_floors grouped contiguously by unique_betas.
    std::vector<int> beta_floor_order{};
    std::vector<double> tp_reads{};
    std::vector<double> tp_lgamma_p1{};
    std::vector<double> fp_reads{};
    std::vector<double> fp_lgamma_p1{};
    // Per-evaluation scratch (non-state, sized to unique_floors.size()).
    std::vector<double> floor_val{};
    std::vector<double> floor_dk{};
    std::vector<double> floor_dB{};
};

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
                          float detection_reads, bool use_biomass = false)
        : max_eps_neg(max_eps_neg),
          max_eps_pos(max_eps_pos),
          floor_fraction(floor_fraction),
          floor_reads(floor_reads),
          detection_reads(detection_reads),
          use_biomass_(use_biomass)
    {
    }

    bool uses_reads() const override { return true; }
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

    // Proposes from the read fractions rather than from a flat error rate:
    // a reported allele at 40% of the reads is a lineage, one at 1.2% might
    // be either, and an unreported allele is a candidate only in as much as
    // the floor could have hidden it. The chain corrects for the mismatch
    // with log_likelihood through the returned log probability.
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

    // Hard pipeline read-count truncation threshold y_min for the discrete
    // Dirichlet-multinomial count term at `depth`, derived from floor_reads
    // and floor_fraction (not detection_reads) and bounded above by the
    // locus's smallest observed read count so the conditioned event always
    // contains the observed count vector.
    int count_floor_reads(int depth, int min_reported_read) const;

    // Exact log P(Y >= y_min | Y ~ BetaBinomial(depth, a, b)) and optional
    // exact analytical derivatives with respect to (a, b). Matching the
    // discrete Dirichlet-multinomial numerator with a discrete Beta-Binomial
    // normalizer prevents the kappa -> +inf likelihood singularity caused by
    // dividing discrete counts by a continuous Beta tail.
    static double log_clear_count_probability(int depth, int y_min, double a,
                                              double b);
    static double log_clear_count_probability_and_grad(int depth, int y_min,
                                                       double a, double b,
                                                       double &d_a,
                                                       double &d_b);

    // Summarize one sample's observed loci and fixed latent genotypes into
    // `cache` so repeated leapfrog evaluations avoid rescanning observations
    // and deduplicate incomplete-beta tail calls.
    void prepare_eval_cache(
        const std::vector<Observation> &observations,
        const std::vector<const std::vector<int> *> &latents,
        const std::vector<float> &bucket_depths, int max_latent,
        CountSampleEvalCache &cache) const;

    // Double-precision observation log-likelihood and partial derivatives
    // with respect to (eps_pos, eps_neg, kappa) for a cached sample.
    double log_likelihood_and_grad(CountSampleEvalCache &cache, double eps_pos,
                                   double eps_neg, double kappa,
                                   double &d_eps_pos, double &d_eps_neg,
                                   double &d_kappa) const;

    // Extended 4D overload including pre-PCR template biomass B_i (ADR-0030).
    double log_likelihood_and_grad(CountSampleEvalCache &cache, double eps_pos,
                                   double eps_neg, double kappa, double biomass,
                                   double &d_eps_pos, double &d_eps_neg,
                                   double &d_kappa, double &d_biomass) const;

   private:
    template <typename Rng>
    float sample_latent_genotype_impl(
        Rng &rng, const Observation &obs, int max_lineages,
        const SampleErrorState &state, std::vector<int> &latent,
        const ObservationSampleCache *cache) const;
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
    float hidden_probability(
        const Observation &obs, const SampleErrorState &state,
        const ObservationSampleCache *cache = nullptr) const;

    float max_eps_neg;
    float max_eps_pos;
    // Pipeline false-positive filter: fraction and read count, from the
    // loader. The assay threshold is detection_reads expected reads.
    // tau is the more demanding of the fraction and (max of the two
    // read floors - 0.5) / depth.
    float floor_fraction;
    float floor_reads;
    float detection_reads;
    bool use_biomass_{false};
};

#endif  // COUNT_OBSERVATION_MODEL_H_
