#ifndef OBSERVATION_MODEL_H_
#define OBSERVATION_MODEL_H_

#include <memory>
#include <vector>

class Parameters;
class Sampler;
namespace moire_parallel
{
class DetRng;
}

// The error process linking a sample's latent genotype at a locus (the set
// of alleles it carries) to what the assay reported there. The transmission
// process, which gives the latent genotype's probability under a
// population's allele frequencies, is separate and shared by every
// observation model.

// What the assay reported at one sample and locus. `calls` is the
// presence/absence vector every model reads; a read-count model also reads
// the per-allele counts, the total depth, and the fraction below which the
// upstream filter would have dropped an allele. `reads` is null and `depth`
// zero for data loaded without counts.
struct Observation
{
    const std::vector<int> *calls = nullptr;
    const std::vector<float> *reads = nullptr;
    float depth = 0.0f;
    // Index into the data's depth buckets, which is how a model looks up
    // per-sample quantities that depend on depth without caching them at
    // every locus.
    int depth_bucket = 0;
    // Which locus this is, so that a model can find the locus's block in
    // the per-sample cache.
    int locus = 0;
    // Locus capture efficiency bucket and value for pre-PCR biomass dropout
    // (ADR-0030). Defaults to bucket 0 / efficiency 1.0.
    int eff_bucket = 0;
    float locus_eff = 1.0f;

    int num_alleles() const { return static_cast<int>(calls->size()); }
    const std::vector<int> &operator*() const { return *calls; }
};

// A sample's error parameters, as the chain currently holds them. Not every
// model reads every field: the presence/absence model ignores `kappa`, and
// the count model derives its dropout from `kappa` rather than `eps_neg`.
struct SampleErrorState
{
    float eps_neg = 0.0f;
    float eps_pos = 0.0f;
    // Dirichlet concentration on the sample's within-host strain
    // proportions: small is an uneven host whose minor lineages drop out.
    float kappa = 0.0f;
    // Pre-PCR expected input template biomass B_i > 0 (ADR-0030); unused when
    // `use_biomass` is false.
    float biomass = 0.0f;
    bool use_biomass = false;
    // Largest latent genotype the per-allele-count tables are filled for.
    int max_latent = 1;
    // Latent genotype size used by CountObservationModel's latent proposal
    // (0 falls back to max_latent). Kept close to max_reported + 3 so
    // unclamping the likelihood's dropout table to max_coi does not inflate
    // unreported-allele proposal rates on monomorphic samples.
    int proposal_latent = 0;
};

// Per-sample quantities shared by every locus, which a model recomputes
// when the sample's error parameters change. ObservationState owns it (one
// live and one saved copy per sample) so that the model itself stays stateless
// and can be shared across the tempering ladder. Its layout is the model's
// business; the presence/absence model leaves it empty unless biomass dropout
// is active.
struct ObservationSampleCache
{
    std::vector<float> values;
    // Start of each locus's block within `values`, or -1 where the model
    // keeps nothing for that locus.
    std::vector<int> offsets;
    // A model's dropout table, one block per allele count among the sample's
    // observed loci: the start of the block for loci of n alleles at [n], or
    // -1 where no observed locus has n.
    std::vector<int> dropout_offsets;
    // Number of distinct locus-efficiency buckets indexed inside each dropout
    // block (1 when all loci share efficiency 1.0).
    int num_eff_buckets = 1;
    // Per-(depth_bucket, eff_bucket) floor/mechanical dropout tail at
    // s_prop = max(2, proposal_latent > 0 ? proposal_latent : max_latent)
    // for latent-genotype proposals.
    std::vector<double> proposal_floor;
    float proposal_floor_kappa = -1.0f;
    float proposal_floor_biomass = -1.0f;
    int proposal_floor_max_latent = 0;
};

// The per-outcome log terms of an observation model at one sample's error
// parameters and one locus. They depend on nothing else, so
// ObservationState caches them per (sample, locus) and refreshes them only when an error
// parameter changes.
//
// The two positive-allele terms come in a constant form and a per-size
// form. A presence/absence model has a per-allele false-negative rate and
// fills only the constants; a count model's dropout depends on how many
// alleles the latent genotype carries, since that is what sets each one's
// expected read fraction, and fills a table instead. Tables live in the
// sample's cache, and the terms hold offsets into it rather than pointers,
// so that copying a sample's terms and cache together (saving, restoring,
// copying a chain) keeps them consistent.
struct ObservationErrorTerms
{
    float log_true_positive = 0.0f;
    float log_false_negative = 0.0f;
    float log_true_negative = 0.0f;
    float log_false_positive = 0.0f;

    // Offset of the per-size table: (log true positive, log false negative)
    // pairs indexed by latent genotype size minus one, clamped at
    // `max_size`. -1 when the model has none.
    int by_size = -1;
    int max_size = 0;

    // Read-count terms for this locus: at `dm_alleles`, for each allele, the
    // Dirichlet-multinomial contribution of its count under the latent and
    // under the error concentration (two entries per allele, latent first);
    // at `dm_norm`, the normaliser indexed by (present, spurious) reported
    // counts. -1 when the locus reports fewer than two alleles, where the
    // counts carry no information.
    int dm_alleles = -1;
    int dm_norm = -1;
    int num_reported = 0;
};

// One sample's observation terms: the model's per-sample cache and the
// per-locus terms that index into it. A value, so a copy is complete.
struct SampleObservation
{
    ObservationSampleCache cache;
    std::vector<ObservationErrorTerms> terms;
};

class ObservationModel
{
   public:
    virtual ~ObservationModel() = default;

    // Whether the model reads `Observation::reads`. ObservationState uses
    // this to decide whether to hold the parameters only a count model has.
    virtual bool uses_reads() const { return false; }

    // Whether the model fills `ObservationSampleCache` (true for the count
    // model, and for the binary model when pre-PCR biomass dropout is active).
    virtual bool uses_cache() const { return uses_reads(); }

    // Whether pre-PCR template biomass dropout is active (ADR-0030).
    virtual bool uses_biomass() const { return false; }

    // Fill the per-sample cache `error_terms` will index into. Called once
    // per sample whenever its error parameters change, before the sample's
    // per-locus terms are recomputed.
    // `observations` is the sample's locus-ordered observations, with a
    // null `calls` where the sample is missing that locus.
    virtual void compute_sample_cache(const SampleErrorState &state,
                                      const std::vector<float> &bucket_depths,
                                      const std::vector<Observation> &observations,
                                      ObservationSampleCache &cache) const
    {
        (void)state;
        (void)bucket_depths;
        (void)observations;
        cache.values.clear();
        cache.offsets.clear();
        cache.proposal_floor.clear();
        cache.proposal_floor_kappa = -1.0f;
        cache.proposal_floor_max_latent = 0;
    }

    // The log terms for one locus at these error parameters.
    virtual ObservationErrorTerms error_terms(
        const SampleErrorState &state, const Observation &obs,
        const ObservationSampleCache &cache) const = 0;

    // log P(observed | latent alleles) given the terms for this sample and
    // locus, and the sample cache they index into.
    virtual float log_likelihood(const std::vector<int> &latent_alleles,
                                 const Observation &obs,
                                 const ObservationErrorTerms &terms,
                                 const ObservationSampleCache &cache) const = 0;

    // log P(observed | latent alleles, sample error parameters).
    float log_likelihood(const std::vector<int> &latent_alleles,
                         const Observation &obs,
                         const SampleErrorState &state) const
    {
        ObservationSampleCache cache;
        Observation local = obs;
        local.depth_bucket = 0;
        local.locus = 0;
        compute_sample_cache(state, {obs.depth}, {local}, cache);
        return log_likelihood(latent_alleles, local,
                              error_terms(state, local, cache), cache);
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
    virtual float sample_latent_genotype(
        Sampler &sampler, const Observation &obs, int max_lineages,
        const SampleErrorState &state, std::vector<int> &latent,
        const ObservationSampleCache *cache = nullptr) const = 0;

    virtual float sample_latent_genotype(
        moire_parallel::DetRng &rng, const Observation &obs, int max_lineages,
        const SampleErrorState &state, std::vector<int> &latent,
        const ObservationSampleCache *cache = nullptr) const = 0;

    // The log probability that sample_latent_genotype, called with these
    // arguments, would draw exactly `latent`; -inf if it could not. The
    // reverse-proposal density in the MH ratio, evaluated at the current
    // bound and error parameters rather than the ones in force when
    // `latent` was drawn, which other moves may since have changed.
    virtual float latent_genotype_log_density(
        const Observation &obs, int max_lineages,
        const SampleErrorState &state, const std::vector<int> &latent,
        const ObservationSampleCache *cache = nullptr) const = 0;
};

std::shared_ptr<const ObservationModel> make_observation_model(
    const Parameters &params, bool have_reads);

#endif  // OBSERVATION_MODEL_H_
