#ifndef OBSERVATION_STATE_H_
#define OBSERVATION_STATE_H_

#include "observation_model.h"

#include <memory>
#include <optional>
#include <vector>

class GenotypingData;
class Parameters;
class Sampler;

// The count model's per-sample parameter (ADR-0010): within-host evenness,
// the Dirichlet concentration kappa_i on a host's strain proportions. Small
// is an uneven host, whose minor lineages fall under the reporting floor.
// log kappa_i ~ N(mu, sigma^2), with mu and sigma learned. The MH move on
// kappa_i is Chain::update_kappa, since it rescores the sample's loci.
struct WithinHostEvenness
{
    std::vector<float> kappa{};
    // Adapted per-sample proposal variance on the log scale.
    std::vector<float> proposal_var{};
    std::vector<int> accept{};
    float mu = 0.0f;
    float sigma = 1.0f;

    // kappa starts at the hierarchy's prior mean, jittered.
    void initialize(int num_samples, const Parameters &params, Sampler &sampler);
    // log density of kappa_i, over kappa itself (the log's Jacobian
    // included).
    float log_prior(int sample) const;
    // Conjugate draws of mu and sigma given every kappa_i.
    void update_hyper(const Parameters &params, Sampler &sampler);
};

// A chain's observation model with its per-sample terms: the live copy the
// moves score against and the copy saved at the last acceptance. A move
// that changes a sample's error parameters calls compute(), then save() if
// it is accepted or restore() if not. Copies of the chain share the model,
// which is stateless, and copy everything else.
class ObservationState
{
   public:
    explicit ObservationState(std::shared_ptr<const ObservationModel> model)
        : model_(std::move(model))
    {
        if (model_->uses_reads())
        {
            evenness_.emplace();
        }
    }

    const ObservationModel &model() const { return *model_; }

    // The count model's parameters; absent under presence/absence.
    bool has_evenness() const { return evenness_.has_value(); }
    WithinHostEvenness &evenness() { return *evenness_; }
    const WithinHostEvenness &evenness() const { return *evenness_; }
    // kappa_i as the models read it: 1 where there is none, which the
    // presence/absence model ignores.
    float kappa(int sample) const
    {
        return evenness_ ? evenness_->kappa[sample] : 1.0f;
    }

    // Size for the data and clear every sample's terms; each must then be
    // compute()d and save()d before it is read.
    void reset(int num_samples, int num_loci);

    // Recompute one sample's live terms at these error parameters.
    void compute(int sample, const SampleErrorState &state,
                 const GenotypingData &data);
    // Thread-safe overload using caller-owned scratch for the sample's
    // locus-ordered observation row.
    void compute(int sample, const SampleErrorState &state,
                 const GenotypingData &data,
                 std::vector<Observation> &row_scratch);
    void save(int sample) { saved_[sample] = live_[sample]; }
    void restore(int sample) { live_[sample] = saved_[sample]; }

    // log P(observation | latent) under the sample's live terms. `obs` is
    // the sample's observation at its locus (Observation::locus set).
    float log_likelihood(int sample, const Observation &obs,
                         const std::vector<int> &latent) const
    {
        const SampleObservation &s = live_[sample];
        return model_->log_likelihood(latent, obs, s.terms[obs.locus], s.cache);
    }

    const SampleObservation &live(int sample) const { return live_[sample]; }
    const SampleObservation &saved(int sample) const { return saved_[sample]; }

   private:
    std::shared_ptr<const ObservationModel> model_;
    std::optional<WithinHostEvenness> evenness_{};
    std::vector<SampleObservation> live_{};
    std::vector<SampleObservation> saved_{};
    // The sample's locus-ordered observations, rebuilt in place rather than
    // stored: three words each, and the cache needs the whole row.
    std::vector<Observation> row_{};
};

#endif  // OBSERVATION_STATE_H_
