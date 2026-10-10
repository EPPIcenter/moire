#ifndef OBSERVATION_STATE_H_
#define OBSERVATION_STATE_H_

#include "observation_model.h"

#include <memory>
#include <vector>

class GenotypingData;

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
    }

    const ObservationModel &model() const { return *model_; }

    // Size for the data and clear every sample's terms; each must then be
    // compute()d and save()d before it is read.
    void reset(int num_samples, int num_loci);

    // Recompute one sample's live terms at these error parameters.
    void compute(int sample, const SampleErrorState &state,
                 const GenotypingData &data);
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
    std::vector<SampleObservation> live_{};
    std::vector<SampleObservation> saved_{};
    // The sample's locus-ordered observations, rebuilt in place rather than
    // stored: three words each, and the cache needs the whole row.
    std::vector<Observation> row_{};
};

#endif  // OBSERVATION_STATE_H_
