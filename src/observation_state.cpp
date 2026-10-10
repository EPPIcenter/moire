#include "observation_state.h"

#include "genotyping_data.h"

void ObservationState::reset(int num_samples, int num_loci)
{
    SampleObservation empty;
    empty.terms.assign(num_loci, ObservationErrorTerms{});
    live_.assign(num_samples, empty);
    saved_ = live_;
}

void ObservationState::compute(int sample, const SampleErrorState &state,
                               const GenotypingData &data)
{
    SampleObservation &s = live_[sample];
    const std::size_t num_loci = data.num_loci;
    if (model_->uses_reads())
    {
        row_.assign(num_loci, Observation{});
        for (std::size_t l = 0; l < num_loci; ++l)
        {
            if (data.is_missing(l, sample))
            {
                continue;
            }
            row_[l] = data.get_observation(l, sample);
            row_[l].locus = static_cast<int>(l);
        }
        model_->compute_sample_cache(state, GenotypingData::bucket_depths,
                                     row_, s.cache);
    }
    for (std::size_t l = 0; l < num_loci; ++l)
    {
        Observation obs = data.get_observation(l, sample);
        obs.locus = static_cast<int>(l);
        s.terms[l] = model_->error_terms(state, obs, s.cache);
    }
}
