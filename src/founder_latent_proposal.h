#ifndef FOUNDER_LATENT_PROPOSAL_H_
#define FOUNDER_LATENT_PROPOSAL_H_

#include "observation_model.h"

#include <vector>

// The latent-genotype proposal for a sample carrying shared clones
// (ADR-0014). Each founder allele the sample carries at the locus is kept
// with probability 1 - eta, as the transmission process keeps it, and the
// kept founders are added to the observation model's draw. Without founders
// both functions are exactly the observation model's own, draws included.
//
// `founders` are allele indices, one per carried clone, repeats allowed. A
// kept founder can take the genotype past `max_lineages`; the transmission
// term then rejects it.

// Draw into `latent` (sorted) and return the draw's log density.
float sample_founder_latent_genotype(ObservationModel const &model,
                                     Sampler &sampler, Observation const &obs,
                                     int max_lineages,
                                     SampleErrorState const &state,
                                     std::vector<int> const &founders,
                                     double mismatch_rate,
                                     std::vector<int> &latent);

float sample_founder_latent_genotype(ObservationModel const &model,
                                     moire_parallel::DetRng &rng,
                                     Observation const &obs,
                                     int max_lineages,
                                     SampleErrorState const &state,
                                     std::vector<int> const &founders,
                                     double mismatch_rate,
                                     std::vector<int> &latent);

// The log probability that sample_founder_latent_genotype draws `latent`:
// the sum over the kept set K of distinct founders, each in K unless all
// its copies are dropped, of P(K) times the observation model's
// probability of each draw whose union with K is `latent`.
float founder_latent_genotype_log_density(ObservationModel const &model,
                                          Observation const &obs,
                                          int max_lineages,
                                          SampleErrorState const &state,
                                          std::vector<int> const &founders,
                                          double mismatch_rate,
                                          std::vector<int> const &latent);

#endif  // FOUNDER_LATENT_PROPOSAL_H_
