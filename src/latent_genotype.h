#ifndef LATENT_GENOTYPE_H_
#define LATENT_GENOTYPE_H_

#include <vector>

// The alleles a sample carries at one locus (sorted allele indices) together
// with the log probability of proposing exactly this set, for use in MH
// ratios.
struct LatentGenotype
{
    std::vector<int> value;
    float log_prob;
};

#endif  // LATENT_GENOTYPE_H_
