#pragma once

#include <vector>

#include "genotyping_data.h"

/// Each sample's likeliest kin by the observed data alone (ADR-0017, step 4):
/// the `k` other samples with the highest allele-sharing score, ties broken
/// by the lower index, each list sorted by sample index. The kin moves draw
/// partners and clones from these lists; a list depends only on the data,
/// not on the chain's state, so the moves' proposal densities stay exact.
///
/// The score of j for i sums, over loci observed in both, -log of the chance
/// that a host with j's allele count at the locus shares an allele with i
/// when they share one, 1 - prod_{a in A_i} (1 - f_a)^{n_j}, and log(1/20)
/// when they share none (dropout or error); the pair's score is the mean of
/// (i, j) and (j, i). f is each allele's share of the presence calls at its
/// locus, with half a call added to every allele.
std::vector<std::vector<int>> kin_neighbour_lists(GenotypingData const &data, int k);

/// The pair score above, [i][j], for the tests.
std::vector<std::vector<double>> kin_pair_scores(GenotypingData const &data);
