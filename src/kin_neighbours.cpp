#include "kin_neighbours.h"

#include <Rcpp.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>

namespace
{
// A shared-nothing locus: dropout or error, about one in twenty.
constexpr double log_no_share = -2.995732273553991;  // log(1 / 20)

// Per locus: each sample's alleles as bits, its allele count, and
// log prod_{a in A_i} (1 - f_a); or no alleles when the locus is missing or
// empty there.
struct LocusSets
{
    int words = 0;
    std::vector<std::uint64_t> bits;  // [sample * words + w]
    std::vector<int> count;
    std::vector<double> log_miss;
};

std::vector<LocusSets> locus_sets(GenotypingData const &data)
{
    const int num_samples = static_cast<int>(data.num_samples);
    const int num_loci = static_cast<int>(data.num_loci);
    std::vector<LocusSets> out(num_loci);
    for (int l = 0; l < num_loci; ++l)
    {
        const int num_alleles = data.num_alleles[l];
        auto &s = out[l];
        s.words = (num_alleles + 63) / 64;
        s.bits.assign(static_cast<std::size_t>(num_samples) * s.words, 0);
        s.count.assign(num_samples, 0);
        s.log_miss.assign(num_samples, 0.0);
        std::vector<double> f(num_alleles, 0.5);
        for (int i = 0; i < num_samples; ++i)
        {
            if (data.is_missing(l, i))
            {
                continue;
            }
            auto const &called = data.get_observed_alleles(l, i);
            for (int a = 0; a < num_alleles; ++a)
            {
                if (called[a])
                {
                    f[a] += 1.0;
                    s.bits[static_cast<std::size_t>(i) * s.words + a / 64] |=
                        std::uint64_t{1} << (a % 64);
                    ++s.count[i];
                }
            }
        }
        const double total = std::accumulate(f.begin(), f.end(), 0.0);
        for (int i = 0; i < num_samples; ++i)
        {
            if (s.count[i] == 0)
            {
                continue;
            }
            auto const &called = data.get_observed_alleles(l, i);
            for (int a = 0; a < num_alleles; ++a)
            {
                if (called[a])
                {
                    s.log_miss[i] += std::log1p(-f[a] / total);
                }
            }
        }
    }
    return out;
}

// The half-score of j for i at one locus: -log of the chance a host with
// j's allele count shares with i, or log_no_share. 0 if either has none.
double locus_term(LocusSets const &s, int i, int j, bool shared)
{
    if (!shared)
    {
        return log_no_share;
    }
    const double chance = -std::expm1(s.log_miss[i] * s.count[j]);
    return -std::log(std::max(chance, 1e-12));
}

void score_row(std::vector<LocusSets> const &sets, int i, std::vector<double> &row)
{
    const int num_samples = static_cast<int>(row.size());
    std::fill(row.begin(), row.end(), 0.0);
    for (auto const &s : sets)
    {
        if (s.count[i] == 0)
        {
            continue;
        }
        const std::uint64_t *bi = &s.bits[static_cast<std::size_t>(i) * s.words];
        for (int j = 0; j < num_samples; ++j)
        {
            if (j == i or s.count[j] == 0)
            {
                continue;
            }
            const std::uint64_t *bj = &s.bits[static_cast<std::size_t>(j) * s.words];
            bool shared = false;
            for (int w = 0; w < s.words and !shared; ++w)
            {
                shared = (bi[w] & bj[w]) != 0;
            }
            row[j] += 0.5 * (locus_term(s, i, j, shared) + locus_term(s, j, i, shared));
        }
    }
}
}  // namespace

std::vector<std::vector<int>> kin_neighbour_lists(GenotypingData const &data, int k)
{
    const int num_samples = static_cast<int>(data.num_samples);
    const int size = std::min(k, num_samples - 1);
    std::vector<std::vector<int>> out(num_samples);
    if (size <= 0)
    {
        return out;
    }
    const auto sets = locus_sets(data);
    std::vector<double> row(num_samples);
    std::vector<int> order(num_samples);
    for (int i = 0; i < num_samples; ++i)
    {
        score_row(sets, i, row);
        order.resize(num_samples);
        std::iota(order.begin(), order.end(), 0);
        order.erase(order.begin() + i);
        std::partial_sort(order.begin(), order.begin() + size, order.end(),
                          [&row](int a, int b) {
                              return row[a] > row[b] or (row[a] == row[b] and a < b);
                          });
        out[i].assign(order.begin(), order.begin() + size);
        std::sort(out[i].begin(), out[i].end());
    }
    return out;
}

std::vector<std::vector<double>> kin_pair_scores(GenotypingData const &data)
{
    const int num_samples = static_cast<int>(data.num_samples);
    const auto sets = locus_sets(data);
    std::vector<std::vector<double>> out(num_samples, std::vector<double>(num_samples));
    for (int i = 0; i < num_samples; ++i)
    {
        score_row(sets, i, out[i]);
    }
    return out;
}

/// Each sample's kin-move partner list (kin_neighbour_lists, 1-based) and
/// the pair scores, from run_mcmc's argument list, for the tests.
// [[Rcpp::export]]
Rcpp::List kin_neighbours_probe(Rcpp::List args, int k)
{
    GenotypingData data(args);
    const auto lists = kin_neighbour_lists(data, k);
    const auto scores = kin_pair_scores(data);
    const int n = static_cast<int>(data.num_samples);
    Rcpp::List neighbours(n);
    Rcpp::NumericMatrix score(n, n);
    for (int i = 0; i < n; ++i)
    {
        Rcpp::IntegerVector v(lists[i].begin(), lists[i].end());
        neighbours[i] = v + 1;
        for (int j = 0; j < n; ++j)
        {
            score(i, j) = scores[i][j];
        }
    }
    return Rcpp::List::create(Rcpp::Named("neighbours") = neighbours,
                              Rcpp::Named("score") = score);
}
