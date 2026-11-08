#pragma once

#include <vector>

/// The spanning probability of a latent genotype at each lineage count:
/// the chance that n lineages, each carrying one of its alleles at their
/// renormalised frequencies q, between them carry every allele, for
/// n = 1..max_n:
///
///   spanning(n) = n! [x^n] prod_i (e^{q_i x} - 1).
///
/// Every term of the recurrences below is positive, so the series keeps
/// double precision however small the probability gets. The
/// inclusion-exclusion form sums alternating terms near one and loses it:
/// a latent genotype with a few rare alleles has a spanning probability far
/// below float resolution at the lineage counts that matter.
class SpanningSeries
{
  public:
    /// spanning(n) into out[n - 1], n = 1..max_n; zero below n = q.size().
    /// An empty q is spanned at any lineage count. The value at each n does
    /// not depend on max_n.
    void operator()(std::vector<float> const &q, int max_n,
                    std::vector<double> &out);

  private:
    /// The series by a recurrence over the subsets of q, k 2^(k - 1)
    /// operations per n against the power series' k n / 2: the cheaper for
    /// up to by_subsets_max_alleles alleles at the lineage counts the
    /// sampler asks for.
    void by_subsets(std::vector<float> const &q, int max_n,
                    std::vector<double> &out);
    /// m! and 1 / m for m up to max_n.
    void grow(int max_n);

    std::vector<double> factorial_{};
    std::vector<double> reciprocal_{};
    std::vector<double> series_{};
    std::vector<double> next_{};
    std::vector<double> kernel_{};
    std::vector<double> subset_series_{};
    std::vector<double> subset_total_{};
};
