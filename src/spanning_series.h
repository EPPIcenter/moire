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

    /// Ordinary power series P_m = [x^m] prod_{c = 0}^{k - 1} (e^{q_c x} - 1)
    /// for m = 0..max_n into `series_out` (size max_n + 1), and
    /// `spanning_out[n - 1] = n! * P_n` for n = 1..max_n, keeping prefix
    /// polynomials for backward_adjoint(). Every term is positive.
    void forward_series(std::vector<double> const &q, int max_n,
                        std::vector<double> &series_out,
                        std::vector<double> &spanning_out);

    /// Reverse-mode adjoint for the immediately preceding forward_series()
    /// call: given `u[d]` (size >= max_n + 1, indexed by degree d = 1..max_n),
    /// writes grad_out[c] = sum_{d = k}^{max_n} u[d] * (P_{d - 1} + P^{(-c)}_{d - 1})
    /// for c = 0..k - 1.
    void backward_adjoint(std::vector<double> const &q, int max_n,
                          std::vector<double> const &u,
                          std::vector<double> &grad_out);

    /// Convenience value + VJP: fills spanning_out[n - 1] = spanning(n; q)
    /// for n = 1..max_n and grad_q[c] = sum_n d_spanning[n - 1] *
    /// d(spanning(n; q)) / dq_c.
    void value_and_grad(std::vector<double> const &q, int max_n,
                        std::vector<double> &spanning_out,
                        std::vector<double> const &d_spanning,
                        std::vector<double> &grad_q);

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
    std::vector<double> prefix_{};
    std::vector<double> kernels_{};
    std::vector<double> adj_{};
    std::vector<double> adj_next_{};
    std::vector<double> series_scratch_{};
    std::vector<double> u_scratch_{};
};
