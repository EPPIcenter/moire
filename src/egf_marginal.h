#pragma once

#include "lineage_law.h"

#include <cstdint>
#include <functional>
#include <vector>

/// Exact positive-term exponential generating function (EGF) marginalization
/// of latent genotypes under the binary (presence/absence) observation model.
///
/// For an observed binary barcode y in {0, 1}^A, allele frequencies p, and
/// per-allele error rates (q_pos, q_neg), each allele a contributes
///
///   E_a(x) = psi_a(0) + psi_a(1) * (exp(p_a * x) - 1),
///
/// where psi_a(0) = q_pos (y_a = 1) or 1 - q_pos (y_a = 0), and
///       psi_a(1) = 1 - q_neg (y_a = 1) or q_neg (y_a = 0).
///
/// Every coefficient of E_a(x) is non-negative, so multiplying the A power
/// series up to degree D = max_coi yields
///
///   P(y | d, p, q_pos, q_neg) = d! * [x^d] prod_a E_a(x)
///
/// for all d = 1..D simultaneously with no alternating signs or cancellation.
///
/// With carried shared-clone founders F (size f, mismatch rate eta), each
/// present-founder subset S of size t <= d takes t lineages and forces every
/// covered allele a in U(S) to replace E_a(x) with psi_a(1) * exp(p_a * x),
/// reading (d - t)! [x^(d - t)] for the remaining fresh lineages (including
/// d = t with 0 fresh draws), divided by Z = founder_log_mass(law, f, eta).
class EgfMarginal
{
  public:
    explicit EgfMarginal(int max_coi);

    /// log sum_d P(d | law) P(y | d, p, q_pos, q_neg).
    double log_likelihood(std::vector<int> const &obs_calls,
                          std::vector<float> const &frequencies,
                          double q_pos, double q_neg,
                          LineageLaw const &law);

    /// Founder-aware log sum_d P(d | law) M_F(d) / Z.
    /// Identical to the plain call when founders is empty.
    double log_likelihood(std::vector<int> const &obs_calls,
                          std::vector<float> const &frequencies,
                          double q_pos, double q_neg,
                          LineageLaw const &law,
                          std::vector<int> const &founders,
                          double mismatch_rate);

    /// Unnormalized per-lineage-count factors exp(log M(d) - offset) into
    /// `row[d - 1]` for d = 1..max_coi, with `offset = max_d log M(d)`.
    /// Returns log M(1). Matches TransmissionProcess::locus_factors' contract
    /// (without dividing by founder_log_mass Z).
    double locus_factors(std::vector<int> const &obs_calls,
                         std::vector<float> const &frequencies,
                         double q_pos, double q_neg,
                         std::vector<int> const &founders,
                         double mismatch_rate,
                         std::vector<double> &row,
                         double &offset);

    /// Exact founder-row evaluation for all alleles a = 0..A-1 in O(A * top^2):
    /// writes log P(y | law, founders, eta) into `base` and
    /// log P(y | law, founders U {a}, eta) into `row[a]`.
    void founder_row(std::vector<int> const &obs_calls,
                     std::vector<float> const &frequencies,
                     double q_pos, double q_neg,
                     LineageLaw const &law,
                     std::vector<int> const &founders,
                     double mismatch_rate,
                     std::vector<double> &row,
                     double &base);

    /// Exact log-likelihood and reverse-mode adjoints with respect to
    /// frequencies p (size A), q_pos, and q_neg. Supports empty or non-empty
    /// founders.
    double log_likelihood_and_grad(std::vector<int> const &obs_calls,
                                   std::vector<double> const &frequencies,
                                   double q_pos, double q_neg,
                                   LineageLaw const &law,
                                   std::vector<int> const &founders,
                                   double mismatch_rate,
                                   std::vector<double> &grad_p,
                                   double &grad_q_pos,
                                   double &grad_q_neg);

    /// Exact backward-DP draw of a non-empty latent genotype
    /// g ~ P(g | y, law, founders, eta, p, q_pos, q_neg), sorted ascending.
    /// `next_u01` returns a uniform double in [0, 1).
    void sample_latent_genotype(std::vector<int> const &obs_calls,
                                std::vector<float> const &frequencies,
                                double q_pos, double q_neg,
                                LineageLaw const &law,
                                std::vector<int> const &founders,
                                double mismatch_rate,
                                std::function<double()> const &next_u01,
                                std::vector<int> &out);

    /// Exact backward-DP draw at a fixed lineage count d (no founders).
    void sample_latent_genotype_at_d(std::vector<int> const &obs_calls,
                                     std::vector<float> const &frequencies,
                                     double q_pos, double q_neg,
                                     int d,
                                     std::function<double()> const &next_u01,
                                     std::vector<int> &out);

    /// log Z = log sum_d P(d | law) P(Binom(num_founders, 1 - eta) <= d).
    double founder_log_mass(LineageLaw const &law, int num_founders,
                            double mismatch_rate);

    /// Clear cached lineage weights (called by Chain::canonicalize()).
    void clear_memos();

    /// Lazy-scale binary product tree over alleles for O(log(A) * top^2) SALT
    /// proposals in update_p when one allele moves and all others rescale by a
    /// common factor alpha.
    struct SaltTree
    {
        int num_alleles = 0;
        int leaf_base = 0;   // power of 2 >= num_alleles
        int degree = 0;      // top = law.max_lineages()
        int stride = 0;      // degree + 1
        double scale = 1.0;  // cumulative alpha product
        double q_pos = 0.0;
        double q_neg = 0.0;
        LineageLaw law{1, 0, 0.0};
        bool valid = false;

        // Node polynomials [2 * leaf_base][stride] and binary exponents.
        std::vector<double> poly{};
        std::vector<int> exp2{};
        std::vector<unsigned char> is_unit{};
        // Cached weights_[d - 1] * d! for d = 0..degree (0 below law.base).
        std::vector<double> w_fact{};
        std::vector<unsigned char> obs{};
        // Scratch for the path evaluated by salt_tree_eval().
        std::vector<double> path_poly{};
        std::vector<int> path_exp2{};
        int path_allele = -1;
        double path_scale = 1.0;
        bool path_ready = false;
    };

    void salt_tree_build(SaltTree &tree,
                         std::vector<int> const &obs_calls,
                         std::vector<float> const &frequencies,
                         double q_pos, double q_neg,
                         LineageLaw const &law);

    /// Evaluate proposed SALT table where `allele` moved to `new_p_allele`
    /// and all other alleles rescaled by `alpha`. Returns NaN if the tree
    /// cannot serve the proposal safely (caller falls back to full evaluation).
    double salt_tree_eval(SaltTree &tree, int allele, double new_p_allele,
                          double alpha);

    /// Commit the path evaluated by the immediately preceding salt_tree_eval().
    void salt_tree_commit(SaltTree &tree);

  private:
    void fill_weights(LineageLaw const &law);

    int convolve_allele(double const *curr, double *dst, int deg,
                        double p, double psi0, double psi1, bool covered,
                        bool &all_zero);

    static int poly_mul(double const *a, double const *b, double *dst, int deg,
                        bool &all_zero);

    void fill_allele_poly(double *dst, int deg, double p,
                          double psi0, double psi1, bool covered) const;

    int forward_plain(std::vector<int> const &obs_calls,
                      double const *frequencies,
                      int num_alleles,
                      double q_pos, double q_neg,
                      int deg,
                      bool store_layers,
                      unsigned char const *covered_mask,
                      bool &all_zero);

    bool compute_founder_factors(std::vector<int> const &obs_calls,
                                 double const *frequencies,
                                 int num_alleles,
                                 double q_pos, double q_neg,
                                 std::vector<int> const &founders,
                                 double mismatch_rate,
                                 int top,
                                 int &out_exp2);

    // Run backward adjoint pass from `target_w[0..deg]` (already weighted by n!)
    // over layers stored by forward_plain(..., store_layers = true).
    void backward_grad_pass(std::vector<int> const &obs_calls,
                            double const *frequencies,
                            int num_alleles,
                            double q_pos, double q_neg,
                            int deg,
                            double const *target_w,
                            unsigned char const *covered_mask,
                            double outer_weight,
                            std::vector<double> &grad_p,
                            double &grad_q_pos,
                            double &grad_q_neg);

    int max_coi_;
    LineageWeights lineage_weights_{};
    LineageLaw weights_law_{0, -1, 0.0};
    std::vector<double> weights_{};
    std::vector<double> factorial_{};
    std::vector<double> log_factorial_{};
    std::vector<double> reciprocal_{};

    // Scratch buffers
    std::vector<double> poly_{};
    std::vector<double> poly_next_{};
    std::vector<double> kernel_{};
    std::vector<double> freq_buf_{};
    std::vector<double> layers_{};
    std::vector<int> layer_shifts_{};
    std::vector<double> adj_cur_{};
    std::vector<double> adj_prev_{};
    std::vector<double> e_adj_{};
    std::vector<double> founder_present_{};
    std::vector<double> founder_m_{};
    std::vector<double> founder_log_m_{};
    std::vector<double> tree_polys_{};
    std::vector<int> tree_exps_{};
    std::vector<unsigned char> tree_zero_{};
    std::vector<double> subset_weights_{};
    std::vector<int> uniq_founders_{};
    std::vector<int> founder_to_uniq_{};
    std::vector<unsigned char> is_founder_allele_{};
    std::vector<int> non_founder_alleles_{};
    std::vector<unsigned char> covered_buf_{};
    std::vector<double> target_w_buf_{};
    std::vector<double> delta_poly_{};
    std::vector<double> delta_next_{};
};
