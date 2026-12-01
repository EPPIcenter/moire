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
/// When the unobserved uncovered allele set N is non-trivial and r = q_neg /
/// (1 - q_pos) is well-conditioned, the product over N is accelerated from
/// O(|N| * top^2) to O(|N| * top + top^2) via the Bernoulli cumulant power-sum
/// formal-exp identity:
///
///   prod_{a in N} E_a(x) = (1 - q_pos)^|N| * exp(sum_{k=1}^{top} f_k(r) S_k x^k),
///
/// where S_k = sum_{a in N} p_a^k and f_k(r) = [y^k] log(1 + r (e^y - 1)),
/// with an automatic per-degree cancellation certificate that falls back to
/// the exact positive-term DP whenever conditioning degrades.
///
/// With carried shared-clone founders F (size f, mismatch rate eta), each
/// clone's strain is a lineage of its own, so the law's base rises to |F|
/// (`LineageLaw::with_clone_strains`, ADR-0014 amended 2026-11-29). Each
/// present-founder subset S of size t <= |F| <= d takes t lineages and forces
/// every covered allele a in U(S) to replace E_a(x) with psi_a(1) * exp(p_a * x),
/// reading (d - t)! [x^(d - t)] for the remaining fresh lineages (including
/// d = t with 0 fresh lineages). Since d >= |F| >= t under the raised law,
/// every draw gives a latent genotype and no normalising divisor is needed.
class EgfMarginal
{
  public:
    explicit EgfMarginal(int max_coi);

    /// log sum_d P(d | law) P(y | d, p, q_pos, q_neg).
    double log_likelihood(std::vector<int> const &obs_calls,
                          std::vector<float> const &frequencies,
                          double q_pos, double q_neg,
                          LineageLaw const &law);

    /// Founder-aware log sum_d P(d | law') M_F(d) with
    /// law' = law.with_clone_strains(|F|). Returns -inf when |F| > max_lineages.
    /// Identical to the plain call when founders is empty.
    double log_likelihood(std::vector<int> const &obs_calls,
                          std::vector<float> const &frequencies,
                          double q_pos, double q_neg,
                          LineageLaw const &law,
                          std::vector<int> const &founders,
                          double mismatch_rate);

    /// Unnormalized per-lineage-count factors exp(log M(d) - offset) into
    /// `row[d - 1]` for d = 1..max_coi, with `offset = max_d log M(d)`.
    /// Returns log M(1). Matches TransmissionProcess::locus_factors' contract.
    double locus_factors(std::vector<int> const &obs_calls,
                         std::vector<float> const &frequencies,
                         double q_pos, double q_neg,
                         std::vector<int> const &founders,
                         double mismatch_rate,
                         std::vector<double> &row,
                         double &offset);

    /// Exact founder-row evaluation for all alleles a = 0..A-1:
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

    /// Clear cached lineage weights and Bernoulli CGF memos (called by
    /// Chain::canonicalize()).
    void clear_memos();

    /// Test-only switch to force the exact positive-term DP path without the
    /// power-sum formal-exp shortcut, for direct parity tests.
    void set_force_direct(bool force) { force_direct_ = force; }

    /// Per-member power-sum SALT cache for O(top^2) single-allele frequency
    /// proposals in update_p and site_field_sites (when one allele moves and
    /// all other alleles rescale by a common factor alpha).
    /// Reads the member's observed barcode, lineage law, error rates, and
    /// current locus allele frequencies; valid only within one locus's
    /// single-allele proposal loop.
    struct PowerSumSalt
    {
        int num_alleles = 0;
        int degree = 0;       // top = law.max_lineages()
        int stride = 0;       // degree + 1
        int num_unobs = 0;    // |N|
        double scale = 1.0;   // cumulative alpha product
        double q_pos = 0.0;
        double q_neg = 0.0;
        double r = 0.0;
        double log_unobs_prefactor = 0.0;  // |N| * log(1 - q_pos)
        LineageLaw law{1, 0, 0.0};
        bool valid = false;

        std::vector<unsigned char> obs{};
        std::vector<int> obs_alleles{};
        std::vector<double> base_p{};   // unscaled frequencies p_a / scale
        std::vector<double> s_base{};   // unscaled sum_{a in N} base_p[a]^k
        std::vector<double> f_c{};      // c_k(r) = k * f_k(r)
        std::vector<double> f_abs_c{};  // cancellation bound for c_k(r)
        std::vector<double> obs_poly{}; // prod_{b in O} E_b(u; base_p[b])
        int obs_exp2 = 0;
        // Cached weights_[d - 1] * d! for d = 0..degree (0 below law.base).
        std::vector<double> w_fact{};

        // Pending proposal state for power_sum_salt_commit().
        int prop_allele = -1;
        double prop_new_base_p = 0.0;
        double prop_scale = 1.0;
        std::vector<double> prop_s_base{};
        std::vector<double> prop_obs_poly{};
        int prop_obs_exp2 = 0;
        bool prop_obs_dirty = false;
        bool prop_ready = false;
    };

    void power_sum_salt_build(PowerSumSalt &cache,
                              std::vector<int> const &obs_calls,
                              std::vector<float> const &frequencies,
                              double q_pos, double q_neg,
                              LineageLaw const &law);

    /// Evaluate proposed single-allele move where `allele` moved to
    /// `new_p_allele` and all other alleles rescaled by `alpha`. Returns NaN
    /// if the cache cannot serve the proposal with certified precision (caller
    /// falls back to full evaluation).
    double power_sum_salt_eval(PowerSumSalt &cache, int allele,
                               double new_p_allele, double alpha);

    /// Commit the proposal evaluated by the immediately preceding
    /// power_sum_salt_eval().
    void power_sum_salt_commit(PowerSumSalt &cache);

  private:
    void fill_weights(LineageLaw const &law);
    void fill_bernoulli_cgf(double r, int deg);
    void fill_bernoulli_cgf_deriv(double r, int deg);

    /// Build prod_{a in N} E_a(x) up to degree `deg` via power-sum formal-exp,
    /// where N = {a : obs_calls[a] == 0 and !(exclude_mask && exclude_mask[a])}.
    /// Appends all alleles outside N into `direct_alleles`. Returns false if
    /// the power-sum shortcut is not applicable or fails its cancellation
    /// certificate (caller falls back to exact positive-term DP).
    bool build_unobserved_poly(std::vector<int> const &obs_calls,
                               double const *frequencies,
                               int num_alleles,
                               double q_pos, double q_neg,
                               int deg,
                               unsigned char const *exclude_mask,
                               double *out_poly,
                               int &out_exp2,
                               std::vector<int> &direct_alleles,
                               int &out_num_unobs,
                               double *out_s_pow = nullptr);

    int convolve_allele(double const *curr, double *dst, int deg,
                        double p, double psi0, double psi1, bool covered,
                        bool &all_zero);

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

    // Run backward adjoint pass from `target_w[0..deg]` (already weighted by
    // n!) over all A layers stored by forward_plain(..., store_layers = true).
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

    // Power-sum accelerated forward + backward gradient pass for one
    // covered_mask branch; returns false if fallback to exact positive-term
    // DP is required.
    bool grad_branch_power_sum(std::vector<int> const &obs_calls,
                               double const *frequencies,
                               int num_alleles,
                               double q_pos, double q_neg,
                               int deg,
                               double const *target_w,
                               unsigned char const *covered_mask,
                               double outer_weight,
                               std::vector<double> &grad_p,
                               double &grad_q_pos,
                               double &grad_q_neg,
                               double &out_log_s);

    int max_coi_;
    bool force_direct_ = false;
    LineageWeights lineage_weights_{};
    LineageLaw weights_law_{0, -1, 0.0};
    std::vector<double> weights_{};
    std::vector<double> factorial_{};
    std::vector<double> inv_factorial_{};
    std::vector<double> log_factorial_{};
    std::vector<double> reciprocal_{};

    // Cached Bernoulli CGF coefficients c_k(r) = k * f_k(r) and bounds.
    double cgf_r_cached_ = -1.0;
    int cgf_deg_cached_ = -1;
    std::vector<double> cgf_c_{};
    std::vector<double> cgf_abs_c_{};
    std::vector<double> cgf_d_{};  // f'_k(r) for reverse-mode adjoints

    // Scratch buffers
    std::vector<double> poly_{};
    std::vector<double> poly_next_{};
    std::vector<double> freq_buf_{};
    std::vector<double> s_pow_buf_{};
    std::vector<double> h_buf_{};
    std::vector<double> abs_h_buf_{};
    std::vector<double> u_poly_buf_{};
    std::vector<double> q_scaled_buf_{};
    std::vector<double> g_bar_buf_{};
    std::vector<double> horner_w_{};
    std::vector<double> horner_abs_w_{};
    std::vector<int> direct_alleles_{};
    std::vector<double> layers_{};
    std::vector<int> layer_shifts_{};
    std::vector<double> adj_cur_{};
    std::vector<double> adj_prev_{};
    std::vector<double> e_adj_{};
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
};
