#pragma once

#include "lineage_law.h"
#include "spanning_series.h"

#include <array>
#include <cstdint>
#include <vector>

/// The transmission process at one locus: how likely a latent genotype is,
/// given a population's allele frequencies and how many lineages carried
/// it. A lineage draws one allele from the frequencies; d lineages give the
/// latent genotype when every draw lands in it and every allele of it is
/// drawn, which has probability
///
///   f(d) = spanning(d) total^d,
///
/// total the frequency mass of the latent alleles and spanning(d) the
/// spanning probability: the chance that d lineages, each carrying one
/// of the latent alleles at their renormalised frequencies, carry every
/// one (src/spanning_series.h). A within-host model enters
/// only as the lineage-count law that weights f(d) (ADR-0009).
///
/// A sample carrying shared clones (ADR-0014) brings their founders F at
/// the locus. Each founder is present with probability 1 - eta, eta the
/// founder mismatch rate, and then takes one of the d lineages; the other
/// lineages are fresh draws. With T the present founders,
///
///   f_F(d) = sum_T (1 - eta)^|T| eta^(|F| - |T|) P(L | T, d),
///
/// P(L | T, d) zero unless T is in L, and otherwise the chance that
/// d - |T| fresh draws stay in L and cover L \ T. With no founders f_F = f.
///
/// Holds its own scratch, so one instance serves one chain and the calls
/// below do not allocate once warm.
class TransmissionProcess
{
  public:
    /// `max_coi` bounds d. With `point_mass_shortcut`, a law with no trials
    /// (a point mass at its base) is scored as the single term f(base).
    /// Independent strains and co-transmission take it; the relatedness
    /// model reaches a point mass at m = 1 but keeps the general sum,
    /// whose draws are the reference its tests compare against (the two
    /// agree only to rounding).
    TransmissionProcess(int max_coi, bool point_mass_shortcut);

    /// log sum_d P(d | law) f(d). -inf when the latent genotype has more
    /// alleles than the law has lineages. When `log_frequencies` is supplied,
    /// single-allele terms and underflowed float entries use it directly.
    float log_likelihood(std::vector<int> const &latent,
                         std::vector<float> const &frequencies,
                         LineageLaw const &law,
                         std::vector<double> const *log_frequencies = nullptr);

    /// As above, log sum_d P(d | law) f_F(d) / Z with the founders the
    /// sample carries at the locus (allele indices, repeats allowed) and
    /// the founder mismatch rate, Z = founder_log_mass's. With no founders,
    /// exactly the call above.
    float log_likelihood(std::vector<int> const &latent,
                         std::vector<float> const &frequencies,
                         LineageLaw const &law,
                         std::vector<int> const &founders,
                         double mismatch_rate,
                         std::vector<double> const *log_frequencies = nullptr);

    /// log Z, Z = sum_d P(d | law) P(Binom(num_founders, 1 - eta) <= d):
    /// the mass f_F puts on the latent genotypes, summed over them and the
    /// lineage count. A present founder takes a lineage, so a draw with more
    /// present founders than lineages has no genotype, and the sum of
    /// sum_d P(d) f_F(d) over genotypes is Z, not 1. log_likelihood divides
    /// by it, so the transmission term is a distribution over the latent
    /// genotype and the priors on the law and eta are the stated ones
    /// (model review, B2). Z depends on neither the genotype, the
    /// frequencies nor the founders' alleles, only on their number. Exactly
    /// 0 when the law's fewest lineages hold every founder, as under
    /// independent strains.
    double founder_log_mass(LineageLaw const &law, int num_founders,
                            double mismatch_rate);

    /// The lineage sum of log_likelihood as a polynomial in the latent
    /// mass: coef[d - 1] = P(d | law) spanning(d) for d = floor..top, so
    /// that the likelihood is log sum_d coef[d - 1] total^d. The spanning
    /// probability
    /// depends only on the renormalised latent frequencies, which a change
    /// to an allele outside the latent genotype, the others rescaled to
    /// fill the simplex, leaves unchanged, so the coefficients serve every
    /// such proposal and only the mass needs recomputing. Returns false,
    /// with coef and floor_d unwritten, where log_likelihood takes another
    /// path (too many latent alleles, or the point-mass shortcut).
    bool lineage_coefficients(std::vector<int> const &latent,
                              std::vector<float> const &frequencies,
                              LineageLaw const &law, std::vector<double> &coef,
                              int &floor_d, int &top);

    /// log sum_d coef[d - 1] total^d for d = floor_d..top, summed as
    /// log_likelihood sums it; NaN when the sum is below the linear floor,
    /// where the caller should take log_likelihood instead.
    float log_from_coefficients(std::vector<double> const &coef, int floor_d,
                                int top, float total);

    /// f(d) for d = 1..max_coi into `row`, as exp(log f(d) - offset), zero
    /// below the latent genotype's size, and `offset` the largest log f(d).
    /// Returns log f(1): the latent genotype under a single lineage, -inf
    /// unless it has one allele.
    double locus_factors(std::vector<int> const &latent,
                         std::vector<float> const &frequencies,
                         std::vector<double> &row, double &offset,
                         std::vector<double> const *log_frequencies = nullptr);

    /// As above, f_F(d) with the founders the sample carries at the locus
    /// and the founder mismatch rate. With no founders, exactly the call
    /// above.
    double locus_factors(std::vector<int> const &latent,
                         std::vector<float> const &frequencies,
                         std::vector<int> const &founders,
                         double mismatch_rate, std::vector<double> &row,
                         double &offset,
                         std::vector<double> const *log_frequencies = nullptr);

    /// Empty history-dependent spanning-tree, coverage, and weight memos.
    void clear_memos();

    /// Double-precision transmission log-likelihood and reverse-mode gradient
    /// with respect to `frequencies`, accumulating `weight * d(log L) / dp_a`
    /// into `grad_frequencies[a]` (which must already be sized to
    /// `frequencies.size()`).
    double log_likelihood_and_grad(std::vector<int> const &latent,
                                   std::vector<double> const &frequencies,
                                   LineageLaw const &law,
                                   std::vector<double> &grad_frequencies,
                                   double weight = 1.0);

    /// Founder-aware overload of log_likelihood_and_grad(). With empty
    /// `founders`, delegates to the plain overload.
    double log_likelihood_and_grad(std::vector<int> const &latent,
                                   std::vector<double> const &frequencies,
                                   LineageLaw const &law,
                                   std::vector<int> const &founders,
                                   double mismatch_rate,
                                   std::vector<double> &grad_frequencies,
                                   double weight = 1.0);

  private:
    /// f_F(d) for d = 1..top into founder_f_[d - 1], summed in linear
    /// space. Returns false, and the caller takes founder_log_factors,
    /// when a value it needs may have lost its precision near the double
    /// floor: the largest below min_linear, or f_F(1) there when it is
    /// possible (a one-allele latent genotype).
    bool founder_linear_factors(std::vector<int> const &latent,
                                std::vector<float> const &frequencies,
                                std::vector<int> const &founders,
                                double mismatch_rate, int top,
                                std::vector<double> const *log_frequencies);
    /// The latent genotype's renormalised frequencies, its linear mass (and
    /// exact log mass in `log_mass_out`) and each founder's position in it.
    double prepare_founders(std::vector<int> const &latent,
                            std::vector<float> const &frequencies,
                            std::vector<int> const &founders,
                            std::vector<double> const *log_frequencies,
                            double &log_mass_out);
    /// log f_F(d) for d = 1..top into founder_log_f_[d - 1].
    void founder_log_factors(std::vector<int> const &latent,
                             std::vector<float> const &frequencies,
                             std::vector<int> const &founders,
                             double mismatch_rate, int top,
                             std::vector<double> const *log_frequencies);
    /// For n = 0..max_n, at [n] of the series returned: the chance that n
    /// draws from the latent alleles, renormalised, cover those not in
    /// `covered` (a mask over the latent genotype's positions). The series
    /// stays valid until the next call.
    const double *fill_coverage(unsigned covered, int max_n);
    /// The series itself, for the positions covered_ marks.
    void compute_coverage(int max_n);

    /// The lineage sum of log_likelihood in log space, for when the linear
    /// sum underflows.
    float log_space(LineageLaw const &law, float log_total,
                    std::vector<double> const &cov);
    /// spanning(n) for n = 1..top (at index n - 1) of the frequencies in
    /// renormalised_, from the memo when it holds them. It is a
    /// function of those frequencies alone, and many samples share a latent
    /// genotype, so a move that scores every sample under one table
    /// computes it once per distinct genotype. Keyed on the frequencies'
    /// exact bits: an entry is never stale, only overwritten, and a hit
    /// returns what a fresh call would.
    std::vector<double> const &spanning_of(int top);
    /// log Binom(x | size, p) from log p and log(1 - p).
    float log_binom(int x, int size, float log_prob, float log_not_prob) const;

    int max_coi_;
    bool point_mass_shortcut_;
    SpanningSeries spanning_series_;
    LineageWeights lineage_weights_;
    // log(i!) for the binomial coefficients, as Sampler keeps them.
    std::array<float, 128> log_factorial_{};
    std::vector<float> renormalised_{};
    // The spanning memo: direct-mapped by a hash of the key; a collision
    // overwrites. Entries keep their storage once warm.
    struct SpanningMemoEntry
    {
        std::vector<std::uint32_t> key;
        int max_n = 0;
        std::vector<double> spanning;
    };
    // Enough for every distinct latent genotype of several alleles across
    // the loci of a data set of thousands of samples, which a sweep's
    // eff-COI move asks for once each at fixed tables.
    static constexpr std::size_t spanning_memo_slots = 32768;
    // A cache, so a copy starts empty rather than copying 32768 entries'
    // vectors (about 65,000 allocations; the exact probes copy a chain for
    // every state they score). It is allocated on first use.
    struct SpanningMemo
    {
        std::vector<SpanningMemoEntry> slots;
        SpanningMemo() = default;
        SpanningMemo(SpanningMemo const &) {}
        SpanningMemo(SpanningMemo &&) = default;
        SpanningMemo &operator=(SpanningMemo const &)
        {
            slots.clear();
            return *this;
        }
        SpanningMemo &operator=(SpanningMemo &&) = default;
    };
    SpanningMemo spanning_memo_{};
    std::vector<std::uint32_t> spanning_key_bits_{};
    std::vector<float> log_terms_{};
    // P(d) under weights_law_, the law of the last call: a chain scores one
    // sample at many loci and founder sets in a row.
    void fill_weights(LineageLaw const &law);
    std::vector<double> weights_{};
    LineageLaw weights_law_{0, -1, 0.0};
    std::vector<double> pow_total_{};
    // Founder-aware scratch: log f_F(d), the log terms of each d by present
    // founders and their largest, each founder's position in the latent
    // genotype (-1 if absent), the latent frequencies renormalised, which
    // latent alleles the present founders cover, and the coverage series
    // with its working copy.
    std::vector<double> founder_log_f_{};
    // P(t) of the present founders' count, for founder_log_mass.
    std::vector<double> founder_present_{};
    std::vector<double> founder_terms_{};
    std::vector<double> founder_max_{};
    std::vector<int> founder_position_{};
    std::vector<double> latent_share_{};
    std::vector<char> covered_{};
    std::vector<double> coverage_{};
    std::vector<double> coverage_next_{};
    // Coverage series already computed for the renormalised frequencies in
    // coverage_key_, by covered positions (a mask), each as far as max_n.
    // Cleared when the frequencies change (prepare_founders): within a
    // group or slot move a carrier's genotype is scored under one table for
    // many founder sets. Genotypes of more alleles than a mask holds are
    // not cached.
    struct CoverageEntry
    {
        std::uint64_t covered;
        int max_n;
        std::vector<double> series;
    };
    static constexpr std::size_t max_coverage_entries = 64;
    static constexpr int max_cached_alleles = 64;
    std::vector<double> coverage_key_{};
    std::vector<CoverageEntry> coverage_cache_{};
    std::size_t coverage_used_ = 0;
    // f_F(d) in linear space, and the latent mass's powers.
    std::vector<double> founder_f_{};
    std::vector<double> pow_mass_{};
    // log P(d) f_F(d) per d, for the founder-aware likelihood's sum.
    std::vector<double> lineage_terms_{};
    // Scratch for log_likelihood_and_grad().
    struct MonoGradTerm
    {
        int fresh;
        double log_val;
    };
    struct MaskGradEntry
    {
        int cov_idx;
        int num_present;
        double log_weight;
    };
    struct CovGradGroup
    {
        std::vector<char> covered;
        std::vector<int> uncov;
        int max_fresh{0};
        std::vector<double> prefix;
        std::vector<double> kernels;
        std::vector<double> u;
    };
    struct EvalGradTerm
    {
        int cov_idx;
        int fresh;
        double log_val;
    };
    std::vector<double> q_double_{};
    std::vector<double> series_double_{};
    std::vector<double> spanning_double_{};
    std::vector<double> term_double_{};
    std::vector<double> u_double_{};
    std::vector<double> grad_q_double_{};
    std::vector<double> log_fact_double_{};
    std::vector<double> recip_double_{};
    std::vector<MonoGradTerm> mono_grad_terms_{};
    std::vector<MaskGradEntry> mask_grad_entries_{};
    std::vector<CovGradGroup> cov_grad_groups_{};
    std::size_t cov_grad_used_{0};
    std::vector<char> cov_grad_tmp_{};
    std::vector<EvalGradTerm> eval_grad_terms_{};
    std::vector<double> adj_double_{};
    std::vector<double> adj_next_double_{};
};
