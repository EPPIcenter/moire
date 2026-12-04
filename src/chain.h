#pragma once

#ifndef CHAIN_H_
#define CHAIN_H_

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include "binary_observation_model.h"
#include "block_nuts.h"
#include "clone_groups.h"
#include "combination_indices_generator.h"
#include "count_observation_model.h"
#include "det_rng.h"
#include "egf_marginal.h"
#include "family_founder_law.h"
#include "f_model_nuts.h"
#include "genotyping_data.h"
#include "lineage_law.h"
#include "observation_model.h"
#include "observation_state.h"
#include "origin_tables.h"
#include "parameters.h"
#include "population_parameter.h"
#include "mcmc_utils.h"
#include "sampler.h"
#include "site_field.h"
#include "thread_pool.h"
#include "transmission_process.h"

#include <Rcpp.h>

#include <cmath>
#include <limits>
#include <map>
#include <string>
#include <utility>

// Bounds on sampled values, shared by the moves and the population
// parameters.
inline constexpr float min_sampled = std::numeric_limits<float>::min();
// Upper bound for a sampled fraction, as min_sampled is the lower.
inline constexpr float max_fraction =
    1.0f - std::numeric_limits<float>::epsilon();
// COI means live on (min_mean_coi, max_coi).
inline constexpr float min_mean_coi = 1e-5f;
// Floor on the F-model drift F_k. Below this the tables are pinned to the
// ancestor (their s.d. is below 5e-4) and theta = (1 - F) / F is about 1e6.
// Letting F reach min_sampled gives theta ~ 1e38, at which libc++'s gamma
// sampler overflows internally and never returns.
inline constexpr float min_drift = 1e-6f;
// Support bounds and Gamma(shape, scale) hyperprior for the hierarchical
// F-model drift prior, shared by SALT (chain.cpp) and NUTS (f_model_nuts.cpp).
inline constexpr float drift_mean_min = 1e-3f;
inline constexpr float drift_mean_max = 1.0f - drift_mean_min;
inline constexpr float drift_conc_min = 1e-3f;
inline constexpr float drift_conc_shape = 2.0f;
inline constexpr float drift_conc_scale = 10.0f;

// Defined in chain.cpp (indexed at its top). The test hook ChainProbe is in
// chain_probe.cpp.
class Chain
{
    // Test hook (src/chain_probe.cpp): rescores the joint from scratch to
    // check the moves' ratios and running totals against it.
    friend class ChainProbe;
    friend class SiteFieldNutsProbe;
    friend class WithinHostNutsProbe;
    // Adaptive-tempering SMC validation oracle (src/smc.cpp): draws particles
    // from the exact generative prior and updates latent genotypes from it.
    friend class SmcEngine;
    friend class MeanCoiParameter;
    friend class CoTransmissionFractionParameter;

   public:
    FModelNutsState const &freq_nuts_state() const { return freq_nuts_; }
    void set_thread_pool(moire_parallel::ThreadPool *pool) noexcept
    {
        pool_.ptr = pool;
    }

   private:
    /// Non-copying pointer to MCMC's worker pool: copied Chain probes stay
    /// single-threaded while moved Chains inside MCMC keep their binding.
    struct PoolRef
    {
        moire_parallel::ThreadPool *ptr{nullptr};
        PoolRef() = default;
        PoolRef(PoolRef const &) noexcept : ptr(nullptr) {}
        PoolRef(PoolRef &&o) noexcept : ptr(o.ptr) { o.ptr = nullptr; }
        PoolRef &operator=(PoolRef const &) noexcept
        {
            ptr = nullptr;
            return *this;
        }
        PoolRef &operator=(PoolRef &&o) noexcept
        {
            ptr = o.ptr;
            o.ptr = nullptr;
            return *this;
        }
    };

    /// Exact local delta accumulator for parallel per-unit MH moves, matching
    /// RunningTotal's non-finite semantics without touching shared totals.
    struct LocalDelta
    {
        double sum{0.0};
        int old_nonfinite{0};
        int new_nonfinite{0};
        bool has_nan{false};

        void add_term(double old_val, double new_val) noexcept
        {
            const bool of = std::isfinite(old_val);
            const bool nf = std::isfinite(new_val);
            if (std::isnan(new_val))
            {
                has_nan = true;
            }
            if (!of)
            {
                ++old_nonfinite;
            }
            if (!nf)
            {
                ++new_nonfinite;
            }
            if (of && nf)
            {
                sum += new_val - old_val;
            }
        }

        double delta(double scale = 1.0) const noexcept
        {
            if (has_nan)
            {
                return std::numeric_limits<double>::quiet_NaN();
            }
            if (new_nonfinite > 0)
            {
                return -std::numeric_limits<double>::infinity();
            }
            if (old_nonfinite > 0)
            {
                return std::numeric_limits<double>::infinity();
            }
            return scale * sum;
        }
    };

    static double combine_local_deltas(double a, double b) noexcept
    {
        if (std::isnan(a) || std::isnan(b))
        {
            return std::numeric_limits<double>::quiet_NaN();
        }
        if (a == -std::numeric_limits<double>::infinity() ||
            b == -std::numeric_limits<double>::infinity())
        {
            return -std::numeric_limits<double>::infinity();
        }
        return a + b;
    }

    GenotypingData genotyping_data;
    Parameters params;
    Sampler sampler;
    // Constant per-tempered-chain seed (Seed::pt_replica(params.seed, replica_id))
    // used to key counter-based DetRng streams under within-chain parallelism.
    std::uint64_t chain_seed_{0};
    PoolRef pool_{};
    // The error process from latent genotype to observation, with each
    // sample's terms at its current error parameters and the copy saved at
    // the last acceptance.
    ObservationState obs_;
    // Recompute a sample's live observation terms at its error parameters.
    void compute_obs_terms(int sample);
    float obs_log_likelihood(int sample, int locus,
                             std::vector<int> const &latent) const;
    // The error parameters an observation model reads for one sample. The
    // single place the chain's state is handed to the seam, so that adding
    // one is a change here and not at twenty call sites.
    SampleErrorState error_state(int sample) const;
    // The observation at one sample and locus, tagged with the locus so
    // that a model can find its block in the sample cache.
    Observation observation_at(int locus, int sample) const;
    // How likely a latent genotype is given a frequency table and a
    // lineage-count law (src/transmission_process.h).
    TransmissionProcess transmission_;
    // Exact positive-term EGF marginalizer for latent genotypes under the
    // binary observation model (src/egf_marginal.h). Active when
    // params.marginalize_latents is true.
    mutable EgfMarginal egf_marginal_;
    // Scratch for the allele-frequency proposals.
    std::vector<double> log_p_prop_{};
    std::vector<double> log_p_prev_{};
    std::vector<float> p_prev_{};
    // The per-sample moves (m, eff-COI, (J, B), error rates, evenness, the
    // joint sample move) visit samples in index order. Each update reads and
    // writes only its own sample's terms, so the order does not change the
    // target; in order, the samples' term arrays and latent genotypes
    // stream through the cache, where a shuffled order misses it at every
    // sample once the data outgrow it.
    std::vector<int> sample_order_{};
    std::vector<int> const &samples_in_order();
    // Per member of the population at the locus update_p is on, read from
    // its latent genotype, law and error parameters, none of which update_p
    // changes: its observation term, and its lineage sum as a polynomial in
    // the latent mass (TransmissionProcess::lineage_coefficients), which
    // serves every proposal on an allele outside its latent genotype.
    // `fast` is false where the member is scored in full (missing,
    // carrying shared clones, or a law the polynomial does not cover).
    struct LocusMemberTerms
    {
        bool missing = false;
        bool fast = false;
        // The transmission term under the table being proposed.
        float new_tx = 0.0f;
        int floor_d = 0;
        int top = 0;
        float obs = 0.0f;
        std::vector<double> coef;
        // The latent alleles as bits, at loci of up to 64 alleles, for the
        // per-proposal membership test; otherwise empty and searched.
        std::uint64_t latent_bits = 0;
        bool has_bits = false;
        bool carries(std::vector<int> const &latent, int allele) const
        {
            if (has_bits)
            {
                return (latent_bits >> allele) & 1u;
            }
            return std::find(latent.begin(), latent.end(), allele) !=
                   latent.end();
        }
    };
    std::vector<LocusMemberTerms> p_member_terms_{};
    // Per-member power-sum SALT caches used inside update_p and
    // site_field_sites when params.marginalize_latents is true. Holds the
    // member's unobserved-allele power sums and observed-allele product;
    // valid only within one locus's SALT loop.
    std::vector<EgfMarginal::PowerSumSalt> p_egf_salt_{};
    void prepare_member_terms(int pop, int locus);
    void refresh_member_terms(int pop, int locus, int allele);
    double score_member_terms(int pop, int locus, int allele);
    void write_member_terms(int pop, int locus);
    // Lineage-count weights for the eff-COI and (J, B) sums.
    LineageWeights lineage_weights_{};

    // Per-locus draw-count factors exp(log f_l(d) - M_l), indexed
    // [locus][d - 1], with the offsets M_l; loci the sample is missing hold
    // an empty row. Read from the sample's latent genotypes, its population
    // table and, for a carrier of shared clones, its carried clones'
    // founders and the founder mismatch rate; this and the fields below
    // through ecoi_f_offset_sum_ are one sample's, current until any of
    // those moves.
    std::vector<std::vector<double>> ecoi_f_{};
    // The loci whose factors have no closed form (more than one latent
    // allele, or founders), and ecoi_f_ of those by draw count first,
    // [(d - 1) * generic + g], zero below a locus's smallest draw count, so
    // that the sums over d in eff_coi_log_marginal run across loci, which
    // vectorizes, in the order each locus's own sum takes. ecoi_min_draw_
    // is the smallest draw count any of them needs. ecoi_geo_u_ holds
    // 1 - T for each of the others (one latent allele of frequency T, no
    // founders), whose factors are T^(d - 1); -1 at generic and missing
    // loci.
    std::vector<int> ecoi_generic_{};
    std::vector<double> ecoi_f_by_draws_{};
    int ecoi_min_draw_{1};
    std::vector<double> ecoi_geo_u_{};
    std::vector<int> ecoi_geo_loci_{};
    std::vector<double> ecoi_f_offset_{};
    std::vector<int> ecoi_min_draws_{};
    // Largest latent genotype at any locus (m cannot go below it) and the
    // log transmission likelihood at m = 1 summed over loci (-inf if that is
    // above one).
    int ecoi_max_latent_{1};
    double ecoi_loglik_mono_{0.0};
    // Sum of the offsets over the sample's observed loci.
    double ecoi_f_offset_sum_{0.0};
    // One candidate state's lineage weights, indexed [d - 1].
    std::vector<double> ecoi_w_{};
    // The weight ecoi_w_ holds above each draw count, for stopping a sum.
    std::vector<double> ecoi_w_tail_{};
    // The terms of a sample's sum over m at one value of e, indexed [m - 1]:
    // everything but the COI prior (tempered likelihood over loci, Beta prior
    // of r(e, m), Jacobian), -inf where m is not admissible; r(e, m); and the
    // transmission likelihood per locus relative to the locus offset,
    // [m - 1][locus], with the offsets (log lik + offset is the log
    // likelihood). The offsets are copied in because the terms outlive the
    // scratch: update_mean_coi commits from them after every sample's turn.
    struct EffCoiTerms
    {
        int first_m{0};
        std::vector<double> log_rest{};
        std::vector<float> r{};
        // Per m, the sums of the loci in `generic`, in that order, at
        // [(m - 1) * generic.size() + g], one block. A
        // locus not in it has one latent allele and no founders: its
        // factors are T^(d - 1), so its sum is (1 - q u)^(m - 1) with
        // u = 1 - T in geo_u and q = (e - 1) / (m - 1). Such loci occur
        // only in a sample carrying no clone, whose base is 1.
        std::vector<double> lik{};
        std::vector<int> generic{};
        std::vector<double> geo_u{};
        // The law's base (lineage_base) and e less it: at COI m the
        // independent-draw probability is q = (e - base) / (m - base).
        int base{1};
        double e_minus_base{0.0};
        std::vector<double> offset{};
    };
    // ecoi_state_[i] describes sample i at its current e after
    // update_eff_coi (unused at the atom); update_mean_coi reads it, so
    // the two run back to back. Built from ecoi_f_, it reads the latent
    // genotypes, population table, carried clones' founders and founder
    // mismatch rate as well as e, so no move that changes one of them, the
    // clone moves included, runs between the two.
    // ecoi_prop_ is the proposal's.
    std::vector<EffCoiTerms> ecoi_state_{};
    // log(n) for n = 0..max_coi (log_int_[0] unused), for the per-m terms.
    std::vector<double> log_int_{};
    // Scratch for eff_coi_log_sum: log_rest plus the COI prior, per m.
    std::vector<double> ecoi_sum_terms_{};
    // Set and save one genotyping term from its transmission part, with the
    // observation part at the sample's latent genotype.
    void commit_locus_term(int sample, int locus, double tx);
    EffCoiTerms ecoi_prop_{};

    /// A sample's (J, B) grid, everything but the ZTPois prior on J, left
    /// behind by update_jb so that the collapsed mean-COI move can reuse
    /// it exactly as it reuses EffCoiTerms. Built from ecoi_f_, so it reads
    /// the latent genotypes, population table, carried clones' founders and
    /// founder mismatch rate, and psi; co-transmission excludes clone
    /// sharing, so the clone terms are absent whenever it is used.
    struct JbTerms
    {
        // Tempered log likelihood of the latents at [J - 1][B]; rows are
        // empty where no B is admissible, -inf where the pair cannot have
        // produced them. The prior is applied on top, so that the collapsed
        // moves on lambda and omega can both read one grid.
        std::vector<std::vector<double>> log_lik_jb{};
        // The above plus log Binom(B | J, omega) at the omega last applied.
        std::vector<std::vector<double>> log_jb{};
        // Log-sum over B of log_jb, at [J - 1]; -inf for an empty row.
        std::vector<double> log_j{};
    };
    std::vector<JbTerms> jb_state_{};
    /// Fill `out` for `sample` from ecoi_f_ (likelihood and, at the current
    /// omega, prior) and return the log of the (J, B)-summed target at the
    /// current mean COI.
    double jb_log_marginal(int sample, JbTerms &out);
    /// Rewrite log_jb and log_j from log_lik_jb under omega_k.
    void jb_apply_prior(JbTerms &terms, float omega_k) const;
    /// Log-sum over the grid under the COI prior with mean `lambda`.
    double jb_log_sum(JbTerms const &terms, float lambda);
    /// The same at an omega other than the one applied, without touching
    /// the grid: what the collapsed omega move proposes against.
    double jb_log_sum_at(JbTerms const &terms, float lambda, float omega_k);
    /// Draw (J, B) from `terms` (whose log-sum is `log_marginal`) and
    /// install it, with its likelihoods and priors, as the state.
    void jb_commit(int sample, JbTerms const &terms, float lambda,
                   double log_marginal);
    /// Recompute every locus of `sample`'s genotyping likelihood at its
    /// current state and take it as accepted.
    void refresh_sample_likelihood(int sample);
    /// Largest B admissible with J inoculations: B <= J, and J + B lineages
    /// must fit under max_coi.
    int max_b(int j) const { return std::min(j, params.max_coi - j); }
    /// log Binom(B | J, omega_k), the prior on a sample's co-transmitting
    /// inoculations.
    double log_b_prior(int j, int bb, float omega_k) const;
    int num_omega_groups() const
    {
        return params.num_populations > 1 ? params.num_populations : 1;
    }
    /// Samples whose B is drawn under omega[group].
    std::vector<int> const &omega_group_members(int group) const;
    /// Sum of log Beta(psi) and the log Beta(omega_k); zero when the
    /// co-transmission model is off.
    void calculate_co_transmission_hyper_prior();
    double co_transmission_hyper_prior_{0.0};
    void initialize_co_transmission();
    /// Fill ecoi_f_ for `sample` from its latent genotypes and population
    /// table; returns the smallest m any locus allows. Without full_rows, a
    /// one-allele locus without founders keeps only its d = 1 factor (the
    /// eff-COI move reads the rest in closed form, through ecoi_geo_u_).
    int eff_coi_locus_factors(int sample, bool full_rows = true);
    /// Fill `out` for `sample` at effective COI `e` from ecoi_f_ and return
    /// the log of the m-summed target at the current mean_coi.
    double eff_coi_log_marginal(int sample, float e, int min_m,
                                EffCoiTerms &out);
    /// Log-sum over m of `terms` under the COI prior with mean `lambda`.
    double eff_coi_log_sum(EffCoiTerms const &terms, float lambda);
    /// Draw m from `terms` (whose log-sum is `log_marginal`) and install it,
    /// with its r and per-locus likelihoods, as the state.
    void eff_coi_commit(int sample, EffCoiTerms const &terms,
                        double log_marginal);
    /// update_mean_coi for one group against the m-summed target, then its
    /// members' m_i redrawn.
    void update_mean_coi_collapsed(int group, int iteration);
    void update_mean_coi_plain(int group, int iteration);
    /// Install m at the sample's lineage base (the atom; 1 for a sample
    /// carrying at most one clone) with r drawn from its prior.
    void eff_coi_commit_mono(int sample);
    /// log density of the proposal for e when leaving the atom at `base`:
    /// e - base log-uniform on (ecoi_jump_floor, max_coi - base).
    double eff_coi_log_jump_density(float e, int base) const;

    CombinationIndicesGenerator allele_index_generator_;

    // Sample indices grouped by current label, indexed [population].
    std::vector<std::vector<int>> samples_by_population_{};
    std::vector<int> all_samples_{};
    // Scratch for update_z: per-population transmission terms and log weights.
    std::vector<std::vector<float>> z_tx_scratch_{};
    std::vector<float> z_obs_scratch_{};
    std::vector<float> z_log_weights_{};

    struct FamilyLawInputScratch
    {
        std::vector<int> founders{};
        std::vector<double> shares{};
        std::vector<double> fresh{};
        std::vector<int> sides{};
        std::vector<int> outcross{};
    };

    struct EcoiScratch
    {
        std::vector<std::vector<double>> f{};
        std::vector<int> generic{};
        std::vector<double> f_by_draws{};
        int min_draw{1};
        std::vector<double> geo_u{};
        std::vector<int> geo_loci{};
        std::vector<double> f_offset{};
        std::vector<int> min_draws{};
        int max_latent{1};
        double loglik_mono{0.0};
        double f_offset_sum{0.0};
        std::vector<double> w{};
        std::vector<double> w_tail{};
        std::vector<double> sum_terms{};
        EffCoiTerms prop{};
    };

    struct CountSampleNutsScratch
    {
        block_nuts::BlockNutsScratch nuts_scratch{};
        CountSampleEvalCache eval_cache{};
        BinarySampleEvalCache binary_eval_cache{};
        std::vector<Observation> obs_row{};
        std::vector<const std::vector<int> *> latent_row{};
        std::vector<double> q{};
        std::vector<Observation> compute_row{};
    };

    struct SiteFieldNutsWorkerScratch
    {
        block_nuts::BlockNutsScratch nuts_scratch{};
        std::vector<double> q{};
        std::vector<double> v_anc{};
        std::vector<double> log_p_anc{};
        std::vector<double> p_anc{};
        std::vector<double> grad_v_anc{};
        std::vector<double> grad_w_anc{};
        std::vector<std::vector<double>> log_tables{};
        std::vector<std::vector<double>> tables{};
        std::vector<std::vector<double>> grad_tables{};
        std::vector<std::vector<double>> grad_x{};
        std::vector<double> g_buf{};
        std::vector<double> gx_buf{};
        std::vector<double> gu_buf{};
        std::vector<double> grad_fresh{};
        std::vector<double> h_vals{};
        std::vector<double> d_log_p{};
        std::vector<double> ones_pg{};
        std::vector<double> log_anc0{};
        std::vector<double> anc_d{};
        std::vector<double> w_raw{};
        std::vector<double> proposal_log{};
        std::vector<float> proposal{};
        std::vector<std::vector<double>> saved_log_tables{};
        std::vector<std::vector<float>> saved_tables{};
    };

    struct WorkerScratch
    {
        TransmissionProcess transmission;
        EgfMarginal egf_marginal;
        UrnFounderLaw urn_law{};
        FamilyLawInputScratch family_inputs{};
        EcoiScratch ecoi{};
        CountSampleNutsScratch count_nuts{};
        FModelNutsScratch freq_nuts{};
        SiteFieldNutsWorkerScratch site_field_nuts{};
        std::vector<Observation> obs_row{};
        std::vector<int> latent_prop{};
        std::vector<int> founder_scratch{};
        std::vector<double> log_p_prop{};
        std::vector<double> log_p_prev{};
        std::vector<float> p_prev{};
        std::vector<LocusMemberTerms> p_member_terms{};
        std::vector<EgfMarginal::PowerSumSalt> p_egf_salt{};
        std::vector<std::vector<float>> z_tx_scratch{};
        std::vector<float> z_obs_scratch{};
        std::vector<float> z_log_weights{};
        long long tx_evals{0};

        WorkerScratch(int max_coi, bool point_mass_shortcut)
            : transmission(max_coi, point_mass_shortcut),
              egf_marginal(max_coi)
        {
        }
    };

    struct WorkerScratchPool
    {
        std::vector<WorkerScratch> slots{};
        WorkerScratchPool() = default;
        WorkerScratchPool(WorkerScratchPool const &) {}
        WorkerScratchPool(WorkerScratchPool &&) = default;
        WorkerScratchPool &operator=(WorkerScratchPool const &)
        {
            slots.clear();
            return *this;
        }
        WorkerScratchPool &operator=(WorkerScratchPool &&) = default;
    };

    struct ZSampleStats
    {
        double sw_gibbs{0.0};
        double sw_mh{0.0};
        long long obs_evals{0};
        int attempts{0};
        int accepts{0};
    };

    // Per-thread non-state worker scratch (cleared on copy, memos cleared in
    // canonicalize()).
    WorkerScratchPool worker_scratch_{};
    // Precomputed ZTPois logs per COI group for thread-safe parallel reads.
    std::vector<Sampler::ZtpoisLogs> coi_prior_logs_{};
    // Deterministic per-sample reduction buffer for parallel update_z passes.
    std::vector<ZSampleStats> z_stats_{};
    // Serial-path reusable scratch containers mirroring WorkerScratch fields.
    EcoiScratch ecoi_scratch_{};
    FamilyLawInputScratch serial_family_inputs_{};
    SiteFieldNutsWorkerScratch serial_sf_nuts_scratch_{};
    CountSampleNutsScratch serial_count_nuts_scratch_{};

    void prepare_coi_prior_logs()
    {
        const std::size_t n_groups = mean_coi.size();
        coi_prior_logs_.resize(n_groups);
        for (std::size_t g = 0; g < n_groups; ++g)
        {
            coi_prior_logs_[g] = sampler.ztpois_logs(mean_coi[g]);
        }
    }

    bool use_parallel_kernels() const noexcept
    {
        return params.within_chain_threads > 1 || params.parallel_kernels;
    }

    std::size_t worker_slot_count() const noexcept
    {
        return pool_.ptr != nullptr ? pool_.ptr->num_threads() : 1;
    }

    void ensure_worker_scratch()
    {
        const std::size_t n = worker_slot_count();
        const bool shortcut =
            !params.allow_relatedness || params.co_transmission;
        while (worker_scratch_.slots.size() < n)
        {
            worker_scratch_.slots.emplace_back(params.max_coi, shortcut);
        }
        for (std::size_t t = 0; t < n; ++t)
        {
            auto &ws = worker_scratch_.slots[t];
            ws.urn_law.drift = urn_law.drift;
            ws.urn_law.parents = urn_law.parents;
            ws.urn_law.mismatch = urn_law.mismatch;
            ws.urn_law.held = false;
            ws.tx_evals = 0;
        }
    }

    void flush_worker_tx_evals() noexcept
    {
        const std::size_t n =
            std::min(worker_slot_count(), worker_scratch_.slots.size());
        for (std::size_t t = 0; t < n; ++t)
        {
            tx_evals_ += worker_scratch_.slots[t].tx_evals;
            worker_scratch_.slots[t].tx_evals = 0;
        }
    }

    template <typename Fn>
    void dispatch_parallel_for(std::size_t n_items, Fn &&fn,
                               std::size_t chunk_size = 1)
    {
        if (pool_.ptr != nullptr && pool_.ptr->num_threads() > 1 && n_items > 1)
        {
            pool_.ptr->parallel_for(n_items, std::forward<Fn>(fn), chunk_size);
        }
        else
        {
            for (std::size_t i = 0; i < n_items; ++i)
            {
                fn(i, 0);
            }
        }
    }

    template <typename Rng>
    static bool mh_reject_rng(Rng &rng, double log_ratio)
    {
        if (std::isnan(log_ratio))
        {
            return true;
        }
        const double log_u = rng.sample_log_mh_acceptance();
        return log_ratio == -std::numeric_limits<double>::infinity() ||
               log_u > log_ratio;
    }

    void write_genotype_term_local(std::size_t idx, float tx, float obs) noexcept
    {
        genotyping_tx_part_new[idx] = tx;
        genotyping_obs_part_new[idx] = obs;
        genotyping_llik_new[idx] = tx + obs;
    }

    void save_genotype_term_local(std::size_t idx) noexcept
    {
        genotyping_tx_part_old[idx] = genotyping_tx_part_new[idx];
        genotyping_obs_part_old[idx] = genotyping_obs_part_new[idx];
        genotyping_llik_old[idx] = genotyping_llik_new[idx];
    }

    void restore_genotype_term_local(std::size_t idx) noexcept
    {
        genotyping_tx_part_new[idx] = genotyping_tx_part_old[idx];
        genotyping_obs_part_new[idx] = genotyping_obs_part_old[idx];
        genotyping_llik_new[idx] = genotyping_llik_old[idx];
    }

    void resync_llik_totals();

    void founders_at_into(int sample, int locus, std::vector<int> &out) const;
    float sample_transmission_with(
        int sample, int locus, std::vector<float> const &table,
        TransmissionProcess &tp, EgfMarginal &egf,
        std::vector<int> &founder_buf, long long &tx_counter,
        std::vector<double> const *log_table = nullptr) const;
    float marginalized_locus_llik_with(int sample, int locus,
                                       std::vector<float> const &table,
                                       LineageLaw const &law,
                                       std::vector<int> const &founders,
                                       EgfMarginal &egf,
                                       long long &tx_counter) const;

    template <typename Rng>
    float sample_latent_proposal_with(Rng &rng, int sample, int locus,
                                      int bound, SampleErrorState const &state,
                                      std::vector<int> &latent,
                                      std::vector<int> &founder_buf) const;
    float latent_proposal_log_density_with(int sample, int locus, int bound,
                                           SampleErrorState const &state,
                                           std::vector<int> const &latent,
                                           std::vector<int> &founder_buf) const;
    float latent_reverse_log_density_with(int sample, int lo_bound,
                                          std::vector<int> &founder_buf) const;

    void fill_family_law_inputs_into(FamilyLawInputScratch &in,
                                     std::vector<float> const &table,
                                     std::vector<int> const &clones, int except,
                                     int locus, bool &partial, bool &crossed,
                                     bool &sided) const;
    void fill_family_law_inputs_double(
        FamilyLawInputScratch &in,
        std::vector<std::vector<double>> const &tables,
        std::vector<int> const &clones, int origin, int locus, bool &partial,
        bool &crossed, bool &sided) const;
    double family_founder_term_with(int family, int locus, UrnFounderLaw &law,
                                    FamilyLawInputScratch &in) const;
    double founder_prior_sum_with(int locus, UrnFounderLaw &law,
                                  FamilyLawInputScratch &in) const;
    double founder_prior_for_pop_with(int locus, int population,
                                      UrnFounderLaw &law,
                                      FamilyLawInputScratch &in);

    // Unified single per-unit kernels (used by both serial Sampler and
    // parallel DetRng paths).
    template <typename Rng, bool Parallel>
    void update_latent_genotypes_sample(int i, Rng &rng,
                                        std::vector<int> &latent_prop,
                                        TransmissionProcess &tp,
                                        EgfMarginal &egf,
                                        std::vector<int> &founder_buf,
                                        long long &tx_counter);

    template <typename Rng, bool Parallel>
    void update_m_sample(int ii, Rng &rng, TransmissionProcess &tp,
                         EgfMarginal &egf, std::vector<int> &founder_buf,
                         long long &tx_counter);

    /// Reversible step-1 birth/death move on (m, latents) -- and jointly
    /// log(kappa) half the time under the count observation model -- using
    /// per-locus drop/add probabilities p_drop(s) / p_add(s') across all loci.
    /// Breaks the 3-way (eCOI, latent, kappa) Gibbs corridor where high-COI,
    /// low-kappa chains otherwise drift slowly or stall.
    template <typename Rng, bool Parallel>
    void update_m_step_sample(int ii, bool move_kappa, Rng &rng,
                              std::vector<Observation> &obs_row,
                              TransmissionProcess &tp, EgfMarginal &egf,
                              std::vector<int> &founder_buf,
                              long long &tx_counter);

    /// Reversible data-anchored independence jump on (m, [b], [r], kappa,
    /// latents) under the count observation model. Jumps directly across the
    /// global (high m, tiny kappa, many unreported latents) basin that step-1
    /// moves cannot exit quickly on multi-locus amplicon panels.
    template <typename Rng, bool Parallel>
    void update_m_reset_sample(int ii, Rng &rng,
                               std::vector<Observation> &obs_row,
                               TransmissionProcess &tp, EgfMarginal &egf,
                               std::vector<int> &founder_buf,
                               long long &tx_counter,
                               Sampler::BetaLogTerms const &r_terms);

    int eff_coi_locus_factors_with(int sample, bool full_rows, EcoiScratch &es,
                                   TransmissionProcess &tp, EgfMarginal &egf,
                                   std::vector<int> &founder_buf) const;
    double eff_coi_log_marginal_with(int sample, float e, int min_m,
                                     EffCoiTerms &out, EcoiScratch &es,
                                     Sampler::BetaLogTerms const &r_prior,
                                     Sampler::ZtpoisLogs const &coi_logs) const;
    double eff_coi_log_sum_with(EffCoiTerms const &terms,
                                Sampler::ZtpoisLogs const &prior,
                                std::vector<double> &sum_terms) const;
    template <typename Rng, bool Parallel>
    void eff_coi_commit_with(int sample, EffCoiTerms const &terms,
                             double log_marginal, Rng &rng,
                             Sampler::BetaLogTerms const &r_prior,
                             Sampler::ZtpoisLogs const &coi_logs);
    template <typename Rng, bool Parallel>
    void eff_coi_commit_mono_with(int sample, Rng &rng, EcoiScratch const &es,
                                  Sampler::BetaLogTerms const &r_prior,
                                  Sampler::ZtpoisLogs const &coi_logs);
    template <typename Rng, bool Parallel>
    void update_eff_coi_sample(int i, int iteration, Rng &rng, EcoiScratch &es,
                               TransmissionProcess &tp, EgfMarginal &egf,
                               std::vector<int> &founder_buf,
                               Sampler::BetaLogTerms const &r_prior,
                               Sampler::ZtpoisLogs const &coi_logs);

    template <typename Rng, bool Parallel>
    void update_eps_pos_sample(int i, int iteration, Rng &rng,
                               std::vector<Observation> &obs_row,
                               TransmissionProcess &tp, EgfMarginal &egf,
                               std::vector<int> &founder_buf,
                               long long &tx_counter,
                               Sampler::BetaLogTerms const &ep_terms);

    template <typename Rng, bool Parallel>
    void update_eps_neg_sample(int i, int iteration, Rng &rng,
                               std::vector<Observation> &obs_row,
                               TransmissionProcess &tp, EgfMarginal &egf,
                               std::vector<int> &founder_buf,
                               long long &tx_counter,
                               Sampler::BetaLogTerms const &en_terms);

    template <typename Rng, bool Parallel>
    void update_kappa_sample(int i, int iteration, Rng &rng,
                             std::vector<Observation> &obs_row,
                             TransmissionProcess &tp, EgfMarginal &egf,
                             std::vector<int> &founder_buf,
                             long long &tx_counter);

    template <typename Rng, bool Parallel>
    void update_biomass_sample(int i, int iteration, Rng &rng,
                               std::vector<Observation> &obs_row,
                               TransmissionProcess &tp, EgfMarginal &egf,
                               std::vector<int> &founder_buf,
                               long long &tx_counter);

    template <typename Rng, bool Parallel>
    void update_within_host_count_nuts_sample(
        int i, int iteration, Rng &rng, CountSampleNutsScratch &sc,
        Sampler::BetaLogTerms const &ep_terms,
        Sampler::BetaLogTerms const &en_terms);
    void prepare_count_eval_cache_into(int sample,
                                       CountSampleNutsScratch &sc) const;
    double count_sample_potential_and_grad_with(int sample, const double *q,
                                                double *grad_u,
                                                CountSampleNutsScratch &sc) const;
    int within_host_nuts_dim() const noexcept;
    double compute_biomass_capture_llik(int sample, double biomass,
                                        bool want_grad,
                                        double &d_biomass) const noexcept;
    float eps_pos_log_prior_val(int sample, float ep,
                                const Sampler::BetaLogTerms *ep_terms = nullptr);

    template <typename Rng, bool Parallel>
    void update_samples_unit(int ii, Rng &rng,
                             std::vector<Observation> &obs_row,
                             TransmissionProcess &tp, EgfMarginal &egf,
                             std::vector<int> &founder_buf,
                             long long &tx_counter,
                             Sampler::BetaLogTerms const &ep_terms,
                             Sampler::BetaLogTerms const &en_terms,
                             Sampler::BetaLogTerms const &r_terms);

    template <bool Parallel>
    double label_log_prior_mode(int i, int k);
    template <bool Parallel>
    void commit_label_prior_mode(int i);
    template <bool Parallel>
    double label_mh_log_ratio_with(int i, int k_new,
                                   std::vector<float> &tx_row,
                                   std::vector<float> &obs_row,
                                   TransmissionProcess &tp, EgfMarginal &egf,
                                   std::vector<int> &founder_buf,
                                   long long &tx_counter,
                                   long long &obs_counter);
    template <typename Rng, bool Parallel>
    void update_z_mh_sample(int i, Rng &rng, std::vector<float> &tx_row,
                            std::vector<float> &obs_row,
                            TransmissionProcess &tp, EgfMarginal &egf,
                            std::vector<int> &founder_buf,
                            long long &tx_counter, ZSampleStats &stats);
    template <typename Rng, bool Parallel>
    void update_z_gibbs_sample(int i, Rng &rng,
                               std::vector<std::vector<float>> &tx_scratch,
                               std::vector<float> &obs_scratch,
                               std::vector<float> &log_weights,
                               TransmissionProcess &tp, EgfMarginal &egf,
                               std::vector<int> &founder_buf,
                               long long &tx_counter, ZSampleStats &stats);

    void prepare_member_terms_with(
        int pop, int locus, std::vector<LocusMemberTerms> &member_terms,
        std::vector<EgfMarginal::PowerSumSalt> &egf_salt,
        TransmissionProcess &tp, EgfMarginal &egf) const;
    void refresh_member_terms_with(
        int pop, int locus, int allele,
        std::vector<LocusMemberTerms> &member_terms,
        std::vector<EgfMarginal::PowerSumSalt> &egf_salt,
        TransmissionProcess &tp, EgfMarginal &egf) const;
    double score_member_terms_with(
        int pop, int locus, int allele, std::vector<float> const &prev_p,
        std::vector<LocusMemberTerms> &member_terms,
        std::vector<EgfMarginal::PowerSumSalt> &egf_salt,
        TransmissionProcess &tp, EgfMarginal &egf,
        std::vector<int> &founder_buf, long long &tx_counter) const;
    template <bool Parallel>
    void write_member_terms_with(int pop, int locus,
                                 std::vector<LocusMemberTerms> const &member_terms);
    template <typename Rng, bool Parallel>
    void update_p_locus(int pop, int j, int iteration, Rng &rng,
                        std::vector<double> &log_p_prop,
                        std::vector<double> &log_p_prev,
                        std::vector<float> &p_prev,
                        std::vector<LocusMemberTerms> &member_terms,
                        std::vector<EgfMarginal::PowerSumSalt> &egf_salt,
                        TransmissionProcess &tp, EgfMarginal &egf,
                        UrnFounderLaw &law, FamilyLawInputScratch &fi,
                        std::vector<int> &founder_buf, long long &tx_counter);

    template <typename Rng, bool Parallel>
    void update_p_anc_locus(int j, int iteration, Rng &rng,
                            std::vector<double> &log_anc_prop,
                            std::vector<double> &log_anc_prev);

    // Site-field unified per-locus kernels (src/site_field.cpp).
    template <typename Rng, bool Parallel>
    void site_field_site_locus(int d, int l, int iteration, Rng &rng,
                               std::vector<double> &log_p_prev,
                               std::vector<float> &p_prev,
                               std::vector<LocusMemberTerms> &member_terms,
                               std::vector<EgfMarginal::PowerSumSalt> &egf_salt,
                               TransmissionProcess &tp, EgfMarginal &egf,
                               UrnFounderLaw &law, FamilyLawInputScratch &fi,
                               std::vector<int> &founder_buf,
                               long long &tx_counter, double &field_prior_delta);
    template <typename Rng, bool Parallel>
    void site_field_pcn_locus(
        int l, int iteration, Rng &rng,
        std::vector<std::vector<double>> &saved_log_tables,
        std::vector<std::vector<float>> &saved_tables,
        std::vector<double> &z_buf, TransmissionProcess &tp, EgfMarginal &egf,
        UrnFounderLaw &law, FamilyLawInputScratch &fi,
        std::vector<int> &founder_buf, long long &tx_counter,
        double &field_prior_delta);
    template <typename Rng, bool Parallel>
    void site_field_ancestor_locus(
        int l, int iteration, bool hold_tables, Rng &rng,
        std::vector<double> &proposal_log,
        std::vector<std::vector<double>> &saved_log_tables,
        std::vector<std::vector<float>> &saved_tables, TransmissionProcess &tp,
        EgfMarginal &egf, UrnFounderLaw &law, FamilyLawInputScratch &fi,
        std::vector<int> &founder_buf, long long &tx_counter,
        double &field_prior_delta);
    double site_field_locus_llik_and_grad_with(
        int locus, std::vector<std::vector<double>> const &tables,
        std::vector<std::vector<double>> &grad_tables, TransmissionProcess &tp,
        UrnFounderLaw &law, FamilyLawInputScratch &fi,
        std::vector<double> &grad_fresh, std::vector<int> &founder_buf,
        long long &tx_counter) const;
    double site_field_anc_held_potential_with(
        int locus, std::vector<double> const &ones_pg,
        std::vector<double> const &log_anc0, const double *w, double *grad_u,
        SiteFieldNutsWorkerScratch &sc) const;
    template <typename Rng, bool Parallel>
    void site_field_nuts_anc_held_locus(int l, int iteration, double cond_scale,
                                        double inv_cond_scale, Rng &rng,
                                        SiteFieldNutsWorkerScratch &sc,
                                        double &field_prior_delta);

    // F-model NUTS unified per-locus kernels (src/f_model_nuts.cpp).
    double eval_pop_summary_samples_with(
        int locus, FModelNutsScratch::PopLocusSummary const &summary,
        std::vector<double> const &log_table, std::vector<double> const &table,
        std::vector<double> &grad_table, std::vector<double> &d_log_table,
        bool count_tx, TransmissionProcess &tp, std::vector<int> &founder_tmp,
        long long &tx_counter) const;
    double eval_family_founder_grad_with(
        int fam, int locus, std::vector<std::vector<double>> const &tables,
        std::vector<std::vector<double>> &grad_tables, int restrict_pop,
        UrnFounderLaw &law, FamilyLawInputScratch &fi,
        std::vector<double> &grad_fresh, std::vector<double> &dummy_grad) const;
    double freq_nuts_p_potential_with(
        int pop, int locus, const double *w, double *grad_u, bool count_tx,
        FModelNutsScratch &sc, TransmissionProcess &tp, UrnFounderLaw &law,
        FamilyLawInputScratch &fi, long long &tx_counter) const;
    double freq_nuts_joint_locus_potential_with(
        int locus, const double *q, double *grad_u, bool count_tx,
        FModelNutsScratch &sc, std::vector<int> const &locus_families,
        TransmissionProcess &tp, UrnFounderLaw &law, FamilyLawInputScratch &fi,
        long long &tx_counter) const;
    double freq_nuts_p_anc_potential_with(
        int locus, const double *w_anc, double *grad_u, bool include_empty,
        FModelNutsScratch &sc) const;
    template <typename Rng, bool Parallel>
    void update_joint_locus_nuts_unit(int l, int iteration, Rng &rng,
                                      FModelNutsScratch &sc,
                                      std::vector<int> const &locus_families,
                                      TransmissionProcess &tp,
                                      EgfMarginal &egf, UrnFounderLaw &law,
                                      FamilyLawInputScratch &fi,
                                      std::vector<int> &founder_buf,
                                      long long &tx_counter);
    template <typename Rng, bool Parallel>
    void update_p_nuts_unit(int pop, int l, int iteration, Rng &rng,
                            FModelNutsScratch &sc, TransmissionProcess &tp,
                            EgfMarginal &egf, UrnFounderLaw &law,
                            FamilyLawInputScratch &fi,
                            std::vector<int> &founder_buf,
                            long long &tx_counter);
    template <typename Rng, bool Parallel>
    bool update_p_anc_nuts_unit(int l, int iteration, Rng &rng,
                                FModelNutsScratch &sc);

    // Scratch for read-count within-host dense-mass NUTS
    // (src/within_host_nuts.cpp, non-state, never serialized).
    // count_eval_cache_ summarizes one sample's non-missing observations and
    // current latent_genotypes_new[l][sample] via prepare_count_eval_cache();
    // it is valid only across that sample's single NUTS transition.
    block_nuts::BlockNutsScratch within_host_nuts_scratch_{};
    CountSampleEvalCache count_eval_cache_{};
    std::vector<Observation> count_obs_row_{};
    std::vector<const std::vector<int> *> count_latent_row_{};
    std::vector<double> nuts_q_{};
    // Probe-only flag (never set in production run_mcmc) to verify that the
    // Geweke check detects a missing logit Jacobian on eps_neg.
    bool probe_drop_eps_neg_jacobian_{false};

    void initialize_within_host_nuts();
    void prepare_count_eval_cache(int sample);
    double count_sample_potential_and_grad(int sample, const double *q,
                                           double *grad_u);

    void initialize_latent_genotypes();
    void initialize_p();
    void initialize_populations();
    void initialize_m();
    void initialize_eps_neg();
    void initialize_eps_pos();
    void initialize_kappa();
    void initialize_r();
    void initialize_likelihood();

    float calc_transmission_process(
        std::vector<int> const &allele_index_vec,
        std::vector<float> const &allele_frequencies, LineageLaw const &law);
    /// As above, with the founders the sample carries at the locus and the
    /// founder mismatch rate.
    float calc_transmission_process(
        std::vector<int> const &allele_index_vec,
        std::vector<float> const &allele_frequencies, LineageLaw const &law,
        std::vector<int> const &founders);
    /// Sample i's transmission term at a locus, its latent genotype drawn
    /// from `table` (its population's, or one the label moves try) with
    /// the founders of the clones it carries, which do not depend on the
    /// table.
    float sample_transmission(
        int sample, int locus, std::vector<float> const &table,
        std::vector<double> const *log_table = nullptr);
    /// Per-allele false-positive and false-negative rates for sample at locus.
    void binary_per_allele_rates(int sample, int locus, double &q_pos,
                                 double &q_neg) const;
    /// Marginalized log-likelihood P(y_{sample,locus} | law, founders, table,
    /// q_pos, q_neg) via EgfMarginal.
    float marginalized_locus_llik(int sample, int locus,
                                  std::vector<float> const &table,
                                  LineageLaw const &law,
                                  std::vector<int> const &founders);

    std::vector<float> calc_obs_genotype_lliks(
        std::vector<int> const &obs_genotype,
        std::vector<std::vector<int>> const &true_genotypes, float epsilon_neg,
        float epsilon_pos, int num_genotypes);

    float calculate_llik(int num_samples);
    /// Draws the MH uniform; true when log_ratio is NaN or below it.
    bool mh_reject(double log_ratio);
    double calc_new_likelihood();
    double calc_new_prior();

    void calculate_genotype_likelihood(int sample_idx, int locux_idx);
    void calculate_eps_neg_likelihood(int sample_idx);
    void calculate_eps_pos_likelihood(int sample_idx);
    void calculate_kappa_likelihood(int sample_idx);
    void calculate_biomass_likelihood(int sample_idx);
    void calculate_biomass_capture_likelihood(int sample_idx);
    void calculate_coi_likelihood(int sample_idx);
    void calculate_relatedness_likelihood(int sample_idx);
    void calculate_mean_coi_likelihood(int group);
    /// sum_i log pi[z_i] + log Dirichlet(pi | concentration). Zero when
    /// there is a single population.
    void calculate_population_prior();
    /// Rebuild samples_by_population_ from z.
    void index_samples_by_population();
    /// SALT updates of one population's allele-frequency tables, touching
    /// only the samples currently labelled with that population.
    void update_p_for_population(int pop, int iteration);

    /// log Dirichlet(log_p[pop][locus] | offset + theta_pop * p_anc[locus])
    /// into p_prior_new. No-op without the F-model.
    void calculate_p_prior(int pop, int locus);
    /// Sum of the Dirichlet and drift prior terms; zero without the F-model.
    double calc_f_model_prior();
    void calculate_drift_prior(int pop);
    /// Exact Gibbs draw of an empty population's drift and tables from the
    /// F-model prior.
    void draw_empty_population_from_prior(int pop);
    void save_p_prior(int pop, int locus);
    void restore_p_prior(int pop, int locus);
    /// Empirical allele frequencies at `locus` over `samples`, with a
    /// pseudocount of one per allele.
    std::vector<float> empirical_allele_frequencies(
        int locus, std::vector<int> const &samples) const;

    // Split-merge move helpers. Tables here are [locus][allele].
    using Tables = std::vector<std::vector<float>>;
    using LogTables = std::vector<std::vector<double>>;
    /// Effective allele counts over `samples`: each sample spreads its
    /// effective COI over the alleles of its current latent genotype at each
    /// locus, missing loci skipped, and each shared clone they carry adds
    /// its founders once.
    Tables effective_allele_counts(std::vector<int> const &samples) const;
    /// One sample's term, less the strains of the shared clones it carries.
    void add_effective_alleles(Tables &counts, int sample) const;
    /// One count per locus at each of `clones`' founders.
    void add_founder_alleles(Tables &counts, std::vector<int> const &clones) const;
    /// Dirichlet shape for split-merge table proposals, max(offset + theta p_anc + counts, 0.5).
    LogTables table_proposal_shape(Tables const &counts, float theta) const;
    LogTables sample_log_tables(LogTables const &shape);
    double log_tables_density(LogTables const &log_tables,
                              LogTables const &shape) const;
    /// Transmission log-likelihood of `sample` under `tables`, given its
    /// current latent genotypes, COI and relatedness. Missing loci skipped.
    float transmission_llik(int sample, Tables const &tables);
    /// What split-merge allocates: a clone group, or a sample carrying no
    /// clone, since a clone's carriers share its population. Without clone
    /// sharing every sample is its own unit and unit ids are sample ids.
    struct AllocationUnits
    {
        std::vector<std::vector<int>> samples;  // [unit]
        std::vector<std::vector<int>> clones;   // [unit], empty for a sample
        std::vector<int> of;                    // [sample] -> unit
    };
    AllocationUnits allocation_units() const;
    /// The units with a member in `members`, in the order their first
    /// member appears there, less `skip_a` and `skip_b`.
    static std::vector<int> units_among(AllocationUnits const &units,
                                        std::vector<int> const &members,
                                        int skip_a, int skip_b);
    /// A unit's samples' tempered transmission terms under `tables` (scaled
    /// by `temp`), and its clones' founders as draws from them (with
    /// families, each family's founders with its family founders summed out).
    float unit_tempered_transmission_llik(AllocationUnits const &units, int unit,
                                          Tables const &tables);
    float unit_founder_log_prior(AllocationUnits const &units, int unit,
                                 Tables const &tables);
    /// Sequential allocation of the units `others` between k and k2,
    /// seeded with one anchor unit each. With `sample` the labels are drawn
    /// and written to `labels`; otherwise `labels` is read and the
    /// log-probability of that allocation is returned. `labels` is parallel
    /// to `others`.
    float sequential_allocation(int k, int k2, float theta_k, float theta_k2,
                                AllocationUnits const &units, int anchor_k,
                                int anchor_k2, std::vector<int> const &others,
                                std::vector<int> &labels, bool sample);
    void propose_split(int i, int j);
    void propose_merge(int i, int j);
    struct CloneState;
    /// Applies a proposed (labels, tables, drift, weights) block for
    /// populations k and k2, decides by MH with `log_q_ratio` = log q(reverse)
    /// - log q(forward), and restores the state on rejection. Returns
    /// acceptance. With `clones_before`, the proposal changed the affected
    /// samples' clones too: their slot terms and the clone hyperprior are
    /// rescored, and on rejection the clones are restored to it.
    bool accept_split_merge(int k, int k2, std::vector<int> const &affected,
                            std::vector<int> const &new_labels,
                            LogTables log_p_k_new, LogTables log_p_k2_new,
                            float drift_k2_new,
                            std::vector<float> const &params_k2_new,
                            std::vector<double> log_pi_new, double log_q_ratio,
                            CloneState *clones_before = nullptr);
    /// Beta shape of a population's co-transmission fraction given its
    /// members' (J, B); the prior's with no members.
    std::pair<float, float> omega_shape(std::vector<int> const &members) const;
    float log_omega_density(float x, std::pair<float, float> const &shape);
    double log_pi_proposal_density(std::vector<double> const &log_pi_value,
                                   std::vector<int> const &counts) const;
    std::vector<int> population_counts() const;
    std::vector<double> pi_proposal_shape(std::vector<int> const &counts) const;
    /// Compute the exact F-model Dirichlet log prior at (pop, locus) from log_p
    /// and log_p_anc (thread-safe, const).
    double f_model_p_log_prior(int pop, int locus) const;
    /// Draw a normalized log-simplex from the F-model prior at (theta, locus).
    void sample_f_model_log_p_locus(double theta, int locus,
                                    std::vector<double> &log_out,
                                    Sampler &rng) const;
    void sample_f_model_log_p_locus(double theta, int locus,
                                    std::vector<double> &log_out);
    float drift_to_theta(float drift_value) const
    {
        return (1.0f - drift_value) / drift_value;
    }

    void save_genotype_likelihood(int sample_idx, int locus_idx);
    void save_eps_neg_likelihood(int sample_idx);
    void save_eps_pos_likelihood(int sample_idx);
    void save_kappa_likelihood(int sample_idx);
    void save_biomass_likelihood(int sample_idx);
    void save_biomass_capture_likelihood(int sample_idx);
    void save_coi_likelihood(int sample_idx);
    void save_relatedness_likelihood(int sample_idx);
    void save_mean_coi_likelihood(int group);

    void restore_genotype_likelihood(int sample_idx, int locus_idx);
    void restore_eps_neg_likelihood(int sample_idx);
    void restore_eps_pos_likelihood(int sample_idx);
    void restore_kappa_likelihood(int sample_idx);
    void restore_biomass_likelihood(int sample_idx);
    void restore_biomass_capture_likelihood(int sample_idx);
    void restore_coi_likelihood(int sample_idx);
    void restore_relatedness_likelihood(int sample_idx);
    void restore_mean_coi_likelihood(int group);

    const std::vector<float> &frequency_table(int sample, int locus) const
    {
        return p[params.num_populations > 1 ? z[sample] : 0][locus];
    }

    const std::vector<double> &log_frequency_table(int sample, int locus) const
    {
        return log_p[params.num_populations > 1 ? z[sample] : 0][locus];
    }

    // Sync derived linear float views (p, p_anc, pi) from canonical double log
    // state (log_p, log_p_anc, log_pi).
    void sync_p_locus_from_log_p(int pop, int locus)
    {
        auto const &src = log_p[pop][locus];
        auto &dst = p[pop][locus];
        dst.resize(src.size());
        for (std::size_t a = 0; a < src.size(); ++a)
        {
            dst[a] = static_cast<float>(std::exp(src[a]));
        }
    }
    void sync_p_pop_from_log_p(int pop)
    {
        p[pop].resize(log_p[pop].size());
        for (std::size_t l = 0; l < log_p[pop].size(); ++l)
        {
            sync_p_locus_from_log_p(pop, static_cast<int>(l));
        }
    }
    void sync_p_from_log_p()
    {
        p.resize(log_p.size());
        for (std::size_t pop = 0; pop < log_p.size(); ++pop)
        {
            sync_p_pop_from_log_p(static_cast<int>(pop));
        }
    }
    void sync_p_anc_locus_from_log_p_anc(int locus)
    {
        auto const &src = log_p_anc[locus];
        auto &dst = p_anc[locus];
        dst.resize(src.size());
        for (std::size_t a = 0; a < src.size(); ++a)
        {
            dst[a] = static_cast<float>(std::exp(src[a]));
        }
    }
    void sync_p_anc_from_log_p_anc()
    {
        p_anc.resize(log_p_anc.size());
        for (std::size_t l = 0; l < log_p_anc.size(); ++l)
        {
            sync_p_anc_locus_from_log_p_anc(static_cast<int>(l));
        }
    }
    void sync_pi_from_log_pi()
    {
        pi.resize(log_pi.size());
        for (std::size_t k = 0; k < log_pi.size(); ++k)
        {
            pi[k] = static_cast<float>(std::exp(log_pi[k]));
        }
    }
    void sync_linear_from_log()
    {
        sync_p_from_log_p();
        sync_p_anc_from_log_p_anc();
        sync_pi_from_log_pi();
    }

    // The site field (ADR-0017, step 4), in site_field.cpp: with known
    // sites and params.site_field, a Gaussian-process prior across the
    // sites on their tables, in place of the F-model. log_p[site] and p[site]
    // are derived from site_field_.g and log_p_anc.
    void initialize_site_field();
    /// Rebuild the kernel, the cached terms and the tables from the state.
    void refresh_site_field();
    void update_site_field(int iteration);
    /// Site `site`'s table at `locus` into `log_out` and `out`; false only on
    /// non-finite arithmetic.
    bool site_field_table(int site, int locus, std::vector<double> &log_out,
                          std::vector<float> &out) const;
    /// Every site's table at `locus` into log_p and p; false only on non-finite.
    bool site_field_locus_tables(int locus);
    void site_field_sites(int iteration);
    void site_field_pcn(int iteration);
    void site_field_hyper(int iteration, int which, bool transported);
    void site_field_ancestor(int iteration, bool hold_tables);
    void update_site_field_nuts(int iteration);
    void site_field_nuts_joint(int iteration);
    void site_field_nuts_anc_held(int iteration);
    void site_field_nuts_hyper_centered(int iteration);
    double site_field_locus_llik_and_grad(
        int locus, std::vector<std::vector<double>> const &tables,
        std::vector<std::vector<double>> &grad_tables);
    double site_field_joint_potential(const double *q, double *grad_u);
    double site_field_anc_held_potential(int locus,
                                         std::vector<double> const &ones_pg,
                                         std::vector<double> const &log_anc0,
                                         const double *w, double *grad_u);
    double site_field_hyper_centered_potential(std::vector<double> const &sg,
                                               int total_alleles,
                                               const double *z,
                                               double *grad_u) const;
    SiteField site_field_{};
    // The field's log prior with its hyperparameters'. Zero unless
    // params.site_field.
    double site_field_prior_{0.0};

    // Helmert-ILR & F-model NUTS (src/f_model_nuts.cpp), active when
    // params.freq_use_nuts is true.
    void initialize_freq_nuts();
    bool freq_nuts_uses_joint_locus(int locus) const;
    bool pop_is_empty_for_f_model(int pop) const;
    void build_pop_locus_summary(int pop, int locus,
                                 FModelNutsScratch::PopLocusSummary &out,
                                 bool collect_families) const;
    void collect_locus_families(std::vector<int> &out) const;
    double eval_pop_summary_samples(
        int locus, FModelNutsScratch::PopLocusSummary const &summary,
        std::vector<double> const &log_table, std::vector<double> const &table,
        std::vector<double> &grad_table, std::vector<double> &d_log_table,
        bool count_tx);
    double eval_family_founder_grad(
        int fam, int locus, std::vector<std::vector<double>> const &tables,
        std::vector<std::vector<double>> &grad_tables, int restrict_pop);
    double freq_nuts_p_potential(int pop, int locus, const double *w,
                                 double *grad_u, bool count_tx);
    double freq_nuts_joint_locus_potential(int locus, const double *q,
                                           double *grad_u, bool count_tx);
    double freq_nuts_p_anc_potential(int locus, const double *w_anc,
                                     double *grad_u, bool include_empty);
    double freq_nuts_drift_centered_potential(const double *q, double *grad_u,
                                              bool include_hyper);
    double freq_nuts_drift_nc_potential(const double *q, double *grad_u,
                                        bool include_hyper, bool count_tx);
    double freq_nuts_drift_hyper_potential(const double *z, double *grad_u);
    void update_p_nuts(int iteration);
    void update_p_anc_nuts(int iteration);
    void update_drift_nuts(int iteration);
    void update_drift_hyper_nuts(int iteration);
    FModelNutsState freq_nuts_{};
    FModelNutsScratch freq_nuts_scratch_{};

    // Shared clones (ADR-0014), in clone_sharing.cpp. Everything here is
    // empty or zero unless params.clone_sharing, and nothing draws from the
    // sampler then.
   public:
    // Named sentinels for per-clone and per-family metadata.
    static constexpr int no_family = -1;
    static constexpr int no_population = -1;
    static constexpr int full_member_descent = 0;
    static constexpr int no_outcross = 0;
    static constexpr int empty_slot_choice = -1;
    static constexpr int new_family_option = -1;
    static constexpr int no_block_option = -1;

    /// Which of a related group's two parents a clone takes its parents'
    /// alleles from: Any (*) chooses afresh at each locus; Parent1 and
    /// Parent2 hold that parent at every locus.
    enum class ParentSide : int
    {
        Any = 0,
        Parent1 = 1,
        Parent2 = 2,
    };
    static constexpr int num_parent_sides = 3;
    static constexpr int side_index(ParentSide side)
    {
        return static_cast<int>(side);
    }
    static constexpr ParentSide parent_side(int side)
    {
        return static_cast<ParentSide>(side);
    }

    /// Scalar metadata for one clone id (indexed identically to
    /// clone_founders): keeps carriers, population/origin, related-group
    /// membership, descent level, outcross block, parent side and outsider
    /// origin in lockstep across allocation, save and restore.
    struct CloneMeta
    {
        int carriers{0};
        int population{no_population};
        int family{no_family};
        int descent{full_member_descent};
        int outcross{no_outcross};
        ParentSide side{ParentSide::Any};
        int outsider{no_population};

        bool is_live() const { return carriers > 0; }
        bool is_shared() const { return carriers > 1; }
        bool is_partial() const { return descent != full_member_descent; }
        bool in_outcross() const { return outcross != no_outcross; }
        bool has_side() const { return side != ParentSide::Any; }
    };

    /// Scalar metadata for one related group (family) id: keeps member count,
    /// population/origin and parent likeness in lockstep.
    struct FamilyMeta
    {
        int clones{0};
        int population{no_population};
        // Placeholder; every live family initializes likeness from the prior.
        double likeness{0.5};

        bool is_live() const { return clones > 0; }
    };

    /// Whether a clone id has at least one carrier.
    bool clone_is_live(int clone) const { return clones_[clone].is_live(); }
    /// Whether a clone has two or more carriers.
    bool clone_is_shared(int clone) const { return clones_[clone].is_shared(); }
    /// Whether a clone is in the family process once families have started
    /// (in_family): any clone with a carrier, so that a related group can
    /// hold relatives that share no clone (ADR-0016).
    bool clone_joins_families(int clone) const { return clones_[clone].is_live(); }
    /// Whether a clone is a partial member (descent shares active and level > 0).
    bool clone_is_partial(int clone) const
    {
        return descent_active() and clones_[clone].is_partial();
    }
    /// Whether a clone belongs to an outcross block of two or more.
    bool clone_in_outcross(int clone) const
    {
        return outcross_active() and clones_[clone].in_outcross();
    }
    /// Whether a clone is pinned to parent 1 or parent 2 (not side *).
    bool clone_has_side(int clone) const
    {
        return sides_active() and clones_[clone].has_side();
    }
    /// Whether clone c is in a family: in the family process
    /// (clone_joins_families), with families active.
    bool in_family(int clone) const
    {
        return params.clone_families and clones_[clone].family != no_family;
    }

   private:
    void initialize_clones();
    /// The fewest lineages a sample has at a locus under the relatedness
    /// model: one, or one per shared clone it carries, each clone's strain
    /// being a lineage of its own (ADR-0014, amended 2026-11-29). COI at
    /// it is the eff-COI move's atom, where e equals it and relatedness
    /// leaves the likelihood.
    int lineage_base(int sample) const
    {
        return std::max(1, carried_count(sample));
    }
    /// Number of shared clones sample i carries; 0 without clone sharing.
    int carried_count(int sample) const
    {
        return params.clone_sharing
                   ? static_cast<int>(carried_clones[sample].size())
                   : 0;
    }
    /// log of the slot term of sample i's prior were its COI `coi`:
    /// n! / (n - f)! rho^f (1 - rho)^(n - f) for its f carried clones in
    /// n = min(coi, max_shared_clones) slots, -inf when f > n. The falling
    /// factorial counts the slots the carried clones could sit in, since
    /// the clones a sample carries are kept without slot positions.
    double clone_slot_log_prior(int coi, int carried) const;
    /// The founder alleles sample i carries at a locus, in founder_scratch_;
    /// none for a sample carrying no shared clones, and so none without
    /// clone sharing, where the founder-aware calls are exactly the plain
    /// ones.
    std::vector<int> const &founders_at(int sample, int locus);
    std::vector<int> founder_scratch_{};
    /// Transmission log likelihood of sample i at a locus, its latent
    /// genotype taken from the founders in `founders` (no founders: the
    /// founder-free term).
    float founder_transmission(int sample, int locus,
                               std::vector<int> const &founders);
    /// Sample i's transmission term at a locus with each allele added to
    /// the founders it carries apart from clone `except` (or -1), into
    /// `row` [allele], and without an added one into `base`. Zeros at a
    /// missing locus, which tells the founders nothing.
    void founder_row(int sample, int locus, int except,
                     std::vector<double> &row, double &base);
    std::vector<int> founder_plus_{};
    /// founder_row at every locus into clone_with_[locus] and
    /// clone_base_[locus]. They read the sample's latent genotypes, its
    /// other carried clones' founders and the founder mismatch rate, and are
    /// current only within one slot's Gibbs step.
    void founder_tables(int sample, int except);
    std::vector<std::vector<double>> clone_with_{};
    std::vector<double> clone_base_{};
    /// Rescore every term that reads sample i's carried clones and take it
    /// as accepted.
    void commit_clone_sample(int sample);
    /// A free clone id in `population`, with founders drawn at each locus
    /// from log p + temp * clone_with_ (clone_with_ filled for the sample).
    int new_clone_from_tables(int population);
    void calculate_clone_slot_prior(int sample);
    void save_clone_slot_prior(int sample);
    void restore_clone_slot_prior(int sample);
    /// sum over clones of log p[locus][founder] into founder_prior_new.
    void calculate_founder_prior(int locus);
    /// That sum, before it is rounded into founder_prior_new.
    double founder_prior_sum(int locus);
    /// The founder prior's terms at a locus: a family's
    /// (family_locus_log_mass of its members, collected) and a clone's in
    /// no family (log p of its founder), each under its population's table.
    double family_founder_term(int family, int locus);
    double lone_founder_term(int clone, int locus) const;
    /// For a move that changes one population's table at a time: index the
    /// founder prior's terms at a locus (index_all_founder_terms: every
    /// locus) into founder_terms_ before the move's proposals there, and
    /// again after any change to a table outside them;
    /// calculate_founder_prior(locus, population)
    /// then rescores only the terms of that population, under its proposed
    /// table, and sums every term as calculate_founder_prior does, giving
    /// the same total; keep_founder_terms keeps them when the proposal is
    /// accepted (a rejected one restores founder_prior_new alone).
    void index_founder_terms(int locus);
    void index_all_founder_terms();
    void calculate_founder_prior(int locus, int population);
    void keep_founder_terms(int locus);
    void save_founder_prior(int locus);
    void restore_founder_prior(int locus);
    /// The partition of filled slots under the Chinese restaurant process
    /// (Ewens), plus the Beta priors on rho and eta and the Gamma prior on
    /// gamma, from the carrier counts.
    void calculate_clone_hyper_prior();
    /// With families, the partition's prior (family_partition_log_prior)
    /// and the priors on F and xi, from families_.
    double family_hyper_log_prior() const;
    /// The group concentration at n clones in the family process,
    /// delta(n) = (n - 1)(1 - xi) / xi: a clone joins another's family with
    /// probability xi whatever n (ADR-0015, the family joining rate).
    double family_concentration_at(int n, double xi) const
    {
        return (n - 1) * (1.0 - xi) / xi;
    }
    /// The log Ewens probability of a partition of n clones into
    /// `families` families at delta(n), less the sum over families of
    /// log Gamma(size), which the callers add or difference out. 0 for
    /// n <= 1, which has one partition. Every move that scores families
    /// goes through this, since delta changes with n.
    double family_partition_log_prior(int n, int families, double xi) const;
    /// Filled slots (carriers summed over clones) and shared clones with a
    /// carrier, from clones_: the counts the Ewens term and the
    /// clone concentration update read.
    struct FilledSlots
    {
        int filled{0};
        int clones{0};
    };
    FilledSlots count_filled_slots() const;
    /// Recount clones_[c].carriers from carried_clones.
    void count_clone_carriers();
    /// Start from the clones and families given in params.initial_clones
    /// and initial_families: one clone per clone label (or per sample with
    /// a family label alone), each founder at the allele of the carriers'
    /// latent genotypes most frequent in the clone's table, and families as
    /// labelled. Draws nothing.
    void start_given_clones();
    /// Set clones_[c].population from the carriers' labels (no_population for a free id).
    void index_clone_populations();
    using CloneGroup = ::CloneGroup;
    std::vector<CloneGroup> find_clone_groups() const;
    void group_locus_classes(CloneGroup const &group, int locus,
                             GroupLocusClasses &out) const;
    /// Each of the group's carriers' clones as positions in the group's
    /// clones, into `held`.
    void held_positions(CloneGroup const &group,
                        std::vector<std::vector<int>> &held) const;
    /// log weight of every joint founder class of the group's clones at a
    /// locus under population k: the founders' table mass and the carriers'
    /// tempered transmission terms (`held` from held_positions). Returns
    /// their log sum.
    double group_locus_log_weights(CloneGroup const &group,
                                   std::vector<std::vector<int>> const &held, int locus,
                                   int k, GroupLocusClasses const &classes,
                                   std::vector<double> &out);
    // Scratch for the group-label move, kept between groups: a group's
    // classes per locus, its carriers' clones, its class weights per
    // population and locus, a locus's class masses and a joint class's
    // digits; the alleles a clone's carriers show; and the group's founders
    // before the move.
    std::vector<GroupLocusClasses> group_classes_{};
    std::vector<std::vector<int>> group_held_{};
    std::vector<std::vector<std::vector<double>>> group_log_weights_{};
    std::vector<std::vector<double>> group_log_mass_{};
    std::vector<int> group_digit_{};
    mutable std::vector<char> group_seen_{};
    std::vector<std::vector<int>> group_founders_before_{};
    /// Each carrier's transmission term at a locus under `table`, for every
    /// class of the clones it holds (`held`, positions in the classes):
    /// carrier_tx_[s][key], key the mixed-radix number of those clones'
    /// classes in the order held, empty where the locus is missing. A
    /// carrier's term reads only its own clones' founders, so the joint
    /// classes of a group look these up instead of scoring each carrier
    /// once per joint class.
    void carrier_class_terms(std::vector<int> const &samples,
                             std::vector<std::vector<int>> const &held,
                             GroupLocusClasses const &classes, int locus,
                             std::vector<float> const &table);
    /// carrier_tx_'s key for carrier s under the joint class `digit`.
    static int carrier_class_key(std::vector<int> const &held,
                                 GroupLocusClasses const &classes,
                                 std::vector<int> const &digit);
    std::vector<std::vector<float>> carrier_tx_{};
    /// carrier_class_terms' scratch: a carrier's founders under one class.
    std::vector<int> carrier_founders_{};
    // Clone families (ADR-0015), in clone_families.cpp. Empty or zero
    // unless params.clone_families, and nothing draws from the sampler then.
    void initialize_families();
    /// The founder and hyper priors rescored after families are held or
    /// started.
    void rescore_families();
    /// Whether clones are in the family process now.
    bool families_active() const
    {
        return params.clone_families and !families_held_;
    }
    bool families_held_{false};
    /// The sweep at which families started, from which F's step adapts.
    int families_started_at_{0};
    /// The founder law every family term goes through (ADR-0016's urn).
    UrnFounderLaw &family_law() { return urn_law; }
    UrnFounderLaw const &family_law() const { return urn_law; }
    /// The founders of each family of two or more clones at
    /// each locus, into family_founders_.
    void family_locus_founders(std::vector<int> const &clones, int locus);
    /// The group-label move on a family group: the
    /// population proposed from its conditional given the founders, the
    /// group tables summed out; the families' group tables drawn under it
    /// from their conditional given the founders, then the founders from
    /// theirs given the tables; accepted by Metropolis-Hastings. Returns
    /// the group's population after it (-1, and nothing drawn, when a
    /// locus has too many classes), and in `probs` the population's
    /// conditional given the founders it ends with.
    int move_urn_family_group(CloneGroup const &group, std::vector<float> &probs);
    /// log of the group's population conditional given its founders, the
    /// group tables summed out, at each population into `out`: the
    /// carriers' label terms and tempered transmission terms, and the
    /// founders' prior.
    /// With `founders_before`, the group's founders at an earlier call
    /// without it for the same group: the carriers' transmission terms are
    /// taken from that call wherever their clones' founders are the same.
    void urn_population_log_weights(
        CloneGroup const &group, FamilyGroupLayout const &layout,
        std::vector<double> &out,
        std::vector<std::vector<int>> const *founders_before = nullptr);
    std::vector<float> group_carrier_tx_{};
    std::vector<char> group_carrier_changed_{};
    /// The group's joint at population k given the families' group tables,
    /// its founders summed out (a family group's terms in
    /// move_urn_family_group's ratio); the founder classes' weights go into
    /// `scores` for drawing.
    double urn_group_log_mass(CloneGroup const &group, FamilyGroupLayout const &layout,
                              std::vector<FamilyGroupClasses> const &classes, int k,
                              std::vector<FamilyGroupScore> &scores,
                              bool carriers_scored);
    /// The founder law's log prior of the founders of `clones` but `except`
    /// (or -1) of `family` at a locus, under `table`, and if `predictive`
    /// is given the founder distribution of one more clone of the family
    /// (FamilyFounderLaw::locus_log_mass).
    /// With `side_predictives` given beside `predictive`, it takes the
    /// predictives at sides 1 and 2 (UrnFounderLaw::collapsed_log_mass).
    double family_locus_log_mass(int family, std::vector<float> const &table,
                                 std::vector<int> const &clones, int except,
                                 int locus, std::vector<double> *predictive,
                                 SidePredictives *side_predictives = nullptr);
    /// What the founder law takes for the founders at a locus of `clones`
    /// but `except` under `table`: their founders into family_founders_,
    /// with descent shares their shares and fresh masses (family_shares_,
    /// family_fresh_; `partial` is set if any is a partial member), with
    /// outcrosses their blocks of two or more (family_outcross_; `crossed`
    /// if any), with sides their sides (family_sides_; `sided` if any is
    /// not *).
    void fill_family_law_inputs(std::vector<float> const &table,
                                std::vector<int> const &clones, int except, int locus,
                                bool &partial, bool &crossed, bool &sided);
    std::vector<int> family_founders_{};
    std::vector<int> family_sides_{};
    SidePredictives family_side_scratch_{};
    /// family_locus_log_mass's predictive of one more clone at side `side`
    /// (0 for *; 1 or 2 with sides_active()) for every clone of `members`,
    /// in that order, and its log (family_log_predictive), and the family's
    /// founder prior term (family_founder_term), cached per family
    /// and locus while a move holds a FamilyPredictiveScope; with it
    /// closed, computed afresh. The
    /// predictive reads the family's members, their founders, descent
    /// levels, outcrosses and sides, the table, the family's parent likeness and
    /// the founder law (F, the parents' mismatch rate, held group tables). The slot, family, clone
    /// split-merge and kin-table moves, which open it, change none of these
    /// (nor the family's parent likeness, which a family takes when it is
    /// made, before its first clone joins it) but through join_family and
    /// leave_family, which forget the family's
    /// entries (the family step changes levels and outcrosses only in the
    /// families a clone leaves or joins, around those calls), restore_clone_state
    /// and restore_kin_state, which forget every family forgotten since
    /// the last restore or clear_forgotten_families, and the kin-table
    /// moves' table shift
    /// (forget_shifted_tables); and they pass a family's members in one
    /// order throughout.
    std::vector<double> const &family_predictive(int family,
                                                 std::vector<float> const &table,
                                                 std::vector<int> const &members,
                                                 int locus, int side = 0);
    std::vector<double> const &family_log_predictive(int family,
                                                     std::vector<float> const &table,
                                                     std::vector<int> const &members,
                                                     int locus, int side = 0);
    /// Whether family's predictives at sides 1 and 2 at `locus` equal its
    /// predictive at *, bit for bit, as last filled while the cache is
    /// open (family_predictive); false while it is closed.
    bool family_sides_alike(int family, int locus) const;
    void open_family_predictives();
    void close_family_predictives();
    struct FamilyPredictiveScope
    {
        Chain &chain;
        explicit FamilyPredictiveScope(Chain &c) : chain(c)
        {
            chain.open_family_predictives();
        }
        ~FamilyPredictiveScope() { chain.close_family_predictives(); }
        FamilyPredictiveScope(FamilyPredictiveScope const &) = delete;
        FamilyPredictiveScope &operator=(FamilyPredictiveScope const &) = delete;
    };
    struct HeldGroupTablesScope
    {
        Chain &chain;
        HeldGroupTablesScope(Chain &c, int iteration) : chain(c)
        {
            chain.update_group_tables(iteration);
        }
        ~HeldGroupTablesScope() { chain.urn_law.held = false; }
        HeldGroupTablesScope(HeldGroupTablesScope const &) = delete;
        HeldGroupTablesScope &operator=(HeldGroupTablesScope const &) = delete;
    };
    void forget_family_predictive(int family);
    /// Size the cache for family ids below `families`, so that references
    /// into it stay valid while those are read.
    void reserve_family_predictives(int families);
    void clear_forgotten_families() { family_predictive_forgotten_.clear(); }
    bool family_predictives_open_{false};
    // [family][3 locus + side]
    std::vector<std::vector<std::vector<double>>> family_predictives_{};
    std::vector<std::vector<std::vector<double>>> family_log_predictives_{};
    // Per family and locus, bits: 1, the predictive at * is filled, and 8
    // those at sides 1 and 2; 2, 16 and 32, the logs at *, 1 and 2; 4, the
    // founder prior term; 64, the predictives at sides 1 and 2 equal *'s.
    std::vector<std::vector<double>> family_terms_{};  // [family][locus]
    std::vector<std::vector<char>> family_predictive_filled_{};  // [family][locus]
    std::vector<int> family_predictive_forgotten_{};
    std::array<std::vector<double>, 3> family_predictive_scratch_{};
    std::vector<double> family_log_predictive_scratch_{};
    /// place_clone's scratch: the carriers' row at each locus less its
    /// peak, exponentiated, [locus][allele], and the peaks.
    std::vector<std::vector<double>> place_weights_{};
    std::vector<double> place_peak_{};
    /// The population of each family id, from its clones' (no_population for a free
    /// id); join_family sets it for the family a clone joins.
    void index_family_populations();
    FamilyGroupLayout family_group_layout(CloneGroup const &group) const;
    /// A family group's classes at one locus: each part's clone classes,
    /// then the founder law's classes of its families.
    void family_group_classes(FamilyGroupLayout const &layout, int locus,
                              FamilyGroupClasses &out) const;
    /// A family group's founders at one locus under population k: each
    /// part's tempered transmission terms and class masses
    /// (score_family_group_carriers), then the founder law's weight of each
    /// joint family class. With `carriers_scored`, `out` holds the first
    /// from a call for the same group, locus and population, and only the
    /// law's weights, which read the group tables, are scored.
    void score_family_group(FamilyGroupLayout const &layout, int locus, int k,
                            FamilyGroupClasses const &classes,
                            FamilyGroupScore &out, bool carriers_scored);
    void score_family_group_carriers(FamilyGroupLayout const &layout, int locus, int k,
                                     FamilyGroupClasses const &classes,
                                     FamilyGroupScore &out);
    // Scratch for the family group move, kept between groups: its classes
    // and scores per locus, and each part's carriers' clones as positions
    // in the part.
    std::vector<FamilyGroupClasses> family_group_classes_{};
    std::vector<FamilyGroupScore> family_group_scores_{};
    std::vector<std::vector<std::vector<int>>> family_group_held_{};
    /// The clones of each family id, from clones_, into family_members_.
    void collect_family_members();
    std::vector<std::vector<int>> family_members_{};
    /// A family id with no clones, appending one if every id has clones.
    int free_family_id();
    /// Clone c leaves its family, or joins family g.
    void leave_family(int clone);
    void join_family(int clone, int family);
    /// Recount families_[g].clones from clones_, putting clones carried by
    /// no sample, and every clone while families are held, in no_family.
    void count_family_clones();
    /// The family Gibbs step's options for one clone (new_family_option for a
    /// new family), and with outcrosses each option's block: no_block_option
    /// for its level summed out (a member or a partial member alone in its
    /// block), otherwise a partial member of the family whose block the clone
    /// joins.
    std::vector<int> family_options_{};
    std::vector<int> family_option_block_{};
    /// The slot move's new clone, which enters the family
    /// process carried once (clone_joins_families): the log weight of each
    /// family of `population` it could join (its Ewens term, and its
    /// founders summed against the urn's predictive and clone_with_) and of
    /// a new family (founders summed against the table), into
    /// new_family_weights_, the family ids (-1 for new) into
    /// new_family_options_. Returns their log sum. Reads clone_with_.
    double new_clone_family_log_weights(int population);
    /// Draw the new clone's family from those weights, then its founders
    /// at each locus from the family's predictive (or the table) times its
    /// carrier's terms; returns its id, in the family.
    int new_clone_in_family(int population);
    std::vector<float> new_family_weights_{};
    std::vector<int> new_family_options_{};
    /// Scratch for those weights: each family id's place among the options
    /// (-1 for none), and per option its size, its clones (the parent law)
    /// or its clones' summed row exponentials per locus (the urn), and its
    /// log weight.
    std::vector<int> new_family_index_{};
    std::vector<int> new_family_sizes_{};
    std::vector<std::vector<int>> new_family_members_{};
    std::vector<std::vector<double>> new_family_rows_{};
    std::vector<double> new_family_log_weights_{};
    /// Per locus: clone_with_'s tempered row less its peak, [locus][allele],
    /// and its exponential; the peak; and the table's total and its mass
    /// under the row's exponential.
    std::vector<std::vector<double>> new_clone_rows_{};
    std::vector<std::vector<double>> new_clone_exp_{};
    std::vector<double> new_clone_peak_{};
    std::vector<double> new_clone_mass_{};
    std::vector<double> new_clone_total_{};
    /// The carrier's row's mass under a site's normalised table at each
    /// locus, sum_a p_a e^(x_a) / sum_a p_a, [site][locus]: what a partial
    /// member's other alleles take from its family's origin. Read from
    /// new_clone_exp_ and p; new_clone_family_log_weights marks every site
    /// stale (new_clone_fresh_ready_) when it fills the rows, and the slot
    /// move does not change p.
    std::vector<std::vector<double>> new_clone_fresh_{};
    std::vector<char> new_clone_fresh_ready_{};
    std::vector<double> const &new_clone_table_fresh(int population);
    /// A free clone id in `population`, appending one if none is free.
    int claim_clone_id(int population);

    // Clone split-merge helpers, in clone_split_merge.cpp. Per-carrier
    // tables are [locus][allele] of the carrier's tempered transmission
    // term with the founder the moving clone would give it.
    using CarrierRows = std::vector<std::vector<double>>;
    /// The clone moves' state, kept whole so a rejected proposal restores it.
    struct CloneState
    {
        std::vector<std::vector<int>> carried_clones;
        std::vector<std::vector<int>> clone_founders;
        std::vector<CloneMeta> clones;
        std::vector<FamilyMeta> families;
    };
    CloneState save_clone_state() const;
    void restore_clone_state(CloneState state);
    /// Forget again the cached terms of every family forgotten since the
    /// last restore or clear_forgotten_families, after the clone state is
    /// put back.
    void forget_changed_families();
    /// The samples carrying clone c, in sample order.
    std::vector<int> clone_carrier_samples(int clone) const;
    /// Sample i's tempered transmission terms with each founder for clone
    /// `except`, its other clones' founders held.
    CarrierRows carrier_rows(int sample, int except);
    /// One attempt: two anchors (a carrier and its clone, then another
    /// carrier of that population), then a split if they share a clone and
    /// a merge otherwise.
    void clone_split_merge_attempt();
    /// The second anchor's category relative to the first anchor's clone:
    /// the same clone, another clone of its family, or another clone of its
    /// population.
    int clone_anchor_category(int first, int second) const;
    /// log probability of choosing the anchors (i, clone ci), (j, cj) in
    /// the current state.
    double clone_anchor_log_prob(int i, int ci, int j, int cj) const;
    void propose_clone_split(int i, int j, int clone, double log_anchor);
    void propose_clone_merge(int i, int ci, int j, int cj, double log_anchor);
    /// Sequential allocation of a clone's carriers `others` to two pieces
    /// started by the anchors: each carrier goes to a piece in proportion
    /// to its size and to the joint founder mass of both pieces with it
    /// there (FamilyFounderLaw::pieces_locus_log_mass). Draws `labels` (0
    /// for the first anchor's piece) when `draw`, and returns their log
    /// probability.
    double allocate_clone_carriers(int k, std::vector<CarrierRows> const &rows,
                                   int anchor_a, int anchor_b,
                                   std::vector<int> const &others,
                                   std::vector<int> &labels, bool draw);
    /// The family and founders of a clone outside the family process
    /// (family == no_family), from their joint conditional given every other
    /// clone and `tx`, its carriers' summed tempered transmission terms
    /// ([locus][allele]): over the families of population k and a new one,
    /// or in none while families are held. Draws them and joins
    /// the family when `draw`, else scores `family` and the clone's
    /// founders. Returns their log probability.
    double place_clone(int clone, int k, CarrierRows const &tx, int family,
                       bool draw);
    /// Rescore what a proposal changed for `carriers`, and accept or
    /// restore `saved`.
    bool accept_clone_proposal(std::vector<int> const &carriers,
                               CloneState saved, double log_q_ratio);
    /// Robbins-Monro adaptation in burn-in of a logit random walk's step,
    /// shared by the founder mismatch rate and the group drift:
    /// `accepted` counts acceptances since sweep `first`, when the move
    /// began to run.
    void adapt_logit_step(float &var, int accepted, int iteration,
                          int first = 0) const;
    /// The slot move's choice code for a new clone (-1 is an empty slot).
    static constexpr int new_clone_choice = -2;

    // Scratch for the slot move, and the log of each population's table,
    // which the move does not change, slot_log_tables_[k][locus][allele]
    // (filled while a new clone joins no family).
    std::vector<int> slot_scratch_{};
    std::vector<std::vector<std::vector<double>>> slot_log_tables_{};
    std::vector<float> clone_log_weights_{};
    std::vector<float> clone_probs_{};
    /// The founder move's order over clone ids.
    std::vector<int> founder_order_{};
    std::vector<int> clone_choices_{};

   public:
    /// Families wait for clones (ADR-0015, third amendment): while held,
    /// every clone is in no family, so the founder prior and the clone
    /// moves are clone sharing alone's, and the family moves do not run
    /// (MCMC::sweep holds them through clone formation). Holding moves
    /// every clone out of its family; starting puts each clone with a carrier
    /// alone in a family of its own, a state of the family process whose
    /// founder prior is the held state's, so that only the family
    /// partition's term changes. Both rescore the founder and hyper priors.
    void hold_families();
    void start_families(int iteration);
    bool families_held() const { return families_held_; }

    std::vector<float> genotyping_llik_old{};
    std::vector<float> genotyping_llik_new{};

    std::vector<float> eps_neg_prior_old{};
    std::vector<float> eps_neg_prior_new{};
    std::vector<float> eps_pos_prior_old{};
    std::vector<float> eps_pos_prior_new{};
    std::vector<float> kappa_prior_old{};
    std::vector<float> kappa_prior_new{};
    std::vector<float> biomass_prior_old{};
    std::vector<float> biomass_prior_new{};
    // Per-sample locus-level template capture log-likelihood (Factor 1 of
    // ADR-0030; empty unless biomass_dropout && include_zero_read_loci).
    std::vector<float> biomass_capture_llik_old{};
    std::vector<float> biomass_capture_llik_new{};
    std::vector<float> coi_prior_new{};
    std::vector<float> coi_prior_old{};
    std::vector<float> relatedness_prior_new{};
    std::vector<float> relatedness_prior_old{};

    // Accepted log-likelihood and log-prior of the chain's state. Kept in
    // double because MH ratios are small differences of these totals.
    double llik;
    double tx_llik{0.0};
    double obs_llik{0.0};
    double prior;
    float temp;
    // When true (adaptive-tempering SMC), the transmission term stays at
    // power 1 while only the observation log-likelihood is raised to `temp`,
    // so temp = 0 is the exact generative prior p(theta, g) with Z_0 = 1.
    bool temper_obs_only_{false};

    /// Power applied to transmission log-likelihood terms.
    float tx_temp() const { return temper_obs_only_ ? 1.0f : temp; }
    /// Power applied to observation log-likelihood terms.
    float obs_temp() const { return temp; }
    /// The power sample i's transmission likelihood is raised to (uniform
    /// across samples).
    float sample_temp(int /*i*/) const { return tx_temp(); }
    /// Enable or disable observation-only tempering and resync totals.
    void set_temper_obs_only(bool obs_only)
    {
        temper_obs_only_ = obs_only;
        resync_totals();
    }
    bool temper_obs_only() const { return temper_obs_only_; }
    double accepted_tx_llik() const { return tx_llik; }
    double accepted_obs_llik() const { return obs_llik; }
    /// The tempered log likelihood of the live terms, whose total is
    /// `new_llik`.
    double tempered_llik(double new_llik) const
    {
        if (!temper_obs_only_)
        {
            return new_llik * temp;
        }
        const double tx = genotyping_tx_total_.value();
        if (temp == 0.0f)
        {
            return tx;
        }
        return tx + genotyping_obs_total_.value() * static_cast<double>(temp);
    }
    /// The tempered log likelihood of the live terms (total `new_llik`)
    /// less the accepted state's.
    double tempered_llik_change(double new_llik) const
    {
        if (!temper_obs_only_)
        {
            return (new_llik - llik) * temp;
        }
        return tempered_llik(new_llik) - accepted_tempered_llik();
    }
    /// The accepted state's tempered log likelihood.
    double accepted_tempered_llik() const
    {
        if (!temper_obs_only_)
        {
            return llik * temp;
        }
        if (temp == 0.0f)
        {
            return tx_llik;
        }
        return tx_llik + obs_llik * static_cast<double>(temp);
    }
    /// Take the live terms, whose total is `new_llik`, as accepted.
    void accept_llik(double new_llik)
    {
        llik = new_llik;
        if (temper_obs_only_)
        {
            tx_llik = genotyping_tx_total_.value();
            obs_llik = genotyping_obs_total_.value();
        }
    }

    // Running total of an array of log terms, so that an MH step costs O(1)
    // rather than a pass over every sample and locus. Non-finite terms (a
    // proposal with zero probability) are counted rather than summed, since
    // adding and then removing -inf would leave NaN behind; while any are
    // present the total reports -inf and the move is rejected.
    struct RunningTotal
    {
        double sum{0.0};
        int nonfinite{0};

        template <typename T>
        void set(std::vector<T> &terms, std::size_t idx, T value)
        {
            remove(static_cast<double>(terms[idx]));
            add(static_cast<double>(value));
            terms[idx] = value;
        }
        void add(double value)
        {
            if (std::isfinite(value))
            {
                sum += value;
            }
            else
            {
                ++nonfinite;
            }
        }
        void remove(double value)
        {
            if (std::isfinite(value))
            {
                sum -= value;
            }
            else
            {
                --nonfinite;
            }
        }
        template <typename T>
        void reset(const std::vector<T> &terms)
        {
            sum = 0.0;
            nonfinite = 0;
            for (const T t : terms)
            {
                add(static_cast<double>(t));
            }
        }
        double value() const
        {
            return nonfinite > 0 ? -std::numeric_limits<double>::infinity()
                                 : sum;
        }
    };
    // The arrays reported by calc_new_likelihood() and calc_new_prior(),
    // maintained at every write and re-derived by resync_totals() once per
    // sweep.
    RunningTotal genotyping_llik_total_{};
    // Running totals of genotyping_tx_part_new and genotyping_obs_part_new,
    // maintained when temper_obs_only_ is active and refreshed in
    // resync_totals().
    RunningTotal genotyping_tx_total_{};
    RunningTotal genotyping_obs_total_{};
    RunningTotal biomass_capture_llik_total_{};
    // Each genotyping term's transmission and observation parts as last
    // set, live and accepted, so that a move changing only one side (the
    // error rates and evenness touch only the observation part) rescores
    // only that side. Written with the term, and saved and restored with
    // it, so they hold exactly the floats a rescoring would.
    std::vector<float> genotyping_tx_part_new{};
    std::vector<float> genotyping_tx_part_old{};
    std::vector<float> genotyping_obs_part_new{};
    std::vector<float> genotyping_obs_part_old{};
    /// Set term `idx` to tx + obs, its transmission and observation parts.
    void set_genotype_term(std::size_t idx, float tx, float obs)
    {
        genotyping_llik_total_.set(genotyping_llik_new, idx, tx + obs);
        if (temper_obs_only_)
        {
            genotyping_tx_total_.set(genotyping_tx_part_new, idx, tx);
            genotyping_obs_total_.set(genotyping_obs_part_new, idx, obs);
        }
        else
        {
            genotyping_tx_part_new[idx] = tx;
            genotyping_obs_part_new[idx] = obs;
        }
    }
    /// Rescore a term's observation part, its transmission part kept: what
    /// calculate_genotype_likelihood gives when only the sample's error
    /// parameters or observation terms have changed.
    void rescore_observation(int sample, int locus);
    /// Rescore a term's transmission part, its observation part kept: what
    /// calculate_genotype_likelihood gives when the latent genotype and the
    /// error parameters are unchanged.
    void rescore_transmission(int sample, int locus);
    // eps_neg, eps_pos, relatedness, coi, kappa, clone_slot
    RunningTotal sample_prior_total_{};
    RunningTotal f_model_prior_total_{};  // p_prior_new and drift_prior_new
    RunningTotal founder_prior_total_{};  // founder_prior_new

    // Shared clones (ADR-0014); empty unless params.clone_sharing.
    // The shared clones each sample carries, as clone ids, distinct and in
    // no order: at most min(m, max_shared_clones) of them, so m is at least
    // their number.
    std::vector<std::vector<int>> carried_clones{};
    // Founder allele of each clone id at each locus, [clone][locus], and
    // its scalar metadata (carriers, population/origin, family, descent
    // level, outcross block, side and outsider origin); an id with zero
    // carriers is free and its founders are stale.
    std::vector<std::vector<int>> clone_founders{};
    std::vector<CloneMeta> clones_{};
    // Clone fill rate rho, clone concentration gamma, founder mismatch
    // rate eta, and the logit-scale step and acceptances of eta's move.
    float clone_fill_rate{0.0f};
    float clone_concentration{0.0f};
    float founder_mismatch_rate{0.0f};
    float founder_mismatch_var{1.0f};
    int founder_mismatch_accept{0};
    // Slot term of each sample's prior (clone_slot_log_prior), in
    // sample_prior_total_.
    std::vector<float> clone_slot_prior_new{};
    std::vector<float> clone_slot_prior_old{};
    // The founders as draws from the population table, per locus.
    std::vector<float> founder_prior_new{};
    std::vector<float> founder_prior_old{};
    // Per locus, the founder prior's terms in calculate_founder_prior's
    // order: each term's value, its population (the origin), the other
    // sites whose tables it reads (with two origins, the outsider origins
    // of its partial members and outcrosses), and its unit (a family id,
    // or -1 - c for clone c in no family); `proposed` holds them under a
    // proposed table. They read the tables, the founders, the families,
    // the clones' descent levels, outcrosses and outsider origins, the
    // clones' populations and the founder law, so they are valid only
    // inside update_p (F-model) and site_field_sites, which change one
    // table at a time, index them once at the start, and keep a
    // proposal's terms when it is accepted.
    struct FounderTerms
    {
        std::vector<double> value{};
        std::vector<double> proposed{};
        std::vector<int> origin{};
        std::vector<std::vector<int>> reads{};
        std::vector<int> unit{};
    };
    /// Whether founder term `t` reads site `site`'s table.
    static bool founder_term_reads(FounderTerms const &terms, std::size_t t, int site)
    {
        return terms.origin[t] == site or
               std::find(terms.reads[t].begin(), terms.reads[t].end(), site) !=
                   terms.reads[t].end();
    }
    /// The sites other than its origin whose tables family f's founder
    /// term reads: its partial members' outsider origins (two origins).
    std::vector<int> family_outsider_sites(int family) const;
    std::vector<FounderTerms> founder_terms_{};
    // calculate_clone_hyper_prior's sum; added in calc_new_prior.
    double clone_hyper_prior_{0.0};
    /// Gibbs step on every clone slot of every sample, over each shared
    /// clone the sample does not carry, a new clone with founders from
    /// their conditional, or empty. With params.slot_group_limit, a new
    /// clone joins only the related groups fill_slot_families allows.
    void update_clone_slots(int iteration);
    /// With params.slot_group_limit = K above 0, the related groups the
    /// slot move's new clone may join in a slot of `sample`, into
    /// slot_family_allowed_ (by family id): of the groups it could join,
    /// the K whose clones but `except` (-1 for none) hold a founder in the
    /// sample's latent genotype (slot_latent_) at the most loci, and every
    /// one tied with the K-th; every one if there are K or fewer. It reads
    /// the sample's latent genotypes and population and the other clones'
    /// groups, populations and founders, but no carrier and no clone or
    /// group id: so with `except` the slot's clone where that clone has no
    /// other carrier, it is the same for every state the slot can take,
    /// however the clones and groups are numbered (see update_clone_slots).
    void fill_slot_families(int sample, int except);
    bool slot_families_limited_{false};
    std::vector<char> slot_family_allowed_{};
    std::vector<int> slot_family_score_{};
    std::vector<char> slot_family_locus_{};  // [family * loci + locus]
    std::vector<int> slot_family_candidates_{};
    std::vector<int> slot_family_ranked_{};
    /// The sample's latent genotype as indicators, [locus][allele].
    std::vector<std::vector<char>> slot_latent_{};
    /// Gibbs step on every founder of every shared clone given its
    /// carriers and the population table.
    void update_founders(int iteration);
    /// For a clone in an outcross, the log of its family's founders' mass
    /// at `locus` with the clone's founder at each allele, into `weights`
    /// (its founder's conditional, before its carriers' terms).
    void outcross_founder_log_weights(int clone, int locus,
                                      std::vector<float> const &table,
                                      std::vector<double> &weights);
    /// Gibbs step on each clone group's population, its founders summed
    /// out under each population's table, then its founders drawn under
    /// the chosen one. K > 1 only.
    void update_clone_groups(int iteration);
    // Left by update_clone_groups for the label-kernel probe: the groups,
    // each one's conditional over populations (empty when it had too many
    // founder classes to sum and stayed put), and whether that conditional
    // held current founders fixed (capped fallback under
    // marginalize_latents).
    std::vector<CloneGroup> clone_groups_seen_{};
    std::vector<std::vector<double>> clone_group_probs_{};
    std::vector<unsigned char> clone_group_fixed_founders_{};
    int clone_group_moves{0};
    // Groups the move has visited, and those it left in place because a
    // locus had more than max_group_founder_classes classes.
    int clone_group_attempts{0};
    int clone_group_capped{0};
    /// The clone-group move's draw for one group without families:
    /// returns the population chosen, or -1 when a locus has too many
    /// classes; its conditional over populations goes into `probs`.
    int move_clone_group(CloneGroup const &group, std::vector<float> &probs);
    /// Exact Gibbs draw of a clone group's population holding its current
    /// founders fixed; used as the fallback when collapsed founder
    /// enumeration exceeds max_group_founder_classes under
    /// params.marginalize_latents.
    int move_clone_group_fixed_founders(CloneGroup const &group,
                                        std::vector<float> &probs);
    /// Exact draw of rho from its Beta conditional.
    void update_clone_fill(int iteration);
    /// Escobar and West's auxiliary-variable draw of gamma.
    void update_clone_concentration(int iteration);
    /// Metropolis step on eta, a logit random walk, rescoring every
    /// carrier's transmission terms.
    void update_founder_mismatch(int iteration);

    // Related groups (ADR-0016), which the code calls families; empty unless
    // params.clone_families. Each clone's family id lives in clones_[c].family
    // (no_family for a free id, or any clone while families are held), and
    // each family id's clone count, population/origin and parent likeness live
    // in families_. A family's founders are summed out, so they are not state:
    // founder_prior_new holds, per locus, the sum over families of
    // family_locus_log_mass.
    std::vector<FamilyMeta> families_{};
    // Descent shares (ADR-0017, step 6; params.descent_share): each clone
    // id's level in clones_[c].descent, full_member_descent (0) for a member
    // (share 1 - parent_mismatch_rate, what every clone of a group has without
    // the option) or j for a partial member at share j / (levels + 1). A
    // clone's level counts in the prior while it is in a family (in_family): a
    // member with chance 1 - partial_member_rate, each grid level with
    // partial_member_rate over the grid's size. A clone is born a member; the
    // family Gibbs step and the slot move's new clone draw the level with the
    // family. The kin moves and the clone split-merge make and remove members
    // only.
    float partial_member_rate{0.0f};
    int descent_levels() const { return params.descent_levels; }
    double descent_grid_share(int level) const
    {
        return static_cast<double>(level) / (params.descent_levels + 1);
    }
    bool descent_active() const { return params.descent_share; }
    /// The descent share of `clone`.
    double descent_share_of(int clone) const
    {
        const int level = descent_active() ? clones_[clone].descent : full_member_descent;
        return level == full_member_descent ? 1.0 - urn_law.mismatch
                                            : descent_grid_share(level);
    }
    /// log of the prior of descent level `level` for a clone in a family.
    double descent_log_prior(int level) const
    {
        auto &memo = descent_prior_logs_;
        if (!(memo.rate == partial_member_rate))
        {
            memo.rate = partial_member_rate;
            memo.logs = {std::log1p(-static_cast<double>(partial_member_rate)),
                         std::log(static_cast<double>(partial_member_rate) /
                                  descent_levels())};
        }
        return memo.logs[level != full_member_descent];
    }
    /// Logs of a function of one rate, kept while the rate holds the value
    /// they were taken at. The slot move and the family step read the
    /// descent, side and outsider priors for every family a clone could
    /// join, and each rate changes only in its own update; the logs are
    /// those taken afresh, bit for bit.
    template <int N>
    struct RateLogs
    {
        float rate{std::numeric_limits<float>::quiet_NaN()};
        std::array<double, N> logs{};
    };
    mutable RateLogs<2> descent_prior_logs_{};
    // Outcrosses (ADR-0017, step 8; params.outcross): within a family its
    // partial members are partitioned into blocks, a Chinese restaurant
    // process at outcross_concentration given which clones are partial.
    // Each clone id's block lives in clones_[c].outcross: no_outcross (0) for
    // a member, a partial member alone in its block, a clone in no family and
    // a free id; otherwise the positive id of its outcross, a block of two or
    // more. So a positive id is held by two or more clones, every one in one
    // family (in_family) and partial (clone_is_partial), and ids are distinct
    // across all outcrosses (free_outcross_id). A clone in an outcross keeps
    // its level, which the law does not read until it is alone in its block
    // again. Only the family Gibbs step forms or changes an outcross: the slot
    // move leaves alone a slot whose clone, carried there only, is in one, and
    // the kin moves and the clone split-merge make and remove members only.
    bool outcross_active() const { return params.outcross; }
    int outcross_of(int clone) const
    {
        return outcross_active() ? clones_[clone].outcross : no_outcross;
    }
    // Outsider origins (parent law, second version, (a)): with
    // two_origins(), each clone id's outsider origin o' in clones_[c].outsider,
    // the site of the alleles it does not take from its group's parents,
    // beside its group's origin o (clones_[c].population). A partial member
    // alone in its block draws its other alleles from p[o'], an outcross's
    // outsider is a draw from p[o'], and a member's or a clone's in no group
    // o' enters its prior alone. Every clone of one outcross holds one o'. Its
    // prior: o with chance psi (outsider_local_rate), otherwise uniform
    // over the other sites, once for each clone with a carrier outside an
    // outcross and once for each outcross (outsider_log_prior_sum). Stays at
    // no_population without two_origins(), where o' is o (outsider_of).
    float outsider_local_rate{0.0f};
    bool two_origins() const
    {
        return descent_active() and params.free_origin and p.size() > 1;
    }
    int outsider_of(int clone) const
    {
        return two_origins() ? clones_[clone].outsider : clones_[clone].population;
    }
    /// log pi(o' = outsider | o = origin, psi).
    double outsider_log_prior(int outsider, int origin) const
    {
        // The number of sites is fixed for a chain.
        auto &memo = outsider_prior_logs_;
        if (!(memo.rate == outsider_local_rate))
        {
            memo.rate = outsider_local_rate;
            memo.logs = {std::log(static_cast<double>(outsider_local_rate)),
                         std::log1p(-static_cast<double>(outsider_local_rate)) -
                             std::log(static_cast<double>(p.size()) - 1.0)};
        }
        return memo.logs[outsider != origin];
    }
    mutable RateLogs<2> outsider_prior_logs_{};
    /// The units the outsiders' prior counts once each: every clone with a
    /// carrier outside an outcross, and every outcross at its clone of
    /// lowest id; `local` is set to how many have o' = o.
    std::vector<int> outsider_units(int *local = nullptr) const;
    /// log of the outsiders' prior over every unit, and psi's Beta prior.
    double outsider_log_prior_sum() const;
    /// With two origins, the log prior of a clone's outsider origin given
    /// its origin, which a move that makes the clone as a member draws
    /// (draw_outsider): the reverse density of the move that removes it
    /// takes it (0 otherwise).
    double outsider_log_prior_of(int clone) const
    {
        return two_origins()
                   ? outsider_log_prior(clones_[clone].outsider, clones_[clone].population)
                   : 0.0;
    }
    /// Draw clone's o' from its prior given its origin; returns its log
    /// prior (0 without two_origins()), which a move that creates the
    /// clone as a member puts in its proposal density.
    double draw_outsider(int clone);
    /// Gibbs step on each unit's o' over the sites: the founder term of
    /// its group at each site for a partial member or an outcross, which
    /// alone read o', times the prior.
    void update_clone_outsiders(int iteration);
    /// psi from its Beta conditional given the units with o' = o.
    void update_outsider_local_rate(int iteration);
    // Parent likeness (parent law, second version, (c)): with two parents
    // (likeness_active()), each family id's h in families_[g].likeness, the
    // chance that its two parents are one genome at a locus, independently
    // across loci: its founders' law at a locus is h alike + (1 - h) apart
    // (UrnFounderLaw::collapsed_log_mass). Every family with a clone holds
    // one, with the prior Beta(parent_likeness_alpha, parent_likeness_beta)
    // in the target (family_hyper_log_prior); a family of one clone's
    // founders do not read it, so there it is a draw of its prior, which
    // its family's predictive of one more clone reads. A move that makes
    // a family draws its h from the prior (draw_likeness), and a
    // Metropolis-Hastings move puts that density in its proposal and a
    // removed family's (likeness_log_prior_of) in its reverse; an h is
    // changed otherwise only by update_parent_likeness. The value of a family
    // id without clones is not read.
    bool likeness_active() const
    {
        return params.clone_families and params.group_parents == 2;
    }
    /// The h family's law takes: 0 without likeness_active().
    double likeness_of(int family) const
    {
        return likeness_active() ? families_[family].likeness : 0.0;
    }
    /// log of h's prior density at `h`.
    double likeness_log_prior(double h) const;
    /// log of family's h's prior density (0 without likeness_active()).
    double likeness_log_prior_of(int family) const
    {
        return likeness_active() ? likeness_log_prior(families_[family].likeness) : 0.0;
    }
    /// Draw family's h from its prior; returns its log density (0 without
    /// likeness_active()), which a move that makes the family puts in its
    /// proposal density.
    double draw_likeness(int family);
    /// h's prior mean, which a family started without a move takes.
    double likeness_prior_mean() const
    {
        return params.parent_likeness_alpha /
               (params.parent_likeness_alpha + params.parent_likeness_beta);
    }
    /// Each family's h given its founders: for a family of two or more
    /// clones, the founders' log mass at each locus under the two readings
    /// (UrnFounderLaw::readings), then rounds of data augmentation, which
    /// draw for each locus whether the parents are one genome there given
    /// h and then h from its Beta conditional given those draws; for a
    /// family of one, a draw of the prior.
    void update_parent_likeness(int iteration);
    /// Rounds of data augmentation per family and sweep: each costs a
    /// draw per locus, far less than scoring the readings.
    static constexpr int likeness_rounds = 4;
    std::vector<double> likeness_alike_{};
    std::vector<double> likeness_apart_{};
    // A prior over a few points in place of the Beta, for the exact
    // probes (ChainProbe): every h is one of likeness_points_, of prior
    // log mass likeness_point_log_prior_; one point holds every h there.
    // Empty in a fit.
    std::vector<double> likeness_points_{};
    std::vector<double> likeness_point_log_prior_{};
    // Sides (parent law, second version, (b)): with sides_active() (two
    // parents and params.parent_sides), each clone id's side in
    // clones_[c].side: ParentSide::Any (0, *) for a parent chosen afresh at
    // each locus, or ParentSide::Parent1 / Parent2 (1 / 2) for that parent at
    // every locus, which the law reads for every clone of a family of two
    // or more (UrnFounderLaw::collapsed_log_mass). Every clone of one
    // outcross holds one side, the block's. The prior counts each unit once
    // (side_units): a member at side m with chance zeta / 2 and at * with
    // 1 - zeta (member_side_rate); a partial member alone in its block,
    // and each outcross, at m with chance omega / 2 and at * with 1 - omega
    // (partial_side_rate). No two members of one family hold one side (two
    // clones that are one parent would be one clone), and the members'
    // sides are that product given the restriction, normalised: each
    // family with n members divides by Z_n(zeta), the chance that n
    // independent members' sides are allowed (member_side_log_norm), so
    // that the partition and the levels keep their own priors. A partial
    // member or an outcross may share a side with a member or with one
    // another (half siblings; a parent and its offspring by an outsider). A
    // family of one's founders do not read its side, which there follows
    // the prior; a clone in no family has side Any. Stays at ParentSide::Any
    // without sides_active(), where every side is *.
    float member_side_rate{0.0f};
    float partial_side_rate{0.0f};
    bool sides_active() const { return likeness_active() and params.parent_sides; }
    /// The side index clone's law takes: 0 (Any) without sides_active().
    int side_of(int clone) const
    {
        return sides_active() ? side_index(clones_[clone].side)
                              : side_index(ParentSide::Any);
    }
    /// log of a member's side prior: zeta / 2 at a side, 1 - zeta at *.
    double member_side_log_prior(int side) const
    {
        return side_prior_logs(member_side_logs_, member_side_rate)[side != side_index(ParentSide::Any)];
    }
    /// log of a partial member's or an outcross's side prior.
    double partial_side_log_prior(int side) const
    {
        return side_prior_logs(partial_side_logs_, partial_side_rate)[side != side_index(ParentSide::Any)];
    }
    static std::array<double, 2> const &side_prior_logs(RateLogs<2> &memo, float rate)
    {
        if (!(memo.rate == rate))
        {
            const double r = rate;
            memo.rate = rate;
            memo.logs = {std::log1p(-r), std::log(r / 2.0)};
        }
        return memo.logs;
    }
    mutable RateLogs<2> member_side_logs_{};
    mutable RateLogs<2> partial_side_logs_{};
    /// log Z_n(zeta), the chance that n members' sides drawn independently
    /// leave each parent to one member at most:
    /// (1 - zeta)^n + n zeta (1 - zeta)^(n - 1) + n (n - 1) zeta^2 / 4 (1 - zeta)^(n - 2).
    static double member_side_log_norm(int members, double zeta);
    double member_side_log_norm(int members) const
    {
        // Kept by the number of members while zeta holds (RateLogs).
        if (!(side_norm_rate_ == member_side_rate))
        {
            side_norm_rate_ = member_side_rate;
            side_norms_.clear();
        }
        while (static_cast<int>(side_norms_.size()) <= members)
        {
            side_norms_.push_back(member_side_log_norm(static_cast<int>(side_norms_.size()),
                                                       member_side_rate));
        }
        return side_norms_[members];
    }
    mutable float side_norm_rate_{std::numeric_limits<float>::quiet_NaN()};
    mutable std::vector<double> side_norms_{};
    /// Whether `clone` counts as a member for the sides' prior: in a
    /// family at full-member descent level.
    bool side_member(int clone) const
    {
        return in_family(clone) and !clone_is_partial(clone);
    }
    /// The members of `clones` (side_member) but `except`, and how many of
    /// them hold each side, into `held` (index 1 and 2).
    int count_member_sides(std::vector<int> const &clones, int except,
                           std::array<int, num_parent_sides> &held) const;
    /// The units the sides' prior counts once each: every clone in a family
    /// outside an outcross, and every outcross at its clone of lowest id.
    std::vector<int> side_units() const;
    /// log of the sides' prior over every unit with each family's
    /// normaliser, and zeta's and omega's Beta priors.
    double side_log_prior_sum() const;
    /// The log prior of one more member at `side` of a family whose members
    /// hold `held` sides of `members`: zeta's factor and the normaliser's
    /// change Z_members / Z_(members + 1), or -inf at a side a member holds.
    double member_side_join_log_prior(int side, int members,
                                      std::array<int, num_parent_sides> const &held) const
    {
        if (side != side_index(ParentSide::Any) and held[side] > 0)
        {
            return -std::numeric_limits<double>::infinity();
        }
        return member_side_log_prior(side) + member_side_log_norm(members) -
               member_side_log_norm(members + 1);
    }
    /// Draw a new member's side for `clone` of `family` (its other clones
    /// `members`, the clone not among them) from the prior over the sides
    /// no member of the family holds; returns its log density (0 without
    /// sides_active()). member_side_log_density gives the density of
    /// clone's side so drawn, for the reverse of a move that removes it.
    double draw_member_side(int clone, std::vector<int> const &members);
    double member_side_log_density(int clone, std::vector<int> const &members) const;
    /// Draw the sides of `members`, a new family's members only, from their
    /// prior given the restriction, exactly; returns its log density (0
    /// without sides_active()). member_sides_log_density gives that of
    /// their sides as they are.
    double draw_member_sides(std::vector<int> const &members);
    double member_sides_log_density(std::vector<int> const &members) const;
    /// Gibbs step on each unit's side given its family: over the three
    /// sides for a member (with the family's other members' held), a
    /// partial member alone in its block or an outcross, the family's
    /// founders at every locus times the prior; a family of one's from
    /// the prior.
    void update_clone_sides(int iteration);
    /// The log normaliser of a clone's level and side given its family as
    /// family_members_ holds it, the clone not in it (the family step's
    /// conditional, no outcross); and a draw from it.
    double status_log_sum(int clone, int family);
    void draw_status(int clone, int family);
    /// zeta given the members' sides (slice sampling, the normalisers
    /// reading it) and omega from its Beta conditional.
    void update_side_rates(int iteration);
    double member_side_log_target(double x, int sided, int star,
                                  std::vector<int> const &family_members) const;
    /// The smallest positive id no clone holds.
    int free_outcross_id() const;
    /// Zero every positive id in `ids` held once (a block of one is a
    /// partial member alone); whether any positive id is left.
    static bool keep_outcross_blocks(std::vector<int> &ids);
    /// log of the outcross prior's factor for a partial member that joins
    /// a block of `size` clones (size_b / (theta + n)), or starts one
    /// (size 0: theta / (theta + n)), among `n` other partial members of
    /// its family.
    double outcross_join_log_prior(int size, int n) const
    {
        const double theta = params.outcross_concentration;
        return std::log(size > 0 ? static_cast<double>(size) : theta) - std::log(theta + n);
    }
    /// The partial members of `members` (CloneMeta::is_partial).
    int count_partial(std::vector<int> const &members) const;
    /// log of the founders' mass at `locus` of `members`, the clones of
    /// `family`, with `clone` (in no family) joined to the block of `with`,
    /// a partial member of the family: `with`'s outcross, or with `with`
    /// alone in its block a new outcross of the two. Under the family's
    /// origin's table, the clone's other alleles from a partial member's
    /// background (descent_fresh).
    double outcross_join_log_mass(int family, std::vector<int> const &members, int clone,
                                  int with, int locus);
    std::vector<int> family_outcross_{};
    /// The mass of `allele` where a clone in a family whose origin's table
    /// at `locus` is `table` draws its other alleles: that table, at any
    /// level (parent law, second version, (a)).
    static double descent_fresh(std::vector<float> const &table, int allele)
    {
        return table[allele] / table_total(table);
    }
    /// The mass of `allele` at `locus` where `clone`, in a family whose
    /// origin's table (or a candidate origin's) is `table`, draws the
    /// alleles it does not take from the parents: `table` for a member,
    /// and with two_origins() its outsider origin's table for a partial
    /// member, alone in its block or in an outcross, at any origin.
    double clone_fresh(int clone, std::vector<float> const &table, int locus,
                       int allele) const
    {
        if (two_origins() and clones_[clone].is_partial())
        {
            return descent_fresh(p[clones_[clone].outsider][locus], allele);
        }
        return descent_fresh(table, allele);
    }
    static double table_total(std::vector<float> const &table)
    {
        double total = 0.0;
        for (const float pa : table)
        {
            total += pa;
        }
        return total;
    }
    /// The levels' weights for one clone in a family, in logs into
    /// descent_weights_ (level 0 first): a member's is `member_log` (the
    /// log of its founders' predictive), a partial member's the sum over
    /// loci of log(share part[l] + (1 - share) fresh[l]), each with the
    /// level's prior. With outcrosses a partial member alone in its block
    /// also takes the outcross prior's factor, `partial_log_factor`
    /// (outcross_join_log_prior at size 0). Returns the log of their sum.
    double descent_level_weights(double member_log, std::vector<double> const &part,
                                 std::vector<double> const &fresh,
                                 double partial_log_factor = 0.0);
    /// The log of descent_level_weights' sum alone, for weighing a family
    /// among others: the partial levels' products run together in linear
    /// space, a log taken for the sum, not for each level.
    double descent_level_log_sum(double member_log, std::vector<double> const &part,
                                 std::vector<double> const &fresh,
                                 double partial_log_factor = 0.0);
    std::vector<double> level_shares_{};
    /// Whether every fresh mass is positive, which level_products needs.
    static bool fresh_positive(std::vector<double> const &fresh);
    /// descent_level_log_sum's partial levels for every pair of
    /// fresh[f] (positive) and parts[c], in one pass over the loci: pair
    /// (f, c)'s scale and log total at block f * num_parts + c, and each
    /// fresh's log product, or base_logs[f] if given (as LogProduct takes
    /// it over the loci in order). level_log_sum_at then gives what
    /// descent_level_log_sum returns for the pair, bit for bit.
    void level_products(std::vector<double> const *const *fresh, int num_fresh,
                        std::vector<double> const *const *parts, int num_parts,
                        double const *base_logs = nullptr);
    /// base_logs ([site]) at the sites level_fresh_ holds, or null.
    double const *fresh_base_logs(std::vector<double> const *base_logs);
    std::vector<double> level_fresh_base_{};
    double level_log_sum_at(double member_log, int f, int block,
                            double partial_log_factor) const;
    std::vector<double> level_products_{};
    std::vector<double> level_scale_{};
    std::vector<double> level_log_total_{};
    std::vector<LogProduct> level_base_{};
    std::vector<double> level_base_log_{};
    std::vector<std::vector<double> const *> level_fresh_{};
    std::vector<int> level_fresh_site_{};
    std::vector<std::vector<double> const *> level_parts_{};
    /// A level drawn from descent_weights_.
    int draw_descent_level();
    /// With two_origins(): for one clone of a family of origin `origin`,
    /// the sum over its outsider origin e of pi(e | origin) times the
    /// levels' sum (descent_level_log_sum) with fresh masses fresh_at[e]
    /// ([site][locus]); each e's log weight into outsider_weights_.
    /// Returns their log sum.
    /// `base_logs`, if given, holds each site's fresh masses' log product.
    double outsider_level_log_sum(double member_log, std::vector<double> const &part,
                                  std::vector<std::vector<double>> const &fresh_at,
                                  int origin, double partial_log_factor = 0.0,
                                  std::vector<double> const *base_logs = nullptr);
    /// After outsider_level_log_sum: an outsider origin drawn from its
    /// weights, returned, and a level given it into `level`.
    int draw_outsider_level(double member_log, std::vector<double> const &part,
                            std::vector<std::vector<double>> const &fresh_at,
                            double partial_log_factor, int &level);
    std::vector<double> outsider_weights_{};
    /// The masses of `clone`'s founders under each site's table,
    /// normalised, into lone_masses_ ([site][locus]), and their logs'
    /// sums into lone_member_log_: a family of one's terms at each origin.
    void fill_lone_masses(int clone);
    std::vector<std::vector<double>> lone_masses_{};
    std::vector<double> lone_member_log_{};
    /// The slot move's new clone's carrier rows summed against each site's
    /// normalised table, [site][locus], with two_origins().
    std::vector<std::vector<double>> new_clone_site_mass_{};
    /// Each site's new_clone_site_mass_ log product over the loci.
    std::vector<double> new_clone_site_base_{};
    std::vector<std::vector<double>> new_clone_by_locus_{};
    /// For `clone` as one more clone of `family` (which it is not in): the
    /// parents' part and the fresh mass of its founder at each locus into
    /// descent_part_ and descent_fresh_; returns its founders' log
    /// predictive as a member.
    /// With sides, side_terms_ holds the same at every side.
    double family_descent_terms(int clone, int family);
    /// The same for the slot move's new clone as one more clone of
    /// `family`, whose clones are `members`, its founders summed against
    /// the carrier's rows (new_clone_exp_).
    /// With sides, side_terms_ holds the same at every side.
    double new_clone_descent_terms(int family, std::vector<int> const &members);
    std::vector<double> descent_weights_{};
    std::vector<double> descent_part_{};
    std::vector<double> descent_fresh_{};
    /// family_descent_terms' founder's normalised table mass per locus.
    std::vector<double> descent_table_mass_{};
    /// Each site's table totals per locus, [site][locus], filled from p at
    /// the start of the family step, which does not change p, and read in
    /// it only (family_descent_terms).
    std::vector<std::vector<double>> family_table_totals_{};
    /// What one more clone of a family takes at each side (0 for *, 1, 2;
    /// only * without sides_active()): its founders' log predictive as a
    /// member, the parents' part of each founder at a partial share, and
    /// the side's prior as a member (with the members' restriction and the
    /// normaliser's change) and as a partial member alone in its block.
    struct SideTerms
    {
        int sides{1};
        std::array<double, num_parent_sides> member_log{};
        std::array<std::vector<double>, num_parent_sides> part{};
        std::array<double, num_parent_sides> member_prior{};
        std::array<double, num_parent_sides> partial_prior{};
    };
    SideTerms side_terms_{};
    /// The side priors of one more clone of a family whose clones but it
    /// are `members` into `terms` (sides and priors; 0 without sides).
    void fill_side_priors(std::vector<int> const &members, SideTerms &terms) const;
    /// The log of the sum over sides and levels of one more clone's weight
    /// (descent_level_log_sum at each side, with the sides' priors), each
    /// side's into side_weights_; `fresh` and `partial_log_factor` as
    /// descent_level_log_sum takes them. Without descent shares, the
    /// members' sum over sides.
    double side_level_log_sum(SideTerms const &terms, std::vector<double> const &fresh,
                              double partial_log_factor = 0.0);
    /// After side_level_log_sum: a side drawn from its weights, returned,
    /// and a level given it into `level`.
    int draw_side_level(SideTerms const &terms, std::vector<double> const &fresh,
                        double partial_log_factor, int &level);
    /// With two origins, side_level_log_sum summed over the outsider origin
    /// as outsider_level_log_sum sums it; each origin's into
    /// outsider_weights_.
    double side_outsider_level_log_sum(SideTerms const &terms,
                                       std::vector<std::vector<double>> const &fresh_at,
                                       int origin, double partial_log_factor = 0.0,
                                       std::vector<double> const *base_logs = nullptr);
    /// After side_outsider_level_log_sum: an outsider origin drawn,
    /// returned, then a side into `side` and a level into `level`.
    int draw_side_outsider_level(SideTerms const &terms,
                                 std::vector<std::vector<double>> const &fresh_at,
                                 double partial_log_factor, int &side, int &level);
    std::array<double, num_parent_sides> side_weights_{};
    /// level_products over `fresh` and terms' distinct parts, each side's
    /// part's index among them into side_block_.
    void side_level_products(SideTerms const &terms, std::vector<double> const *const *fresh,
                             int num_fresh, double const *base_logs = nullptr);
    /// side_level_log_sum at fresh f of side_level_products.
    double side_level_log_sum_at(SideTerms const &terms, int f, double partial_log_factor);
    std::array<int, num_parent_sides> side_block_{};
    /// A family of one's side, from the prior for its level (its founders do
    /// not read it); returns its log density (0 without sides_active()).
    double draw_lone_side(int clone);
    double lone_side_log_density(int clone) const;
    std::vector<double> family_shares_{};
    std::vector<double> family_fresh_{};
    /// Gibbs step on the share of a group's clones that are partial
    /// members, Beta given the levels of the clones in families.
    void update_partial_member_rate(int iteration);
    // The founder law, which holds the group drift F and the group tables;
    // the logit-scale step and acceptances of F's move, and the group
    // joining rate xi.
    UrnFounderLaw urn_law{};
    float group_drift_var{1.0f};
    int group_drift_accept{0};
    float family_joining_rate{0.0f};
    /// Gibbs step on each clone's family, over every family of its
    /// population and a new one, the group tables summed out.
    void update_clone_families(int iteration);
    /// With free_origin (ADR-0017, step 4): a Gibbs step on the origin of
    /// each family, given its clones' founders with the parents summed
    /// out, and of each clone in no family (while families are held), from
    /// the sites, uniformly a priori. Every clone of a family takes its
    /// origin as its CloneMeta::population.
    void update_clone_origins(int iteration);
    /// With free_origin: log of (1 / D) times the sum over the D sites of
    /// one new origin's mass, exp(by_site[d]), into origin_weights_
    /// (by_site[d] plus log 1 / D), whose draw_origin() then samples.
    double origin_log_mass(std::vector<double> const &by_site);
    int draw_origin();
    /// The sites' tables for sums over an origin (origin_tables.h). Reads
    /// p: the slot and kin-table moves fill it as they start, and the
    /// kin-table moves refill a site whose table they shift
    /// (forget_shifted_tables).
    OriginTables origin_tables_{};
    std::vector<double> origin_weights_{};
    std::vector<double> origin_by_site_{};
    // Scratch: a family's units for the outsiders' prior.
    std::vector<int> outsider_units_{};
    std::vector<float> origin_draw_{};
    std::vector<float> origin_probs_{};
    /// With free_origin, the number of origins: families with clones and
    /// clones with a carrier in no family, each with prior 1 / D.
    int origin_count() const;
    /// Metropolis step on F, a logit random walk on F rescaled from
    /// [group_drift_min, group_drift_max] onto [0, 1],
    /// with the group tables summed out.
    void update_group_drift(int iteration);
    /// Each family's group tables drawn from their exact
    /// conditional, Dirichlet(theta p + founder counts), and held for the
    /// group-label move, which alone reads them; update_clone_groups sums
    /// them out again after it. The cached founder prior is not rescored.
    void update_group_tables(int iteration);
    /// Slice sampling of xi on the logit scale against the partition's
    /// prior, which is all xi enters.
    void update_family_joining(int iteration);
    /// The log of xi's conditional at logit(xi) = x, given n clones
    /// in `families` families, with the Jacobian of the logit.
    double family_joining_log_target(double x, int n, int families) const;
    /// One slice-sampling step of a rate r on the logit scale from x0 =
    /// logit(r), where `target(x)` is the log of its conditional in x
    /// (Jacobian included); returns the new r. Stepping out from a bracket
    /// of width 1, a few units being the conditionals' width there.
    template <class Target>
    double slice_logit(double x0, Target const &target)
    {
        constexpr double width = 1.0;
        constexpr int max_steps = 20;
        const double log_y = target(x0) + std::log(sampler.sample_unif());
        double left = x0 - width * sampler.sample_unif();
        double right = left + width;
        int steps_left = static_cast<int>(max_steps * sampler.sample_unif());
        int steps_right = max_steps - 1 - steps_left;
        while (steps_left > 0 and target(left) > log_y)
        {
            left -= width;
            --steps_left;
        }
        while (steps_right > 0 and target(right) > log_y)
        {
            right += width;
            --steps_right;
        }
        double x1 = x0;
        for (int attempt = 0; attempt < 100; ++attempt)
        {
            x1 = left + (right - left) * sampler.sample_unif();
            if (target(x1) > log_y)
            {
                break;
            }
            if (x1 < x0)
            {
                left = x1;
            }
            else
            {
                right = x1;
            }
            x1 = x0;
        }
        return 1.0 / (1.0 + std::exp(-x1));
    }
    /// Clone split-merge, in clone_split_merge.cpp: Metropolis-Hastings
    /// steps that merge two clones of one population into one or split a
    /// clone's carriers in two, the clones' families and founders drawn
    /// with them. Runs with clone families only.
    void update_clone_split_merge(int iteration);
    int clone_split_attempt{0};
    int clone_split_accept{0};
    int clone_merge_attempt{0};
    int clone_merge_accept{0};
    /// Kin-table moves, in kin_tables.cpp (ADR-0017, step 4): with clone
    /// sharing and params.kin_table_moves, Metropolis-Hastings moves that
    /// add or remove a clone's carriers, under the site field together with
    /// a shift of each such carrier's site table at the clone's founders. Kinds: carrier (0),
    /// member (1), pair (2), sib (3).
    void update_kin_tables(int iteration);
    int kin_attempt[4]{};
    int kin_accept[4]{};
    /// Each sample's params.kin_neighbours likeliest kin by the data
    /// (kin_neighbours.h), sorted by index, which the kin moves draw
    /// partners and clones from half the time. Built with the chain, and
    /// again whenever the observed data change.
    void build_kin_neighbours();
    /// Outcross exchange, in outcross_exchange.cpp (ADR-0017, step 8): with
    /// params.outcross, Metropolis-Hastings moves that turn a related group
    /// of members into one outcross of another group (absorb) or an
    /// outcross into a group of its own (release), founders unchanged.
    void update_outcross_exchange(int iteration);
    /// Founder-phase move, in founder_phase.cpp: two clones carried by one
    /// sample exchange their founders at a locus, a Gibbs step over the
    /// two states, for every pair of every sample's clones at every locus.
    void update_founder_phase(int iteration);
    /// The log weight of the founders of `first` and `second` at `locus`
    /// as they stand: their groups' founder prior there (or their tables',
    /// in no group) and the terms of `carriers`.
    double phase_log_weight(int first, int second, int locus,
                            std::vector<int> const &carriers);
    int founder_phase_attempt{0};
    int founder_phase_accept{0};
    std::vector<int> phase_pairs_{};
    /// Group-status move, in group_status.cpp: with descent shares or
    /// sides and no outcrosses, up to status_move_max clones of a related
    /// group take new levels and sides together, by sequential reallocation
    /// from the family step's conditionals (Metropolis-Hastings), founders
    /// and groups unchanged; one attempt per group of two or more clones.
    void update_group_status(int iteration);
    static constexpr int status_move_max = 4;
    int group_status_attempt{0};
    int group_status_accept{0};
    int outcross_absorb_attempt{0};
    int outcross_absorb_accept{0};
    int outcross_release_attempt{0};
    int outcross_release_accept{0};

   private:
    struct KinShift
    {
        int site;
        int locus;
        int allele;
        double amount;
    };
    struct FieldSave
    {
        struct Entry
        {
            int locus;
            int allele;
            std::vector<double> g;
            std::vector<double> precision_g;
            double quad;
            double term;
        };
        struct Table
        {
            int site;
            int locus;
            std::vector<double> log_table;
            std::vector<float> table;
        };
        std::vector<Entry> entries;
        std::vector<Table> tables;
        double prior{0.0};
        bool saved{false};  // set by shift_site_field; restore needs it
    };
    bool carries(int sample, int clone) const;
    int slot_capacity(int sample) const;
    /// Shift entries for clone's founders at site: amount / (samples at site).
    void add_kin_shift(std::vector<KinShift> &shifts, int clone, int site,
                       double amount) const;
    /// Apply the shifts to the field, its cached terms and the tables,
    /// saving what they change; false only on non-finite table values.
    bool shift_site_field(std::vector<KinShift> const &shifts, FieldSave &save);
    void restore_site_field(FieldSave &save);
    /// Forget what is cached from the tables of the sites whose tables
    /// `save` holds: their families' founder terms (family_predictive),
    /// their log tables (kin_log_table) and their copy in origin_tables_.
    void forget_shifted_tables(FieldSave const &save);
    /// log of a site's table, [locus][allele], for the pair kind's
    /// founders at its clone's origin (canonical double log_p).
    std::vector<std::vector<double>> const &kin_log_table(int site);
    /// The samples at the given sites.
    std::vector<int> kin_affected(std::vector<int> sites) const;
    /// What an attempt changes of the clone state, so that a rejected one
    /// puts it back: the per-clone and per-family vectors whole, and of
    /// the per-sample and per-clone rows only the samples whose clones
    /// change and the clones it claims.
    struct KinSave
    {
        std::vector<CloneMeta> clones;
        std::vector<FamilyMeta> families;
        std::vector<std::pair<int, std::vector<int>>> carried;   // by sample
        std::vector<std::pair<int, std::vector<int>>> founders;  // by clone
        std::size_t num_clones;
    };
    /// Start an attempt that changes the clones of `samples`: saves the
    /// state and clears kin_founder_change_.
    KinSave begin_kin_proposal(std::vector<int> const &samples);
    /// claim_clone_id, with the claimed id's founders saved.
    int kin_claim_clone(KinSave &save, int population);

    void restore_kin_state(KinSave save);
    /// The founder prior through an attempt. kin_founder_prior_ is its sum
    /// at each locus (founder_prior_sum) in the current state, taken as
    /// update_kin_tables starts and kept through accepted attempts. An
    /// attempt adds to kin_founder_change_ the terms of the families and
    /// clones it changes, less before the change and plus after, so that a
    /// proposal's founder prior is the sum plus the change; with a table
    /// shift, which changes every family at the site, it is summed afresh.
    void kin_family_founder_change(int family, double sign);
    /// The same for a clone's own term: its family's, or its table's in none.
    void kin_clone_founder_change(int clone, double sign);
    std::vector<double> kin_founder_prior_{};
    std::vector<double> kin_founder_change_{};
    std::vector<double> kin_founder_proposed_{};
    bool accept_kin_proposal(std::vector<int> const &affected,
                             std::vector<int> const &slot_samples, KinSave saved,
                             FieldSave &field, double log_q_ratio);
    void reject_kin_shift(KinSave saved, FieldSave &field);
    void kin_carrier_attempt();
    void kin_member_attempt();
    void kin_pair_attempt();
    /// log q of clone's founders drawn from family's predictive times the
    /// sample's row (clone left out of both); draws them if draw.
    double kin_member_founders(int sample, int family, int clone, bool draw);
    /// The sample's clones carried by it alone in family.
    std::vector<int> kin_alone_in(int sample, int family) const;
    double kin_partner_log_prob(int i, int j) const;
    /// The chance of j as i's partner when drawn without the list.
    double kin_partner_log_prob_drawn(int i, int j) const;
    double kin_pair_log_prob(int i, int j) const;
    int kin_draw_partner(int i);
    std::vector<std::vector<int>> kin_neighbours_{};
    bool kin_neighbour_of(int i, int j) const;
    /// What sample i may join through neighbour k: the clones k carries
    /// that i may carry (kin_neighbour_clones), or the related groups of
    /// k's clones (kin_neighbour_families).
    std::vector<int> kin_neighbour_clones(int i, int k) const;
    std::vector<int> kin_neighbour_families(int k) const;
    /// Clones with two carriers, alone in their family or in none.
    std::vector<int> kin_pair_clones() const;
    /// log q of clone's origin (free origins) and founders given samples i
    /// and j's rows (clone left out); draws them if draw.
    double kin_pair_founders(int i, int j, int clone, bool draw);
    void kin_sib_attempt();
    /// Related groups of two clones, each carried by one sample, two samples.
    std::vector<int> kin_sib_families() const;
    /// log q of clones ci and cj's origin (free origins) and founders, the
    /// pair (i, j)'s with i < j, as one new family given i and j's rows
    /// (both clones left out); draws them if draw.
    double kin_sib_founders(int i, int j, int ci, int cj, int family, bool draw);
    /// The outcross exchange's two directions, one attempt each.
    void outcross_absorb();
    void outcross_release();
    /// Related groups an absorb may take whole: two or more clones, every
    /// one a member (descent level 0). Reads family_members_.
    std::vector<int> outcross_absorbable() const;
    /// Outcrosses a release may make a group of their own: each block's id
    /// and family, where the family holds a clone outside the block.
    std::vector<std::pair<int, int>> outcross_releasable() const;
    /// The absorb's weight of each group that `family` (its clones
    /// `members`, all members) may join as one new outcross, into
    /// outcross_weights_ by group id in outcross_targets_: the target's
    /// terms that depend on the group, which are its founders' mass with
    /// the outcross over its mass without, its share of the family
    /// partition's prior and its partial members' blocks' prior. Returns
    /// their log sum, -inf with no such group. Reads family_members_ and
    /// the family predictives' founder terms.
    double outcross_absorb_log_weights(int family, std::vector<int> const &members);
    std::vector<int> outcross_targets_{};
    std::vector<double> outcross_weights_{};
    std::vector<int> outcross_joined_{};
    /// With free origins, the origin of `members` as a related group of
    /// their own (`family`, every one a member), from its conditional given
    /// their founders: each site's weight into origin_weights_ (as
    /// origin_log_mass), returning their log sum.
    double outcross_origin_log_mass(int family, std::vector<int> const &members);
    /// With two origins, the outsider origin of `members` (all members of
    /// a group of their own) as one new outcross of group `target`: each
    /// site's log weight, its prior given the target's origin and the
    /// target's founders' mass with the outcross, into outsider_weights_;
    /// returns their log sum. Reads family_members_.
    double outcross_outsider_log_weights(int target, std::vector<int> const &members);
    /// With sides, the side of `members` as one new outcross of group
    /// `target` at outsider origin `outsider` (two origins; else unused):
    /// each side's prior times the target's founders' mass with the
    /// outcross there, into outcross_side_weights_; returns their log sum.
    /// The absorb draws the side from them, after its target and outsider
    /// origin, which it weighs with the outcross at side *.
    double outcross_side_log_weights(int target, std::vector<int> const &members,
                                     int outsider);
    std::array<double, num_parent_sides> outcross_side_weights_{};
    std::vector<CloneMeta> outcross_saved_clones_{};

   public:
    bool force_accept_{false};
    /// The last split-merge decision's log ratio, for the round-trip probe.
    double last_split_merge_log_ratio_{0.0};

    // Latent Genotypes
    std::vector<std::vector<std::vector<int>>> latent_genotypes_old{};
    std::vector<std::vector<std::vector<int>>> latent_genotypes_new{};

    // COI. mean_coi has one entry, or one per population with
    // params.population_coi; coi_mean(i) is the one sample i's COI is drawn
    // under.
    std::vector<int> m{};
    std::vector<int> m_accept{};
    // Accepted per-locus latent-genotype proposals, per sample.
    std::vector<int> latent_accept{};
    std::vector<int> latent_prop_{};
    std::vector<float> mean_coi{};
    std::vector<float> mean_coi_var{};
    std::vector<int> mean_coi_accept{};
    std::vector<float> mean_coi_hyper_prior_old{};
    std::vector<float> mean_coi_hyper_prior_new{};
    int num_coi_groups() const
    {
        return params.population_coi ? params.num_populations : 1;
    }
    int coi_group(int sample) const
    {
        return params.population_coi ? z[sample] : 0;
    }
    float coi_mean(int sample) const
    {
        return mean_coi[coi_group(sample)];
    }
    double sample_effective_coi(int sample) const
    {
        if (m[sample] <= 1)
        {
            return 1.0;
        }
        if (!params.allow_relatedness || params.co_transmission)
        {
            return sample_law(sample).effective_coi();
        }
        // Each clone's strain is a lineage of its own; the other strains
        // add one each with probability 1 - r.
        const int base = lineage_base(sample);
        return static_cast<double>(base) +
               (m[sample] - base) * (1.0 - static_cast<double>(r[sample]));
    }
    /// Samples whose COI is drawn under mean_coi[group].
    std::vector<int> const &coi_group_members(int group) const;
    // COI means live on (min_mean_coi, max_coi); the split-merge proposals
    // for a population's mean are truncated there.
    float log_mean_coi_prior_density(float x);
    float split_mean_coi_shape(std::vector<int> const &members) const;
    float split_mean_coi_scale(std::vector<int> const &members) const;

    // Relatedness, derived from m and the effective COI
    // e = b + (m - b)(1 - r), b = lineage_base, by update_eff_coi; proposed
    // directly only by update_samples. With params.co_transmission it is not a
    // parameter: it is written from (J, B, psi) after every move as the
    // relatedness a COI of J + B would need to give the same effective COI, for
    // reporting only, and nothing reads it.
    std::vector<float> r{};
    std::vector<float> r_var{};

    // Co-transmission model (ADR-0009), all unused unless
    // params.co_transmission. m holds J, the number of inoculations.
    // Co-transmitting inoculations per sample.
    std::vector<int> b{};
    // Co-transmission fraction per population; omega_group(i) is the one
    // sample i's B is drawn under. Exact Gibbs from its Beta prior.
    std::vector<float> omega{};
    std::vector<float> omega_var{};
    std::vector<int> omega_accept{};
    // Probability a co-transmitting inoculation shows a second lineage at a
    // locus. One scalar shared by every sample.
    float psi{0.0f};
    float psi_var{1.0f};
    int psi_accept{0};
    // Grids at a proposed psi, one per sample, adopted on acceptance.
    std::vector<JbTerms> jb_scratch_{};
    // Per-sample copy of the scaled per-locus factors f_l(d) the (J, B)
    // grid was built from (flattened locus-major, max_coi wide), so that
    // the psi update can evaluate its likelihood without recomputing them.
    // Current from update_jb until the latents or tables next move (or the
    // carried clones' founders or the founder mismatch rate, which ecoi_f_
    // also reads; co-transmission excludes clone sharing).
    std::vector<std::vector<float>> psi_factors_{};
    /// Sum over samples and loci of log sum_d P(d | J_i, B_i, psi) f_il(d)
    /// from the cached factors, up to a psi-independent constant.
    double psi_log_likelihood(float psi_value);
    /// Log target of the psi slice sampler on the logit scale.
    double psi_log_target(double logit_psi);
    /// The within-host model as the likelihood sees it: everything that
    /// reads a sample's COI, relatedness or co-transmission state goes
    /// through here, so that the three models differ in this one function
    /// and nowhere else (design doc §2c).
    LineageLaw sample_law(int sample) const
    {
        if (params.co_transmission)
        {
            return LineageLaw::co_transmission(m[sample], b[sample], psi);
        }
        if (!params.allow_relatedness)
        {
            return LineageLaw::independent_strains(m[sample]);
        }
        return LineageLaw::related_strains(m[sample], r[sample]);
    }
    /// Relatedness implied by (J, B, psi), for reporting: what r a COI of
    /// J + B would need to reach the same effective COI. Exactly 1 - psi
    /// at J = 1, where the model is master's.
    float implied_relatedness(int sample) const
    {
        const LineageLaw law = sample_law(sample);
        const int strains = law.max_lineages();
        if (strains <= 1)
        {
            return 0.0f;
        }
        return static_cast<float>(1.0 - (law.effective_coi() - 1.0) /
                                            (strains - 1));
    }
    int omega_group(int sample) const
    {
        return params.num_populations > 1 ? z[sample] : 0;
    }

    // Effective COI move (update_eff_coi): logit random-walk variance and
    // acceptances per sample.
    std::vector<int> eff_coi_accept{};
    std::vector<float> eff_coi_var{};

    // Allele Frequencies, indexed [population][locus][allele].
    // Canonical state is double log_p (normalized via log-sum-exp = 0);
    // p is the derived linear float view synced via sync_p_* helpers.
    std::vector<std::vector<std::vector<double>>> log_p{};
    std::vector<std::vector<std::vector<float>>> p{};
    std::vector<float> prop_p{};
    std::vector<std::vector<std::vector<float>>> p_prop_var{};
    std::vector<std::vector<std::vector<int>>> p_accept{};
    std::vector<std::vector<std::vector<int>>> p_attempt{};

    // Correlated allele frequencies (F-model), active when
    // num_populations > 1: p[k][l] ~ Dirichlet(offset + theta_k * p_anc[l])
    // with theta_k = (1 - drift[k]) / drift[k] and offset
    // params.ancestral_offset (0 by default, Falush et al.'s form).
    // Ancestral table, indexed [locus][allele]. Canonical state is double
    // log_p_anc; p_anc is the derived linear float view. Initialised at the
    // pooled observed allele frequencies; sampled under a flat Dirichlet prior
    // when params.sample_ancestral, otherwise fixed. See initialize_p.
    std::vector<std::vector<double>> log_p_anc{};
    std::vector<std::vector<float>> p_anc{};
    std::vector<std::vector<float>> p_anc_var{};
    std::vector<std::vector<int>> p_anc_accept{};
    std::vector<std::vector<int>> p_anc_attempt{};
    // Drift per population, in (0, 1)
    std::vector<float> drift{};
    std::vector<float> drift_var{};
    std::vector<int> drift_accept{};
    // Beta(drift_a, drift_b) prior on each drift. Fixed at
    // params.drift_alpha/beta, or with params.hierarchical_drift sampled
    // through mean mu = a / (a + b) ~ Uniform(0, 1) and concentration
    // kappa = a + b ~ Gamma(shape 2, scale 10), with drift_alpha/beta as
    // the starting point.
    float drift_a{1.0f};
    float drift_b{1.0f};
    float drift_mean_var{1.0f};
    float drift_conc_var{1.0f};
    int drift_mean_accept{0};
    int drift_conc_accept{0};
    // log hyperprior of (mu, kappa); 0 when fixed
    float drift_hyper_prior_new{0.0f};
    // log Dirichlet(log_p[k][l] | offset + theta_k p_anc[l]), indexed [population][locus]
    std::vector<std::vector<double>> p_prior_new{};
    std::vector<std::vector<double>> p_prior_old{};
    // log Beta(drift[k] | drift_alpha, drift_beta), indexed [population]
    std::vector<float> drift_prior_new{};
    std::vector<float> drift_prior_old{};

    // Population structure
    // Label per sample, in [0, num_populations)
    std::vector<int> z{};
    // Mixing weights, indexed [population]. Canonical state is double log_pi;
    // pi is the derived linear float view.
    std::vector<double> log_pi{};
    std::vector<float> pi{};
    // Rao-Blackwellized P(z_i = k | rest) from the most recent label update,
    // indexed [sample][population]. All ones when num_populations == 1.
    std::vector<std::vector<float>> membership{};
    float population_prior_new = 0.0f;
    float population_prior_old = 0.0f;

    // Epsilon Positive
    // float eps_pos;
    std::vector<float> eps_pos{};
    std::vector<int> eps_pos_accept{};
    std::vector<float> eps_pos_var{};

    // Epsilon Negative
    // float eps_neg;
    std::vector<float> eps_neg{};
    std::vector<int> eps_neg_accept{};
    std::vector<float> eps_neg_var{};

    // The count model's parameters (within-host evenness); null under
    // presence/absence.
    const WithinHostEvenness *evenness() const
    {
        return obs_.has_evenness() ? &obs_.evenness() : nullptr;
    }

    // Pre-PCR template biomass state (ADR-0030); null when disabled.
    const TemplateBiomass *biomass_state() const
    {
        return obs_.has_biomass() ? &obs_.biomass_state() : nullptr;
    }

    // Density-aware eps_pos hierarchy (ADR-0030); null when disabled.
    const EpsPosHierarchy *eps_pos_hier() const
    {
        return obs_.has_eps_pos_hier() ? &obs_.eps_pos_hier() : nullptr;
    }

    std::vector<int> sample_accept{};

    /// Exact conditional latent-genotype draw via backward DP when
    /// params.marginalize_latents is true (for record_latent_genotypes = TRUE).
    /// Stateless RNG seeded from (params.seed, iteration, sample, locus) so
    /// recording never perturbs the MCMC stream and is bit-identical across
    /// checkpoint reloads.
    void sample_conditional_latent_genotype(int sample, int locus,
                                            long long iteration,
                                            std::vector<int> &out) const;

    Chain(GenotypingData genotyping_data, Parameters params, float temp,
          std::uint32_t seed);
    void update_m(int iteration);
    /// Independence MH on one locus's latent genotype at a time, with the
    /// COI, error rates and everything else fixed. The joint moves redraw
    /// every locus of a sample at once and accept rarely, so without this
    /// the latents of a sample can sit at their initial draw for the whole
    /// run and whatever the initial draw got wrong shows up in the COI.
    void update_latent_genotypes(int iteration);
    /// Sum over the sample's loci of the log density under which the
    /// latent-genotype proposal would draw the current latents at the
    /// current lineage bound and error rates: the reverse-proposal term of
    /// the joint moves on (COI, latents). Evaluated at move time because
    /// other moves change the bound and the rates with the latents fixed.
    float latent_reverse_log_density(int sample, int lo_bound);
    /// The latent-genotype proposal at a sample and locus, and its density:
    /// the founder-aware one (founder_latent_proposal.h), which is the
    /// observation model's for a sample carrying no shared clones. In
    /// clone_sharing.cpp.
    float sample_latent_proposal(int sample, int locus, int bound,
                                 SampleErrorState const &state,
                                 std::vector<int> &latent);
    float latent_proposal_log_density(int sample, int locus, int bound,
                                      SampleErrorState const &state,
                                      std::vector<int> const &latent);
    // Observed allele count at [sample * num_loci + locus]; the joint moves
    // decide which loci to redraw from it.
    std::vector<int> observed_count_{};
    /// Whether a joint move from one lineage bound to another redraws this
    /// locus: only where the observation reaches the smaller bound could
    /// the current latents be short of alleles the new bound admits, or
    /// carry more than it allows. Elsewhere the latents are kept, which is
    /// a symmetric (identity) proposal, so the set depends on the data and
    /// the two bounds alone and the move stays reversible. Redrawing every
    /// locus made the joint moves accept a few percent of the time and
    /// left B trapped: no third allele can enter under bound J + B = 2,
    /// and without one the grid will not raise B.
    bool redraw_locus(int sample, int locus, int lo_bound) const
    {
        return !genotyping_data.is_missing(locus, sample) and
               observed_count_[sample * genotyping_data.num_loci + locus] >=
                   lo_bound;
    }
    /// MH move on a sample's effective COI with m summed out, followed by an
    /// exact draw of m given the new value; replaces separate moves on r and
    /// on (m, r). See the definition for the derivation.
    void update_eff_coi(int iteration);
    /// Exact Gibbs draw of every sample's (J, B) over the enumerated grid,
    /// against the same per-locus factors the eff-COI move builds. Replaces
    /// update_eff_coi under params.co_transmission.
    void update_jb(int iteration);
    /// Exact Gibbs draw of each population's co-transmission fraction from
    /// Beta(a + sum B, b + sum (J - B)) over its members.
    /// Collapsed MH on omega_k with (J, B) summed out over the grid and
    /// redrawn on acceptance, then exact Gibbs from the Beta conditional.
    /// Gibbs alone walks the omega-B ridge a step at a time (an
    /// autocorrelation time of over a hundred sweeps on sixty samples);
    /// the collapsed move jumps along it.
    void update_omega(int iteration);
    /// MH on the shared psi against the full likelihood; psi enters every
    /// sample's law, so there is nothing cheaper to condition on.
    void update_psi(int iteration);
    void update_p(int iteration);
    void update_eps(int iteration);
    void update_eps_pos(int iteration);
    void update_eps_neg(int iteration);
    void update_kappa(int iteration);
    // Conjugate draws for the lognormal hierarchy's mean and scale.
    void update_kappa_hyper();
    // Per-sample log-scale RW update for template biomass B_i (ADR-0030) and
    // exact conjugate Gibbs for per-batch log_alpha_B.
    void update_biomass(int iteration);
    void update_biomass_hyper();
    // Exact Schur-complement conjugate Gibbs for the density-aware eps_pos
    // hierarchy (mu_b, beta, sigma) (ADR-0030).
    void update_eps_pos_hyper();
    /// Dense-mass NUTS for per-sample observation parameters
    /// (logit false-positive rate, logit false-negative rate, optional log
    /// within-host evenness, optional log template biomass), followed by exact
    /// conjugate Gibbs updates for active observation hierarchies.
    void update_within_host_count_nuts(int iteration);

    // Primary state of per-sample read-count NUTS blocks (serialized in
    // checkpoint.cpp when params.count_observation and
    // params.within_host_use_nuts are active).
    std::vector<block_nuts::BlockNutsState> count_sample_nuts_{};

    void update_samples(int iteration);
    void update_mean_coi(int iteration);
    /// Gibbs or Metropolized update of every sample's population label.
    /// `adapt_schedule` is true during burn-in (when label_gibbs_auto adapts
    /// between Gibbs and Metropolized cadences) and false during sampling
    /// (which freezes the schedule).
    void update_z(int iteration, bool adapt_schedule);
    /// Gibbs pass over every label against all K tables; sets membership to
    /// the conditional probabilities. With label_gibbs_auto it also
    /// accumulates, for the state it leaves, the expected number of label
    /// switches a Gibbs pass and a Metropolized pass would each make next.
    void update_z_gibbs(int iteration = 0);
    /// One Metropolized move per sample: k' ~ pi, the transmission term
    /// evaluated under k' only; sets membership to the label.
    void update_z_mh(int iteration = 0);
    /// The Metropolized label move's log ratio for sample i moving to
    /// k_new, less the proposal's pi terms. Leaves the per-locus
    /// transmission terms under k_new in z_tx_scratch_[0] and the
    /// observation terms in z_obs_scratch_.
    double label_mh_log_ratio(int i, int k_new);
    /// The population parameters in force: the mean COI under
    /// population_coi, the co-transmission fraction under co_transmission.
    std::vector<PopulationParameter const *> population_parameters_{};
    /// The prior terms of sample i that depend on its label, were it k:
    /// each population parameter's member term under k's value.
    double label_log_prior(int i, int k);
    /// Rewrites and saves those terms' slots once sample i's label has
    /// changed.
    void commit_label_prior(int i);
    int label_accept = 0;
    int label_attempt = 0;

    /// Adaptive choice of label sweep (label_gibbs_auto). Both kernels'
    /// expected switches per pass are read off each Gibbs pass; costs are
    /// counted in transmission-process evaluations (plus a fraction per
    /// observation-likelihood call) so that the decision, and so the draws,
    /// are reproducible under a seed. The velocity of a schedule is
    /// switches per unit cost of the whole sweep. It is a ratio of linear
    /// functions of the Gibbs fraction, so the best schedule is an endpoint:
    /// Gibbs every sweep, or the Metropolized move with a Gibbs pass every
    /// label_mh_cadence sweeps (the memberships and these estimates need
    /// it). The schedule moves Uninitialized -> Adapting once Gibbs,
    /// Metropolized, and inter-sweep costs have each been observed during
    /// burn-in, and -> Frozen when sampling starts.
    struct LabelSchedule
    {
        enum class Stage
        {
            Uninitialized,
            Adapting,
            Frozen,
        };

        Stage stage = Stage::Uninitialized;
        bool use_mh = false;
        // Exponential moving averages (NaN until first observed, for reporting).
        double switches_gibbs = std::numeric_limits<double>::quiet_NaN();
        double switches_mh = std::numeric_limits<double>::quiet_NaN();
        double cost_gibbs = std::numeric_limits<double>::quiet_NaN();
        double cost_mh = std::numeric_limits<double>::quiet_NaN();
        double cost_other = std::numeric_limits<double>::quiet_NaN();
        // Last decision's velocities, for reporting.
        double velocity_gibbs = std::numeric_limits<double>::quiet_NaN();
        double velocity_mixed = std::numeric_limits<double>::quiet_NaN();
        // Which EMA groups have at least one observation.
        bool has_sweep_mark = false;
        bool has_gibbs_stats = false;
        bool has_mh_stats = false;
        bool has_other_stats = false;
        // Bookkeeping across sweeps.
        long long sweep_mark = 0;
        long long last_label_tx = 0;
        // Accumulators for the pass in progress.
        double pass_switches_gibbs = 0.0;
        double pass_switches_mh = 0.0;
        long long pass_obs_evals = 0;

        bool ready_to_adapt() const
        {
            return has_gibbs_stats and has_mh_stats and has_other_stats;
        }

        void freeze() { stage = Stage::Frozen; }

        void advance_stage()
        {
            if (stage == Stage::Uninitialized and ready_to_adapt())
            {
                stage = Stage::Adapting;
            }
        }
    };
    LabelSchedule label_schedule_{};
    static constexpr int label_mh_cadence = 10;
    /// The Gibbs cadence in force after burn-in: 1, label_mh_cadence, or
    /// the fixed label_gibbs_interval.
    int label_gibbs_interval_used() const;
    void decide_label_schedule();
    // Transmission-process evaluations so far; the cost unit.
    long long tx_evals_ = 0;
    /// Gibbs update of the mixing weights given the labels.
    void update_pi(int iteration);
    /// True when the correlated allele-frequency prior is in effect.
    bool uses_f_model() const
    {
        return params.num_populations > 1 and !params.site_field;
    }
    /// The site field's state (params.site_field).
    SiteField const &site_field() const { return site_field_; }
    /// One split-merge proposal on the labels (K > 1 only).
    void update_split_merge(int iteration);
    int split_attempt = 0;
    int split_accept = 0;
    /// Splits chosen when no population was empty, so nothing was proposed.
    /// Persistently large relative to split_attempt means every population
    /// is occupied and num_populations is the binding constraint.
    int split_blocked = 0;
    int merge_attempt = 0;
    int merge_accept = 0;
    /// Logit random-walk update of each population's drift (F-model only).
    void update_drift(int iteration);
    /// MH updates of the drift prior's mean and concentration given the
    /// occupied populations' drifts (F-model with params.hierarchical_drift
    /// only). Empty populations are redrawn from the updated prior.
    void update_drift_hyper(int iteration);
    void calculate_drift_hyper_prior();
    /// log Beta(f | a, b) truncated to the drift bounds.
    float log_drift_density(float f, float a, float b);
    /// A drift drawn from its prior, Beta(drift_a, drift_b) truncated to
    /// the drift bounds.
    float sample_drift_prior();
    /// Logit random-walk update of the ancestral table, one allele at a time
    /// (F-model with params.sample_ancestral only).
    void update_p_anc(int iteration);
    void initialize_parameters();
    double get_llik();
    double get_prior();
    double get_posterior();
    float get_llik(int sample);
    float get_prior(int sample);
    float get_posterior(int sample);

    /// First non-finite genotyping term as 1-based (sample, locus).
    /// Returns false if every genotyping term is finite.
    bool first_nonfinite_genotyping_term(int &sample_1based,
                                         int &locus_1based) const;

    /// Append counts of non-finite prior terms into `counts` (secondary signal).
    void collect_nonfinite_prior_terms(
        std::map<std::string, int> &counts) const;

    void set_llik(float llik);
    /// Recompute the running likelihood and prior totals from their arrays
    /// and take them as the accepted state. Call between sweeps, when every
    /// move has been accepted or restored.
    void resync_totals();
    void set_temp(float temp);
    float get_temp();
    /// Reseed the chain's PRNG engine and clear carried distribution state.
    void reseed(std::uint32_t seed)
    {
        chain_seed_ = seed;
        sampler.eng.seed(seed);
        sampler.reset_carried_state();
    }

    /// Save and load primary state, and rebuild every derived cache from it.
    Rcpp::List save_state() const;
    void load_state(Rcpp::List state);
    void canonicalize();
};

#endif  // CHAIN_H_
