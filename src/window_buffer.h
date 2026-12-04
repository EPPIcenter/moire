#pragma once

#ifndef WINDOW_BUFFER_H_
#define WINDOW_BUFFER_H_

#include "parameters.h"

#include <Rcpp.h>

#include <cstdint>
#include <map>
#include <string>
#include <vector>

class Chain;
class GenotypingData;
class MCMC;

/// Model flags governing the active subset of canonical samplers in
/// structure/samplers.parquet and acceptance/.
struct SamplerFlags
{
    int num_populations = 1;
    bool clone_sharing = false;
    bool kin_table_moves = false;
    bool clone_families = false;
    bool count_observation = false;
    bool biomass_dropout = false;
    bool site_field = false;
    bool outcross = false;
    bool co_transmission = false;

    static SamplerFlags from_parameters(const Parameters &params);
    static SamplerFlags from_r_list(const Rcpp::List &args);
};

/// Descriptor for one canonical sampler in structure/samplers.parquet and
/// acceptance/.
struct SamplerSpec
{
    const char *id;
    const char *type;
    const char *target;
    bool has_proposed;
    std::int64_t (*read_accepted)(const Chain &);
    std::int64_t (*read_proposed)(const Chain &);
};

/// Returns the active canonical samplers for the given model flags.
std::vector<SamplerSpec> active_samplers(const SamplerFlags &flags);

/// One-Window flat column buffer for MCMCDriver::SinkMode::Window.
/// Holds only pure C++ storage during stepping and materialises R vectors in
/// take_tables() / take_events() on Window close, then clears.
class WindowBuffer
{
   public:
    WindowBuffer(const Parameters &params, const GenotypingData &data);

    /// Prepare buffers for a new Window: clear any leftover rows, snapshot
    /// cumulative acceptance counters, and zero Window-scoped swap counters.
    void begin_window(const MCMC &mcmc);

    /// Current 1-based global sweep index (used by hooks such as adapt_temp).
    void set_current_iteration(int iteration) { current_iteration_ = iteration; }
    int current_iteration() const { return current_iteration_; }

    /// Record one thinned sweep. Heavy traces are recorded only when
    /// `is_sampling` is true.
    void record_sweep(const MCMC &mcmc, int iteration, bool is_sampling);

    /// Accumulate one parallel-tempering swap proposal on adjacent pair `pair`.
    void record_swap(std::size_t pair, bool accepted, bool record_barrier,
                     double rejection_prob);

    /// Event emitters.
    void emit_clone_formation_ended(int iteration, const Chain &cold);
    void emit_temperatures_adapted(const std::vector<float> &temperatures,
                                   const std::vector<double> &barriers);
    void emit_label_schedule_frozen(int iteration, const Chain &chain);
    void emit_burn_in_ended(const MCMC &mcmc, int iteration);
    void emit_non_finite_value(int iteration, const Chain &cold);

    /// Finalize Window-scoped Block tables (acceptance deltas and swaps).
    /// Call only when at least one sweep completed in the Window.
    void finish_window(const MCMC &mcmc);

    /// Build the named Rcpp::List of non-empty table column lists.
    Rcpp::List take_tables();

    /// Build the Rcpp::List of event records (iteration, type, payload).
    Rcpp::List take_events();

    /// Clear all buffered traces, blocks, and events.
    void clear();

   private:
    struct LabelScheduleSnapshot
    {
        int gibbs_interval = 1;
        bool use_mh = false;
        double velocity_gibbs = 0.0;
        double velocity_mixed = 0.0;
        double switches_gibbs = 0.0;
        double switches_mh = 0.0;
        double cost_gibbs = 0.0;
        double cost_mh = 0.0;
        double cost_other = 0.0;
    };

    struct VariancesSnapshot
    {
        std::vector<std::vector<std::vector<float>>> allele_freq_var;
        std::vector<float> eps_neg_var;
        std::vector<float> eps_pos_var;
        std::vector<float> r_var;
        std::vector<float> eff_coi_var;
        std::vector<float> mean_coi_var;
        std::vector<float> drift_var;
        bool has_founder_mismatch = false;
        float founder_mismatch_var = 0.0f;
        bool has_group_drift = false;
        float group_drift_var = 0.0f;
    };

    struct EventRecord
    {
        enum class Kind
        {
            CloneFormationEnded,
            TemperaturesAdapted,
            LabelScheduleFrozen,
            BurnInEnded,
            NonFiniteValue,
        };

        Kind kind;
        int iteration = 0;

        // CloneFormationEnded
        int num_clones = 0;
        int filled_slots = 0;

        // TemperaturesAdapted / BurnInEnded
        std::vector<double> temperatures;
        std::vector<double> barriers;

        // LabelScheduleFrozen
        LabelScheduleSnapshot frozen_schedule;

        // BurnInEnded
        std::vector<LabelScheduleSnapshot> burn_in_schedules;
        std::vector<VariancesSnapshot> burn_in_variances;

        // NonFiniteValue
        int sample_idx = 0;
        int locus_idx = 0;
        std::map<std::string, int> prior_counts;
    };

    void record_run_scalars(const Chain &cold, double iter);
    void record_samples(const Chain &cold, double iter);
    void record_batches(const Chain &cold, double iter);
    void record_populations(const Chain &cold, double iter);
    void record_population_membership(const Chain &cold, double iter);
    void record_allele_frequencies(const Chain &cold, double iter);
    void record_ancestral_frequencies(const Chain &cold, double iter);
    void record_clones(const Chain &cold, double iter, bool is_sampling);
    void record_latent_genotypes(const Chain &cold, double iter);
    void record_chains(const MCMC &mcmc, double iter);

    // Fixed model/data configuration for this driver.
    int num_populations_ = 1;
    std::size_t num_samples_ = 0;
    std::size_t num_loci_ = 0;
    std::size_t num_pt_chains_ = 1;
    std::vector<int> num_alleles_{};
    float parent_mismatch_rate_ = 0.0f;

    bool uses_f_model_ = false;
    bool has_hierarchical_drift_ = false;
    bool has_ancestral_freqs_ = false;
    bool has_site_field_ = false;
    bool has_relatedness_ = false;
    bool has_unlabelled_pops_ = false;
    bool has_pop_weight_ = false;
    bool has_pop_drift_ = false;
    bool has_pop_coi_ = false;
    bool has_co_transmission_ = false;
    bool has_populations_table_ = false;
    bool has_count_observation_ = false;
    bool has_biomass_dropout_ = false;
    bool has_biomass_calibration_ = false;
    bool has_eps_pos_density_ = false;
    bool has_batches_table_ = false;
    int num_batches_ = 1;
    bool has_clone_sharing_ = false;
    bool has_clone_families_ = false;
    bool has_group_drift_ = false;
    bool has_likeness_ = false;
    bool has_descent_share_ = false;
    bool has_parent_sides_ = false;
    bool has_free_origin_ = false;
    bool has_outsider_local_rate_ = false;
    bool has_outcross_ = false;
    bool has_record_latent_ = false;
    bool has_pt_ = false;

    std::vector<SamplerSpec> samplers_{};
    int current_iteration_ = 0;

    // Baseline cumulative acceptance counts at start of the current Window:
    // indexed [tempered_chain * samplers_.size() + sampler_idx].
    std::vector<std::int64_t> accept_start_{};
    std::vector<std::int64_t> propose_start_{};

    // Window-scoped swap accumulators (length num_pt_chains_ - 1 when has_pt_).
    std::vector<std::int64_t> swap_accepted_{};
    std::vector<std::int64_t> swap_attempted_{};
    std::vector<double> swap_barrier_sum_{};
    std::vector<std::int64_t> swap_barrier_count_{};

    // ---- Table 1: run_scalars ----
    std::vector<double> rs_iter_{};
    std::vector<float> rs_likelihood_{};
    std::vector<float> rs_prior_{};
    std::vector<float> rs_posterior_{};
    std::vector<float> rs_lam_coi_{};
    std::vector<float> rs_drift_mean_{};
    std::vector<float> rs_drift_conc_{};
    std::vector<double> rs_sf_var_{};
    std::vector<double> rs_sf_len_{};
    std::vector<double> rs_sf_nugget_{};
    std::vector<float> rs_clone_fill_{};
    std::vector<float> rs_clone_conc_{};
    std::vector<float> rs_founder_mismatch_{};
    std::vector<float> rs_family_joining_{};
    std::vector<float> rs_group_drift_{};
    std::vector<double> rs_partial_member_rate_{};
    std::vector<double> rs_member_side_rate_{};
    std::vector<double> rs_partial_side_rate_{};
    std::vector<double> rs_outsider_local_rate_{};
    std::vector<float> rs_evenness_mu_{};
    std::vector<float> rs_evenness_sigma_{};
    std::vector<float> rs_eps_pos_slope_{};
    std::vector<float> rs_eps_pos_sigma_{};
    std::vector<float> rs_ct_duplication_{};

    // ---- Table 2: samples ----
    std::vector<double> smp_iter_{};
    std::vector<int> smp_idx_{};
    std::vector<int> smp_coi_{};
    std::vector<float> smp_relatedness_{};
    std::vector<float> smp_eps_pos_{};
    std::vector<float> smp_eps_neg_{};
    std::vector<int> smp_population_{};
    std::vector<float> smp_evenness_{};
    std::vector<float> smp_biomass_{};
    std::vector<int> smp_co_transmitting_{};

    // ---- Optional table: batches (ADR-0030) ----
    std::vector<double> batch_iter_{};
    std::vector<int> batch_idx_{};
    std::vector<float> batch_biomass_cal_{};
    std::vector<float> batch_eps_pos_mu_{};

    // ---- Table 3: populations ----
    std::vector<double> pop_iter_{};
    std::vector<int> pop_pop_{};
    std::vector<float> pop_weight_{};
    std::vector<float> pop_drift_{};
    std::vector<float> pop_lam_coi_{};
    std::vector<float> pop_ct_fraction_{};

    // ---- Table 4: population_membership ----
    std::vector<double> mem_iter_{};
    std::vector<int> mem_sample_idx_{};
    std::vector<int> mem_population_{};
    std::vector<float> mem_prob_{};

    // ---- Table 5: allele_frequencies ----
    std::vector<double> af_iter_{};
    std::vector<int> af_population_{};
    std::vector<int> af_locus_idx_{};
    std::vector<int> af_allele_idx_{};
    std::vector<float> af_frequency_{};

    // ---- Table 6: ancestral_frequencies ----
    std::vector<double> anc_iter_{};
    std::vector<int> anc_locus_idx_{};
    std::vector<int> anc_allele_idx_{};
    std::vector<float> anc_frequency_{};

    // ---- Table 7: sample_clones ----
    std::vector<double> sc_iter_{};
    std::vector<int> sc_sample_idx_{};
    std::vector<int> sc_clone_id_{};

    // ---- Table 8: clones ----
    std::vector<double> cl_iter_{};
    std::vector<int> cl_clone_id_{};
    std::vector<int> cl_family_id_{};
    std::vector<int> cl_origin_{};
    std::vector<int> cl_outsider_origin_{};
    std::vector<double> cl_descent_share_{};
    std::vector<int> cl_is_partial_{};  // 0/1 -> LogicalVector
    std::vector<int> cl_side_{};
    std::vector<int> cl_outcross_id_{};

    // ---- Table 9: families ----
    std::vector<double> fam_iter_{};
    std::vector<int> fam_family_id_{};
    std::vector<int> fam_origin_{};
    std::vector<double> fam_parent_likeness_{};

    // ---- Table 10: clone_founders ----
    std::vector<double> cf_iter_{};
    std::vector<int> cf_clone_id_{};
    std::vector<int> cf_founders_flat_{};  // num_loci ints per row

    // ---- Table 11: latent_genotypes ----
    std::vector<double> lg_iter_{};
    std::vector<int> lg_sample_idx_{};
    std::vector<int> lg_locus_idx_{};
    std::vector<std::string> lg_alleles_{};

    // ---- Table 12: chains ----
    std::vector<double> ch_iter_{};
    std::vector<double> ch_temp_slot_{};
    std::vector<double> ch_tempered_chain_{};
    std::vector<double> ch_temperature_{};
    std::vector<float> ch_prior_{};
    std::vector<float> ch_likelihood_{};

    // ---- Table 13: acceptance ----
    std::vector<double> acc_tempered_chain_{};
    std::vector<std::string> acc_sampler_{};
    std::vector<double> acc_accepted_{};
    std::vector<double> acc_proposed_{};

    // ---- Table 14: swaps ----
    std::vector<double> sw_pair_{};
    std::vector<double> sw_accepted_{};
    std::vector<double> sw_attempted_{};
    std::vector<double> sw_barrier_{};

    // ---- Events ----
    std::vector<EventRecord> events_{};
};

#endif  // WINDOW_BUFFER_H_
