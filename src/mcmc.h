#pragma once

#ifndef MCMC_H_
#define MCMC_H_

#include "chain.h"
#include "genotyping_data.h"
#include "initialization_diagnostics.h"
#include "parameters.h"
#include "thread_pool.h"

#include <Rcpp.h>
#include <functional>
#include <memory>
#include <numeric>
#include <progress.hpp>

class WindowBuffer;

class MCMC
{
   private:
   public:
    GenotypingData genotyping_data;
    Parameters params;
    Sampler swap_sampler;
    std::unique_ptr<moire_parallel::ThreadPool> thread_pool_{};
    int pool_session_depth_{0};
    std::vector<Chain> chains{};

    void shutdown_pool() noexcept
    {
        if (thread_pool_ != nullptr)
        {
            thread_pool_->shutdown();
        }
    }

    /// RAII guard ensuring `thread_pool_` shuts down cleanly when the
    /// outermost R `.Call` scope exits (normal return or exception), leaving
    /// zero live worker threads for `parallel::mclapply()` forks.
    struct PoolSession
    {
        MCMC *owner;
        explicit PoolSession(MCMC &m) noexcept : owner(&m)
        {
            ++owner->pool_session_depth_;
        }
        ~PoolSession() noexcept
        {
            if (owner != nullptr && --owner->pool_session_depth_ == 0)
            {
                owner->shutdown_pool();
            }
        }
        PoolSession(PoolSession const &) = delete;
        PoolSession &operator=(PoolSession const &) = delete;
    };
    bool initialization_failed = false;
    InitializationDiagnostics initialization_diagnostics{};

    std::vector<std::vector<int>> m_store{};
    // [population][locus][step] -> allele frequency vector
    std::vector<std::vector<std::vector<std::vector<float>>>> p_store{};
    // [sample][step] -> 1-based population label
    std::vector<std::vector<int>> z_store{};
    // [sample][step] -> membership probability vector over populations
    std::vector<std::vector<std::vector<float>>> membership_store{};
    // [step] -> mixing weight vector
    std::vector<std::vector<float>> pi_store{};
    // F-model only. [population][step] -> drift
    std::vector<std::vector<float>> drift_store{};
    // F-model with hierarchical drift only. [step] -> mean, concentration
    std::vector<float> drift_mean_store{};
    std::vector<float> drift_conc_store{};
    // F-model with a sampled ancestral table only. [locus][step] -> table
    std::vector<std::vector<std::vector<float>>> p_anc_store{};
    // Site field only. [step] -> variance, correlation length, nugget.
    std::vector<double> site_field_variance_store{};
    std::vector<double> site_field_length_store{};
    std::vector<double> site_field_nugget_store{};
    std::vector<std::vector<std::vector<std::vector<int>>>> latent_genotypes_store{};
    std::vector<std::vector<float>> data_llik_store{};
    std::vector<std::vector<float>> eps_pos_store{};
    std::vector<std::vector<float>> eps_neg_store{};
    // Within-host evenness, and its hierarchy's mean and scale on the log
    // scale. Empty unless the count observation model is on.
    std::vector<std::vector<float>> kappa_store{};
    std::vector<float> kappa_mu_store{};
    std::vector<float> kappa_sigma_store{};
    // Pre-PCR template biomass and per-batch log calibration intercept
    // (ADR-0030); empty when biomass_dropout is false.
    std::vector<std::vector<float>> template_biomass_store{};
    std::vector<std::vector<float>> biomass_calibration_store{};
    // Density-aware eps_pos hierarchy traces (ADR-0030); empty when disabled.
    std::vector<float> eps_pos_density_slope_store{};
    std::vector<std::vector<float>> eps_pos_hier_mu_store{};
    std::vector<float> eps_pos_hier_sigma_store{};
    std::vector<std::vector<float>> r_store{};
    // Co-transmission model only. [sample][step] co-transmitting
    // inoculations, [population][step] co-transmission fractions, and the
    // shared duplication probability per step.
    std::vector<std::vector<int>> b_store{};
    std::vector<std::vector<float>> omega_store{};
    std::vector<float> psi_store{};
    // Clone sharing only. [sample][step] the 1-based ids of the shared
    // clones carried; [step] each clone's founders (1-based alleles, locus
    // within clone, the clones in id order) and the number of clones; and
    // traces of the clone fill rate, clone concentration and founder
    // mismatch rate. Ids are arbitrary and differ between steps.
    std::vector<std::vector<std::vector<int>>> carried_clones_store{};
    std::vector<std::vector<int>> clone_founders_store{};
    std::vector<int> clone_count_store{};
    std::vector<float> clone_fill_store{};
    std::vector<float> clone_concentration_store{};
    std::vector<float> founder_mismatch_store{};
    std::vector<int> live_clone_ids(Chain const &chain,
                                    std::vector<int> const &ids) const;
    void record_clone_founders(Chain const &chain);
    // Clone families only. [step] each clone's family (1-based, the clones
    // in id order as in clone_founders_store), and traces of the group
    // drift and family joining rate. Family numbers are arbitrary and
    // differ between steps.
    std::vector<std::vector<int>> clone_family_store{};
    // With two parents, [step] each clone's group's parent likeness h, in
    // clone_family_store's order.
    std::vector<std::vector<double>> clone_likeness_store{};
    // With sides, [step] each clone's side (0 for *, 1 or 2), in
    // clone_family_store's order, and the members' and the partial
    // members' side rates.
    std::vector<std::vector<int>> clone_side_store{};
    std::vector<double> member_side_rate_store{};
    std::vector<double> partial_side_rate_store{};
    std::vector<std::vector<double>> clone_descent_store{};
    // [step] 1 for each partial member (a clone at a level above 0, in an
    // outcross or not), 0 for a member, so a reader need not tell them
    // apart by share (model review, H1).
    std::vector<std::vector<int>> clone_partial_store{};
    std::vector<double> partial_member_rate_store{};
    // With outcrosses, [step] each clone's outcross (0 for none), as
    // record_clone_families numbers them.
    std::vector<std::vector<int>> clone_outcross_store{};
    std::vector<std::vector<int>> clone_origin_store{};
    // With free origins, [step] each clone's outsider origin (1-based
    // site), in clone_origin_store's order, and with descent shares the
    // outsider local rate psi.
    std::vector<std::vector<int>> clone_outsider_store{};
    std::vector<double> outsider_local_rate_store{};
    std::vector<float> group_drift_store{};
    std::vector<float> family_joining_store{};
    void record_clone_families(Chain const &chain);
    // [group][step]: one group, or one per population with population_coi.
    std::vector<std::vector<float>> mean_coi_store{};
    std::vector<int> swap_store{};

    std::vector<float> llik_burnin{};
    std::vector<float> llik_sample{};
    std::vector<float> prior_burnin{};
    std::vector<float> prior_sample{};
    std::vector<float> posterior_burnin{};
    std::vector<float> posterior_sample{};

    std::vector<size_t> swap_indices{};
    std::vector<size_t> swap_acceptances{};
    std::vector<float> swap_barriers{};
    std::vector<float> temp_gradient{};
    size_t num_swaps = 0;
    bool even_swap = true;

    // Non-owning window-buffer sink (set by MCMCDriver when sink == Window).
    WindowBuffer *window_buffer_ = nullptr;
    void set_window_buffer(WindowBuffer *buf) { window_buffer_ = buf; }

    /// Phase of the sampler driving a sweep: clone formation holds related
    /// groups while shared clones form; burn-in runs every layer and adapts
    /// the label schedule; sampling freezes the label schedule.
    enum class SweepPhase
    {
        CloneFormation,
        Burnin,
        Sampling,
    };

    /// Parallel-tempering swap mode: pre-adapt burn-in leaves barriers and
    /// acceptances untouched; adaptive burn-in accumulates communication
    /// barriers; sampling records swap acceptances.
    enum class SwapMode
    {
        PreAdapt,
        AdaptBurnin,
        Sampling,
    };

    void burnin(int step);
    void sample(int step);
    // Called after each move of a sweep with the move's name. Only the probe
    // (src/chain_probe.cpp) passes one.
    using MoveHook = std::function<void(const char *move)>;
    // One sweep of every move, in order, on one chain. `phase` drives the
    // hold_families / start_families transitions (CloneFormation vs Burnin /
    // Sampling) and whether Chain::update_z adapts its label schedule
    // (anything before Sampling). Split-merge runs only when `split_merge`.
    static void sweep_chain(Chain &chain, Parameters const &params,
                            std::vector<std::string> const &skipped_moves,
                            int step, SweepPhase phase, bool split_merge,
                            const MoveHook &after_move = nullptr);
    static void within_host_moves_for(
        Chain &chain, Parameters const &params,
        std::vector<std::string> const &skipped_moves, int step,
        const MoveHook &after_move = nullptr);
    void sweep(Chain &chain, int step, SweepPhase phase, bool split_merge,
               const MoveHook &after_move = nullptr) const;
    void within_host_moves(Chain &chain, int step,
                           const MoveHook &after_move = nullptr) const;
    // Moves, by the names sweep gives the hook, that sweep leaves out. Only
    // the Geweke probe sets it, to find which move biases the joint; a
    // move whose variables another move also updates can be left out
    // without changing the target.
    std::vector<std::string> skipped_moves{};
    bool split_merge_due(int step) const;
    // Whether `step` is in clone formation (Parameters), when clone
    // families are held.
    bool forming_clones(int step) const;
    SweepPhase phase_for_burnin_step(int step) const;
    SweepPhase phase_for_step(int step) const;
    // void add_chain(float temp);
    void swap_chains(SwapMode mode);
    void finalize() const;
    void adapt_temp();
    double get_llik();
    double get_prior();
    double get_posterior();
    int get_hot_chain();

    MCMC(GenotypingData genotyping_data, Parameters params);

    /// Tag for constructing an ensemble whose chains will be overwritten by
    /// load_state(): constructs every Chain once so non-state constants and
    /// scratch buffers are initialized, skipping initialization retries and
    /// the initialization_failed early return.
    struct LoadMode {};
    MCMC(GenotypingData genotyping_data, Parameters params, LoadMode);
    static std::unique_ptr<MCMC> for_load(GenotypingData genotyping_data,
                                          Parameters params);

    Rcpp::List save_state() const;
    void load_state(Rcpp::List state);
    void canonicalize();
};

#endif  // MCMC_H_
