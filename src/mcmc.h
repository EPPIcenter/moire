#pragma once

#ifndef MCMC_H_
#define MCMC_H_

#include "chain.h"
#include "genotyping_data.h"
#include "initialization_diagnostics.h"
#include "parameters.h"

#include <Rcpp.h>
#include <functional>
#include <numeric>
#include <progress.hpp>

class MCMC
{
   private:
   public:
    GenotypingData genotyping_data;
    Parameters params;
    Sampler swap_sampler;
    std::vector<Chain> chains{};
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
    // Per-sample transmission log likelihood; with transmission tempering.
    std::vector<std::vector<float>> data_tx_llik_store{};
    std::vector<std::vector<float>> eps_pos_store{};
    std::vector<std::vector<float>> eps_neg_store{};
    // Within-host evenness, and its hierarchy's mean and scale on the log
    // scale. Empty unless the count observation model is on.
    std::vector<std::vector<float>> kappa_store{};
    std::vector<float> kappa_mu_store{};
    std::vector<float> kappa_sigma_store{};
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
    // Spatial model only. Field at the knots per recorded step, the
    // correlation length, and per-locus logit baselines and loadings.
    std::vector<std::vector<float>> spatial_field_store{};
    std::vector<float> spatial_length_store{};
    std::vector<std::vector<std::vector<float>>> spatial_baseline_store{};
    std::vector<std::vector<std::vector<float>>> spatial_loading_store{};
    // Per resistance locus: field at the knots, length, scale, logit baseline.
    std::vector<std::vector<std::vector<float>>> resistance_field_store{};
    std::vector<std::vector<float>> resistance_length_store{};
    std::vector<std::vector<float>> resistance_scale_store{};
    std::vector<std::vector<float>> resistance_baseline_store{};
    // Mean complexity of infection. Deviation of log lambda at the knots,
    // its length and scale, and the log baseline.
    std::vector<std::vector<float>> coi_field_store{};
    std::vector<float> coi_length_store{};
    std::vector<float> coi_scale_store{};
    std::vector<float> coi_baseline_store{};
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
    // Targeted tempering: the tempered samples (0-based) and the burn-in
    // sweep at which they were frozen (-1 until then; 0 when given).
    std::vector<int> tempered_samples{};
    int tempering_frozen_at = -1;
    // Choose the tempered samples from the chain at temperature 1 and
    // temper them in every rung, from sweep `step` on.
    void freeze_tempered_samples(int step);

    void burnin(int step);
    void sample(int step);
    // Called after each move of a sweep with the move's name. Only the probe
    // (src/chain_probe.cpp) passes one.
    using MoveHook = std::function<void(const char *move)>;
    // One sweep of every move, in order, on one chain. Burn-in and sampling
    // both run it; split-merge runs only when `split_merge`, and the family
    // moves not while forming_clones(step), through which clone families
    // are held (Chain::hold_families) and after which they start.
    void sweep(Chain &chain, int step, bool split_merge,
               const MoveHook &after_move = nullptr);
    void within_host_moves(Chain &chain, int step,
                           const MoveHook &after_move = nullptr);
    // Moves, by the names sweep gives the hook, that sweep leaves out. Only
    // the Geweke probe sets it, to find which move biases the joint; a
    // move whose variables another move also updates can be left out
    // without changing the target.
    std::vector<std::string> skipped_moves{};
    bool is_skipped(const char *move) const;
    bool split_merge_due(int step) const;
    // Whether `step` is in clone formation (Parameters), when clone
    // families are held.
    bool forming_clones(int step) const;
    // void add_chain(float temp);
    void swap_chains(int step, bool burnin = false);
    void finalize();
    void adapt_temp();
    float get_llik();
    float get_prior();
    float get_posterior();
    int get_hot_chain();

    MCMC(GenotypingData genotyping_data, Parameters params);
};

#endif  // MCMC_H_
