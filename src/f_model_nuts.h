#pragma once

#ifndef F_MODEL_NUTS_H_
#define F_MODEL_NUTS_H_

#include "block_nuts.h"
#include "lineage_law.h"

#include <vector>

// Persistent primary NUTS state for allele-frequency and F-model updates
// (`freq_sampler = "nuts"`). Every field here is serialized in checkpoints
// when `params.freq_use_nuts` is true.
struct FModelNutsState
{
    // Per-(population, locus) Helmert ILR NUTS states (dim A_l - 1).
    std::vector<std::vector<block_nuts::BlockNutsState>> nuts_p{};
    // Per-locus ancestral Helmert ILR NUTS states (dim A_l - 1).
    std::vector<block_nuts::BlockNutsState> nuts_p_anc{};
    // Per-locus joint (ancestral, population_0..K-1) Helmert ILR NUTS states
    // when known sites sample the ancestral table jointly with site tables.
    std::vector<block_nuts::BlockNutsState> nuts_joint_locus{};
    // Centered dense-mass NUTS on (drift[0..K-1], [drift_mean, drift_conc]).
    block_nuts::BlockNutsState nuts_drift_centered{};
    // Non-centered dense-mass NUTS on (drift[0..K-1], [drift_mean, drift_conc])
    // holding standardized ILR deviations u_{kl} = (w_{kl} - w_anc_l) / sqrt(F_k).
    block_nuts::BlockNutsState nuts_drift_nc{};
    // Centered 2D dense-mass NUTS on (drift_mean, drift_conc).
    block_nuts::BlockNutsState nuts_drift_hyper{};
};

// Non-state scratch buffers for F-model and allele-frequency NUTS moves
// (never serialized in checkpoints; reused across sweeps with zero steady-state
// heap allocation).
struct FModelNutsScratch
{
    struct MonoTrialSample
    {
        int allele{0};
        int base{1};
        int trials{0};
        double rate{0.0};
        double weight{1.0};
    };

    struct MultiSample
    {
        int sample_idx{0};
        LineageLaw law{1, 0, 0.0};
        double weight{1.0};
    };

    struct CloneSample
    {
        int sample_idx{0};
        LineageLaw law{1, 0, 0.0};
        double weight{1.0};
        int founders_offset{0};
        int founders_len{0};
    };

    struct PopLocusSummary
    {
        // Sum of weighted lineage bases for single-allele, zero-trial,
        // clone-free samples, plus 1 per live lone clone at this population.
        std::vector<double> mono_base_weight{};
        std::vector<MonoTrialSample> mono_trials{};
        std::vector<MultiSample> multi_samples{};
        std::vector<CloneSample> clone_samples{};
        std::vector<int> clone_founders_flat{};
        // Active family IDs whose origin or outsider site reads this population.
        std::vector<int> families{};
    };

    block_nuts::BlockNutsScratch nuts_scratch{};
    std::vector<double> q{};
    std::vector<double> v_tmp{};
    std::vector<double> log_p_tmp{};
    std::vector<double> p_tmp{};
    std::vector<double> grad_p{};
    std::vector<double> d_log_p_tmp{};
    std::vector<double> grad_v{};
    std::vector<double> grad_w{};
    std::vector<double> alpha_tmp{};
    std::vector<double> grad_fresh{};
    std::vector<double> dummy_grad{};
    std::vector<int> founder_tmp{};

    // Multi-population per-locus buffers.
    std::vector<std::vector<double>> log_tables_d{};
    std::vector<std::vector<double>> tables_d{};
    std::vector<std::vector<double>> grad_tables_d{};
    std::vector<std::vector<double>> d_log_tables_d{};
    std::vector<double> log_p_anc_d{};
    std::vector<double> p_anc_d{};
    std::vector<double> d_log_p_anc_d{};
    std::vector<double> v_anc_tmp{};
    std::vector<double> grad_v_anc_tmp{};

    // Single-locus summary and multi-locus summaries for non-centered drift.
    PopLocusSummary single_summary{};
    // Indexed [locus][pop].
    std::vector<std::vector<PopLocusSummary>> all_summaries{};
    // Active family IDs at a locus (unique, without duplicates across pops).
    std::vector<int> locus_families{};

    // Non-centered drift-and-table auxiliary coordinates:
    // w_anc[locus] (length A_l - 1) and u[pop][locus] (length A_l - 1).
    std::vector<std::vector<double>> nc_w_anc{};
    std::vector<std::vector<std::vector<double>>> nc_u{};
    std::vector<double> nc_drift{};
    std::vector<double> nc_sqrt_drift{};
    std::vector<double> nc_d_drift{};
    std::vector<char> pop_occupied{};

    // Per-locus cached double tables for centered drift and p_anc moves.
    std::vector<std::vector<std::vector<double>>> all_tables_d{};
    std::vector<std::vector<double>> all_p_anc_d{};
    // Per-worker Dirichlet alpha scratch and deterministic per-locus reduction
    // buffers for parallel non-centered drift NUTS.
    std::vector<float> dirichlet_alpha_sc{};
    std::vector<char> nc_valid_l{};
    std::vector<double> nc_log_post_l{};
    std::vector<double> nc_d_drift_l{};
};

#endif  // F_MODEL_NUTS_H_
