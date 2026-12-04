#include "mcmc.h"

#include "mcmc_utils.h"
#include "monotone_interpolator.h"
#include "seed.h"
#include "window_buffer.h"

#include <Rcpp.h>

#include <algorithm>
#include <cmath>
#include <memory>

#ifdef _OPENMP
#include <omp.h>
#else
#define omp_get_num_threads() 1
#define omp_get_thread_num() 0
#define omp_get_max_threads() 1
#define omp_get_thread_limit() 1
#define omp_get_num_procs() 1
#define omp_set_nested(a)
#define omp_set_num_threads(a)
#define omp_get_wtime() 0
#endif

namespace
{
void record_ill_conditioned_start(Chain &chain,
                                  InitializationDiagnostics &local_diag)
{
    int sample_1based = 0;
    int locus_1based = 0;
    if (chain.first_nonfinite_genotyping_term(sample_1based, locus_1based))
    {
        local_diag.record_ill_conditioned(sample_1based, locus_1based);
    }
    else
    {
        local_diag.record_ill_conditioned(0, 0);
    }
    chain.collect_nonfinite_prior_terms(local_diag.prior_nonfinite_counts);
}
}  // namespace

MCMC::MCMC(GenotypingData genotyping_data, Parameters params)
    : genotyping_data(genotyping_data),
      params(params),
      swap_sampler(Seed::swap_sampler(params.seed))
{
    p_store.resize(params.num_populations);
    for (auto &pop_store : p_store)
    {
        pop_store.resize(genotyping_data.num_loci);
    }
    z_store.resize(genotyping_data.num_samples);
    membership_store.resize(genotyping_data.num_samples);
    if (params.num_populations > 1 and !params.site_field)
    {
        drift_store.resize(params.num_populations);
        if (params.sample_ancestral)
        {
            p_anc_store.resize(genotyping_data.num_loci);
        }
    }
    if (params.site_field)
    {
        p_anc_store.resize(genotyping_data.num_loci);
    }
    latent_genotypes_store.resize(genotyping_data.num_samples);
    for (size_t i = 0; i < genotyping_data.num_samples; ++i)
    {
        latent_genotypes_store[i].resize(genotyping_data.num_loci);
    }
    mean_coi_store.resize(params.population_coi ? params.num_populations : 1);
    m_store.resize(genotyping_data.num_samples);
    r_store.resize(genotyping_data.num_samples);
    b_store.resize(params.co_transmission ? genotyping_data.num_samples : 0);
    omega_store.resize(
        params.co_transmission ? (params.num_populations > 1 ? params.num_populations : 1) : 0);
    carried_clones_store.resize(
        params.clone_sharing ? genotyping_data.num_samples : 0);
    eps_neg_store.resize(genotyping_data.num_samples);
    kappa_store.resize(
        params.count_observation ? genotyping_data.num_samples : 0);
    template_biomass_store.resize(
        params.biomass_dropout ? genotyping_data.num_samples : 0);
    biomass_calibration_store.resize(
        (params.biomass_dropout and params.has_parasite_density)
            ? params.num_batches
            : 0);
    eps_pos_hier_mu_store.resize(params.eps_pos_density ? params.num_batches : 0);
    eps_pos_store.resize(genotyping_data.num_samples);
    data_llik_store.resize(genotyping_data.num_samples);
    swap_acceptances.resize(params.pt_chains.size() - 1, 0);
    swap_barriers.resize(params.pt_chains.size() - 1, 0.0);
    swap_indices.resize(params.pt_chains.size(), 0);

    omp_set_num_threads(params.pt_num_threads);

    const size_t n_pt = params.pt_chains.size();
    temp_gradient = params.pt_chains;

    std::vector<std::unique_ptr<Chain>> constructed(n_pt);
    std::vector<bool> any_ill_conditioned(n_pt, false);
    std::vector<InitializationDiagnostics> per_chain_diag(n_pt);
    std::vector<int> chains_attempted_flags(n_pt, 0);

    #pragma omp parallel for
    for (size_t i = 0; i < n_pt; i++)
    {
        if (std::any_of(any_ill_conditioned.begin(), any_ill_conditioned.end(),
                        [](bool v) { return v; }))
        {
            continue;
        }

        chains_attempted_flags[i] = 1;
        float temp = params.pt_chains[i];
        constructed[i] = std::make_unique<Chain>(
            genotyping_data, params, temp, Seed::pt_replica(params.seed, i));

        bool ill_conditioned = !std::isfinite(constructed[i]->get_llik());
        int ill_count = 0;
        if (ill_conditioned)
        {
            record_ill_conditioned_start(*constructed[i], per_chain_diag[i]);
            ++ill_count;
        }

        int max_tries = params.max_initialization_tries;
        while (ill_conditioned and max_tries > 0)
        {
            constructed[i]->initialize_parameters();
            max_tries--;
            ill_conditioned = !std::isfinite(constructed[i]->get_llik());
            if (ill_conditioned)
            {
                record_ill_conditioned_start(*constructed[i], per_chain_diag[i]);
                ++ill_count;
            }
        }

        per_chain_diag[i].ill_conditioned_per_chain.push_back(ill_count);
        any_ill_conditioned[i] = ill_conditioned;
    }

    initialization_diagnostics.max_initialization_tries =
        params.max_initialization_tries;
    for (size_t i = 0; i < params.pt_chains.size(); ++i)
    {
        if (!chains_attempted_flags[i])
        {
            continue;
        }
        ++initialization_diagnostics.chains_attempted;
        initialization_diagnostics.total_ill_conditioned +=
            per_chain_diag[i].total_ill_conditioned;
        initialization_diagnostics.unknown_genotyping_count +=
            per_chain_diag[i].unknown_genotyping_count;
        for (const auto &kv : per_chain_diag[i].locus_counts)
        {
            initialization_diagnostics.locus_counts[kv.first] += kv.second;
        }
        for (const auto &kv : per_chain_diag[i].sample_counts)
        {
            initialization_diagnostics.sample_counts[kv.first] += kv.second;
        }
        for (const auto &kv : per_chain_diag[i].prior_nonfinite_counts)
        {
            initialization_diagnostics.prior_nonfinite_counts[kv.first] +=
                kv.second;
        }
        for (const auto &ex : per_chain_diag[i].examples)
        {
            if (initialization_diagnostics.examples.size() < 5)
            {
                initialization_diagnostics.examples.push_back(ex);
            }
        }
        if (!per_chain_diag[i].ill_conditioned_per_chain.empty())
        {
            initialization_diagnostics.ill_conditioned_per_chain.push_back(
                per_chain_diag[i].ill_conditioned_per_chain.front());
        }
    }

    if (std::any_of(any_ill_conditioned.begin(), any_ill_conditioned.end(),
                    [](bool v) { return v; }))
    {
        initialization_failed = true;
        initialization_diagnostics.classify();
        return;
    }

    chains.reserve(n_pt);
    for (auto &p : constructed)
    {
        chains.push_back(std::move(*p));
    }

    if (params.within_chain_threads > 1)
    {
        thread_pool_ = std::make_unique<moire_parallel::ThreadPool>(
            static_cast<std::size_t>(params.within_chain_threads));
        for (auto &chain : chains)
        {
            chain.set_thread_pool(thread_pool_.get());
        }
    }

    std::iota(swap_indices.begin(), swap_indices.end(), 0);
};

void MCMC::within_host_moves_for(Chain &chain, Parameters const &params,
                                 std::vector<std::string> const &skipped_moves,
                                 int step, const MoveHook &after_move)
{
    const auto move_skipped = [&](const char *move) {
        return !skipped_moves.empty() and
               std::find(skipped_moves.begin(), skipped_moves.end(), move) !=
                   skipped_moves.end();
    };
    // The collapsed lambda move reads the per-sample grid the within-host
    // move leaves behind, and that grid is only the current conditional
    // while nothing it depends on has moved. Under co-transmission the
    // grid carries omega (through the B prior) and psi (through the
    // weights), so lambda goes directly after the (J, B) draw and the
    // hyperparameters after that. Running omega and psi in between drew
    // (J, B) from a stale conditional whenever lambda was accepted, which
    // tilted the joint toward high B and biased omega upward.
    const auto run = [&](const char *move, auto &&update) {
        if (move_skipped(move))
        {
            return;
        }
        update();
        if (after_move)
        {
            after_move(move);
        }
    };
    if (params.co_transmission)
    {
        run("jb", [&] { chain.update_jb(step); });
        run("mean_coi", [&] { chain.update_mean_coi(step); });
        run("omega", [&] { chain.update_omega(step); });
        run("psi", [&] { chain.update_psi(step); });
        return;
    }
    if (params.allow_relatedness)
    {
        run("eff_coi", [&] { chain.update_eff_coi(step); });
    }
    run("mean_coi", [&] { chain.update_mean_coi(step); });
}

void MCMC::within_host_moves(Chain &chain, int step,
                             const MoveHook &after_move) const
{
    within_host_moves_for(chain, params, skipped_moves, step, after_move);
}

void MCMC::sweep_chain(Chain &chain, Parameters const &params,
                       std::vector<std::string> const &skipped_moves, int step,
                       SweepPhase phase, bool split_merge,
                       const MoveHook &after_move)
{
    const auto move_skipped = [&](const char *move) {
        return !skipped_moves.empty() and
               std::find(skipped_moves.begin(), skipped_moves.end(), move) !=
                   skipped_moves.end();
    };
    const auto run = [&](const char *move, auto &&update) {
        if (move_skipped(move))
        {
            return;
        }
        update();
        if (after_move)
        {
            after_move(move);
        }
    };
    const bool in_clone_formation = (phase == SweepPhase::CloneFormation);
    const bool adapt_label_schedule = (phase != SweepPhase::Sampling);
    chain.resync_totals();
    // Families wait for clones: held while in CloneFormation, started on the
    // first sweep after leaving it.
    if (params.clone_families)
    {
        if (in_clone_formation and !chain.families_held())
        {
            run("hold_families", [&] { chain.hold_families(); });
        }
        else if (!in_clone_formation and chain.families_held())
        {
            run("start_families", [&] { chain.start_families(step); });
        }
    }
    if ((params.count_observation or params.biomass_dropout) and
        params.within_host_use_nuts)
    {
        run("within_host_count_nuts",
            [&] { chain.update_within_host_count_nuts(step); });
    }
    else
    {
        run("eps_neg", [&] { chain.update_eps_neg(step); });
        run("eps_pos", [&] { chain.update_eps_pos(step); });
        run("kappa", [&] { chain.update_kappa(step); });
        run("biomass", [&] { chain.update_biomass(step); });
    }
    // Known tables (site_freqs) stay put, and so does what only they inform.
    if (!params.fixed_site_freqs)
    {
        run("p", [&] { chain.update_p(step); });
        run("drift", [&] { chain.update_drift(step); });
        run("drift_hyper", [&] { chain.update_drift_hyper(step); });
        run("p_anc", [&] { chain.update_p_anc(step); });
    }
    // The labels run through clone formation too: held at their random
    // start, they let the populations converge on the same mixed
    // frequencies, and freed, one drained into the other (ADR-0015,
    // 2026-10-15).
    run("z", [&] { chain.update_z(step, adapt_label_schedule); });
    if (params.clone_sharing and params.num_populations > 1)
    {
        run("clone_groups", [&] { chain.update_clone_groups(step); });
    }
    run("pi", [&] { chain.update_pi(step); });
    if (split_merge)
    {
        run("split_merge", [&] { chain.update_split_merge(step); });
    }
    if (!params.marginalize_latents)
    {
        run("latent_genotypes", [&] { chain.update_latent_genotypes(step); });
    }
    run("m", [&] { chain.update_m(step); });
    within_host_moves_for(chain, params, skipped_moves, step, after_move);
    if (!params.marginalize_latents)
    {
        run("samples", [&] { chain.update_samples(step); });
    }
    // Outside the eff-COI and mean-COI pair, whose cached terms read the
    // founders.
    if (params.clone_sharing)
    {
        run("clone_slots", [&] { chain.update_clone_slots(step); });
        if (params.clone_families)
        {
            if (!in_clone_formation)
            {
                run("clone_families", [&] { chain.update_clone_families(step); });
                // A related group into an outcross of another and back,
                // which the family step's one clone at a time cannot do.
                if (params.outcross)
                {
                    run("outcross_exchange",
                        [&] { chain.update_outcross_exchange(step); });
                }
            }
            // It merges the pieces a clone formed in; with families held,
            // it places the clones it makes in no family.
            run("clone_split_merge", [&] { chain.update_clone_split_merge(step); });
        }
        // Kin and their sites' tables together (site field).
        if (params.kin_table_moves)
        {
            run("kin_tables", [&] { chain.update_kin_tables(step); });
        }
        // Each group's origin, and each clone's in no group (free_origin).
        if (params.free_origin)
        {
            run("clone_origins", [&] { chain.update_clone_origins(step); });
            // Each clone's outsider origin and their local rate, with
            // descent shares at more than one site (two_origins).
            run("clone_outsiders", [&] { chain.update_clone_outsiders(step); });
            run("outsider_local_rate", [&] { chain.update_outsider_local_rate(step); });
        }
        run("founders", [&] { chain.update_founders(step); });
        // Two of a sample's clones exchange their founders at a locus,
        // which the founder move's one clone at a time cannot do.
        run("founder_phase", [&] { chain.update_founder_phase(step); });
        run("clone_fill", [&] { chain.update_clone_fill(step); });
        run("clone_concentration", [&] { chain.update_clone_concentration(step); });
        run("founder_mismatch", [&] { chain.update_founder_mismatch(step); });
        if (params.clone_families and !in_clone_formation)
        {
            run("group_drift", [&] { chain.update_group_drift(step); });
            run("family_joining", [&] { chain.update_family_joining(step); });
            if (params.descent_share)
            {
                run("partial_member_rate",
                    [&] { chain.update_partial_member_rate(step); });
            }
            // Each group's parent likeness, with two parents.
            if (params.group_parents == 2)
            {
                run("parent_likeness", [&] { chain.update_parent_likeness(step); });
            }
            // Several clones' levels and sides together (no outcross).
            if ((params.descent_share or params.parent_sides) and !params.outcross)
            {
                run("group_status", [&] { chain.update_group_status(step); });
            }
            // Each clone's side and the two side rates.
            if (params.parent_sides)
            {
                run("clone_sides", [&] { chain.update_clone_sides(step); });
                run("side_rates", [&] { chain.update_side_rates(step); });
            }
        }
    }
}

void MCMC::sweep(Chain &chain, int step, SweepPhase phase, bool split_merge,
                 const MoveHook &after_move) const
{
    sweep_chain(chain, params, skipped_moves, step, phase, split_merge,
                after_move);
}

bool MCMC::split_merge_due(int step) const
{
    return params.split_merge_interval > 0 and
           step % params.split_merge_interval == 0;
}

bool MCMC::forming_clones(int step) const
{
    return params.clone_sharing and step < params.clone_formation_steps;
}

MCMC::SweepPhase MCMC::phase_for_burnin_step(int step) const
{
    return forming_clones(step) ? SweepPhase::CloneFormation
                                : SweepPhase::Burnin;
}

MCMC::SweepPhase MCMC::phase_for_step(int step) const
{
    if (step >= params.burnin)
    {
        return SweepPhase::Sampling;
    }
    return phase_for_burnin_step(step);
}

void MCMC::burnin(int step)
{
    const SweepPhase phase = phase_for_burnin_step(step);
    const bool cold_held_before = window_buffer_ != nullptr &&
                                  params.clone_families &&
                                  chains[swap_indices[0]].families_held();
#pragma omp parallel for if (params.within_chain_threads <= 1 && params.pt_num_threads > 1)
    for (auto &chain : chains)
    {
        sweep(chain, step, phase, split_merge_due(step));
    }
    if (window_buffer_ != nullptr)
    {
        const int iteration = step + 1;
        window_buffer_->set_current_iteration(iteration);
        const Chain &cold = chains[swap_indices[0]];
        if (cold_held_before && !cold.families_held())
        {
            window_buffer_->emit_clone_formation_ended(iteration, cold);
        }
        if (!std::isfinite(cold.llik) || !std::isfinite(cold.prior))
        {
            window_buffer_->emit_non_finite_value(iteration, cold);
        }
        if (params.thin == 0 || step % params.thin == 0)
        {
            window_buffer_->record_sweep(*this, iteration, false);
        }
    }
    else
    {
        llik_burnin.push_back(static_cast<float>(get_llik()));
        prior_burnin.push_back(static_cast<float>(get_prior()));
        posterior_burnin.push_back(static_cast<float>(get_posterior()));
    }

    if (chains.size() > 1)
    {
        const bool record_barriers = step > params.pre_adapt_steps;
        swap_chains(record_barriers ? SwapMode::AdaptBurnin
                                    : SwapMode::PreAdapt);
        if (record_barriers and params.adapt_temp and
            num_swaps % params.temp_adapt_steps == 0)
        {
            adapt_temp();
        }
    }
}

void MCMC::swap_chains(SwapMode mode)
{
    const bool record_barriers = (mode == SwapMode::AdaptBurnin);
    const bool record_acceptances = (mode == SwapMode::Sampling);
    for (size_t i = even_swap; i < chains.size() - 1; i += 2)
    {
        auto &chain_a = chains[swap_indices[i]];
        auto &chain_b = chains[swap_indices[i + 1]];

        const double V_a = -chain_a.get_llik();
        const double temp_a = chain_a.get_temp();

        const double V_b = -chain_b.get_llik();
        const double temp_b = chain_b.get_temp();

        const double acceptanceRatio = (temp_b - temp_a) * (V_b - V_a);

        const double acceptanceRate = std::min(1.0, std::exp(acceptanceRatio));

        if (record_barriers)
        {
            swap_barriers[i] += 1.0 - acceptanceRate;
        }

        float u = swap_sampler.sample_log_mh_acceptance();
        const bool accepted = (acceptanceRatio > 0 || u < acceptanceRatio) and
                              !std::isnan(acceptanceRatio);

        if (accepted)
        {
            std::swap(swap_indices[i], swap_indices[i + 1]);
            chain_a.set_temp(temp_b);
            chain_b.set_temp(temp_a);

            if (record_acceptances)
            {
                swap_acceptances[i]++;
            }
        }
        if (window_buffer_ != nullptr)
        {
            window_buffer_->record_swap(
                i, accepted, record_barriers,
                1.0 - static_cast<double>(acceptanceRate));
        }
    }
    if (window_buffer_ == nullptr)
    {
        swap_store.push_back(swap_indices[0]);
    }

    if (record_barriers)
    {
        num_swaps++;
    }
    even_swap = !even_swap;
}

int MCMC::get_hot_chain() { return swap_indices[0]; }

// Re-space the temperature ladder so that every adjacent pair of chains has
// the same accumulated communication barrier (expected swap rejections).
// Temperatures are interpolated as a function of cumulative barrier, so the
// new ladder is read off an even barrier grid directly.
void MCMC::adapt_temp()
{
    const size_t n = temp_gradient.size();

    // Cumulative barrier from the cold end (temp_gradient[0] == 1). The
    // per-swap normalisation cancels out of the interpolation, so raw sums
    // are used.
    std::vector<double> barrier(n, 0.0);
    for (size_t i = 1; i < n; i++)
    {
        barrier[i] = barrier[i - 1] + static_cast<double>(swap_barriers[i - 1]);
    }
    if (!std::isfinite(barrier.back()) || barrier.back() <= 0.0)
    {
        return;  // nothing observed yet; keep accumulating
    }

    // Adjacent chains that never rejected a swap share a barrier value.
    // Collapse each such run into one knot at its mean temperature so the
    // knots are strictly increasing in barrier.
    std::vector<double> knot_x;
    std::vector<double> knot_y;
    for (size_t i = 0; i < n;)
    {
        size_t j = i;
        double temp_sum = 0.0;
        while (j < n && barrier[j] == barrier[i])
        {
            temp_sum += temp_gradient[j];
            ++j;
        }
        knot_x.push_back(barrier[i]);
        knot_y.push_back(temp_sum / static_cast<double>(j - i));
        i = j;
    }
    if (knot_x.size() < 2)
    {
        return;
    }

    const MonotoneCubicInterpolator temp_at_barrier(knot_x, knot_y);

    std::vector<float> new_temp_gradient(n);
    new_temp_gradient.front() = temp_gradient.front();
    new_temp_gradient.back() = temp_gradient.back();
    const double step = barrier.back() / static_cast<double>(n - 1);
    for (size_t i = 1; i + 1 < n; i++)
    {
        new_temp_gradient[i] =
            static_cast<float>(temp_at_barrier(static_cast<double>(i) * step));
    }

    // update the temperatures using the new gradient
    for (size_t i = 1; i < chains.size() - 1; i++)
    {
        chains[swap_indices[i]].set_temp(new_temp_gradient[i]);
    }

    const bool changed = (new_temp_gradient != temp_gradient);
    std::vector<double> mean_barriers;
    if (window_buffer_ != nullptr && changed)
    {
        const double denom =
            (num_swaps >= 2) ? static_cast<double>(num_swaps / 2) : 1.0;
        mean_barriers.resize(swap_barriers.size());
        for (size_t i = 0; i < swap_barriers.size(); ++i)
        {
            mean_barriers[i] = static_cast<double>(swap_barriers[i]) / denom;
        }
    }

    temp_gradient = new_temp_gradient;
    num_swaps = 0;
    std::fill(swap_barriers.begin(), swap_barriers.end(), 0);

    if (window_buffer_ != nullptr && changed)
    {
        window_buffer_->emit_temperatures_adapted(temp_gradient, mean_barriers);
    }
}

void MCMC::sample(int step)
{
    const bool cold_held_before = window_buffer_ != nullptr &&
                                  params.clone_families &&
                                  chains[swap_indices[0]].families_held();
    const bool label_not_frozen_before =
        window_buffer_ != nullptr && params.num_populations > 1 &&
        !params.fixed_labels && params.label_gibbs_auto &&
        chains[swap_indices[0]].label_schedule_.stage !=
            Chain::LabelSchedule::Stage::Frozen;

#pragma omp parallel for if (params.within_chain_threads <= 1 && params.pt_num_threads > 1)
    for (auto &chain : chains)
    {
        sweep(chain, params.burnin + step, SweepPhase::Sampling,
              split_merge_due(step));
    }

    if (window_buffer_ != nullptr)
    {
        const int iteration = params.burnin + step + 1;
        window_buffer_->set_current_iteration(iteration);
        const Chain &cold = chains[swap_indices[0]];
        if (cold_held_before && !cold.families_held())
        {
            window_buffer_->emit_clone_formation_ended(iteration, cold);
        }
        if (label_not_frozen_before &&
            cold.label_schedule_.stage == Chain::LabelSchedule::Stage::Frozen)
        {
            window_buffer_->emit_label_schedule_frozen(iteration, cold);
        }
        if (!std::isfinite(cold.llik) || !std::isfinite(cold.prior))
        {
            window_buffer_->emit_non_finite_value(iteration, cold);
        }
        if (params.thin == 0 || step % params.thin == 0)
        {
            window_buffer_->record_sweep(*this, iteration, true);
        }
        swap_chains(SwapMode::Sampling);
        return;
    }

    if (params.thin == 0 or step % params.thin == 0)
    {
        auto &chain = chains[swap_indices[0]];
        for (int kk = 0; kk < params.num_populations; ++kk)
        {
            for (size_t ii = 0; ii < genotyping_data.num_loci; ++ii)
            {
                p_store[kk][ii].push_back(chain.p[kk][ii]);
            }
        }
        pi_store.push_back(chain.pi);
        if (chain.uses_f_model())
        {
            for (int kk = 0; kk < params.num_populations; ++kk)
            {
                drift_store[kk].push_back(chain.drift[kk]);
            }
            if (params.hierarchical_drift)
            {
                drift_mean_store.push_back(chain.drift_a / (chain.drift_a + chain.drift_b));
                drift_conc_store.push_back(chain.drift_a + chain.drift_b);
            }
            if (params.sample_ancestral)
            {
                for (size_t ii = 0; ii < genotyping_data.num_loci; ++ii)
                {
                    p_anc_store[ii].push_back(chain.p_anc[ii]);
                }
            }
        }
        if (params.site_field)
        {
            for (size_t ii = 0; ii < genotyping_data.num_loci; ++ii)
            {
                p_anc_store[ii].push_back(chain.p_anc[ii]);
            }
            site_field_variance_store.push_back(chain.site_field().variance);
            site_field_length_store.push_back(chain.site_field().length);
            site_field_nugget_store.push_back(chain.site_field().nugget);
        }

        for (size_t jj = 0; jj < genotyping_data.num_samples; ++jj)
        {
            m_store[jj].push_back(chain.m[jj]);
            eps_neg_store[jj].push_back(chain.eps_neg[jj]);
            if (!kappa_store.empty())
            {
                kappa_store[jj].push_back(chain.evenness()->kappa[jj]);
            }
            if (!template_biomass_store.empty())
            {
                template_biomass_store[jj].push_back(
                    chain.biomass_state()->biomass[jj]);
            }
            eps_pos_store[jj].push_back(chain.eps_pos[jj]);
            r_store[jj].push_back(chain.r[jj]);
            if (params.co_transmission)
            {
                b_store[jj].push_back(chain.b[jj]);
            }
            if (params.clone_sharing)
            {
                carried_clones_store[jj].push_back(
                    live_clone_ids(chain, chain.carried_clones[jj]));
            }
            data_llik_store[jj].push_back(chain.get_llik(jj));
            z_store[jj].push_back(chain.z[jj] + 1);
            membership_store[jj].push_back(chain.membership[jj]);

            if (params.record_latent_genotypes)
            {
                if (params.marginalize_latents)
                {
                    const long long iter =
                        static_cast<long long>(params.burnin) + step + 1;
                    std::vector<int> drawn;
                    for (size_t kk = 0; kk < genotyping_data.num_loci; ++kk)
                    {
                        chain.sample_conditional_latent_genotype(
                            static_cast<int>(jj), static_cast<int>(kk), iter,
                            drawn);
                        latent_genotypes_store[jj][kk].push_back(drawn);
                    }
                }
                else
                {
                    for (size_t kk = 0; kk < genotyping_data.num_loci; ++kk)
                    {
                        latent_genotypes_store[jj][kk].push_back(
                            chain.latent_genotypes_new[kk][jj]);
                    }
                }
            }
        }
        for (std::size_t g = 0; g < chain.mean_coi.size(); ++g)
        {
            mean_coi_store[g].push_back(chain.mean_coi[g]);
        }
        if (params.co_transmission)
        {
            for (std::size_t k = 0; k < omega_store.size(); ++k)
            {
                omega_store[k].push_back(chain.omega[k]);
            }
            psi_store.push_back(chain.psi);
        }
        if (params.clone_sharing)
        {
            record_clone_founders(chain);
            clone_fill_store.push_back(chain.clone_fill_rate);
            clone_concentration_store.push_back(chain.clone_concentration);
            founder_mismatch_store.push_back(chain.founder_mismatch_rate);
            if (params.clone_families)
            {
                record_clone_families(chain);
                group_drift_store.push_back(chain.urn_law.drift);
                family_joining_store.push_back(chain.family_joining_rate);
            }
        }
        if (params.count_observation)
        {
            kappa_mu_store.push_back(chain.evenness()->mu);
            kappa_sigma_store.push_back(chain.evenness()->sigma);
        }
        if (params.biomass_dropout and params.has_parasite_density)
        {
            auto const &la = chain.biomass_state()->log_alpha;
            for (std::size_t b = 0; b < biomass_calibration_store.size(); ++b)
            {
                biomass_calibration_store[b].push_back(la[b]);
            }
        }
        if (params.eps_pos_density)
        {
            auto const *eh = chain.eps_pos_hier();
            eps_pos_density_slope_store.push_back(eh->beta);
            eps_pos_hier_sigma_store.push_back(eh->sigma);
            for (std::size_t b = 0; b < eps_pos_hier_mu_store.size(); ++b)
            {
                eps_pos_hier_mu_store[b].push_back(eh->mu[b]);
            }
        }
    }
    llik_sample.push_back(static_cast<float>(get_llik()));
    prior_sample.push_back(static_cast<float>(get_prior()));
    posterior_sample.push_back(static_cast<float>(get_posterior()));

    swap_chains(SwapMode::Sampling);
}

std::vector<int> MCMC::live_clone_ids(Chain const &chain,
                                      std::vector<int> const &ids) const
{
    // 1-based rank of each id among the ids with carriers, so that the
    // recorded ids index the recorded founders' columns.
    std::vector<int> out;
    out.reserve(ids.size());
    for (const int c : ids)
    {
        int rank = 1;
        for (int d = 0; d < c; ++d)
        {
            rank += chain.clone_is_live(d);
        }
        out.push_back(rank);
    }
    std::sort(out.begin(), out.end());
    return out;
}

void MCMC::record_clone_founders(Chain const &chain)
{
    std::vector<int> founders;
    int clones = 0;
    for (std::size_t c = 0; c < chain.clone_founders.size(); ++c)
    {
        if (!chain.clone_is_live(static_cast<int>(c)))
        {
            continue;
        }
        ++clones;
        for (const int a : chain.clone_founders[c])
        {
            founders.push_back(a + 1);
        }
    }
    clone_founders_store.push_back(std::move(founders));
    clone_count_store.push_back(clones);
}

void MCMC::record_clone_families(Chain const &chain)
{
    // Each family's 1-based rank among the families with clones, so that
    // families are numbered 1, 2, ... at every step; a clone in no family
    // (only while families are held) is alone in a family of its own,
    // numbered after them.
    std::vector<int> rank(chain.families_.size(), 0);
    int families = 0;
    for (std::size_t g = 0; g < chain.families_.size(); ++g)
    {
        if (chain.families_[g].is_live())
        {
            rank[g] = ++families;
        }
    }
    std::vector<int> out;
    for (std::size_t c = 0; c < chain.clones_.size(); ++c)
    {
        if (chain.clones_[c].is_live())
        {
            const int f = chain.clones_[c].family;
            out.push_back(f != Chain::no_family ? rank[f] : ++families);
        }
    }
    clone_family_store.push_back(std::move(out));
    // With two parents, each clone's group's parent likeness, in the same
    // order (NA for a clone in no group, while groups are held).
    if (chain.likeness_active())
    {
        std::vector<double> likeness;
        for (std::size_t c = 0; c < chain.clones_.size(); ++c)
        {
            if (chain.clones_[c].is_live())
            {
                const int f = chain.clones_[c].family;
                likeness.push_back(f != Chain::no_family ? chain.families_[f].likeness : NA_REAL);
            }
        }
        clone_likeness_store.push_back(std::move(likeness));
    }
    // With sides, each clone's, in the same order (0 for a clone in no
    // group, while groups are held), and the two rates.
    if (chain.sides_active())
    {
        std::vector<int> sides;
        for (std::size_t c = 0; c < chain.clones_.size(); ++c)
        {
            if (chain.clones_[c].is_live())
            {
                sides.push_back(chain.clones_[c].family != Chain::no_family
                                    ? Chain::side_index(chain.clones_[c].side)
                                    : Chain::side_index(Chain::ParentSide::Any));
            }
        }
        clone_side_store.push_back(std::move(sides));
        member_side_rate_store.push_back(chain.member_side_rate);
        partial_side_rate_store.push_back(chain.partial_side_rate);
    }
    // With descent shares, each clone's, in the same order, and the
    // partial members' share of the clones in groups. With outcrosses, a
    // clone of one is at (1 - mismatch) / 2, its parent on the group's side
    // half its alleles' source, and each clone's outcross: 0 outside one,
    // else its outcross's 1-based rank among the step's outcrosses.
    if (params.descent_share)
    {
        const double outcross_share = (1.0 - params.parent_mismatch_rate) / 2.0;
        std::vector<double> shares;
        std::vector<int> partial;
        std::vector<int> crosses;
        std::vector<int> cross_rank;
        int num_crosses = 0;
        for (std::size_t c = 0; c < chain.clones_.size(); ++c)
        {
            if (!chain.clones_[c].is_live())
            {
                continue;
            }
            const int s = chain.outcross_of(static_cast<int>(c));
            shares.push_back(s != Chain::no_outcross
                                 ? outcross_share
                                 : chain.descent_share_of(static_cast<int>(c)));
            partial.push_back(chain.clones_[c].is_partial() ? 1 : 0);
            if (params.outcross)
            {
                if (s != Chain::no_outcross and static_cast<int>(cross_rank.size()) <= s)
                {
                    cross_rank.resize(s + 1, 0);
                }
                if (s != Chain::no_outcross and cross_rank[s] == 0)
                {
                    cross_rank[s] = ++num_crosses;
                }
                crosses.push_back(s != Chain::no_outcross ? cross_rank[s] : 0);
            }
        }
        clone_descent_store.push_back(std::move(shares));
        clone_partial_store.push_back(std::move(partial));
        partial_member_rate_store.push_back(chain.partial_member_rate);
        if (params.outcross)
        {
            clone_outcross_store.push_back(std::move(crosses));
        }
    }
    // With free origins, each clone's origin (1-based site), in the same
    // order.
    if (params.free_origin)
    {
        std::vector<int> origin;
        std::vector<int> outsider;
        for (std::size_t c = 0; c < chain.clones_.size(); ++c)
        {
            if (chain.clones_[c].is_live())
            {
                origin.push_back(chain.clones_[c].population + 1);
                outsider.push_back(chain.outsider_of(static_cast<int>(c)) + 1);
            }
        }
        clone_origin_store.push_back(std::move(origin));
        clone_outsider_store.push_back(std::move(outsider));
        if (params.descent_share)
        {
            outsider_local_rate_store.push_back(chain.outsider_local_rate);
        }
    }
}

void MCMC::finalize() const {}

double MCMC::get_llik() { return chains[swap_indices[0]].get_llik(); }
double MCMC::get_prior() { return chains[swap_indices[0]].get_prior(); }
double MCMC::get_posterior() { return chains[swap_indices[0]].get_posterior(); }

// [[Rcpp::export]]
SEXP openmp_enabled()
{
    #ifdef _OPENMP
        return Rcpp::wrap(true);
    #else
        return Rcpp::wrap(false);
    #endif
}

MCMC::MCMC(GenotypingData genotyping_data, Parameters params, LoadMode)
    : genotyping_data(genotyping_data),
      params(params),
      swap_sampler(Seed::swap_sampler(params.seed))
{
    p_store.resize(params.num_populations);
    for (auto &pop_store : p_store)
    {
        pop_store.resize(genotyping_data.num_loci);
    }
    z_store.resize(genotyping_data.num_samples);
    membership_store.resize(genotyping_data.num_samples);
    if (params.num_populations > 1 and !params.site_field)
    {
        drift_store.resize(params.num_populations);
        if (params.sample_ancestral)
        {
            p_anc_store.resize(genotyping_data.num_loci);
        }
    }
    if (params.site_field)
    {
        p_anc_store.resize(genotyping_data.num_loci);
    }
    latent_genotypes_store.resize(genotyping_data.num_samples);
    for (size_t i = 0; i < genotyping_data.num_samples; ++i)
    {
        latent_genotypes_store[i].resize(genotyping_data.num_loci);
    }
    mean_coi_store.resize(params.population_coi ? params.num_populations : 1);
    m_store.resize(genotyping_data.num_samples);
    r_store.resize(genotyping_data.num_samples);
    b_store.resize(params.co_transmission ? genotyping_data.num_samples : 0);
    omega_store.resize(
        params.co_transmission ? (params.num_populations > 1 ? params.num_populations : 1) : 0);
    carried_clones_store.resize(
        params.clone_sharing ? genotyping_data.num_samples : 0);
    eps_neg_store.resize(genotyping_data.num_samples);
    kappa_store.resize(
        params.count_observation ? genotyping_data.num_samples : 0);
    template_biomass_store.resize(
        params.biomass_dropout ? genotyping_data.num_samples : 0);
    biomass_calibration_store.resize(
        (params.biomass_dropout and params.has_parasite_density)
            ? params.num_batches
            : 0);
    eps_pos_hier_mu_store.resize(params.eps_pos_density ? params.num_batches : 0);
    eps_pos_store.resize(genotyping_data.num_samples);
    data_llik_store.resize(genotyping_data.num_samples);
    swap_acceptances.resize(params.pt_chains.size() - 1, 0);
    swap_barriers.resize(params.pt_chains.size() - 1, 0.0);
    swap_indices.resize(params.pt_chains.size(), 0);

    omp_set_num_threads(params.pt_num_threads);

    const size_t n_pt = params.pt_chains.size();
    std::vector<std::unique_ptr<Chain>> constructed(n_pt);
    temp_gradient = params.pt_chains;

    #pragma omp parallel for
    for (size_t i = 0; i < n_pt; i++)
    {
        float temp = params.pt_chains[i];
        constructed[i] = std::make_unique<Chain>(
            genotyping_data, params, temp, Seed::pt_replica(params.seed, i));
    }

    chains.reserve(n_pt);
    for (auto &p : constructed)
    {
        chains.push_back(std::move(*p));
    }

    if (params.within_chain_threads > 1)
    {
        thread_pool_ = std::make_unique<moire_parallel::ThreadPool>(
            static_cast<std::size_t>(params.within_chain_threads));
        for (auto &chain : chains)
        {
            chain.set_thread_pool(thread_pool_.get());
        }
    }

    std::iota(swap_indices.begin(), swap_indices.end(), 0);
}

std::unique_ptr<MCMC> MCMC::for_load(GenotypingData genotyping_data,
                                     Parameters params)
{
    return std::make_unique<MCMC>(std::move(genotyping_data), std::move(params),
                                  LoadMode{});
}
