// State-only checkpoints and canonical cache rebuild:
//   Chain::save_state() / load_state() / canonicalize()
//   MCMC::save_state() / load_state() / canonicalize()
//   checkpoint_trace_probe() and unit probes.
//
// A checkpoint holds primary sampler state only: latent variables, parameters,
// adapted proposal scales, move counters, schedule state, and PRNG engines.
// Recorded draw series (*_store, llik/prior/posterior traces) are never saved.
//
// At every Window boundary in a live run, MCMC::canonicalize() rebuilds every
// derived cache from primary state, clears history-dependent memos, and resets
// distribution carried state without drawing from the PRNG. Loading writes
// primary state over a load-mode MCMC, runs the same canonicalize(), and
// restores the engines last, so a live run and a resumed run continue along
// the exact same code path.
//
// Complete member classification (verified against current headers). Any new
// member added to these classes must be classified here; if it is state, add
// it to the X-macro list below so save_state() and load_state() stay in sync.
//
// Chain (src/chain.h)
//   State (saved and loaded):
//     Core & temperature:
//       temp; latent_genotypes_new; m, m_accept, latent_accept, sample_accept;
//       mean_coi, mean_coi_var, mean_coi_accept; r, r_var; eff_coi_accept,
//       eff_coi_var; eps_pos, eps_pos_accept, eps_pos_var; eps_neg,
//       eps_neg_accept, eps_neg_var.
//     Co-transmission:
//       b; omega, omega_var, omega_accept; psi, psi_var, psi_accept.
//     Allele frequencies, F-model & populations:
//       log_p, p_prop_var, p_accept, p_attempt; log_p_anc, p_anc_var,
//       p_anc_accept, p_anc_attempt; drift, drift_var, drift_accept, drift_a,
//       drift_b, drift_mean_var, drift_conc_var, drift_mean_accept,
//       drift_conc_accept; z, log_pi, membership; label_accept, label_attempt;
//       split_attempt, split_accept, split_blocked, merge_attempt,
//       merge_accept.
//     Shared clones & related groups (raw slots, dead entries & order kept):
//       carried_clones, clone_founders, clones_ (CloneMeta), families_
//       (FamilyMeta); clone_fill_rate, clone_concentration,
//       founder_mismatch_rate, founder_mismatch_var, founder_mismatch_accept;
//       clone_group_moves, clone_group_attempts, clone_group_capped;
//       families_held_, families_started_at_; partial_member_rate,
//       outsider_local_rate, member_side_rate, partial_side_rate;
//       group_drift_var, group_drift_accept, family_joining_rate;
//       clone_split_attempt, clone_split_accept, clone_merge_attempt,
//       clone_merge_accept; kin_attempt[4], kin_accept[4];
//       founder_phase_attempt, founder_phase_accept; group_status_attempt,
//       group_status_accept; outcross_absorb_attempt, outcross_absorb_accept,
//       outcross_release_attempt, outcross_release_accept.
//     Nested state:
//       urn_law (UrnFounderLaw: drift; held must be false);
//       label_schedule_ (LabelSchedule: all 18 fields); tx_evals_ (restored
//       across canonicalize()); site_field_ (SiteField state when
//       params.site_field); freq_nuts_ (FModelNutsState when
//       params.freq_use_nuts); obs_.evenness() (WithinHostEvenness when
//       obs_.has_evenness()); read-count within-host NUTS state
//       (count_sample_nuts_, when obs_.has_evenness() and
//       params.within_host_use_nuts); sampler.eng (Sampler engine, restored
//       last).
//     Note: some saved fields are also refreshed by canonicalize()
//     (clones_[c].carriers, clones_[c].population without free_origin,
//     families_[g].clones, families_[g].population, and log_p under
//     site_field).
//   Caches (rebuilt by Chain::canonicalize() from primary state):
//     p, p_anc, pi (derived linear float views synced from log_p, log_p_anc,
//     log_pi via sync_linear_from_log());
//     latent_genotypes_old; obs_'s live_ and saved_ observation terms;
//     genotyping_llik_new/old, genotyping_tx_part_new/old,
//     genotyping_obs_part_new/old, genotyping_llik_total_,
//     genotyping_tx_total_, genotyping_obs_total_;
//     tx_llik, obs_llik, temper_obs_only_ (SMC-only mode, always false on
//     checkpointed runs);
//     eps_neg_prior_new/old, eps_pos_prior_new/old, kappa_prior_new/old,
//     coi_prior_new/old, relatedness_prior_new/old, clone_slot_prior_new/old,
//     sample_prior_total_; mean_coi_hyper_prior_new/old;
//     population_prior_new/old; p_prior_new/old, drift_prior_new/old,
//     f_model_prior_total_, drift_hyper_prior_new; founder_prior_new/old,
//     founder_prior_total_, clone_hyper_prior_; co_transmission_hyper_prior_;
//     site_field_prior_ and SiteField's kernel/precision_g/quad/term;
//     samples_by_population_, family_members_; llik, prior;
//     transmission_'s spanning, coverage and weight memos (cleared by
//     TransmissionProcess::clear_memos()); egf_marginal_'s weight and
//     Bernoulli-cumulant memos (cleared by EgfMarginal::clear_memos());
//     sampler's distribution carried
//     state and ztpois/log-Beta memos (reset by Sampler::reset_carried_state());
//     deterministic single-rate log memos (descent_prior_logs_,
//     outsider_prior_logs_, member_side_logs_, partial_side_logs_,
//     side_norm_rate_, side_norms_).
//   Constant (from arguments, data, or Chain construction):
//     genotyping_data, params, chain_seed_, pool_, obs_'s model_,
//     transmission_'s max_coi_,
//     point_mass_shortcut_, log_factorial_ and lineage_weights_.choose_,
//     lineage_weights_.choose_, log_int_, observed_count_, all_samples_,
//     sample_order_, population_parameters_, kin_neighbours_, level_shares_,
//     likeness_points_ & likeness_point_log_prior_ (probe-only),
//     urn_law.{parents, mismatch}, site_field_.{num_sites, dist, length_min,
//     length_max}, sampler.{lgamma_lut, coi_cap_}.
//   Scratch (written before read within a move or intra-sweep sequence):
//     worker_scratch_ (per-thread memos cleared in canonicalize()),
//     coi_prior_logs_, z_stats_, ecoi_scratch_, serial_family_inputs_,
//     serial_sf_nuts_scratch_, serial_count_nuts_scratch_,
//     log_p_prop_, log_p_prev_, p_prev_, p_member_terms_,
//     p_egf_salt_, egf_marginal_'s scratch vectors,
//     lineage_weights_.{pow_rate_, pow_comp_}, ecoi_f_, ecoi_generic_,
//     ecoi_f_by_draws_, ecoi_min_draw_, ecoi_geo_u_, ecoi_geo_loci_,
//     ecoi_f_offset_, ecoi_min_draws_, ecoi_max_latent_, ecoi_loglik_mono_,
//     ecoi_f_offset_sum_, ecoi_w_, ecoi_w_tail_, ecoi_state_, ecoi_sum_terms_,
//     ecoi_prop_, jb_state_, jb_scratch_, psi_factors_, allele_index_generator_,
//     z_tx_scratch_, z_obs_scratch_, z_log_weights_,
//     prop_p, latent_prop_, obs_.row_, transmission_'s scratch vectors,
//     founder_scratch_, founder_plus_, clone_with_, clone_base_,
//     group_classes_, group_held_, group_log_weights_, group_log_mass_,
//     group_digit_, group_seen_, group_founders_before_, carrier_tx_,
//     carrier_founders_, group_carrier_tx_, group_carrier_changed_,
//     family_founders_, family_sides_, family_side_scratch_,
//     family_predictives_open_, family_predictives_, family_log_predictives_,
//     family_terms_, family_predictive_filled_, family_predictive_forgotten_,
//     family_predictive_scratch_, family_log_predictive_scratch_,
//     place_weights_, place_peak_, family_group_classes_, family_group_scores_,
//     family_group_held_, family_options_, family_option_block_,
//     new_family_weights_, new_family_options_, new_family_index_,
//     new_family_sizes_, new_family_members_, new_family_rows_,
//     new_family_log_weights_, new_clone_rows_, new_clone_exp_,
//     new_clone_peak_, new_clone_mass_, new_clone_total_, new_clone_fresh_,
//     new_clone_fresh_ready_, slot_scratch_, slot_log_tables_,
//     clone_log_weights_, clone_probs_, founder_order_, clone_choices_,
//     founder_terms_, slot_families_limited_, slot_family_allowed_,
//     slot_family_score_, slot_family_locus_, slot_family_candidates_,
//     slot_family_ranked_, slot_latent_, clone_groups_seen_,
//     clone_group_probs_, clone_group_fixed_founders_, likeness_alike_,
//     likeness_apart_, family_outcross_,
//     level_fresh_base_, level_products_, level_scale_, level_log_total_,
//     level_base_, level_base_log_, level_fresh_, level_fresh_site_,
//     level_parts_, outsider_weights_, lone_masses_, lone_member_log_,
//     new_clone_site_mass_, new_clone_site_base_, new_clone_by_locus_,
//     descent_weights_, descent_part_, descent_fresh_, descent_table_mass_,
//     family_table_totals_, side_terms_, side_weights_, side_block_,
//     family_shares_, family_fresh_, origin_tables_, origin_weights_,
//     origin_by_site_, outsider_units_, origin_draw_, origin_probs_,
//     phase_pairs_, kin_founder_prior_,
//     kin_founder_change_, kin_founder_proposed_, outcross_targets_,
//     outcross_weights_, outcross_joined_, outcross_side_weights_,
//     outcross_saved_clones_, freq_nuts_scratch_, within_host_nuts_scratch_,
//     count_eval_cache_, count_obs_row_, count_latent_row_, nuts_q_,
//     probe_drop_eps_neg_jacobian_, force_accept_ &
//     last_split_merge_log_ratio_ (probe-only).
//
// Chain::CloneMeta (src/chain.h)
//   State: carriers (also recounted in canonicalize()), population (origin
//     under free_origin; recounted from z otherwise), family, descent,
//     outcross, side (ParentSide), outsider.
//
// Chain::FamilyMeta (src/chain.h)
//   State: clones (also recounted in canonicalize()), population (also
//     recounted in canonicalize()), likeness.
//
// Chain::LabelSchedule (src/chain.h)
//   State: stage (Stage), use_mh, switches_gibbs, switches_mh, cost_gibbs,
//     cost_mh, cost_other, velocity_gibbs, velocity_mixed, has_sweep_mark,
//     has_gibbs_stats, has_mh_stats, has_other_stats, sweep_mark,
//     last_label_tx, pass_switches_gibbs, pass_switches_mh, pass_obs_evals.
//
// UrnFounderLaw (src/family_founder_law.h)
//   State: drift.
//   Constant: parents, mismatch.
//   Scratch (live only inside HeldGroupTablesScope / moves): held (asserted
//     false at save/load), log_tables, shape_, shown_, shown_counts_,
//     shown_of_, last_parents_log_mass_, member_counts_, partial_, shown_p_,
//     log_shown_p_, log_given_, tuple_log_, tuple_, counts_, outcross_ids_,
//     outcross_index_, outcross_given_, outcross_shown_, outcross_shown_q_,
//     alike_predictive_, apart_predictive_, apart_side_predictives_,
//     outcross_side_, carry_, part_weights_, draw_weights_, draw_probs_.
//
// SiteField (src/site_field.h, active when params.site_field)
//   State: variance, length, nugget, g, pcn_beta, pcn_accept, pcn_attempt,
//     hyper_sd[2][3], hyper_accept[2][3], hyper_attempt[2][3], anc_sd[2],
//     anc_accept[2], anc_attempt[2]; plus (when params.site_field_use_nuts)
//     nuts_joint, nuts_anc_held, nuts_hyper_centered.
//   Caches (rebuilt by Chain::refresh_site_field()): precision_g, quad, term,
//     lower, precision, precision_ones, ones_quad, log_det.
//   Scratch (non-state): nuts_scratch, nuts_q, nuts_v_anc, nuts_p_anc,
//     nuts_grad_v_anc, nuts_grad_w_anc, nuts_tables, nuts_grad_tables,
//     nuts_grad_x, nuts_u_buf, nuts_g_buf, nuts_gx_buf, nuts_gu_buf,
//     nuts_grad_fresh, nuts_h_vals, nuts_d_log_p, nuts_lower, nuts_exp_d,
//     nuts_grad_lower, nuts_grad_r, nuts_locus_off, nuts_valid_l,
//     nuts_log_post_l, nuts_dot_gx_g_l, nuts_grad_lower_l.
//   Constant: num_sites, dist, length_min, length_max.
//
// WithinHostEvenness (src/observation_state.h, active when obs_.has_evenness())
//   State: kappa, proposal_var, accept, mu, sigma.
//
// Sampler (src/sampler.h)
//   State: eng (serialized under std::locale::classic()).
//   Cache / carried state (cleared by Sampler::reset_carried_state()):
//     unif_int_distr, norm_distr, gamma_distr, unif_distr, ber_distr,
//     geom_distr, norm_lambda_, norm_value_, log_beta_cache_, log_beta_next_.
//   Constant: lgamma_lut, coi_cap_.
//
// MCMC (src/mcmc.h)
//   State: chains (each tempered chain), swap_sampler.eng, swap_indices,
//     swap_acceptances, swap_barriers (raw accumulator), temp_gradient,
//     num_swaps, even_swap.
//   Constant: genotyping_data, params, initialization_failed,
//     initialization_diagnostics.
//   Runtime infrastructure (never serialized; torn down before R returns):
//     thread_pool_, pool_session_depth_.
//   Probe-only: skipped_moves.
//   Recorded draw series (never saved in checkpoints): all *_store vectors,
//     llik_burnin, llik_sample, prior_burnin, prior_sample, posterior_burnin,
//     posterior_sample.

#include "chain.h"
#include "mcmc.h"
#include "state_io.h"

#include <Rcpp.h>

#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
constexpr long long checkpoint_state_format = 1;

void check_dimension(state_io::Reader &in, const char *name, long long expected)
{
    long long saved = 0;
    in.get(name, saved);
    if (saved != expected)
    {
        throw std::runtime_error(std::string("checkpoint dimension `") + name + "` is " +
                                 std::to_string(saved) + " where this run has " +
                                 std::to_string(expected));
    }
}
}  // namespace

#define MOIRE_CHAIN_STATE(X)                                                   \
    X(temp)                                                                    \
    X(latent_genotypes_new)                                                    \
    X(m) X(m_accept) X(latent_accept) X(sample_accept)                         \
    X(mean_coi) X(mean_coi_var) X(mean_coi_accept)                             \
    X(r) X(r_var) X(eff_coi_accept) X(eff_coi_var)                             \
    X(eps_pos) X(eps_pos_accept) X(eps_pos_var)                                \
    X(eps_neg) X(eps_neg_accept) X(eps_neg_var)                                \
    X(b) X(omega) X(omega_var) X(omega_accept) X(psi) X(psi_var) X(psi_accept) \
    X(log_p) X(p_prop_var) X(p_accept) X(p_attempt)                            \
    X(log_p_anc) X(p_anc_var) X(p_anc_accept) X(p_anc_attempt)                 \
    X(drift) X(drift_var) X(drift_accept) X(drift_a) X(drift_b)                \
    X(drift_mean_var) X(drift_conc_var) X(drift_mean_accept)                   \
    X(drift_conc_accept)                                                       \
    X(z) X(log_pi) X(membership)                                               \
    X(label_accept) X(label_attempt)                                           \
    X(split_attempt) X(split_accept) X(split_blocked)                          \
    X(merge_attempt) X(merge_accept)                                           \
    X(carried_clones) X(clone_founders) X(clones_) X(families_)                \
    X(clone_fill_rate) X(clone_concentration)                                  \
    X(founder_mismatch_rate) X(founder_mismatch_var)                           \
    X(founder_mismatch_accept)                                                 \
    X(clone_group_moves) X(clone_group_attempts) X(clone_group_capped)         \
    X(families_held_) X(families_started_at_)                                  \
    X(partial_member_rate) X(outsider_local_rate)                              \
    X(member_side_rate) X(partial_side_rate)                                   \
    X(group_drift_var) X(group_drift_accept) X(family_joining_rate)            \
    X(clone_split_attempt) X(clone_split_accept)                               \
    X(clone_merge_attempt) X(clone_merge_accept)                               \
    X(founder_phase_attempt) X(founder_phase_accept)                           \
    X(group_status_attempt) X(group_status_accept)                             \
    X(outcross_absorb_attempt) X(outcross_absorb_accept)                       \
    X(outcross_release_attempt) X(outcross_release_accept)

#define MOIRE_LABEL_SCHEDULE(X)                                                \
    X(stage) X(use_mh)                                                         \
    X(switches_gibbs) X(switches_mh) X(cost_gibbs) X(cost_mh) X(cost_other)    \
    X(velocity_gibbs) X(velocity_mixed)                                        \
    X(has_sweep_mark) X(has_gibbs_stats) X(has_mh_stats) X(has_other_stats)    \
    X(sweep_mark) X(last_label_tx)                                             \
    X(pass_switches_gibbs) X(pass_switches_mh) X(pass_obs_evals)

#define MOIRE_SITE_FIELD_STATE(X)                                              \
    X(variance) X(length) X(nugget) X(g) X(pcn_beta) X(pcn_accept)             \
    X(pcn_attempt)

#define MOIRE_EVENNESS_STATE(X)                                                \
    X(kappa) X(proposal_var) X(accept) X(mu) X(sigma)

#define MOIRE_BIOMASS_STATE(X)                                                 \
    X(biomass) X(log_alpha) X(proposal_var) X(accept)

#define MOIRE_EPS_POS_HIER_STATE(X)                                            \
    X(mu) X(beta) X(sigma)

#define MOIRE_MCMC_STATE(X)                                                    \
    X(swap_indices) X(swap_acceptances) X(swap_barriers) X(temp_gradient)      \
    X(num_swaps) X(even_swap)

void Chain::canonicalize()
{
    const long long saved_tx_evals = tx_evals_;
    sync_linear_from_log();
    latent_genotypes_old = latent_genotypes_new;
    transmission_.clear_memos();
    egf_marginal_.clear_memos();
    for (auto &ws : worker_scratch_.slots)
    {
        ws.transmission.clear_memos();
        ws.egf_marginal.clear_memos();
    }
    index_samples_by_population();
    count_clone_carriers();
    count_family_clones();
    collect_family_members();
    calculate_co_transmission_hyper_prior();
    calculate_drift_hyper_prior();
    initialize_likelihood();
    sampler.reset_carried_state();
    tx_evals_ = saved_tx_evals;
}

Rcpp::List Chain::save_state() const
{
    if (urn_law.held)
    {
        throw std::runtime_error("cannot checkpoint chain while group tables are held");
    }
    if (family_predictives_open_)
    {
        throw std::runtime_error("cannot checkpoint chain while family predictive cache is open");
    }
    state_io::Writer w;
    w.put("num_samples", static_cast<long long>(genotyping_data.num_samples));
    w.put("num_loci", static_cast<long long>(genotyping_data.num_loci));
    w.put("num_populations", static_cast<long long>(params.num_populations));
#define MOIRE_PUT(field) w.put(#field, field);
    MOIRE_CHAIN_STATE(MOIRE_PUT)
#undef MOIRE_PUT
    w.put_array("kin_attempt", kin_attempt);
    w.put_array("kin_accept", kin_accept);
    w.put("tx_evals_", tx_evals_);
    w.put("urn_law.drift", urn_law.drift);
#define MOIRE_PUT(field) w.put("label_schedule." #field, label_schedule_.field);
    MOIRE_LABEL_SCHEDULE(MOIRE_PUT)
#undef MOIRE_PUT
    if (params.site_field)
    {
        auto const &f = site_field_;
#define MOIRE_PUT(field) w.put("site_field." #field, f.field);
        MOIRE_SITE_FIELD_STATE(MOIRE_PUT)
#undef MOIRE_PUT
        for (int held = 0; held < 2; ++held)
        {
            const std::string at = "[" + std::to_string(held) + "]";
            w.put_array(("site_field.hyper_sd" + at).c_str(), f.hyper_sd[held]);
            w.put_array(("site_field.hyper_accept" + at).c_str(), f.hyper_accept[held]);
            w.put_array(("site_field.hyper_attempt" + at).c_str(), f.hyper_attempt[held]);
            w.put(("site_field.anc_sd" + at).c_str(), f.anc_sd[held]);
            w.put(("site_field.anc_accept" + at).c_str(), f.anc_accept[held]);
            w.put(("site_field.anc_attempt" + at).c_str(), f.anc_attempt[held]);
        }
        if (params.site_field_use_nuts)
        {
            w.put("site_field.nuts_joint", f.nuts_joint);
            w.put("site_field.nuts_anc_held", f.nuts_anc_held);
            w.put("site_field.nuts_hyper_centered", f.nuts_hyper_centered);
        }
    }
    if (obs_.has_evenness())
    {
        auto const &e = obs_.evenness();
#define MOIRE_PUT(field) w.put("evenness." #field, e.field);
        MOIRE_EVENNESS_STATE(MOIRE_PUT)
#undef MOIRE_PUT
    }
    if (obs_.has_biomass())
    {
        auto const &bm = obs_.biomass_state();
#define MOIRE_PUT(field) w.put("biomass." #field, bm.field);
        MOIRE_BIOMASS_STATE(MOIRE_PUT)
#undef MOIRE_PUT
    }
    if (obs_.has_eps_pos_hier())
    {
        auto const &eh = obs_.eps_pos_hier();
#define MOIRE_PUT(field) w.put("eps_pos_hier." #field, eh.field);
        MOIRE_EPS_POS_HIER_STATE(MOIRE_PUT)
#undef MOIRE_PUT
    }
    if ((obs_.has_evenness() or obs_.has_biomass()) and
        params.within_host_use_nuts)
    {
        w.put("within_host_nuts.count_sample", count_sample_nuts_);
    }
    if (params.freq_use_nuts)
    {
        w.put("freq_nuts.nuts_p", freq_nuts_.nuts_p);
        w.put("freq_nuts.nuts_p_anc", freq_nuts_.nuts_p_anc);
        w.put("freq_nuts.nuts_joint_locus", freq_nuts_.nuts_joint_locus);
        w.put("freq_nuts.nuts_drift_centered", freq_nuts_.nuts_drift_centered);
        w.put("freq_nuts.nuts_drift_nc", freq_nuts_.nuts_drift_nc);
        w.put("freq_nuts.nuts_drift_hyper", freq_nuts_.nuts_drift_hyper);
    }
    w.put("engine", sampler.engine_state());
    return w.list();
}

void Chain::load_state(Rcpp::List state)
{
    state_io::Reader in(state, "chain");
    check_dimension(in, "num_samples", static_cast<long long>(genotyping_data.num_samples));
    check_dimension(in, "num_loci", static_cast<long long>(genotyping_data.num_loci));
    check_dimension(in, "num_populations", static_cast<long long>(params.num_populations));
#define MOIRE_GET(field) in.get(#field, field);
    MOIRE_CHAIN_STATE(MOIRE_GET)
#undef MOIRE_GET
    in.get_array("kin_attempt", kin_attempt);
    in.get_array("kin_accept", kin_accept);
    in.get("tx_evals_", tx_evals_);
    in.get("urn_law.drift", urn_law.drift);
    urn_law.held = false;
    urn_law.log_tables.clear();
#define MOIRE_GET(field) in.get("label_schedule." #field, label_schedule_.field);
    MOIRE_LABEL_SCHEDULE(MOIRE_GET)
#undef MOIRE_GET
    if (params.site_field)
    {
        auto &f = site_field_;
#define MOIRE_GET(field) in.get("site_field." #field, f.field);
        MOIRE_SITE_FIELD_STATE(MOIRE_GET)
#undef MOIRE_GET
        for (int held = 0; held < 2; ++held)
        {
            const std::string at = "[" + std::to_string(held) + "]";
            in.get_array(("site_field.hyper_sd" + at).c_str(), f.hyper_sd[held]);
            in.get_array(("site_field.hyper_accept" + at).c_str(), f.hyper_accept[held]);
            in.get_array(("site_field.hyper_attempt" + at).c_str(), f.hyper_attempt[held]);
            in.get(("site_field.anc_sd" + at).c_str(), f.anc_sd[held]);
            in.get(("site_field.anc_accept" + at).c_str(), f.anc_accept[held]);
            in.get(("site_field.anc_attempt" + at).c_str(), f.anc_attempt[held]);
        }
        if (params.site_field_use_nuts)
        {
            in.get("site_field.nuts_joint", f.nuts_joint);
            in.get("site_field.nuts_anc_held", f.nuts_anc_held);
            in.get("site_field.nuts_hyper_centered", f.nuts_hyper_centered);
        }
    }
    if (obs_.has_evenness())
    {
        auto &e = obs_.evenness();
#define MOIRE_GET(field) in.get("evenness." #field, e.field);
        MOIRE_EVENNESS_STATE(MOIRE_GET)
#undef MOIRE_GET
    }
    if (obs_.has_biomass())
    {
        auto &bm = obs_.biomass_state();
#define MOIRE_GET(field) in.get("biomass." #field, bm.field);
        MOIRE_BIOMASS_STATE(MOIRE_GET)
#undef MOIRE_GET
    }
    if (obs_.has_eps_pos_hier())
    {
        auto &eh = obs_.eps_pos_hier();
#define MOIRE_GET(field) in.get("eps_pos_hier." #field, eh.field);
        MOIRE_EPS_POS_HIER_STATE(MOIRE_GET)
#undef MOIRE_GET
    }
    if ((obs_.has_evenness() or obs_.has_biomass()) and
        params.within_host_use_nuts)
    {
        in.get("within_host_nuts.count_sample", count_sample_nuts_);
    }
    if (params.freq_use_nuts)
    {
        in.get("freq_nuts.nuts_p", freq_nuts_.nuts_p);
        in.get("freq_nuts.nuts_p_anc", freq_nuts_.nuts_p_anc);
        in.get("freq_nuts.nuts_joint_locus", freq_nuts_.nuts_joint_locus);
        in.get("freq_nuts.nuts_drift_centered", freq_nuts_.nuts_drift_centered);
        in.get("freq_nuts.nuts_drift_nc", freq_nuts_.nuts_drift_nc);
        in.get("freq_nuts.nuts_drift_hyper", freq_nuts_.nuts_drift_hyper);
    }

    // Read the engine before finishing, then restore it after canonicalize()
    // so nothing in cache rebuild can touch the loaded generator state.
    std::string engine;
    in.get("engine", engine);
    in.finish();

    canonicalize();
    sampler.set_engine_state(engine);
}

void MCMC::canonicalize()
{
    for (auto &chain : chains)
    {
        chain.canonicalize();
    }
    swap_sampler.reset_carried_state();
}

Rcpp::List MCMC::save_state() const
{
    state_io::Writer w;
    w.put("format", checkpoint_state_format);
    w.put("num_tempered_chains", static_cast<long long>(chains.size()));
    Rcpp::List chain_states(chains.size());
    for (std::size_t i = 0; i < chains.size(); ++i)
    {
        chain_states[i] = chains[i].save_state();
    }
    w.put_list("chains", chain_states);
#define MOIRE_PUT(field) w.put(#field, field);
    MOIRE_MCMC_STATE(MOIRE_PUT)
#undef MOIRE_PUT
    w.put("swap_engine", swap_sampler.engine_state());
    return w.list();
}

void MCMC::load_state(Rcpp::List state)
{
    state_io::Reader in(state, "run");
    check_dimension(in, "format", checkpoint_state_format);
    check_dimension(in, "num_tempered_chains", static_cast<long long>(chains.size()));
    SEXP raw_chains = in.at("chains");
    if (TYPEOF(raw_chains) != VECSXP)
    {
        throw std::runtime_error("checkpoint field `chains` is not a list");
    }
    Rcpp::List chain_states(raw_chains);
    if (chain_states.size() != static_cast<R_xlen_t>(chains.size()))
    {
        throw std::runtime_error("checkpoint field `chains` has length " +
                                 std::to_string(chain_states.size()) +
                                 " where this run has " +
                                 std::to_string(chains.size()));
    }
    for (std::size_t i = 0; i < chains.size(); ++i)
    {
        if (TYPEOF(chain_states[i]) != VECSXP)
        {
            throw std::runtime_error("checkpoint chain entry is not a list");
        }
        chains[i].load_state(Rcpp::List(chain_states[i]));
    }
#define MOIRE_GET(field) in.get(#field, field);
    MOIRE_MCMC_STATE(MOIRE_GET)
#undef MOIRE_GET
    std::string engine;
    in.get("swap_engine", engine);
    in.finish();

    swap_sampler.set_engine_state(engine);
    swap_sampler.reset_carried_state();
}

/// Compare two runs of `sweeps` sweeps from `args`: run 0 canonicalizes in
/// place every `checkpoint_every` sweeps; run 1 saves state and loads it into
/// a freshly built load-mode MCMC (reusing the existing GenotypingData) at
/// those points (or only at `resume_at` when positive). Returns both runs'
/// state after every sweep so the first differing sweep and field can be named.
// [[Rcpp::export]]
Rcpp::List checkpoint_trace_probe(Rcpp::List args, int sweeps, int checkpoint_every,
                                  int resume_at = 0)
{
    if (sweeps < 1)
    {
        Rcpp::stop("`sweeps` must be positive");
    }
    if (checkpoint_every < 1)
    {
        Rcpp::stop("`checkpoint_every` must be positive");
    }
    Parameters params(args);
    GenotypingData genotyping_data(args);
    const auto build_live = [&] {
        auto mcmc = std::make_unique<MCMC>(genotyping_data, params);
        if (mcmc->initialization_failed)
        {
            Rcpp::stop("initialization failed");
        }
        return mcmc;
    };
    std::unique_ptr<MCMC> runs[2] = {build_live(), build_live()};
    struct RunsShutdownGuard
    {
        std::unique_ptr<MCMC> (&r)[2];
        ~RunsShutdownGuard()
        {
            for (int k = 0; k < 2; ++k)
            {
                if (r[k])
                {
                    r[k]->shutdown_pool();
                }
            }
        }
    } shutdown_guard{runs};
    Rcpp::List traces[2] = {Rcpp::List(sweeps), Rcpp::List(sweeps)};
    for (int done = 0; done < sweeps; ++done)
    {
        for (int k = 0; k < 2; ++k)
        {
            auto &mcmc = runs[k];
            if (done < params.burnin)
            {
                mcmc->burnin(done);
            }
            else
            {
                mcmc->sample(done - params.burnin);
            }
            const int now = done + 1;
            if (now % checkpoint_every == 0)
            {
                if (k == 0)
                {
                    mcmc->canonicalize();
                }
                else if (resume_at == 0 or now == resume_at)
                {
                    Rcpp::List state = mcmc->save_state();
                    mcmc = MCMC::for_load(genotyping_data, params);
                    mcmc->load_state(state);
                }
                else
                {
                    mcmc->canonicalize();
                }
            }
            traces[k][done] = mcmc->save_state();
        }
    }
    return Rcpp::List::create(Rcpp::Named("in_place") = traces[0],
                              Rcpp::Named("resumed") = traces[1]);
}

/// Test probe: run `sweeps` sweeps, then report engine states, tx_evals_,
/// llik and prior immediately before and after MCMC::canonicalize().
// [[Rcpp::export]]
Rcpp::List checkpoint_canonicalize_probe(Rcpp::List args, int sweeps)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    {
        MCMC::PoolSession pool_session(mcmc);
        for (int done = 0; done < sweeps; ++done)
        {
            if (done < params.burnin)
            {
                mcmc.burnin(done);
            }
            else
            {
                mcmc.sample(done - params.burnin);
            }
        }
    }
    const std::size_t n = mcmc.chains.size();
    Rcpp::CharacterVector engines_before(n), engines_after(n);
    Rcpp::NumericVector tx_before(n), tx_after(n);
    Rcpp::NumericVector llik_before(n), llik_after(n);
    Rcpp::NumericVector prior_before(n), prior_after(n);

    Rcpp::List state_before = mcmc.save_state();
    Rcpp::List chains_before = state_before["chains"];
    const std::string swap_before = mcmc.swap_sampler.engine_state();
    for (std::size_t i = 0; i < n; ++i)
    {
        Rcpp::List c = chains_before[i];
        engines_before[i] = Rcpp::as<std::string>(c["engine"]);
        tx_before[i] = Rcpp::as<double>(c["tx_evals_"]);
        llik_before[i] = mcmc.chains[i].llik;
        prior_before[i] = mcmc.chains[i].prior;
    }

    mcmc.canonicalize();

    Rcpp::List state_after = mcmc.save_state();
    Rcpp::List chains_after = state_after["chains"];
    const std::string swap_after = mcmc.swap_sampler.engine_state();
    for (std::size_t i = 0; i < n; ++i)
    {
        Rcpp::List c = chains_after[i];
        engines_after[i] = Rcpp::as<std::string>(c["engine"]);
        tx_after[i] = Rcpp::as<double>(c["tx_evals_"]);
        llik_after[i] = mcmc.chains[i].llik;
        prior_after[i] = mcmc.chains[i].prior;
    }

    return Rcpp::List::create(
        Rcpp::Named("engines_before") = engines_before,
        Rcpp::Named("engines_after") = engines_after,
        Rcpp::Named("swap_engine_before") = swap_before,
        Rcpp::Named("swap_engine_after") = swap_after,
        Rcpp::Named("tx_evals_before") = tx_before,
        Rcpp::Named("tx_evals_after") = tx_after,
        Rcpp::Named("llik_before") = llik_before,
        Rcpp::Named("llik_after") = llik_after,
        Rcpp::Named("prior_before") = prior_before,
        Rcpp::Named("prior_after") = prior_after);
}

/// Test probe: construct an MCMC (in load mode or normal mode) from `args`,
/// load `state`, and return the re-saved state and per-chain llik/prior.
// [[Rcpp::export]]
Rcpp::List checkpoint_load_probe(Rcpp::List args, Rcpp::List state,
                                 bool use_load_mode = true)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    std::unique_ptr<MCMC> mcmc;
    if (use_load_mode)
    {
        mcmc = MCMC::for_load(genotyping_data, params);
    }
    else
    {
        mcmc = std::make_unique<MCMC>(genotyping_data, params);
        if (mcmc->initialization_failed)
        {
            return Rcpp::List::create(Rcpp::Named("initialization_failed") = true);
        }
    }
    mcmc->load_state(state);
    const std::size_t n = mcmc->chains.size();
    Rcpp::NumericVector llik(n), prior(n);
    for (std::size_t i = 0; i < n; ++i)
    {
        llik[i] = mcmc->chains[i].llik;
        prior[i] = mcmc->chains[i].prior;
    }
    return Rcpp::List::create(
        Rcpp::Named("initialization_failed") = mcmc->initialization_failed,
        Rcpp::Named("state") = mcmc->save_state(),
        Rcpp::Named("llik") = llik,
        Rcpp::Named("prior") = prior);
}
