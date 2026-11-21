
#include "main.h"

#include "genotyping_data.h"
#include "mcmc_progress_bar.h"
#include "mcmc_utils.h"
#include "parameters.h"

#include <progress.hpp>

namespace
{
/// A list built one field at a time, each value added with its name, so
/// that names and values cannot fall out of step.
class NamedList
{
   public:
    template <typename T>
    void add(const char *name, T const &value)
    {
        values_.push_back(Rcpp::wrap(value));
        names_.push_back(name);
    }
    Rcpp::List list()
    {
        values_.names() = names_;
        return values_;
    }

   private:
    Rcpp::List values_;
    Rcpp::CharacterVector names_;
};
}  // namespace

//----------------------------------------------
// [[Rcpp::export(name='run_mcmc_rcpp')]]
Rcpp::List run_mcmc(Rcpp::List args)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);

    if (params.verbose && !params.simple_verbose)
    {
        UtilFunctions::print("-- Starting MCMC --");
        UtilFunctions::print("Total Burnin:", params.burnin);
        UtilFunctions::print("Total Samples:", params.samples);
        UtilFunctions::print("Thinning:", params.thin);
        UtilFunctions::print("Allow Relatedness:",
                             params.allow_relatedness ? "Yes" : "No");
        UtilFunctions::print("Parallel Tempering:",
                             params.pt_chains.size() > 1 ? "Yes" : "No");
        UtilFunctions::print("Adapt Temperature:",
                             params.adapt_temp ? "Yes" : "No");
        UtilFunctions::print("Populations:", params.num_populations);
    }

    enum events {
        START_COMPUTATION
    };
    
    Timer<events, std::chrono::minutes> timer;

    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::List failure = Rcpp::List::create(
            Rcpp::Named("initialization_failed") = true,
            Rcpp::Named("diagnostics") =
                mcmc.initialization_diagnostics.to_list());
        return failure;
    }

    MCMCProgressBar pb(params.burnin, params.samples, params.use_message);
    Progress p(params.burnin + params.samples, params.verbose, pb);
    pb.set_llik(mcmc.get_llik());

    int step = 0;
    timer.record_event(events::START_COMPUTATION);
    while (step < params.burnin && timer.time_since_event(events::START_COMPUTATION).count() < params.max_runtime)
    {
        Rcpp::checkUserInterrupt();
        mcmc.burnin(step);
        ++step;
        if (params.verbose && params.simple_verbose && (step % 100) == 0)
        {
            UtilFunctions::print("Chain", params.chain_number, ":", step, "/",
                                 params.burnin + params.samples, "completed");
        }
        else if (!params.simple_verbose)
        {
            pb.set_llik(mcmc.get_posterior());
            pb.set_hot_chain(mcmc.get_hot_chain());
            p.increment();
        }
    }

    step = 0;
    while (step < params.samples && timer.time_since_event(events::START_COMPUTATION).count() < params.max_runtime)
    {
        Rcpp::checkUserInterrupt();
        mcmc.sample(step);
        ++step;
        if (params.verbose && params.simple_verbose && (step % 100) == 0)
        {
            UtilFunctions::print("Chain ", params.chain_number, ":", step, "/",
                                 params.burnin + params.samples, "completed");
        }
        else if (!params.simple_verbose)
        {
            pb.set_llik(mcmc.get_posterior());
            pb.set_hot_chain(mcmc.get_hot_chain());
            p.increment();
        }
    }

    bool max_runtime_reached = timer.time_since_event(events::START_COMPUTATION).count() >= params.max_runtime && step < params.samples;

    mcmc.finalize();
    float runtime = timer.time_since_event(events::START_COMPUTATION).count();

    Rcpp::List acceptance_rates;
    Rcpp::List sampling_variances;

    for (const auto &chain : mcmc.chains)
    {
        NamedList rates;
        rates.add("allele_freq_accept", chain.p_accept);
        rates.add("coi_accept", chain.m_accept);
        rates.add("eps_neg_accept", chain.eps_neg_accept);
        rates.add("eps_pos_accept", chain.eps_pos_accept);
        rates.add("eff_coi_accept", chain.eff_coi_accept);
        rates.add("full_sample_accept", chain.sample_accept);
        rates.add("mean_coi_accept", chain.mean_coi_accept);
        rates.add("drift_accept", chain.drift_accept);
        rates.add("ancestral_freq_accept", chain.p_anc_accept);
        rates.add("drift_hyper_accept",
                  Rcpp::IntegerVector::create(chain.drift_mean_accept,
                                              chain.drift_conc_accept));
        rates.add("split_accept", chain.split_accept);
        rates.add("split_attempt", chain.split_attempt);
        rates.add("split_blocked", chain.split_blocked);
        rates.add("label_accept", chain.label_accept);
        rates.add("label_attempt", chain.label_attempt);
        rates.add("merge_accept", chain.merge_accept);
        rates.add("merge_attempt", chain.merge_attempt);
        if (params.spatial)
        {
            const auto &field = chain.spatial_field_;
            rates.add("spatial_accept",
                      Rcpp::IntegerVector::create(
                          field.w_accept, field.w_attempt, field.ell_accept,
                          field.ell_attempt));
            rates.add("coi_spatial_accept",
                      Rcpp::IntegerVector::create(
                          field.coi_w_accept, field.coi_w_attempt,
                          field.coi_ell_accept, field.coi_ell_attempt,
                          field.coi_scale_accept, field.coi_scale_attempt,
                          field.coi_alpha_accept, field.coi_alpha_attempt));
        }
        if (params.clone_sharing)
        {
            rates.add("founder_mismatch_accept", chain.founder_mismatch_accept);
        }
        if (params.kin_table_moves)
        {
            rates.add("kin_carrier_accept", chain.kin_accept[0]);
            rates.add("kin_carrier_attempt", chain.kin_attempt[0]);
            rates.add("kin_member_accept", chain.kin_accept[1]);
            rates.add("kin_member_attempt", chain.kin_attempt[1]);
            rates.add("kin_pair_accept", chain.kin_accept[2]);
            rates.add("kin_pair_attempt", chain.kin_attempt[2]);
            rates.add("kin_sib_accept", chain.kin_accept[3]);
            rates.add("kin_sib_attempt", chain.kin_attempt[3]);
        }
        if (params.clone_sharing)
        {
            rates.add("founder_phase_accept", chain.founder_phase_accept);
            rates.add("founder_phase_attempt", chain.founder_phase_attempt);
        }
        if (params.clone_sharing and params.num_populations > 1)
        {
            rates.add("clone_group_attempt", chain.clone_group_attempts);
            rates.add("clone_group_capped", chain.clone_group_capped);
        }
        if (params.clone_families)
        {
            rates.add("group_drift_accept", chain.group_drift_accept);
            rates.add("clone_split_accept", chain.clone_split_accept);
            rates.add("clone_split_attempt", chain.clone_split_attempt);
            rates.add("clone_merge_accept", chain.clone_merge_accept);
            rates.add("clone_merge_attempt", chain.clone_merge_attempt);
            rates.add("group_status_accept", chain.group_status_accept);
            rates.add("group_status_attempt", chain.group_status_attempt);
            if (params.group_exchange)
            {
                rates.add("absorb_accept", chain.absorb_accept);
                rates.add("absorb_attempt", chain.absorb_attempt);
                rates.add("release_accept", chain.release_accept);
                rates.add("release_attempt", chain.release_attempt);
            }
        }
        acceptance_rates.push_back(rates.list());

        NamedList variances;
        variances.add("allele_freq_var", chain.p_prop_var);
        variances.add("eps_neg_var", chain.eps_neg_var);
        variances.add("eps_pos_var", chain.eps_pos_var);
        variances.add("r_var", chain.r_var);
        variances.add("eff_coi_var", chain.eff_coi_var);
        variances.add("mean_coi_var", chain.mean_coi_var);
        variances.add("drift_var", chain.drift_var);
        if (params.clone_sharing)
        {
            variances.add("founder_mismatch_var", chain.founder_mismatch_var);
        }
        if (params.clone_families)
        {
            variances.add("group_drift_var", chain.group_drift_var);
        }
        sampling_variances.push_back(variances.list());
    }

    // Label sweep schedule per chain: the Gibbs cadence in force after
    // burn-in and, with label_gibbs_interval = "auto", the two velocities
    // (expected label switches per unit cost) it was chosen from.
    Rcpp::List label_schedule;
    for (const auto &chain : mcmc.chains)
    {
        label_schedule.push_back(Rcpp::NumericVector::create(
            Rcpp::Named("gibbs_interval") = chain.label_gibbs_interval_used(),
            Rcpp::Named("velocity_gibbs") =
                chain.label_schedule_.velocity_gibbs,
            Rcpp::Named("velocity_mixed") =
                chain.label_schedule_.velocity_mixed,
            Rcpp::Named("switches_gibbs") =
                chain.label_schedule_.switches_gibbs,
            Rcpp::Named("switches_mh") = chain.label_schedule_.switches_mh,
            Rcpp::Named("cost_gibbs") = chain.label_schedule_.cost_gibbs,
            Rcpp::Named("cost_mh") = chain.label_schedule_.cost_mh,
            Rcpp::Named("cost_other") = chain.label_schedule_.cost_other));
    }

    // design/fit-object.md describes each field.
    NamedList res;
    res.add("llik_burnin", mcmc.llik_burnin);
    res.add("llik_sample", mcmc.llik_sample);
    res.add("prior_burnin", mcmc.prior_burnin);
    res.add("prior_sample", mcmc.prior_sample);
    res.add("posterior_burnin", mcmc.posterior_burnin);
    res.add("posterior_sample", mcmc.posterior_sample);
    res.add("data_llik", mcmc.data_llik_store);
    res.add("coi", mcmc.m_store);
    // A plain vector unless there is one COI mean per population.
    if (params.population_coi)
    {
        res.add("lam_coi", mcmc.mean_coi_store);
    }
    else
    {
        res.add("lam_coi", mcmc.mean_coi_store[0]);
    }
    res.add("allele_freqs", mcmc.p_store);
    res.add("eps_neg", mcmc.eps_neg_store);
    res.add("eps_pos", mcmc.eps_pos_store);
    res.add("relatedness", mcmc.r_store);
    if (params.count_observation)
    {
        res.add("within_host_evenness", mcmc.kappa_store);
        res.add("evenness_log_mean", mcmc.kappa_mu_store);
        res.add("evenness_log_sd", mcmc.kappa_sigma_store);
    }
    // Only under the co-transmission model, so that a default run returns
    // exactly the fields it always has.
    if (params.co_transmission)
    {
        res.add("co_transmitting", mcmc.b_store);
        res.add("co_transmission_fraction", mcmc.omega_store);
        res.add("co_transmission_duplication", mcmc.psi_store);
    }
    if (params.clone_sharing)
    {
        // Each step's founders as a loci x clones matrix.
        const int num_loci = static_cast<int>(mcmc.genotyping_data.num_loci);
        Rcpp::List founders(mcmc.clone_founders_store.size());
        for (std::size_t t = 0; t < mcmc.clone_founders_store.size(); ++t)
        {
            Rcpp::IntegerVector step(mcmc.clone_founders_store[t].begin(),
                                     mcmc.clone_founders_store[t].end());
            step.attr("dim") =
                Rcpp::Dimension(num_loci, mcmc.clone_count_store[t]);
            founders[t] = step;
        }
        res.add("carried_clones", mcmc.carried_clones_store);
        res.add("clone_founders", founders);
        res.add("clone_fill_rate", mcmc.clone_fill_store);
        res.add("clone_concentration", mcmc.clone_concentration_store);
        res.add("founder_mismatch_rate", mcmc.founder_mismatch_store);
    }
    if (params.clone_families)
    {
        res.add("clone_family", mcmc.clone_family_store);
        if (params.group_parents == 2)
        {
            res.add("clone_parent_likeness", mcmc.clone_likeness_store);
        }
        if (params.parent_sides)
        {
            res.add("clone_side", mcmc.clone_side_store);
            res.add("member_side_rate", mcmc.member_side_rate_store);
            res.add("partial_side_rate", mcmc.partial_side_rate_store);
        }
        if (params.free_origin)
        {
            res.add("clone_origin", mcmc.clone_origin_store);
            res.add("clone_outsider_origin", mcmc.clone_outsider_store);
            if (params.descent_share)
            {
                res.add("outsider_local_rate", mcmc.outsider_local_rate_store);
            }
        }
        if (params.descent_share)
        {
            res.add("clone_descent_share", mcmc.clone_descent_store);
            res.add("clone_partial", mcmc.clone_partial_store);
            res.add("partial_member_rate", mcmc.partial_member_rate_store);
            if (params.outcross)
            {
                res.add("clone_outcross", mcmc.clone_outcross_store);
            }
        }
        res.add("group_drift", mcmc.group_drift_store);
        res.add("family_joining_rate", mcmc.family_joining_store);
    }
    res.add("latent_genotypes", mcmc.latent_genotypes_store);
    res.add("population_labels", mcmc.z_store);
    res.add("population_membership", mcmc.membership_store);
    res.add("population_weights", mcmc.pi_store);
    res.add("population_drift", mcmc.drift_store);
    res.add("ancestral_freqs", mcmc.p_anc_store);
    if (params.site_field)
    {
        res.add("site_field_variance", mcmc.site_field_variance_store);
        res.add("site_field_length", mcmc.site_field_length_store);
        res.add("site_field_nugget", mcmc.site_field_nugget_store);
    }
    res.add("population_drift_mean", mcmc.drift_mean_store);
    res.add("population_drift_concentration", mcmc.drift_conc_store);
    res.add("observed_coi", mcmc.genotyping_data.observed_coi);
    res.add("swap_store", mcmc.swap_store);
    res.add("swap_acceptances", mcmc.swap_acceptances);
    res.add("swap_barriers", mcmc.swap_barriers);
    res.add("temp_gradient", mcmc.temp_gradient);
    if (params.targeted_tempering)
    {
        // 1-based, for R.
        std::vector<int> tempered = mcmc.tempered_samples;
        for (int &i : tempered)
        {
            ++i;
        }
        res.add("tempered_samples", tempered);
        res.add("tempering_frozen_at", mcmc.tempering_frozen_at);
        if (params.tempering_transmission)
        {
            res.add("data_tx_llik", mcmc.data_tx_llik_store);
        }
    }
    res.add("acceptance_rates", acceptance_rates);
    res.add("sampling_variances", sampling_variances);
    res.add("label_schedule", label_schedule);
    res.add("max_runtime_reached", max_runtime_reached);
    res.add("total_runtime", runtime);
    if (params.spatial)
    {
        const int m = static_cast<int>(params.knot_x.size());
        Rcpp::NumericMatrix knots(m, 2);
        for (int i = 0; i < m; ++i)
        {
            knots(i, 0) = params.knot_x[i];
            knots(i, 1) = params.knot_y[i];
        }
        Rcpp::IntegerVector resistance(params.resistance_loci.size());
        for (std::size_t i = 0; i < params.resistance_loci.size(); ++i)
        {
            resistance[i] = params.resistance_loci[i] + 1;
        }
        res.add("spatial_knots", knots);
        res.add("spatial_field", mcmc.spatial_field_store);
        res.add("spatial_length", mcmc.spatial_length_store);
        res.add("spatial_baseline", mcmc.spatial_baseline_store);
        res.add("spatial_loading", mcmc.spatial_loading_store);
        res.add("resistance_loci", resistance);
        res.add("resistance_allele", params.resistance_allele + 1);
        res.add("resistance_field", mcmc.resistance_field_store);
        res.add("resistance_length", mcmc.resistance_length_store);
        res.add("resistance_scale", mcmc.resistance_scale_store);
        res.add("resistance_baseline", mcmc.resistance_baseline_store);
        res.add("coi_field", mcmc.coi_field_store);
        res.add("coi_length", mcmc.coi_length_store);
        res.add("coi_scale", mcmc.coi_scale_store);
        res.add("coi_baseline", mcmc.coi_baseline_store);
    }
    return res.list();
}