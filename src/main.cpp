
#include "main.h"

#include "genotyping_data.h"
#include "mcmc_progress_bar.h"
#include "mcmc_utils.h"
#include "parameters.h"

#include <progress.hpp>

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
        Rcpp::List chain_acceptance_rates;
        chain_acceptance_rates.push_back(Rcpp::wrap(chain.p_accept));
        chain_acceptance_rates.push_back(Rcpp::wrap(chain.m_accept));
        chain_acceptance_rates.push_back(Rcpp::wrap(chain.eps_neg_accept));
        chain_acceptance_rates.push_back(Rcpp::wrap(chain.eps_pos_accept));
        chain_acceptance_rates.push_back(Rcpp::wrap(chain.eff_coi_accept));
        chain_acceptance_rates.push_back(Rcpp::wrap(chain.sample_accept));
        chain_acceptance_rates.push_back(Rcpp::wrap(chain.mean_coi_accept));
        chain_acceptance_rates.push_back(Rcpp::wrap(chain.drift_accept));
        chain_acceptance_rates.push_back(Rcpp::wrap(chain.p_anc_accept));
        chain_acceptance_rates.push_back(Rcpp::IntegerVector::create(chain.drift_mean_accept, chain.drift_conc_accept));
        chain_acceptance_rates.push_back(Rcpp::wrap(chain.split_accept));
        chain_acceptance_rates.push_back(Rcpp::wrap(chain.split_attempt));
        chain_acceptance_rates.push_back(Rcpp::wrap(chain.split_blocked));
        chain_acceptance_rates.push_back(Rcpp::wrap(chain.label_accept));
        chain_acceptance_rates.push_back(Rcpp::wrap(chain.label_attempt));
        chain_acceptance_rates.push_back(Rcpp::wrap(chain.merge_accept));
        chain_acceptance_rates.push_back(Rcpp::wrap(chain.merge_attempt));

        Rcpp::StringVector acceptance_rate_names;
        acceptance_rate_names.push_back("allele_freq_accept");
        acceptance_rate_names.push_back("coi_accept");
        acceptance_rate_names.push_back("eps_neg_accept");
        acceptance_rate_names.push_back("eps_pos_accept");
        acceptance_rate_names.push_back("eff_coi_accept");
        acceptance_rate_names.push_back("full_sample_accept");
        acceptance_rate_names.push_back("mean_coi_accept");
        acceptance_rate_names.push_back("drift_accept");
        acceptance_rate_names.push_back("ancestral_freq_accept");
        acceptance_rate_names.push_back("drift_hyper_accept");
        acceptance_rate_names.push_back("split_accept");
        acceptance_rate_names.push_back("split_attempt");
        acceptance_rate_names.push_back("split_blocked");
        acceptance_rate_names.push_back("label_accept");
        acceptance_rate_names.push_back("label_attempt");
        acceptance_rate_names.push_back("merge_accept");
        acceptance_rate_names.push_back("merge_attempt");
        if (params.spatial)
        {
            const auto &field = chain.spatial_field_;
            chain_acceptance_rates.push_back(Rcpp::IntegerVector::create(
                field.w_accept, field.w_attempt, field.ell_accept,
                field.ell_attempt));
            acceptance_rate_names.push_back("spatial_accept");
            chain_acceptance_rates.push_back(Rcpp::IntegerVector::create(
                field.coi_w_accept, field.coi_w_attempt, field.coi_ell_accept,
                field.coi_ell_attempt, field.coi_scale_accept,
                field.coi_scale_attempt, field.coi_alpha_accept,
                field.coi_alpha_attempt));
            acceptance_rate_names.push_back("coi_spatial_accept");
        }
        chain_acceptance_rates.names() = acceptance_rate_names;
        acceptance_rates.push_back(chain_acceptance_rates);

        Rcpp::List chain_sampling_variances;
        chain_sampling_variances.push_back(Rcpp::wrap(chain.p_prop_var));
        chain_sampling_variances.push_back(Rcpp::wrap(chain.eps_neg_var));
        chain_sampling_variances.push_back(Rcpp::wrap(chain.eps_pos_var));
        chain_sampling_variances.push_back(Rcpp::wrap(chain.r_var));
        chain_sampling_variances.push_back(Rcpp::wrap(chain.eff_coi_var));
        chain_sampling_variances.push_back(Rcpp::wrap(chain.mean_coi_var));
        chain_sampling_variances.push_back(Rcpp::wrap(chain.drift_var));

        Rcpp::StringVector sampling_variance_names{
            "allele_freq_var", "eps_neg_var", "eps_pos_var",
            "r_var",           "eff_coi_var", "mean_coi_var",
            "drift_var"};
        chain_sampling_variances.names() = sampling_variance_names;
        sampling_variances.push_back(chain_sampling_variances);
    }

    Rcpp::List res;
    res.push_back(Rcpp::wrap(mcmc.llik_burnin));
    res.push_back(Rcpp::wrap(mcmc.llik_sample));
    res.push_back(Rcpp::wrap(mcmc.prior_burnin));
    res.push_back(Rcpp::wrap(mcmc.prior_sample));
    res.push_back(Rcpp::wrap(mcmc.posterior_burnin));
    res.push_back(Rcpp::wrap(mcmc.posterior_sample));
    res.push_back(Rcpp::wrap(mcmc.data_llik_store));
    res.push_back(Rcpp::wrap(mcmc.m_store));
    // A plain vector unless there is one COI mean per population.
    if (params.population_coi)
    {
        res.push_back(Rcpp::wrap(mcmc.mean_coi_store));
    }
    else
    {
        res.push_back(Rcpp::wrap(mcmc.mean_coi_store[0]));
    }
    res.push_back(Rcpp::wrap(mcmc.p_store));
    res.push_back(Rcpp::wrap(mcmc.eps_neg_store));
    res.push_back(Rcpp::wrap(mcmc.eps_pos_store));
    res.push_back(Rcpp::wrap(mcmc.r_store));
    if (params.count_observation)
    {
        res.push_back(Rcpp::wrap(mcmc.kappa_store));
        res.push_back(Rcpp::wrap(mcmc.kappa_mu_store));
        res.push_back(Rcpp::wrap(mcmc.kappa_sigma_store));
    }
    // Only under the co-transmission model, so that a default run returns
    // exactly the fields it always has.
    if (params.co_transmission)
    {
        res.push_back(Rcpp::wrap(mcmc.b_store));
        res.push_back(Rcpp::wrap(mcmc.omega_store));
        res.push_back(Rcpp::wrap(mcmc.psi_store));
    }
    res.push_back(Rcpp::wrap(mcmc.latent_genotypes_store));
    res.push_back(Rcpp::wrap(mcmc.z_store));
    res.push_back(Rcpp::wrap(mcmc.membership_store));
    res.push_back(Rcpp::wrap(mcmc.pi_store));
    res.push_back(Rcpp::wrap(mcmc.drift_store));
    res.push_back(Rcpp::wrap(mcmc.p_anc_store));
    res.push_back(Rcpp::wrap(mcmc.drift_mean_store));
    res.push_back(Rcpp::wrap(mcmc.drift_conc_store));
    res.push_back(Rcpp::wrap(mcmc.genotyping_data.observed_coi));
    res.push_back(Rcpp::wrap(mcmc.swap_store));
    res.push_back(Rcpp::wrap(mcmc.swap_acceptances));
    res.push_back(Rcpp::wrap(mcmc.swap_barriers));
    res.push_back(Rcpp::wrap(mcmc.temp_gradient));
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
    res.push_back(Rcpp::wrap(acceptance_rates));
    res.push_back(Rcpp::wrap(sampling_variances));
    res.push_back(label_schedule);
    res.push_back(Rcpp::wrap(max_runtime_reached));
    res.push_back(Rcpp::wrap(runtime));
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
        res.push_back(knots);
        res.push_back(Rcpp::wrap(mcmc.spatial_field_store));
        res.push_back(Rcpp::wrap(mcmc.spatial_length_store));
        res.push_back(Rcpp::wrap(mcmc.spatial_baseline_store));
        res.push_back(Rcpp::wrap(mcmc.spatial_loading_store));
        res.push_back(resistance);
        res.push_back(params.resistance_allele + 1);
        res.push_back(Rcpp::wrap(mcmc.resistance_field_store));
        res.push_back(Rcpp::wrap(mcmc.resistance_length_store));
        res.push_back(Rcpp::wrap(mcmc.resistance_scale_store));
        res.push_back(Rcpp::wrap(mcmc.resistance_baseline_store));
        res.push_back(Rcpp::wrap(mcmc.coi_field_store));
        res.push_back(Rcpp::wrap(mcmc.coi_length_store));
        res.push_back(Rcpp::wrap(mcmc.coi_scale_store));
        res.push_back(Rcpp::wrap(mcmc.coi_baseline_store));
    }


    Rcpp::StringVector res_names;
    res_names.push_back("llik_burnin");
    res_names.push_back("llik_sample");
    res_names.push_back("prior_burnin");
    res_names.push_back("prior_sample");
    res_names.push_back("posterior_burnin");
    res_names.push_back("posterior_sample");
    res_names.push_back("data_llik");
    res_names.push_back("coi");
    res_names.push_back("lam_coi");
    res_names.push_back("allele_freqs");
    res_names.push_back("eps_neg");
    res_names.push_back("eps_pos");
    res_names.push_back("relatedness");
    if (params.count_observation)
    {
        res_names.push_back("within_host_evenness");
        res_names.push_back("evenness_log_mean");
        res_names.push_back("evenness_log_sd");
    }
    if (params.co_transmission)
    {
        res_names.push_back("co_transmitting");
        res_names.push_back("co_transmission_fraction");
        res_names.push_back("co_transmission_duplication");
    }
    res_names.push_back("latent_genotypes");
    res_names.push_back("population_labels");
    res_names.push_back("population_membership");
    res_names.push_back("population_weights");
    res_names.push_back("population_drift");
    res_names.push_back("ancestral_freqs");
    res_names.push_back("population_drift_mean");
    res_names.push_back("population_drift_concentration");
    res_names.push_back("observed_coi");
    res_names.push_back("swap_store");
    res_names.push_back("swap_acceptances");
    res_names.push_back("swap_barriers");
    res_names.push_back("temp_gradient");
    res_names.push_back("acceptance_rates");
    res_names.push_back("sampling_variances");
    res_names.push_back("label_schedule");
    res_names.push_back("max_runtime_reached");
    res_names.push_back("total_runtime");
    if (params.spatial)
    {
        res_names.push_back("spatial_knots");
        res_names.push_back("spatial_field");
        res_names.push_back("spatial_length");
        res_names.push_back("spatial_baseline");
        res_names.push_back("spatial_loading");
        res_names.push_back("resistance_loci");
        res_names.push_back("resistance_allele");
        res_names.push_back("resistance_field");
        res_names.push_back("resistance_length");
        res_names.push_back("resistance_scale");
        res_names.push_back("resistance_baseline");
        res_names.push_back("coi_field");
        res_names.push_back("coi_length");
        res_names.push_back("coi_scale");
        res_names.push_back("coi_baseline");
    }

    res.names() = res_names;
    return res;
}