
#include "main.h"

#include "driver.h"
#include "genotyping_data.h"
#include "mcmc_progress_bar.h"
#include "mcmc_utils.h"
#include "parameters.h"

#include <progress.hpp>
#include <utility>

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

    int window_size = 0;
    if (args.containsElementNamed("window"))
    {
        window_size = MCMCDriver::parse_window_arg(args["window"]);
    }
    const int interrupt_after = MCMCDriver::parse_interrupt_after_arg(args);

    MCMCDriver driver(std::move(params), std::move(genotyping_data),
                      window_size, MCMCDriver::SinkMode::Accumulate,
                      interrupt_after);
    if (driver.initialization_failed())
    {
        return driver.initialization_failure_list();
    }

    const Parameters &p = driver.params();
    MCMCProgressBar pb(p.burnin, p.samples, p.use_message);
    Progress progress(p.burnin + p.samples, p.verbose, pb);
    pb.set_llik(driver.mcmc().get_llik());

    const auto on_sweep = [&](bool is_sampling, int phase_step_done) {
        if (p.verbose && p.simple_verbose && (phase_step_done % 100) == 0)
        {
            if (is_sampling)
            {
                UtilFunctions::print("Chain ", p.chain_number, ":",
                                     phase_step_done, "/",
                                     p.burnin + p.samples, "completed");
            }
            else
            {
                UtilFunctions::print("Chain", p.chain_number, ":",
                                     phase_step_done, "/",
                                     p.burnin + p.samples, "completed");
            }
        }
        else if (!p.simple_verbose)
        {
            pb.set_llik(driver.mcmc().get_posterior());
            pb.set_hot_chain(driver.mcmc().get_hot_chain());
            progress.increment();
        }
    };

    {
        MCMC::PoolSession pool_session(driver.mcmc());
        while (!driver.is_done())
        {
            driver.step(on_sweep);
        }
    }

    return driver.result();
}

Rcpp::List build_mcmc_result(MCMC const &mcmc, bool max_runtime_reached,
                             float runtime)
{
    const Parameters &params = mcmc.params;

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
    if (params.biomass_dropout)
    {
        res.add("template_biomass", mcmc.template_biomass_store);
        if (params.has_parasite_density)
        {
            res.add("biomass_calibration", mcmc.biomass_calibration_store);
        }
    }
    if (params.eps_pos_density)
    {
        res.add("eps_pos_density_slope", mcmc.eps_pos_density_slope_store);
        res.add("eps_pos_hier_mu", mcmc.eps_pos_hier_mu_store);
        res.add("eps_pos_hier_sigma", mcmc.eps_pos_hier_sigma_store);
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
        if (params.site_field_use_nuts)
        {
            auto const &sf = mcmc.chains[mcmc.swap_indices[0]].site_field();
            auto summarize_one = [](block_nuts::BlockNutsState const &st) {
                const double mean_acc =
                    st.attempts > 0 ? st.accept_stat_sum / st.attempts : 0.0;
                const double mean_steps =
                    st.attempts > 0
                        ? static_cast<double>(st.total_leapfrog_steps) /
                              st.attempts
                        : 0.0;
                const double div_rate =
                    st.attempts > 0
                        ? static_cast<double>(st.divergences) / st.attempts
                        : 0.0;
                return Rcpp::List::create(
                    Rcpp::Named("attempts") = st.attempts,
                    Rcpp::Named("accepts") = st.accepts,
                    Rcpp::Named("mean_accept_stat") = mean_acc,
                    Rcpp::Named("divergences") = st.divergences,
                    Rcpp::Named("divergence_rate") = div_rate,
                    Rcpp::Named("burnin_divergences") = st.burnin_divergences,
                    Rcpp::Named("mean_leapfrog_steps") = mean_steps,
                    Rcpp::Named("max_depth_hits") = st.max_depth_hits,
                    Rcpp::Named("step_size") = st.step_size);
            };
            auto summarize_vec =
                [](std::vector<block_nuts::BlockNutsState> const &vec) {
                    long long attempts = 0, accepts = 0, divs = 0, wdivs = 0;
                    long long steps = 0, max_hits = 0;
                    double acc_sum = 0.0;
                    std::vector<double> eps(vec.size());
                    for (std::size_t i = 0; i < vec.size(); ++i)
                    {
                        attempts += vec[i].attempts;
                        accepts += vec[i].accepts;
                        acc_sum += vec[i].accept_stat_sum;
                        divs += vec[i].divergences;
                        wdivs += vec[i].burnin_divergences;
                        steps += vec[i].total_leapfrog_steps;
                        max_hits += vec[i].max_depth_hits;
                        eps[i] = vec[i].step_size;
                    }
                    const double mean_acc =
                        attempts > 0 ? acc_sum / attempts : 0.0;
                    const double mean_steps =
                        attempts > 0 ? static_cast<double>(steps) / attempts
                                     : 0.0;
                    const double div_rate =
                        attempts > 0 ? static_cast<double>(divs) / attempts
                                     : 0.0;
                    return Rcpp::List::create(
                        Rcpp::Named("attempts") = static_cast<double>(attempts),
                        Rcpp::Named("accepts") = static_cast<double>(accepts),
                        Rcpp::Named("mean_accept_stat") = mean_acc,
                        Rcpp::Named("divergences") = static_cast<double>(divs),
                        Rcpp::Named("divergence_rate") = div_rate,
                        Rcpp::Named("burnin_divergences") =
                            static_cast<double>(wdivs),
                        Rcpp::Named("mean_leapfrog_steps") = mean_steps,
                        Rcpp::Named("max_depth_hits") =
                            static_cast<double>(max_hits),
                        Rcpp::Named("step_sizes") = eps);
                };
            res.add(
                "site_field_nuts_diagnostics",
                Rcpp::List::create(
                    Rcpp::Named("joint") = summarize_one(sf.nuts_joint),
                    Rcpp::Named("anc_held") = summarize_vec(sf.nuts_anc_held),
                    Rcpp::Named("hyper_centered") =
                        summarize_one(sf.nuts_hyper_centered)));
        }
    }
    if (params.freq_use_nuts)
    {
        auto const &fn = mcmc.chains[0].freq_nuts_state();
        auto summarize_one = [](block_nuts::BlockNutsState const &st) {
            const double mean_accept =
                st.attempts > 0
                    ? st.accept_stat_sum / static_cast<double>(st.attempts)
                    : NA_REAL;
            const double mean_steps =
                st.attempts > 0
                    ? static_cast<double>(st.total_leapfrog_steps) /
                          static_cast<double>(st.attempts)
                    : NA_REAL;
            return Rcpp::List::create(
                Rcpp::Named("dim") = st.dim,
                Rcpp::Named("step_size") = st.step_size,
                Rcpp::Named("frozen") = st.frozen,
                Rcpp::Named("attempts") = st.attempts,
                Rcpp::Named("accepts") = st.accepts,
                Rcpp::Named("mean_accept_stat") = mean_accept,
                Rcpp::Named("divergences") = st.divergences,
                Rcpp::Named("burnin_divergences") = st.burnin_divergences,
                Rcpp::Named("infeasible_starts") = st.infeasible_starts,
                Rcpp::Named("mean_leapfrog_steps") = mean_steps,
                Rcpp::Named("max_depth_hits") = st.max_depth_hits);
        };
        auto summarize_vec = [&](std::vector<block_nuts::BlockNutsState> const &vec) {
            int attempts = 0;
            int accepts = 0;
            int divergences = 0;
            int burnin_divergences = 0;
            int infeasible_starts = 0;
            int max_depth_hits = 0;
            long long total_steps = 0;
            double accept_stat_sum = 0.0;
            std::vector<double> step_sizes;
            for (auto const &st : vec)
            {
                if (st.dim <= 0)
                {
                    continue;
                }
                attempts += st.attempts;
                accepts += st.accepts;
                divergences += st.divergences;
                burnin_divergences += st.burnin_divergences;
                infeasible_starts += st.infeasible_starts;
                max_depth_hits += st.max_depth_hits;
                total_steps += st.total_leapfrog_steps;
                accept_stat_sum += st.accept_stat_sum;
                step_sizes.push_back(st.step_size);
            }
            return Rcpp::List::create(
                Rcpp::Named("blocks") = static_cast<int>(step_sizes.size()),
                Rcpp::Named("step_sizes") = step_sizes,
                Rcpp::Named("attempts") = attempts,
                Rcpp::Named("accepts") = accepts,
                Rcpp::Named("mean_accept_stat") =
                    attempts > 0 ? accept_stat_sum / static_cast<double>(attempts)
                                 : NA_REAL,
                Rcpp::Named("divergences") = divergences,
                Rcpp::Named("burnin_divergences") = burnin_divergences,
                Rcpp::Named("infeasible_starts") = infeasible_starts,
                Rcpp::Named("mean_leapfrog_steps") =
                    attempts > 0 ? static_cast<double>(total_steps) /
                                       static_cast<double>(attempts)
                                 : NA_REAL,
                Rcpp::Named("max_depth_hits") = max_depth_hits);
        };
        std::vector<block_nuts::BlockNutsState> flat_p;
        for (auto const &row : fn.nuts_p)
        {
            for (auto const &st : row)
            {
                flat_p.push_back(st);
            }
        }
        res.add("freq_nuts_diagnostics",
                Rcpp::List::create(
                    Rcpp::Named("p") = summarize_vec(flat_p),
                    Rcpp::Named("p_anc") = summarize_vec(fn.nuts_p_anc),
                    Rcpp::Named("joint_locus") =
                        summarize_vec(fn.nuts_joint_locus),
                    Rcpp::Named("drift_centered") =
                        summarize_one(fn.nuts_drift_centered),
                    Rcpp::Named("drift_nc") = summarize_one(fn.nuts_drift_nc),
                    Rcpp::Named("drift_hyper") =
                        summarize_one(fn.nuts_drift_hyper)));
    }
    if ((params.count_observation or params.biomass_dropout) and
        params.within_host_use_nuts)
    {
        auto const &cold = mcmc.chains[mcmc.swap_indices[0]];
        auto summarize_vec =
            [](std::vector<block_nuts::BlockNutsState> const &vec) {
                long long attempts = 0;
                long long accepts = 0;
                long long divs = 0;
                long long bdivs = 0;
                long long steps = 0;
                long long max_hits = 0;
                long long infeasible = 0;
                double acc_sum = 0.0;
                std::vector<double> eps(vec.size());
                for (std::size_t i = 0; i < vec.size(); ++i)
                {
                    attempts += vec[i].attempts;
                    accepts += vec[i].accepts;
                    acc_sum += vec[i].accept_stat_sum;
                    divs += vec[i].divergences;
                    bdivs += vec[i].burnin_divergences;
                    steps += vec[i].total_leapfrog_steps;
                    max_hits += vec[i].max_depth_hits;
                    infeasible += vec[i].infeasible_starts;
                    eps[i] = vec[i].step_size;
                }
                const double mean_acc =
                    attempts > 0 ? acc_sum / static_cast<double>(attempts)
                                 : 0.0;
                const double mean_steps =
                    attempts > 0
                        ? static_cast<double>(steps) /
                              static_cast<double>(attempts)
                        : 0.0;
                const double div_rate =
                    attempts > 0
                        ? static_cast<double>(divs) /
                              static_cast<double>(attempts)
                        : 0.0;
                return Rcpp::List::create(
                    Rcpp::Named("attempts") = static_cast<double>(attempts),
                    Rcpp::Named("accepts") = static_cast<double>(accepts),
                    Rcpp::Named("mean_accept_stat") = mean_acc,
                    Rcpp::Named("divergences") = static_cast<double>(divs),
                    Rcpp::Named("divergence_rate") = div_rate,
                    Rcpp::Named("burnin_divergences") =
                        static_cast<double>(bdivs),
                    Rcpp::Named("mean_leapfrog_steps") = mean_steps,
                    Rcpp::Named("max_depth_hits") =
                        static_cast<double>(max_hits),
                    Rcpp::Named("infeasible_starts") =
                        static_cast<double>(infeasible),
                    Rcpp::Named("step_sizes") = eps);
            };
        NamedList diag;
        diag.add("count_sample", summarize_vec(cold.count_sample_nuts_));
        res.add("within_host_nuts_diagnostics", diag.list());
    }
    res.add("population_drift_mean", mcmc.drift_mean_store);
    res.add("population_drift_concentration", mcmc.drift_conc_store);
    res.add("observed_coi", mcmc.genotyping_data.observed_coi);
    std::vector<float> swap_barriers = mcmc.swap_barriers;
    for (size_t i = 0; i < swap_barriers.size(); ++i)
    {
        swap_barriers[i] /= (mcmc.num_swaps / 2);
    }
    res.add("swap_store", mcmc.swap_store);
    res.add("swap_acceptances", mcmc.swap_acceptances);
    res.add("swap_barriers", swap_barriers);
    res.add("temp_gradient", mcmc.temp_gradient);
    res.add("acceptance_rates", acceptance_rates);
    res.add("sampling_variances", sampling_variances);
    res.add("label_schedule", label_schedule);
    res.add("max_runtime_reached", max_runtime_reached);
    res.add("total_runtime", runtime);
    return res.list();
}