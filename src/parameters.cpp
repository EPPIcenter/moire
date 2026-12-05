
#include "parameters.h"

#include "mcmc_utils.h"

#include <cmath>
#include <limits>

Parameters::Parameters(const Rcpp::List &args)
{
    // MCMC
    verbose = UtilFunctions::r_to_bool(args["verbose"]);
    simple_verbose = UtilFunctions::r_to_bool(args["simple_verbose"]);
    use_message = UtilFunctions::r_to_bool(args["use_message"]);
    allow_relatedness = UtilFunctions::r_to_bool(args["allow_relatedness"]);
    chain_number = UtilFunctions::r_to_int(args["chain_number"]);
    thin = UtilFunctions::r_to_int(args["thin"]);
    burnin = UtilFunctions::r_to_int(args["burnin"]);
    samples = UtilFunctions::r_to_int(args["samples"]);
    pt_chains = UtilFunctions::r_to_vector_float(args["pt_chains"]);
    pt_num_threads = UtilFunctions::r_to_int(args["pt_num_threads"]);
    within_chain_threads = args.containsElementNamed("within_chain_threads")
                               ? UtilFunctions::r_to_int(args["within_chain_threads"])
                               : 1;
    if (within_chain_threads < 1)
    {
        within_chain_threads = 1;
    }
    parallel_kernels = args.containsElementNamed("parallel_kernels") and
                       UtilFunctions::r_to_bool(args["parallel_kernels"]);
    seed = static_cast<std::uint32_t>(UtilFunctions::r_to_int(args["seed"]));
    adapt_temp = UtilFunctions::r_to_bool(args["adapt_temp"]);
    pre_adapt_steps = UtilFunctions::r_to_int(args["pre_adapt_steps"]);
    temp_adapt_steps = UtilFunctions::r_to_int(args["temp_adapt_steps"]);
    max_initialization_tries = UtilFunctions::r_to_int(args["max_initialization_tries"]);
    record_latent_genotypes = UtilFunctions::r_to_bool(args["record_latent_genotypes"]);
    marginalize_latents = UtilFunctions::r_to_bool(args["marginalize_latents"]);
    max_runtime = UtilFunctions::r_to_float(args["max_runtime"]);

    // Model
    max_coi = UtilFunctions::r_to_int(args["max_coi"]);
    mean_coi_shape = UtilFunctions::r_to_float(args["mean_coi_shape"]);
    mean_coi_scale = UtilFunctions::r_to_float(args["mean_coi_scale"]);
    max_eps_pos = UtilFunctions::r_to_float(args["max_eps_pos"]);
    eps_pos_alpha = UtilFunctions::r_to_float(args["eps_pos_alpha"]);
    eps_pos_beta = UtilFunctions::r_to_float(args["eps_pos_beta"]);
    max_eps_neg = UtilFunctions::r_to_float(args["max_eps_neg"]);
    eps_neg_alpha = UtilFunctions::r_to_float(args["eps_neg_alpha"]);
    eps_neg_beta = UtilFunctions::r_to_float(args["eps_neg_beta"]);
    count_observation = UtilFunctions::r_to_bool(args["count_observation"]);
    floor_fraction = UtilFunctions::r_to_float(args["floor_fraction"]);
    floor_reads = UtilFunctions::r_to_float(args["floor_reads"]);
    detection_reads = UtilFunctions::r_to_float(args["detection_reads"]);
    kappa_mu_mean = UtilFunctions::r_to_float(args["kappa_mu_mean"]);
    kappa_mu_sd = UtilFunctions::r_to_float(args["kappa_mu_sd"]);
    kappa_sigma_shape = UtilFunctions::r_to_float(args["kappa_sigma_shape"]);
    kappa_sigma_scale = UtilFunctions::r_to_float(args["kappa_sigma_scale"]);

    r_alpha = UtilFunctions::r_to_float(args["r_alpha"]);
    r_beta = UtilFunctions::r_to_float(args["r_beta"]);

    co_transmission = UtilFunctions::r_to_bool(args["co_transmission"]);
    omega_alpha = UtilFunctions::r_to_float(args["omega_alpha"]);
    omega_beta = UtilFunctions::r_to_float(args["omega_beta"]);
    psi_alpha = UtilFunctions::r_to_float(args["psi_alpha"]);
    psi_beta = UtilFunctions::r_to_float(args["psi_beta"]);
    fixed_psi = UtilFunctions::r_to_bool(args["fixed_psi"]);
    biomass_dropout = args.containsElementNamed("biomass_dropout") and
                      UtilFunctions::r_to_bool(args["biomass_dropout"]);
    include_zero_read_loci =
        biomass_dropout and
        args.containsElementNamed("include_zero_read_loci") and
        UtilFunctions::r_to_bool(args["include_zero_read_loci"]);
    locus_failure_rate =
        args.containsElementNamed("locus_failure_rate")
            ? UtilFunctions::r_to_float(args["locus_failure_rate"])
            : 0.02f;
    has_parasite_density =
        args.containsElementNamed("has_parasite_density") and
        UtilFunctions::r_to_bool(args["has_parasite_density"]);
    if (has_parasite_density and
        args.containsElementNamed("log_parasite_density") and
        !Rf_isNull(args["log_parasite_density"]))
    {
        Rcpp::NumericVector ld = args["log_parasite_density"];
        log_parasite_density.resize(ld.size());
        for (R_xlen_t i = 0; i < ld.size(); ++i)
        {
            log_parasite_density[i] =
                Rcpp::NumericVector::is_na(ld[i])
                    ? std::numeric_limits<float>::quiet_NaN()
                    : static_cast<float>(ld[i]);
        }
    }
    num_batches = args.containsElementNamed("num_batches")
                      ? UtilFunctions::r_to_int(args["num_batches"])
                      : 1;
    if (num_batches < 1)
    {
        num_batches = 1;
    }
    if (args.containsElementNamed("sample_batch") and
        !Rf_isNull(args["sample_batch"]))
    {
        sample_batch = UtilFunctions::r_to_vector_int(args["sample_batch"]);
    }
    if (args.containsElementNamed("biomass_calibration_mean"))
    {
        biomass_calibration_mean =
            UtilFunctions::r_to_float(args["biomass_calibration_mean"]);
        biomass_calibration_sd =
            UtilFunctions::r_to_float(args["biomass_calibration_sd"]);
        biomass_residual_sd =
            UtilFunctions::r_to_float(args["biomass_residual_sd"]);
        biomass_prior_mean =
            UtilFunctions::r_to_float(args["biomass_prior_mean"]);
        biomass_prior_sd = UtilFunctions::r_to_float(args["biomass_prior_sd"]);
    }
    eps_pos_density = args.containsElementNamed("eps_pos_density") and
                      UtilFunctions::r_to_bool(args["eps_pos_density"]);
    if (eps_pos_density and
        args.containsElementNamed("centered_log_density") and
        !Rf_isNull(args["centered_log_density"]))
    {
        centered_log_density =
            UtilFunctions::r_to_vector_float(args["centered_log_density"]);
    }
    if (args.containsElementNamed("eps_pos_hier_mu0"))
    {
        eps_pos_hier_mu0 = UtilFunctions::r_to_float(args["eps_pos_hier_mu0"]);
        eps_pos_hier_sd0 = UtilFunctions::r_to_float(args["eps_pos_hier_sd0"]);
        eps_pos_density_slope_sd =
            UtilFunctions::r_to_float(args["eps_pos_density_slope_sd"]);
        eps_pos_hier_sigma_shape =
            UtilFunctions::r_to_float(args["eps_pos_hier_sigma_shape"]);
        eps_pos_hier_sigma_scale =
            UtilFunctions::r_to_float(args["eps_pos_hier_sigma_scale"]);
    }
    within_host_use_nuts =
        (count_observation or biomass_dropout) and
        args.containsElementNamed("within_host_use_nuts") and
        UtilFunctions::r_to_bool(args["within_host_use_nuts"]);

    clone_sharing = UtilFunctions::r_to_bool(args["clone_sharing"]);
    max_shared_clones = UtilFunctions::r_to_int(args["max_shared_clones"]);
    clone_fill_alpha = UtilFunctions::r_to_float(args["clone_fill_alpha"]);
    clone_fill_beta = UtilFunctions::r_to_float(args["clone_fill_beta"]);
    clone_concentration_shape =
        UtilFunctions::r_to_float(args["clone_concentration_shape"]);
    clone_concentration_rate =
        UtilFunctions::r_to_float(args["clone_concentration_rate"]);
    founder_mismatch_alpha =
        UtilFunctions::r_to_float(args["founder_mismatch_alpha"]);
    founder_mismatch_beta =
        UtilFunctions::r_to_float(args["founder_mismatch_beta"]);
    clone_formation_steps = static_cast<int>(std::floor(
        Rcpp::as<double>(args["clone_formation_fraction"]) * burnin));
    // R passes 0-based labels, -1 for none, or NULL.
    for (auto [name, out] : {std::pair<const char *, std::vector<int> *>{
                                 "initial_clones", &initial_clones},
                             {"initial_families", &initial_families}})
    {
        SEXP given = args.containsElementNamed(name) ? SEXP(args[name])
                                                     : R_NilValue;
        if (!Rf_isNull(given))
        {
            *out = UtilFunctions::r_to_vector_int(given);
        }
    }
    clone_families = UtilFunctions::r_to_bool(args["clone_families"]);
    family_join_alpha = UtilFunctions::r_to_float(args["family_join_alpha"]);
    family_join_beta = UtilFunctions::r_to_float(args["family_join_beta"]);
    group_drift_alpha = UtilFunctions::r_to_float(args["group_drift_alpha"]);
    group_drift_beta = UtilFunctions::r_to_float(args["group_drift_beta"]);
    group_drift_min = UtilFunctions::r_to_float(args["group_drift_min"]);
    group_drift_max = UtilFunctions::r_to_float(args["group_drift_max"]);
    group_parents = UtilFunctions::r_to_int(args["group_parents"]);
    parent_mismatch_rate = UtilFunctions::r_to_float(args["parent_mismatch_rate"]);
    descent_share = clone_families and group_parents > 0 and
                    args.containsElementNamed("descent_share") and
                    UtilFunctions::r_to_bool(args["descent_share"]);
    descent_share_alpha = descent_share
                              ? UtilFunctions::r_to_float(args["descent_share_alpha"])
                              : 1.0f;
    descent_share_beta = descent_share
                             ? UtilFunctions::r_to_float(args["descent_share_beta"])
                             : 1.0f;
    descent_levels = descent_share and args.containsElementNamed("descent_share_levels")
                         ? UtilFunctions::r_to_int(args["descent_share_levels"])
                         : 9;
    outcross = descent_share and args.containsElementNamed("outcross") and
               UtilFunctions::r_to_bool(args["outcross"]);
    outcross_concentration =
        outcross ? UtilFunctions::r_to_float(args["outcross_concentration"]) : 1.0f;
    free_origin = clone_families and group_parents > 0 and
                  args.containsElementNamed("free_origin") and
                  UtilFunctions::r_to_bool(args["free_origin"]);
    const bool outsiders = free_origin and descent_share and
                           args.containsElementNamed("outsider_local_alpha");
    outsider_local_alpha =
        outsiders ? UtilFunctions::r_to_float(args["outsider_local_alpha"]) : 1.0f;
    outsider_local_beta =
        outsiders ? UtilFunctions::r_to_float(args["outsider_local_beta"]) : 1.0f;
    const bool likeness = clone_families and group_parents == 2 and
                          args.containsElementNamed("parent_likeness_alpha");
    parent_likeness_alpha =
        likeness ? UtilFunctions::r_to_float(args["parent_likeness_alpha"]) : 1.0f;
    parent_likeness_beta =
        likeness ? UtilFunctions::r_to_float(args["parent_likeness_beta"]) : 1.0f;
    parent_sides = likeness and args.containsElementNamed("parent_sides") and
                   UtilFunctions::r_to_bool(args["parent_sides"]);
    const auto side_prior = [&](const char *name) {
        return parent_sides ? UtilFunctions::r_to_float(args[name]) : 1.0f;
    };
    member_side_alpha = side_prior("member_side_alpha");
    member_side_beta = side_prior("member_side_beta");
    partial_side_alpha = side_prior("partial_side_alpha");
    partial_side_beta = side_prior("partial_side_beta");
    {
        SEXP freqs = args.containsElementNamed("site_freqs")
                         ? static_cast<SEXP>(args["site_freqs"])
                         : R_NilValue;
        fixed_site_freqs = !Rf_isNull(freqs);
        if (fixed_site_freqs)
        {
            site_freqs = UtilFunctions::r_to_array_float(Rcpp::List(freqs));
        }
    }
    site_field = args.containsElementNamed("site_field") and
                 UtilFunctions::r_to_bool(args["site_field"]);
    site_field_use_nuts = site_field and
                          args.containsElementNamed("site_field_use_nuts") and
                          UtilFunctions::r_to_bool(args["site_field_use_nuts"]);
    if (site_field)
    {
        site_x = UtilFunctions::r_to_vector_float(args["site_x"]);
        site_y = UtilFunctions::r_to_vector_float(args["site_y"]);
        site_field_length_min = UtilFunctions::r_to_float(args["site_field_length_min"]);
        site_field_length_max = UtilFunctions::r_to_float(args["site_field_length_max"]);
    }
    kin_table_moves = clone_sharing and args.containsElementNamed("kin_table_moves") and
                      UtilFunctions::r_to_bool(args["kin_table_moves"]);
    // The shift moves the site field, so it needs one.
    kin_table_shift = kin_table_moves and site_field
                          ? UtilFunctions::r_to_float(args["kin_table_shift"])
                          : 0.0f;
    kin_neighbours = kin_table_moves and args.containsElementNamed("kin_neighbours")
                         ? UtilFunctions::r_to_int(args["kin_neighbours"])
                         : 0;
    slot_group_limit = clone_families and args.containsElementNamed("slot_group_limit")
                           ? UtilFunctions::r_to_int(args["slot_group_limit"])
                           : 0;

    // Population structure
    num_populations = UtilFunctions::r_to_int(args["num_populations"]);
    population_concentration =
        UtilFunctions::r_to_vector_float(args["population_concentration"]);
    drift_alpha = UtilFunctions::r_to_float(args["drift_alpha"]);
    drift_beta = UtilFunctions::r_to_float(args["drift_beta"]);
    hierarchical_drift = UtilFunctions::r_to_bool(args["hierarchical_drift"]);
    max_population_drift = UtilFunctions::r_to_float(args["max_population_drift"]);
    population_coi = UtilFunctions::r_to_bool(args["population_coi"]);
    split_merge_interval = UtilFunctions::r_to_int(args["split_merge_interval"]);
    label_gibbs_interval = UtilFunctions::r_to_int(args["label_gibbs_interval"]);
    label_gibbs_auto = UtilFunctions::r_to_bool(args["label_gibbs_auto"]);
    freq_use_nuts = args.containsElementNamed("freq_use_nuts") and
                    UtilFunctions::r_to_bool(args["freq_use_nuts"]);
    freq_nuts_joint_locus =
        !args.containsElementNamed("freq_nuts_joint_locus") or
        UtilFunctions::r_to_bool(args["freq_nuts_joint_locus"]);
    freq_nuts_noncentered =
        !args.containsElementNamed("freq_nuts_noncentered") or
        UtilFunctions::r_to_bool(args["freq_nuts_noncentered"]);
    ancestral_offset = UtilFunctions::r_to_float(args["ancestral_offset"]);
    sample_ancestral = UtilFunctions::r_to_bool(args["sample_ancestral"]);
    fixed_labels = UtilFunctions::r_to_bool(args["fixed_labels"]);
    // R passes 1-based labels or NULL.
    SEXP labels = args["initial_population_labels"];
    if (!Rf_isNull(labels))
    {
        initial_population_labels = UtilFunctions::r_to_vector_int(labels);
        for (int &label : initial_population_labels)
        {
            --label;
        }
    }
};
