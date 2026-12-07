#include "window_buffer.h"

#include "chain.h"
#include "genotyping_data.h"
#include "mcmc.h"
#include "mcmc_utils.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <utility>

namespace
{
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

inline double finite_or_na(double x) { return std::isnan(x) ? NA_REAL : x; }

Rcpp::NumericVector to_numeric(const std::vector<float> &v)
{
    Rcpp::NumericVector out(v.size());
    for (std::size_t i = 0; i < v.size(); ++i)
    {
        out[i] = static_cast<double>(v[i]);
    }
    return out;
}

Rcpp::LogicalVector to_logical(const std::vector<int> &v)
{
    Rcpp::LogicalVector out(v.size());
    for (std::size_t i = 0; i < v.size(); ++i)
    {
        out[i] = v[i] != 0;
    }
    return out;
}

bool read_opt_bool(const Rcpp::List &args, const char *name,
                   bool fallback = false)
{
    if (!args.containsElementNamed(name))
    {
        return fallback;
    }
    SEXP val = args[name];
    if (Rf_isNull(val))
    {
        return fallback;
    }
    return UtilFunctions::r_to_bool(val);
}

int read_opt_int(const Rcpp::List &args, const char *name, int fallback = 0)
{
    if (!args.containsElementNamed(name))
    {
        return fallback;
    }
    SEXP val = args[name];
    if (Rf_isNull(val))
    {
        return fallback;
    }
    return UtilFunctions::r_to_int(val);
}

std::int64_t sum_1d(const std::vector<int> &v)
{
    std::int64_t s = 0;
    for (int x : v)
    {
        s += x;
    }
    return s;
}

std::int64_t sum_2d(const std::vector<std::vector<int>> &v)
{
    std::int64_t s = 0;
    for (const auto &row : v)
    {
        s += sum_1d(row);
    }
    return s;
}

std::int64_t sum_3d(const std::vector<std::vector<std::vector<int>>> &v)
{
    std::int64_t s = 0;
    for (const auto &mat : v)
    {
        s += sum_2d(mat);
    }
    return s;
}

std::int64_t sum_2x3(const int a[2][3])
{
    std::int64_t s = 0;
    for (int i = 0; i < 2; ++i)
    {
        for (int j = 0; j < 3; ++j)
        {
            s += a[i][j];
        }
    }
    return s;
}

std::int64_t sum_2x2d(const std::vector<std::vector<int>> a[2])
{
    return sum_2d(a[0]) + sum_2d(a[1]);
}

// Sampler counter readers (one per canonical sampler ID).
std::int64_t r_p_acc(const Chain &c) { return sum_3d(c.p_accept); }
std::int64_t r_p_att(const Chain &c) { return sum_3d(c.p_attempt); }
std::int64_t r_m_acc(const Chain &c) { return sum_1d(c.m_accept); }
std::int64_t r_eps_neg_acc(const Chain &c) { return sum_1d(c.eps_neg_accept); }
std::int64_t r_eps_pos_acc(const Chain &c) { return sum_1d(c.eps_pos_accept); }
std::int64_t r_eff_coi_acc(const Chain &c) { return sum_1d(c.eff_coi_accept); }
std::int64_t r_sample_acc(const Chain &c) { return sum_1d(c.sample_accept); }
std::int64_t r_mean_coi_acc(const Chain &c)
{
    return sum_1d(c.mean_coi_accept);
}
std::int64_t r_drift_acc(const Chain &c) { return sum_1d(c.drift_accept); }
std::int64_t r_p_anc_acc(const Chain &c) { return sum_2d(c.p_anc_accept); }
std::int64_t r_p_anc_att(const Chain &c) { return sum_2d(c.p_anc_attempt); }
std::int64_t r_drift_mean_acc(const Chain &c) { return c.drift_mean_accept; }
std::int64_t r_drift_conc_acc(const Chain &c) { return c.drift_conc_accept; }
std::int64_t r_split_acc(const Chain &c) { return c.split_accept; }
std::int64_t r_split_att(const Chain &c) { return c.split_attempt; }
std::int64_t r_split_blk(const Chain &c) { return c.split_blocked; }
std::int64_t r_label_acc(const Chain &c) { return c.label_accept; }
std::int64_t r_label_att(const Chain &c) { return c.label_attempt; }
std::int64_t r_merge_acc(const Chain &c) { return c.merge_accept; }
std::int64_t r_merge_att(const Chain &c) { return c.merge_attempt; }
std::int64_t r_fm_acc(const Chain &c) { return c.founder_mismatch_accept; }
std::int64_t r_fp_acc(const Chain &c) { return c.founder_phase_accept; }
std::int64_t r_fp_att(const Chain &c) { return c.founder_phase_attempt; }
std::int64_t r_cg_acc(const Chain &c) { return c.clone_group_moves; }
std::int64_t r_cg_att(const Chain &c) { return c.clone_group_attempts; }
std::int64_t r_cg_cap(const Chain &c) { return c.clone_group_capped; }
std::int64_t r_kin0_acc(const Chain &c) { return c.kin_accept[0]; }
std::int64_t r_kin0_att(const Chain &c) { return c.kin_attempt[0]; }
std::int64_t r_kin1_acc(const Chain &c) { return c.kin_accept[1]; }
std::int64_t r_kin1_att(const Chain &c) { return c.kin_attempt[1]; }
std::int64_t r_kin2_acc(const Chain &c) { return c.kin_accept[2]; }
std::int64_t r_kin2_att(const Chain &c) { return c.kin_attempt[2]; }
std::int64_t r_kin3_acc(const Chain &c) { return c.kin_accept[3]; }
std::int64_t r_kin3_att(const Chain &c) { return c.kin_attempt[3]; }
std::int64_t r_gd_acc(const Chain &c) { return c.group_drift_accept; }
std::int64_t r_cs_acc(const Chain &c) { return c.clone_split_accept; }
std::int64_t r_cs_att(const Chain &c) { return c.clone_split_attempt; }
std::int64_t r_cm_acc(const Chain &c) { return c.clone_merge_accept; }
std::int64_t r_cm_att(const Chain &c) { return c.clone_merge_attempt; }
std::int64_t r_gs_acc(const Chain &c) { return c.group_status_accept; }
std::int64_t r_gs_att(const Chain &c) { return c.group_status_attempt; }
std::int64_t r_ev_acc(const Chain &c)
{
    const auto *ev = c.evenness();
    return ev != nullptr ? sum_1d(ev->accept) : 0;
}
std::int64_t r_bm_acc(const Chain &c)
{
    const auto *bm = c.biomass_state();
    return bm != nullptr ? sum_1d(bm->accept) : 0;
}
std::int64_t r_sf_pcn_acc(const Chain &c)
{
    return sum_2d(c.site_field().pcn_accept);
}
std::int64_t r_sf_pcn_att(const Chain &c)
{
    return sum_2d(c.site_field().pcn_attempt);
}
std::int64_t r_sf_hyp_acc(const Chain &c)
{
    return sum_2x3(c.site_field().hyper_accept);
}
std::int64_t r_sf_hyp_att(const Chain &c)
{
    return sum_2x3(c.site_field().hyper_attempt);
}
std::int64_t r_sf_anc_acc(const Chain &c)
{
    return sum_2x2d(c.site_field().anc_accept);
}
std::int64_t r_sf_anc_att(const Chain &c)
{
    return sum_2x2d(c.site_field().anc_attempt);
}
std::int64_t r_oa_acc(const Chain &c) { return c.outcross_absorb_accept; }
std::int64_t r_oa_att(const Chain &c) { return c.outcross_absorb_attempt; }
std::int64_t r_or_acc(const Chain &c) { return c.outcross_release_accept; }
std::int64_t r_or_att(const Chain &c) { return c.outcross_release_attempt; }
std::int64_t r_omega_acc(const Chain &c) { return sum_1d(c.omega_accept); }
std::int64_t r_psi_acc(const Chain &c) { return c.psi_accept; }
}  // namespace

SamplerFlags SamplerFlags::from_parameters(const Parameters &params)
{
    SamplerFlags f;
    f.num_populations = params.num_populations;
    f.clone_sharing = params.clone_sharing;
    f.kin_table_moves = params.kin_table_moves;
    f.clone_families = params.clone_families;
    f.count_observation = params.count_observation;
    f.biomass_dropout = params.biomass_dropout;
    f.site_field = params.site_field;
    f.outcross = params.outcross;
    f.co_transmission = params.co_transmission;
    return f;
}

SamplerFlags SamplerFlags::from_r_list(const Rcpp::List &args)
{
    SamplerFlags f;
    f.num_populations = read_opt_int(args, "num_populations", 1);
    f.clone_sharing = read_opt_bool(args, "clone_sharing", false);
    f.clone_families = read_opt_bool(args, "clone_families", false);
    f.kin_table_moves =
        f.clone_sharing && read_opt_bool(args, "kin_table_moves", false);

    if (args.containsElementNamed("count_observation") &&
        !Rf_isNull(args["count_observation"]))
    {
        f.count_observation = UtilFunctions::r_to_bool(args["count_observation"]);
    }
    else if (args.containsElementNamed("observation") &&
             !Rf_isNull(args["observation"]))
    {
        f.count_observation =
            Rcpp::as<std::string>(args["observation"]) == "counts";
    }
    f.biomass_dropout = read_opt_bool(args, "biomass_dropout", false);

    f.site_field = read_opt_bool(args, "site_field", false);

    const bool has_gp = args.containsElementNamed("group_parents") &&
                        !Rf_isNull(args["group_parents"]);
    const int gp = has_gp ? UtilFunctions::r_to_int(args["group_parents"]) : 0;
    const bool has_ds = args.containsElementNamed("descent_share") &&
                        !Rf_isNull(args["descent_share"]);
    const bool ds =
        has_ds ? UtilFunctions::r_to_bool(args["descent_share"]) : true;
    const bool descent_on =
        f.clone_families && (!has_gp || gp > 0) && (!has_ds || ds);
    f.outcross = descent_on && read_opt_bool(args, "outcross", false);

    if (args.containsElementNamed("co_transmission") &&
        !Rf_isNull(args["co_transmission"]))
    {
        f.co_transmission = UtilFunctions::r_to_bool(args["co_transmission"]);
    }
    else if (args.containsElementNamed("within_host") &&
             !Rf_isNull(args["within_host"]))
    {
        f.co_transmission =
            Rcpp::as<std::string>(args["within_host"]) == "co_transmission";
    }
    return f;
}

std::vector<SamplerSpec> active_samplers(const SamplerFlags &flags)
{
    std::vector<SamplerSpec> out;
    out.reserve(35);

    // Always active (15)
    out.push_back({"allele_freq", "salt", "allele_frequencies", true, r_p_acc,
                   r_p_att});
    out.push_back({"coi", "mh", "coi", false, r_m_acc, nullptr});
    out.push_back({"eps_neg", "mh", "eps_neg", false, r_eps_neg_acc, nullptr});
    out.push_back({"eps_pos", "mh", "eps_pos", false, r_eps_pos_acc, nullptr});
    out.push_back(
        {"eff_coi", "mh", "effective_coi", false, r_eff_coi_acc, nullptr});
    out.push_back(
        {"full_sample", "mh", "sample_joint", false, r_sample_acc, nullptr});
    out.push_back(
        {"mean_coi", "mh", "lam_coi", false, r_mean_coi_acc, nullptr});
    out.push_back(
        {"drift", "mh", "population_drift", false, r_drift_acc, nullptr});
    out.push_back({"ancestral_freq", "salt", "ancestral_frequencies", true,
                   r_p_anc_acc, r_p_anc_att});
    out.push_back({"drift_mean", "mh", "population_drift_mean", false,
                   r_drift_mean_acc, nullptr});
    out.push_back({"drift_conc", "mh", "population_drift_concentration", false,
                   r_drift_conc_acc, nullptr});
    out.push_back({"split", "split_merge", "population_labels", true,
                   r_split_acc, r_split_att});
    out.push_back({"split_blocked", "split_merge", "population_labels", false,
                   r_split_blk, nullptr});
    out.push_back({"label", "mh", "population_labels", true, r_label_acc,
                   r_label_att});
    out.push_back({"merge", "split_merge", "population_labels", true,
                   r_merge_acc, r_merge_att});

    if (flags.clone_sharing)
    {
        out.push_back({"founder_mismatch", "mh", "founder_mismatch_rate", false,
                       r_fm_acc, nullptr});
        out.push_back({"founder_phase", "gibbs", "clone_founders", true,
                       r_fp_acc, r_fp_att});
    }
    if (flags.clone_sharing && flags.num_populations > 1)
    {
        out.push_back({"clone_group", "mh", "population_labels", true, r_cg_acc,
                       r_cg_att});
        out.push_back({"clone_group_capped", "mh", "population_labels", false,
                       r_cg_cap, nullptr});
    }
    if (flags.kin_table_moves)
    {
        out.push_back({"kin_carrier", "mh", "sample_clones", true, r_kin0_acc,
                       r_kin0_att});
        out.push_back(
            {"kin_member", "mh", "clones", true, r_kin1_acc, r_kin1_att});
        out.push_back(
            {"kin_pair", "mh", "sample_clones", true, r_kin2_acc, r_kin2_att});
        out.push_back(
            {"kin_sib", "mh", "families", true, r_kin3_acc, r_kin3_att});
    }
    if (flags.clone_families)
    {
        out.push_back(
            {"group_drift", "mh", "group_drift", false, r_gd_acc, nullptr});
        out.push_back({"clone_split", "split_merge", "clones", true, r_cs_acc,
                       r_cs_att});
        out.push_back({"clone_merge", "split_merge", "clones", true, r_cm_acc,
                       r_cm_att});
        out.push_back(
            {"group_status", "mh", "clones", true, r_gs_acc, r_gs_att});
    }
    if (flags.count_observation)
    {
        out.push_back({"within_host_evenness", "mh", "within_host_evenness",
                       false, r_ev_acc, nullptr});
    }
    if (flags.biomass_dropout)
    {
        out.push_back({"template_biomass", "mh", "template_biomass", false,
                       r_bm_acc, nullptr});
    }
    if (flags.site_field)
    {
        out.push_back({"site_field_pcn", "pcn", "site_field", true,
                       r_sf_pcn_acc, r_sf_pcn_att});
        out.push_back({"site_field_hyper", "mh", "site_field", true,
                       r_sf_hyp_acc, r_sf_hyp_att});
        out.push_back({"site_field_anc", "mh", "ancestral_frequencies", true,
                       r_sf_anc_acc, r_sf_anc_att});
    }
    if (flags.outcross)
    {
        out.push_back(
            {"outcross_absorb", "mh", "clones", true, r_oa_acc, r_oa_att});
        out.push_back(
            {"outcross_release", "mh", "clones", true, r_or_acc, r_or_att});
    }
    if (flags.co_transmission)
    {
        out.push_back({"omega", "mh", "co_transmission_fraction", false,
                       r_omega_acc, nullptr});
        out.push_back({"psi", "mh", "co_transmission_duplication", false,
                       r_psi_acc, nullptr});
    }
    return out;
}

// [[Rcpp::export]]
Rcpp::DataFrame mcmc_samplers(Rcpp::List args)
{
    const SamplerFlags flags = SamplerFlags::from_r_list(args);
    const std::vector<SamplerSpec> specs = active_samplers(flags);
    Rcpp::CharacterVector sampler(specs.size());
    Rcpp::CharacterVector type(specs.size());
    Rcpp::CharacterVector target(specs.size());
    for (std::size_t i = 0; i < specs.size(); ++i)
    {
        sampler[i] = specs[i].id;
        type[i] = specs[i].type;
        target[i] = specs[i].target;
    }
    return Rcpp::DataFrame::create(
        Rcpp::Named("sampler") = sampler, Rcpp::Named("type") = type,
        Rcpp::Named("target") = target,
        Rcpp::Named("stringsAsFactors") = false);
}

WindowBuffer::WindowBuffer(const Parameters &params, const GenotypingData &data)
    : num_populations_(params.num_populations),
      num_samples_(data.num_samples),
      num_loci_(data.num_loci),
      num_pt_chains_(params.pt_chains.size()),
      num_alleles_(data.num_alleles),
      parent_mismatch_rate_(params.parent_mismatch_rate),
      uses_f_model_(params.num_populations > 1 && !params.site_field),
      has_hierarchical_drift_(params.num_populations > 1 &&
                              !params.site_field && params.hierarchical_drift),
      has_ancestral_freqs_(
          params.site_field ||
          (params.num_populations > 1 && params.sample_ancestral)),
      has_site_field_(params.site_field),
      has_relatedness_(params.allow_relatedness || params.co_transmission),
      has_unlabelled_pops_(params.num_populations > 1 && !params.fixed_labels),
      has_pop_weight_(params.num_populations > 1 && !params.fixed_labels),
      has_pop_drift_(params.num_populations > 1 && !params.site_field),
      has_pop_coi_(params.population_coi),
      has_co_transmission_(params.co_transmission),
      has_populations_table_(has_pop_weight_ || has_pop_drift_ ||
                             has_pop_coi_ || has_co_transmission_),
      has_count_observation_(params.count_observation),
      has_biomass_dropout_(params.biomass_dropout),
      has_biomass_calibration_(params.biomass_dropout &&
                               params.has_parasite_density),
      has_eps_pos_density_(params.eps_pos_density),
      has_batches_table_(has_biomass_calibration_ || has_eps_pos_density_),
      num_batches_(std::max(1, params.num_batches)),
      has_clone_sharing_(params.clone_sharing),
      has_clone_families_(params.clone_families),
      has_group_drift_(params.clone_families && params.group_parents == 0),
      has_likeness_(params.clone_families && params.group_parents == 2),
      has_descent_share_(params.clone_families && params.descent_share),
      has_parent_sides_(params.clone_families && params.parent_sides),
      has_free_origin_(params.clone_families && params.free_origin),
      has_outsider_local_rate_(params.clone_families && params.free_origin &&
                               params.descent_share),
      has_outcross_(params.clone_families && params.descent_share &&
                    params.outcross),
      has_record_latent_(params.record_latent_genotypes),
      has_pt_(params.pt_chains.size() > 1),
      samplers_(active_samplers(SamplerFlags::from_parameters(params)))
{
    const std::size_t n_acc = num_pt_chains_ * samplers_.size();
    accept_start_.assign(n_acc, 0);
    propose_start_.assign(n_acc, 0);
    if (has_pt_)
    {
        const std::size_t n_pairs = num_pt_chains_ - 1;
        swap_accepted_.assign(n_pairs, 0);
        swap_attempted_.assign(n_pairs, 0);
        swap_barrier_sum_.assign(n_pairs, 0.0);
        swap_barrier_count_.assign(n_pairs, 0);
    }
}

void WindowBuffer::begin_window(const MCMC &mcmc)
{
    clear();
    const std::size_t n_s = samplers_.size();
    for (std::size_t r = 0; r < mcmc.chains.size(); ++r)
    {
        const Chain &ch = mcmc.chains[r];
        for (std::size_t s = 0; s < n_s; ++s)
        {
            const std::size_t idx = r * n_s + s;
            accept_start_[idx] = samplers_[s].read_accepted(ch);
            propose_start_[idx] =
                samplers_[s].has_proposed ? samplers_[s].read_proposed(ch) : 0;
        }
    }
    std::fill(swap_accepted_.begin(), swap_accepted_.end(), 0);
    std::fill(swap_attempted_.begin(), swap_attempted_.end(), 0);
    std::fill(swap_barrier_sum_.begin(), swap_barrier_sum_.end(), 0.0);
    std::fill(swap_barrier_count_.begin(), swap_barrier_count_.end(), 0);
}

void WindowBuffer::record_sweep(const MCMC &mcmc, int iteration,
                                bool is_sampling)
{
    const double iter = static_cast<double>(iteration);
    const Chain &cold = mcmc.chains[mcmc.swap_indices[0]];

    record_run_scalars(cold, iter);
    record_samples(cold, iter);
    if (has_batches_table_)
    {
        record_batches(cold, iter);
    }
    if (has_populations_table_)
    {
        record_populations(cold, iter);
    }
    if (has_unlabelled_pops_)
    {
        record_population_membership(cold, iter);
    }
    if (has_clone_sharing_)
    {
        record_clones(cold, iter, is_sampling);
    }
    if (has_pt_)
    {
        record_chains(mcmc, iter);
    }

    if (is_sampling)
    {
        record_allele_frequencies(cold, iter);
        if (has_ancestral_freqs_)
        {
            record_ancestral_frequencies(cold, iter);
        }
        if (has_record_latent_)
        {
            record_latent_genotypes(cold, iter);
        }
    }
}

void WindowBuffer::record_run_scalars(const Chain &cold, double iter)
{
    rs_iter_.push_back(iter);
    rs_likelihood_.push_back(static_cast<float>(cold.llik));
    rs_prior_.push_back(static_cast<float>(cold.prior));
    rs_posterior_.push_back(
        static_cast<float>(cold.accepted_tempered_llik() + cold.prior));

    if (!has_pop_coi_)
    {
        rs_lam_coi_.push_back(cold.mean_coi[0]);
    }
    if (has_hierarchical_drift_)
    {
        rs_drift_mean_.push_back(cold.drift_a / (cold.drift_a + cold.drift_b));
        rs_drift_conc_.push_back(cold.drift_a + cold.drift_b);
    }
    if (has_site_field_)
    {
        const SiteField &sf = cold.site_field();
        rs_sf_var_.push_back(sf.variance);
        rs_sf_len_.push_back(sf.length);
        rs_sf_nugget_.push_back(sf.nugget);
    }
    if (has_clone_sharing_)
    {
        rs_clone_fill_.push_back(cold.clone_fill_rate);
        rs_clone_conc_.push_back(cold.clone_concentration);
        rs_founder_mismatch_.push_back(cold.founder_mismatch_rate);
    }
    if (has_clone_families_)
    {
        rs_family_joining_.push_back(cold.family_joining_rate);
    }
    if (has_group_drift_)
    {
        rs_group_drift_.push_back(cold.urn_law.drift);
    }
    if (has_descent_share_)
    {
        rs_partial_member_rate_.push_back(cold.partial_member_rate);
    }
    if (has_parent_sides_)
    {
        rs_member_side_rate_.push_back(cold.member_side_rate);
        rs_partial_side_rate_.push_back(cold.partial_side_rate);
    }
    if (has_outsider_local_rate_)
    {
        rs_outsider_local_rate_.push_back(cold.outsider_local_rate);
    }
    if (has_count_observation_)
    {
        const WithinHostEvenness *ev = cold.evenness();
        rs_evenness_mu_.push_back(ev->mu);
        rs_evenness_sigma_.push_back(ev->sigma);
    }
    if (has_eps_pos_density_)
    {
        const EpsPosHierarchy *eh = cold.eps_pos_hier();
        rs_eps_pos_slope_.push_back(eh->beta);
        rs_eps_pos_sigma_.push_back(eh->sigma);
    }
    if (has_co_transmission_)
    {
        rs_ct_duplication_.push_back(cold.psi);
    }
}

void WindowBuffer::record_samples(const Chain &cold, double iter)
{
    const WithinHostEvenness *ev =
        has_count_observation_ ? cold.evenness() : nullptr;
    const TemplateBiomass *bm =
        has_biomass_dropout_ ? cold.biomass_state() : nullptr;
    for (std::size_t i = 0; i < num_samples_; ++i)
    {
        smp_iter_.push_back(iter);
        smp_idx_.push_back(static_cast<int>(i + 1));
        smp_coi_.push_back(cold.m[i]);
        if (has_relatedness_)
        {
            smp_relatedness_.push_back(cold.r[i]);
        }
        smp_eps_pos_.push_back(cold.eps_pos[i]);
        smp_eps_neg_.push_back(cold.eps_neg[i]);
        if (has_unlabelled_pops_)
        {
            smp_population_.push_back(cold.z[i] + 1);
        }
        if (has_count_observation_)
        {
            smp_evenness_.push_back(ev->kappa[i]);
        }
        if (has_biomass_dropout_)
        {
            smp_biomass_.push_back(bm->biomass[i]);
        }
        if (has_co_transmission_)
        {
            smp_co_transmitting_.push_back(cold.b[i]);
        }
    }
}

void WindowBuffer::record_batches(const Chain &cold, double iter)
{
    const TemplateBiomass *bm =
        has_biomass_calibration_ ? cold.biomass_state() : nullptr;
    const EpsPosHierarchy *eh =
        has_eps_pos_density_ ? cold.eps_pos_hier() : nullptr;
    for (int b = 0; b < num_batches_; ++b)
    {
        batch_iter_.push_back(iter);
        batch_idx_.push_back(b + 1);
        if (has_biomass_calibration_)
        {
            batch_biomass_cal_.push_back(bm->log_alpha[b]);
        }
        if (has_eps_pos_density_)
        {
            batch_eps_pos_mu_.push_back(eh->mu[b]);
        }
    }
}

void WindowBuffer::record_populations(const Chain &cold, double iter)
{
    for (int k = 0; k < num_populations_; ++k)
    {
        pop_iter_.push_back(iter);
        pop_pop_.push_back(k + 1);
        if (has_pop_weight_)
        {
            pop_weight_.push_back(cold.pi[k]);
        }
        if (has_pop_drift_)
        {
            pop_drift_.push_back(cold.drift[k]);
        }
        if (has_pop_coi_)
        {
            pop_lam_coi_.push_back(cold.mean_coi[k]);
        }
        if (has_co_transmission_)
        {
            pop_ct_fraction_.push_back(cold.omega[k]);
        }
    }
}

void WindowBuffer::record_population_membership(const Chain &cold, double iter)
{
    for (std::size_t i = 0; i < num_samples_; ++i)
    {
        for (int k = 0; k < num_populations_; ++k)
        {
            mem_iter_.push_back(iter);
            mem_sample_idx_.push_back(static_cast<int>(i + 1));
            mem_population_.push_back(k + 1);
            mem_prob_.push_back(cold.membership[i][k]);
        }
    }
}

void WindowBuffer::record_allele_frequencies(const Chain &cold, double iter)
{
    for (int k = 0; k < num_populations_; ++k)
    {
        for (std::size_t l = 0; l < num_loci_; ++l)
        {
            const auto &freqs = cold.p[k][l];
            for (std::size_t a = 0; a < freqs.size(); ++a)
            {
                af_iter_.push_back(iter);
                af_population_.push_back(k + 1);
                af_locus_idx_.push_back(static_cast<int>(l + 1));
                af_allele_idx_.push_back(static_cast<int>(a + 1));
                af_frequency_.push_back(freqs[a]);
            }
        }
    }
}

void WindowBuffer::record_ancestral_frequencies(const Chain &cold, double iter)
{
    for (std::size_t l = 0; l < num_loci_; ++l)
    {
        const auto &freqs = cold.p_anc[l];
        for (std::size_t a = 0; a < freqs.size(); ++a)
        {
            anc_iter_.push_back(iter);
            anc_locus_idx_.push_back(static_cast<int>(l + 1));
            anc_allele_idx_.push_back(static_cast<int>(a + 1));
            anc_frequency_.push_back(freqs[a]);
        }
    }
}

void WindowBuffer::record_clones(const Chain &cold, double iter,
                                 bool is_sampling)
{
    // Compact 1-based live family ranks and `families` table rows.
    std::vector<int> family_rank;
    if (has_clone_families_)
    {
        family_rank.assign(cold.families_.size(), 0);
        int num_live_families = 0;
        for (std::size_t g = 0; g < cold.families_.size(); ++g)
        {
            if (!cold.families_[g].is_live())
            {
                continue;
            }
            const int fid = ++num_live_families;
            family_rank[g] = fid;
            fam_iter_.push_back(iter);
            fam_family_id_.push_back(fid);
            if (has_free_origin_)
            {
                fam_origin_.push_back(cold.families_[g].population + 1);
            }
            if (has_likeness_)
            {
                fam_parent_likeness_.push_back(cold.families_[g].likeness);
            }
        }
    }

    // Compact 1-based live clone ranks, `clones` rows, and (in sampling)
    // `clone_founders` rows.
    const double outcross_share = (1.0 - parent_mismatch_rate_) / 2.0;
    std::vector<int> clone_rank(cold.clones_.size(), 0);
    std::vector<int> cross_rank;
    int num_live_clones = 0;
    int num_crosses = 0;

    for (std::size_t c = 0; c < cold.clones_.size(); ++c)
    {
        if (!cold.clones_[c].is_live())
        {
            continue;
        }
        const int cid = ++num_live_clones;
        clone_rank[c] = cid;

        cl_iter_.push_back(iter);
        cl_clone_id_.push_back(cid);

        if (has_clone_families_)
        {
            const int f = cold.clones_[c].family;
            cl_family_id_.push_back(f != Chain::no_family ? family_rank[f]
                                                          : NA_INTEGER);
        }
        if (has_free_origin_)
        {
            cl_origin_.push_back(cold.clones_[c].population + 1);
            cl_outsider_origin_.push_back(
                cold.outsider_of(static_cast<int>(c)) + 1);
        }
        if (has_descent_share_)
        {
            const int s = cold.outcross_of(static_cast<int>(c));
            cl_descent_share_.push_back(
                s != Chain::no_outcross
                    ? outcross_share
                    : cold.descent_share_of(static_cast<int>(c)));
            cl_is_partial_.push_back(cold.clones_[c].is_partial() ? 1 : 0);
            if (has_outcross_)
            {
                if (s != Chain::no_outcross &&
                    static_cast<int>(cross_rank.size()) <= s)
                {
                    cross_rank.resize(static_cast<std::size_t>(s + 1), 0);
                }
                if (s != Chain::no_outcross && cross_rank[s] == 0)
                {
                    cross_rank[s] = ++num_crosses;
                }
                cl_outcross_id_.push_back(
                    s != Chain::no_outcross ? cross_rank[s] : 0);
            }
        }
        if (has_parent_sides_)
        {
            cl_side_.push_back(
                cold.clones_[c].family != Chain::no_family
                    ? Chain::side_index(cold.clones_[c].side)
                    : Chain::side_index(Chain::ParentSide::Any));
        }

        if (is_sampling)
        {
            cf_iter_.push_back(iter);
            cf_clone_id_.push_back(cid);
            for (const int a : cold.clone_founders[c])
            {
                cf_founders_flat_.push_back(a + 1);
            }
        }
    }

    // `sample_clones`: sorted compact 1-based clone IDs per sample.
    std::vector<int> mapped;
    for (std::size_t i = 0; i < num_samples_; ++i)
    {
        const auto &carried = cold.carried_clones[i];
        if (carried.empty())
        {
            continue;
        }
        mapped.clear();
        mapped.reserve(carried.size());
        for (const int c : carried)
        {
            mapped.push_back(clone_rank[c]);
        }
        std::sort(mapped.begin(), mapped.end());
        for (const int cid : mapped)
        {
            sc_iter_.push_back(iter);
            sc_sample_idx_.push_back(static_cast<int>(i + 1));
            sc_clone_id_.push_back(cid);
        }
    }
}

void WindowBuffer::record_latent_genotypes(const Chain &cold, double iter)
{
    std::vector<int> drawn;
    const long long iter_i = static_cast<long long>(iter);
    for (std::size_t i = 0; i < num_samples_; ++i)
    {
        for (std::size_t l = 0; l < num_loci_; ++l)
        {
            const int n_alleles = num_alleles_[l];
            std::string bits(static_cast<std::size_t>(n_alleles), '0');
            cold.sample_conditional_latent_genotype(
                static_cast<int>(i), static_cast<int>(l), iter_i, drawn);
            for (const int a : drawn)
            {
                if (a >= 0 && a < n_alleles)
                {
                    bits[static_cast<std::size_t>(a)] = '1';
                }
            }
            lg_iter_.push_back(iter);
            lg_sample_idx_.push_back(static_cast<int>(i + 1));
            lg_locus_idx_.push_back(static_cast<int>(l + 1));
            lg_alleles_.push_back(std::move(bits));
        }
    }
}

void WindowBuffer::record_chains(const MCMC &mcmc, double iter)
{
    for (std::size_t slot = 0; slot < mcmc.chains.size(); ++slot)
    {
        const std::size_t chain_idx = mcmc.swap_indices[slot];
        const Chain &ch = mcmc.chains[chain_idx];
        ch_iter_.push_back(iter);
        ch_temp_slot_.push_back(static_cast<double>(slot));
        ch_tempered_chain_.push_back(static_cast<double>(chain_idx));
        ch_temperature_.push_back(static_cast<double>(ch.temp));
        ch_prior_.push_back(static_cast<float>(ch.prior));
        ch_likelihood_.push_back(static_cast<float>(ch.llik));
    }
}

void WindowBuffer::record_swap(std::size_t pair, bool accepted,
                               bool record_barrier, double rejection_prob)
{
    if (!has_pt_ || pair >= swap_attempted_.size())
    {
        return;
    }
    ++swap_attempted_[pair];
    if (accepted)
    {
        ++swap_accepted_[pair];
    }
    if (record_barrier)
    {
        swap_barrier_sum_[pair] += rejection_prob;
        ++swap_barrier_count_[pair];
    }
}

void WindowBuffer::emit_clone_formation_ended(int iteration, const Chain &cold)
{
    EventRecord ev;
    ev.kind = EventRecord::Kind::CloneFormationEnded;
    ev.iteration = iteration;
    int num_clones = 0;
    int filled_slots = 0;
    for (const auto &meta : cold.clones_)
    {
        if (meta.is_live())
        {
            ++num_clones;
            filled_slots += meta.carriers;
        }
    }
    ev.num_clones = num_clones;
    ev.filled_slots = filled_slots;
    events_.push_back(std::move(ev));
}

void WindowBuffer::emit_temperatures_adapted(
    const std::vector<float> &temperatures, const std::vector<double> &barriers)
{
    EventRecord ev;
    ev.kind = EventRecord::Kind::TemperaturesAdapted;
    ev.iteration = current_iteration_;
    ev.temperatures.reserve(temperatures.size());
    for (float t : temperatures)
    {
        ev.temperatures.push_back(static_cast<double>(t));
    }
    ev.barriers = barriers;
    events_.push_back(std::move(ev));
}

void WindowBuffer::emit_label_schedule_frozen(int iteration, const Chain &chain)
{
    EventRecord ev;
    ev.kind = EventRecord::Kind::LabelScheduleFrozen;
    ev.iteration = iteration;
    ev.frozen_schedule.gibbs_interval = chain.label_gibbs_interval_used();
    ev.frozen_schedule.use_mh = chain.label_schedule_.use_mh;
    ev.frozen_schedule.velocity_gibbs =
        finite_or_na(chain.label_schedule_.velocity_gibbs);
    ev.frozen_schedule.velocity_mixed =
        finite_or_na(chain.label_schedule_.velocity_mixed);
    events_.push_back(std::move(ev));
}

void WindowBuffer::emit_burn_in_ended(const MCMC &mcmc, int iteration)
{
    EventRecord ev;
    ev.kind = EventRecord::Kind::BurnInEnded;
    ev.iteration = iteration;

    ev.temperatures.reserve(mcmc.temp_gradient.size());
    for (float t : mcmc.temp_gradient)
    {
        ev.temperatures.push_back(static_cast<double>(t));
    }

    ev.burn_in_schedules.reserve(mcmc.chains.size());
    ev.burn_in_variances.reserve(mcmc.chains.size());
    for (const Chain &ch : mcmc.chains)
    {
        LabelScheduleSnapshot snap;
        snap.gibbs_interval = ch.label_gibbs_interval_used();
        snap.use_mh = ch.label_schedule_.use_mh;
        snap.velocity_gibbs = finite_or_na(ch.label_schedule_.velocity_gibbs);
        snap.velocity_mixed = finite_or_na(ch.label_schedule_.velocity_mixed);
        snap.switches_gibbs = finite_or_na(ch.label_schedule_.switches_gibbs);
        snap.switches_mh = finite_or_na(ch.label_schedule_.switches_mh);
        snap.cost_gibbs = finite_or_na(ch.label_schedule_.cost_gibbs);
        snap.cost_mh = finite_or_na(ch.label_schedule_.cost_mh);
        snap.cost_other = finite_or_na(ch.label_schedule_.cost_other);
        ev.burn_in_schedules.push_back(snap);

        VariancesSnapshot vs;
        vs.allele_freq_var = ch.p_prop_var;
        vs.eps_neg_var = ch.eps_neg_var;
        vs.eps_pos_var = ch.eps_pos_var;
        vs.r_var = ch.r_var;
        vs.eff_coi_var = ch.eff_coi_var;
        vs.mean_coi_var = ch.mean_coi_var;
        vs.drift_var = ch.drift_var;
        if (has_clone_sharing_)
        {
            vs.has_founder_mismatch = true;
            vs.founder_mismatch_var = ch.founder_mismatch_var;
        }
        if (has_clone_families_)
        {
            vs.has_group_drift = true;
            vs.group_drift_var = ch.group_drift_var;
        }
        ev.burn_in_variances.push_back(std::move(vs));
    }

    events_.push_back(std::move(ev));
}

void WindowBuffer::emit_non_finite_value(int iteration, const Chain &cold)
{
    EventRecord ev;
    ev.kind = EventRecord::Kind::NonFiniteValue;
    ev.iteration = iteration;
    int sample_1based = 0;
    int locus_1based = 0;
    if (cold.first_nonfinite_genotyping_term(sample_1based, locus_1based))
    {
        ev.sample_idx = sample_1based;
        ev.locus_idx = locus_1based;
    }
    cold.collect_nonfinite_prior_terms(ev.prior_counts);
    events_.push_back(std::move(ev));
}

void WindowBuffer::finish_window(const MCMC &mcmc)
{
    const std::size_t n_s = samplers_.size();
    const std::size_t n_pt = mcmc.chains.size();
    acc_tempered_chain_.reserve(n_pt * n_s);
    acc_sampler_.reserve(n_pt * n_s);
    acc_accepted_.reserve(n_pt * n_s);
    acc_proposed_.reserve(n_pt * n_s);

    for (std::size_t r = 0; r < n_pt; ++r)
    {
        const Chain &ch = mcmc.chains[r];
        for (std::size_t s = 0; s < n_s; ++s)
        {
            const std::size_t idx = r * n_s + s;
            const std::int64_t end_acc = samplers_[s].read_accepted(ch);
            const std::int64_t delta_acc = end_acc - accept_start_[idx];

            acc_tempered_chain_.push_back(static_cast<double>(r));
            acc_sampler_.push_back(samplers_[s].id);
            acc_accepted_.push_back(static_cast<double>(delta_acc));
            if (samplers_[s].has_proposed)
            {
                const std::int64_t end_prop = samplers_[s].read_proposed(ch);
                acc_proposed_.push_back(
                    static_cast<double>(end_prop - propose_start_[idx]));
            }
            else
            {
                acc_proposed_.push_back(NA_REAL);
            }
        }
    }

    if (has_pt_)
    {
        const std::size_t n_pairs = n_pt - 1;
        sw_pair_.reserve(n_pairs);
        sw_accepted_.reserve(n_pairs);
        sw_attempted_.reserve(n_pairs);
        sw_barrier_.reserve(n_pairs);
        for (std::size_t k = 0; k < n_pairs; ++k)
        {
            sw_pair_.push_back(static_cast<double>(k));
            sw_accepted_.push_back(static_cast<double>(swap_accepted_[k]));
            sw_attempted_.push_back(static_cast<double>(swap_attempted_[k]));
            if (swap_barrier_count_[k] > 0)
            {
                sw_barrier_.push_back(
                    swap_barrier_sum_[k] /
                    static_cast<double>(swap_barrier_count_[k]));
            }
            else
            {
                sw_barrier_.push_back(NA_REAL);
            }
        }
    }
}

Rcpp::List WindowBuffer::take_tables()
{
    NamedList tables;

    if (!rs_iter_.empty())
    {
        NamedList t;
        t.add("iteration", rs_iter_);
        t.add("likelihood", to_numeric(rs_likelihood_));
        t.add("prior", to_numeric(rs_prior_));
        t.add("posterior", to_numeric(rs_posterior_));
        if (!has_pop_coi_)
        {
            t.add("lam_coi", to_numeric(rs_lam_coi_));
        }
        if (has_hierarchical_drift_)
        {
            t.add("population_drift_mean", to_numeric(rs_drift_mean_));
            t.add("population_drift_concentration", to_numeric(rs_drift_conc_));
        }
        if (has_site_field_)
        {
            t.add("site_field_variance", rs_sf_var_);
            t.add("site_field_length", rs_sf_len_);
            t.add("site_field_nugget", rs_sf_nugget_);
        }
        if (has_clone_sharing_)
        {
            t.add("clone_fill_rate", to_numeric(rs_clone_fill_));
            t.add("clone_concentration", to_numeric(rs_clone_conc_));
            t.add("founder_mismatch_rate", to_numeric(rs_founder_mismatch_));
        }
        if (has_clone_families_)
        {
            t.add("family_joining_rate", to_numeric(rs_family_joining_));
        }
        if (has_group_drift_)
        {
            t.add("group_drift", to_numeric(rs_group_drift_));
        }
        if (has_descent_share_)
        {
            t.add("partial_member_rate", rs_partial_member_rate_);
        }
        if (has_parent_sides_)
        {
            t.add("member_side_rate", rs_member_side_rate_);
            t.add("partial_side_rate", rs_partial_side_rate_);
        }
        if (has_outsider_local_rate_)
        {
            t.add("outsider_local_rate", rs_outsider_local_rate_);
        }
        if (has_count_observation_)
        {
            t.add("evenness_log_mean", to_numeric(rs_evenness_mu_));
            t.add("evenness_log_sd", to_numeric(rs_evenness_sigma_));
        }
        if (has_eps_pos_density_)
        {
            t.add("eps_pos_density_slope", to_numeric(rs_eps_pos_slope_));
            t.add("eps_pos_hier_sigma", to_numeric(rs_eps_pos_sigma_));
        }
        if (has_co_transmission_)
        {
            t.add("co_transmission_duplication",
                  to_numeric(rs_ct_duplication_));
        }
        tables.add("run_scalars", t.list());
    }

    if (!smp_iter_.empty())
    {
        NamedList t;
        t.add("iteration", smp_iter_);
        t.add("sample_idx", smp_idx_);
        t.add("coi", smp_coi_);
        if (has_relatedness_)
        {
            t.add("relatedness", to_numeric(smp_relatedness_));
        }
        t.add("eps_pos", to_numeric(smp_eps_pos_));
        t.add("eps_neg", to_numeric(smp_eps_neg_));
        if (has_unlabelled_pops_)
        {
            t.add("population", smp_population_);
        }
        if (has_count_observation_)
        {
            t.add("within_host_evenness", to_numeric(smp_evenness_));
        }
        if (has_biomass_dropout_)
        {
            t.add("template_biomass", to_numeric(smp_biomass_));
        }
        if (has_co_transmission_)
        {
            t.add("co_transmitting", smp_co_transmitting_);
        }
        tables.add("samples", t.list());
    }

    if (!batch_iter_.empty())
    {
        NamedList t;
        t.add("iteration", batch_iter_);
        t.add("batch_idx", batch_idx_);
        if (has_biomass_calibration_)
        {
            t.add("biomass_calibration", to_numeric(batch_biomass_cal_));
        }
        if (has_eps_pos_density_)
        {
            t.add("eps_pos_hier_mu", to_numeric(batch_eps_pos_mu_));
        }
        tables.add("batches", t.list());
    }

    if (!pop_iter_.empty())
    {
        NamedList t;
        t.add("iteration", pop_iter_);
        t.add("population", pop_pop_);
        if (has_pop_weight_)
        {
            t.add("weight", to_numeric(pop_weight_));
        }
        if (has_pop_drift_)
        {
            t.add("drift", to_numeric(pop_drift_));
        }
        if (has_pop_coi_)
        {
            t.add("lam_coi", to_numeric(pop_lam_coi_));
        }
        if (has_co_transmission_)
        {
            t.add("co_transmission_fraction", to_numeric(pop_ct_fraction_));
        }
        tables.add("populations", t.list());
    }

    if (!mem_iter_.empty())
    {
        NamedList t;
        t.add("iteration", mem_iter_);
        t.add("sample_idx", mem_sample_idx_);
        t.add("population", mem_population_);
        t.add("prob", to_numeric(mem_prob_));
        tables.add("population_membership", t.list());
    }

    if (!af_iter_.empty())
    {
        NamedList t;
        t.add("iteration", af_iter_);
        t.add("population", af_population_);
        t.add("locus_idx", af_locus_idx_);
        t.add("allele_idx", af_allele_idx_);
        t.add("frequency", to_numeric(af_frequency_));
        tables.add("allele_frequencies", t.list());
    }

    if (!anc_iter_.empty())
    {
        NamedList t;
        t.add("iteration", anc_iter_);
        t.add("locus_idx", anc_locus_idx_);
        t.add("allele_idx", anc_allele_idx_);
        t.add("frequency", to_numeric(anc_frequency_));
        tables.add("ancestral_frequencies", t.list());
    }

    if (!sc_iter_.empty())
    {
        NamedList t;
        t.add("iteration", sc_iter_);
        t.add("sample_idx", sc_sample_idx_);
        t.add("clone_id", sc_clone_id_);
        tables.add("sample_clones", t.list());
    }

    if (!cl_iter_.empty())
    {
        NamedList t;
        t.add("iteration", cl_iter_);
        t.add("clone_id", cl_clone_id_);
        if (has_clone_families_)
        {
            t.add("family_id", cl_family_id_);
        }
        if (has_free_origin_)
        {
            t.add("origin", cl_origin_);
            t.add("outsider_origin", cl_outsider_origin_);
        }
        if (has_descent_share_)
        {
            t.add("descent_share", cl_descent_share_);
            t.add("is_partial", to_logical(cl_is_partial_));
        }
        if (has_parent_sides_)
        {
            t.add("side", cl_side_);
        }
        if (has_outcross_)
        {
            t.add("outcross_id", cl_outcross_id_);
        }
        tables.add("clones", t.list());
    }

    if (!fam_iter_.empty())
    {
        NamedList t;
        t.add("iteration", fam_iter_);
        t.add("family_id", fam_family_id_);
        if (has_free_origin_)
        {
            t.add("origin", fam_origin_);
        }
        if (has_likeness_)
        {
            t.add("parent_likeness", fam_parent_likeness_);
        }
        tables.add("families", t.list());
    }

    if (!cf_iter_.empty())
    {
        const std::size_t n_rows = cf_iter_.size();
        Rcpp::List founders(n_rows);
        for (std::size_t r = 0; r < n_rows; ++r)
        {
            const auto begin =
                cf_founders_flat_.begin() +
                static_cast<std::ptrdiff_t>(r * num_loci_);
            founders[r] = Rcpp::IntegerVector(
                begin, begin + static_cast<std::ptrdiff_t>(num_loci_));
        }
        NamedList t;
        t.add("iteration", cf_iter_);
        t.add("clone_id", cf_clone_id_);
        t.add("founders", founders);
        tables.add("clone_founders", t.list());
    }

    if (!lg_iter_.empty())
    {
        NamedList t;
        t.add("iteration", lg_iter_);
        t.add("sample_idx", lg_sample_idx_);
        t.add("locus_idx", lg_locus_idx_);
        t.add("alleles", lg_alleles_);
        tables.add("latent_genotypes", t.list());
    }

    if (!ch_iter_.empty())
    {
        NamedList t;
        t.add("iteration", ch_iter_);
        t.add("temperature_slot", ch_temp_slot_);
        t.add("tempered_chain", ch_tempered_chain_);
        t.add("temperature", ch_temperature_);
        t.add("prior", to_numeric(ch_prior_));
        t.add("likelihood", to_numeric(ch_likelihood_));
        tables.add("chains", t.list());
    }

    if (!acc_sampler_.empty())
    {
        NamedList t;
        t.add("tempered_chain", acc_tempered_chain_);
        t.add("sampler", acc_sampler_);
        t.add("accepted", acc_accepted_);
        t.add("proposed", acc_proposed_);
        tables.add("acceptance", t.list());
    }

    if (!sw_pair_.empty())
    {
        NamedList t;
        t.add("temperature_pair", sw_pair_);
        t.add("accepted", sw_accepted_);
        t.add("attempted", sw_attempted_);
        t.add("barrier", sw_barrier_);
        tables.add("swaps", t.list());
    }

    return tables.list();
}

Rcpp::List WindowBuffer::take_events()
{
    Rcpp::List out(events_.size());
    for (std::size_t i = 0; i < events_.size(); ++i)
    {
        const EventRecord &ev = events_[i];
        std::string type;
        Rcpp::List payload;

        switch (ev.kind)
        {
            case EventRecord::Kind::CloneFormationEnded:
            {
                type = "clone_formation_ended";
                NamedList p;
                p.add("num_clones", ev.num_clones);
                p.add("filled_slots", ev.filled_slots);
                payload = p.list();
                break;
            }
            case EventRecord::Kind::TemperaturesAdapted:
            {
                type = "temperatures_adapted";
                NamedList p;
                p.add("temperatures", ev.temperatures);
                p.add("barriers", ev.barriers);
                payload = p.list();
                break;
            }
            case EventRecord::Kind::LabelScheduleFrozen:
            {
                type = "label_schedule_frozen";
                NamedList p;
                p.add("use_mh", ev.frozen_schedule.use_mh);
                p.add("gibbs_interval", ev.frozen_schedule.gibbs_interval);
                p.add("velocity_gibbs", ev.frozen_schedule.velocity_gibbs);
                p.add("velocity_mixed", ev.frozen_schedule.velocity_mixed);
                payload = p.list();
                break;
            }
            case EventRecord::Kind::BurnInEnded:
            {
                type = "burn_in_ended";
                Rcpp::List schedules(ev.burn_in_schedules.size());
                for (std::size_t r = 0; r < ev.burn_in_schedules.size(); ++r)
                {
                    const auto &s = ev.burn_in_schedules[r];
                    NamedList entry;
                    entry.add("gibbs_interval", s.gibbs_interval);
                    entry.add("use_mh", s.use_mh);
                    entry.add("velocity_gibbs", s.velocity_gibbs);
                    entry.add("velocity_mixed", s.velocity_mixed);
                    entry.add("switches_gibbs", s.switches_gibbs);
                    entry.add("switches_mh", s.switches_mh);
                    entry.add("cost_gibbs", s.cost_gibbs);
                    entry.add("cost_mh", s.cost_mh);
                    entry.add("cost_other", s.cost_other);
                    schedules[r] = entry.list();
                }

                Rcpp::List variances(ev.burn_in_variances.size());
                for (std::size_t r = 0; r < ev.burn_in_variances.size(); ++r)
                {
                    const auto &v = ev.burn_in_variances[r];
                    NamedList entry;
                    entry.add("allele_freq_var", v.allele_freq_var);
                    entry.add("eps_neg_var", v.eps_neg_var);
                    entry.add("eps_pos_var", v.eps_pos_var);
                    entry.add("r_var", v.r_var);
                    entry.add("eff_coi_var", v.eff_coi_var);
                    entry.add("mean_coi_var", v.mean_coi_var);
                    entry.add("drift_var", v.drift_var);
                    if (v.has_founder_mismatch)
                    {
                        entry.add("founder_mismatch_var",
                                  v.founder_mismatch_var);
                    }
                    if (v.has_group_drift)
                    {
                        entry.add("group_drift_var", v.group_drift_var);
                    }
                    variances[r] = entry.list();
                }

                NamedList p;
                p.add("temperatures", ev.temperatures);
                p.add("label_schedule", schedules);
                p.add("sampling_variances", variances);
                payload = p.list();
                break;
            }
            case EventRecord::Kind::NonFiniteValue:
            {
                type = "non_finite_value";
                Rcpp::IntegerVector pc(ev.prior_counts.size());
                Rcpp::CharacterVector pc_names(ev.prior_counts.size());
                std::size_t k = 0;
                for (const auto &kv : ev.prior_counts)
                {
                    pc_names[k] = kv.first;
                    pc[k] = kv.second;
                    ++k;
                }
                pc.names() = pc_names;
                NamedList p;
                p.add("sample_idx",
                      ev.sample_idx > 0 ? ev.sample_idx : NA_INTEGER);
                p.add("locus_idx",
                      ev.locus_idx > 0 ? ev.locus_idx : NA_INTEGER);
                p.add("prior_counts", pc);
                payload = p.list();
                break;
            }
        }

        NamedList rec;
        rec.add("iteration", static_cast<double>(ev.iteration));
        rec.add("type", type);
        rec.add("payload", payload);
        out[i] = rec.list();
    }
    return out;
}

void WindowBuffer::clear()
{
    rs_iter_.clear();
    rs_likelihood_.clear();
    rs_prior_.clear();
    rs_posterior_.clear();
    rs_lam_coi_.clear();
    rs_drift_mean_.clear();
    rs_drift_conc_.clear();
    rs_sf_var_.clear();
    rs_sf_len_.clear();
    rs_sf_nugget_.clear();
    rs_clone_fill_.clear();
    rs_clone_conc_.clear();
    rs_founder_mismatch_.clear();
    rs_family_joining_.clear();
    rs_group_drift_.clear();
    rs_partial_member_rate_.clear();
    rs_member_side_rate_.clear();
    rs_partial_side_rate_.clear();
    rs_outsider_local_rate_.clear();
    rs_evenness_mu_.clear();
    rs_evenness_sigma_.clear();
    rs_eps_pos_slope_.clear();
    rs_eps_pos_sigma_.clear();
    rs_ct_duplication_.clear();

    smp_iter_.clear();
    smp_idx_.clear();
    smp_coi_.clear();
    smp_relatedness_.clear();
    smp_eps_pos_.clear();
    smp_eps_neg_.clear();
    smp_population_.clear();
    smp_evenness_.clear();
    smp_biomass_.clear();
    smp_co_transmitting_.clear();

    batch_iter_.clear();
    batch_idx_.clear();
    batch_biomass_cal_.clear();
    batch_eps_pos_mu_.clear();

    pop_iter_.clear();
    pop_pop_.clear();
    pop_weight_.clear();
    pop_drift_.clear();
    pop_lam_coi_.clear();
    pop_ct_fraction_.clear();

    mem_iter_.clear();
    mem_sample_idx_.clear();
    mem_population_.clear();
    mem_prob_.clear();

    af_iter_.clear();
    af_population_.clear();
    af_locus_idx_.clear();
    af_allele_idx_.clear();
    af_frequency_.clear();

    anc_iter_.clear();
    anc_locus_idx_.clear();
    anc_allele_idx_.clear();
    anc_frequency_.clear();

    sc_iter_.clear();
    sc_sample_idx_.clear();
    sc_clone_id_.clear();

    cl_iter_.clear();
    cl_clone_id_.clear();
    cl_family_id_.clear();
    cl_origin_.clear();
    cl_outsider_origin_.clear();
    cl_descent_share_.clear();
    cl_is_partial_.clear();
    cl_side_.clear();
    cl_outcross_id_.clear();

    fam_iter_.clear();
    fam_family_id_.clear();
    fam_origin_.clear();
    fam_parent_likeness_.clear();

    cf_iter_.clear();
    cf_clone_id_.clear();
    cf_founders_flat_.clear();

    lg_iter_.clear();
    lg_sample_idx_.clear();
    lg_locus_idx_.clear();
    lg_alleles_.clear();

    ch_iter_.clear();
    ch_temp_slot_.clear();
    ch_tempered_chain_.clear();
    ch_temperature_.clear();
    ch_prior_.clear();
    ch_likelihood_.clear();

    acc_tempered_chain_.clear();
    acc_sampler_.clear();
    acc_accepted_.clear();
    acc_proposed_.clear();

    sw_pair_.clear();
    sw_accepted_.clear();
    sw_attempted_.clear();
    sw_barrier_.clear();

    events_.clear();
}
