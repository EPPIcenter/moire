// Chain's methods in this file, by concern:
//   initialization        initialize_*, empirical_allele_frequencies
//   latent genotypes      update_latent_genotypes, latent_reverse_log_density
//   COI and relatedness   update_m, update_eff_coi, eff_coi_*
//   co-transmission       update_jb, jb_*, update_omega, update_psi, psi_*
//   allele frequencies    update_p, update_p_for_population
//   labels                update_z, update_z_mh, update_z_gibbs,
//                         label_mh_log_ratio, label_log_prior,
//                         commit_label_prior, decide_label_schedule, update_pi
//   split-merge           update_split_merge, propose_split, propose_merge,
//                         accept_split_merge
//   error rates, evenness update_eps_pos, update_eps_neg, update_kappa*
//   joint sample move     update_samples
//   mean COI              update_mean_coi, update_mean_coi_collapsed
//   likelihood and prior  calc_transmission_process (the per-locus terms are
//                         in transmission_process.cpp), compute_obs_terms,
//                         obs_log_likelihood, calc_new_*,
//                         resync_totals, calculate_*_likelihood
//   F-model               update_p_anc, update_drift, update_drift_hyper,
//                         calculate_p_prior
//   running totals        initialize_likelihood, save_*, restore_*
// The population parameters (mean COI, co-transmission fraction) that
// split-merge and the label moves share are in population_parameter.cpp;
// the observation terms and their saved copies are in observation_state.cpp.

#include "chain.h"

#include "biomass_dropout.h"
#include "math_fast.h"
#include "mcmc_utils.h"
#include "sampler.h"

#include <cmath>
#include <algorithm>

#if defined(__cpp_lib_execution) && __cpp_lib_execution >= 201603
#include <execution>
#include "RcppParallel.h"
#define HAS_EXECUTION 1
#endif

#include <limits>
#include <map>
#include <numeric>

namespace
{
const MeanCoiParameter mean_coi_parameter{};
const CoTransmissionFractionParameter co_transmission_fraction_parameter{};
}  // namespace

void Chain::initialize_latent_genotypes()
{
    latent_genotypes_new.clear();
    latent_genotypes_old.clear();
    for (std::size_t jj = 0; jj < genotyping_data.num_loci; ++jj)
    {
        latent_genotypes_new.push_back(std::vector<std::vector<int>>{});
        latent_genotypes_old.push_back(std::vector<std::vector<int>>{});

        for (std::size_t ii = 0; ii < genotyping_data.num_samples; ++ii)
        {
            // A missing locus has no latent genotype: nothing reads it, and
            // proposing one would add a term for an unconstrained variable to
            // every COI move's ratio.
            std::vector<int> latent{};
            if (!params.marginalize_latents and !genotyping_data.is_missing(jj, ii))
            {
                SampleErrorState init_state = error_state(ii);
                if (obs_.has_evenness())
                {
                    init_state.eps_neg = .05f;
                    init_state.eps_pos = .01f;
                    init_state.kappa = std::max(init_state.kappa, 1.0f);
                }
                else
                {
                    init_state.eps_neg = .2f;
                    init_state.eps_pos = .2f;
                }
                obs_.model().sample_latent_genotype(
                    sampler, observation_at(jj, ii),
                    sample_law(ii).max_lineages(), init_state, latent);
            }

            latent_genotypes_new.back().push_back(latent);
            latent_genotypes_old.back().push_back(latent);
        }
    }
}

std::vector<float> Chain::empirical_allele_frequencies(
    int locus, std::vector<int> const &samples) const
{
    std::vector<float> counts(genotyping_data.num_alleles[locus], 1.0f);
    for (const int i : samples)
    {
        if (genotyping_data.is_missing(locus, i))
        {
            continue;
        }
        const auto &obs = genotyping_data.get_observed_alleles(locus, i);
        for (std::size_t a = 0; a < obs.size(); ++a)
        {
            counts[a] += static_cast<float>(obs[a]);
        }
    }
    float total = 0.0f;
    for (const float c : counts)
    {
        total += c;
    }
    for (float &c : counts)
    {
        c /= total;
    }
    return counts;
}

// Initialize allele frequencies, one table per population. With a single
// population the table is a random Dirichlet draw as before. With several,
// the F-model is in effect: the ancestral table starts at the pooled observed
// allele frequencies and each population's table starts from its members'.
void Chain::initialize_p()
{
    const std::size_t num_populations = params.num_populations;
    const std::size_t num_loci = genotyping_data.num_loci;

    auto linear_to_log = [](std::vector<float> const &lin) {
        std::vector<double> out(lin.size());
        for (std::size_t a = 0; a < lin.size(); ++a)
        {
            out[a] = lin[a] > 0.0f
                         ? std::log(static_cast<double>(lin[a]))
                         : -std::numeric_limits<double>::infinity();
        }
        math_fast::normalize_log_simplex(out);
        return out;
    };

    log_p.assign(num_populations, {});
    p.assign(num_populations, {});
    p_prop_var.assign(num_populations, {});
    p_accept.assign(num_populations, {});
    p_attempt.assign(num_populations, {});

    log_p_anc.clear();
    p_anc.clear();
    drift.clear();
    drift_var.clear();
    drift_accept.clear();
    p_prior_new.clear();
    p_prior_old.clear();
    drift_prior_new.clear();
    drift_prior_old.clear();

    if (uses_f_model())
    {
        std::vector<int> all_samples(genotyping_data.num_samples);
        std::iota(all_samples.begin(), all_samples.end(), 0);
        log_p_anc.reserve(num_loci);
        p_anc.resize(num_loci);
        p_anc_var.assign(num_loci, {});
        p_anc_accept.assign(num_loci, {});
        p_anc_attempt.assign(num_loci, {});
        for (std::size_t j = 0; j < num_loci; ++j)
        {
            log_p_anc.push_back(
                linear_to_log(empirical_allele_frequencies(j, all_samples)));
            sync_p_anc_locus_from_log_p_anc(static_cast<int>(j));
            p_anc_var[j].assign(genotyping_data.num_alleles[j], 1.0f);
            p_anc_accept[j].assign(genotyping_data.num_alleles[j], 0);
            p_anc_attempt[j].assign(genotyping_data.num_alleles[j], 0);
        }

        drift_a = params.drift_alpha;
        drift_b = params.drift_beta;
        drift_mean_var = 1.0f;
        drift_conc_var = 1.0f;
        drift_mean_accept = 0;
        drift_conc_accept = 0;
        calculate_drift_hyper_prior();
        const float prior_mean = drift_a / (drift_a + drift_b);
        drift.assign(num_populations, prior_mean < params.max_population_drift
                                          ? prior_mean
                                          : params.max_population_drift / 2);
        drift_var.assign(num_populations, 1.0f);
        drift_accept.assign(num_populations, 0);
        p_prior_new.assign(num_populations, std::vector<double>(num_loci, 0.0));
        p_prior_old.assign(num_populations, std::vector<double>(num_loci, 0.0));
        drift_prior_new.assign(num_populations, 0.0f);
        drift_prior_old.assign(num_populations, 0.0f);
    }

    for (std::size_t k = 0; k < num_populations; ++k)
    {
        log_p[k].reserve(num_loci);
        for (std::size_t j = 0; j < num_loci; ++j)
        {
            if (params.fixed_site_freqs)
            {
                log_p[k].push_back(linear_to_log(params.site_freqs[k][j]));
            }
            else if (uses_f_model())
            {
                log_p[k].push_back(
                    samples_by_population_[k].empty()
                        ? log_p_anc[j]
                        : linear_to_log(empirical_allele_frequencies(
                              j, samples_by_population_[k])));
            }
            else
            {
                log_p[k].push_back(sampler.sample_log_dirichlet(
                    std::vector<double>(genotyping_data.num_alleles[j], 10.0)));
            }
        }
        sync_p_pop_from_log_p(static_cast<int>(k));

        p_prop_var[k].resize(num_loci);
        p_accept[k].resize(num_loci);
        p_attempt[k].resize(num_loci);
        for (std::size_t j = 0; j < num_loci; ++j)
        {
            const int total_alleles = static_cast<int>(log_p[k][j].size());
            p_prop_var[k][j] = std::vector<float>(total_alleles, 1);
            p_accept[k][j] = std::vector<int>(total_alleles, 0);
            p_attempt[k][j] = std::vector<int>(total_alleles, 0);
        }
    }
    if (params.site_field)
    {
        initialize_site_field();
    }
    if (params.freq_use_nuts)
    {
        initialize_freq_nuts();
    }
};

// Initialize labels and mixing weights. With one population nothing is drawn,
// so the RNG stream matches a single-population run exactly.
void Chain::initialize_populations()
{
    const std::size_t num_populations = params.num_populations;
    const std::size_t num_samples = genotyping_data.num_samples;

    z.assign(num_samples, 0);
    log_pi.assign(num_populations,
                  -std::log(static_cast<double>(num_populations)));
    membership.assign(num_samples,
                      std::vector<float>(num_populations, 1.0f / num_populations));

    if (num_populations > 1)
    {
        if (!params.initial_population_labels.empty())
        {
            z = params.initial_population_labels;
        }
        else
        {
            for (std::size_t i = 0; i < num_samples; ++i)
            {
                z[i] = sampler.sample_random_int(0, num_populations - 1);
            }
        }
    }

    z_tx_scratch_.assign(num_populations,
                         std::vector<float>(genotyping_data.num_loci, 0.0f));
    z_obs_scratch_.assign(genotyping_data.num_loci, 0.0f);
    z_log_weights_.assign(num_populations, 0.0f);

    index_samples_by_population();

    if (params.fixed_labels and num_populations > 1)
    {
        // Known sites: each sample's membership is its site, and the
        // weights record each site's share of the samples; neither moves.
        const std::vector<int> counts = population_counts();
        for (std::size_t k = 0; k < num_populations; ++k)
        {
            log_pi[k] = counts[k] > 0
                            ? std::log(static_cast<double>(counts[k]) /
                                       static_cast<double>(num_samples))
                            : -std::numeric_limits<double>::infinity();
        }
        for (std::size_t i = 0; i < num_samples; ++i)
        {
            std::fill(membership[i].begin(), membership[i].end(), 0.0f);
            membership[i][z[i]] = 1.0f;
        }
    }
    // A supplied partition is a state, so give it weights from their
    // conditional; under uniform weights the first label sweep would
    // scatter samples into populations the partition left empty.
    else if (num_populations > 1 and !params.initial_population_labels.empty())
    {
        sampler.sample_log_dirichlet(pi_proposal_shape(population_counts()),
                                     log_pi);
    }
    sync_pi_from_log_pi();
}

void Chain::index_samples_by_population()
{
    samples_by_population_.assign(params.num_populations, {});
    for (std::size_t i = 0; i < z.size(); ++i)
    {
        samples_by_population_[z[i]].push_back(static_cast<int>(i));
    }
}

void Chain::initialize_m()
{
    m.clear();
    m_accept.clear();
    sample_accept.clear();

    m.reserve(genotyping_data.num_samples);
    for (const auto coi : genotyping_data.observed_coi)
    {
        // Never start below the maximum number of alleles already observed in
        // this sample. Downward COI jitter can make latent-genotype FP/FN
        // constraints empty and yield a non-finite genotyping log-likelihood.
        const int lower = std::clamp(coi, 1, params.max_coi);
        const int m_coi =
            std::clamp(coi + sampler.sample_coi_delta(3), lower, params.max_coi);
        m.push_back(m_coi);
    }
    m_accept.resize(genotyping_data.num_samples, 0);
    sample_accept.resize(genotyping_data.num_samples, 0);
    latent_accept.assign(genotyping_data.num_samples, 0);
}

void Chain::initialize_eps_neg()
{
    eps_neg.clear();
    eps_neg_accept.clear();
    eps_neg_var.clear();

    eps_neg.reserve(genotyping_data.num_samples);
    const float eps_lo = std::nextafter(min_sampled, 1.0f);
    for (size_t i = 0; i < genotyping_data.num_samples; ++i)
    {
        eps_neg.push_back(std::max(sampler.sample_unif() * .1f, eps_lo));
    }
    eps_neg_accept.resize(genotyping_data.num_samples, 0);
    eps_neg_var.resize(genotyping_data.num_samples, 1);
}

// Under presence/absence there is no kappa, and no draws are spent on one.
void Chain::initialize_kappa()
{
    if (obs_.has_evenness())
    {
        obs_.evenness().initialize(genotyping_data.num_samples, params, sampler);
    }
    if (obs_.has_biomass())
    {
        obs_.biomass_state().initialize(genotyping_data.num_samples, params,
                                        sampler);
    }
    if (obs_.has_eps_pos_hier())
    {
        obs_.eps_pos_hier().initialize(params, sampler);
    }
}

void Chain::initialize_eps_pos()
{
    eps_pos.clear();
    eps_pos_accept.clear();
    eps_pos_var.clear();

    eps_pos.reserve(genotyping_data.num_samples);
    const float eps_lo = std::nextafter(min_sampled, 1.0f);
    for (size_t i = 0; i < genotyping_data.num_samples; ++i)
    {
        eps_pos.push_back(std::max(sampler.sample_unif() * .1f, eps_lo));
    }
    eps_pos_accept.resize(genotyping_data.num_samples, 0);
    eps_pos_var.resize(genotyping_data.num_samples, 1);
}

void Chain::initialize_r()
{
    r.clear();
    r_var.clear();
    eff_coi_accept.clear();
    eff_coi_var.clear();

    r.reserve(genotyping_data.num_samples);
    if (params.allow_relatedness)
    {
        const float r_lo = std::nextafter(min_sampled, 1.0f);
        const float r_hi = std::nextafter(.99f, 0.0f);
        for (size_t i = 0; i < genotyping_data.num_samples; ++i)
        {
            r.push_back(std::clamp(sampler.sample_unif() * .99f, r_lo, r_hi));
        }
    }
    else
    {
        r.resize(genotyping_data.num_samples, 0.0);
    }
    r_var.resize(genotyping_data.num_samples, 1);
    eff_coi_accept.resize(genotyping_data.num_samples, 0);
    eff_coi_var.resize(genotyping_data.num_samples, 1);
    ecoi_state_.assign(genotyping_data.num_samples, EffCoiTerms{});
    initialize_co_transmission();
}

void Chain::initialize_co_transmission()
{
    // Sized either way so that nothing indexes past the end, but drawn only
    // when the model is on: consuming the stream otherwise would move every
    // default-path draw.
    b.assign(genotyping_data.num_samples, 0);
    omega.assign(num_omega_groups(), 0.0f);
    jb_state_.assign(genotyping_data.num_samples, JbTerms{});
    if (!params.co_transmission)
    {
        return;
    }

    psi = params.fixed_psi
              ? params.psi_alpha / (params.psi_alpha + params.psi_beta)
              : sampler.sample_beta(params.psi_alpha, params.psi_beta,
                                    min_sampled,
                                    1.0f -
                                        std::numeric_limits<float>::epsilon());
    for (int k = 0; k < num_omega_groups(); ++k)
    {
        omega[k] = sampler.sample_beta(
            params.omega_alpha, params.omega_beta, min_sampled,
            1.0f - std::numeric_limits<float>::epsilon());
    }
    for (std::size_t i = 0; i < genotyping_data.num_samples; ++i)
    {
        // J starts where initialize_m put it and B at a draw the grid
        // admits, so that J + B lineages can still cover what was observed.
        const int top = max_b(m[i]);
        int draw = 0;
        for (int t = 0; t < top; ++t)
        {
            draw += sampler.sample_unif() < omega[0];
        }
        b[i] = draw;
        r[i] = implied_relatedness(static_cast<int>(i));
    }
    calculate_co_transmission_hyper_prior();
}

void Chain::initialize_parameters()
{
    initialize_m();
    initialize_eps_neg();
    initialize_kappa();
    initialize_eps_pos();
    initialize_r();
    initialize_latent_genotypes();
    // Labels first: population tables are seeded from their starting members.
    initialize_populations();
    initialize_p();
    initialize_clones();
    initialize_likelihood();
    initialize_within_host_nuts();
}

float Chain::latent_reverse_log_density_with(
    int sample, int lo_bound, std::vector<int> &founder_buf) const
{
    const int bound = sample_law(sample).max_lineages();
    float total = 0.0f;
    for (std::size_t jj = 0; jj < genotyping_data.num_loci; ++jj)
    {
        if (!redraw_locus(sample, jj, lo_bound))
        {
            continue;
        }
        total += latent_proposal_log_density_with(
            sample, static_cast<int>(jj), bound, error_state(sample),
            latent_genotypes_new[jj][sample], founder_buf);
    }
    return total;
}

float Chain::latent_reverse_log_density(int sample, int lo_bound)
{
    return latent_reverse_log_density_with(sample, lo_bound, founder_scratch_);
}

template <typename Rng, bool Parallel>
void Chain::update_latent_genotypes_sample(
    int i, Rng &rng, std::vector<int> &latent_prop, TransmissionProcess &tp,
    EgfMarginal &egf, std::vector<int> &founder_buf, long long &tx_counter)
{
    const std::size_t num_loci = genotyping_data.num_loci;
    const int bound = sample_law(i).max_lineages();
    const SampleErrorState state = error_state(i);
    for (std::size_t l = 0; l < num_loci; ++l)
    {
        if (genotyping_data.is_missing(l, i))
        {
            continue;
        }
        auto &latent = latent_genotypes_new[l][i];
        const std::size_t idx = static_cast<std::size_t>(i) * num_loci + l;
        const float curr_llik = genotyping_llik_new[idx];
        const float curr_tx = genotyping_tx_part_new[idx];
        const float curr_obs = genotyping_obs_part_new[idx];
        const float log_q_curr = latent_proposal_log_density_with(
            i, static_cast<int>(l), bound, state, latent, founder_buf);
        const float log_q_prop = sample_latent_proposal_with(
            rng, i, static_cast<int>(l), bound, state, latent_prop,
            founder_buf);
        std::swap(latent, latent_prop);
        const float new_tx = sample_transmission_with(
            i, static_cast<int>(l), frequency_table(i, static_cast<int>(l)), tp,
            egf, founder_buf, tx_counter,
            &log_frequency_table(i, static_cast<int>(l)));
        const float new_obs =
            obs_log_likelihood(i, static_cast<int>(l), latent);
        if constexpr (!Parallel)
        {
            set_genotype_term(idx, new_tx, new_obs);
        }
        else
        {
            write_genotype_term_local(idx, new_tx, new_obs);
        }
        double log_ratio = 0.0;
        if (temper_obs_only_)
        {
            const double tx_delta =
                static_cast<double>(genotyping_tx_part_new[idx]) - curr_tx;
            const double obs_delta =
                static_cast<double>(genotyping_obs_part_new[idx]) - curr_obs;
            log_ratio =
                tx_delta +
                (temp == 0.0f ? 0.0 : obs_delta * static_cast<double>(temp)) +
                static_cast<double>(log_q_curr) -
                static_cast<double>(log_q_prop);
        }
        else
        {
            log_ratio =
                (genotyping_llik_new[idx] - curr_llik) * sample_temp(i) +
                log_q_curr - log_q_prop;
        }
        if (mh_reject_rng(rng, log_ratio))
        {
            std::swap(latent, latent_prop);
            if constexpr (!Parallel)
            {
                restore_genotype_likelihood(i, static_cast<int>(l));
            }
            else
            {
                restore_genotype_term_local(idx);
            }
        }
        else
        {
            if constexpr (!Parallel)
            {
                save_genotype_likelihood(i, static_cast<int>(l));
            }
            else
            {
                save_genotype_term_local(idx);
            }
            latent_genotypes_old[l][i] = latent;
            ++latent_accept[i];
        }
    }
}

void Chain::update_latent_genotypes(int iteration)
{
    if (params.marginalize_latents)
    {
        return;
    }
    const std::size_t n = genotyping_data.num_samples;
    if (!use_parallel_kernels())
    {
        for (int i = 0; i < static_cast<int>(n); ++i)
        {
            update_latent_genotypes_sample<Sampler, false>(
                i, sampler, latent_prop_, transmission_, egf_marginal_,
                founder_scratch_, tx_evals_);
        }
        accept_llik(calc_new_likelihood());
    }
    else
    {
        ensure_worker_scratch();
        dispatch_parallel_for(n, [&](std::size_t i, std::size_t tid) {
            auto &ws = worker_scratch_.slots[tid];
            moire_parallel::DetRng rng(
                chain_seed_, static_cast<std::uint64_t>(iteration),
                moire_parallel::DetMoveTag::LatentGenotypes,
                static_cast<std::uint32_t>(i));
            update_latent_genotypes_sample<moire_parallel::DetRng, true>(
                static_cast<int>(i), rng, ws.latent_prop, ws.transmission,
                ws.egf_marginal, ws.founder_scratch, ws.tx_evals);
        });
        flush_worker_tx_evals();
        resync_llik_totals();
    }
}

std::vector<int> const &Chain::samples_in_order()
{
    if (sample_order_.size() != genotyping_data.num_samples)
    {
        sample_order_.resize(genotyping_data.num_samples);
        std::iota(sample_order_.begin(), sample_order_.end(), 0);
    }
    return sample_order_;
}

template <typename Rng, bool Parallel>
void Chain::update_m_sample(int ii, Rng &rng, TransmissionProcess &tp,
                            EgfMarginal &egf, std::vector<int> &founder_buf,
                            long long &tx_counter)
{
    const int prop_m = m[ii] + rng.sample_coi_delta(2);
    // Under co-transmission the latent bound is J + B, so B has to
    // come along: the Gibbs move on (J, B) holds the latent genotypes
    // fixed and cannot enlarge them, which is the same reason
    // update_m exists next to the eff-COI move. Both proposals are
    // symmetric and an out-of-range pair is simply not attempted.
    const int prop_b =
        params.co_transmission ? b[ii] + rng.sample_coi_delta(1) : 0;
    const bool valid_b =
        !params.co_transmission or
        (prop_b >= 0 and prop_m > 0 and prop_b <= max_b(prop_m));
    // A filled clone slot is one of the m strains.
    if (prop_m > 0 and prop_m <= params.max_coi and valid_b and
        prop_m >= carried_count(ii))
    {
        const int lo_bound = std::min(
            sample_law(ii).max_lineages(),
            params.co_transmission ? prop_m + prop_b : prop_m);
        // Reverse-proposal density of the current latents at the
        // current bound, before it moves, over the loci about to be
        // redrawn. Zero when latent genotypes are marginalized out.
        float adj_ratio =
            params.marginalize_latents
                ? 0.0f
                : latent_reverse_log_density_with(ii, lo_bound, founder_buf);

        const int prev_m = m[ii];
        const int prev_b = b[ii];
        m[ii] = prop_m;
        if (params.co_transmission)
        {
            b[ii] = prop_b;
        }

        LocalDelta prior_d;
        LocalDelta llik_d;
        LocalDelta tx_d;
        LocalDelta obs_d;

        if constexpr (!Parallel)
        {
            if (params.co_transmission)
            {
                calculate_relatedness_likelihood(ii);
            }
            calculate_coi_likelihood(ii);
            calculate_clone_slot_prior(ii);
        }
        else
        {
            if (params.co_transmission)
            {
                const float new_rel = static_cast<float>(
                    log_b_prior(m[ii], b[ii], omega[omega_group(ii)]));
                prior_d.add_term(relatedness_prior_old[ii], new_rel);
                relatedness_prior_new[ii] = new_rel;
            }
            const float new_coi =
                sampler.dztpois(m[ii], coi_prior_logs_[coi_group(ii)]);
            prior_d.add_term(coi_prior_old[ii], new_coi);
            coi_prior_new[ii] = new_coi;
            if (params.clone_sharing)
            {
                const float new_slot = static_cast<float>(
                    clone_slot_log_prior(m[ii], carried_count(ii)));
                prior_d.add_term(clone_slot_prior_old[ii], new_slot);
                clone_slot_prior_new[ii] = new_slot;
            }
        }

        const std::size_t num_loci = genotyping_data.num_loci;
        const std::size_t row_base = static_cast<std::size_t>(ii) * num_loci;

        // The law (and, in update_samples, the error rates) moved for
        // the whole sample, so every locus's likelihood is recomputed;
        // only the informative loci get new latents.
        for (std::size_t jj = 0; jj < num_loci; ++jj)
        {
            if (genotyping_data.is_missing(jj, ii))
            {
                continue;
            }
            const std::size_t idx = row_base + jj;
            float new_tx = 0.0f;
            float new_obs = 0.0f;
            if (!params.marginalize_latents and redraw_locus(ii, jj, lo_bound))
            {
                adj_ratio -= sample_latent_proposal_with(
                    rng, ii, static_cast<int>(jj),
                    sample_law(ii).max_lineages(), error_state(ii),
                    latent_genotypes_new[jj][ii], founder_buf);
                new_tx = sample_transmission_with(
                    ii, static_cast<int>(jj),
                    frequency_table(ii, static_cast<int>(jj)), tp, egf,
                    founder_buf, tx_counter,
                    &log_frequency_table(ii, static_cast<int>(jj)));
                new_obs = obs_log_likelihood(ii, static_cast<int>(jj),
                                             latent_genotypes_new[jj][ii]);
            }
            else
            {
                new_tx = sample_transmission_with(
                    ii, static_cast<int>(jj),
                    frequency_table(ii, static_cast<int>(jj)), tp, egf,
                    founder_buf, tx_counter,
                    &log_frequency_table(ii, static_cast<int>(jj)));
                new_obs = genotyping_obs_part_new[idx];
            }
            if constexpr (!Parallel)
            {
                set_genotype_term(idx, new_tx, new_obs);
            }
            else
            {
                write_genotype_term_local(idx, new_tx, new_obs);
                if (temper_obs_only_)
                {
                    tx_d.add_term(genotyping_tx_part_old[idx], new_tx);
                    obs_d.add_term(genotyping_obs_part_old[idx], new_obs);
                }
                else
                {
                    llik_d.add_term(genotyping_llik_old[idx], new_tx + new_obs);
                }
            }
        }

        double log_ratio = 0.0;
        double new_llik = 0.0;
        double new_prior = 0.0;
        if constexpr (!Parallel)
        {
            new_llik = calc_new_likelihood();
            new_prior = calc_new_prior();
            const double new_post = tempered_llik(new_llik) + new_prior;
            log_ratio = new_post - get_posterior() + adj_ratio;
        }
        else
        {
            const double d_llik =
                temper_obs_only_
                    ? combine_local_deltas(
                          tx_d.delta(1.0),
                          obs_d.delta(temp == 0.0f ? 0.0
                                                   : static_cast<double>(temp)))
                    : llik_d.delta(static_cast<double>(sample_temp(ii)));
            log_ratio = combine_local_deltas(d_llik, prior_d.delta(1.0)) +
                        static_cast<double>(adj_ratio);
        }

        if (!mh_reject_rng(rng, log_ratio))
        {
            if constexpr (!Parallel)
            {
                accept_llik(new_llik);
                prior = new_prior;
                save_coi_likelihood(ii);
                save_clone_slot_prior(ii);
                if (params.co_transmission)
                {
                    save_relatedness_likelihood(ii);
                    r[ii] = implied_relatedness(ii);
                }
                for (std::size_t jj = 0; jj < num_loci; ++jj)
                {
                    save_genotype_likelihood(ii, static_cast<int>(jj));
                    latent_genotypes_old[jj][ii] = latent_genotypes_new[jj][ii];
                }
            }
            else
            {
                coi_prior_old[ii] = coi_prior_new[ii];
                if (params.clone_sharing)
                {
                    clone_slot_prior_old[ii] = clone_slot_prior_new[ii];
                }
                if (params.co_transmission)
                {
                    relatedness_prior_old[ii] = relatedness_prior_new[ii];
                    r[ii] = implied_relatedness(ii);
                }
                for (std::size_t jj = 0; jj < num_loci; ++jj)
                {
                    save_genotype_term_local(row_base + jj);
                    latent_genotypes_old[jj][ii] = latent_genotypes_new[jj][ii];
                }
            }
            ++m_accept[ii];
        }
        else
        {
            m[ii] = prev_m;
            if constexpr (!Parallel)
            {
                restore_coi_likelihood(ii);
                restore_clone_slot_prior(ii);
                if (params.co_transmission)
                {
                    b[ii] = prev_b;
                    restore_relatedness_likelihood(ii);
                }
                for (std::size_t jj = 0; jj < num_loci; ++jj)
                {
                    restore_genotype_likelihood(ii, static_cast<int>(jj));
                    latent_genotypes_new[jj][ii] = latent_genotypes_old[jj][ii];
                }
            }
            else
            {
                coi_prior_new[ii] = coi_prior_old[ii];
                if (params.clone_sharing)
                {
                    clone_slot_prior_new[ii] = clone_slot_prior_old[ii];
                }
                if (params.co_transmission)
                {
                    b[ii] = prev_b;
                    relatedness_prior_new[ii] = relatedness_prior_old[ii];
                }
                for (std::size_t jj = 0; jj < num_loci; ++jj)
                {
                    restore_genotype_term_local(row_base + jj);
                    latent_genotypes_new[jj][ii] = latent_genotypes_old[jj][ii];
                }
            }
        }
    }
}

template <typename Rng, bool Parallel>
void Chain::update_m_step_sample(int ii, bool move_kappa, Rng &rng,
                                 std::vector<Observation> &obs_row,
                                 TransmissionProcess &tp, EgfMarginal &egf,
                                 std::vector<int> &founder_buf,
                                 long long &tx_counter)
{
    if (params.marginalize_latents)
    {
        return;
    }
    if (move_kappa and !obs_.has_evenness())
    {
        return;
    }

    const int delta = (rng.sample_unif() < 0.5f) ? -1 : 1;
    int prop_m = m[ii];
    int prop_b = params.co_transmission ? b[ii] : 0;
    if (params.co_transmission)
    {
        if (rng.sample_unif() < 0.5f)
        {
            prop_b += delta;
        }
        else
        {
            prop_m += delta;
        }
    }
    else
    {
        prop_m += delta;
    }

    const bool valid_b =
        !params.co_transmission or
        (prop_b >= 0 and prop_m > 0 and prop_b <= max_b(prop_m));
    if (!(prop_m > 0 and prop_m <= params.max_coi and valid_b and
          prop_m >= carried_count(ii)))
    {
        return;
    }

    const int prev_bound = sample_law(ii).max_lineages();
    const int prop_bound = params.co_transmission ? prop_m + prop_b : prop_m;
    if (std::abs(prop_bound - prev_bound) != 1)
    {
        return;
    }
    const int lo = std::min(prev_bound, prop_bound);
    const int hi = lo + 1;
    const bool shrinking = (prop_bound < prev_bound);

    double adj_ratio = 0.0;
    float prev_kappa = 1.0f;
    if (move_kappa)
    {
        WithinHostEvenness &ev = obs_.evenness();
        prev_kappa = ev.kappa[ii];
        // Antisymmetric drift in log(kappa) scaled like 1/lo (~ d log(m)):
        // shrinking m shifts log(kappa) up, growing m shifts log(kappa) down
        // by the exact mirror distribution.
        const float step_scale =
            std::clamp(1.0f / static_cast<float>(lo), 0.12f, 0.60f);
        const float drift = shrinking ? step_scale : -step_scale;
        const float log_step =
            rng.sample_normal(drift, std::max(0.18f, step_scale));
        const float prop_kappa = std::exp(std::log(prev_kappa) + log_step);
        if (!(prop_kappa > 1e-6f and prop_kappa < 1e6f))
        {
            return;
        }
        // Prior is a density over kappa; Jacobian for proposing in log(kappa).
        adj_ratio += static_cast<double>(std::log(prop_kappa)) -
                     static_cast<double>(std::log(prev_kappa));
        ev.kappa[ii] = prop_kappa;
    }

    // Prior odds for a locus hitting |latent| == hi vs lo at bound == hi.
    // Must depend only on quantities invariant between forward and reverse
    // moves (never on current latent genotypes or on b when b changes).
    double prior_odds = 1.0 / static_cast<double>(lo);
    if (!params.co_transmission)
    {
        if (!params.allow_relatedness)
        {
            prior_odds = 99.0 / static_cast<double>(lo);
        }
        else
        {
            const double q_draw =
                std::clamp(1.0 - static_cast<double>(r[ii]), 0.01, 0.99);
            prior_odds = q_draw / (static_cast<double>(lo) * (1.0 - q_draw));
        }
    }

    const int prev_m = m[ii];
    const int prev_b = b[ii];
    m[ii] = prop_m;
    if (params.co_transmission)
    {
        b[ii] = prop_b;
    }

    LocalDelta prior_d;
    LocalDelta llik_d;
    LocalDelta tx_d;
    LocalDelta obs_d;

    if constexpr (!Parallel)
    {
        if (params.co_transmission)
        {
            calculate_relatedness_likelihood(ii);
        }
        calculate_coi_likelihood(ii);
        calculate_clone_slot_prior(ii);
        if (move_kappa)
        {
            calculate_kappa_likelihood(ii);
            compute_obs_terms(ii);
        }
    }
    else
    {
        if (params.co_transmission)
        {
            const float new_rel = static_cast<float>(
                log_b_prior(m[ii], b[ii], omega[omega_group(ii)]));
            prior_d.add_term(relatedness_prior_old[ii], new_rel);
            relatedness_prior_new[ii] = new_rel;
        }
        const float new_coi =
            sampler.dztpois(m[ii], coi_prior_logs_[coi_group(ii)]);
        prior_d.add_term(coi_prior_old[ii], new_coi);
        coi_prior_new[ii] = new_coi;
        if (params.clone_sharing)
        {
            const float new_slot = static_cast<float>(
                clone_slot_log_prior(m[ii], carried_count(ii)));
            prior_d.add_term(clone_slot_prior_old[ii], new_slot);
            clone_slot_prior_new[ii] = new_slot;
        }
        if (move_kappa)
        {
            const float new_kp = obs_.evenness().log_prior(ii);
            prior_d.add_term(kappa_prior_old[ii], new_kp);
            kappa_prior_new[ii] = new_kp;
            obs_.compute(ii, error_state(ii), genotyping_data, obs_row);
        }
    }

    constexpr double unrep_rem_weight = 1000.0;
    constexpr double rep_add_boost = 1000.0;
    const double p_int =
        (move_kappa and lo >= 2)
            ? std::clamp(1.5 / static_cast<double>(hi), 0.08, 0.30)
            : 0.0;
    const std::size_t num_loci = genotyping_data.num_loci;
    const std::size_t row_base = static_cast<std::size_t>(ii) * num_loci;
    const SampleObservation &obs_live = obs_.live(ii);
    const ObservationSampleCache &obs_cache = obs_live.cache;

    for (std::size_t jj = 0; jj < num_loci; ++jj)
    {
        if (genotyping_data.is_missing(jj, ii))
        {
            continue;
        }
        const int locus = static_cast<int>(jj);
        const std::size_t idx = row_base + jj;
        auto &lat = latent_genotypes_new[jj][ii];
        const int s = static_cast<int>(lat.size());
        const int num_alleles = genotyping_data.num_alleles[jj];
        bool changed = false;

        if (num_alleles > 1 and (p_int > 0.0 or (s >= lo and num_alleles > lo)))
        {
            const auto &obs_calls = genotyping_data.observed_alleles[jj][ii];
            const auto &freqs = frequency_table(ii, locus);

            double alpha_top = 0.0;
            if (num_alleles > lo)
            {
                alpha_top = 0.95;
                if (observed_count_[idx] <= lo)
                {
                    const double collision_factor =
                        static_cast<double>(num_alleles - lo) /
                        static_cast<double>(num_alleles);
                    if (!move_kappa)
                    {
                        const ObservationErrorTerms &terms =
                            obs_live.terms[locus];
                        double log_delta_hi =
                            static_cast<double>(terms.log_false_negative);
                        if (terms.by_size >= 0)
                        {
                            const int slot = std::min(hi, terms.max_size) - 1;
                            log_delta_hi = static_cast<double>(
                                obs_cache.values[terms.by_size + slot * 2 + 1]);
                        }
                        const double delta_hi =
                            std::clamp(std::exp(log_delta_hi), 1e-4, 0.999);
                        const double obs_factor =
                            (lo == 1) ? (delta_hi * (1.0 - delta_hi))
                                      : delta_hi;
                        const double odds =
                            prior_odds * obs_factor * collision_factor;
                        alpha_top = std::clamp(odds / (1.0 + odds), 0.005, 0.95);
                    }
                    else
                    {
                        // Symmetric wrt (prev_kappa, prop_kappa): independent
                        // of kappa so forward and reverse alpha_top match
                        // identically.
                        const double odds =
                            prior_odds * 0.35 * collision_factor;
                        alpha_top = std::clamp(odds / (1.0 + odds), 0.02, 0.85);
                    }
                }
            }

            // Forward drop probability from size sz in [1, hi] (shrinking) and
            // reverse add probability from size sz in [1, lo] (growing).
            auto p_drop_fn = [&](int sz) -> double {
                if (sz <= 1) return 0.0;
                if (sz == hi) return 1.0;
                return p_int;
            };
            auto p_add_fn = [&](int sz) -> double {
                if (sz >= num_alleles) return 0.0;
                if (sz == lo) return alpha_top;
                return p_int;
            };

            if (shrinking)
            {
                const double pd = p_drop_fn(s);
                const bool do_drop =
                    (pd >= 1.0) or
                    (pd > 0.0 and static_cast<double>(rng.sample_unif()) < pd);
                if (!do_drop)
                {
                    const double pa_rev = p_add_fn(s);
                    adj_ratio += std::log1p(-pa_rev) - std::log1p(-pd);
                }
                else
                {
                    double sum_w_rem = 0.0;
                    for (int k = 0; k < s; ++k)
                    {
                        sum_w_rem +=
                            (obs_calls[lat[k]] == 1) ? 1.0 : unrep_rem_weight;
                    }
                    const double target =
                        static_cast<double>(rng.sample_unif()) * sum_w_rem;
                    int drop_pos = s - 1;
                    double w_rem_chosen =
                        (obs_calls[lat[drop_pos]] == 1) ? 1.0
                                                        : unrep_rem_weight;
                    double acc = 0.0;
                    for (int k = 0; k < s; ++k)
                    {
                        const double wk =
                            (obs_calls[lat[k]] == 1) ? 1.0 : unrep_rem_weight;
                        acc += wk;
                        if (acc >= target)
                        {
                            drop_pos = k;
                            w_rem_chosen = wk;
                            break;
                        }
                    }
                    const int a_drop = lat[drop_pos];
                    const double q_rem = w_rem_chosen / sum_w_rem;
                    lat.erase(lat.begin() + drop_pos);
                    changed = true;

                    double sum_w_add = 0.0;
                    double w_drop = 0.0;
                    int ai = 0;
                    const int a_len = static_cast<int>(lat.size());
                    for (int a = 0; a < num_alleles; ++a)
                    {
                        if (ai < a_len and lat[ai] == a)
                        {
                            ++ai;
                            continue;
                        }
                        const double wa =
                            std::max(1e-6, static_cast<double>(freqs[a])) *
                            (obs_calls[a] == 1 ? rep_add_boost : 1.0);
                        sum_w_add += wa;
                        if (a == a_drop)
                        {
                            w_drop = wa;
                        }
                    }
                    const double q_add = w_drop / sum_w_add;
                    const double pa_rev = p_add_fn(s - 1);
                    adj_ratio += std::log(pa_rev) + std::log(q_add) -
                                 std::log(pd) - std::log(q_rem);
                }
            }
            else
            {
                const double pa = p_add_fn(s);
                const bool do_add =
                    (pa > 0.0 and static_cast<double>(rng.sample_unif()) < pa);
                if (!do_add)
                {
                    const double pd_rev = p_drop_fn(s);
                    adj_ratio += std::log1p(-pd_rev) - std::log1p(-pa);
                }
                else
                {
                    double sum_w_add = 0.0;
                    int ai = 0;
                    int last_cand = -1;
                    double last_w = 0.0;
                    for (int a = 0; a < num_alleles; ++a)
                    {
                        if (ai < s and lat[ai] == a)
                        {
                            ++ai;
                            continue;
                        }
                        const double wa =
                            std::max(1e-6, static_cast<double>(freqs[a])) *
                            (obs_calls[a] == 1 ? rep_add_boost : 1.0);
                        sum_w_add += wa;
                        last_cand = a;
                        last_w = wa;
                    }
                    const double target =
                        static_cast<double>(rng.sample_unif()) * sum_w_add;
                    int a_add = last_cand;
                    double w_add_chosen = last_w;
                    double acc = 0.0;
                    ai = 0;
                    for (int a = 0; a < num_alleles; ++a)
                    {
                        if (ai < s and lat[ai] == a)
                        {
                            ++ai;
                            continue;
                        }
                        const double wa =
                            std::max(1e-6, static_cast<double>(freqs[a])) *
                            (obs_calls[a] == 1 ? rep_add_boost : 1.0);
                        acc += wa;
                        if (acc >= target)
                        {
                            a_add = a;
                            w_add_chosen = wa;
                            break;
                        }
                    }
                    const double q_add = w_add_chosen / sum_w_add;
                    lat.insert(std::lower_bound(lat.begin(), lat.end(), a_add),
                               a_add);
                    changed = true;

                    double sum_w_rem = 0.0;
                    const double w_rem_chosen =
                        (obs_calls[a_add] == 1) ? 1.0 : unrep_rem_weight;
                    for (const int a : lat)
                    {
                        sum_w_rem +=
                            (obs_calls[a] == 1) ? 1.0 : unrep_rem_weight;
                    }
                    const double q_rem = w_rem_chosen / sum_w_rem;
                    const double pd_rev = p_drop_fn(s + 1);
                    adj_ratio += std::log(pd_rev) + std::log(q_rem) -
                                 std::log(pa) - std::log(q_add);
                }
            }
        }

        const float new_tx = sample_transmission_with(
            ii, locus, frequency_table(ii, locus), tp, egf, founder_buf,
            tx_counter, &log_frequency_table(ii, locus));
        const float new_obs = (changed or move_kappa)
                                  ? obs_log_likelihood(ii, locus, lat)
                                  : genotyping_obs_part_new[idx];
        if constexpr (!Parallel)
        {
            set_genotype_term(idx, new_tx, new_obs);
        }
        else
        {
            write_genotype_term_local(idx, new_tx, new_obs);
            if (temper_obs_only_)
            {
                tx_d.add_term(genotyping_tx_part_old[idx], new_tx);
                obs_d.add_term(genotyping_obs_part_old[idx], new_obs);
            }
            else
            {
                llik_d.add_term(genotyping_llik_old[idx], new_tx + new_obs);
            }
        }
    }

    double log_ratio = 0.0;
    double new_llik = 0.0;
    double new_prior = 0.0;
    if constexpr (!Parallel)
    {
        new_llik = calc_new_likelihood();
        new_prior = calc_new_prior();
        const double new_post = tempered_llik(new_llik) + new_prior;
        log_ratio = new_post - get_posterior() + adj_ratio;
    }
    else
    {
        const double d_llik =
            temper_obs_only_
                ? combine_local_deltas(
                      tx_d.delta(1.0),
                      obs_d.delta(temp == 0.0f ? 0.0
                                               : static_cast<double>(temp)))
                : llik_d.delta(static_cast<double>(sample_temp(ii)));
        log_ratio = combine_local_deltas(d_llik, prior_d.delta(1.0)) + adj_ratio;
    }

    if (!mh_reject_rng(rng, log_ratio))
    {
        if (move_kappa)
        {
            obs_.save(ii);
        }
        if constexpr (!Parallel)
        {
            accept_llik(new_llik);
            prior = new_prior;
            save_coi_likelihood(ii);
            save_clone_slot_prior(ii);
            if (move_kappa)
            {
                save_kappa_likelihood(ii);
            }
            if (params.co_transmission)
            {
                save_relatedness_likelihood(ii);
                r[ii] = implied_relatedness(ii);
            }
            for (std::size_t jj = 0; jj < num_loci; ++jj)
            {
                save_genotype_likelihood(ii, static_cast<int>(jj));
                latent_genotypes_old[jj][ii] = latent_genotypes_new[jj][ii];
            }
        }
        else
        {
            coi_prior_old[ii] = coi_prior_new[ii];
            if (params.clone_sharing)
            {
                clone_slot_prior_old[ii] = clone_slot_prior_new[ii];
            }
            if (move_kappa)
            {
                kappa_prior_old[ii] = kappa_prior_new[ii];
            }
            if (params.co_transmission)
            {
                relatedness_prior_old[ii] = relatedness_prior_new[ii];
                r[ii] = implied_relatedness(ii);
            }
            for (std::size_t jj = 0; jj < num_loci; ++jj)
            {
                save_genotype_term_local(row_base + jj);
                latent_genotypes_old[jj][ii] = latent_genotypes_new[jj][ii];
            }
        }
    }
    else
    {
        m[ii] = prev_m;
        if (move_kappa)
        {
            obs_.evenness().kappa[ii] = prev_kappa;
            obs_.restore(ii);
        }
        if constexpr (!Parallel)
        {
            restore_coi_likelihood(ii);
            restore_clone_slot_prior(ii);
            if (move_kappa)
            {
                restore_kappa_likelihood(ii);
            }
            if (params.co_transmission)
            {
                b[ii] = prev_b;
                restore_relatedness_likelihood(ii);
            }
            for (std::size_t jj = 0; jj < num_loci; ++jj)
            {
                restore_genotype_likelihood(ii, static_cast<int>(jj));
                latent_genotypes_new[jj][ii] = latent_genotypes_old[jj][ii];
            }
        }
        else
        {
            coi_prior_new[ii] = coi_prior_old[ii];
            if (params.clone_sharing)
            {
                clone_slot_prior_new[ii] = clone_slot_prior_old[ii];
            }
            if (move_kappa)
            {
                kappa_prior_new[ii] = kappa_prior_old[ii];
            }
            if (params.co_transmission)
            {
                b[ii] = prev_b;
                relatedness_prior_new[ii] = relatedness_prior_old[ii];
            }
            for (std::size_t jj = 0; jj < num_loci; ++jj)
            {
                restore_genotype_term_local(row_base + jj);
                latent_genotypes_new[jj][ii] = latent_genotypes_old[jj][ii];
            }
        }
    }
}

namespace
{
// Build per-allele inclusion probabilities for the frequency-aware independence
// latent proposal at one locus: reported alleles follow the observation model's
// read-aware weight, while unreported alleles combine the allele's draw
// probability 1 - (1 - p_a)^e_eff with the dropout rate delta at the locus.
void build_freq_latent_probs(std::vector<int> const &obs_calls,
                             Observation const &obs,
                             SampleErrorState const &state,
                             std::vector<float> const &freqs,
                             double e_eff, double delta, double eps_pos_rate,
                             double floor_fraction, std::vector<double> &p_inc)
{
    const std::size_t n = obs_calls.size();
    p_inc.resize(n);
    const double one_minus_ep = std::clamp(1.0 - eps_pos_rate, 1e-6, 1.0);
    const double rho = std::max(floor_fraction, 0.5 * eps_pos_rate);
    for (std::size_t a = 0; a < n; ++a)
    {
        if (obs_calls[a] == 1)
        {
            const double f = (obs.depth > 0.0f and obs.reads != nullptr)
                                 ? static_cast<double>((*obs.reads)[a]) /
                                       static_cast<double>(obs.depth)
                                 : 0.5;
            const double p_rep = (f + rho > 0.0) ? (f / (f + rho)) : 0.99;
            p_inc[a] = std::clamp(p_rep, 1e-5, 1.0 - 1e-5);
        }
        else
        {
            const double pa =
                std::clamp(static_cast<double>(freqs[a]), 1e-9, 1.0 - 1e-9);
            const double p_draw = -std::expm1(e_eff * std::log1p(-pa));
            const double num = p_draw * delta;
            const double den = num + (1.0 - p_draw) * one_minus_ep;
            const double p_u = (den > 0.0) ? (num / den) : 1e-5;
            p_inc[a] = std::clamp(p_u, 1e-5, 1.0 - 1e-5);
        }
    }
}

bool build_freq_latent_dp(std::vector<double> const &p_inc,
                          std::vector<int> const &founders, int bound,
                          std::vector<int> &free_alleles,
                          std::vector<double> &dp, int &lo_free, int &hi_free,
                          double &log_z)
{
    const int n = static_cast<int>(p_inc.size());
    const int n_found = static_cast<int>(founders.size());
    free_alleles.clear();
    free_alleles.reserve(n);
    int fi = 0;
    for (int a = 0; a < n; ++a)
    {
        if (fi < n_found and founders[fi] == a)
        {
            ++fi;
            continue;
        }
        free_alleles.push_back(a);
    }
    const int f_cnt = static_cast<int>(free_alleles.size());
    lo_free = std::max(0, 1 - n_found);
    hi_free = std::min(f_cnt, bound - n_found);
    if (hi_free < lo_free)
    {
        log_z = -std::numeric_limits<double>::infinity();
        return false;
    }

    const int width = hi_free + 1;
    dp.assign(static_cast<std::size_t>(f_cnt + 1) * width, 0.0);
    for (int c = lo_free; c <= hi_free; ++c)
    {
        dp[static_cast<std::size_t>(f_cnt) * width + c] = 1.0;
    }

    double log_scale = 0.0;
    for (int j = f_cnt - 1; j >= 0; --j)
    {
        const double pj = p_inc[free_alleles[j]];
        const double qj = 1.0 - pj;
        const double *next_row = &dp[static_cast<std::size_t>(j + 1) * width];
        double *row = &dp[static_cast<std::size_t>(j) * width];
        double row_max = 0.0;
        for (int c = 0; c < hi_free; ++c)
        {
            const double v = qj * next_row[c] + pj * next_row[c + 1];
            row[c] = v;
            if (v > row_max) row_max = v;
        }
        row[hi_free] = qj * next_row[hi_free];
        if (row[hi_free] > row_max) row_max = row[hi_free];
        if (row_max > 0.0 and row_max < 1e-100)
        {
            const double inv = 1.0 / row_max;
            for (int c = 0; c <= hi_free; ++c)
            {
                row[c] *= inv;
            }
            log_scale += std::log(row_max);
        }
    }
    if (!(dp[0] > 0.0))
    {
        log_z = -std::numeric_limits<double>::infinity();
        return false;
    }
    log_z = std::log(dp[0]) + log_scale;
    return std::isfinite(log_z);
}

double freq_latent_log_density(std::vector<double> const &p_inc,
                               std::vector<int> const &founders, int bound,
                               std::vector<int> const &latent,
                               std::vector<int> &free_alleles,
                               std::vector<double> &dp)
{
    const int n_lat = static_cast<int>(latent.size());
    if (n_lat < 1 or n_lat > bound)
    {
        return -std::numeric_limits<double>::infinity();
    }
    int lo_free = 0;
    int hi_free = 0;
    double log_z = 0.0;
    if (!build_freq_latent_dp(p_inc, founders, bound, free_alleles, dp, lo_free,
                              hi_free, log_z))
    {
        return -std::numeric_limits<double>::infinity();
    }
    double log_num = 0.0;
    int chosen = 0;
    int li = 0;
    const int f_cnt = static_cast<int>(free_alleles.size());
    for (int j = 0; j < f_cnt; ++j)
    {
        const int a = free_alleles[j];
        while (li < n_lat and latent[li] < a)
        {
            ++li;
        }
        if (li < n_lat and latent[li] == a)
        {
            log_num += std::log(p_inc[a]);
            ++chosen;
            ++li;
        }
        else
        {
            log_num += std::log1p(-p_inc[a]);
        }
    }
    if (chosen < lo_free or chosen > hi_free or
        chosen + static_cast<int>(founders.size()) != n_lat)
    {
        return -std::numeric_limits<double>::infinity();
    }
    return log_num - log_z;
}

template <typename Rng>
double freq_latent_sample(Rng &rng, std::vector<double> const &p_inc,
                          std::vector<int> const &founders, int bound,
                          std::vector<int> &out_latent,
                          std::vector<int> &free_alleles,
                          std::vector<double> &dp)
{
    int lo_free = 0;
    int hi_free = 0;
    double log_z = 0.0;
    if (!build_freq_latent_dp(p_inc, founders, bound, free_alleles, dp, lo_free,
                              hi_free, log_z))
    {
        return -std::numeric_limits<double>::infinity();
    }
    out_latent.clear();
    out_latent.reserve(static_cast<std::size_t>(bound));
    const int width = hi_free + 1;
    const int f_cnt = static_cast<int>(free_alleles.size());
    int c = 0;
    double log_num = 0.0;
    for (int j = 0; j < f_cnt; ++j)
    {
        const int a = free_alleles[j];
        const double pj = p_inc[a];
        const double *next_row = &dp[static_cast<std::size_t>(j + 1) * width];
        const double w1 = (c < hi_free) ? pj * next_row[c + 1] : 0.0;
        const double w0 = (1.0 - pj) * next_row[c];
        const double denom = w1 + w0;
        const double prob = (denom > 0.0) ? (w1 / denom) : 0.0;
        if (static_cast<double>(rng.sample_unif()) < prob)
        {
            out_latent.push_back(a);
            log_num += std::log(pj);
            ++c;
        }
        else
        {
            log_num += std::log1p(-pj);
        }
    }
    for (const int fa : founders)
    {
        out_latent.push_back(fa);
    }
    std::sort(out_latent.begin(), out_latent.end());
    return log_num - log_z;
}
}  // namespace

template <typename Rng, bool Parallel>
void Chain::update_m_reset_sample(int ii, Rng &rng,
                                  std::vector<Observation> &obs_row,
                                  TransmissionProcess &tp, EgfMarginal &egf,
                                  std::vector<int> &founder_buf,
                                  long long &tx_counter,
                                  Sampler::BetaLogTerms const &r_terms)
{
    if (params.marginalize_latents or !obs_.has_evenness())
    {
        return;
    }
    if (rng.sample_unif() >= 0.25f)
    {
        return;
    }

    const int min_m = std::max(1, carried_count(ii));
    const int max_m = params.max_coi;
    if (min_m > max_m)
    {
        return;
    }

    WithinHostEvenness &ev = obs_.evenness();
    const float prev_kappa = ev.kappa[ii];
    if (!(prev_kappa > 1e-6f and prev_kappa < 1e6f))
    {
        return;
    }

    const int prev_m = m[ii];
    const int prev_b = params.co_transmission ? b[ii] : 0;
    const float prev_r = r[ii];

    const int m_obs =
        std::clamp(genotyping_data.observed_coi[ii], min_m, max_m);
    const int k_span = max_m - min_m + 1;
    const int prop_m = (rng.sample_unif() < 0.5f)
                           ? m_obs
                           : rng.sample_random_int(min_m, max_m);
    const int prop_b =
        params.co_transmission ? rng.sample_random_int(0, max_b(prop_m)) : 0;
    const bool move_r = params.allow_relatedness and !params.co_transmission;
    const float prop_r =
        move_r
            ? rng.sample_beta(params.r_alpha, params.r_beta, min_sampled,
                              1.0f - std::numeric_limits<float>::epsilon())
            : prev_r;
    const float prop_kappa = std::exp(rng.sample_normal(ev.mu, ev.sigma));
    if (!(prop_kappa > 1e-6f and prop_kappa < 1e6f))
    {
        return;
    }

    auto log_q_m = [&](int mv) -> double {
        return std::log((mv == m_obs ? 0.5 : 0.0) +
                        0.5 / static_cast<double>(k_span));
    };
    double adj_ratio = log_q_m(prev_m) - log_q_m(prop_m);
    if (params.co_transmission)
    {
        adj_ratio += std::log(static_cast<double>(max_b(prop_m) + 1)) -
                     std::log(static_cast<double>(max_b(prev_m) + 1));
    }

    auto eff_draws_now = [&]() -> double {
        const LineageLaw law = sample_law(ii);
        const int base = std::max(1, law.base);
        const int hi = std::max(base, law.max_lineages());
        const double rel = params.co_transmission
                               ? static_cast<double>(implied_relatedness(ii))
                               : (params.allow_relatedness
                                      ? static_cast<double>(r[ii])
                                      : 0.0);
        return std::max(1.0, static_cast<double>(base) +
                                 static_cast<double>(hi - base) * (1.0 - rel));
    };

    auto locus_delta = [&](SampleObservation const &sobs, int locus,
                           double e_eff) -> double {
        const ObservationErrorTerms &terms = sobs.terms[locus];
        double log_fn = static_cast<double>(terms.log_false_negative);
        if (terms.by_size >= 0 and terms.max_size > 0)
        {
            const int s_ref = std::clamp(
                static_cast<int>(std::lround(e_eff)), 1, terms.max_size);
            log_fn = static_cast<double>(
                sobs.cache.values[terms.by_size + (s_ref - 1) * 2 + 1]);
        }
        return std::clamp(std::exp(log_fn), 1e-4, 0.999);
    };

    const std::size_t num_loci = genotyping_data.num_loci;
    const std::size_t row_base = static_cast<std::size_t>(ii) * num_loci;
    const int prev_bound = sample_law(ii).max_lineages();
    const SampleErrorState prev_state = error_state(ii);
    const double prev_e_eff = eff_draws_now();
    std::vector<double> p_inc;
    std::vector<int> free_alleles;
    std::vector<double> dp_buf;

    double log_q_lat_rev = 0.0;
    {
        const SampleObservation &prev_sobs = obs_.live(ii);
        for (std::size_t jj = 0; jj < num_loci; ++jj)
        {
            if (genotyping_data.is_missing(jj, ii))
            {
                continue;
            }
            const int locus = static_cast<int>(jj);
            founders_at_into(ii, locus, founder_buf);
            const Observation obs = observation_at(jj, ii);
            const double ep_rate = std::clamp(
                static_cast<double>(prev_state.eps_pos) *
                    static_cast<double>(params.max_eps_pos) /
                    std::max(1, genotyping_data.num_alleles[jj]),
                0.0, 0.99);
            const double delta = locus_delta(prev_sobs, locus, prev_e_eff);
            build_freq_latent_probs(genotyping_data.observed_alleles[jj][ii],
                                    obs, prev_state,
                                    frequency_table(ii, locus), prev_e_eff,
                                    delta, ep_rate,
                                    static_cast<double>(params.floor_fraction),
                                    p_inc);
            if (!founder_buf.empty())
            {
                const double p_found =
                    1.0 - std::clamp(static_cast<double>(founder_mismatch_rate),
                                     1e-4, 0.5);
                for (const int fa : founder_buf)
                {
                    if (fa >= 0 and fa < static_cast<int>(p_inc.size()))
                    {
                        p_inc[fa] = std::max(p_inc[fa], p_found);
                    }
                }
            }
            static const std::vector<int> no_mandatory{};
            log_q_lat_rev += freq_latent_log_density(
                p_inc, no_mandatory, prev_bound, latent_genotypes_old[jj][ii],
                free_alleles, dp_buf);
        }
    }
    if (!std::isfinite(log_q_lat_rev))
    {
        return;
    }

    const float prev_kappa_prior = kappa_prior_old[ii];
    const float prev_r_prior = relatedness_prior_old[ii];

    m[ii] = prop_m;
    if (params.co_transmission)
    {
        b[ii] = prop_b;
    }
    if (move_r)
    {
        r[ii] = prop_r;
    }
    ev.kappa[ii] = prop_kappa;

    LocalDelta prior_d;
    LocalDelta llik_d;
    LocalDelta tx_d;
    LocalDelta obs_d;

    float new_kappa_prior = prev_kappa_prior;
    float new_r_prior = prev_r_prior;

    if constexpr (!Parallel)
    {
        if (params.co_transmission or move_r)
        {
            calculate_relatedness_likelihood(ii);
            new_r_prior = relatedness_prior_new[ii];
        }
        calculate_coi_likelihood(ii);
        calculate_clone_slot_prior(ii);
        calculate_kappa_likelihood(ii);
        new_kappa_prior = kappa_prior_new[ii];
        compute_obs_terms(ii);
    }
    else
    {
        if (params.co_transmission)
        {
            new_r_prior = static_cast<float>(
                log_b_prior(m[ii], b[ii], omega[omega_group(ii)]));
            prior_d.add_term(relatedness_prior_old[ii], new_r_prior);
            relatedness_prior_new[ii] = new_r_prior;
        }
        else if (move_r)
        {
            new_r_prior = Sampler::log_dbeta_safe(r[ii], r_terms);
            prior_d.add_term(relatedness_prior_old[ii], new_r_prior);
            relatedness_prior_new[ii] = new_r_prior;
        }
        const float new_coi =
            sampler.dztpois(m[ii], coi_prior_logs_[coi_group(ii)]);
        prior_d.add_term(coi_prior_old[ii], new_coi);
        coi_prior_new[ii] = new_coi;
        if (params.clone_sharing)
        {
            const float new_slot = static_cast<float>(
                clone_slot_log_prior(m[ii], carried_count(ii)));
            prior_d.add_term(clone_slot_prior_old[ii], new_slot);
            clone_slot_prior_new[ii] = new_slot;
        }
        new_kappa_prior = ev.log_prior(ii);
        prior_d.add_term(kappa_prior_old[ii], new_kappa_prior);
        kappa_prior_new[ii] = new_kappa_prior;
        obs_.compute(ii, error_state(ii), genotyping_data, obs_row);
    }

    // Both kappa' and (when active) r' are drawn from their exact priors, so
    // the prior ratio and proposal ratio cancel identically.
    adj_ratio += static_cast<double>(prev_kappa_prior) -
                 static_cast<double>(new_kappa_prior);
    if (move_r)
    {
        adj_ratio += static_cast<double>(prev_r_prior) -
                     static_cast<double>(new_r_prior);
    }

    const int prop_bound = sample_law(ii).max_lineages();
    const SampleErrorState prop_state = error_state(ii);
    const double prop_e_eff = eff_draws_now();
    const SampleObservation &prop_sobs = obs_.live(ii);
    double log_q_lat_fwd = 0.0;
    for (std::size_t jj = 0; jj < num_loci; ++jj)
    {
        if (genotyping_data.is_missing(jj, ii))
        {
            continue;
        }
        const int locus = static_cast<int>(jj);
        const std::size_t idx = row_base + jj;
        auto &lat = latent_genotypes_new[jj][ii];
        founders_at_into(ii, locus, founder_buf);
        const Observation obs = observation_at(jj, ii);
        const double ep_rate = std::clamp(
            static_cast<double>(prop_state.eps_pos) *
                static_cast<double>(params.max_eps_pos) /
                std::max(1, genotyping_data.num_alleles[jj]),
            0.0, 0.99);
        const double delta = locus_delta(prop_sobs, locus, prop_e_eff);
        build_freq_latent_probs(genotyping_data.observed_alleles[jj][ii], obs,
                                prop_state, frequency_table(ii, locus),
                                prop_e_eff, delta, ep_rate,
                                static_cast<double>(params.floor_fraction),
                                p_inc);
        if (!founder_buf.empty())
        {
            const double p_found =
                1.0 - std::clamp(static_cast<double>(founder_mismatch_rate),
                                 1e-4, 0.5);
            for (const int fa : founder_buf)
            {
                if (fa >= 0 and fa < static_cast<int>(p_inc.size()))
                {
                    p_inc[fa] = std::max(p_inc[fa], p_found);
                }
            }
        }
        static const std::vector<int> no_mandatory{};
        log_q_lat_fwd += freq_latent_sample(rng, p_inc, no_mandatory,
                                            prop_bound, lat, free_alleles,
                                            dp_buf);
        const float new_tx = sample_transmission_with(
            ii, locus, frequency_table(ii, locus), tp, egf, founder_buf,
            tx_counter, &log_frequency_table(ii, locus));
        const float new_obs = obs_log_likelihood(ii, locus, lat);
        if constexpr (!Parallel)
        {
            set_genotype_term(idx, new_tx, new_obs);
        }
        else
        {
            write_genotype_term_local(idx, new_tx, new_obs);
            if (temper_obs_only_)
            {
                tx_d.add_term(genotyping_tx_part_old[idx], new_tx);
                obs_d.add_term(genotyping_obs_part_old[idx], new_obs);
            }
            else
            {
                llik_d.add_term(genotyping_llik_old[idx], new_tx + new_obs);
            }
        }
    }

    adj_ratio += log_q_lat_rev - log_q_lat_fwd;

    double log_ratio = -std::numeric_limits<double>::infinity();
    double new_llik = 0.0;
    double new_prior = 0.0;
    if (std::isfinite(adj_ratio))
    {
        if constexpr (!Parallel)
        {
            new_llik = calc_new_likelihood();
            new_prior = calc_new_prior();
            const double new_post = tempered_llik(new_llik) + new_prior;
            log_ratio = new_post - get_posterior() + adj_ratio;
        }
        else
        {
            const double d_llik =
                temper_obs_only_
                    ? combine_local_deltas(
                          tx_d.delta(1.0),
                          obs_d.delta(temp == 0.0f
                                          ? 0.0
                                          : static_cast<double>(temp)))
                    : llik_d.delta(static_cast<double>(sample_temp(ii)));
            log_ratio =
                combine_local_deltas(d_llik, prior_d.delta(1.0)) + adj_ratio;
        }
    }

    if (!mh_reject_rng(rng, log_ratio))
    {
        obs_.save(ii);
        if constexpr (!Parallel)
        {
            accept_llik(new_llik);
            prior = new_prior;
            save_coi_likelihood(ii);
            save_clone_slot_prior(ii);
            save_kappa_likelihood(ii);
            if (params.co_transmission)
            {
                save_relatedness_likelihood(ii);
                r[ii] = implied_relatedness(ii);
            }
            else if (move_r)
            {
                save_relatedness_likelihood(ii);
            }
            for (std::size_t jj = 0; jj < num_loci; ++jj)
            {
                save_genotype_likelihood(ii, static_cast<int>(jj));
                latent_genotypes_old[jj][ii] = latent_genotypes_new[jj][ii];
            }
        }
        else
        {
            coi_prior_old[ii] = coi_prior_new[ii];
            if (params.clone_sharing)
            {
                clone_slot_prior_old[ii] = clone_slot_prior_new[ii];
            }
            kappa_prior_old[ii] = kappa_prior_new[ii];
            if (params.co_transmission)
            {
                relatedness_prior_old[ii] = relatedness_prior_new[ii];
                r[ii] = implied_relatedness(ii);
            }
            else if (move_r)
            {
                relatedness_prior_old[ii] = relatedness_prior_new[ii];
            }
            for (std::size_t jj = 0; jj < num_loci; ++jj)
            {
                save_genotype_term_local(row_base + jj);
                latent_genotypes_old[jj][ii] = latent_genotypes_new[jj][ii];
            }
        }
    }
    else
    {
        m[ii] = prev_m;
        if (params.co_transmission)
        {
            b[ii] = prev_b;
        }
        if (move_r)
        {
            r[ii] = prev_r;
        }
        ev.kappa[ii] = prev_kappa;
        obs_.restore(ii);
        if constexpr (!Parallel)
        {
            restore_coi_likelihood(ii);
            restore_clone_slot_prior(ii);
            restore_kappa_likelihood(ii);
            if (params.co_transmission or move_r)
            {
                restore_relatedness_likelihood(ii);
            }
            for (std::size_t jj = 0; jj < num_loci; ++jj)
            {
                restore_genotype_likelihood(ii, static_cast<int>(jj));
                latent_genotypes_new[jj][ii] = latent_genotypes_old[jj][ii];
            }
        }
        else
        {
            coi_prior_new[ii] = coi_prior_old[ii];
            if (params.clone_sharing)
            {
                clone_slot_prior_new[ii] = clone_slot_prior_old[ii];
            }
            kappa_prior_new[ii] = kappa_prior_old[ii];
            if (params.co_transmission or move_r)
            {
                relatedness_prior_new[ii] = relatedness_prior_old[ii];
            }
            for (std::size_t jj = 0; jj < num_loci; ++jj)
            {
                restore_genotype_term_local(row_base + jj);
                latent_genotypes_new[jj][ii] = latent_genotypes_old[jj][ii];
            }
        }
    }
}

void Chain::update_m(int iteration)
{
    const auto &indices = samples_in_order();
    const Sampler::BetaLogTerms r_terms =
        sampler.beta_log_terms(params.r_alpha, params.r_beta);

    if (!use_parallel_kernels())
    {
        std::vector<Observation> unused_obs_row;
        for (const auto ii : indices)
        {
            update_m_sample<Sampler, false>(ii, sampler, transmission_,
                                            egf_marginal_, founder_scratch_,
                                            tx_evals_);
            if (!params.marginalize_latents and obs_.has_evenness())
            {
                update_m_step_sample<Sampler, false>(
                    ii, false, sampler, unused_obs_row, transmission_,
                    egf_marginal_, founder_scratch_, tx_evals_);
                update_m_step_sample<Sampler, false>(
                    ii, true, sampler, unused_obs_row, transmission_,
                    egf_marginal_, founder_scratch_, tx_evals_);
                update_m_reset_sample<Sampler, false>(
                    ii, sampler, unused_obs_row, transmission_, egf_marginal_,
                    founder_scratch_, tx_evals_, r_terms);
            }
        }
    }
    else
    {
        prepare_coi_prior_logs();
        ensure_worker_scratch();
        dispatch_parallel_for(
            indices.size(), [&](std::size_t idx, std::size_t tid) {
                const int ii = indices[idx];
                auto &ws = worker_scratch_.slots[tid];
                moire_parallel::DetRng rng(
                    chain_seed_, static_cast<std::uint64_t>(iteration),
                    moire_parallel::DetMoveTag::UpdateM,
                    static_cast<std::uint32_t>(ii));
                update_m_sample<moire_parallel::DetRng, true>(
                    ii, rng, ws.transmission, ws.egf_marginal,
                    ws.founder_scratch, ws.tx_evals);
                if (!params.marginalize_latents and obs_.has_evenness())
                {
                    update_m_step_sample<moire_parallel::DetRng, true>(
                        ii, false, rng, ws.obs_row, ws.transmission,
                        ws.egf_marginal, ws.founder_scratch, ws.tx_evals);
                    update_m_step_sample<moire_parallel::DetRng, true>(
                        ii, true, rng, ws.obs_row, ws.transmission,
                        ws.egf_marginal, ws.founder_scratch, ws.tx_evals);
                    update_m_reset_sample<moire_parallel::DetRng, true>(
                        ii, rng, ws.obs_row, ws.transmission, ws.egf_marginal,
                        ws.founder_scratch, ws.tx_evals, r_terms);
                }
            });
        flush_worker_tx_evals();
        resync_totals();
    }
}

/*
 * Effective-COI move.
 *
 * The transmission likelihood depends on (m, r) only through the number of
 * independent draws at a locus, d = 1 + Binom(m - 1, 1 - r), so pairs with
 * the same effective COI e = 1 + (m - 1)(1 - r) = E[d] fit alike and moves
 * in m or r alone crawl along that ridge. Here e is the coordinate. In
 * (m, e) the posterior is
 *
 *   P(m | lambda) Beta(r(e, m) | a, b) / (m - 1) prod_l L_l(m, r(e, m))^temp,
 *
 * r(e, m) = 1 - (e - 1) / (m - 1) and 1 / (m - 1) the Jacobian of r -> e at
 * fixed m. A logit random walk proposes e' on (1, max_coi); it is accepted
 * against that density summed over m, and m is then drawn from its exact
 * conditional given e', whose terms the sum has just produced. The pair is
 * one MH step on (e, m) whose proposal for m is its conditional, so the
 * ratio reduces to the marginals, and the (m, r) posterior is untouched.
 *
 * m = 1 makes e = 1 exactly: an atom of e's distribution, at which the
 * likelihood no longer involves r and r's conditional is its prior. A
 * continuous walk can neither reach nor leave it, and the earlier moves in
 * m alone had to cross at whatever r the sample carried, which froze
 * monoclonal samples on one side or the other. So a second step jumps
 * between the atom and the continuum: from m >= 2, propose m = 1 with r
 * drawn from its prior; from m = 1, propose e' with e' - 1 log-uniform on
 * (ecoi_jump_floor, max_coi - 1) and m' from its conditional given e'. The
 * prior draw of r cancels its prior, and the conditional draw of m' cancels
 * as above, leaving
 *
 *   P(1) L_1^temp g(e) / pi_marg(e)
 *
 * for entering the atom from e, and its inverse for leaving to e'. The
 * log-uniform g puts comparable mass at every scale of e - 1, so it needs no
 * tuning to the sharpness with which a sample's loci pin e near one.
 *
 * The latent genotypes stay fixed, so m is bounded below by the largest of
 * them; update_m refreshes them.
 *
 * Cost: at each locus the factors f_l(d) = P(all latent alleles drawn in d
 * draws) (sum p)^d depend on d alone and are shared by every m and by the
 * current and proposed e, so they are computed once per sample up to
 * max_coi; each e then costs the binomial weights, O(max_coi^2), and a
 * weights-by-factors product per locus.
 */
namespace
{
constexpr double ecoi_jump_floor = 1e-3;
const double log_two = std::log(2.0);
// The binomial weight left past a draw count, relative to the smallest
// locus sum so far, below which eff_coi_log_marginal stops summing: under
// the double rounding of the sums themselves, as the scaled factors are at
// most one.
constexpr double ecoi_tail_tolerance = 1e-17;
// eff_coi_log_marginal's products of per-locus sums are rescaled once they
// fall below this; a product and a factor both above it cannot underflow.
constexpr double ecoi_rescale_below = 1e-150;

// Binom(k | n, q) into out[k] for k = 0..n (with out at the law's base,
// the weight of d = base + k), by the ratio of successive terms from the
// larger end term, which is at least 2^-n, so that nothing underflows.
void binomial_weights(int n, double q, double *out)
{
    const double p = 1.0 - q;
    if (q <= 0.5)
    {
        double w = std::pow(p, n);
        const double odds = q / p;
        for (int k = 0; k <= n; ++k)
        {
            out[k] = w;
            w *= odds * (n - k) / (k + 1);
        }
    }
    else
    {
        double w = std::pow(q, n);
        const double odds = p / q;
        for (int k = n; k >= 0; --k)
        {
            out[k] = w;
            w *= odds * k / (n - k + 1);
        }
    }
}

double log_add(double a, double b)
{
    if (a == -std::numeric_limits<double>::infinity()) return b;
    if (b == -std::numeric_limits<double>::infinity()) return a;
    const double hi = std::max(a, b);
    return hi + std::log1p(std::exp(std::min(a, b) - hi));
}
}  // namespace

template <typename Rng, bool Parallel>
void Chain::update_eff_coi_sample(int i, int iteration, Rng &rng,
                                  EcoiScratch &es, TransmissionProcess &tp,
                                  EgfMarginal &egf,
                                  std::vector<int> &founder_buf,
                                  Sampler::BetaLogTerms const &r_prior,
                                  Sampler::ZtpoisLogs const &coi_logs)
{
    const int min_m =
        eff_coi_locus_factors_with(i, false, es, tp, egf, founder_buf);
    // The atom is m at the law's base: 1, or one per clone carried.
    // There every locus has exactly that many lineages, so e is the
    // base and r leaves the likelihood.
    const int base = lineage_base(i);
    // Log target at the atom, r integrated against its prior.
    const double log_mono =
        sampler.dztpois(base, coi_logs) + sample_temp(i) * es.loglik_mono +
        (params.clone_sharing ? clone_slot_log_prior(base, carried_count(i))
                              : 0.0);

    if (m[i] == base)
    {
        // Leave the atom, or refresh r from its prior. A base at the
        // COI bound has no continuum to leave for.
        if (base >= params.max_coi)
        {
            eff_coi_commit_mono_with<Rng, Parallel>(i, rng, es, r_prior,
                                                    coi_logs);
            return;
        }
        const double log_lo = std::log(ecoi_jump_floor);
        const double log_hi =
            std::log(params.max_coi - static_cast<double>(base));
        const float prop_e = static_cast<float>(base) +
                             static_cast<float>(std::exp(
                                 log_lo + rng.sample_unif() * (log_hi - log_lo)));
        if (prop_e > static_cast<float>(base) and prop_e < params.max_coi)
        {
            const double log_prop = eff_coi_log_marginal_with(
                i, prop_e, min_m, es.prop, es, r_prior, coi_logs);
            const double log_ratio =
                log_prop - log_mono - eff_coi_log_jump_density(prop_e, base);
            if (!mh_reject_rng(rng, log_ratio))
            {
                std::swap(ecoi_state_[i], es.prop);
                eff_coi_commit_with<Rng, Parallel>(i, ecoi_state_[i], log_prop,
                                                   rng, r_prior, coi_logs);
                return;
            }
        }
        eff_coi_commit_mono_with<Rng, Parallel>(i, rng, es, r_prior, coi_logs);
        return;
    }

    // Random walk in e with m summed out.
    const float curr_e =
        static_cast<float>(base) + (m[i] - base) * (1.0f - r[i]);
    const auto prop_adj =
        rng.sample_constrained(curr_e, eff_coi_var[i], base, params.max_coi);
    const float prop_e = std::get<0>(prop_adj);
    const float adj = std::get<1>(prop_adj);

    double log_curr = eff_coi_log_marginal_with(
        i, curr_e, min_m, ecoi_state_[i], es, r_prior, coi_logs);
    if (prop_e > static_cast<float>(base) and prop_e < params.max_coi)
    {
        const double log_prop = eff_coi_log_marginal_with(
            i, prop_e, min_m, es.prop, es, r_prior, coi_logs);
        if (!mh_reject_rng(rng, log_prop - log_curr + adj))
        {
            std::swap(ecoi_state_[i], es.prop);
            eff_coi_commit_with<Rng, Parallel>(i, ecoi_state_[i], log_prop, rng,
                                               r_prior, coi_logs);
            log_curr = log_prop;
            ++eff_coi_accept[i];
        }
    }

    if (iteration < params.burnin and iteration > 15)
    {
        const float acceptance_rate = eff_coi_accept[i] / float(iteration);
        const float update =
            (acceptance_rate - .23) / std::pow(iteration + 1, .5);
        eff_coi_var[i] = std::max(eff_coi_var[i] + update, .01f);
    }

    // Jump to the atom from the (possibly new) current e, when every
    // latent genotype fits in the base's lineages.
    if (es.max_latent <= base)
    {
        const float e_now =
            static_cast<float>(base) + (m[i] - base) * (1.0f - r[i]);
        const double log_ratio =
            log_mono + eff_coi_log_jump_density(e_now, base) - log_curr;
        if (!mh_reject_rng(rng, log_ratio))
        {
            eff_coi_commit_mono_with<Rng, Parallel>(i, rng, es, r_prior,
                                                    coi_logs);
        }
    }
}

void Chain::update_eff_coi(int iteration)
{
    const auto &indices = samples_in_order();
    const Sampler::BetaLogTerms r_prior =
        sampler.beta_log_terms(params.r_alpha, params.r_beta);
    prepare_coi_prior_logs();

    if (!use_parallel_kernels())
    {
        for (const int i : indices)
        {
            update_eff_coi_sample<Sampler, false>(
                i, iteration, sampler, ecoi_scratch_, transmission_,
                egf_marginal_, founder_scratch_, r_prior,
                coi_prior_logs_[coi_group(i)]);
        }
    }
    else
    {
        ensure_worker_scratch();
        dispatch_parallel_for(
            indices.size(), [&](std::size_t idx, std::size_t tid) {
                const int i = indices[idx];
                auto &ws = worker_scratch_.slots[tid];
                moire_parallel::DetRng rng(
                    chain_seed_, static_cast<std::uint64_t>(iteration),
                    moire_parallel::DetMoveTag::UpdateEffCoi,
                    static_cast<std::uint32_t>(i));
                update_eff_coi_sample<moire_parallel::DetRng, true>(
                    i, iteration, rng, ws.ecoi, ws.transmission,
                    ws.egf_marginal, ws.founder_scratch, r_prior,
                    coi_prior_logs_[coi_group(i)]);
            });
        resync_totals();
    }
}

double Chain::eff_coi_log_jump_density(float e, int base) const
{
    const double x = static_cast<double>(e) - base;
    const double top = params.max_coi - static_cast<double>(base);
    if (!(x > ecoi_jump_floor) or !(x < top))
    {
        return -std::numeric_limits<double>::infinity();
    }
    return -std::log(x) - std::log(std::log(top / ecoi_jump_floor));
}

void Chain::commit_locus_term(int sample, int locus, double tx)
{
    const float obs =
        obs_log_likelihood(sample, locus, latent_genotypes_new[locus][sample]);
    set_genotype_term(sample * genotyping_data.num_loci + locus,
                      static_cast<float>(tx), obs);
    save_genotype_likelihood(sample, locus);
}

template <typename Rng, bool Parallel>
void Chain::eff_coi_commit_with(int sample, EffCoiTerms const &terms,
                                double log_marginal, Rng &rng,
                                Sampler::BetaLogTerms const &r_prior,
                                Sampler::ZtpoisLogs const &coi_logs)
{
    const int i = sample;
    const double u = std::log(rng.sample_unif()) + log_marginal;
    int new_m = params.max_coi;
    double acc = -std::numeric_limits<double>::infinity();
    for (int mm = terms.first_m; mm <= params.max_coi; ++mm)
    {
        // A COI of zero mass is never drawn, even at a uniform of exactly
        // zero (u = -inf), which acc >= u would otherwise pass.
        const double term =
            terms.log_rest[mm - 1] + sampler.dztpois(mm, coi_logs);
        if (term == -std::numeric_limits<double>::infinity())
        {
            continue;
        }
        acc = log_add(acc, term);
        if (acc >= u)
        {
            new_m = mm;
            break;
        }
    }
    m[i] = new_m;
    r[i] = terms.r[new_m - 1];
    if constexpr (!Parallel)
    {
        calculate_coi_likelihood(i);
        calculate_relatedness_likelihood(i);
        calculate_clone_slot_prior(i);
        save_coi_likelihood(i);
        save_relatedness_likelihood(i);
        save_clone_slot_prior(i);
    }
    else
    {
        const float cp = sampler.dztpois(m[i], coi_logs);
        const float rp = Sampler::log_dbeta_safe(r[i], r_prior);
        coi_prior_new[i] = coi_prior_old[i] = cp;
        relatedness_prior_new[i] = relatedness_prior_old[i] = rp;
        if (params.clone_sharing)
        {
            const float sp = static_cast<float>(
                clone_slot_log_prior(m[i], carried_count(i)));
            clone_slot_prior_new[i] = clone_slot_prior_old[i] = sp;
        }
    }
    const std::size_t num_loci = genotyping_data.num_loci;
    const std::size_t row_base = static_cast<std::size_t>(i) * num_loci;
    auto commit_l = [&](int l, double tx_val) {
        if constexpr (!Parallel)
        {
            commit_locus_term(i, l, tx_val);
        }
        else
        {
            const float obs =
                obs_log_likelihood(i, l, latent_genotypes_new[l][i]);
            write_genotype_term_local(row_base + l, static_cast<float>(tx_val),
                                      obs);
            save_genotype_term_local(row_base + l);
        }
    };
    const double *lik = terms.lik.data() + (new_m - 1) * terms.generic.size();
    for (std::size_t g = 0; g < terms.generic.size(); ++g)
    {
        const int l = terms.generic[g];
        commit_l(l, terms.offset[l] + std::log(lik[g]));
    }
    // One-allele loci without founders; the base is 1 here.
    const double q = terms.e_minus_base / (new_m - terms.base);
    for (std::size_t l = 0; l < num_loci; ++l)
    {
        if (terms.geo_u[l] >= 0.0)
        {
            commit_l(static_cast<int>(l),
                     terms.offset[l] +
                         (new_m - terms.base) *
                             std::log1p(-q * terms.geo_u[l]));
        }
    }
    if constexpr (!Parallel)
    {
        accept_llik(calc_new_likelihood());
        prior = calc_new_prior();
    }
}

void Chain::eff_coi_commit(int sample, EffCoiTerms const &terms,
                           double log_marginal)
{
    const Sampler::BetaLogTerms r_prior =
        sampler.beta_log_terms(params.r_alpha, params.r_beta);
    const Sampler::ZtpoisLogs coi_logs = sampler.ztpois_logs(coi_mean(sample));
    eff_coi_commit_with<Sampler, false>(sample, terms, log_marginal, sampler,
                                        r_prior, coi_logs);
}

template <typename Rng, bool Parallel>
void Chain::eff_coi_commit_mono_with(int sample, Rng &rng,
                                     EcoiScratch const &es,
                                     Sampler::BetaLogTerms const &r_prior,
                                     Sampler::ZtpoisLogs const &coi_logs)
{
    const int i = sample;
    const int base = lineage_base(i);
    const bool was_mono = m[i] == base;
    m[i] = base;
    r[i] = rng.sample_beta(params.r_alpha, params.r_beta, min_sampled,
                           1.0f - std::numeric_limits<float>::epsilon());
    if constexpr (!Parallel)
    {
        calculate_coi_likelihood(i);
        calculate_relatedness_likelihood(i);
        calculate_clone_slot_prior(i);
        save_coi_likelihood(i);
        save_relatedness_likelihood(i);
        save_clone_slot_prior(i);
    }
    else
    {
        const float cp = sampler.dztpois(m[i], coi_logs);
        const float rp = Sampler::log_dbeta_safe(r[i], r_prior);
        coi_prior_new[i] = coi_prior_old[i] = cp;
        relatedness_prior_new[i] = relatedness_prior_old[i] = rp;
        if (params.clone_sharing)
        {
            const float sp = static_cast<float>(
                clone_slot_log_prior(m[i], carried_count(i)));
            clone_slot_prior_new[i] = clone_slot_prior_old[i] = sp;
        }
    }
    if (!was_mono)
    {
        const std::size_t num_loci = genotyping_data.num_loci;
        const std::size_t row_base = static_cast<std::size_t>(i) * num_loci;
        for (std::size_t l = 0; l < num_loci; ++l)
        {
            if (genotyping_data.is_missing(l, i))
            {
                continue;
            }
            const float obs =
                obs_log_likelihood(i, static_cast<int>(l),
                                   latent_genotypes_new[l][i]);
            // Every locus at exactly `base` lineages. A one-allele locus
            // without founders keeps only its d = 1 entry, and has base 1.
            const float tx = static_cast<float>(
                es.f_offset[l] + std::log(es.f[l][base - 1]));
            if constexpr (!Parallel)
            {
                set_genotype_term(row_base + l, tx, obs);
                save_genotype_likelihood(i, static_cast<int>(l));
            }
            else
            {
                write_genotype_term_local(row_base + l, tx, obs);
                save_genotype_term_local(row_base + l);
            }
        }
        if constexpr (!Parallel)
        {
            accept_llik(calc_new_likelihood());
        }
    }
    if constexpr (!Parallel)
    {
        prior = calc_new_prior();
    }
}

void Chain::eff_coi_commit_mono(int sample)
{
    const Sampler::BetaLogTerms r_prior =
        sampler.beta_log_terms(params.r_alpha, params.r_beta);
    const Sampler::ZtpoisLogs coi_logs = sampler.ztpois_logs(coi_mean(sample));
    eff_coi_commit_mono_with<Sampler, false>(sample, sampler, ecoi_scratch_,
                                             r_prior, coi_logs);
}

int Chain::eff_coi_locus_factors_with(int sample, bool full_rows,
                                      EcoiScratch &es, TransmissionProcess &tp,
                                      EgfMarginal &egf,
                                      std::vector<int> &founder_buf) const
{
    const bool carries_founders = carried_count(sample) > 0;
    const std::size_t num_loci = genotyping_data.num_loci;
    es.f.resize(num_loci);
    es.f_offset.assign(num_loci, 0.0);
    es.min_draws.assign(num_loci, 1);
    es.max_latent = 1;
    es.loglik_mono = 0.0;
    es.f_offset_sum = 0.0;
    int min_m = 2;

    if (params.marginalize_latents)
    {
        for (std::size_t l = 0; l < num_loci; ++l)
        {
            auto &row = es.f[l];
            row.clear();
            if (genotyping_data.is_missing(l, sample))
            {
                continue;
            }
            double q_pos = 0.0;
            double q_neg = 0.0;
            binary_per_allele_rates(sample, static_cast<int>(l), q_pos, q_neg);
            founders_at_into(sample, static_cast<int>(l), founder_buf);
            es.loglik_mono += egf.locus_factors(
                genotyping_data.get_observed_alleles(l, sample),
                frequency_table(sample, static_cast<int>(l)), q_pos, q_neg,
                founder_buf, founder_mismatch_rate, row, es.f_offset[l]);
            es.f_offset_sum += es.f_offset[l];
        }
        const int base = lineage_base(sample);
        if (base > 1)
        {
            es.loglik_mono = 0.0;
            for (std::size_t l = 0; l < num_loci; ++l)
            {
                if (!es.f[l].empty())
                {
                    es.loglik_mono +=
                        es.f_offset[l] + std::log(es.f[l][base - 1]);
                }
            }
        }
        const int max_coi = params.max_coi;
        es.generic.clear();
        es.geo_loci.clear();
        es.geo_u.assign(num_loci, -1.0);
        for (std::size_t l = 0; l < num_loci; ++l)
        {
            if (!es.f[l].empty())
            {
                es.generic.push_back(static_cast<int>(l));
            }
        }
        const std::size_t num_generic = es.generic.size();
        es.f_by_draws.assign(static_cast<std::size_t>(max_coi) * num_generic,
                             0.0);
        es.min_draw = num_generic > 0 ? 1 : max_coi;
        for (std::size_t g = 0; g < num_generic; ++g)
        {
            const int l = es.generic[g];
            const auto &row = es.f[l];
            for (int d = 1; d <= max_coi; ++d)
            {
                es.f_by_draws[(d - 1) * num_generic + g] = row[d - 1];
            }
        }
        return std::max(min_m, carried_count(sample));
    }

    for (std::size_t l = 0; l < num_loci; ++l)
    {
        auto &row = es.f[l];
        row.clear();
        if (genotyping_data.is_missing(l, sample))
        {
            continue;
        }
        const auto &latent = latent_genotypes_new[l][sample];
        const int num_alleles = static_cast<int>(latent.size());
        min_m = std::max(min_m, num_alleles);
        es.max_latent = std::max(es.max_latent, num_alleles);
        es.min_draws[l] = num_alleles;
        if (!full_rows and num_alleles == 1 and !carries_founders)
        {
            // The d = 1 factor and offset locus_factors gives one allele.
            es.f_offset[l] =
                log_frequency_table(sample, static_cast<int>(l))[latent[0]];
            row.assign(1, 1.0);
            es.loglik_mono += es.f_offset[l];
            es.f_offset_sum += es.f_offset[l];
            continue;
        }
        founders_at_into(sample, static_cast<int>(l), founder_buf);
        es.loglik_mono += tp.locus_factors(
            latent, frequency_table(sample, static_cast<int>(l)), founder_buf,
            founder_mismatch_rate, row, es.f_offset[l],
            &log_frequency_table(sample, static_cast<int>(l)));
        es.f_offset_sum += es.f_offset[l];
    }
    // The atom of a sample carrying several clones is at one lineage per
    // clone, not one: its log likelihood reads the factors there. Such a
    // sample has a founder row at every observed locus.
    const int base = lineage_base(sample);
    if (base > 1)
    {
        es.loglik_mono = 0.0;
        for (std::size_t l = 0; l < num_loci; ++l)
        {
            if (!es.f[l].empty())
            {
                es.loglik_mono +=
                    es.f_offset[l] + std::log(es.f[l][base - 1]);
            }
        }
    }
    const int max_coi = params.max_coi;
    es.generic.clear();
    es.geo_loci.clear();
    es.geo_u.assign(num_loci, -1.0);
    for (std::size_t l = 0; l < num_loci; ++l)
    {
        if (es.f[l].empty())
        {
            continue;
        }
        const auto &latent = latent_genotypes_new[l][sample];
        if (latent.size() == 1 and !carries_founders)
        {
            const double log_t =
                log_frequency_table(sample, static_cast<int>(l))[latent[0]];
            es.geo_u[l] = -std::expm1(log_t);
            es.geo_loci.push_back(static_cast<int>(l));
        }
        else
        {
            es.generic.push_back(static_cast<int>(l));
        }
    }
    const std::size_t num_generic = es.generic.size();
    es.f_by_draws.assign(static_cast<std::size_t>(max_coi) * num_generic, 0.0);
    es.min_draw = max_coi;
    for (std::size_t g = 0; g < num_generic; ++g)
    {
        const int l = es.generic[g];
        const auto &row = es.f[l];
        es.min_draw = std::min(es.min_draw, es.min_draws[l]);
        for (int d = es.min_draws[l]; d <= max_coi; ++d)
        {
            es.f_by_draws[(d - 1) * num_generic + g] = row[d - 1];
        }
    }
    // A filled clone slot is one of the m strains.
    return std::max(min_m, carried_count(sample));
}

int Chain::eff_coi_locus_factors(int sample, bool full_rows)
{
    return eff_coi_locus_factors_with(sample, full_rows, ecoi_scratch_,
                                      transmission_, egf_marginal_,
                                      founder_scratch_);
}

double Chain::eff_coi_log_marginal_with(
    int sample, float e, int min_m, EffCoiTerms &out, EcoiScratch &es,
    Sampler::BetaLogTerms const &r_prior,
    Sampler::ZtpoisLogs const &coi_logs) const
{
    const int max_coi = params.max_coi;
    out.log_rest.assign(max_coi, -std::numeric_limits<double>::infinity());

    out.r.assign(max_coi, 0.0f);
    // Each clone's strain is a lineage of its own: d = base + Binom(m -
    // base, q), so at COI m the independent-draw probability is
    // q = (e - base) / (m - base) and the Jacobian 1 / (m - base).
    const int base = lineage_base(sample);
    out.base = base;
    out.offset = es.f_offset;
    out.generic = es.generic;
    out.geo_u = es.geo_u;
    out.e_minus_base = static_cast<double>(e) - base;
    const std::size_t num_generic = es.generic.size();
    out.lik.assign(static_cast<std::size_t>(max_coi) * num_generic, 0.0);
    es.w.resize(max_coi);
    es.w_tail.resize(max_coi);

    // m must reach e for r to be non-negative.
    const int first_m = std::max(min_m, static_cast<int>(std::ceil(e)));
    out.first_m = first_m;
    const double e_minus_base = out.e_minus_base;
    // No weight below the base; the sums below start there.
    const int low_d = std::max(es.min_draw, base);

    for (int mm = first_m; mm <= max_coi; ++mm)
    {
        // q = 1 - r is the chance a strain is an independent draw.
        const double q = e_minus_base / (mm - base);
        const double rr = 1.0 - q;
        if (!(rr > min_sampled) or !(q > 0.0))
        {
            continue;
        }
        // The weights are read only by the loci of several alleles.
        if (num_generic > 0)
        {
            binomial_weights(mm - base, q, es.w.data() + (base - 1));
        }

        // Per-locus sums, and their log-product kept as a mantissa in
        // [0.5, 1) and a binary exponent so that one log serves all loci.
        double *lik_g = out.lik.data() + (mm - 1) * num_generic;
        if (num_generic > 0)
        {
            double left = 0.0;
            for (int d = mm; d >= low_d; --d)
            {
                es.w_tail[d - 1] = left;
                left += es.w[d - 1];
            }
        }
        for (int d = low_d; num_generic > 0 and d <= mm; ++d)
        {
            const double w = es.w[d - 1];
            const double *f = &es.f_by_draws[(d - 1) * num_generic];
            for (std::size_t g = 0; g < num_generic; ++g)
            {
                lik_g[g] += w * f[g];
            }
            const double tail = es.w_tail[d - 1];
            if (tail < ecoi_tail_tolerance)
            {
                double smallest = lik_g[0];
                for (std::size_t g = 1; g < num_generic; ++g)
                {
                    smallest = std::min(smallest, lik_g[g]);
                }
                if (tail < ecoi_tail_tolerance * smallest)
                {
                    break;
                }
            }
        }
        double mantissa = 1.0;
        long exponent = 0;
        bool zero_factor = false;
        for (std::size_t g = 0; g < num_generic; ++g)
        {
            double factor = lik_g[g];
            if (!(factor > 0.0))
            {
                zero_factor = true;
                break;
            }
            if (factor < ecoi_rescale_below)
            {
                int ex = 0;
                factor = std::frexp(factor, &ex);
                exponent += ex;
            }
            mantissa *= factor;
            if (mantissa < ecoi_rescale_below)
            {
                int ex = 0;
                mantissa = std::frexp(mantissa, &ex);
                exponent += ex;
            }
        }
        if (zero_factor)
        {
            continue;
        }
        double geo_mantissa = 1.0;
        long geo_exponent = 0;
        const std::size_t num_geo = es.geo_loci.size();
        for (std::size_t j = 0; j < num_geo; ++j)
        {
            const double factor = 1.0 - q * es.geo_u[es.geo_loci[j]];
            if (!(factor > 0.0))
            {
                zero_factor = true;
                break;
            }
            geo_mantissa *= factor;
            if (geo_mantissa < ecoi_rescale_below)
            {
                int ex = 0;
                geo_mantissa = std::frexp(geo_mantissa, &ex);
                geo_exponent += ex;
            }
        }
        if (zero_factor)
        {
            continue;
        }
        // A sample carrying clones has every observed locus generic (its
        // founders make each a founder row), so the one-allele loci here
        // belong to a sample of base 1.
        const double log_geo =
            (mm - base) * (std::log(geo_mantissa) + geo_exponent * log_two);
        const double total =
            es.f_offset_sum + (num_generic > 0 ? std::log(mantissa) : 0.0) +
            exponent * log_two + log_geo;

        const float r_float = static_cast<float>(rr);
        out.r[mm - 1] = r_float;
        const double temp_term =
            sample_temp(sample) == 0.0f ? 0.0 : total * sample_temp(sample);
        out.log_rest[mm - 1] =
            temp_term + Sampler::log_dbeta_safe(r_float, r_prior) -
            log_int_[mm - base];
        // The slot count follows m, so the slot term is part of the sum.
        if (params.clone_sharing)
        {
            out.log_rest[mm - 1] +=
                clone_slot_log_prior(mm, carried_count(sample));
        }
    }

    return eff_coi_log_sum_with(out, coi_logs, es.sum_terms);
}

double Chain::eff_coi_log_marginal(int sample, float e, int min_m,
                                   EffCoiTerms &out)
{
    const Sampler::BetaLogTerms r_prior =
        sampler.beta_log_terms(params.r_alpha, params.r_beta);
    const Sampler::ZtpoisLogs coi_logs = sampler.ztpois_logs(coi_mean(sample));
    return eff_coi_log_marginal_with(sample, e, min_m, out, ecoi_scratch_,
                                     r_prior, coi_logs);
}

double Chain::eff_coi_log_sum_with(EffCoiTerms const &terms,
                                   Sampler::ZtpoisLogs const &prior,
                                   std::vector<double> &sum_terms) const
{
    double peak = -std::numeric_limits<double>::infinity();
    sum_terms.resize(params.max_coi);
    for (int mm = terms.first_m; mm <= params.max_coi; ++mm)
    {
        sum_terms[mm - 1] =
            terms.log_rest[mm - 1] + sampler.dztpois(mm, prior);
        peak = std::max(peak, sum_terms[mm - 1]);
    }
    if (peak == -std::numeric_limits<double>::infinity())
    {
        return peak;
    }
    double sum = 0.0;
    for (int mm = terms.first_m; mm <= params.max_coi; ++mm)
    {
        sum += std::exp(sum_terms[mm - 1] - peak);
    }
    return peak + std::log(sum);
}

double Chain::eff_coi_log_sum(EffCoiTerms const &terms, float lambda)
{
    const Sampler::ZtpoisLogs prior = sampler.ztpois_logs(lambda);
    return eff_coi_log_sum_with(terms, prior, ecoi_scratch_.sum_terms);
}

// --------------------------------------------------------------------------
// The co-transmission model (ADR-0009). A host takes J ~ ZTPois(lambda)
// inoculations, B ~ Binom(J, omega_k) of which carried co-transmitted
// siblings, and each of those shows a second lineage at a locus with
// probability psi, so d = J + Binom(B, psi). Everything below the law is
// shared with the relatedness model: these moves read the same per-locus
// factors eff_coi_locus_factors builds, and the likelihood reaches the
// model only through Chain::sample_law.
// --------------------------------------------------------------------------

double Chain::log_b_prior(int j, int bb, float omega_k) const
{
    if (bb < 0 or bb > j)
    {
        return -std::numeric_limits<double>::infinity();
    }
    const double w = omega_k;
    double res = std::lgamma(j + 1.0) - std::lgamma(bb + 1.0) -
                 std::lgamma(j - bb + 1.0);
    // Guarded rather than written as bb * log(w) + (j - bb) * log1p(-w):
    // omega is clamped inside (0, 1), but an exponent of zero against a log
    // of zero would still be NaN if it ever reached the boundary.
    if (bb > 0)
    {
        res += bb * std::log(w);
    }
    if (j - bb > 0)
    {
        res += (j - bb) * std::log1p(-w);
    }
    return res;
}

double Chain::jb_log_marginal(int sample, JbTerms &out)
{
    const int max_coi = params.max_coi;
    const std::size_t num_loci = genotyping_data.num_loci;
    constexpr double neg_inf = -std::numeric_limits<double>::infinity();
    out.log_lik_jb.resize(max_coi);
    ecoi_scratch_.w.resize(max_coi);

    for (int j = 1; j <= max_coi; ++j)
    {
        auto &row_jb = out.log_lik_jb[j - 1];
        row_jb.assign(max_b(j) + 1, neg_inf);
        for (int bb = 0; bb <= max_b(j); ++bb)
        {
            // Fewer lineages than the widest latent genotype cannot have
            // produced it.
            if (j + bb < ecoi_scratch_.max_latent)
            {
                continue;
            }
            lineage_weights_.fill(LineageLaw::co_transmission(j, bb, psi),
                                  ecoi_scratch_.w);

            // Per-locus sums, and their log-product kept as a mantissa in
            // [0.5, 1) and a binary exponent so that one log serves all
            // loci, as in eff_coi_log_marginal.
            double mantissa = 1.0;
            long exponent = 0;
            bool vanished = false;
            for (std::size_t l = 0; l < num_loci; ++l)
            {
                const auto &row = ecoi_scratch_.f[l];
                if (row.empty())
                {
                    continue;
                }
                double sum = 0.0;
                for (int d = std::max(j, ecoi_scratch_.min_draws[l]);
                     d <= j + bb; ++d)
                {
                    sum += ecoi_scratch_.w[d - 1] * row[d - 1];
                }
                if (!(sum > 0.0))
                {
                    vanished = true;
                    break;
                }
                int ex = 0;
                mantissa = std::frexp(mantissa * sum, &ex);
                exponent += ex;
            }
            if (vanished)
            {
                continue;
            }
            const double total = ecoi_scratch_.f_offset_sum +
                                 std::log(mantissa) + exponent * std::log(2.0);
            row_jb[bb] = total * sample_temp(sample);
        }
    }

    jb_apply_prior(out, omega[omega_group(sample)]);
    return jb_log_sum(out, coi_mean(sample));
}

void Chain::jb_apply_prior(JbTerms &terms, float omega_k) const
{
    constexpr double neg_inf = -std::numeric_limits<double>::infinity();
    const int max_coi = params.max_coi;
    terms.log_jb.resize(max_coi);
    terms.log_j.assign(max_coi, neg_inf);
    for (int j = 1; j <= max_coi; ++j)
    {
        const auto &lik = terms.log_lik_jb[j - 1];
        auto &row = terms.log_jb[j - 1];
        row.assign(lik.size(), neg_inf);
        for (std::size_t bb = 0; bb < lik.size(); ++bb)
        {
            if (lik[bb] == neg_inf)
            {
                continue;
            }
            row[bb] = lik[bb] + log_b_prior(j, static_cast<int>(bb), omega_k);
            terms.log_j[j - 1] = log_add(terms.log_j[j - 1], row[bb]);
        }
    }
}

double Chain::jb_log_sum_at(JbTerms const &terms, float lambda,
                            float omega_k)
{
    constexpr double neg_inf = -std::numeric_limits<double>::infinity();
    double res = neg_inf;
    for (int j = 1; j <= params.max_coi; ++j)
    {
        const auto &lik = terms.log_lik_jb[j - 1];
        double row_sum = neg_inf;
        for (std::size_t bb = 0; bb < lik.size(); ++bb)
        {
            if (lik[bb] == neg_inf)
            {
                continue;
            }
            row_sum = log_add(
                row_sum, lik[bb] + log_b_prior(j, static_cast<int>(bb), omega_k));
        }
        if (row_sum == neg_inf)
        {
            continue;
        }
        res = log_add(res, row_sum + sampler.get_coi_log_prior(j, lambda));
    }
    return res;
}

double Chain::jb_log_sum(JbTerms const &terms, float lambda)
{
    double res = -std::numeric_limits<double>::infinity();
    for (int j = 1; j <= params.max_coi; ++j)
    {
        if (terms.log_j[j - 1] == -std::numeric_limits<double>::infinity())
        {
            continue;
        }
        res = log_add(res,
                      terms.log_j[j - 1] + sampler.get_coi_log_prior(j, lambda));
    }
    return res;
}

void Chain::jb_commit(int sample, JbTerms const &terms, float lambda,
                      double log_marginal)
{
    constexpr double neg_inf = -std::numeric_limits<double>::infinity();
    // J from its marginal, then B given J: two inverse-CDF draws rather
    // than one over the flattened grid, which keeps the scan O(max_coi)
    // in each direction. The running index lands on the last admissible
    // value if rounding leaves the accumulator just short of u.
    const double u = std::log(sampler.sample_unif()) + log_marginal;
    int new_j = 1;
    double acc = neg_inf;
    for (int j = 1; j <= params.max_coi; ++j)
    {
        if (terms.log_j[j - 1] == neg_inf)
        {
            continue;
        }
        acc = log_add(acc,
                      terms.log_j[j - 1] + sampler.get_coi_log_prior(j, lambda));
        new_j = j;
        if (acc >= u)
        {
            break;
        }
    }

    const auto &row = terms.log_jb[new_j - 1];
    const double u_b = std::log(sampler.sample_unif()) + terms.log_j[new_j - 1];
    int new_b = 0;
    double acc_b = neg_inf;
    for (int bb = 0; bb < static_cast<int>(row.size()); ++bb)
    {
        if (row[bb] == neg_inf)
        {
            continue;
        }
        acc_b = log_add(acc_b, row[bb]);
        new_b = bb;
        if (acc_b >= u_b)
        {
            break;
        }
    }

    m[sample] = new_j;
    b[sample] = new_b;
    r[sample] = implied_relatedness(sample);
    calculate_coi_likelihood(sample);
    calculate_relatedness_likelihood(sample);
    save_coi_likelihood(sample);
    save_relatedness_likelihood(sample);
    refresh_sample_likelihood(sample);
    accept_llik(calc_new_likelihood());
    prior = calc_new_prior();
}

void Chain::refresh_sample_likelihood(int sample)
{
    for (std::size_t l = 0; l < genotyping_data.num_loci; ++l)
    {
        calculate_genotype_likelihood(sample, l);
        save_genotype_likelihood(sample, l);
    }
}

void Chain::update_jb(int iteration)
{
    const auto &indices = samples_in_order();

    if (psi_factors_.size() != genotyping_data.num_samples)
    {
        psi_factors_.assign(genotyping_data.num_samples, std::vector<float>{});
    }
    for (const int i : indices)
    {
        eff_coi_locus_factors(i);
        // Kept for update_psi, which runs after (J, B) and lambda have moved
        // but before anything the factors depend on does.
        auto &cache = psi_factors_[i];
        cache.assign(genotyping_data.num_loci * params.max_coi, 0.0f);
        for (std::size_t l = 0; l < genotyping_data.num_loci; ++l)
        {
            const auto &row = ecoi_scratch_.f[l];
            if (row.empty())
            {
                continue;
            }
            std::copy(row.begin(), row.end(),
                      cache.begin() + l * params.max_coi);
        }
        const double log_marginal = jb_log_marginal(i, jb_state_[i]);
        if (!std::isfinite(log_marginal))
        {
            // No admissible state, which the latent genotypes rule out
            // only transiently; leave the sample where it is and let the
            // joint moves on (J, B, latent) find their way out.
            continue;
        }
        jb_commit(i, jb_state_[i], coi_mean(i), log_marginal);
    }
}

std::vector<int> const &Chain::omega_group_members(int group) const
{
    return params.num_populations > 1 ? samples_by_population_[group]
                                      : all_samples_;
}

void Chain::update_omega(int iteration)
{
    const int groups = num_omega_groups();
    if (omega_var.size() != static_cast<std::size_t>(groups))
    {
        omega_var.assign(groups, 1.0f);
        omega_accept.assign(groups, 0);
    }
    constexpr float upper = 1.0f - std::numeric_limits<float>::epsilon();

    // Collapsed MH: omega_k against the latents with (J, B) summed out,
    // reading the grid update_jb built this sweep (nothing it depends on
    // has moved since), and (J, B) redrawn under the accepted omega, as the
    // COI mean is under the accepted lambda.
    for (int k = 0; k < groups; ++k)
    {
        const auto prop_adj = sampler.sample_constrained(
            omega[k], omega_var[k], min_sampled, upper);
        const float prop_omega = std::get<0>(prop_adj);
        if (!(prop_omega > 0.0f) or !(prop_omega < 1.0f))
        {
            continue;
        }
        const auto &members = omega_group_members(k);
        double log_ratio =
            std::get<1>(prop_adj) +
            sampler.get_relatedness_log_prior(prop_omega, params.omega_alpha,
                                              params.omega_beta) -
            sampler.get_relatedness_log_prior(omega[k], params.omega_alpha,
                                              params.omega_beta);
        for (const int i : members)
        {
            const float lambda = coi_mean(i);
            log_ratio += jb_log_sum_at(jb_state_[i], lambda, prop_omega) -
                         jb_log_sum_at(jb_state_[i], lambda, omega[k]);
        }
        if (!mh_reject(log_ratio))
        {
            omega[k] = prop_omega;
            for (const int i : members)
            {
                jb_apply_prior(jb_state_[i], omega[k]);
                jb_commit(i, jb_state_[i], coi_mean(i),
                          jb_log_sum(jb_state_[i], coi_mean(i)));
            }
            ++omega_accept[k];
        }
        if (iteration < params.burnin and iteration > 15)
        {
            const float acceptance_rate =
                omega_accept[k] / float(iteration + 1);
            const float update =
                (acceptance_rate - .23) / std::pow(iteration + 1, .5);
            omega_var[k] = std::max(omega_var[k] + update, .01f);
        }
    }

    // Exact Gibbs: B_i ~ Binom(J_i, omega_k) over the population's members
    // against a Beta prior, so the conditional is Beta in closed form.
    for (int k = 0; k < groups; ++k)
    {
        double carried = 0.0;
        double not_carried = 0.0;
        for (const int i : omega_group_members(k))
        {
            carried += b[i];
            not_carried += m[i] - b[i];
        }
        omega[k] = sampler.sample_beta(
            params.omega_alpha + static_cast<float>(carried),
            params.omega_beta + static_cast<float>(not_carried), min_sampled,
            upper);
        // The grids' prior rows follow omega, so that the collapsed psi
        // move, which reads them as its current-state marginal, compares
        // like with like.
        for (const int i : omega_group_members(k))
        {
            jb_apply_prior(jb_state_[i], omega[k]);
        }
    }
    for (int i = 0; i < static_cast<int>(genotyping_data.num_samples); ++i)
    {
        calculate_relatedness_likelihood(i);
        save_relatedness_likelihood(i);
    }
    calculate_co_transmission_hyper_prior();
    prior = calc_new_prior();
}

void Chain::calculate_co_transmission_hyper_prior()
{
    if (!params.co_transmission)
    {
        co_transmission_hyper_prior_ = 0.0;
        return;
    }
    double sum = sampler.get_relatedness_log_prior(psi, params.psi_alpha,
                                                   params.psi_beta);
    for (int k = 0; k < num_omega_groups(); ++k)
    {
        sum += sampler.get_relatedness_log_prior(omega[k], params.omega_alpha,
                                                 params.omega_beta);
    }
    co_transmission_hyper_prior_ = sum;
}

double Chain::psi_log_likelihood(float psi_value)
{
    const int max_coi = params.max_coi;
    const std::size_t num_loci = genotyping_data.num_loci;
    ecoi_scratch_.w.resize(max_coi);
    double mantissa = 1.0;
    long exponent = 0;
    for (std::size_t i = 0; i < genotyping_data.num_samples; ++i)
    {
        const int j = m[i];
        const int bb = b[i];
        lineage_weights_.fill(LineageLaw::co_transmission(j, bb, psi_value),
                              ecoi_scratch_.w);
        const auto &cache = psi_factors_[i];
        for (std::size_t l = 0; l < num_loci; ++l)
        {
            if (genotyping_data.is_missing(l, i))
            {
                continue;
            }
            const float *row = cache.data() + l * max_coi;
            const int lo = std::max(
                j, static_cast<int>(latent_genotypes_new[l][i].size()));
            double sum = 0.0;
            for (int d = lo; d <= j + bb; ++d)
            {
                sum += ecoi_scratch_.w[d - 1] * row[d - 1];
            }
            if (!(sum > 0.0))
            {
                return -std::numeric_limits<double>::infinity();
            }
            int ex = 0;
            mantissa = std::frexp(mantissa * sum, &ex);
            exponent += ex;
        }
    }
    return std::log(mantissa) + exponent * std::log(2.0);
}

double Chain::psi_log_target(double logit_psi)
{
    const double psi_value = 1.0 / (1.0 + std::exp(-logit_psi));
    if (!(psi_value > 0.0) or !(psi_value < 1.0))
    {
        return -std::numeric_limits<double>::infinity();
    }
    // Beta prior and the logit Jacobian, psi (1 - psi).
    const float psi_float = static_cast<float>(psi_value);
    const double tempered_llik = psi_log_likelihood(psi_float) * tx_temp();
    return tempered_llik +
           sampler.get_relatedness_log_prior(static_cast<float>(psi_value),
                                             params.psi_alpha,
                                             params.psi_beta) +
           std::log(psi_value) + std::log1p(-psi_value);
}

void Chain::update_psi(int iteration)
{
    if (params.fixed_psi or psi_factors_.empty())
    {
        return;
    }

    // Collapsed MH along the (omega, psi) ridge first. Extra lineages at a
    // locus are Binom(B, psi) with B ~ Binom(J, omega): marginally
    // Binom(J, omega psi), so more co-transmission with fewer duplications
    // fits about as well as the reverse, and the posterior runs along
    // omega psi = const with only the across-locus variance of B to pin a
    // point on it. Moving psi alone, or omega alone, crosses that ridge
    // and crawls along it. Here psi moves and every omega_k follows so the
    // product holds, with (J, B) summed out and redrawn under the accepted
    // pair: the transverse direction is update_omega's. In (psi, u_k =
    // omega_k psi) coordinates the target picks up a factor psi^-K, hence
    // the K log(psi / psi') below. psi sets the lineage weights, so the
    // grid is rebuilt at the proposal: one more pass of update_jb a sweep.
    {
        const auto prop_adj = sampler.sample_constrained(
            psi, psi_var, min_sampled, 1.0f - std::numeric_limits<float>::epsilon());
        const float prop_psi = std::get<0>(prop_adj);
        const int groups = num_omega_groups();
        std::vector<float> prop_omega(groups);
        bool valid = prop_psi > 0.0f and prop_psi < 1.0f;
        for (int k = 0; k < groups and valid; ++k)
        {
            prop_omega[k] = omega[k] * psi / prop_psi;
            valid = prop_omega[k] > 0.0f and prop_omega[k] < 1.0f;
        }
        if (valid)
        {
            const std::size_t n = genotyping_data.num_samples;
            jb_scratch_.resize(n);
            double log_ratio =
                std::get<1>(prop_adj) +
                sampler.get_relatedness_log_prior(prop_psi, params.psi_alpha,
                                                  params.psi_beta) -
                sampler.get_relatedness_log_prior(psi, params.psi_alpha,
                                                  params.psi_beta) +
                groups * (std::log(psi) - std::log(prop_psi));
            for (int k = 0; k < groups; ++k)
            {
                log_ratio +=
                    sampler.get_relatedness_log_prior(
                        prop_omega[k], params.omega_alpha, params.omega_beta) -
                    sampler.get_relatedness_log_prior(
                        omega[k], params.omega_alpha, params.omega_beta);
            }
            const float curr_psi = psi;
            const std::vector<float> curr_omega = omega;
            psi = prop_psi;
            omega = prop_omega;
            bool admissible = true;
            for (std::size_t i = 0; i < n and admissible; ++i)
            {
                eff_coi_locus_factors(static_cast<int>(i));
                const double prop_marginal =
                    jb_log_marginal(static_cast<int>(i), jb_scratch_[i]);
                const double curr_marginal =
                    jb_log_sum(jb_state_[i], coi_mean(static_cast<int>(i)));
                if (!std::isfinite(prop_marginal) or
                    !std::isfinite(curr_marginal))
                {
                    admissible = false;
                    break;
                }
                log_ratio += prop_marginal - curr_marginal;
            }
            psi = curr_psi;
            omega = curr_omega;
            if (admissible and !mh_reject(log_ratio))
            {
                psi = prop_psi;
                omega = prop_omega;
                std::swap(jb_state_, jb_scratch_);
                for (std::size_t i = 0; i < n; ++i)
                {
                    const int sample = static_cast<int>(i);
                    jb_commit(sample, jb_state_[i], coi_mean(sample),
                              jb_log_sum(jb_state_[i], coi_mean(sample)));
                }
                calculate_co_transmission_hyper_prior();
                prior = calc_new_prior();
                ++psi_accept;
            }
            if (iteration < params.burnin and iteration > 15)
            {
                const float acceptance_rate = psi_accept / float(iteration + 1);
            const float update =
                    (acceptance_rate - .23) / std::pow(iteration + 1, .5);
                psi_var = std::max(psi_var + update, .01f);
            }
        }
    }

    // Slice sampling on the logit scale (Neal 2003, stepping out and
    // shrinkage). psi sits in every sample's law, so one evaluation used
    // to cost a pass over every genotype likelihood and a random walk got
    // one step a sweep; against the cached factors an evaluation is a few
    // thousand multiply-adds, and a slice step leaves psi close to
    // independent of where it started. The full pass happens once, to
    // commit.
    constexpr double width = 1.0;
    constexpr int max_steps = 20;
    const double x0 = std::log(psi) - std::log1p(-psi);
    const double log_y = psi_log_target(x0) + std::log(sampler.sample_unif());
    double left = x0 - width * sampler.sample_unif();
    double right = left + width;
    int steps_left = static_cast<int>(max_steps * sampler.sample_unif());
    int steps_right = max_steps - 1 - steps_left;
    while (steps_left > 0 and psi_log_target(left) > log_y)
    {
        left -= width;
        --steps_left;
    }
    while (steps_right > 0 and psi_log_target(right) > log_y)
    {
        right += width;
        --steps_right;
    }
    double x1 = x0;
    for (int attempt = 0; attempt < 100; ++attempt)
    {
        x1 = left + (right - left) * sampler.sample_unif();
        if (psi_log_target(x1) > log_y)
        {
            break;
        }
        if (x1 < x0)
        {
            left = x1;
        }
        else
        {
            right = x1;
        }
        x1 = x0;
    }
    const float new_psi = static_cast<float>(1.0 / (1.0 + std::exp(-x1)));
    if (new_psi == psi)
    {
        return;
    }
    psi = new_psi;
    for (std::size_t i = 0; i < genotyping_data.num_samples; ++i)
    {
        for (std::size_t l = 0; l < genotyping_data.num_loci; ++l)
        {
            calculate_genotype_likelihood(i, l);
            save_genotype_likelihood(i, l);
        }
        r[i] = implied_relatedness(static_cast<int>(i));
    }
    calculate_co_transmission_hyper_prior();
    accept_llik(calc_new_likelihood());
    prior = calc_new_prior();
}

/*
 * SALT Sampler approach.
 * https://doi.org/10.1080/00949655.2017.1376063
 */
void Chain::update_p(int iteration)
{
    if (params.site_field)
    {
        update_site_field(iteration);
        return;
    }
    if (params.freq_use_nuts)
    {
        update_p_nuts(iteration);
        return;
    }
    // The founder prior's terms, indexed once for the move: each
    // population's proposals rescore and keep their own.
    index_all_founder_terms();
    for (int pop = 0; pop < params.num_populations; ++pop)
    {
        update_p_for_population(pop, iteration);
    }
}

void Chain::prepare_member_terms_with(
    int pop, int locus, std::vector<LocusMemberTerms> &member_terms,
    std::vector<EgfMarginal::PowerSumSalt> &egf_salt, TransmissionProcess &tp,
    EgfMarginal &egf) const
{
    const auto &members = samples_by_population_[pop];
    if (member_terms.size() < members.size())
    {
        member_terms.resize(members.size());
    }
    const int num_alleles = genotyping_data.num_alleles[locus];
    const auto &table = p[pop][locus];
    if (params.marginalize_latents)
    {
        // Build per-member power-sum SALT caches so each single-allele move
        // evaluates in O(deg^2) rather than O(A * deg^2).
        if (egf_salt.size() < members.size())
        {
            egf_salt.resize(members.size());
        }
        for (std::size_t m_i = 0; m_i < members.size(); ++m_i)
        {
            const int ii = members[m_i];
            auto &t = member_terms[m_i];
            t.fast = false;
            t.obs = 0.0f;
            t.missing = genotyping_data.is_missing(locus, ii);
            if (t.missing or
                (params.clone_sharing and !carried_clones[ii].empty()))
            {
                continue;
            }
            double q_pos = 0.0;
            double q_neg = 0.0;
            binary_per_allele_rates(ii, locus, q_pos, q_neg);
            egf.power_sum_salt_build(
                egf_salt[m_i], genotyping_data.get_observed_alleles(locus, ii),
                table, q_pos, q_neg, sample_law(ii));
            t.fast = egf_salt[m_i].valid;
        }
        return;
    }
    for (std::size_t m_i = 0; m_i < members.size(); ++m_i)
    {
        const int ii = members[m_i];
        auto &t = member_terms[m_i];
        t.fast = false;
        t.missing = genotyping_data.is_missing(locus, ii);
        if (t.missing)
        {
            continue;
        }
        const auto &latent = latent_genotypes_new[locus][ii];
        t.obs = obs_log_likelihood(ii, locus, latent);
        if (params.clone_sharing and !carried_clones[ii].empty())
        {
            continue;
        }
        t.has_bits = num_alleles <= 64;
        t.latent_bits = 0;
        if (t.has_bits)
        {
            for (const int a : latent)
            {
                t.latent_bits |= std::uint64_t{1} << a;
            }
        }
        t.fast = tp.lineage_coefficients(latent, table, sample_law(ii), t.coef,
                                         t.floor_d, t.top);
    }
}

void Chain::prepare_member_terms(int pop, int locus)
{
    prepare_member_terms_with(pop, locus, p_member_terms_, p_egf_salt_,
                              transmission_, egf_marginal_);
}

// After an accepted proposal on `allele`, members carrying it among other
// alleles have new renormalised frequencies and so new coefficients; the
// others keep theirs (a one-allele genotype renormalises to exactly 1).
void Chain::refresh_member_terms_with(
    int pop, int locus, int allele,
    std::vector<LocusMemberTerms> &member_terms,
    std::vector<EgfMarginal::PowerSumSalt> &egf_salt, TransmissionProcess &tp,
    EgfMarginal &egf) const
{
    const auto &members = samples_by_population_[pop];
    const auto &table = p[pop][locus];
    if (params.marginalize_latents)
    {
        for (std::size_t m_i = 0; m_i < members.size(); ++m_i)
        {
            auto &t = member_terms[m_i];
            if (!t.fast)
            {
                continue;
            }
            auto &cache = egf_salt[m_i];
            if (cache.prop_ready)
            {
                egf.power_sum_salt_commit(cache);
            }
            else
            {
                const int ii = members[m_i];
                double q_pos = 0.0;
                double q_neg = 0.0;
                binary_per_allele_rates(ii, locus, q_pos, q_neg);
                egf.power_sum_salt_build(
                    cache, genotyping_data.get_observed_alleles(locus, ii),
                    table, q_pos, q_neg, sample_law(ii));
                t.fast = cache.valid;
            }
        }
        return;
    }
    for (std::size_t m_i = 0; m_i < members.size(); ++m_i)
    {
        auto &t = member_terms[m_i];
        const int ii = members[m_i];
        const auto &latent = latent_genotypes_new[locus][ii];
        if (t.fast and latent.size() > 1 and t.carries(latent, allele))
        {
            t.fast = tp.lineage_coefficients(latent, table, sample_law(ii),
                                             t.coef, t.floor_d, t.top);
        }
    }
}

void Chain::refresh_member_terms(int pop, int locus, int allele)
{
    refresh_member_terms_with(pop, locus, allele, p_member_terms_, p_egf_salt_,
                              transmission_, egf_marginal_);
}

// Every member's transmission term under the proposed table, into its
// new_tx, as calculate_genotype_likelihood would compute it. A member
// whose latent genotype lacks the proposed allele, or is that allele
// alone, keeps its renormalised frequencies, so its term is its polynomial
// at the new latent mass; the rest are scored in full. Returns the change
// in the genotyping log likelihood, NaN if a term before or after is not
// finite (the running totals then have to count it).
double Chain::score_member_terms_with(
    int pop, int locus, int allele, std::vector<float> const &prev_p,
    std::vector<LocusMemberTerms> &member_terms,
    std::vector<EgfMarginal::PowerSumSalt> &egf_salt, TransmissionProcess &tp,
    EgfMarginal &egf, std::vector<int> &founder_buf,
    long long &tx_counter) const
{
    const auto &members = samples_by_population_[pop];
    const auto &table = p[pop][locus];
    const std::size_t num_loci = genotyping_data.num_loci;
    double change = 0.0;
    bool finite = true;
    if (params.marginalize_latents)
    {
        // Minimum total mass outside the moving allele required to compute the
        // SALT rescaling factor alpha = sum_new / sum_old without division by zero.
        constexpr double min_salt_complement_mass = 1e-9;
        double sum_old = 0.0;
        double sum_new = 0.0;
        const int k = static_cast<int>(table.size());
        for (int a = 0; a < k; ++a)
        {
            if (a != allele)
            {
                sum_old += static_cast<double>(prev_p[a]);
                sum_new += static_cast<double>(table[a]);
            }
        }
        const double alpha =
            sum_old > min_salt_complement_mass ? (sum_new / sum_old) : 0.0;
        const double new_p_allele = static_cast<double>(table[allele]);
        for (std::size_t m_i = 0; m_i < members.size(); ++m_i)
        {
            const int ii = members[m_i];
            auto &t = member_terms[m_i];
            if (t.missing)
            {
                continue;
            }
            float tx = std::numeric_limits<float>::quiet_NaN();
            if (t.fast)
            {
                const double val = egf.power_sum_salt_eval(
                    egf_salt[m_i], allele, new_p_allele, alpha);
                if (!std::isnan(val))
                {
                    ++tx_counter;
                    tx = static_cast<float>(val);
                }
            }
            if (std::isnan(tx))
            {
                tx = sample_transmission_with(ii, locus, table, tp, egf,
                                              founder_buf, tx_counter,
                                              &log_p[pop][locus]);
            }
            t.new_tx = tx;
            const float before = genotyping_llik_new[ii * num_loci + locus];
            const float after = tx;
            finite = finite and std::isfinite(before) and std::isfinite(after);
            change += static_cast<double>(after) - before;
        }
        return finite ? change : std::numeric_limits<double>::quiet_NaN();
    }
    for (std::size_t m_i = 0; m_i < members.size(); ++m_i)
    {
        const int ii = members[m_i];
        auto &t = member_terms[m_i];
        if (t.missing)
        {
            continue;
        }
        const auto &latent = latent_genotypes_new[locus][ii];
        float tx = std::numeric_limits<float>::quiet_NaN();
        if (t.fast and !(latent.size() > 1 and t.carries(latent, allele)))
        {
            float total = 0.0f;
            for (const int a : latent)
            {
                total += table[a];
            }
            if (total > 0.0f)
            {
                // Counted as a transmission evaluation for the label schedule's
                // cost model.
                ++tx_counter;
                tx = tp.log_from_coefficients(t.coef, t.floor_d, t.top, total);
            }
        }
        if (std::isnan(tx))
        {
            tx = sample_transmission_with(ii, locus, table, tp, egf,
                                          founder_buf, tx_counter,
                                          &log_p[pop][locus]);
        }
        t.new_tx = tx;
        const float before = genotyping_llik_new[ii * num_loci + locus];
        const float after = tx + t.obs;
        finite = finite and std::isfinite(before) and std::isfinite(after);
        change += static_cast<double>(after) - before;
    }
    return finite ? change : std::numeric_limits<double>::quiet_NaN();
}

double Chain::score_member_terms(int pop, int locus, int allele)
{
    return score_member_terms_with(pop, locus, allele, p_prev_, p_member_terms_,
                                   p_egf_salt_, transmission_, egf_marginal_,
                                   founder_scratch_, tx_evals_);
}

template <bool Parallel>
void Chain::write_member_terms_with(
    int pop, int locus, std::vector<LocusMemberTerms> const &member_terms)
{
    const auto &members = samples_by_population_[pop];
    const std::size_t num_loci = genotyping_data.num_loci;
    for (std::size_t m_i = 0; m_i < members.size(); ++m_i)
    {
        const auto &t = member_terms[m_i];
        if (!t.missing)
        {
            const std::size_t idx =
                static_cast<std::size_t>(members[m_i]) * num_loci + locus;
            if constexpr (!Parallel)
            {
                set_genotype_term(idx, t.new_tx, t.obs);
            }
            else
            {
                write_genotype_term_local(idx, t.new_tx, t.obs);
            }
        }
    }
}

template void Chain::write_member_terms_with<false>(
    int, int, std::vector<LocusMemberTerms> const &);
template void Chain::write_member_terms_with<true>(
    int, int, std::vector<LocusMemberTerms> const &);

// Write every member's scored term (score_member_terms) into the live
// terms and the running totals.
void Chain::write_member_terms(int pop, int locus)
{
    write_member_terms_with<false>(pop, locus, p_member_terms_);
}

template <typename Rng, bool Parallel>
void Chain::update_p_locus(
    int pop, int j, int iteration, Rng &rng, std::vector<double> &log_p_prop,
    std::vector<double> &log_p_prev, std::vector<float> &p_prev,
    std::vector<LocusMemberTerms> &member_terms,
    std::vector<EgfMarginal::PowerSumSalt> &egf_salt, TransmissionProcess &tp,
    EgfMarginal &egf, UrnFounderLaw &law, FamilyLawInputScratch &fi,
    std::vector<int> &founder_buf, long long &tx_counter)
{
    auto &log_p_pop = log_p[pop];
    auto &p_pop = p[pop];
    auto &p_prop_var_pop = p_prop_var[pop];
    auto &p_accept_pop = p_accept[pop];
    auto &p_attempt_pop = p_attempt[pop];
    const auto &members = samples_by_population_[pop];
    const std::size_t num_loci = genotyping_data.num_loci;

    prepare_member_terms_with(pop, j, member_terms, egf_salt, tp, egf);
    const int k = static_cast<int>(log_p_pop[j].size());
    int rep = k;
    while (--rep >= 0)
    {
        const int idx = rng.sample_random_int(0, k - 1);
        ++p_attempt_pop[j][idx];

        bool ok = false;
        const double logAdj = math_fast::propose_log_simplex_salt(
            log_p_pop[j], idx, p_prop_var_pop[j][idx], rng, log_p_prop, ok);
        if (!ok)
        {
            continue;
        }

        log_p_prev = log_p_pop[j];
        p_prev = p_pop[j];
        log_p_pop[j] = log_p_prop;
        sync_p_locus_from_log_p(pop, j);

        const double change =
            score_member_terms_with(pop, j, idx, p_prev, member_terms, egf_salt,
                                    tp, egf, founder_buf, tx_counter);

        double log_ratio = 0.0;
        bool written = false;
        double new_prior = 0.0;
        double new_p_prior_d = 0.0;
        float new_f_prior_f = 0.0f;

        if constexpr (!Parallel)
        {
            written = std::isnan(change);
            double new_llik = calc_new_likelihood() + change;
            if (written)
            {
                write_member_terms_with<false>(pop, j, member_terms);
                new_llik = calc_new_likelihood();
            }
            calculate_p_prior(pop, j);
            calculate_founder_prior(j, pop);
            new_prior = calc_new_prior();
            const double new_post =
                (!written and temper_obs_only_)
                    ? (accepted_tempered_llik() + change + new_prior)
                    : (tempered_llik(new_llik) + new_prior);
            log_ratio = new_post - get_posterior() + logAdj;
        }
        else
        {
            double d_llik = 0.0;
            if (!std::isnan(change))
            {
                d_llik = static_cast<double>(tx_temp()) * change;
            }
            else
            {
                LocalDelta llik_d;
                for (std::size_t m_i = 0; m_i < members.size(); ++m_i)
                {
                    const auto &t = member_terms[m_i];
                    if (t.missing)
                    {
                        continue;
                    }
                    const std::size_t gidx =
                        static_cast<std::size_t>(members[m_i]) * num_loci + j;
                    if (temper_obs_only_)
                    {
                        llik_d.add_term(genotyping_tx_part_old[gidx], t.new_tx);
                    }
                    else
                    {
                        llik_d.add_term(genotyping_llik_old[gidx],
                                        t.new_tx + t.obs);
                    }
                }
                d_llik = llik_d.delta(static_cast<double>(tx_temp()));
            }
            LocalDelta prior_d;
            if (uses_f_model())
            {
                new_p_prior_d = f_model_p_log_prior(pop, j);
                prior_d.add_term(p_prior_old[pop][j], new_p_prior_d);
            }
            if (params.clone_sharing)
            {
                new_f_prior_f = static_cast<float>(
                    founder_prior_for_pop_with(j, pop, law, fi));
                prior_d.add_term(founder_prior_old[j], new_f_prior_f);
            }
            log_ratio = combine_local_deltas(d_llik, prior_d.delta(1.0)) +
                        logAdj;
        }

        if (mh_reject_rng(rng, log_ratio))
        {
            log_p_pop[j] = log_p_prev;
            p_pop[j] = p_prev;
            if constexpr (!Parallel)
            {
                if (written)
                {
                    for (const int ii : members)
                    {
                        restore_genotype_likelihood(ii, j);
                    }
                }
                restore_p_prior(pop, j);
                restore_founder_prior(j);
            }
        }
        else
        {
            if constexpr (!Parallel)
            {
                if (!written)
                {
                    write_member_terms_with<false>(pop, j, member_terms);
                }
                accept_llik(calc_new_likelihood());
                prior = new_prior;
                for (const int ii : members)
                {
                    save_genotype_likelihood(ii, j);
                }
                refresh_member_terms_with(pop, j, idx, member_terms, egf_salt,
                                          tp, egf);
                save_p_prior(pop, j);
                save_founder_prior(j);
                keep_founder_terms(j);
            }
            else
            {
                write_member_terms_with<true>(pop, j, member_terms);
                for (const int ii : members)
                {
                    save_genotype_term_local(
                        static_cast<std::size_t>(ii) * num_loci + j);
                }
                refresh_member_terms_with(pop, j, idx, member_terms, egf_salt,
                                          tp, egf);
                if (uses_f_model())
                {
                    p_prior_new[pop][j] = p_prior_old[pop][j] = new_p_prior_d;
                }
                if (params.clone_sharing)
                {
                    founder_prior_new[j] = founder_prior_old[j] = new_f_prior_f;
                    keep_founder_terms(j);
                }
            }
            ++p_accept_pop[j][idx];
        }

        // don't start adapting until there are at least a few samples
        if (iteration < params.burnin and p_attempt_pop[j][idx] > 15)
        {
            const float acceptanceRate =
                (p_accept_pop[j][idx] + 1) / (float(p_attempt_pop[j][idx]) + 1);
            p_prop_var_pop[j][idx] +=
                (acceptanceRate - .23) /
                std::pow(p_attempt_pop[j][idx] + 1, .5);
            p_prop_var_pop[j][idx] = std::max(p_prop_var_pop[j][idx], .01f);
        }
    }
}

void Chain::update_p_for_population(int pop, int iteration)
{
    const auto &members = samples_by_population_[pop];

    if (members.empty() and uses_f_model())
    {
        draw_empty_population_from_prior(pop);
        // Its tables changed outside the indexed proposals.
        index_all_founder_terms();
        return;
    }

    const std::size_t num_loci = genotyping_data.num_loci;
    if (!use_parallel_kernels())
    {
        auto indices = std::vector<int>(num_loci);
        std::iota(indices.begin(), indices.end(), 0);
        sampler.shuffle_vec(indices);

        for (const auto j : indices)
        {
            update_p_locus<Sampler, false>(
                pop, j, iteration, sampler, log_p_prop_, log_p_prev_, p_prev_,
                p_member_terms_, p_egf_salt_, transmission_, egf_marginal_,
                urn_law, serial_family_inputs_, founder_scratch_, tx_evals_);
        }
    }
    else
    {
        ensure_worker_scratch();
        dispatch_parallel_for(num_loci, [&](std::size_t j, std::size_t tid) {
            auto &ws = worker_scratch_.slots[tid];
            moire_parallel::DetRng rng(
                chain_seed_, static_cast<std::uint64_t>(iteration),
                moire_parallel::DetMoveTag::UpdateP,
                static_cast<std::uint32_t>(pop) *
                        static_cast<std::uint32_t>(num_loci) +
                    static_cast<std::uint32_t>(j));
            update_p_locus<moire_parallel::DetRng, true>(
                pop, static_cast<int>(j), iteration, rng, ws.log_p_prop,
                ws.log_p_prev, ws.p_prev, ws.p_member_terms, ws.p_egf_salt,
                ws.transmission, ws.egf_marginal, ws.urn_law, ws.family_inputs,
                ws.founder_scratch, ws.tx_evals);
        });
        flush_worker_tx_evals();
        resync_totals();
    }
}

/*
 * The Gibbs pass scores every sample against every table, O(K L) per
 * sample, and is what makes a sweep grow with K. Between Gibbs passes the
 * labels move by a Metropolized step that proposes k' from the mixing
 * weights and evaluates the transmission term under k' alone, O(L) per
 * sample, so a sweep is flat in K. The proposal is the prior part of the
 * Gibbs conditional, so it cancels against the target and the acceptance
 * ratio is the likelihood ratio (and the COI prior ratio with
 * population_coi). Empty populations have pi_k near alpha / K and are
 * proposed as rarely as Gibbs would pick them; split-merge is what fills
 * them.
 */
namespace
{
// Cost of one observation-likelihood call relative to one transmission
// evaluation. The label passes are transmission evaluations plus one
// observation term per locus, so counting those gives their cost; the rest
// of the sweep carries about two transmission-equivalents of other work
// (latent-genotype proposals and their shuffles, priors) per evaluation it
// makes, so its count is scaled by other_work_factor. Calibrated against
// measured sweep times on 80 samples x 20 loci at K = 4 and 12, where the
// predicted Metropolized/Gibbs sweep-cost ratios then match the measured
// 0.91 and 0.74.
constexpr double obs_eval_cost = 0.25;
constexpr double other_work_factor = 3.0;
constexpr double schedule_ema_weight = 0.2;

void update_ema(double &avg, bool initialized, double value)
{
    avg = initialized
              ? (1 - schedule_ema_weight) * avg + schedule_ema_weight * value
              : value;
}
}  // namespace

int Chain::label_gibbs_interval_used() const
{
    if (params.num_populations == 1)
    {
        return 1;
    }
    if (params.fixed_labels)
    {
        return 0;
    }
    if (params.label_gibbs_auto)
    {
        return label_schedule_.use_mh ? label_mh_cadence : 1;
    }
    return std::max(1, params.label_gibbs_interval);
}

void Chain::decide_label_schedule()
{
    auto &sch = label_schedule_;
    if (sch.stage != LabelSchedule::Stage::Adapting)
    {
        return;
    }
    // When nothing switches under either kernel the labels are not what
    // limits mixing and the cheaper sweep should win; the floor makes the
    // comparison one of cost alone there.
    constexpr double floor = 1e-3;
    const double sg = std::max(sch.switches_gibbs, floor);
    const double sm = std::max(sch.switches_mh, floor);
    const double f = 1.0 / label_mh_cadence;
    // One unit keeps the velocities finite with no data at all.
    sch.velocity_gibbs = sg / (1 + sch.cost_other + sch.cost_gibbs);
    sch.velocity_mixed =
        (f * sg + (1 - f) * sm) /
        (1 + sch.cost_other + f * sch.cost_gibbs + (1 - f) * sch.cost_mh);
    // Hysteresis: 5% either way.
    const double margin = sch.use_mh ? 0.95 : 1.05;
    sch.use_mh = sch.velocity_mixed >= margin * sch.velocity_gibbs;
}

void Chain::update_z(int iteration, bool adapt_schedule)
{
    if (params.num_populations == 1 or params.fixed_labels)
    {
        return;
    }
    auto &sch = label_schedule_;
    if (params.label_gibbs_auto and !adapt_schedule)
    {
        sch.freeze();
    }

    bool run_gibbs;
    if (!params.label_gibbs_auto)
    {
        run_gibbs = params.label_gibbs_interval <= 1 or
                    iteration % params.label_gibbs_interval == 0;
    }
    else if (sch.use_mh)
    {
        run_gibbs = iteration % label_mh_cadence == 0;
    }
    else
    {
        // While on Gibbs during burn-in, one Metropolized pass in every
        // label_mh_cadence keeps its cost estimate current.
        run_gibbs = sch.stage == LabelSchedule::Stage::Frozen or
                    iteration % label_mh_cadence != label_mh_cadence / 2;
    }

    if (params.label_gibbs_auto)
    {
        // The sweep since the last label pass, less that pass, is the rest
        // of the sweep's cost.
        if (sch.has_sweep_mark)
        {
            update_ema(sch.cost_other, sch.has_other_stats,
                       other_work_factor *
                           static_cast<double>(tx_evals_ - sch.sweep_mark -
                                               sch.last_label_tx));
            sch.has_other_stats = true;
        }
        sch.sweep_mark = tx_evals_;
        sch.has_sweep_mark = true;
        sch.pass_switches_gibbs = 0.0;
        sch.pass_switches_mh = 0.0;
        sch.pass_obs_evals = 0;
    }

    if (run_gibbs)
    {
        update_z_gibbs(iteration);
    }
    else
    {
        update_z_mh(iteration);
    }

    if (params.label_gibbs_auto)
    {
        sch.last_label_tx = tx_evals_ - sch.sweep_mark;
        const double cost = sch.last_label_tx + obs_eval_cost * sch.pass_obs_evals;
        if (run_gibbs)
        {
            update_ema(sch.cost_gibbs, sch.has_gibbs_stats, cost);
            update_ema(sch.switches_gibbs, sch.has_gibbs_stats,
                       sch.pass_switches_gibbs);
            update_ema(sch.switches_mh, sch.has_gibbs_stats,
                       sch.pass_switches_mh);
            sch.has_gibbs_stats = true;
        }
        else
        {
            update_ema(sch.cost_mh, sch.has_mh_stats, cost);
            sch.has_mh_stats = true;
        }
        sch.advance_stage();
        if (run_gibbs and sch.stage == LabelSchedule::Stage::Adapting)
        {
            decide_label_schedule();
        }
    }
    index_samples_by_population();
    calculate_population_prior();
    population_prior_old = population_prior_new;
    if (use_parallel_kernels())
    {
        resync_totals();
    }
    else
    {
        accept_llik(calc_new_likelihood());
        prior = calc_new_prior();
    }
}

template <bool Parallel>
double Chain::label_log_prior_mode(int i, int k)
{
    double res = 0.0;
    for (const auto *param : population_parameters_)
    {
        if constexpr (!Parallel)
        {
            res += param->member_log_prior(*this, i, param->value(*this, k));
        }
        else
        {
            res += param->member_log_prior_const(*this, i, k);
        }
    }
    return res;
}

template <bool Parallel>
void Chain::commit_label_prior_mode(int i)
{
    for (const auto *param : population_parameters_)
    {
        if constexpr (!Parallel)
        {
            param->rescore_member(*this, i);
            param->save_member(*this, i);
        }
        else
        {
            param->commit_member_local(*this, i);
        }
    }
}

template <bool Parallel>
double Chain::label_mh_log_ratio_with(
    int i, int k_new, std::vector<float> &tx_row, std::vector<float> &obs_row,
    TransmissionProcess &tp, EgfMarginal &egf, std::vector<int> &founder_buf,
    long long &tx_counter, long long &obs_counter)
{
    const std::size_t num_loci = genotyping_data.num_loci;
    const int k = z[i];
    const std::size_t row_idx = static_cast<std::size_t>(i) * num_loci;
    double delta = 0.0;
    for (std::size_t j = 0; j < num_loci; ++j)
    {
        if (genotyping_data.is_missing(j, i))
        {
            tx_row[j] = 0.0f;
            obs_row[j] = 0.0f;
            continue;
        }
        if (temper_obs_only_)
        {
            obs_row[j] = genotyping_obs_part_new[row_idx + j];
            tx_row[j] = sample_transmission_with(
                i, static_cast<int>(j), p[k_new][j], tp, egf, founder_buf,
                tx_counter, &log_p[k_new][j]);
            delta += tx_row[j] - genotyping_tx_part_new[row_idx + j];
        }
        else
        {
            obs_row[j] = obs_log_likelihood(i, static_cast<int>(j),
                                            latent_genotypes_new[j][i]);
            ++obs_counter;
            tx_row[j] = sample_transmission_with(
                i, static_cast<int>(j), p[k_new][j], tp, egf, founder_buf,
                tx_counter, &log_p[k_new][j]);
            delta +=
                tx_row[j] - (genotyping_llik_new[row_idx + j] - obs_row[j]);
        }
    }
    return sample_temp(i) * delta + label_log_prior_mode<Parallel>(i, k_new) -
           label_log_prior_mode<Parallel>(i, k);
}

template <typename Rng, bool Parallel>
void Chain::update_z_mh_sample(int i, Rng &rng, std::vector<float> &tx_row,
                               std::vector<float> &obs_row,
                               TransmissionProcess &tp, EgfMarginal &egf,
                               std::vector<int> &founder_buf,
                               long long &tx_counter, ZSampleStats &stats)
{
    // A carrier moves with its clone group (update_clone_groups).
    if (carried_count(i) > 0)
    {
        return;
    }
    const std::size_t num_loci = genotyping_data.num_loci;
    if (tx_row.size() < num_loci)
    {
        tx_row.resize(num_loci);
    }
    if (obs_row.size() < num_loci)
    {
        obs_row.resize(num_loci);
    }
    const int k = z[i];
    const int k_new = rng.sample_categorical(pi);
    std::fill(membership[i].begin(), membership[i].end(), 0.0f);
    membership[i][k] = 1.0f;
    if (k_new == k)
    {
        return;
    }
    ++stats.attempts;

    const double lr = label_mh_log_ratio_with<Parallel>(
        i, k_new, tx_row, obs_row, tp, egf, founder_buf, tx_counter,
        stats.obs_evals);
    if (mh_reject_rng(rng, lr))
    {
        return;
    }
    ++stats.accepts;
    z[i] = k_new;
    membership[i][k] = 0.0f;
    membership[i][k_new] = 1.0f;
    const std::size_t row_idx = static_cast<std::size_t>(i) * num_loci;
    for (std::size_t j = 0; j < num_loci; ++j)
    {
        if constexpr (!Parallel)
        {
            set_genotype_term(row_idx + j, tx_row[j], obs_row[j]);
            save_genotype_likelihood(i, static_cast<int>(j));
        }
        else
        {
            write_genotype_term_local(row_idx + j, tx_row[j], obs_row[j]);
            save_genotype_term_local(row_idx + j);
        }
    }
    commit_label_prior_mode<Parallel>(i);
}

void Chain::update_z_mh(int iteration)
{
    const std::size_t n = genotyping_data.num_samples;
    if (!use_parallel_kernels())
    {
        ZSampleStats stats;
        for (std::size_t i = 0; i < n; ++i)
        {
            update_z_mh_sample<Sampler, false>(
                static_cast<int>(i), sampler, z_tx_scratch_[0], z_obs_scratch_,
                transmission_, egf_marginal_, founder_scratch_, tx_evals_,
                stats);
        }
        label_attempt += stats.attempts;
        label_accept += stats.accepts;
        label_schedule_.pass_obs_evals += stats.obs_evals;
    }
    else
    {
        for (const auto *param : population_parameters_)
        {
            param->prepare_member_prior(*this);
        }
        ensure_worker_scratch();
        z_stats_.assign(n, ZSampleStats{});
        const std::size_t num_loci = genotyping_data.num_loci;
        dispatch_parallel_for(n, [&](std::size_t i, std::size_t tid) {
            auto &ws = worker_scratch_.slots[tid];
            if (ws.z_tx_scratch.empty())
            {
                ws.z_tx_scratch.resize(1);
            }
            if (ws.z_tx_scratch[0].size() < num_loci)
            {
                ws.z_tx_scratch[0].resize(num_loci);
            }
            if (ws.z_obs_scratch.size() < num_loci)
            {
                ws.z_obs_scratch.resize(num_loci);
            }
            moire_parallel::DetRng rng(
                chain_seed_, static_cast<std::uint64_t>(iteration),
                moire_parallel::DetMoveTag::UpdateZMh,
                static_cast<std::uint32_t>(i));
            update_z_mh_sample<moire_parallel::DetRng, true>(
                static_cast<int>(i), rng, ws.z_tx_scratch[0], ws.z_obs_scratch,
                ws.transmission, ws.egf_marginal, ws.founder_scratch,
                ws.tx_evals, z_stats_[i]);
        });
        flush_worker_tx_evals();
        for (std::size_t i = 0; i < n; ++i)
        {
            label_attempt += z_stats_[i].attempts;
            label_accept += z_stats_[i].accepts;
            label_schedule_.pass_obs_evals += z_stats_[i].obs_evals;
        }
    }
}

double Chain::label_mh_log_ratio(int i, int k_new)
{
    return label_mh_log_ratio_with<false>(
        i, k_new, z_tx_scratch_[0], z_obs_scratch_, transmission_,
        egf_marginal_, founder_scratch_, tx_evals_,
        label_schedule_.pass_obs_evals);
}

double Chain::label_log_prior(int i, int k)
{
    return label_log_prior_mode<false>(i, k);
}

void Chain::commit_label_prior(int i)
{
    commit_label_prior_mode<false>(i);
}

template <typename Rng, bool Parallel>
void Chain::update_z_gibbs_sample(int i, Rng &rng,
                                  std::vector<std::vector<float>> &tx_scratch,
                                  std::vector<float> &obs_scratch,
                                  std::vector<float> &log_weights,
                                  TransmissionProcess &tp, EgfMarginal &egf,
                                  std::vector<int> &founder_buf,
                                  long long &tx_counter, ZSampleStats &stats)
{
    // A carrier moves with its clone group (update_clone_groups).
    if (carried_count(i) > 0)
    {
        return;
    }
    const int num_populations = params.num_populations;
    const std::size_t num_loci = genotyping_data.num_loci;
    if (static_cast<int>(tx_scratch.size()) < num_populations)
    {
        tx_scratch.resize(num_populations);
    }
    for (int k = 0; k < num_populations; ++k)
    {
        if (tx_scratch[k].size() < num_loci)
        {
            tx_scratch[k].resize(num_loci);
        }
    }
    if (obs_scratch.size() < num_loci)
    {
        obs_scratch.resize(num_loci);
    }
    log_weights.resize(num_populations);

    // Transmission term under every population's table; the observation
    // term does not depend on the label and is computed once.
    for (std::size_t j = 0; j < num_loci; ++j)
    {
        if (genotyping_data.is_missing(j, i))
        {
            obs_scratch[j] = 0.0f;
            for (int k = 0; k < num_populations; ++k)
            {
                tx_scratch[k][j] = 0.0f;
            }
            continue;
        }
        obs_scratch[j] = obs_log_likelihood(i, static_cast<int>(j),
                                            latent_genotypes_new[j][i]);
        ++stats.obs_evals;
        for (int k = 0; k < num_populations; ++k)
        {
            tx_scratch[k][j] = sample_transmission_with(
                i, static_cast<int>(j), p[k][j], tp, egf, founder_buf,
                tx_counter, &log_p[k][j]);
        }
    }

    for (int k = 0; k < num_populations; ++k)
    {
        float tx_sum = 0.0f;
        for (std::size_t j = 0; j < num_loci; ++j)
        {
            tx_sum += tx_scratch[k][j];
        }
        // Tempered target: only the likelihood is raised to temp.
        log_weights[k] = static_cast<float>(
            sample_temp(i) * tx_sum + log_pi[k] +
            label_log_prior_mode<Parallel>(i, k));
    }

    z[i] = rng.sample_categorical_log(log_weights, membership[i]);
    commit_label_prior_mode<Parallel>(i);
    if (params.label_gibbs_auto)
    {
        // From the state just left: a Gibbs pass switches with the
        // conditional mass off the label; a Metropolized pass proposes
        // k' ~ pi and accepts on the ratio of the weights less their
        // pi factors.
        const int zi = z[i];
        stats.sw_gibbs += 1.0 - membership[i][zi];
        const double base = static_cast<double>(log_weights[zi]) - log_pi[zi];
        for (int k = 0; k < num_populations; ++k)
        {
            if (k == zi)
            {
                continue;
            }
            const double lr =
                (static_cast<double>(log_weights[k]) - log_pi[k]) - base;
            if (std::isnan(lr))
            {
                continue;
            }
            stats.sw_mh += std::exp(log_pi[k]) * std::min(1.0, std::exp(lr));
        }
    }

    const std::size_t row_idx = static_cast<std::size_t>(i) * num_loci;
    for (std::size_t j = 0; j < num_loci; ++j)
    {
        if constexpr (!Parallel)
        {
            set_genotype_term(row_idx + j, tx_scratch[z[i]][j], obs_scratch[j]);
            save_genotype_likelihood(i, static_cast<int>(j));
        }
        else
        {
            write_genotype_term_local(row_idx + j, tx_scratch[z[i]][j],
                                      obs_scratch[j]);
            save_genotype_term_local(row_idx + j);
        }
    }
}

void Chain::update_z_gibbs(int iteration)
{
    const std::size_t n = genotyping_data.num_samples;
    if (!use_parallel_kernels())
    {
        ZSampleStats stats;
        for (std::size_t i = 0; i < n; ++i)
        {
            update_z_gibbs_sample<Sampler, false>(
                static_cast<int>(i), sampler, z_tx_scratch_, z_obs_scratch_,
                z_log_weights_, transmission_, egf_marginal_, founder_scratch_,
                tx_evals_, stats);
        }
        label_schedule_.pass_obs_evals += stats.obs_evals;
        label_schedule_.pass_switches_gibbs += stats.sw_gibbs;
        label_schedule_.pass_switches_mh += stats.sw_mh;
    }
    else
    {
        for (const auto *param : population_parameters_)
        {
            param->prepare_member_prior(*this);
        }
        ensure_worker_scratch();
        z_stats_.assign(n, ZSampleStats{});
        dispatch_parallel_for(n, [&](std::size_t i, std::size_t tid) {
            auto &ws = worker_scratch_.slots[tid];
            moire_parallel::DetRng rng(
                chain_seed_, static_cast<std::uint64_t>(iteration),
                moire_parallel::DetMoveTag::UpdateZGibbs,
                static_cast<std::uint32_t>(i));
            update_z_gibbs_sample<moire_parallel::DetRng, true>(
                static_cast<int>(i), rng, ws.z_tx_scratch, ws.z_obs_scratch,
                ws.z_log_weights, ws.transmission, ws.egf_marginal,
                ws.founder_scratch, ws.tx_evals, z_stats_[i]);
        });
        flush_worker_tx_evals();
        // Deterministic sequential reduction across samples 0..N-1.
        for (std::size_t i = 0; i < n; ++i)
        {
            label_schedule_.pass_obs_evals += z_stats_[i].obs_evals;
            label_schedule_.pass_switches_gibbs += z_stats_[i].sw_gibbs;
            label_schedule_.pass_switches_mh += z_stats_[i].sw_mh;
        }
    }
}

void Chain::update_pi(int iteration)
{
    const int num_populations = params.num_populations;
    if (num_populations == 1 or params.fixed_labels)
    {
        return;
    }

    std::vector<double> shape(num_populations);
    for (int k = 0; k < num_populations; ++k)
    {
        shape[k] = static_cast<double>(params.population_concentration[k]) +
                   static_cast<double>(samples_by_population_[k].size());
    }
    sampler.sample_log_dirichlet(shape, log_pi);
    sync_pi_from_log_pi();

    calculate_population_prior();
    population_prior_old = population_prior_new;
    prior = calc_new_prior();
}

void Chain::update_drift(int iteration)
{
    if (!uses_f_model())
    {
        return;
    }
    if (params.freq_use_nuts)
    {
        update_drift_nuts(iteration);
        return;
    }
    const std::size_t num_loci = genotyping_data.num_loci;

    for (int pop = 0; pop < params.num_populations; ++pop)
    {
        if (samples_by_population_[pop].empty())
        {
            // Redrawn from the prior with the tables in update_p.
            continue;
        }
        const auto prop_adj = sampler.sample_constrained(
            drift[pop], drift_var[pop], min_drift, params.max_population_drift);
        const float prop_drift = std::get<0>(prop_adj);
        const float adj = std::get<1>(prop_adj);
        if (!(prop_drift > 1e-32 && prop_drift < 1.0f))
        {
            continue;
        }

        const float prev_drift = drift[pop];
        drift[pop] = prop_drift;
        calculate_drift_prior(pop);
        for (std::size_t j = 0; j < num_loci; ++j)
        {
            calculate_p_prior(pop, j);
        }

        const double new_prior = calc_new_prior();
        if (mh_reject(new_prior - prior + adj))
        {
            drift[pop] = prev_drift;
            f_model_prior_total_.set(drift_prior_new, pop,
                                     drift_prior_old[pop]);
            for (std::size_t j = 0; j < num_loci; ++j)
            {
                restore_p_prior(pop, j);
            }
        }
        else
        {
            prior = new_prior;
            drift_prior_old[pop] = drift_prior_new[pop];
            for (std::size_t j = 0; j < num_loci; ++j)
            {
                save_p_prior(pop, j);
            }
            ++drift_accept[pop];
        }

        if (iteration < params.burnin and iteration > 15)
        {
            const float acceptanceRate = drift_accept[pop] / float(iteration);
            const float update =
                (acceptanceRate - .23) / std::pow(iteration + 1, .5);
            drift_var[pop] = std::max(drift_var[pop] + update, .01f);
        }
    }
}

/*
 * Split-merge move on the labels, after Jain and Neal (2007) with the
 * sequential allocation of Dahl (2003), adapted to a finite mixture with
 * explicit mixing weights and tables that have no conjugate update.
 *
 * Draw an ordered pair of distinct samples (i, j). If they share a label k,
 * propose a split: i stays in k, j moves to an empty population k2, and the
 * other members of k are allocated one at a time, in a random order, to k
 * or k2 with probability proportional to (members so far) x exp(tempered
 * transmission log-likelihood under a table built from the members so far).
 * Otherwise propose merging j's population k2 into i's population k.
 *
 * Labels are proposed jointly with the parameters that depend on them, so
 * the move is one MH step on the full state: new tables for the populations
 * whose membership changed, drawn from Dirichlet(theta p_anc + effective
 * allele counts of the proposed members, bounded below; see
 * table_proposal_shape); on a merge, the emptied
 * population's drift and tables from the prior, and on a split a fresh drift
 * for k2 from the prior; and mixing weights from Dirichlet(concentration +
 * proposed counts). Each density is evaluated in both directions. The random
 * allocation order is an auxiliary variable whose distribution is the same
 * from either end of the move, so one order serves both directions.
 */
void Chain::update_split_merge(int iteration)
{
    const int num_populations = params.num_populations;
    const int num_samples = static_cast<int>(genotyping_data.num_samples);
    if (num_populations == 1 or num_samples < 2 or params.fixed_labels)
    {
        return;
    }
    const int i = sampler.sample_random_int(0, num_samples - 1);
    int j = sampler.sample_random_int(0, num_samples - 2);
    if (j >= i)
    {
        ++j;
    }
    if (z[i] == z[j])
    {
        propose_split(i, j);
    }
    else
    {
        propose_merge(i, j);
    }
}

Chain::Tables Chain::effective_allele_counts(std::vector<int> const &samples) const
{
    Tables counts(genotyping_data.num_loci);
    for (std::size_t l = 0; l < genotyping_data.num_loci; ++l)
    {
        counts[l].assign(genotyping_data.num_alleles[l], 0.0f);
    }
    std::vector<int> clones;
    for (const int s : samples)
    {
        add_effective_alleles(counts, s);
        if (params.clone_sharing)
        {
            for (const int c : carried_clones[s])
            {
                if (std::find(clones.begin(), clones.end(), c) == clones.end())
                {
                    clones.push_back(c);
                }
            }
        }
    }
    add_founder_alleles(counts, clones);
    return counts;
}

void Chain::add_founder_alleles(Tables &counts, std::vector<int> const &clones) const
{
    for (const int c : clones)
    {
        for (std::size_t l = 0; l < counts.size(); ++l)
        {
            counts[l][clone_founders[c][l]] += 1.0f;
        }
    }
}

/*
 * The transmission likelihood of a latent allele set S under COI m is close
 * to (sum of p over S)^m, so a sample acts like m draws spread over S; with
 * relatedness r, only 1 + (m - 1)(1 - r) of them are independent. Spreading
 * that over the latent alleles gives the count that makes
 * Dirichlet(theta p_anc + counts) a near-conjugate approximation to the
 * conditional of a population's table given its members. Presence counts
 * (one per observed allele) are off by the COI and miscentre the proposal.
 */
void Chain::add_effective_alleles(Tables &counts, int sample) const
{
    // A shared clone is one draw from its population's table, its founders,
    // however many samples carry it, so a carrier counts only its other
    // strains here and effective_allele_counts adds the founders once.
    // Counting the clone's strain in every carrier pulled split-merge's
    // tables towards clone alleles and sharpened them, and its splits went
    // unaccepted even between well-separated populations.
    const int carried = carried_count(sample);
    const int fresh = m[sample] - carried;
    // The law's mean over the strains that are not clones. Computed in
    // float on the relatedness path, which is what LineageLaw::effective_coi
    // does in double; keeping the float form here holds master's draws, and
    // the two agree to rounding. With a clone carried, the first lineage is
    // a clone's, so every other strain adds one with probability 1 - r.
    float effective_coi = static_cast<float>(fresh);
    if (params.co_transmission)
    {
        effective_coi = static_cast<float>(sample_law(sample).effective_coi());
    }
    else if (fresh <= 0)
    {
        effective_coi = 0.0f;
    }
    else if (params.allow_relatedness)
    {
        effective_coi =
            carried > 0 ? effective_coi * (1.0f - r[sample])
                        : 1.0f + (effective_coi - 1.0f) * (1.0f - r[sample]);
    }
    for (std::size_t l = 0; l < genotyping_data.num_loci; ++l)
    {
        if (genotyping_data.is_missing(l, sample))
        {
            continue;
        }
        if (params.marginalize_latents)
        {
            const auto &obs = genotyping_data.get_observed_alleles(l, sample);
            int n_obs = 0;
            for (const int call : obs)
            {
                n_obs += (call & 1);
            }
            if (n_obs == 0)
            {
                continue;
            }
            const float share = effective_coi / static_cast<float>(n_obs);
            for (std::size_t a = 0; a < obs.size(); ++a)
            {
                if (obs[a] & 1)
                {
                    counts[l][a] += share;
                }
            }
            continue;
        }
        const auto &latent = latent_genotypes_new[l][sample];
        if (latent.empty())
        {
            continue;
        }
        const float share = effective_coi / static_cast<float>(latent.size());
        for (const int a : latent)
        {
            counts[l][a] += share;
        }
    }
}

namespace
{
constexpr double min_proposal_concentration = 0.5;
}

Chain::LogTables Chain::table_proposal_shape(Tables const &counts,
                                             float theta) const
{
    LogTables shape(counts.size());
    const double theta_d = static_cast<double>(theta);
    const double offset_d = static_cast<double>(params.ancestral_offset);
    for (std::size_t l = 0; l < counts.size(); ++l)
    {
        shape[l].resize(counts[l].size());
        for (std::size_t a = 0; a < counts[l].size(); ++a)
        {
            // offset + theta p_anc + counts is the conjugate conditional of the
            // table were the strains' alleles observed, so it is the closest
            // cheap approximation to the true conditional. Keeping the proposal
            // concentration at least 0.5 avoids proposing extreme tails while
            // staying below 1 so near-zero frequencies on merge remain well
            // supported.
            shape[l][a] = std::max(
                offset_d + theta_d * std::exp(log_p_anc[l][a]) +
                    static_cast<double>(counts[l][a]),
                min_proposal_concentration);
        }
    }
    return shape;
}

Chain::LogTables Chain::sample_log_tables(LogTables const &shape)
{
    LogTables tables(shape.size());
    for (std::size_t l = 0; l < shape.size(); ++l)
    {
        sampler.sample_log_dirichlet(shape[l], tables[l]);
    }
    return tables;
}

double Chain::log_tables_density(LogTables const &log_tables,
                                 LogTables const &shape) const
{
    double res = 0.0;
    for (std::size_t l = 0; l < shape.size(); ++l)
    {
        res += math_fast::dirichlet_log_prior_from_log_p(log_tables[l], shape[l]);
    }
    return res;
}

Chain::AllocationUnits Chain::allocation_units() const
{
    const int num_samples = static_cast<int>(genotyping_data.num_samples);
    AllocationUnits units;
    units.of.assign(num_samples, -1);
    if (!params.clone_sharing)
    {
        units.samples.resize(num_samples);
        units.clones.resize(num_samples);
        for (int i = 0; i < num_samples; ++i)
        {
            units.samples[i] = {i};
            units.of[i] = i;
        }
        return units;
    }
    const std::vector<CloneGroup> groups = find_clone_groups();
    std::vector<int> group_of(num_samples, -1);
    for (std::size_t g = 0; g < groups.size(); ++g)
    {
        for (const int i : groups[g].samples)
        {
            group_of[i] = static_cast<int>(g);
        }
    }
    for (int i = 0; i < num_samples; ++i)
    {
        if (units.of[i] >= 0)
        {
            continue;
        }
        const int u = static_cast<int>(units.samples.size());
        if (group_of[i] < 0)
        {
            units.samples.push_back({i});
            units.clones.emplace_back();
        }
        else
        {
            units.samples.push_back(groups[group_of[i]].samples);
            units.clones.push_back(groups[group_of[i]].clones);
        }
        for (const int s : units.samples[u])
        {
            units.of[s] = u;
        }
    }
    return units;
}

std::vector<int> Chain::units_among(AllocationUnits const &units,
                                    std::vector<int> const &members,
                                    int skip_a, int skip_b)
{
    std::vector<int> res;
    res.reserve(members.size());
    for (const int s : members)
    {
        const int u = units.of[s];
        // A unit is listed at its first member, which is the first sample
        // of a unit when members are in sample order, and any member when
        // units are single samples.
        if (u == skip_a or u == skip_b or
            std::find(res.begin(), res.end(), u) != res.end())
        {
            continue;
        }
        res.push_back(u);
    }
    return res;
}

float Chain::unit_tempered_transmission_llik(AllocationUnits const &units,
                                             int unit, Tables const &tables)
{
    float res = 0.0f;
    for (const int s : units.samples[unit])
    {
        res += transmission_llik(s, tables);
    }
    return tx_temp() * res;
}

float Chain::unit_founder_log_prior(AllocationUnits const &units, int unit,
                                    Tables const &tables)
{
    float res = 0.0f;
    if (params.clone_families)
    {
        // A unit holds its families whole: each family's founders with
        // the family founders summed out.
        std::vector<int> families;
        for (const int c : units.clones[unit])
        {
            const int f = clones_[c].family;
            if (f != no_family and
                std::find(families.begin(), families.end(), f) == families.end())
            {
                families.push_back(f);
            }
        }
        std::vector<int> members;
        for (const int f : families)
        {
            members.clear();
            for (const int c : units.clones[unit])
            {
                if (clones_[c].family == f)
                {
                    members.push_back(c);
                }
            }
            for (std::size_t l = 0; l < tables.size(); ++l)
            {
                res += static_cast<float>(family_locus_log_mass(
                    f, tables[l], members, -1, static_cast<int>(l), nullptr));
            }
        }
    }
    // Clones in no family: without families every clone, with them those
    // carried once.
    for (const int c : units.clones[unit])
    {
        if (in_family(c))
        {
            continue;
        }
        for (std::size_t l = 0; l < tables.size(); ++l)
        {
            res += std::log(tables[l][clone_founders[c][l]]);
        }
    }
    return res;
}

float Chain::transmission_llik(int sample, Tables const &tables)
{
    float res = 0.0f;
    for (std::size_t l = 0; l < genotyping_data.num_loci; ++l)
    {
        if (genotyping_data.is_missing(l, sample))
        {
            continue;
        }
        res += sample_transmission(sample, l, tables[l]);
    }
    return res;
}

namespace
{
// Normalised count-based table 1 + theta p_anc + counts, the predictive the
// sequential allocation scores samples against. The added one smooths the
// predictive for alleles the members so far do not carry; it is not the
// table proposal's shape (table_proposal_shape), and being used identically
// in both directions of the move it is free to differ.
void build_count_table(std::vector<std::vector<float>> const &counts,
                       std::vector<std::vector<float>> const &p_anc, float theta,
                       std::vector<std::vector<float>> &out)
{
    for (std::size_t l = 0; l < counts.size(); ++l)
    {
        out[l].resize(counts[l].size());
        float total = 0.0f;
        for (std::size_t a = 0; a < counts[l].size(); ++a)
        {
            out[l][a] = 1.0f + theta * p_anc[l][a] + counts[l][a];
            total += out[l][a];
        }
        for (float &v : out[l])
        {
            v /= total;
        }
    }
}
}  // namespace

float Chain::sequential_allocation(int k, int k2, float theta_k, float theta_k2,
                                   AllocationUnits const &units, int anchor_k,
                                   int anchor_k2, std::vector<int> const &others,
                                   std::vector<int> &labels, bool sample)
{
    Tables counts_k = effective_allele_counts(units.samples[anchor_k]);
    Tables counts_k2 = effective_allele_counts(units.samples[anchor_k2]);
    // Samples allocated so far, as the mixing weights count them.
    int n_k = static_cast<int>(units.samples[anchor_k].size());
    int n_k2 = static_cast<int>(units.samples[anchor_k2].size());
    Tables table_k(genotyping_data.num_loci);
    Tables table_k2(genotyping_data.num_loci);
    if (sample)
    {
        labels.assign(others.size(), k);
    }

    float log_q = 0.0f;
    for (std::size_t idx = 0; idx < others.size(); ++idx)
    {
        const int u = others[idx];
        build_count_table(counts_k, p_anc, theta_k, table_k);
        build_count_table(counts_k2, p_anc, theta_k2, table_k2);
        float lw_k = std::log(static_cast<float>(n_k)) +
                     unit_tempered_transmission_llik(units, u, table_k);
        float lw_k2 = std::log(static_cast<float>(n_k2)) +
                      unit_tempered_transmission_llik(units, u, table_k2);
        if (!units.clones[u].empty())
        {
            lw_k += unit_founder_log_prior(units, u, table_k);
            lw_k2 += unit_founder_log_prior(units, u, table_k2);
        }
        const float mx = std::max(lw_k, lw_k2);
        const float w_k = std::exp(lw_k - mx);
        const float w_k2 = std::exp(lw_k2 - mx);
        const float prob_k = w_k / (w_k + w_k2);

        if (sample)
        {
            labels[idx] = sampler.sample_unif() < prob_k ? k : k2;
        }
        const int size = static_cast<int>(units.samples[u].size());
        if (labels[idx] == k)
        {
            log_q += std::log(prob_k);
            for (const int s : units.samples[u])
            {
                add_effective_alleles(counts_k, s);
            }
            add_founder_alleles(counts_k, units.clones[u]);
            n_k += size;
        }
        else
        {
            log_q += std::log(1.0f - prob_k);
            for (const int s : units.samples[u])
            {
                add_effective_alleles(counts_k2, s);
            }
            add_founder_alleles(counts_k2, units.clones[u]);
            n_k2 += size;
        }
    }
    return log_q;
}

std::vector<int> Chain::population_counts() const
{
    std::vector<int> counts(params.num_populations);
    for (int k = 0; k < params.num_populations; ++k)
    {
        counts[k] = static_cast<int>(samples_by_population_[k].size());
    }
    return counts;
}

std::vector<double> Chain::pi_proposal_shape(
    std::vector<int> const &counts) const
{
    std::vector<double> shape(params.population_concentration.size());
    for (std::size_t k = 0; k < shape.size(); ++k)
    {
        shape[k] = static_cast<double>(params.population_concentration[k]) +
                   static_cast<double>(counts[k]);
    }
    return shape;
}

double Chain::log_pi_proposal_density(std::vector<double> const &log_pi_value,
                                      std::vector<int> const &counts) const
{
    return math_fast::dirichlet_log_prior_from_log_p(log_pi_value,
                                                     pi_proposal_shape(counts));
}

void Chain::propose_split(int i, int j)
{
    const AllocationUnits units = allocation_units();
    const int unit_i = units.of[i];
    const int unit_j = units.of[j];
    // One clone group cannot be split.
    if (unit_i == unit_j)
    {
        return;
    }
    const int k = z[i];
    std::vector<int> empties;
    for (int kk = 0; kk < params.num_populations; ++kk)
    {
        if (samples_by_population_[kk].empty())
        {
            empties.push_back(kk);
        }
    }
    if (empties.empty())
    {
        ++split_blocked;
        return;
    }
    ++split_attempt;
    const int k2 =
        empties[sampler.sample_random_int(0, static_cast<int>(empties.size()) - 1)];

    const std::vector<int> members = samples_by_population_[k];
    std::vector<int> others = units_among(units, members, unit_i, unit_j);
    sampler.shuffle_vec(others);

    const float theta_k = drift_to_theta(drift[k]);
    const float drift_k2_new = sampler.sample_beta_truncated(
        drift_a, drift_b, min_drift, params.max_population_drift);
    const float theta_k2 = drift_to_theta(drift_k2_new);

    std::vector<int> other_labels;
    const float log_q_alloc = sequential_allocation(
        k, k2, theta_k, theta_k2, units, unit_i, unit_j, others, other_labels,
        true);

    // Proposed membership of the two populations.
    std::vector<int> new_labels(members.size(), k);
    std::vector<int> set_k = units.samples[unit_i];
    std::vector<int> set_k2 = units.samples[unit_j];
    for (std::size_t idx = 0; idx < others.size(); ++idx)
    {
        auto &set = other_labels[idx] == k ? set_k : set_k2;
        set.insert(set.end(), units.samples[others[idx]].begin(),
                   units.samples[others[idx]].end());
    }
    for (std::size_t idx = 0; idx < members.size(); ++idx)
    {
        const int s = members[idx];
        if (std::find(set_k2.begin(), set_k2.end(), s) != set_k2.end())
        {
            new_labels[idx] = k2;
        }
    }

    // Tables for both populations from their proposed members.
    const LogTables shape_k =
        table_proposal_shape(effective_allele_counts(set_k), theta_k);
    const LogTables shape_k2 =
        table_proposal_shape(effective_allele_counts(set_k2), theta_k2);
    LogTables log_p_k_new = sample_log_tables(shape_k);
    LogTables log_p_k2_new = sample_log_tables(shape_k2);

    // Mixing weights from the proposed counts.
    std::vector<int> counts_old = population_counts();
    std::vector<int> counts_new = counts_old;
    counts_new[k] = static_cast<int>(set_k.size());
    counts_new[k2] = static_cast<int>(set_k2.size());
    std::vector<double> log_pi_new =
        sampler.sample_log_dirichlet(pi_proposal_shape(counts_new));

    double log_q_forward =
        -std::log(static_cast<double>(empties.size())) +
        static_cast<double>(log_q_alloc) +
        static_cast<double>(log_drift_density(drift_k2_new, drift_a, drift_b)) +
        log_tables_density(log_p_k_new, shape_k) +
        log_tables_density(log_p_k2_new, shape_k2) +
        log_pi_proposal_density(log_pi_new, counts_new);

    // Each population parameter for k2 from its conditional given k2's
    // proposed members; the reverse merge redraws it from the prior.
    std::vector<float> params_k2_new(population_parameters_.size());
    for (std::size_t q = 0; q < population_parameters_.size(); ++q)
    {
        const auto *param = population_parameters_[q];
        params_k2_new[q] = param->draw(*this, set_k2);
        log_q_forward += param->log_density(*this, params_k2_new[q], set_k2) -
                         param->log_density(*this, param->value(*this, k2), {});
    }

    // Reverse: merge k2 back into k. It proposes k's table from the merged
    // members and the emptied k2's drift and tables from the prior, whose
    // densities at the current values are the stored prior terms.
    const LogTables shape_merged =
        table_proposal_shape(effective_allele_counts(members), theta_k);
    double prior_k2_old = static_cast<double>(drift_prior_new[k2]);
    for (std::size_t l = 0; l < genotyping_data.num_loci; ++l)
    {
        prior_k2_old += f_model_p_log_prior(k2, static_cast<int>(l));
    }
    const double log_q_reverse = log_tables_density(log_p[k], shape_merged) +
                                 prior_k2_old +
                                 log_pi_proposal_density(log_pi, counts_old);

    if (accept_split_merge(k, k2, members, new_labels, std::move(log_p_k_new),
                           std::move(log_p_k2_new), drift_k2_new, params_k2_new,
                           std::move(log_pi_new),
                           log_q_reverse - log_q_forward))
    {
        ++split_accept;
    }
}

void Chain::propose_merge(int i, int j)
{
    const AllocationUnits units = allocation_units();
    const int k = z[i];
    const int k2 = z[j];
    ++merge_attempt;

    const std::vector<int> set_k = samples_by_population_[k];
    const std::vector<int> set_k2 = samples_by_population_[k2];
    std::vector<int> merged(set_k);
    merged.insert(merged.end(), set_k2.begin(), set_k2.end());

    const float theta_k = drift_to_theta(drift[k]);

    // Forward: k's table from the merged members; k2 emptied and redrawn
    // from the prior; weights from the merged counts.
    const LogTables shape_merged =
        table_proposal_shape(effective_allele_counts(merged), theta_k);
    LogTables log_p_k_new = sample_log_tables(shape_merged);
    const float drift_k2_new = sampler.sample_beta_truncated(
        drift_a, drift_b, min_drift, params.max_population_drift);
    const double theta_k2_new = static_cast<double>(drift_to_theta(drift_k2_new));
    LogTables log_p_k2_new(genotyping_data.num_loci);
    double log_q_k2_prior = 0.0;
    for (std::size_t l = 0; l < genotyping_data.num_loci; ++l)
    {
        sample_f_model_log_p_locus(theta_k2_new, static_cast<int>(l),
                                   log_p_k2_new[l]);
        log_q_k2_prior += math_fast::f_model_dirichlet_log_prior(
            log_p_k2_new[l], log_p_anc[l], theta_k2_new,
            static_cast<double>(params.ancestral_offset));
    }

    std::vector<int> counts_old = population_counts();
    std::vector<int> counts_new = counts_old;
    counts_new[k] = static_cast<int>(merged.size());
    counts_new[k2] = 0;
    std::vector<double> log_pi_new =
        sampler.sample_log_dirichlet(pi_proposal_shape(counts_new));

    double log_q_forward =
        log_tables_density(log_p_k_new, shape_merged) +
        static_cast<double>(log_drift_density(drift_k2_new, drift_a, drift_b)) +
        log_q_k2_prior +
        log_pi_proposal_density(log_pi_new, counts_new);

    // Each population parameter for the emptied k2 from the prior; the
    // reverse split would draw it from its conditional given k2's current
    // members.
    std::vector<float> params_k2_new(population_parameters_.size());
    for (std::size_t q = 0; q < population_parameters_.size(); ++q)
    {
        const auto *param = population_parameters_[q];
        params_k2_new[q] = param->draw(*this, {});
        log_q_forward += param->log_density(*this, params_k2_new[q], {}) -
                         param->log_density(*this, param->value(*this, k2), set_k2);
    }

    // Reverse: split the merged population with anchors i (stays) and j
    // (moves to k2), k2 chosen among the empties of the merged state, the
    // other members allocated to reproduce the current labels, k's and k2's
    // tables from their current members, k2's drift from the prior.
    int empties_after = 1;
    for (int kk = 0; kk < params.num_populations; ++kk)
    {
        if (kk != k2 and samples_by_population_[kk].empty())
        {
            ++empties_after;
        }
    }
    std::vector<int> others =
        units_among(units, merged, units.of[i], units.of[j]);
    std::vector<int> current_labels;
    sampler.shuffle_vec(others);
    current_labels.reserve(others.size());
    for (const int u : others)
    {
        current_labels.push_back(z[units.samples[u][0]]);
    }
    const float theta_k2_old = drift_to_theta(drift[k2]);
    const float log_q_alloc =
        sequential_allocation(k, k2, theta_k, theta_k2_old, units, units.of[i],
                              units.of[j], others, current_labels, false);

    const LogTables shape_k_old =
        table_proposal_shape(effective_allele_counts(set_k), theta_k);
    const LogTables shape_k2_old =
        table_proposal_shape(effective_allele_counts(set_k2), theta_k2_old);

    const double log_q_reverse =
        -std::log(static_cast<double>(empties_after)) +
        static_cast<double>(log_q_alloc) +
        static_cast<double>(log_drift_density(drift[k2], drift_a, drift_b)) +
        log_tables_density(log_p[k], shape_k_old) +
        log_tables_density(log_p[k2], shape_k2_old) +
        log_pi_proposal_density(log_pi, counts_old);

    std::vector<int> new_labels(merged.size(), k);
    if (accept_split_merge(k, k2, merged, new_labels, std::move(log_p_k_new),
                           std::move(log_p_k2_new), drift_k2_new, params_k2_new,
                           std::move(log_pi_new),
                           log_q_reverse - log_q_forward))
    {
        ++merge_accept;
    }
}

bool Chain::accept_split_merge(int k, int k2, std::vector<int> const &affected,
                               std::vector<int> const &new_labels,
                               LogTables log_p_k_new, LogTables log_p_k2_new,
                               float drift_k2_new,
                               std::vector<float> const &params_k2_new,
                               std::vector<double> log_pi_new,
                               double log_q_ratio, CloneState *clones_before)
{
    const std::size_t num_loci = genotyping_data.num_loci;

    // Save what the proposal touches.
    std::vector<int> old_labels(affected.size());
    for (std::size_t idx = 0; idx < affected.size(); ++idx)
    {
        old_labels[idx] = z[affected[idx]];
    }
    LogTables log_p_k_old = std::move(log_p[k]);
    LogTables log_p_k2_old = std::move(log_p[k2]);
    const float drift_k2_old = drift[k2];
    std::vector<float> params_k2_old(population_parameters_.size());
    for (std::size_t q = 0; q < population_parameters_.size(); ++q)
    {
        params_k2_old[q] = population_parameters_[q]->value(*this, k2);
    }
    std::vector<double> log_pi_old = std::move(log_pi);

    // Apply.
    for (std::size_t idx = 0; idx < affected.size(); ++idx)
    {
        z[affected[idx]] = new_labels[idx];
    }
    log_p[k] = std::move(log_p_k_new);
    log_p[k2] = std::move(log_p_k2_new);
    sync_p_pop_from_log_p(k);
    sync_p_pop_from_log_p(k2);
    drift[k2] = drift_k2_new;
    for (std::size_t q = 0; q < population_parameters_.size(); ++q)
    {
        population_parameters_[q]->set(*this, k2, params_k2_new[q]);
    }
    log_pi = std::move(log_pi_new);
    sync_pi_from_log_pi();
    index_samples_by_population();
    // Clones go with their carriers, and their founders become draws from
    // the new tables.
    if (params.clone_sharing)
    {
        index_clone_populations();
        index_family_populations();
        for (std::size_t l = 0; l < num_loci; ++l)
        {
            calculate_founder_prior(static_cast<int>(l));
        }
    }
    if (clones_before != nullptr)
    {
        calculate_clone_hyper_prior();
        for (const int s : affected)
        {
            calculate_clone_slot_prior(s);
        }
    }

    for (const int s : affected)
    {
        for (std::size_t l = 0; l < num_loci; ++l)
        {
            calculate_genotype_likelihood(s, l);
        }
        for (const auto *param : population_parameters_)
        {
            param->rescore_member(*this, s);
        }
    }
    for (const auto *param : population_parameters_)
    {
        param->rescore_hyper(*this, k2);
    }
    for (std::size_t l = 0; l < num_loci; ++l)
    {
        calculate_p_prior(k, l);
        calculate_p_prior(k2, l);
    }
    calculate_drift_prior(k2);
    calculate_population_prior();

    const double new_llik = calc_new_likelihood();
    const double new_prior = calc_new_prior();
    const double log_ratio =
        tempered_llik_change(new_llik) + (new_prior - prior) + log_q_ratio;
    last_split_merge_log_ratio_ = static_cast<float>(log_ratio);

    if (!force_accept_ and mh_reject(log_ratio))
    {
        for (std::size_t idx = 0; idx < affected.size(); ++idx)
        {
            z[affected[idx]] = old_labels[idx];
        }
        log_p[k] = std::move(log_p_k_old);
        log_p[k2] = std::move(log_p_k2_old);
        sync_p_pop_from_log_p(k);
        sync_p_pop_from_log_p(k2);
        drift[k2] = drift_k2_old;
        for (std::size_t q = 0; q < population_parameters_.size(); ++q)
        {
            population_parameters_[q]->set(*this, k2, params_k2_old[q]);
        }
        log_pi = std::move(log_pi_old);
        sync_pi_from_log_pi();
        index_samples_by_population();
        if (clones_before != nullptr)
        {
            restore_clone_state(std::move(*clones_before));
            calculate_clone_hyper_prior();
            for (const int s : affected)
            {
                restore_clone_slot_prior(s);
            }
        }
        if (params.clone_sharing)
        {
            index_clone_populations();
            index_family_populations();
            for (std::size_t l = 0; l < num_loci; ++l)
            {
                restore_founder_prior(static_cast<int>(l));
            }
        }
        for (const int s : affected)
        {
            for (std::size_t l = 0; l < num_loci; ++l)
            {
                restore_genotype_likelihood(s, l);
            }
            for (const auto *param : population_parameters_)
            {
                param->restore_member(*this, s);
            }
        }
        for (const auto *param : population_parameters_)
        {
            param->restore_hyper(*this, k2);
        }
        for (std::size_t l = 0; l < num_loci; ++l)
        {
            restore_p_prior(k, l);
            restore_p_prior(k2, l);
        }
        f_model_prior_total_.set(drift_prior_new, k2, drift_prior_old[k2]);
        population_prior_new = population_prior_old;
        return false;
    }

    accept_llik(new_llik);
    prior = new_prior;
    for (const int s : affected)
    {
        for (std::size_t l = 0; l < num_loci; ++l)
        {
            save_genotype_likelihood(s, l);
        }
        for (const auto *param : population_parameters_)
        {
            param->save_member(*this, s);
        }
    }
    for (std::size_t l = 0; l < num_loci; ++l)
    {
        save_p_prior(k, l);
        save_p_prior(k2, l);
    }
    drift_prior_old[k2] = drift_prior_new[k2];
    for (const auto *param : population_parameters_)
    {
        param->save_hyper(*this, k2);
    }
    for (std::size_t l = 0; l < num_loci; ++l)
    {
        save_founder_prior(static_cast<int>(l));
    }
    if (clones_before != nullptr)
    {
        for (const int s : affected)
        {
            save_clone_slot_prior(s);
        }
    }
    population_prior_old = population_prior_new;
    return true;
}

template <typename Rng, bool Parallel>
void Chain::update_eps_pos_sample(int i, int iteration, Rng &rng,
                                  std::vector<Observation> &obs_row,
                                  TransmissionProcess &tp, EgfMarginal &egf,
                                  std::vector<int> &founder_buf,
                                  long long &tx_counter,
                                  Sampler::BetaLogTerms const &ep_terms)
{
    const auto prop_adj =
        rng.sample_constrained(eps_pos[i], eps_pos_var[i], min_sampled, 1);
    const float prop_eps_pos = std::get<0>(prop_adj);
    const float adj = std::get<1>(prop_adj);

    if (prop_eps_pos < 1 && prop_eps_pos > 1e-32)
    {
        const float prev_eps_pos = eps_pos[i];
        eps_pos[i] = prop_eps_pos;
        const std::size_t num_loci = genotyping_data.num_loci;
        const std::size_t row_base = static_cast<std::size_t>(i) * num_loci;

        LocalDelta prior_d;
        LocalDelta llik_d;
        LocalDelta tx_d;
        LocalDelta obs_d;

        if constexpr (!Parallel)
        {
            calculate_eps_pos_likelihood(i);
            compute_obs_terms(i);
            for (std::size_t jj = 0; jj < num_loci; ++jj)
            {
                rescore_observation(i, static_cast<int>(jj));
            }
        }
        else
        {
            const float new_ep = eps_pos_log_prior_val(i, eps_pos[i], &ep_terms);
            prior_d.add_term(eps_pos_prior_old[i], new_ep);
            eps_pos_prior_new[i] = new_ep;
            obs_.compute(i, error_state(i), genotyping_data, obs_row);
            for (std::size_t jj = 0; jj < num_loci; ++jj)
            {
                if (genotyping_data.is_missing(jj, i))
                {
                    continue;
                }
                const std::size_t idx = row_base + jj;
                float new_tx = genotyping_tx_part_new[idx];
                float new_obs = 0.0f;
                if (params.marginalize_latents)
                {
                    new_tx = sample_transmission_with(
                        i, static_cast<int>(jj),
                        frequency_table(i, static_cast<int>(jj)), tp, egf,
                        founder_buf, tx_counter);
                }
                else
                {
                    new_obs = obs_log_likelihood(i, static_cast<int>(jj),
                                                 latent_genotypes_new[jj][i]);
                }
                write_genotype_term_local(idx, new_tx, new_obs);
                if (temper_obs_only_)
                {
                    tx_d.add_term(genotyping_tx_part_old[idx], new_tx);
                    obs_d.add_term(genotyping_obs_part_old[idx], new_obs);
                }
                else
                {
                    llik_d.add_term(genotyping_llik_old[idx], new_tx + new_obs);
                }
            }
        }

        double log_ratio = 0.0;
        double new_llik = 0.0;
        double new_prior = 0.0;
        if constexpr (!Parallel)
        {
            new_llik = calc_new_likelihood();
            new_prior = calc_new_prior();
            const double new_post = tempered_llik(new_llik) + new_prior;
            log_ratio = new_post - get_posterior() + adj;
        }
        else
        {
            const double d_llik =
                temper_obs_only_
                    ? combine_local_deltas(
                          tx_d.delta(1.0),
                          obs_d.delta(temp == 0.0f ? 0.0
                                                   : static_cast<double>(temp)))
                    : llik_d.delta(static_cast<double>(sample_temp(i)));
            log_ratio = combine_local_deltas(d_llik, prior_d.delta(1.0)) +
                        static_cast<double>(adj);
        }

        // Reject
        if (mh_reject_rng(rng, log_ratio))
        {
            eps_pos[i] = prev_eps_pos;
            obs_.restore(i);
            if constexpr (!Parallel)
            {
                restore_eps_pos_likelihood(i);
                for (std::size_t jj = 0; jj < num_loci; ++jj)
                {
                    restore_genotype_likelihood(i, static_cast<int>(jj));
                }
            }
            else
            {
                eps_pos_prior_new[i] = eps_pos_prior_old[i];
                for (std::size_t jj = 0; jj < num_loci; ++jj)
                {
                    restore_genotype_term_local(row_base + jj);
                }
            }
        }
        else
        {
            obs_.save(i);
            if constexpr (!Parallel)
            {
                accept_llik(new_llik);
                prior = new_prior;
                save_eps_pos_likelihood(i);
                for (std::size_t jj = 0; jj < num_loci; ++jj)
                {
                    save_genotype_likelihood(i, static_cast<int>(jj));
                }
            }
            else
            {
                eps_pos_prior_old[i] = eps_pos_prior_new[i];
                for (std::size_t jj = 0; jj < num_loci; ++jj)
                {
                    save_genotype_term_local(row_base + jj);
                }
            }
            ++eps_pos_accept[i];
        }

        if (iteration < params.burnin and
            iteration > 15)  // don't start adapting until there are
                             // at least a few samples
        {
            const float acceptanceRate = eps_pos_accept[i] / float(iteration);
            const float update =
                (acceptanceRate - .23) / std::pow(iteration + 1, .5);
            eps_pos_var[i] = std::max(eps_pos_var[i] + update, .01f);
        }
    }
}

void Chain::update_eps_pos(int iteration)
{
    const auto &indices = samples_in_order();

    if (!use_parallel_kernels())
    {
        const Sampler::BetaLogTerms dummy{};
        for (const auto i : indices)
        {
            update_eps_pos_sample<Sampler, false>(
                i, iteration, sampler, count_obs_row_, transmission_,
                egf_marginal_, founder_scratch_, tx_evals_, dummy);
        }
    }
    else
    {
        const Sampler::BetaLogTerms ep_terms =
            sampler.beta_log_terms(params.eps_pos_alpha, params.eps_pos_beta);
        ensure_worker_scratch();
        dispatch_parallel_for(
            indices.size(), [&](std::size_t idx, std::size_t tid) {
                const int i = indices[idx];
                auto &ws = worker_scratch_.slots[tid];
                moire_parallel::DetRng rng(
                    chain_seed_, static_cast<std::uint64_t>(iteration),
                    moire_parallel::DetMoveTag::UpdateEpsPos,
                    static_cast<std::uint32_t>(i));
                update_eps_pos_sample<moire_parallel::DetRng, true>(
                    i, iteration, rng, ws.obs_row, ws.transmission,
                    ws.egf_marginal, ws.founder_scratch, ws.tx_evals, ep_terms);
            });
        flush_worker_tx_evals();
        resync_totals();
    }
    if (obs_.has_eps_pos_hier())
    {
        update_eps_pos_hyper();
    }
}

template <typename Rng, bool Parallel>
void Chain::update_eps_neg_sample(int i, int iteration, Rng &rng,
                                  std::vector<Observation> &obs_row,
                                  TransmissionProcess &tp, EgfMarginal &egf,
                                  std::vector<int> &founder_buf,
                                  long long &tx_counter,
                                  Sampler::BetaLogTerms const &en_terms)
{
    const auto prop_adj =
        rng.sample_constrained(eps_neg[i], eps_neg_var[i], min_sampled, 1);
    const float prop_eps_neg = std::get<0>(prop_adj);
    const float adj = std::get<1>(prop_adj);

    if (prop_eps_neg < 1 && prop_eps_neg > 1e-32)
    {
        const float prev_eps_neg = eps_neg[i];
        eps_neg[i] = prop_eps_neg;
        const std::size_t num_loci = genotyping_data.num_loci;
        const std::size_t row_base = static_cast<std::size_t>(i) * num_loci;

        LocalDelta prior_d;
        LocalDelta llik_d;
        LocalDelta tx_d;
        LocalDelta obs_d;

        if constexpr (!Parallel)
        {
            calculate_eps_neg_likelihood(i);
            compute_obs_terms(i);
            for (std::size_t jj = 0; jj < num_loci; ++jj)
            {
                rescore_observation(i, static_cast<int>(jj));
            }
        }
        else
        {
            const float new_en =
                Sampler::log_dbeta_safe(eps_neg[i], en_terms);
            prior_d.add_term(eps_neg_prior_old[i], new_en);
            eps_neg_prior_new[i] = new_en;
            obs_.compute(i, error_state(i), genotyping_data, obs_row);
            for (std::size_t jj = 0; jj < num_loci; ++jj)
            {
                if (genotyping_data.is_missing(jj, i))
                {
                    continue;
                }
                const std::size_t idx = row_base + jj;
                float new_tx = genotyping_tx_part_new[idx];
                float new_obs = 0.0f;
                if (params.marginalize_latents)
                {
                    new_tx = sample_transmission_with(
                        i, static_cast<int>(jj),
                        frequency_table(i, static_cast<int>(jj)), tp, egf,
                        founder_buf, tx_counter);
                }
                else
                {
                    new_obs = obs_log_likelihood(i, static_cast<int>(jj),
                                                 latent_genotypes_new[jj][i]);
                }
                write_genotype_term_local(idx, new_tx, new_obs);
                if (temper_obs_only_)
                {
                    tx_d.add_term(genotyping_tx_part_old[idx], new_tx);
                    obs_d.add_term(genotyping_obs_part_old[idx], new_obs);
                }
                else
                {
                    llik_d.add_term(genotyping_llik_old[idx], new_tx + new_obs);
                }
            }
        }

        double log_ratio = 0.0;
        double new_llik = 0.0;
        double new_prior = 0.0;
        if constexpr (!Parallel)
        {
            new_llik = calc_new_likelihood();
            new_prior = calc_new_prior();
            const double new_post = tempered_llik(new_llik) + new_prior;
            log_ratio = new_post - get_posterior() + adj;
        }
        else
        {
            const double d_llik =
                temper_obs_only_
                    ? combine_local_deltas(
                          tx_d.delta(1.0),
                          obs_d.delta(temp == 0.0f ? 0.0
                                                   : static_cast<double>(temp)))
                    : llik_d.delta(static_cast<double>(sample_temp(i)));
            log_ratio = combine_local_deltas(d_llik, prior_d.delta(1.0)) +
                        static_cast<double>(adj);
        }

        // Reject
        if (mh_reject_rng(rng, log_ratio))
        {
            eps_neg[i] = prev_eps_neg;
            obs_.restore(i);
            if constexpr (!Parallel)
            {
                restore_eps_neg_likelihood(i);
                for (std::size_t jj = 0; jj < num_loci; ++jj)
                {
                    restore_genotype_likelihood(i, static_cast<int>(jj));
                }
            }
            else
            {
                eps_neg_prior_new[i] = eps_neg_prior_old[i];
                for (std::size_t jj = 0; jj < num_loci; ++jj)
                {
                    restore_genotype_term_local(row_base + jj);
                }
            }
        }
        else
        {
            obs_.save(i);
            if constexpr (!Parallel)
            {
                accept_llik(new_llik);
                prior = new_prior;
                save_eps_neg_likelihood(i);
                for (std::size_t jj = 0; jj < num_loci; ++jj)
                {
                    save_genotype_likelihood(i, static_cast<int>(jj));
                }
            }
            else
            {
                eps_neg_prior_old[i] = eps_neg_prior_new[i];
                for (std::size_t jj = 0; jj < num_loci; ++jj)
                {
                    save_genotype_term_local(row_base + jj);
                }
            }
            ++eps_neg_accept[i];
        }

        if (iteration < params.burnin and
            iteration > 15)  // don't start adapting until there are
                             // at least a few samples
        {
            const float acceptanceRate = eps_neg_accept[i] / float(iteration);
            const float update =
                (acceptanceRate - .23) / std::pow(iteration + 1, .5);
            eps_neg_var[i] = std::max(eps_neg_var[i] + update, .01f);
        }
    }
}

void Chain::update_eps_neg(int iteration)
{
    const auto &indices = samples_in_order();

    if (!use_parallel_kernels())
    {
        const Sampler::BetaLogTerms dummy{};
        for (const auto i : indices)
        {
            update_eps_neg_sample<Sampler, false>(
                i, iteration, sampler, count_obs_row_, transmission_,
                egf_marginal_, founder_scratch_, tx_evals_, dummy);
        }
    }
    else
    {
        const Sampler::BetaLogTerms en_terms =
            sampler.beta_log_terms(params.eps_neg_alpha, params.eps_neg_beta);
        ensure_worker_scratch();
        dispatch_parallel_for(
            indices.size(), [&](std::size_t idx, std::size_t tid) {
                const int i = indices[idx];
                auto &ws = worker_scratch_.slots[tid];
                moire_parallel::DetRng rng(
                    chain_seed_, static_cast<std::uint64_t>(iteration),
                    moire_parallel::DetMoveTag::UpdateEpsNeg,
                    static_cast<std::uint32_t>(i));
                update_eps_neg_sample<moire_parallel::DetRng, true>(
                    i, iteration, rng, ws.obs_row, ws.transmission,
                    ws.egf_marginal, ws.founder_scratch, ws.tx_evals, en_terms);
            });
        flush_worker_tx_evals();
        resync_totals();
    }
}

// Within-host evenness, one per sample, on the log scale because kappa
// spans orders of magnitude and the data pin down its order rather than
// its value. This is the count model's replacement for update_eps_neg:
// dropout follows from kappa instead of being sampled beside the lineage
// count, which is what breaks the error-rate/lineage confound.
template <typename Rng, bool Parallel>
void Chain::update_kappa_sample(int i, int iteration, Rng &rng,
                                std::vector<Observation> &obs_row,
                                TransmissionProcess &tp, EgfMarginal &egf,
                                std::vector<int> &founder_buf,
                                long long &tx_counter)
{
    WithinHostEvenness &ev = obs_.evenness();
    const float prev_kappa = ev.kappa[i];
    const float prop_kappa =
        std::exp(std::log(prev_kappa) +
                 rng.sample_normal(0.0f, std::sqrt(ev.proposal_var[i])));
    // Symmetric in log kappa; the Jacobian of the transform is already
    // in the prior, which is a density over kappa.
    const float adj = std::log(prop_kappa) - std::log(prev_kappa);
    if (!(prop_kappa > 1e-6f and prop_kappa < 1e6f))
    {
        return;
    }

    ev.kappa[i] = prop_kappa;
    const std::size_t num_loci = genotyping_data.num_loci;
    const std::size_t row_base = static_cast<std::size_t>(i) * num_loci;

    LocalDelta prior_d;
    LocalDelta llik_d;
    LocalDelta tx_d;
    LocalDelta obs_d;

    if constexpr (!Parallel)
    {
        calculate_kappa_likelihood(i);
        compute_obs_terms(i);
        for (std::size_t jj = 0; jj < num_loci; ++jj)
        {
            rescore_observation(i, static_cast<int>(jj));
        }
    }
    else
    {
        const float new_kp = ev.log_prior(i);
        prior_d.add_term(kappa_prior_old[i], new_kp);
        kappa_prior_new[i] = new_kp;
        obs_.compute(i, error_state(i), genotyping_data, obs_row);
        for (std::size_t jj = 0; jj < num_loci; ++jj)
        {
            if (genotyping_data.is_missing(jj, i))
            {
                continue;
            }
            const std::size_t idx = row_base + jj;
            float new_tx = genotyping_tx_part_new[idx];
            float new_obs = 0.0f;
            if (params.marginalize_latents)
            {
                new_tx = sample_transmission_with(
                    i, static_cast<int>(jj),
                    frequency_table(i, static_cast<int>(jj)), tp, egf,
                    founder_buf, tx_counter);
            }
            else
            {
                new_obs = obs_log_likelihood(i, static_cast<int>(jj),
                                             latent_genotypes_new[jj][i]);
            }
            write_genotype_term_local(idx, new_tx, new_obs);
            if (temper_obs_only_)
            {
                tx_d.add_term(genotyping_tx_part_old[idx], new_tx);
                obs_d.add_term(genotyping_obs_part_old[idx], new_obs);
            }
            else
            {
                llik_d.add_term(genotyping_llik_old[idx], new_tx + new_obs);
            }
        }
    }

    double log_ratio = 0.0;
    double new_llik = 0.0;
    double new_prior = 0.0;
    if constexpr (!Parallel)
    {
        new_llik = calc_new_likelihood();
        new_prior = calc_new_prior();
        const double new_post = tempered_llik(new_llik) + new_prior;
        log_ratio = new_post - get_posterior() + adj;
    }
    else
    {
        const double d_llik =
            temper_obs_only_
                ? combine_local_deltas(
                      tx_d.delta(1.0),
                      obs_d.delta(temp == 0.0f ? 0.0
                                               : static_cast<double>(temp)))
                : llik_d.delta(static_cast<double>(sample_temp(i)));
        log_ratio = combine_local_deltas(d_llik, prior_d.delta(1.0)) +
                    static_cast<double>(adj);
    }

    if (mh_reject_rng(rng, log_ratio))
    {
        ev.kappa[i] = prev_kappa;
        obs_.restore(i);
        if constexpr (!Parallel)
        {
            restore_kappa_likelihood(i);
            for (std::size_t jj = 0; jj < num_loci; ++jj)
            {
                restore_genotype_likelihood(i, static_cast<int>(jj));
            }
        }
        else
        {
            kappa_prior_new[i] = kappa_prior_old[i];
            for (std::size_t jj = 0; jj < num_loci; ++jj)
            {
                restore_genotype_term_local(row_base + jj);
            }
        }
    }
    else
    {
        obs_.save(i);
        if constexpr (!Parallel)
        {
            accept_llik(new_llik);
            prior = new_prior;
            save_kappa_likelihood(i);
            for (std::size_t jj = 0; jj < num_loci; ++jj)
            {
                save_genotype_likelihood(i, static_cast<int>(jj));
            }
        }
        else
        {
            kappa_prior_old[i] = kappa_prior_new[i];
            for (std::size_t jj = 0; jj < num_loci; ++jj)
            {
                save_genotype_term_local(row_base + jj);
            }
        }
        ++ev.accept[i];
    }

    if (iteration < params.burnin and iteration > 15)
    {
        const float acceptance_rate = ev.accept[i] / float(iteration);
        const float update =
            (acceptance_rate - .23) / std::pow(iteration + 1, .5);
        ev.proposal_var[i] = std::max(ev.proposal_var[i] + update, .01f);
    }
}

void Chain::update_kappa(int iteration)
{
    if (!obs_.has_evenness())
    {
        return;
    }
    const auto &indices = samples_in_order();

    if (!use_parallel_kernels())
    {
        for (const auto i : indices)
        {
            update_kappa_sample<Sampler, false>(
                i, iteration, sampler, count_obs_row_, transmission_,
                egf_marginal_, founder_scratch_, tx_evals_);
        }
    }
    else
    {
        ensure_worker_scratch();
        dispatch_parallel_for(
            indices.size(), [&](std::size_t idx, std::size_t tid) {
                const int i = indices[idx];
                auto &ws = worker_scratch_.slots[tid];
                moire_parallel::DetRng rng(
                    chain_seed_, static_cast<std::uint64_t>(iteration),
                    moire_parallel::DetMoveTag::UpdateKappa,
                    static_cast<std::uint32_t>(i));
                update_kappa_sample<moire_parallel::DetRng, true>(
                    i, iteration, rng, ws.obs_row, ws.transmission,
                    ws.egf_marginal, ws.founder_scratch, ws.tx_evals);
            });
        flush_worker_tx_evals();
        resync_totals();
    }

    update_kappa_hyper();
}

// The hierarchy's mean and scale (WithinHostEvenness::update_hyper). Neither
// enters the likelihood, so only the kappa prior terms move with them.
void Chain::update_kappa_hyper()
{
    obs_.evenness().update_hyper(params, sampler);
    for (int i = 0; i < static_cast<int>(genotyping_data.num_samples); ++i)
    {
        calculate_kappa_likelihood(i);
        save_kappa_likelihood(i);
    }
    prior = calc_new_prior();
}

template <typename Rng, bool Parallel>
void Chain::update_biomass_sample(int i, int iteration, Rng &rng,
                                  std::vector<Observation> &obs_row,
                                  TransmissionProcess &tp, EgfMarginal &egf,
                                  std::vector<int> &founder_buf,
                                  long long &tx_counter)
{
    TemplateBiomass &bm = obs_.biomass_state();
    const float prev = bm.biomass[i];
    const float prop_log =
        std::log(prev) + rng.sample_normal(0.0f, bm.proposal_var[i]);
    const float prop = std::exp(prop_log);
    // Log-normal random walk Jacobian on B: prop / prev -> log(prop / prev).
    const float adj = prop_log - std::log(prev);

    if (std::isfinite(prop) and prop > 1e-6f and prop < 1e7f)
    {
        bm.biomass[i] = prop;
        const std::size_t num_loci = genotyping_data.num_loci;
        const std::size_t row_base = static_cast<std::size_t>(i) * num_loci;

        LocalDelta prior_d;
        LocalDelta llik_d;
        LocalDelta tx_d;
        LocalDelta obs_d;

        if constexpr (!Parallel)
        {
            calculate_biomass_likelihood(i);
            calculate_biomass_capture_likelihood(i);
            compute_obs_terms(i);
            for (std::size_t jj = 0; jj < num_loci; ++jj)
            {
                rescore_observation(i, static_cast<int>(jj));
            }
        }
        else
        {
            const float new_bp = bm.log_prior(i, params);
            prior_d.add_term(biomass_prior_old[i], new_bp);
            biomass_prior_new[i] = new_bp;

            if (!biomass_capture_llik_new.empty())
            {
                double d_unused = 0.0;
                const float new_cap = static_cast<float>(
                    compute_biomass_capture_llik(i, static_cast<double>(prop),
                                                 false, d_unused));
                if (temper_obs_only_)
                {
                    obs_d.add_term(biomass_capture_llik_old[i], new_cap);
                }
                else
                {
                    llik_d.add_term(biomass_capture_llik_old[i], new_cap);
                }
                biomass_capture_llik_new[i] = new_cap;
            }

            obs_.compute(i, error_state(i), genotyping_data, obs_row);
            for (std::size_t jj = 0; jj < num_loci; ++jj)
            {
                if (genotyping_data.is_missing(jj, i))
                {
                    continue;
                }
                const std::size_t idx = row_base + jj;
                float new_tx = genotyping_tx_part_new[idx];
                float new_obs = 0.0f;
                if (params.marginalize_latents)
                {
                    new_tx = sample_transmission_with(
                        i, static_cast<int>(jj),
                        frequency_table(i, static_cast<int>(jj)), tp, egf,
                        founder_buf, tx_counter);
                }
                else
                {
                    new_obs = obs_log_likelihood(i, static_cast<int>(jj),
                                                 latent_genotypes_new[jj][i]);
                }
                write_genotype_term_local(idx, new_tx, new_obs);
                if (temper_obs_only_)
                {
                    tx_d.add_term(genotyping_tx_part_old[idx], new_tx);
                    obs_d.add_term(genotyping_obs_part_old[idx], new_obs);
                }
                else
                {
                    llik_d.add_term(genotyping_llik_old[idx], new_tx + new_obs);
                }
            }
        }

        double log_ratio = 0.0;
        double new_llik = 0.0;
        double new_prior = 0.0;
        if constexpr (!Parallel)
        {
            new_llik = calc_new_likelihood();
            new_prior = calc_new_prior();
            const double new_post = tempered_llik(new_llik) + new_prior;
            log_ratio = new_post - get_posterior() + adj;
        }
        else
        {
            const double d_llik =
                temper_obs_only_
                    ? combine_local_deltas(
                          tx_d.delta(1.0),
                          obs_d.delta(temp == 0.0f ? 0.0
                                                   : static_cast<double>(temp)))
                    : llik_d.delta(static_cast<double>(sample_temp(i)));
            log_ratio = combine_local_deltas(d_llik, prior_d.delta(1.0)) +
                        static_cast<double>(adj);
        }

        if (mh_reject_rng(rng, log_ratio))
        {
            bm.biomass[i] = prev;
            obs_.restore(i);
            if constexpr (!Parallel)
            {
                restore_biomass_likelihood(i);
                restore_biomass_capture_likelihood(i);
                for (std::size_t jj = 0; jj < num_loci; ++jj)
                {
                    restore_genotype_likelihood(i, static_cast<int>(jj));
                }
            }
            else
            {
                biomass_prior_new[i] = biomass_prior_old[i];
                if (!biomass_capture_llik_new.empty())
                {
                    biomass_capture_llik_new[i] = biomass_capture_llik_old[i];
                }
                for (std::size_t jj = 0; jj < num_loci; ++jj)
                {
                    if (genotyping_data.is_missing(jj, i))
                    {
                        continue;
                    }
                    restore_genotype_term_local(row_base + jj);
                }
            }
        }
        else
        {
            obs_.save(i);
            if constexpr (!Parallel)
            {
                save_biomass_likelihood(i);
                save_biomass_capture_likelihood(i);
                for (std::size_t jj = 0; jj < num_loci; ++jj)
                {
                    save_genotype_likelihood(i, static_cast<int>(jj));
                }
                accept_llik(new_llik);
                prior = new_prior;
            }
            else
            {
                biomass_prior_old[i] = biomass_prior_new[i];
                if (!biomass_capture_llik_new.empty())
                {
                    biomass_capture_llik_old[i] = biomass_capture_llik_new[i];
                }
                for (std::size_t jj = 0; jj < num_loci; ++jj)
                {
                    if (genotyping_data.is_missing(jj, i))
                    {
                        continue;
                    }
                    save_genotype_term_local(row_base + jj);
                }
            }
            ++bm.accept[i];
        }
    }

    if (iteration < params.burnin)
    {
        const float acceptance_rate =
            static_cast<float>(bm.accept[i]) / static_cast<float>(iteration + 1);
        const float update =
            (acceptance_rate - .23f) / std::pow(iteration + 1.0f, .5f);
        bm.proposal_var[i] = std::clamp(bm.proposal_var[i] + update, .01f, 5.0f);
    }
}

void Chain::update_biomass(int iteration)
{
    if (!obs_.has_biomass())
    {
        return;
    }
    const auto &indices = samples_in_order();

    if (!use_parallel_kernels())
    {
        for (const auto i : indices)
        {
            update_biomass_sample<Sampler, false>(
                i, iteration, sampler, count_obs_row_, transmission_,
                egf_marginal_, founder_scratch_, tx_evals_);
        }
    }
    else
    {
        ensure_worker_scratch();
        dispatch_parallel_for(
            indices.size(), [&](std::size_t idx, std::size_t tid) {
                const int i = indices[idx];
                auto &ws = worker_scratch_.slots[tid];
                moire_parallel::DetRng rng(
                    chain_seed_, static_cast<std::uint64_t>(iteration),
                    moire_parallel::DetMoveTag::UpdateBiomass,
                    static_cast<std::uint32_t>(i));
                update_biomass_sample<moire_parallel::DetRng, true>(
                    i, iteration, rng, ws.obs_row, ws.transmission,
                    ws.egf_marginal, ws.founder_scratch, ws.tx_evals);
            });
        flush_worker_tx_evals();
        resync_totals();
    }

    update_biomass_hyper();
}

void Chain::update_biomass_hyper()
{
    if (!obs_.has_biomass())
    {
        return;
    }
    obs_.biomass_state().update_hyper(params, sampler);
    for (int i = 0; i < static_cast<int>(genotyping_data.num_samples); ++i)
    {
        calculate_biomass_likelihood(i);
        save_biomass_likelihood(i);
    }
    prior = calc_new_prior();
}

void Chain::update_eps_pos_hyper()
{
    if (!obs_.has_eps_pos_hier())
    {
        return;
    }
    obs_.eps_pos_hier().update_hyper(eps_pos, params, sampler);
    for (int i = 0; i < static_cast<int>(genotyping_data.num_samples); ++i)
    {
        calculate_eps_pos_likelihood(i);
        save_eps_pos_likelihood(i);
    }
    prior = calc_new_prior();
}

template <typename Rng, bool Parallel>
void Chain::update_samples_unit(int ii, Rng &rng,
                                std::vector<Observation> &obs_row,
                                TransmissionProcess &tp, EgfMarginal &egf,
                                std::vector<int> &founder_buf,
                                long long &tx_counter,
                                Sampler::BetaLogTerms const &ep_terms,
                                Sampler::BetaLogTerms const &en_terms,
                                Sampler::BetaLogTerms const &r_terms)
{
    const auto eps_neg_prop_adj =
        rng.sample_constrained(eps_neg[ii], eps_neg_var[ii], min_sampled, 1);
    const float prop_eps_neg = std::get<0>(eps_neg_prop_adj);
    const float eps_neg_adj = std::get<1>(eps_neg_prop_adj);
    const bool valid_prop_eps_neg = prop_eps_neg < 1 && prop_eps_neg > 1e-32;

    const auto eps_pos_prop_adj =
        rng.sample_constrained(eps_pos[ii], eps_pos_var[ii], min_sampled, 1);
    const float prop_eps_pos = std::get<0>(eps_pos_prop_adj);
    const float eps_pos_adj = std::get<1>(eps_pos_prop_adj);
    const bool valid_prop_eps_pos = prop_eps_pos < 1 && prop_eps_pos > 1e-32;

    float prop_r = 0;
    float r_adj = 0;
    bool valid_prop_r = true;
    if (params.allow_relatedness and !params.co_transmission)
    {
        auto r_prop_adj =
            rng.sample_constrained(r[ii], r_var[ii], min_sampled, .99);
        prop_r = std::get<0>(r_prop_adj);
        r_adj = std::get<1>(r_prop_adj);
        valid_prop_r = prop_r < 1 && prop_r > 1e-32;
    }

    const int prop_m = m[ii] + rng.sample_coi_delta(2);
    // The co-transmission model's counterpart of the r proposal: B
    // moves with J and the error rates, symmetrically, so it carries
    // no adjustment.
    const int prop_b =
        params.co_transmission ? b[ii] + rng.sample_coi_delta(1) : 0;
    const bool valid_prop_m =
        prop_m > 0 && prop_m <= params.max_coi &&
        prop_m >= carried_count(ii) &&
        (!params.co_transmission or (prop_b >= 0 and prop_b <= max_b(prop_m)));

    if (valid_prop_eps_neg && valid_prop_eps_pos && valid_prop_r &&
        valid_prop_m)
    {
        const int prev_bound = sample_law(ii).max_lineages();
        const int lo_bound = std::min(
            prev_bound, params.co_transmission ? prop_m + prop_b : prop_m);
        // Reverse-proposal density of the current latents at the
        // current bound and error rates, before they move, over the
        // loci about to be redrawn.
        float adj_ratio =
            eps_neg_adj + eps_pos_adj + r_adj +
            latent_reverse_log_density_with(ii, lo_bound, founder_buf);

        const float prev_eps_pos = eps_pos[ii];
        eps_pos[ii] = prop_eps_pos;
        const float prev_eps_neg = eps_neg[ii];
        eps_neg[ii] = prop_eps_neg;

        const float prev_r = r[ii];
        const int prev_b = b[ii];
        const int prev_m = m[ii];
        m[ii] = prop_m;
        if (params.co_transmission)
        {
            b[ii] = prop_b;
        }
        else
        {
            r[ii] = prop_r;
        }

        const std::size_t num_loci = genotyping_data.num_loci;
        const std::size_t row_base = static_cast<std::size_t>(ii) * num_loci;

        LocalDelta prior_d;
        LocalDelta llik_d;
        LocalDelta tx_d;
        LocalDelta obs_d;

        if constexpr (!Parallel)
        {
            calculate_eps_pos_likelihood(ii);
            calculate_eps_neg_likelihood(ii);
            compute_obs_terms(ii);
            calculate_relatedness_likelihood(ii);
            calculate_coi_likelihood(ii);
            calculate_clone_slot_prior(ii);
        }
        else
        {
            const float new_ep =
                eps_pos_log_prior_val(ii, eps_pos[ii], &ep_terms);
            prior_d.add_term(eps_pos_prior_old[ii], new_ep);
            eps_pos_prior_new[ii] = new_ep;

            const float new_en =
                Sampler::log_dbeta_safe(eps_neg[ii], en_terms);
            prior_d.add_term(eps_neg_prior_old[ii], new_en);
            eps_neg_prior_new[ii] = new_en;

            obs_.compute(ii, error_state(ii), genotyping_data, obs_row);

            const float new_rel =
                params.co_transmission
                    ? static_cast<float>(
                          log_b_prior(m[ii], b[ii], omega[omega_group(ii)]))
                    : Sampler::log_dbeta_safe(r[ii], r_terms);
            prior_d.add_term(relatedness_prior_old[ii], new_rel);
            relatedness_prior_new[ii] = new_rel;

            const float new_coi =
                sampler.dztpois(m[ii], coi_prior_logs_[coi_group(ii)]);
            prior_d.add_term(coi_prior_old[ii], new_coi);
            coi_prior_new[ii] = new_coi;

            if (params.clone_sharing)
            {
                const float new_slot = static_cast<float>(
                    clone_slot_log_prior(m[ii], carried_count(ii)));
                prior_d.add_term(clone_slot_prior_old[ii], new_slot);
                clone_slot_prior_new[ii] = new_slot;
            }
        }

        // The law (and, in update_samples, the error rates) moved for
        // the whole sample, so every locus's likelihood is recomputed;
        // only the informative loci get new latents.
        for (std::size_t jj = 0; jj < num_loci; ++jj)
        {
            if (genotyping_data.is_missing(jj, ii))
            {
                continue;
            }
            if (redraw_locus(ii, jj, lo_bound))
            {
                adj_ratio -= sample_latent_proposal_with(
                    rng, ii, static_cast<int>(jj),
                    sample_law(ii).max_lineages(), error_state(ii),
                    latent_genotypes_new[jj][ii], founder_buf);
            }
            const std::size_t idx = row_base + jj;
            const float new_tx = sample_transmission_with(
                ii, static_cast<int>(jj),
                frequency_table(ii, static_cast<int>(jj)), tp, egf, founder_buf,
                tx_counter, &log_frequency_table(ii, static_cast<int>(jj)));
            const float new_obs = obs_log_likelihood(
                ii, static_cast<int>(jj), latent_genotypes_new[jj][ii]);
            if constexpr (!Parallel)
            {
                set_genotype_term(idx, new_tx, new_obs);
            }
            else
            {
                write_genotype_term_local(idx, new_tx, new_obs);
                if (temper_obs_only_)
                {
                    tx_d.add_term(genotyping_tx_part_old[idx], new_tx);
                    obs_d.add_term(genotyping_obs_part_old[idx], new_obs);
                }
                else
                {
                    llik_d.add_term(genotyping_llik_old[idx], new_tx + new_obs);
                }
            }
        }

        double log_ratio = 0.0;
        double new_llik = 0.0;
        double new_prior = 0.0;
        if constexpr (!Parallel)
        {
            new_llik = calc_new_likelihood();
            new_prior = calc_new_prior();
            const double new_post = tempered_llik(new_llik) + new_prior;
            log_ratio = new_post - get_posterior() + adj_ratio;
        }
        else
        {
            const double d_llik =
                temper_obs_only_
                    ? combine_local_deltas(
                          tx_d.delta(1.0),
                          obs_d.delta(temp == 0.0f ? 0.0
                                                   : static_cast<double>(temp)))
                    : llik_d.delta(static_cast<double>(sample_temp(ii)));
            log_ratio = combine_local_deltas(d_llik, prior_d.delta(1.0)) +
                        static_cast<double>(adj_ratio);
        }

        if (!mh_reject_rng(rng, log_ratio))
        {
            obs_.save(ii);
            if (params.co_transmission)
            {
                r[ii] = implied_relatedness(ii);
            }
            if constexpr (!Parallel)
            {
                accept_llik(new_llik);
                prior = new_prior;
                save_eps_neg_likelihood(ii);
                save_eps_pos_likelihood(ii);
                save_relatedness_likelihood(ii);
                save_coi_likelihood(ii);
                save_clone_slot_prior(ii);
                for (std::size_t jj = 0; jj < num_loci; ++jj)
                {
                    save_genotype_likelihood(ii, static_cast<int>(jj));
                    latent_genotypes_old[jj][ii] = latent_genotypes_new[jj][ii];
                }
            }
            else
            {
                eps_neg_prior_old[ii] = eps_neg_prior_new[ii];
                eps_pos_prior_old[ii] = eps_pos_prior_new[ii];
                relatedness_prior_old[ii] = relatedness_prior_new[ii];
                coi_prior_old[ii] = coi_prior_new[ii];
                if (params.clone_sharing)
                {
                    clone_slot_prior_old[ii] = clone_slot_prior_new[ii];
                }
                for (std::size_t jj = 0; jj < num_loci; ++jj)
                {
                    save_genotype_term_local(row_base + jj);
                    latent_genotypes_old[jj][ii] = latent_genotypes_new[jj][ii];
                }
            }
            ++sample_accept[ii];
        }
        else
        {
            m[ii] = prev_m;
            eps_pos[ii] = prev_eps_pos;
            eps_neg[ii] = prev_eps_neg;
            r[ii] = prev_r;
            b[ii] = prev_b;
            obs_.restore(ii);
            if constexpr (!Parallel)
            {
                restore_eps_neg_likelihood(ii);
                restore_eps_pos_likelihood(ii);
                restore_relatedness_likelihood(ii);
                restore_coi_likelihood(ii);
                restore_clone_slot_prior(ii);
                for (std::size_t jj = 0; jj < num_loci; ++jj)
                {
                    restore_genotype_likelihood(ii, static_cast<int>(jj));
                    latent_genotypes_new[jj][ii] = latent_genotypes_old[jj][ii];
                }
            }
            else
            {
                eps_neg_prior_new[ii] = eps_neg_prior_old[ii];
                eps_pos_prior_new[ii] = eps_pos_prior_old[ii];
                relatedness_prior_new[ii] = relatedness_prior_old[ii];
                coi_prior_new[ii] = coi_prior_old[ii];
                if (params.clone_sharing)
                {
                    clone_slot_prior_new[ii] = clone_slot_prior_old[ii];
                }
                for (std::size_t jj = 0; jj < num_loci; ++jj)
                {
                    restore_genotype_term_local(row_base + jj);
                    latent_genotypes_new[jj][ii] = latent_genotypes_old[jj][ii];
                }
            }
        }
    }
}

void Chain::update_samples(int iteration)
{
    if (params.marginalize_latents)
    {
        return;
    }
    const auto &indices = samples_in_order();

    if (!use_parallel_kernels())
    {
        const Sampler::BetaLogTerms dummy{};
        for (const auto ii : indices)
        {
            update_samples_unit<Sampler, false>(
                ii, sampler, count_obs_row_, transmission_, egf_marginal_,
                founder_scratch_, tx_evals_, dummy, dummy, dummy);
        }
    }
    else
    {
        const Sampler::BetaLogTerms ep_terms =
            sampler.beta_log_terms(params.eps_pos_alpha, params.eps_pos_beta);
        const Sampler::BetaLogTerms en_terms =
            sampler.beta_log_terms(params.eps_neg_alpha, params.eps_neg_beta);
        const Sampler::BetaLogTerms r_terms =
            sampler.beta_log_terms(params.r_alpha, params.r_beta);
        prepare_coi_prior_logs();
        ensure_worker_scratch();
        dispatch_parallel_for(
            indices.size(), [&](std::size_t idx, std::size_t tid) {
                const int ii = indices[idx];
                auto &ws = worker_scratch_.slots[tid];
                moire_parallel::DetRng rng(
                    chain_seed_, static_cast<std::uint64_t>(iteration),
                    moire_parallel::DetMoveTag::UpdateSamples,
                    static_cast<std::uint32_t>(ii));
                update_samples_unit<moire_parallel::DetRng, true>(
                    ii, rng, ws.obs_row, ws.transmission, ws.egf_marginal,
                    ws.founder_scratch, ws.tx_evals, ep_terms, en_terms,
                    r_terms);
            });
        flush_worker_tx_evals();
        resync_totals();
    }
}

std::vector<int> const &Chain::coi_group_members(int group) const
{
    return params.population_coi ? samples_by_population_[group]
                                 : all_samples_;
}

float Chain::log_mean_coi_prior_density(float x)
{
    return sampler.dgamma_truncated(x, params.mean_coi_shape,
                                    params.mean_coi_scale, min_mean_coi,
                                    params.max_coi);
}

// Gamma(shape + sum m, 1 / (1 / scale + n)) is the conjugate update of the
// hyperprior by a Poisson likelihood for the members' COIs; the zero
// truncation is ignored, this being only a proposal.
float Chain::split_mean_coi_shape(std::vector<int> const &members) const
{
    float total = 0.0f;
    for (const int s : members)
    {
        total += m[s];
    }
    return params.mean_coi_shape + total;
}

float Chain::split_mean_coi_scale(std::vector<int> const &members) const
{
    return 1.0f / (1.0f / params.mean_coi_scale + members.size());
}

// Beta(alpha + sum B, beta + sum (J - B)): the co-transmission fraction's
// conditional given the members' (J, B), and its prior with no members. The
// sampler's truncation inside (0, 1) is ignored, its mass being negligible,
// as update_omega's Gibbs step does.
std::pair<float, float> Chain::omega_shape(std::vector<int> const &members) const
{
    float carried = 0.0f;
    float not_carried = 0.0f;
    for (const int s : members)
    {
        carried += b[s];
        not_carried += m[s] - b[s];
    }
    return {params.omega_alpha + carried, params.omega_beta + not_carried};
}

float Chain::log_omega_density(float x, std::pair<float, float> const &shape)
{
    return sampler.get_relatedness_log_prior(x, shape.first, shape.second);
}

/*
 * The COI mean's conditional given the m_i is far narrower than its
 * marginal, so a walk against the m_i only moves as fast as they drift.
 * With relatedness on, the m_i are weakly held (any m >= e fits at the
 * matching r), so the move is made against the target with every m_i
 * summed out at its current e_i, using the terms update_eff_coi has just
 * left in ecoi_state_, and the m_i are then redrawn under the new mean.
 * Samples at m = 1 contribute P(1 | lambda) alone. Without relatedness m_i
 * is e_i and there is nothing to sum; the plain move applies.
 *
 * With population_coi each population's mean is updated over its members;
 * an empty population's mean is redrawn from the hyperprior.
 */
void Chain::update_mean_coi(int iteration)
{
    for (int g = 0; g < num_coi_groups(); ++g)
    {
        if (params.population_coi and samples_by_population_[g].empty())
        {
            mean_coi[g] = sampler.sample_gamma_truncated(
                params.mean_coi_shape, params.mean_coi_scale, min_mean_coi,
                params.max_coi);
            calculate_mean_coi_likelihood(g);
            save_mean_coi_likelihood(g);
            prior = calc_new_prior();
            continue;
        }
        if (params.allow_relatedness or params.co_transmission)
        {
            update_mean_coi_collapsed(g, iteration);
        }
        else
        {
            update_mean_coi_plain(g, iteration);
        }
    }
}

void Chain::update_mean_coi_plain(int group, int iteration)
{
    const int g = group;
    const auto prop_adj = sampler.sample_constrained(
        mean_coi[g], mean_coi_var[g], min_mean_coi, params.max_coi);
    const float prop_mean_coi = std::get<0>(prop_adj);
    const float adj = std::get<1>(prop_adj);
    const auto &members = coi_group_members(g);

    const float prev_mean_coi = mean_coi[g];
    mean_coi[g] = prop_mean_coi;
    calculate_mean_coi_likelihood(g);
    for (const int ii : members)
    {
        calculate_coi_likelihood(ii);
    }
    const double new_llik = calc_new_likelihood();
    const double new_prior = calc_new_prior();
    const double new_post = tempered_llik(new_llik) + new_prior;

    if (!mh_reject(new_post - get_posterior() + adj))
    {
        accept_llik(new_llik);
        prior = new_prior;
        save_mean_coi_likelihood(g);
        for (const int ii : members)
        {
            save_coi_likelihood(ii);
        }
        ++mean_coi_accept[g];
    }
    else
    {
        mean_coi[g] = prev_mean_coi;
        restore_mean_coi_likelihood(g);
        for (const int ii : members)
        {
            restore_coi_likelihood(ii);
        }
    }

    if (iteration < params.burnin and iteration > 15)
    {
        const float acceptance_rate =
            mean_coi_accept[g] / float(iteration + 1);
        const float update =
            (acceptance_rate - .23) / std::pow(iteration + 1, .5);
        mean_coi_var[g] = std::max(mean_coi_var[g] + update, .1f);
    }
}

void Chain::update_mean_coi_collapsed(int group, int iteration)
{
    const int g = group;
    const auto prop_adj = sampler.sample_constrained(
        mean_coi[g], mean_coi_var[g], min_mean_coi, params.max_coi);
    const float prop_mean_coi = std::get<0>(prop_adj);
    const float adj = std::get<1>(prop_adj);
    const auto &members = coi_group_members(g);

    double log_ratio =
        adj +
        sampler.get_coi_mean_log_hyper_prior(prop_mean_coi,
                                             params.mean_coi_shape,
                                             params.mean_coi_scale) -
        mean_coi_hyper_prior_new[g];
    // The same move under either model: both leave behind a per-sample
    // table of the target with the COI summed out, so lambda is proposed
    // against the marginal and the COI redrawn from the accepted one.
    // Co-transmission has no atom to special-case, (J, B) = (1, 0) being
    // an ordinary point of its grid.
    for (const int i : members)
    {
        if (params.co_transmission)
        {
            log_ratio += jb_log_sum(jb_state_[i], prop_mean_coi) -
                         jb_log_sum(jb_state_[i], mean_coi[g]);
        }
        else if (m[i] == lineage_base(i))
        {
            // At the atom e is the base, which no other COI reaches.
            const int base = lineage_base(i);
            log_ratio += sampler.get_coi_log_prior(base, prop_mean_coi) -
                         sampler.get_coi_log_prior(base, mean_coi[g]);
        }
        else
        {
            log_ratio += eff_coi_log_sum(ecoi_state_[i], prop_mean_coi) -
                         eff_coi_log_sum(ecoi_state_[i], mean_coi[g]);
        }
    }

    if (!mh_reject(log_ratio))
    {
        mean_coi[g] = prop_mean_coi;
        calculate_mean_coi_likelihood(g);
        save_mean_coi_likelihood(g);
        for (const int i : members)
        {
            if (params.co_transmission)
            {
                jb_commit(i, jb_state_[i], mean_coi[g],
                          jb_log_sum(jb_state_[i], mean_coi[g]));
            }
            else if (m[i] == lineage_base(i))
            {
                calculate_coi_likelihood(i);
                save_coi_likelihood(i);
            }
            else
            {
                eff_coi_commit(i, ecoi_state_[i],
                               eff_coi_log_sum(ecoi_state_[i], mean_coi[g]));
            }
        }
        prior = calc_new_prior();
        ++mean_coi_accept[g];
    }

    if (iteration < params.burnin and iteration > 15)
    {
        const float acceptance_rate =
            mean_coi_accept[g] / float(iteration + 1);
        const float update =
            (acceptance_rate - .23) / std::pow(iteration + 1, .5);
        mean_coi_var[g] = std::max(mean_coi_var[g] + update, .1f);
    }
}

float Chain::calc_transmission_process(
    std::vector<int> const &allele_index_vec,
    std::vector<float> const &allele_frequencies, LineageLaw const &law)
{
    // Counted for the label schedule's cost model.
    ++tx_evals_;
    return transmission_.log_likelihood(allele_index_vec, allele_frequencies,
                                        law);
}

float Chain::calc_transmission_process(
    std::vector<int> const &allele_index_vec,
    std::vector<float> const &allele_frequencies, LineageLaw const &law,
    std::vector<int> const &founders)
{
    ++tx_evals_;
    return transmission_.log_likelihood(allele_index_vec, allele_frequencies,
                                        law, founders, founder_mismatch_rate);
}

void Chain::binary_per_allele_rates(int sample, int locus, double &q_pos,
                                    double &q_neg) const
{
    const double inv_alleles =
        1.0 / static_cast<double>(genotyping_data.num_alleles[locus]);
    q_pos = static_cast<double>(eps_pos[sample]) *
            static_cast<double>(params.max_eps_pos) * inv_alleles;
    q_neg = static_cast<double>(eps_neg[sample]) *
            static_cast<double>(params.max_eps_neg) * inv_alleles;
}

float Chain::marginalized_locus_llik_with(int sample, int locus,
                                          std::vector<float> const &table,
                                          LineageLaw const &law,
                                          std::vector<int> const &founders,
                                          EgfMarginal &egf,
                                          long long &tx_counter) const
{
    ++tx_counter;
    double q_pos = 0.0;
    double q_neg = 0.0;
    binary_per_allele_rates(sample, locus, q_pos, q_neg);
    return static_cast<float>(egf.log_likelihood(
        genotyping_data.get_observed_alleles(locus, sample), table, q_pos,
        q_neg, law, founders, founder_mismatch_rate));
}

float Chain::marginalized_locus_llik(int sample, int locus,
                                     std::vector<float> const &table,
                                     LineageLaw const &law,
                                     std::vector<int> const &founders)
{
    return marginalized_locus_llik_with(sample, locus, table, law, founders,
                                        egf_marginal_, tx_evals_);
}

void Chain::sample_conditional_latent_genotype(int sample, int locus,
                                               long long iteration,
                                               std::vector<int> &out) const
{
    out.clear();
    if (genotyping_data.is_missing(locus, sample))
    {
        return;
    }
    if (!params.marginalize_latents)
    {
        out = latent_genotypes_new[locus][sample];
        return;
    }
    double q_pos = 0.0;
    double q_neg = 0.0;
    binary_per_allele_rates(sample, locus, q_pos, q_neg);
    std::vector<int> founders;
    if (params.clone_sharing)
    {
        founders.reserve(carried_clones[sample].size());
        for (const int c : carried_clones[sample])
        {
            founders.push_back(clone_founders[c][locus]);
        }
    }
    // SplitMix64 mixing of (seed, iteration, sample, locus) for a stateless,
    // checkpoint-invariant conditional draw stream.
    auto mix64 = [](std::uint64_t x) {
        x += 0x9e3779b97f4a7c15ull;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ull;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebull;
        return x ^ (x >> 31);
    };
    std::uint64_t state = mix64(static_cast<std::uint64_t>(params.seed));
    state = mix64(state ^ static_cast<std::uint64_t>(iteration));
    state = mix64(state ^ static_cast<std::uint64_t>(sample));
    state = mix64(state ^ static_cast<std::uint64_t>(locus));
    auto next_u01 = [&state, &mix64]() {
        state = mix64(state);
        return static_cast<double>(state >> 11) * (1.0 / 9007199254740992.0);
    };
    egf_marginal_.sample_latent_genotype(
        genotyping_data.get_observed_alleles(locus, sample),
        frequency_table(sample, locus), q_pos, q_neg, sample_law(sample),
        founders, founder_mismatch_rate, next_u01, out);
}

float Chain::sample_transmission_with(
    int sample, int locus, std::vector<float> const &table,
    TransmissionProcess &tp, EgfMarginal &egf, std::vector<int> &founder_buf,
    long long &tx_counter, std::vector<double> const *log_table) const
{
    founders_at_into(sample, locus, founder_buf);
    if (params.marginalize_latents)
    {
        return marginalized_locus_llik_with(sample, locus, table,
                                            sample_law(sample), founder_buf,
                                            egf, tx_counter);
    }
    ++tx_counter;
    return tp.log_likelihood(latent_genotypes_new[locus][sample], table,
                             sample_law(sample), founder_buf,
                             founder_mismatch_rate, log_table);
}

float Chain::sample_transmission(int sample, int locus,
                                 std::vector<float> const &table,
                                 std::vector<double> const *log_table)
{
    return sample_transmission_with(sample, locus, table, transmission_,
                                    egf_marginal_, founder_scratch_, tx_evals_,
                                    log_table);
}

// One MH decision. A NaN ratio (a proposal that fell outside the parameter
// space, or an undefined Jacobian) is a rejection, whatever else it
// contains, and so is a ratio of zero (log ratio -inf, a proposal of zero
// target): the uniform is a float of 24 random bits, exactly 0 about once
// in 2^24 draws, and log 0 > -inf is false. A ratio of zero still draws
// its uniform, as it always has, so chains keep their random streams.
bool Chain::mh_reject(double log_ratio)
{
    if (std::isnan(log_ratio))
    {
        return true;
    }
    const double log_u = sampler.sample_log_mh_acceptance();
    return log_ratio == -std::numeric_limits<double>::infinity() or
           log_u > log_ratio;
}

Observation Chain::observation_at(int locus, int sample) const
{
    Observation obs = genotyping_data.get_observation(locus, sample);
    obs.locus = locus;
    return obs;
}

SampleErrorState Chain::error_state(int sample) const
{
    SampleErrorState state;
    state.eps_neg = eps_neg[sample];
    state.eps_pos = eps_pos[sample];
    state.kappa = obs_.kappa(sample);
    state.biomass = obs_.biomass(sample);
    state.use_biomass = obs_.has_biomass();
    // Fill the dropout table all the way to the lineage bound so low-depth
    // monomorphic samples do not hit a frozen dropout plateau (which creates
    // an artificial local likelihood mode at high COI). Keep the latent
    // proposal's reference size near max_reported + 3 so proposal acceptance
    // on monomorphic samples stays sharp.
    state.max_latent = params.max_coi;
    state.proposal_latent = std::min(params.max_coi,
                                     GenotypingData::max_reported[sample] + 3);
    return state;
}

double Chain::compute_biomass_capture_llik(int sample, double biomass,
                                           bool want_grad,
                                           double &d_biomass) const noexcept
{
    d_biomass = 0.0;
    if (!params.biomass_dropout or !params.include_zero_read_loci)
    {
        return 0.0;
    }
    if (!(biomass > 0.0) or !std::isfinite(biomass))
    {
        return -std::numeric_limits<double>::infinity();
    }
    const double fail_rate = static_cast<double>(params.locus_failure_rate);
    const double log_1m_fail =
        (fail_rate > 0.0) ? std::log1p(-fail_rate) : 0.0;
    double ll = 0.0;

    if (GenotypingData::uniform_locus_efficiency)
    {
        const int zero_n =
            (static_cast<std::size_t>(sample) <
             GenotypingData::zero_read_locus_count.size())
                ? GenotypingData::zero_read_locus_count[sample]
                : 0;
        if (zero_n > 0)
        {
            double d_lam = 0.0;
            ll += static_cast<double>(zero_n) *
                  biomass_dropout::log_locus_failed(biomass, fail_rate,
                                                    want_grad, d_lam);
            if (want_grad)
            {
                d_biomass += static_cast<double>(zero_n) * d_lam;
            }
        }
        const int obs_n =
            (static_cast<std::size_t>(sample) <
             GenotypingData::observed_locus_count.size())
                ? GenotypingData::observed_locus_count[sample]
                : 0;
        if (obs_n > 0)
        {
            double d_lam = 0.0;
            ll += static_cast<double>(obs_n) *
                  (log_1m_fail +
                   biomass_dropout::log_locus_survived(biomass, want_grad,
                                                       d_lam));
            if (want_grad)
            {
                d_biomass += static_cast<double>(obs_n) * d_lam;
            }
        }
    }
    else
    {
        if (static_cast<std::size_t>(sample) <
            GenotypingData::sample_zero_etas.size())
        {
            for (const float eta_f : GenotypingData::sample_zero_etas[sample])
            {
                const double eta = static_cast<double>(eta_f);
                double d_lam = 0.0;
                ll += biomass_dropout::log_locus_failed(
                    biomass * eta, fail_rate, want_grad, d_lam);
                if (want_grad)
                {
                    d_biomass += d_lam * eta;
                }
            }
        }
        if (static_cast<std::size_t>(sample) <
            GenotypingData::sample_observed_etas.size())
        {
            for (const float eta_f : GenotypingData::sample_observed_etas[sample])
            {
                const double eta = static_cast<double>(eta_f);
                double d_lam = 0.0;
                ll += log_1m_fail +
                      biomass_dropout::log_locus_survived(biomass * eta,
                                                          want_grad, d_lam);
                if (want_grad)
                {
                    d_biomass += d_lam * eta;
                }
            }
        }
    }
    return ll;
}

float Chain::eps_pos_log_prior_val(int sample, float ep,
                                   const Sampler::BetaLogTerms *ep_terms)
{
    if (obs_.has_eps_pos_hier())
    {
        return obs_.eps_pos_hier().log_prior(sample, ep, params);
    }
    if (ep_terms != nullptr)
    {
        return Sampler::log_dbeta_safe(ep, *ep_terms);
    }
    return sampler.get_epsilon_log_prior(ep, params.eps_pos_alpha,
                                         params.eps_pos_beta);
}

void Chain::compute_obs_terms(int sample)
{
    obs_.compute(sample, error_state(sample), genotyping_data);
}

float Chain::obs_log_likelihood(int sample, int locus,
                                std::vector<int> const &latent) const
{
    if (params.marginalize_latents)
    {
        return 0.0f;
    }
    return obs_.log_likelihood(sample, observation_at(locus, sample), latent);
}

double Chain::calc_new_likelihood()
{
    return genotyping_llik_total_.value() +
           (biomass_capture_llik_new.empty()
                ? 0.0
                : biomass_capture_llik_total_.value());
}

double Chain::calc_new_prior()
{
    double sum = sample_prior_total_.value();
    for (const float h : mean_coi_hyper_prior_new)
    {
        sum += h;
    }
    sum += population_prior_new;
    sum += calc_f_model_prior();
    // Exactly zero unless the co-transmission model is on.
    sum += co_transmission_hyper_prior_;
    if (params.site_field)
    {
        sum += site_field_prior_;
    }
    if (params.clone_sharing)
    {
        sum += founder_prior_total_.value() + clone_hyper_prior_;
    }
    return sum;
}

double Chain::calc_f_model_prior()
{
    if (!uses_f_model())
    {
        return 0.0;
    }
    return f_model_prior_total_.value() + drift_hyper_prior_new;
}

void Chain::resync_llik_totals()
{
    genotyping_llik_total_.reset(genotyping_llik_new);
    biomass_capture_llik_total_.reset(biomass_capture_llik_new);
    if (temper_obs_only_)
    {
        genotyping_tx_total_.reset(genotyping_tx_part_new);
        genotyping_obs_total_.reset(genotyping_obs_part_new);
        for (const float t : biomass_capture_llik_new)
        {
            genotyping_obs_total_.add(t);
        }
        tx_llik = genotyping_tx_total_.value();
        obs_llik = genotyping_obs_total_.value();
    }
    accept_llik(calc_new_likelihood());
}

void Chain::resync_totals()
{
    genotyping_llik_total_.reset(genotyping_llik_new);
    biomass_capture_llik_total_.reset(biomass_capture_llik_new);
    if (temper_obs_only_)
    {
        genotyping_tx_total_.reset(genotyping_tx_part_new);
        genotyping_obs_total_.reset(genotyping_obs_part_new);
        for (const float t : biomass_capture_llik_new)
        {
            genotyping_obs_total_.add(t);
        }
    }
    sample_prior_total_.reset(eps_neg_prior_new);
    // clone_slot_prior_new and biomass_prior_new are empty when inactive.
    for (const auto *terms : {&eps_pos_prior_new, &relatedness_prior_new,
                              &coi_prior_new, &kappa_prior_new,
                              &biomass_prior_new, &clone_slot_prior_new})
    {
        for (const float t : *terms)
        {
            sample_prior_total_.add(t);
        }
    }
    f_model_prior_total_.reset(drift_prior_new);
    for (const auto &pop_terms : p_prior_new)
    {
        for (const double t : pop_terms)
        {
            f_model_prior_total_.add(t);
        }
    }
    founder_prior_total_.reset(founder_prior_new);
    if (temper_obs_only_)
    {
        tx_llik = genotyping_tx_total_.value();
        obs_llik = genotyping_obs_total_.value();
    }
    accept_llik(calc_new_likelihood());
    prior = calc_new_prior();
}

double Chain::get_llik() { return llik; }
double Chain::get_prior() { return prior; }
double Chain::get_posterior() { return accepted_tempered_llik() + prior; }

bool Chain::first_nonfinite_genotyping_term(int &sample_1based,
                                            int &locus_1based) const
{
    const int num_samples = static_cast<int>(genotyping_data.num_samples);
    const int num_loci = static_cast<int>(genotyping_data.num_loci);
    for (int sample = 0; sample < num_samples; ++sample)
    {
        const int row_idx = sample * num_loci;
        for (int locus = 0; locus < num_loci; ++locus)
        {
            if (!std::isfinite(genotyping_llik_new[row_idx + locus]))
            {
                sample_1based = sample + 1;
                locus_1based = locus + 1;
                return true;
            }
        }
    }
    return false;
}

void Chain::collect_nonfinite_prior_terms(
    std::map<std::string, int> &counts) const
{
    auto bump = [&counts](const char *term) { ++counts[term]; };

    for (size_t i = 0; i < eps_neg_prior_new.size(); ++i)
    {
        if (!std::isfinite(eps_neg_prior_new[i]))
        {
            bump("eps_neg_prior");
        }
        if (!std::isfinite(eps_pos_prior_new[i]))
        {
            bump("eps_pos_prior");
        }
        if (!std::isfinite(relatedness_prior_new[i]))
        {
            bump("relatedness_prior");
        }
        if (!std::isfinite(coi_prior_new[i]))
        {
            bump("coi_prior");
        }
    }
    if (std::any_of(mean_coi_hyper_prior_new.begin(),
                    mean_coi_hyper_prior_new.end(),
                    [](float h) { return !std::isfinite(h); }))
    {
        bump("mean_coi_hyper_prior");
    }
    if (!std::isfinite(population_prior_new))
    {
        bump("population_prior");
    }
    for (const auto &pop_terms : p_prior_new)
    {
        for (const double term : pop_terms)
        {
            if (!std::isfinite(term))
            {
                bump("allele_freq_prior");
            }
        }
    }
    for (const float term : drift_prior_new)
    {
        if (!std::isfinite(term))
        {
            bump("drift_prior");
        }
    }
    for (const float term : clone_slot_prior_new)
    {
        if (!std::isfinite(term))
        {
            bump("clone_slot_prior");
        }
    }
    for (const float term : founder_prior_new)
    {
        if (!std::isfinite(term))
        {
            bump("founder_prior");
        }
    }
}

float Chain::get_llik(int sample) { 
    int idx = sample * genotyping_data.num_loci;

    #ifdef HAS_EXECUTION
        float llik = std::reduce(std::execution::unseq, genotyping_llik_new.begin() + idx,
                                 genotyping_llik_new.begin() + idx + genotyping_data.num_loci);
    #else
        float llik = 0.0f;
        #pragma omp simd reduction(+:llik)
        for (int i = 0; i < genotyping_data.num_loci; ++i) {
            llik += genotyping_llik_new[idx + i];
        }
    #endif
    if (biomass_capture_llik_new.empty())
    {
        return llik;
    }
    return llik + biomass_capture_llik_new[sample];
}

float Chain::get_prior(int sample) { 
    float prior = 0.0f;
    if (params.allow_relatedness) {
        prior += relatedness_prior_new[sample];
    }
    prior += coi_prior_new[sample];
    prior += eps_neg_prior_new[sample];
    prior += eps_pos_prior_new[sample];
    if (params.num_populations > 1 and !params.fixed_labels)
    {
        prior += static_cast<float>(log_pi[z[sample]]);
    }
    return prior;
}

float Chain::get_posterior(int sample)
{
    if (!temper_obs_only_)
    {
        return get_llik(sample) * sample_temp(sample) + get_prior(sample);
    }
    const int idx = sample * static_cast<int>(genotyping_data.num_loci);
    double tx = 0.0;
    double obs = 0.0;
    for (std::size_t l = 0; l < genotyping_data.num_loci; ++l)
    {
        tx += genotyping_tx_part_new[idx + l];
        obs += genotyping_obs_part_new[idx + l];
    }
    const double tempered =
        tx + (temp == 0.0f ? 0.0 : obs * static_cast<double>(temp));
    return static_cast<float>(tempered + get_prior(sample));
}

void Chain::calculate_genotype_likelihood(int sample_idx, int locus_idx)
{
    int idx = sample_idx * genotyping_data.num_loci + locus_idx;
    if (genotyping_data.is_missing(locus_idx, sample_idx))
    {
        set_genotype_term(idx, 0.0f, 0.0f);
    }
    else
    {
        const float transmission_prob = sample_transmission(
            sample_idx, locus_idx, frequency_table(sample_idx, locus_idx),
            &log_frequency_table(sample_idx, locus_idx));
        const float obs_prob = obs_log_likelihood(
            sample_idx, locus_idx, latent_genotypes_new[locus_idx][sample_idx]);
        set_genotype_term(idx, transmission_prob, obs_prob);
    }
}

void Chain::rescore_observation(int sample, int locus)
{
    if (genotyping_data.is_missing(locus, sample))
    {
        return;
    }
    if (params.marginalize_latents)
    {
        calculate_genotype_likelihood(sample, locus);
        return;
    }
    const std::size_t idx =
        static_cast<std::size_t>(sample) * genotyping_data.num_loci + locus;
    set_genotype_term(
        idx, genotyping_tx_part_new[idx],
        obs_log_likelihood(sample, locus, latent_genotypes_new[locus][sample]));
}

void Chain::rescore_transmission(int sample, int locus)
{
    if (genotyping_data.is_missing(locus, sample))
    {
        return;
    }
    const std::size_t idx =
        static_cast<std::size_t>(sample) * genotyping_data.num_loci + locus;
    set_genotype_term(
        idx,
        sample_transmission(sample, locus, frequency_table(sample, locus),
                            &log_frequency_table(sample, locus)),
        genotyping_obs_part_new[idx]);
}

void Chain::calculate_eps_neg_likelihood(int sample_idx)
{
    sample_prior_total_.set(
        eps_neg_prior_new, sample_idx,
        sampler.get_epsilon_log_prior(eps_neg[sample_idx], params.eps_neg_alpha,
                                      params.eps_neg_beta));
}

// The kappa_i prior term (WithinHostEvenness::log_prior).
void Chain::calculate_kappa_likelihood(int sample_idx)
{
    // Exactly zero without the count model, so that the prior total is
    // untouched by a parameter it does not have.
    sample_prior_total_.set(
        kappa_prior_new, sample_idx,
        obs_.has_evenness() ? obs_.evenness().log_prior(sample_idx) : 0.0f);
}

void Chain::calculate_biomass_likelihood(int sample_idx)
{
    if (biomass_prior_new.empty())
    {
        return;
    }
    sample_prior_total_.set(
        biomass_prior_new, sample_idx,
        obs_.has_biomass() ? obs_.biomass_state().log_prior(sample_idx, params)
                           : 0.0f);
}

void Chain::calculate_biomass_capture_likelihood(int sample_idx)
{
    if (biomass_capture_llik_new.empty())
    {
        return;
    }
    double d_unused = 0.0;
    const float val = static_cast<float>(compute_biomass_capture_llik(
        sample_idx, static_cast<double>(obs_.biomass(sample_idx)), false,
        d_unused));
    if (temper_obs_only_)
    {
        genotyping_obs_total_.add(val - biomass_capture_llik_new[sample_idx]);
    }
    biomass_capture_llik_total_.set(biomass_capture_llik_new, sample_idx, val);
}

void Chain::calculate_eps_pos_likelihood(int sample_idx)
{
    sample_prior_total_.set(
        eps_pos_prior_new, sample_idx,
        eps_pos_log_prior_val(sample_idx, eps_pos[sample_idx]));
}

// The prior on a sample's within-host structure beyond its COI: Beta(r)
// under the relatedness model, Binom(B | J, omega) under co-transmission.
// One slot either way, so the running prior total is unchanged.
void Chain::calculate_relatedness_likelihood(int sample_idx)
{
    if (params.co_transmission)
    {
        sample_prior_total_.set(
            relatedness_prior_new, sample_idx,
            static_cast<float>(log_b_prior(m[sample_idx], b[sample_idx],
                                           omega[omega_group(sample_idx)])));
        return;
    }
    sample_prior_total_.set(
        relatedness_prior_new, sample_idx,
        sampler.get_relatedness_log_prior(r[sample_idx], params.r_alpha,
                                          params.r_beta));
}

void Chain::calculate_coi_likelihood(int sample_idx)
{
    sample_prior_total_.set(
        coi_prior_new, sample_idx,
        sampler.get_coi_log_prior(m[sample_idx], coi_mean(sample_idx)));
}

void Chain::calculate_mean_coi_likelihood(int group)
{
    mean_coi_hyper_prior_new[group] = sampler.get_coi_mean_log_hyper_prior(
        mean_coi[group], params.mean_coi_shape, params.mean_coi_scale);
}

/*
 * Dirichlet concentration for population `pop`'s table at `locus`:
 * offset + theta_k * p_anc, theta_k = (1 - F_k) / F_k. With offset 0 (the
 * default) this is the F-model of Falush et al.: prior mean p_anc, variance
 * F_k p_anc (1 - p_anc), so F_k is on the F_ST scale. Concentrations below
 * one make the density unbounded at the boundary, which is a legitimate
 * feature of the prior (an allele rare in the ancestor and unobserved in a
 * population is probably near zero there) and which the logit random walk
 * handles now that its Jacobian is right. offset 1 bounds the density but
 * pulls the prior mean toward uniform.
 */
double Chain::f_model_p_log_prior(int pop, int locus) const
{
    const double theta =
        (1.0 - static_cast<double>(drift[pop])) / static_cast<double>(drift[pop]);
    return math_fast::f_model_dirichlet_log_prior(
        log_p[pop][locus], log_p_anc[locus], theta,
        static_cast<double>(params.ancestral_offset));
}

void Chain::sample_f_model_log_p_locus(double theta, int locus,
                                       std::vector<double> &log_out,
                                       Sampler &rng) const
{
    // Lower bound keeps the log-Gamma shape strictly positive even if
    // log_p_anc is so negative that theta * exp(log_p_anc) underflows double.
    constexpr double min_sample_dirichlet_alpha = 1e-100;
    const auto &log_anc = log_p_anc[locus];
    const double offset = static_cast<double>(params.ancestral_offset);
    std::vector<double> shape(log_anc.size());
    for (std::size_t a = 0; a < log_anc.size(); ++a)
    {
        shape[a] = std::max(offset + theta * std::exp(log_anc[a]),
                            min_sample_dirichlet_alpha);
    }
    rng.sample_log_dirichlet(shape, log_out);
}

void Chain::sample_f_model_log_p_locus(double theta, int locus,
                                       std::vector<double> &log_out)
{
    sample_f_model_log_p_locus(theta, locus, log_out, sampler);
}

/*
 * The ancestral table enters the posterior only through the K tables'
 * Dirichlet priors (and its own flat prior), so its conditional at a locus
 * is the product of those K densities as functions of p_anc. Same
 * one-allele log-space logit random walk as the tables, with the Jacobian.
 */
template <typename Rng, bool Parallel>
void Chain::update_p_anc_locus(int j, int iteration, Rng &rng,
                               std::vector<double> &log_anc_prop,
                               std::vector<double> &log_anc_prev)
{
    const int num_populations = params.num_populations;
    auto &log_anc = log_p_anc[j];
    const int k = static_cast<int>(log_anc.size());
    int rep = k;
    while (--rep >= 0)
    {
        const int idx = rng.sample_random_int(0, k - 1);
        ++p_anc_attempt[j][idx];

        bool ok = false;
        const double logAdj = math_fast::propose_log_simplex_salt(
            log_anc, idx, p_anc_var[j][idx], rng, log_anc_prop, ok);
        if (!ok)
        {
            continue;
        }

        log_anc_prev = log_anc;
        log_anc = log_anc_prop;
        sync_p_anc_locus_from_log_p_anc(j);

        double log_ratio = 0.0;
        double new_prior = 0.0;
        if constexpr (!Parallel)
        {
            for (int pop = 0; pop < num_populations; ++pop)
            {
                calculate_p_prior(pop, j);
            }
            new_prior = calc_new_prior();
            log_ratio = new_prior - prior + logAdj;
        }
        else
        {
            LocalDelta prior_d;
            for (int pop = 0; pop < num_populations; ++pop)
            {
                const double new_pp = f_model_p_log_prior(pop, j);
                prior_d.add_term(p_prior_old[pop][j], new_pp);
                p_prior_new[pop][j] = new_pp;
            }
            log_ratio = prior_d.delta(1.0) + logAdj;
        }

        if (mh_reject_rng(rng, log_ratio))
        {
            log_anc = log_anc_prev;
            sync_p_anc_locus_from_log_p_anc(j);
            if constexpr (!Parallel)
            {
                for (int pop = 0; pop < num_populations; ++pop)
                {
                    restore_p_prior(pop, j);
                }
            }
            else
            {
                for (int pop = 0; pop < num_populations; ++pop)
                {
                    p_prior_new[pop][j] = p_prior_old[pop][j];
                }
            }
        }
        else
        {
            if constexpr (!Parallel)
            {
                prior = new_prior;
                for (int pop = 0; pop < num_populations; ++pop)
                {
                    save_p_prior(pop, j);
                }
            }
            else
            {
                for (int pop = 0; pop < num_populations; ++pop)
                {
                    p_prior_old[pop][j] = p_prior_new[pop][j];
                }
            }
            ++p_anc_accept[j][idx];
        }

        if (iteration < params.burnin and p_anc_attempt[j][idx] > 15)
        {
            const float rate = (p_anc_accept[j][idx] + 1) /
                               (float(p_anc_attempt[j][idx]) + 1);
            p_anc_var[j][idx] +=
                (rate - .23) / std::pow(p_anc_attempt[j][idx], .5);
            p_anc_var[j][idx] = std::max(p_anc_var[j][idx], .01f);
        }
    }
}

void Chain::update_p_anc(int iteration)
{
    if (!uses_f_model() or !params.sample_ancestral)
    {
        return;
    }
    if (params.freq_use_nuts)
    {
        update_p_anc_nuts(iteration);
        return;
    }

    const std::size_t num_loci = genotyping_data.num_loci;
    if (!use_parallel_kernels())
    {
        for (std::size_t j = 0; j < num_loci; ++j)
        {
            update_p_anc_locus<Sampler, false>(static_cast<int>(j), iteration,
                                               sampler, log_p_prop_,
                                               log_p_prev_);
        }
    }
    else
    {
        ensure_worker_scratch();
        dispatch_parallel_for(num_loci, [&](std::size_t j, std::size_t tid) {
            auto &ws = worker_scratch_.slots[tid];
            moire_parallel::DetRng rng(
                chain_seed_, static_cast<std::uint64_t>(iteration),
                moire_parallel::DetMoveTag::UpdatePAnc,
                static_cast<std::uint32_t>(j));
            update_p_anc_locus<moire_parallel::DetRng, true>(
                static_cast<int>(j), iteration, rng, ws.log_p_prop,
                ws.log_p_prev);
        });
        resync_totals();
    }
}

void Chain::calculate_p_prior(int pop, int locus)
{
    if (!uses_f_model())
    {
        return;
    }
    f_model_prior_total_.set(p_prior_new[pop], locus,
                             f_model_p_log_prior(pop, locus));
}

/*
 * With no members, a population's drift and tables have no data term and the
 * block's full conditional is exactly the F-model prior, so draw the block
 * directly: F_k from its Beta, then each table from its Dirichlet. This is
 * exact where a random walk on the block would be slow, and it is what keeps
 * an empty population's tables near the ancestral one so it can be
 * reoccupied.
 */
void Chain::draw_empty_population_from_prior(int pop)
{
    drift[pop] = sampler.sample_beta_truncated(drift_a, drift_b, min_drift,
                                               params.max_population_drift);
    calculate_drift_prior(pop);
    drift_prior_old[pop] = drift_prior_new[pop];

    const double theta = static_cast<double>(drift_to_theta(drift[pop]));
    for (std::size_t j = 0; j < genotyping_data.num_loci; ++j)
    {
        sample_f_model_log_p_locus(theta, static_cast<int>(j), log_p[pop][j]);
        sync_p_locus_from_log_p(pop, static_cast<int>(j));
        calculate_p_prior(pop, static_cast<int>(j));
        save_p_prior(pop, static_cast<int>(j));
    }
    prior = calc_new_prior();
}

// The drift prior is Beta(a, b) truncated to
// [min_drift, params.max_population_drift]. The normalising constant matters
// once (a, b) are sampled: without it a prior mean near either bound is
// penalised by the mass the truncation removes.
float Chain::log_drift_density(float f, float a, float b)
{
    return sampler.dbeta_truncated(f, a, b, min_drift,
                                   params.max_population_drift);
}

float Chain::sample_drift_prior()
{
    return sampler.sample_beta_truncated(drift_a, drift_b, min_drift,
                                         params.max_population_drift);
}

void Chain::calculate_drift_prior(int pop)
{
    f_model_prior_total_.set(drift_prior_new, pop,
                             log_drift_density(drift[pop], drift_a, drift_b));
}

// Hyperprior on the drift prior: mean ~ Uniform(0, 1) contributes nothing;
// concentration ~ Gamma(shape 2, scale 10).
void Chain::calculate_drift_hyper_prior()
{
    if (!uses_f_model() or !params.hierarchical_drift)
    {
        drift_hyper_prior_new = 0.0f;
        return;
    }
    drift_hyper_prior_new =
        sampler.dgamma(drift_a + drift_b, drift_conc_shape, drift_conc_scale, true);
}

/*
 * The drift prior's (mean, concentration) see the drifts of the occupied
 * populations only. An empty population's drift is a draw from the current
 * prior with no data behind it; including it would anchor the
 * hyperparameters where they were. It is marginalised out of this step and
 * the population is redrawn from the updated prior immediately after, which
 * keeps the pair of steps a valid partially collapsed Gibbs update.
 */
void Chain::update_drift_hyper(int iteration)
{
    if (!uses_f_model() or !params.hierarchical_drift)
    {
        return;
    }
    if (params.freq_use_nuts)
    {
        update_drift_hyper_nuts(iteration);
        return;
    }

    auto log_occupied = [&](float a, float b) {
        float sum = 0.0f;
        for (int pop = 0; pop < params.num_populations; ++pop)
        {
            if (!samples_by_population_[pop].empty())
            {
                sum += log_drift_density(drift[pop], a, b);
            }
        }
        return sum;
    };

    bool changed = false;

    // Mean, logit random walk. Uniform prior on the mean cancels; the
    // adjustment is the logit Jacobian.
    {
        const float kappa = drift_a + drift_b;
        const float mu = drift_a / kappa;
        const auto prop_adj = sampler.sample_constrained(
            mu, drift_mean_var, drift_mean_min, drift_mean_max);
        const float prop_mu = std::get<0>(prop_adj);
        const float a = prop_mu * kappa;
        const float b = (1.0f - prop_mu) * kappa;
        const float ratio = log_occupied(a, b) - log_occupied(drift_a, drift_b) +
                            std::get<1>(prop_adj);
        if (!mh_reject(ratio))
        {
            drift_a = a;
            drift_b = b;
            ++drift_mean_accept;
            changed = true;
        }
    }

    // Concentration, log random walk; the adjustment is log(prop / curr).
    {
        const float kappa = drift_a + drift_b;
        const float mu = drift_a / kappa;
        const float prop_kappa =
            kappa * std::exp(sampler.sample_epsilon(0.0f, drift_conc_var));
        const float a = mu * prop_kappa;
        const float b = (1.0f - mu) * prop_kappa;
        const float ratio =
            log_occupied(a, b) - log_occupied(drift_a, drift_b) +
            sampler.dgamma(prop_kappa, drift_conc_shape, drift_conc_scale, true) -
            sampler.dgamma(kappa, drift_conc_shape, drift_conc_scale, true) +
            std::log(prop_kappa) - std::log(kappa);
        if (prop_kappa > drift_conc_min and !mh_reject(ratio))
        {
            drift_a = a;
            drift_b = b;
            ++drift_conc_accept;
            changed = true;
        }
    }

    if (changed)
    {
        for (int pop = 0; pop < params.num_populations; ++pop)
        {
            if (samples_by_population_[pop].empty())
            {
                draw_empty_population_from_prior(pop);
            }
            else
            {
                calculate_drift_prior(pop);
                drift_prior_old[pop] = drift_prior_new[pop];
            }
        }
        calculate_drift_hyper_prior();
        prior = calc_new_prior();
    }

    if (iteration < params.burnin and iteration > 15)
    {
        const float scale = std::pow(iteration + 1, .5f);
        drift_mean_var += (drift_mean_accept / float(iteration) - .23f) / scale;
        drift_mean_var = std::max(drift_mean_var, .01f);
        drift_conc_var += (drift_conc_accept / float(iteration) - .23f) / scale;
        drift_conc_var = std::max(drift_conc_var, .01f);
    }
}

void Chain::save_p_prior(int pop, int locus)
{
    if (uses_f_model())
    {
        p_prior_old[pop][locus] = p_prior_new[pop][locus];
    }
}

void Chain::restore_p_prior(int pop, int locus)
{
    if (uses_f_model())
    {
        f_model_prior_total_.set(p_prior_new[pop], locus,
                                 p_prior_old[pop][locus]);
    }
}

void Chain::calculate_population_prior()
{
    // Fixed labels are data, not a draw from the mixture.
    if (params.num_populations == 1 or params.fixed_labels)
    {
        population_prior_new = 0.0f;
        return;
    }
    double res = math_fast::dirichlet_log_prior_from_log_p(
        log_pi, params.population_concentration);
    for (int k = 0; k < params.num_populations; ++k)
    {
        if (!samples_by_population_[k].empty())
        {
            res += static_cast<double>(samples_by_population_[k].size()) *
                   log_pi[k];
        }
    }
    population_prior_new = static_cast<float>(res);
}

void Chain::initialize_likelihood()
{
    const int num_samples = genotyping_data.num_samples;
    const int num_loci = genotyping_data.num_loci;

    if (params.site_field)
    {
        refresh_site_field();
    }

    obs_.reset(num_samples, num_loci);
    for (int i = 0; i < num_samples; ++i)
    {
        compute_obs_terms(i);
        obs_.save(i);
    }

    genotyping_llik_new.resize(num_samples * num_loci);
    genotyping_llik_old.resize(num_samples * num_loci);
    genotyping_tx_part_new.resize(num_samples * num_loci);
    genotyping_tx_part_old.resize(num_samples * num_loci);
    genotyping_obs_part_new.resize(num_samples * num_loci);
    genotyping_obs_part_old.resize(num_samples * num_loci);

    eps_neg_prior_new.resize(num_samples);
    eps_neg_prior_old.resize(num_samples);
    eps_pos_prior_new.resize(num_samples);
    kappa_prior_new.resize(num_samples);
    kappa_prior_old.resize(num_samples);
    eps_pos_prior_old.resize(num_samples);
    if (obs_.has_biomass())
    {
        biomass_prior_new.assign(num_samples, 0.0f);
        biomass_prior_old.assign(num_samples, 0.0f);
    }
    else
    {
        biomass_prior_new.clear();
        biomass_prior_old.clear();
    }
    if (params.biomass_dropout and params.include_zero_read_loci)
    {
        biomass_capture_llik_new.assign(num_samples, 0.0f);
        biomass_capture_llik_old.assign(num_samples, 0.0f);
    }
    else
    {
        biomass_capture_llik_new.clear();
        biomass_capture_llik_old.clear();
    }
    relatedness_prior_new.resize(num_samples);
    relatedness_prior_old.resize(num_samples);
    coi_prior_new.resize(num_samples);
    coi_prior_old.resize(num_samples);

    for (std::size_t ii = 0; ii < genotyping_data.num_samples; ++ii)
    {
        for (std::size_t jj = 0; jj < genotyping_data.num_loci; ++jj)
        {
            calculate_genotype_likelihood(ii, jj);
            save_genotype_likelihood(ii, jj);
        }
        if (!biomass_capture_llik_new.empty())
        {
            calculate_biomass_capture_likelihood(static_cast<int>(ii));
            save_biomass_capture_likelihood(static_cast<int>(ii));
        }
    }

    for (size_t ii = 0; ii < genotyping_data.num_samples; ii++)
    {
        const float eps_neg_prior = sampler.get_epsilon_log_prior(
            eps_neg[ii], params.eps_neg_alpha, params.eps_neg_beta);
        const float eps_pos_prior =
            eps_pos_log_prior_val(static_cast<int>(ii), eps_pos[ii]);

        // Beta(r) under relatedness, Binom(B | J, omega) under
        // co-transmission: the same slot, so let the accessor decide.
        const float relatedness_prior =
            params.co_transmission
                ? static_cast<float>(log_b_prior(m[ii], b[ii],
                                                 omega[omega_group(ii)]))
                : sampler.get_relatedness_log_prior(r[ii], params.r_alpha,
                                                    params.r_beta);

        const float coi_prior = sampler.get_coi_log_prior(m[ii], coi_mean(ii));

        eps_neg_prior_old[ii] = eps_neg_prior;
        eps_neg_prior_new[ii] = eps_neg_prior;
        calculate_kappa_likelihood(ii);
        kappa_prior_old[ii] = kappa_prior_new[ii];
        if (!biomass_prior_new.empty())
        {
            calculate_biomass_likelihood(static_cast<int>(ii));
            biomass_prior_old[ii] = biomass_prior_new[ii];
        }
        eps_pos_prior_old[ii] = eps_pos_prior;
        eps_pos_prior_new[ii] = eps_pos_prior;
        relatedness_prior_old[ii] = relatedness_prior;
        relatedness_prior_new[ii] = relatedness_prior;
        coi_prior_old[ii] = coi_prior;
        coi_prior_new[ii] = coi_prior;
    }

    mean_coi_hyper_prior_old.assign(num_coi_groups(), 0.0f);
    mean_coi_hyper_prior_new.assign(num_coi_groups(), 0.0f);
    for (int g = 0; g < num_coi_groups(); ++g)
    {
        calculate_mean_coi_likelihood(g);
        save_mean_coi_likelihood(g);
    }

    calculate_population_prior();
    population_prior_old = population_prior_new;

    if (uses_f_model())
    {
        for (int k = 0; k < params.num_populations; ++k)
        {
            calculate_drift_prior(k);
            drift_prior_old[k] = drift_prior_new[k];
            for (std::size_t j = 0; j < num_loci; ++j)
            {
                calculate_p_prior(k, j);
                p_prior_old[k][j] = p_prior_new[k][j];
            }
        }
    }

    if (params.clone_sharing)
    {
        count_clone_carriers();
        // Families take their clones' populations. With free origins a
        // clone's population is its origin, part of the state.
        if (params.free_origin)
        {
            for (auto &meta : clones_)
            {
                if (meta.is_live() and meta.population == no_population)
                {
                    meta.population = 0;
                }
            }
        }
        else
        {
            index_clone_populations();
        }
        if (two_origins())
        {
            for (auto &meta : clones_)
            {
                if (meta.is_live() and meta.outsider == no_population)
                {
                    meta.outsider = 0;
                }
            }
        }
        count_family_clones();
        for (int ii = 0; ii < num_samples; ++ii)
        {
            calculate_clone_slot_prior(ii);
            save_clone_slot_prior(ii);
        }
        for (int jj = 0; jj < num_loci; ++jj)
        {
            calculate_founder_prior(jj);
            save_founder_prior(jj);
        }
        calculate_clone_hyper_prior();
    }

    resync_totals();
}

void Chain::save_genotype_likelihood(int sample_idx, int locus_idx)
{
    const int idx = sample_idx * genotyping_data.num_loci + locus_idx;

    genotyping_llik_old.at(idx) = genotyping_llik_new.at(idx);
    genotyping_tx_part_old[idx] = genotyping_tx_part_new[idx];
    genotyping_obs_part_old[idx] = genotyping_obs_part_new[idx];
}

void Chain::save_eps_neg_likelihood(int sample_idx)
{
    eps_neg_prior_old[sample_idx] = eps_neg_prior_new[sample_idx];
}

void Chain::save_kappa_likelihood(int sample_idx)
{
    kappa_prior_old[sample_idx] = kappa_prior_new[sample_idx];
}

void Chain::save_biomass_likelihood(int sample_idx)
{
    if (!biomass_prior_old.empty())
    {
        biomass_prior_old[sample_idx] = biomass_prior_new[sample_idx];
    }
}

void Chain::save_biomass_capture_likelihood(int sample_idx)
{
    if (!biomass_capture_llik_old.empty())
    {
        biomass_capture_llik_old[sample_idx] =
            biomass_capture_llik_new[sample_idx];
    }
}

void Chain::save_eps_pos_likelihood(int sample_idx)
{
    eps_pos_prior_old[sample_idx] = eps_pos_prior_new[sample_idx];
}

void Chain::save_relatedness_likelihood(int sample_idx)
{
    relatedness_prior_old[sample_idx] = relatedness_prior_new[sample_idx];
}

void Chain::save_coi_likelihood(int sample_idx)
{
    coi_prior_old[sample_idx] = coi_prior_new[sample_idx];
}

void Chain::save_mean_coi_likelihood(int group)
{
    mean_coi_hyper_prior_old[group] = mean_coi_hyper_prior_new[group];
}

void Chain::restore_genotype_likelihood(int sample_idx, int locus_idx)
{
    const int idx = sample_idx * genotyping_data.num_loci + locus_idx;
    genotyping_llik_total_.set(genotyping_llik_new, idx, genotyping_llik_old[idx]);
    if (temper_obs_only_)
    {
        genotyping_tx_total_.set(genotyping_tx_part_new, idx,
                                 genotyping_tx_part_old[idx]);
        genotyping_obs_total_.set(genotyping_obs_part_new, idx,
                                  genotyping_obs_part_old[idx]);
    }
    else
    {
        genotyping_tx_part_new[idx] = genotyping_tx_part_old[idx];
        genotyping_obs_part_new[idx] = genotyping_obs_part_old[idx];
    }
}

void Chain::restore_eps_neg_likelihood(int sample_idx)
{
    sample_prior_total_.set(eps_neg_prior_new, sample_idx,
                            eps_neg_prior_old[sample_idx]);
}

void Chain::restore_eps_pos_likelihood(int sample_idx)
{
    sample_prior_total_.set(eps_pos_prior_new, sample_idx,
                            eps_pos_prior_old[sample_idx]);
}

void Chain::restore_kappa_likelihood(int sample_idx)
{
    sample_prior_total_.set(kappa_prior_new, sample_idx,
                            kappa_prior_old[sample_idx]);
}

void Chain::restore_biomass_likelihood(int sample_idx)
{
    if (!biomass_prior_new.empty())
    {
        sample_prior_total_.set(biomass_prior_new, sample_idx,
                                biomass_prior_old[sample_idx]);
    }
}

void Chain::restore_biomass_capture_likelihood(int sample_idx)
{
    if (!biomass_capture_llik_new.empty())
    {
        const float old_val = biomass_capture_llik_old[sample_idx];
        if (temper_obs_only_)
        {
            genotyping_obs_total_.add(old_val -
                                      biomass_capture_llik_new[sample_idx]);
        }
        biomass_capture_llik_total_.set(biomass_capture_llik_new, sample_idx,
                                        old_val);
    }
}

void Chain::restore_relatedness_likelihood(int sample_idx)
{
    sample_prior_total_.set(relatedness_prior_new, sample_idx,
                            relatedness_prior_old[sample_idx]);
}

void Chain::restore_coi_likelihood(int sample_idx)
{
    sample_prior_total_.set(coi_prior_new, sample_idx,
                            coi_prior_old[sample_idx]);
}

void Chain::restore_mean_coi_likelihood(int group)
{
    mean_coi_hyper_prior_new[group] = mean_coi_hyper_prior_old[group];
}

void Chain::set_llik(float llik) { this->llik = llik; }

void Chain::set_temp(float temp) { this->temp = temp; }

float Chain::get_temp() { return this->temp; }

Chain::Chain(GenotypingData genotyping_data, Parameters params, float temp,
             std::uint32_t seed)
    : genotyping_data(genotyping_data),
      params(params),
      sampler(seed),
      chain_seed_(seed),
      obs_(make_observation_model(params, GenotypingData::has_reads),
           params.biomass_dropout, params.eps_pos_density),
      transmission_(params.max_coi,
                    params.co_transmission or !params.allow_relatedness),
      egf_marginal_(params.max_coi)
{
    sampler.set_coi_cap(params.max_coi);
    lineage_weights_.resize(params.max_coi);
    log_int_.resize(params.max_coi + 1);
    for (int n = 1; n <= params.max_coi; ++n)
    {
        log_int_[n] = std::log(static_cast<double>(n));
    }
    observed_count_.assign(
        genotyping_data.num_samples * genotyping_data.num_loci, 0);
    for (std::size_t i = 0; i < genotyping_data.num_samples; ++i)
    {
        for (std::size_t l = 0; l < genotyping_data.num_loci; ++l)
        {
            const auto &observed = genotyping_data.get_observed_alleles(l, i);
            observed_count_[i * genotyping_data.num_loci + l] =
                std::accumulate(observed.begin(), observed.end(), 0);
        }
    }
    if (params.population_coi)
    {
        population_parameters_.push_back(&mean_coi_parameter);
    }
    if (params.co_transmission)
    {
        population_parameters_.push_back(&co_transmission_fraction_parameter);
    }
    mean_coi_accept.assign(num_coi_groups(), 0);
    mean_coi_var.assign(num_coi_groups(), 1.0f);
    mean_coi.resize(num_coi_groups());
    for (float &lambda : mean_coi)
    {
        lambda = sampler.sample_gamma_truncated(
            params.mean_coi_shape, params.mean_coi_scale, min_mean_coi,
            static_cast<float>(params.max_coi));
    }
    all_samples_.resize(genotyping_data.num_samples);
    std::iota(all_samples_.begin(), all_samples_.end(), 0);
    llik = std::numeric_limits<float>::lowest();
    this->temp = temp;
    build_kin_neighbours();

    initialize_parameters();
}
