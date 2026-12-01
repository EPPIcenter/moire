#include "chain.h"

#include "count_observation_model.h"
#include "math_fast.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace
{
// Per-sample 3D dense-mass NUTS configuration for the read-count observation
// parameters (logit(eps_pos), logit(eps_neg), log(kappa)). A max_tree_depth
// of 4 allows up to 2^4 - 1 = 15 leapfrog steps per transition.
// target_accept = 0.8 follows Hoffman & Gelman (2014) for well-conditioned
// low-dimensional targets (higher values increase leapfrog cost without
// materially reducing the already <0.01% divergence rate); initial_step = 0.2
// is conservative on the logit/log scale so adaptation avoids immediate
// boundary overshoot before find_reasonable_step_size() refines it.
constexpr int count_sample_nuts_dim = 3;
constexpr int count_sample_max_tree_depth = 4;
constexpr double count_sample_target_accept = 0.8;
constexpr double count_sample_initial_step = 0.2;

constexpr block_nuts::BlockNutsConfig count_sample_nuts_cfg{
    count_sample_max_tree_depth,
    count_sample_target_accept,
    count_sample_initial_step,
    block_nuts::default_min_step_size,
    block_nuts::default_max_step_size,
    block_nuts::default_divergence_threshold};

// Proposal-SD bounds when syncing Chain::eps_pos_var / eps_neg_var (used by
// Chain::update_samples via Sampler::sample_constrained on the logit scale)
// from NUTS's adapted diagonal posterior SD during burn-in. Lower bound matches
// update_eps_pos() / update_eps_neg().
constexpr float nuts_sample_prop_sd_min = 0.01f;
constexpr float nuts_sample_prop_sd_max = 5.0f;

// Numerical domain boundaries matching MOIRE's float state guards in
// update_eps_pos(), update_eps_neg(), and update_kappa().
constexpr double nuts_eps_min = 1e-32;
constexpr double nuts_eps_max = static_cast<double>(max_fraction);
constexpr double nuts_kappa_min = 1e-6;
constexpr double nuts_kappa_max = 1e6;
constexpr float nuts_eps_min_f = 0.0f;
constexpr float nuts_eps_max_f = 1.0f;
constexpr float nuts_kappa_min_f = 1e-6f;
constexpr float nuts_kappa_max_f = 1e6f;

double log_beta_fn(double a, double b) noexcept
{
    return math_fast::fast_lgamma_pos(a) + math_fast::fast_lgamma_pos(b) -
           math_fast::fast_lgamma_pos(a + b);
}

bool valid_count_sample_floats(float ep_f, float en_f, float k_f) noexcept
{
    return std::isfinite(ep_f) and ep_f > nuts_eps_min_f and
           ep_f < nuts_eps_max_f and std::isfinite(en_f) and
           en_f > nuts_eps_min_f and en_f < nuts_eps_max_f and
           std::isfinite(k_f) and k_f > nuts_kappa_min_f and
           k_f < nuts_kappa_max_f;
}
}  // namespace

void Chain::initialize_within_host_nuts()
{
    count_sample_nuts_.clear();

    if (!params.within_host_use_nuts)
    {
        return;
    }

    if (params.count_observation and obs_.has_evenness())
    {
        const std::size_t n = genotyping_data.num_samples;
        count_sample_nuts_.resize(n);
        const std::vector<std::vector<int>> blk3 = {{0, 1, 2}};
        for (std::size_t i = 0; i < n; ++i)
        {
            count_sample_nuts_[i].init(count_sample_nuts_dim, params.burnin,
                                       blk3,
                                       count_sample_nuts_cfg.initial_step_size);
        }
    }
}

void Chain::prepare_count_eval_cache_into(int sample,
                                          CountSampleNutsScratch &sc) const
{
    const std::size_t num_loci = genotyping_data.num_loci;
    sc.obs_row.assign(num_loci, Observation{});
    sc.latent_row.assign(num_loci, nullptr);
    for (std::size_t l = 0; l < num_loci; ++l)
    {
        if (genotyping_data.is_missing(l, sample))
        {
            continue;
        }
        sc.obs_row[l] = observation_at(static_cast<int>(l), sample);
        sc.latent_row[l] = &latent_genotypes_new[l][sample];
    }
    const auto &model =
        static_cast<const CountObservationModel &>(obs_.model());
    model.prepare_eval_cache(sc.obs_row, sc.latent_row,
                             GenotypingData::bucket_depths,
                             error_state(sample).max_latent, sc.eval_cache);
}

void Chain::prepare_count_eval_cache(int sample)
{
    prepare_count_eval_cache_into(sample, serial_count_nuts_scratch_);
    count_eval_cache_ = serial_count_nuts_scratch_.eval_cache;
}

double Chain::count_sample_potential_and_grad_with(
    int sample, const double *q, double *grad_u,
    CountSampleEvalCache &cache) const
{
    const double pos_inf = std::numeric_limits<double>::infinity();
    const double u_ep = q[0];
    const double u_en = q[1];
    const double v_k = q[2];
    if (!std::isfinite(u_ep) or !std::isfinite(u_en) or !std::isfinite(v_k))
    {
        return pos_inf;
    }
    const double ep = math_fast::sigmoid(u_ep);
    const double en = math_fast::sigmoid(u_en);
    const double k = std::exp(v_k);

    if (!(ep > nuts_eps_min and ep < nuts_eps_max) or
        !(en > nuts_eps_min and en < nuts_eps_max) or
        !(k > nuts_kappa_min and k < nuts_kappa_max))
    {
        return pos_inf;
    }
    if (!valid_count_sample_floats(static_cast<float>(ep),
                                   static_cast<float>(en),
                                   static_cast<float>(k)))
    {
        return pos_inf;
    }

    const auto &model =
        static_cast<const CountObservationModel &>(obs_.model());
    double d_ep = 0.0;
    double d_en = 0.0;
    double d_k = 0.0;
    const double ll =
        model.log_likelihood_and_grad(cache, ep, en, k, d_ep, d_en, d_k);
    if (!std::isfinite(ll))
    {
        return pos_inf;
    }

    const double w = static_cast<double>(sample_temp(sample));

    // Beta priors + logit Jacobians: (alpha - 1) log p + (beta - 1) log(1 - p)
    // + log(p(1 - p)) = alpha log p + beta log(1 - p) - log B(alpha, beta).
    const double a_ep = static_cast<double>(params.eps_pos_alpha);
    const double b_ep = static_cast<double>(params.eps_pos_beta);
    const double lp_ep = a_ep * math_fast::log_sigmoid(u_ep) +
                         b_ep * math_fast::log1m_sigmoid(u_ep) -
                         log_beta_fn(a_ep, b_ep);
    const double d_lp_ep = a_ep - (a_ep + b_ep) * ep;

    const double a_en = static_cast<double>(params.eps_neg_alpha);
    const double b_en = static_cast<double>(params.eps_neg_beta);
    const double jac_en = probe_drop_eps_neg_jacobian_ ? 0.0 : 1.0;
    const double a_en_eff = (a_en - 1.0) + jac_en;
    const double b_en_eff = (b_en - 1.0) + jac_en;
    const double lp_en = a_en_eff * math_fast::log_sigmoid(u_en) +
                         b_en_eff * math_fast::log1m_sigmoid(u_en) -
                         log_beta_fn(a_en, b_en);
    const double d_lp_en = a_en_eff - (a_en_eff + b_en_eff) * en;

    // Lognormal prior on within-host evenness + log-transform Jacobian:
    // (-0.5 * ((v - mu)/sigma)^2 - log(sigma) - v) + v.
    const WithinHostEvenness &ev = obs_.evenness();
    const double mu = static_cast<double>(ev.mu);
    const double sigma = static_cast<double>(ev.sigma);
    const double inv_s2 = 1.0 / (sigma * sigma);
    const double diff = v_k - mu;
    const double lp_k = -0.5 * diff * diff * inv_s2 - std::log(sigma);
    const double d_lp_k = -diff * inv_s2;

    const double log_target = w * ll + lp_ep + lp_en + lp_k;
    grad_u[0] = -(w * d_ep * ep * (1.0 - ep) + d_lp_ep);
    grad_u[1] = -(w * d_en * en * (1.0 - en) + d_lp_en);
    grad_u[2] = -(w * d_k * k + d_lp_k);
    return -log_target;
}

double Chain::count_sample_potential_and_grad(int sample, const double *q,
                                              double *grad_u)
{
    return count_sample_potential_and_grad_with(sample, q, grad_u,
                                                count_eval_cache_);
}

template <typename Rng, bool Parallel>
void Chain::update_within_host_count_nuts_sample(
    int i, int iteration, Rng &rng, CountSampleNutsScratch &sc,
    Sampler::BetaLogTerms const &ep_terms,
    Sampler::BetaLogTerms const &en_terms)
{
    WithinHostEvenness &ev = obs_.evenness();
    const auto normal01 = [&rng]() -> double {
        return static_cast<double>(rng.sample_normal(0.0f, 1.0f));
    };
    const auto uniform01 = [&rng]() -> double {
        return static_cast<double>(rng.sample_unif());
    };

    prepare_count_eval_cache_into(i, sc);
    sc.q.resize(count_sample_nuts_dim);
    sc.q[0] = math_fast::logit(static_cast<double>(eps_pos[i]));
    sc.q[1] = math_fast::logit(static_cast<double>(eps_neg[i]));
    sc.q[2] = std::log(static_cast<double>(ev.kappa[i]));

    auto eval_fn = [this, i, &sc](const double *q, double *g) -> double {
        return count_sample_potential_and_grad_with(i, q, g, sc.eval_cache);
    };
    const bool moved = block_nuts::step(
        count_sample_nuts_[i], sc.q, eval_fn, normal01, uniform01, iteration,
        params.burnin, count_sample_nuts_cfg, sc.nuts_scratch);
    // Keep Chain::update_samples()'s logit proposal SDs aligned with the
    // NUTS-adapted marginal posterior SDs during burn-in, then leave them
    // strictly frozen for iteration >= burnin so the joint proposal kernel
    // remains time-homogeneous.
    if (iteration < params.burnin and
        !count_sample_nuts_[i].metric.blocks.empty())
    {
        const auto &inv_m = count_sample_nuts_[i].metric.blocks[0].inv_m;
        eps_pos_var[i] = std::clamp(static_cast<float>(std::sqrt(inv_m[0])),
                                    nuts_sample_prop_sd_min,
                                    nuts_sample_prop_sd_max);
        eps_neg_var[i] = std::clamp(
            static_cast<float>(std::sqrt(inv_m[count_sample_nuts_dim + 1])),
            nuts_sample_prop_sd_min, nuts_sample_prop_sd_max);
    }
    if (moved)
    {
        const float new_ep = static_cast<float>(math_fast::sigmoid(sc.q[0]));
        const float new_en = static_cast<float>(math_fast::sigmoid(sc.q[1]));
        const float new_k = static_cast<float>(std::exp(sc.q[2]));
        if (!valid_count_sample_floats(new_ep, new_en, new_k))
        {
            return;
        }
        eps_pos[i] = new_ep;
        eps_neg[i] = new_en;
        ev.kappa[i] = new_k;

        if constexpr (!Parallel)
        {
            calculate_eps_pos_likelihood(i);
            calculate_eps_neg_likelihood(i);
            calculate_kappa_likelihood(i);
            save_eps_pos_likelihood(i);
            save_eps_neg_likelihood(i);
            save_kappa_likelihood(i);

            compute_obs_terms(i);
            obs_.save(i);
            for (std::size_t l = 0; l < genotyping_data.num_loci; ++l)
            {
                rescore_observation(i, static_cast<int>(l));
                save_genotype_likelihood(i, static_cast<int>(l));
            }
        }
        else
        {
            const float ep_p = Sampler::log_dbeta_safe(new_ep, ep_terms);
            const float en_p = Sampler::log_dbeta_safe(new_en, en_terms);
            const float kp_p = ev.log_prior(i);
            eps_pos_prior_new[i] = ep_p;
            eps_pos_prior_old[i] = ep_p;
            eps_neg_prior_new[i] = en_p;
            eps_neg_prior_old[i] = en_p;
            kappa_prior_new[i] = kp_p;
            kappa_prior_old[i] = kp_p;

            obs_.compute(i, error_state(i), genotyping_data, sc.compute_row);
            obs_.save(i);
            const std::size_t num_loci = genotyping_data.num_loci;
            const std::size_t row_base = static_cast<std::size_t>(i) * num_loci;
            for (std::size_t l = 0; l < num_loci; ++l)
            {
                if (genotyping_data.is_missing(l, i))
                {
                    continue;
                }
                const std::size_t idx = row_base + l;
                const float obs_val = obs_log_likelihood(
                    i, static_cast<int>(l), latent_genotypes_new[l][i]);
                write_genotype_term_local(idx, genotyping_tx_part_new[idx],
                                          obs_val);
                save_genotype_term_local(idx);
            }
        }
        ++eps_pos_accept[i];
        ++eps_neg_accept[i];
        ++ev.accept[i];
    }
}

void Chain::update_within_host_count_nuts(int iteration)
{
    if (!obs_.has_evenness())
    {
        return;
    }
    const auto &indices = samples_in_order();
    const Sampler::BetaLogTerms ep_terms =
        sampler.beta_log_terms(params.eps_pos_alpha, params.eps_pos_beta);
    const Sampler::BetaLogTerms en_terms =
        sampler.beta_log_terms(params.eps_neg_alpha, params.eps_neg_beta);

    if (!use_parallel_kernels())
    {
        for (const int i : indices)
        {
            update_within_host_count_nuts_sample<Sampler, false>(
                i, iteration, sampler, serial_count_nuts_scratch_, ep_terms,
                en_terms);
        }
        accept_llik(calc_new_likelihood());
    }
    else
    {
        ensure_worker_scratch();
        const std::size_t n = indices.size();
        dispatch_parallel_for(n, [&](std::size_t idx, std::size_t tid) {
            const int i = indices[idx];
            moire_parallel::DetRng rng(
                chain_seed_, static_cast<std::uint64_t>(iteration),
                moire_parallel::DetMoveTag::UpdateWithinHostCountNuts,
                static_cast<std::uint32_t>(i));
            update_within_host_count_nuts_sample<moire_parallel::DetRng, true>(
                i, iteration, rng, worker_scratch_.slots[tid].count_nuts,
                ep_terms, en_terms);
        });
        resync_totals();
    }

    // Exact conjugate Gibbs update for the within-host evenness hierarchy
    // (ev.mu, ev.sigma) and refreshed log-prior total.
    update_kappa_hyper();
}
