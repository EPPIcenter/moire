#include "chain.h"

#include "count_observation_model.h"
#include "math_fast.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace
{
// Named NUTS configurations for within-host blocks.
// Small 2D-4D per-sample blocks use max_tree_depth = 4 (up to 16 leapfrog
// steps); the single cohort-wide co-transmission (omega, psi) block uses
// max_tree_depth = 5 (up to 32 leapfrog steps) to traverse the curved
// omega * psi = const ridge.
constexpr block_nuts::BlockNutsConfig count_sample_nuts_cfg{
    4,     // max_tree_depth
    0.8,   // target_accept_prob
    0.2,   // initial_step_size
    1e-5,  // min_step_size
    5.0,   // max_step_size
    block_nuts::default_divergence_threshold};

constexpr block_nuts::BlockNutsConfig count_hyper_nuts_cfg{
    4,     // max_tree_depth
    0.8,   // target_accept_prob
    0.2,   // initial_step_size
    1e-5,  // min_step_size
    5.0,   // max_step_size
    block_nuts::default_divergence_threshold};

constexpr block_nuts::BlockNutsConfig cotx_nuts_cfg{
    5,     // max_tree_depth
    0.8,   // target_accept_prob
    0.15,  // initial_step_size
    1e-5,  // min_step_size
    5.0,   // max_step_size
    block_nuts::default_divergence_threshold};

// Numerical domain boundaries matching MOIRE's float state guards in
// update_eps_pos(), update_eps_neg(), update_kappa(), update_hyper(),
// update_omega(), update_psi(), and update_eff_coi().
constexpr double nuts_eps_min = 1e-32;
constexpr double nuts_eps_max = static_cast<double>(max_fraction);
constexpr double nuts_kappa_min = 1e-6;
constexpr double nuts_kappa_max = 1e6;
constexpr double nuts_kappa_sigma_min = 1e-3;
constexpr double nuts_kappa_sigma_max = 10.0;
constexpr double nuts_cotx_prob_min = static_cast<double>(min_sampled);
constexpr double nuts_cotx_prob_max = static_cast<double>(max_fraction);
constexpr double nuts_ecoi_margin = 1e-9;
constexpr double ecoi_jump_floor_nuts = 1e-3;

double log_beta_fn(double a, double b) noexcept
{
    return math_fast::fast_lgamma_pos(a) + math_fast::fast_lgamma_pos(b) -
           math_fast::fast_lgamma_pos(a + b);
}

// Compute Binom(k | n, q) into `w[0..n]` and its derivative d/dq Binom(k | n, q)
// into `dw[0..n]` via Pascal's rule from order (n - 1), avoiding any division
// by q or (1 - q).
void binomial_weights_and_deriv(int n, double q, std::vector<double> &w_prev,
                                std::vector<double> &w,
                                std::vector<double> &dw)
{
    if (n <= 0)
    {
        w[0] = 1.0;
        dw[0] = 0.0;
        return;
    }
    const int nm1 = n - 1;
    const double comp = 1.0 - q;
    if (nm1 == 0)
    {
        w_prev[0] = 1.0;
    }
    else if (q <= 0.5)
    {
        double v = std::pow(comp, nm1);
        const double odds = q / comp;
        for (int k = 0; k <= nm1; ++k)
        {
            w_prev[k] = v;
            v *= odds * static_cast<double>(nm1 - k) /
                 static_cast<double>(k + 1);
        }
    }
    else
    {
        double v = std::pow(q, nm1);
        const double odds = comp / q;
        for (int k = nm1; k >= 0; --k)
        {
            w_prev[k] = v;
            v *= odds * static_cast<double>(k) /
                 static_cast<double>(nm1 - k + 1);
        }
    }
    for (int k = 0; k <= n; ++k)
    {
        const double prev_lo = (k > 0) ? w_prev[k - 1] : 0.0;
        const double prev_hi = (k < n) ? w_prev[k] : 0.0;
        w[k] = q * prev_lo + comp * prev_hi;
        dw[k] = static_cast<double>(n) * (prev_lo - prev_hi);
    }
}

// Fill Pascal binomial tables W[b][k] = Binom(k | b, psi) and
// dW[b][k] = d/d(psi) W[b][k] for b = 0..max_b into flat arrays of stride
// (max_b + 1).
void fill_cotx_binomial_tables(int max_b, double psi,
                               std::vector<double> &w_table,
                               std::vector<double> &dw_table)
{
    const int stride = max_b + 1;
    const std::size_t total = static_cast<std::size_t>(stride) * stride;
    if (w_table.size() < total)
    {
        w_table.resize(total);
        dw_table.resize(total);
    }
    w_table[0] = 1.0;
    dw_table[0] = 0.0;
    const double comp = 1.0 - psi;
    for (int b = 1; b <= max_b; ++b)
    {
        const double *prev = &w_table[static_cast<std::size_t>(b - 1) * stride];
        double *cur = &w_table[static_cast<std::size_t>(b) * stride];
        double *dcur = &dw_table[static_cast<std::size_t>(b) * stride];
        for (int k = 0; k <= b; ++k)
        {
            const double lo = (k > 0) ? prev[k - 1] : 0.0;
            const double hi = (k < b) ? prev[k] : 0.0;
            cur[k] = psi * lo + comp * hi;
            dcur[k] = static_cast<double>(b) * (lo - hi);
        }
    }
}
}  // namespace

void Chain::initialize_within_host_nuts()
{
    count_sample_nuts_.clear();
    count_sample_4d_nuts_.clear();
    count_hyper_nuts_ = block_nuts::BlockNutsState{};
    cotx_nuts_ = block_nuts::BlockNutsState{};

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
            count_sample_nuts_[i].init(3, params.burnin, blk3,
                                       count_sample_nuts_cfg.initial_step_size);
        }
        if (params.within_host_nuts_include_ecoi and params.allow_relatedness and
            !params.co_transmission)
        {
            count_sample_4d_nuts_.resize(n);
            const std::vector<std::vector<int>> blk4 = {{0, 1, 2, 3}};
            for (std::size_t i = 0; i < n; ++i)
            {
                count_sample_4d_nuts_[i].init(
                    4, params.burnin, blk4,
                    count_sample_nuts_cfg.initial_step_size);
            }
        }
        const std::vector<std::vector<int>> blk2 = {{0, 1}};
        count_hyper_nuts_.init(2, params.burnin, blk2,
                               count_hyper_nuts_cfg.initial_step_size);
    }

    if (params.co_transmission)
    {
        const int dim = num_omega_groups() + (params.fixed_psi ? 0 : 1);
        std::vector<std::vector<int>> blk;
        if (dim >= 2)
        {
            std::vector<int> all_idx(dim);
            std::iota(all_idx.begin(), all_idx.end(), 0);
            blk.push_back(std::move(all_idx));
        }
        cotx_nuts_.init(dim, params.burnin, blk,
                        cotx_nuts_cfg.initial_step_size);
    }
}

void Chain::prepare_count_eval_cache(int sample)
{
    const std::size_t num_loci = genotyping_data.num_loci;
    count_obs_row_.assign(num_loci, Observation{});
    count_latent_row_.assign(num_loci, nullptr);
    for (std::size_t l = 0; l < num_loci; ++l)
    {
        if (genotyping_data.is_missing(l, sample))
        {
            continue;
        }
        count_obs_row_[l] = observation_at(static_cast<int>(l), sample);
        count_latent_row_[l] = &latent_genotypes_new[l][sample];
    }
    const auto &model =
        static_cast<const CountObservationModel &>(obs_.model());
    model.prepare_eval_cache(count_obs_row_, count_latent_row_,
                             GenotypingData::bucket_depths,
                             error_state(sample).max_latent, count_eval_cache_);
}

double Chain::count_sample_potential_and_grad(int sample, const double *q,
                                              double *grad_u)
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
    const float ep_f = static_cast<float>(ep);
    const float en_f = static_cast<float>(en);
    const float k_f = static_cast<float>(k);
    if (!(ep_f > 0.0f and ep_f < 1.0f) or !(en_f > 0.0f and en_f < 1.0f) or
        !(k_f > 1e-6f and k_f < 1e6f))
    {
        return pos_inf;
    }

    const auto &model =
        static_cast<const CountObservationModel &>(obs_.model());
    double d_ep = 0.0;
    double d_en = 0.0;
    double d_k = 0.0;
    const double ll = model.log_likelihood_and_grad(count_eval_cache_, ep, en,
                                                    k, d_ep, d_en, d_k);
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
    const double lp_en = a_en * math_fast::log_sigmoid(u_en) +
                         b_en * math_fast::log1m_sigmoid(u_en) -
                         log_beta_fn(a_en, b_en);
    const double d_lp_en = a_en - (a_en + b_en) * en;

    // Lognormal prior on kappa + log-transform Jacobian:
    // (-0.5 * ((v - mu)/sigma)^2 - log(sigma) - v) + v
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

double Chain::count_hyper_potential_and_grad(double mean_lk, double centered_ss,
                                             int n_samples, const double *q,
                                             double *grad_u) const
{
    const double pos_inf = std::numeric_limits<double>::infinity();
    const double mu = q[0];
    const double log_sigma = q[1];
    if (!std::isfinite(mu) or !std::isfinite(log_sigma))
    {
        return pos_inf;
    }
    const double sigma = std::exp(log_sigma);
    if (!(sigma > nuts_kappa_sigma_min and sigma < nuts_kappa_sigma_max))
    {
        return pos_inf;
    }
    const float sigma_f = static_cast<float>(sigma);
    if (!(sigma_f > 1e-3f and sigma_f < 10.0f))
    {
        return pos_inf;
    }

    const double n_d = static_cast<double>(n_samples);
    const double dm = mu - mean_lk;
    const double ss = centered_ss + n_d * dm * dm;
    const double inv_s2 = std::exp(-2.0 * log_sigma);

    const double mu0 = static_cast<double>(params.kappa_mu_mean);
    const double s0 = static_cast<double>(params.kappa_mu_sd);
    const double inv_s02 = 1.0 / (s0 * s0);
    const double a0 = static_cast<double>(params.kappa_sigma_shape);
    const double b0 = static_cast<double>(params.kappa_sigma_scale);

    // Joint negative log posterior in (mu, s = log sigma):
    //   mu ~ N(mu0, s0^2), sigma^2 ~ InvGamma(a0, b0) (Jacobian |d(sigma^2)/ds| = 2 sigma^2),
    //   log kappa_i | mu, sigma ~ N(mu, sigma^2).
    const double u_val = 0.5 * (mu - mu0) * (mu - mu0) * inv_s02 +
                         (n_d + 2.0 * a0) * log_sigma +
                         (b0 + 0.5 * ss) * inv_s2;
    grad_u[0] = (mu - mu0) * inv_s02 + n_d * dm * inv_s2;
    grad_u[1] = (n_d + 2.0 * a0) - (2.0 * b0 + ss) * inv_s2;
    return u_val;
}

double Chain::eff_coi_log_marginal_and_grad(int sample, double e, int min_m,
                                            double &d_log_m_de)
{
    const double neg_inf = -std::numeric_limits<double>::infinity();
    d_log_m_de = 0.0;
    const int max_coi = params.max_coi;
    if (!(e > 1.0 and e < static_cast<double>(max_coi)))
    {
        return neg_inf;
    }

    const int first_m = std::max(min_m, static_cast<int>(std::ceil(e)));
    if (first_m > max_coi)
    {
        return neg_inf;
    }

    const double e_minus_1 = e - 1.0;
    const std::size_t num_generic = ecoi_generic_.size();
    const std::size_t num_geo = ecoi_geo_loci_.size();
    const int num_founders = carried_count(sample);
    const double w_temp = static_cast<double>(sample_temp(sample));
    const double r_a = static_cast<double>(params.r_alpha);
    const double r_b = static_cast<double>(params.r_beta);
    const double log_b_r = log_beta_fn(r_a, r_b);
    const Sampler::ZtpoisLogs zt_prior = sampler.ztpois_logs(coi_mean(sample));

    ecoi_w_.resize(max_coi);
    ecoi_w_prev_.resize(max_coi);
    ecoi_dw_.resize(max_coi);
    ecoi_grad_lik_.resize(num_generic);
    ecoi_grad_dlik_.resize(num_generic);
    ecoi_grad_t_.assign(max_coi, neg_inf);
    ecoi_grad_dt_.assign(max_coi, 0.0);

    // Precompute founder present-count CDF P(t <= d) if sample carries > 1
    // clones (for num_founders <= 1, founder_log_mass is identically 0).
    std::vector<double> founder_cdf;
    if (num_founders > 1)
    {
        const double eta = static_cast<double>(founder_mismatch_rate);
        const double present = 1.0 - eta;
        std::vector<double> pmf(num_founders + 1, 0.0);
        double choose = 1.0;
        for (int t = 0; t <= num_founders; ++t)
        {
            pmf[t] = choose * std::pow(present, t) *
                     std::pow(eta, num_founders - t);
            choose = choose * static_cast<double>(num_founders - t) /
                     static_cast<double>(t + 1);
        }
        founder_cdf.assign(max_coi + 1, 1.0);
        double acc = 0.0;
        for (int d = 0; d <= num_founders and d <= max_coi; ++d)
        {
            acc += pmf[d];
            founder_cdf[d] = acc;
        }
    }

    double peak = neg_inf;
    for (int mm = first_m; mm <= max_coi; ++mm)
    {
        const double inv_mm1 = 1.0 / static_cast<double>(mm - 1);
        const double q = e_minus_1 * inv_mm1;
        const double rr = 1.0 - q;
        if (!(rr > static_cast<double>(min_sampled)) or !(q > 0.0))
        {
            continue;
        }
        if (num_generic > 0 or num_founders > 1)
        {
            binomial_weights_and_deriv(mm - 1, q, ecoi_w_prev_, ecoi_w_,
                                       ecoi_dw_);
        }

        double log_gen = 0.0;
        double d_log_gen_dq = 0.0;
        bool vanished = false;
        if (num_generic > 0)
        {
            std::fill(ecoi_grad_lik_.begin(), ecoi_grad_lik_.end(), 0.0);
            std::fill(ecoi_grad_dlik_.begin(), ecoi_grad_dlik_.end(), 0.0);
            for (int d = ecoi_min_draw_; d <= mm; ++d)
            {
                const double w = ecoi_w_[d - 1];
                const double dw = ecoi_dw_[d - 1];
                const double *f =
                    &ecoi_f_by_draws_[static_cast<std::size_t>(d - 1) *
                                      num_generic];
                for (std::size_t g = 0; g < num_generic; ++g)
                {
                    ecoi_grad_lik_[g] += w * f[g];
                    ecoi_grad_dlik_[g] += dw * f[g];
                }
            }
            for (std::size_t g = 0; g < num_generic; ++g)
            {
                if (!(ecoi_grad_lik_[g] > 0.0))
                {
                    vanished = true;
                    break;
                }
                log_gen += std::log(ecoi_grad_lik_[g]);
                d_log_gen_dq += ecoi_grad_dlik_[g] / ecoi_grad_lik_[g];
            }
        }
        if (vanished)
        {
            continue;
        }

        double log_geo = 0.0;
        double d_log_geo_dq = 0.0;
        for (std::size_t j = 0; j < num_geo; ++j)
        {
            const double u = ecoi_geo_u_[ecoi_geo_loci_[j]];
            const double omt = 1.0 - q * u;
            log_geo += std::log(omt);
            d_log_geo_dq -= u / omt;
        }
        log_geo *= static_cast<double>(mm - 1);
        d_log_geo_dq *= static_cast<double>(mm - 1);

        double log_mass = 0.0;
        double d_log_mass_dq = 0.0;
        if (num_founders > 1)
        {
            double lost = 0.0;
            double kept = 0.0;
            double d_kept = 0.0;
            for (int d = 1; d <= mm; ++d)
            {
                const double cdf = founder_cdf[d];
                kept += ecoi_w_[d - 1] * cdf;
                lost += ecoi_w_[d - 1] * (1.0 - cdf);
                d_kept += ecoi_dw_[d - 1] * cdf;
            }
            const double z_mass = (lost < 0.5) ? (1.0 - lost) : kept;
            log_mass = (lost < 0.5) ? std::log1p(-lost) : std::log(kept);
            d_log_mass_dq = d_kept / z_mass;
        }

        const double total = ecoi_f_offset_sum_ + log_gen + log_geo -
                             static_cast<double>(num_generic) * log_mass;
        const double d_total_dq =
            d_log_gen_dq + d_log_geo_dq -
            static_cast<double>(num_generic) * d_log_mass_dq;

        const double log_r_prior =
            (r_a - 1.0) * std::log(rr) + (r_b - 1.0) * std::log(q) - log_b_r;
        const double d_log_r_prior_dq = -(r_a - 1.0) / rr + (r_b - 1.0) / q;

        double t_m = w_temp * total + log_r_prior - log_int_[mm - 1] +
                     static_cast<double>(sampler.dztpois(mm, zt_prior));
        if (params.clone_sharing)
        {
            t_m += clone_slot_log_prior(mm, num_founders);
        }
        ecoi_grad_t_[mm - 1] = t_m;
        ecoi_grad_dt_[mm - 1] =
            (w_temp * d_total_dq + d_log_r_prior_dq) * inv_mm1;
        peak = std::max(peak, t_m);
    }

    if (peak == neg_inf)
    {
        return neg_inf;
    }
    double sum_w = 0.0;
    double weighted_dt = 0.0;
    for (int mm = first_m; mm <= max_coi; ++mm)
    {
        if (ecoi_grad_t_[mm - 1] == neg_inf)
        {
            continue;
        }
        const double wt = std::exp(ecoi_grad_t_[mm - 1] - peak);
        sum_w += wt;
        weighted_dt += wt * ecoi_grad_dt_[mm - 1];
    }
    d_log_m_de = weighted_dt / sum_w;
    return peak + std::log(sum_w);
}

double Chain::count_sample_4d_potential_and_grad(int sample, int min_m,
                                                 const double *q,
                                                 double *grad_u)
{
    const double pos_inf = std::numeric_limits<double>::infinity();
    const double u_obs = count_sample_potential_and_grad(sample, q, grad_u);
    if (!std::isfinite(u_obs))
    {
        return pos_inf;
    }
    const double u_e = q[3];
    if (!std::isfinite(u_e))
    {
        return pos_inf;
    }
    const double span = static_cast<double>(params.max_coi - 1);
    const double s_e = math_fast::sigmoid(u_e);
    const double e = 1.0 + span * s_e;
    if (!(e > 1.0 + nuts_ecoi_margin and
          e < static_cast<double>(params.max_coi) - nuts_ecoi_margin))
    {
        return pos_inf;
    }
    const float e_f = static_cast<float>(e);
    if (!(e_f > 1.0f and e_f < static_cast<float>(params.max_coi)))
    {
        return pos_inf;
    }

    double d_log_m_de = 0.0;
    const double log_m =
        eff_coi_log_marginal_and_grad(sample, e, min_m, d_log_m_de);
    if (!std::isfinite(log_m))
    {
        return pos_inf;
    }

    const double log_jac = std::log(span) + math_fast::log_sigmoid(u_e) +
                           math_fast::log1m_sigmoid(u_e);
    const double d_log_jac = 1.0 - 2.0 * s_e;
    grad_u[3] = -(d_log_m_de * span * s_e * (1.0 - s_e) + d_log_jac);
    return u_obs - (log_m + log_jac);
}

void Chain::update_within_host_count_nuts(int iteration)
{
    if (!obs_.has_evenness())
    {
        return;
    }
    WithinHostEvenness &ev = obs_.evenness();
    const auto &indices = samples_in_order();
    const auto normal01 = [this]() -> double {
        return static_cast<double>(sampler.sample_normal(0.0f, 1.0f));
    };
    const auto uniform01 = [this]() -> double {
        return static_cast<double>(sampler.sample_unif());
    };

    nuts_q_.resize(3);
    for (const int i : indices)
    {
        prepare_count_eval_cache(i);
        nuts_q_[0] = math_fast::logit(static_cast<double>(eps_pos[i]));
        nuts_q_[1] = math_fast::logit(static_cast<double>(eps_neg[i]));
        nuts_q_[2] = std::log(static_cast<double>(ev.kappa[i]));

        auto eval_fn = [this, i](const double *q, double *g) -> double {
            return count_sample_potential_and_grad(i, q, g);
        };
        const bool moved = block_nuts::step(
            count_sample_nuts_[i], nuts_q_, eval_fn, normal01, uniform01,
            iteration, params.burnin, count_sample_nuts_cfg,
            within_host_nuts_scratch_);
        if (moved)
        {
            eps_pos[i] = static_cast<float>(math_fast::sigmoid(nuts_q_[0]));
            eps_neg[i] = static_cast<float>(math_fast::sigmoid(nuts_q_[1]));
            ev.kappa[i] = static_cast<float>(std::exp(nuts_q_[2]));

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
            ++eps_pos_accept[i];
            ++eps_neg_accept[i];
            ++ev.accept[i];
        }
    }
    accept_llik(calc_new_likelihood());

    // 2D dense-mass NUTS block on (kappa_mu, log(kappa_sigma)).
    const int n_samples = static_cast<int>(ev.kappa.size());
    if (n_samples > 0)
    {
        double sum_lk = 0.0;
        for (int i = 0; i < n_samples; ++i)
        {
            sum_lk += std::log(static_cast<double>(ev.kappa[i]));
        }
        const double mean_lk = sum_lk / static_cast<double>(n_samples);
        double centered_ss = 0.0;
        for (int i = 0; i < n_samples; ++i)
        {
            const double d =
                std::log(static_cast<double>(ev.kappa[i])) - mean_lk;
            centered_ss += d * d;
        }

        nuts_q_.resize(2);
        nuts_q_[0] = static_cast<double>(ev.mu);
        nuts_q_[1] = std::log(static_cast<double>(ev.sigma));
        auto hyper_eval = [this, mean_lk, centered_ss, n_samples](
                              const double *q, double *g) -> double {
            return count_hyper_potential_and_grad(mean_lk, centered_ss,
                                                  n_samples, q, g);
        };
        const bool hyper_moved = block_nuts::step(
            count_hyper_nuts_, nuts_q_, hyper_eval, normal01, uniform01,
            iteration, params.burnin, count_hyper_nuts_cfg,
            within_host_nuts_scratch_);
        if (hyper_moved)
        {
            ev.mu = static_cast<float>(nuts_q_[0]);
            ev.sigma = static_cast<float>(std::exp(nuts_q_[1]));
            for (int i = 0; i < n_samples; ++i)
            {
                calculate_kappa_likelihood(i);
                save_kappa_likelihood(i);
            }
        }
    }
    prior = calc_new_prior();
}

void Chain::update_within_host_count_ecoi_nuts(int iteration)
{
    if (!obs_.has_evenness())
    {
        return;
    }
    WithinHostEvenness &ev = obs_.evenness();
    const auto &indices = samples_in_order();
    const auto normal01 = [this]() -> double {
        return static_cast<double>(sampler.sample_normal(0.0f, 1.0f));
    };
    const auto uniform01 = [this]() -> double {
        return static_cast<double>(sampler.sample_unif());
    };
    const double span = static_cast<double>(params.max_coi - 1);

    for (const int i : indices)
    {
        prepare_count_eval_cache(i);
        const int min_m = eff_coi_locus_factors(i, false);
        const double log_mono =
            sampler.get_coi_log_prior(1, coi_mean(i)) +
            sample_temp(i) * ecoi_loglik_mono_ +
            (params.clone_sharing ? clone_slot_log_prior(1, carried_count(i))
                                  : 0.0);

        if (m[i] == 1)
        {
            nuts_q_.resize(3);
            nuts_q_[0] = math_fast::logit(static_cast<double>(eps_pos[i]));
            nuts_q_[1] = math_fast::logit(static_cast<double>(eps_neg[i]));
            nuts_q_[2] = std::log(static_cast<double>(ev.kappa[i]));
            auto eval3 = [this, i](const double *q, double *g) -> double {
                return count_sample_potential_and_grad(i, q, g);
            };
            const bool moved3 = block_nuts::step(
                count_sample_nuts_[i], nuts_q_, eval3, normal01, uniform01,
                iteration, params.burnin, count_sample_nuts_cfg,
                within_host_nuts_scratch_);
            if (moved3)
            {
                eps_pos[i] = static_cast<float>(math_fast::sigmoid(nuts_q_[0]));
                eps_neg[i] = static_cast<float>(math_fast::sigmoid(nuts_q_[1]));
                ev.kappa[i] = static_cast<float>(std::exp(nuts_q_[2]));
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
                accept_llik(calc_new_likelihood());
                prior = calc_new_prior();
                ++eps_pos_accept[i];
                ++eps_neg_accept[i];
                ++ev.accept[i];
            }

            // Atom leave step (outside NUTS), matching update_eff_coi().
            const double log_lo = std::log(ecoi_jump_floor_nuts);
            const double log_hi = std::log(span);
            const float prop_e = 1.0f + static_cast<float>(std::exp(
                log_lo + sampler.sample_unif() * (log_hi - log_lo)));
            if (prop_e > 1.0f and prop_e < params.max_coi)
            {
                const double log_prop =
                    eff_coi_log_marginal(i, prop_e, min_m, ecoi_prop_);
                const double log_ratio =
                    log_prop - log_mono - eff_coi_log_jump_density(prop_e);
                if (!mh_reject(log_ratio))
                {
                    std::swap(ecoi_state_[i], ecoi_prop_);
                    eff_coi_commit(i, ecoi_state_[i], log_prop);
                    continue;
                }
            }
            eff_coi_commit_mono(i);
            continue;
        }

        // m[i] > 1: 4D dense-mass NUTS on (logit(eps_pos), logit(eps_neg),
        // log(kappa), logit((e - 1) / (max_coi - 1))).
        const double curr_e =
            1.0 + static_cast<double>(m[i] - 1) * (1.0 - static_cast<double>(r[i]));
        const double curr_s =
            std::clamp((curr_e - 1.0) / span, 1e-12, 1.0 - 1e-12);
        nuts_q_.resize(4);
        nuts_q_[0] = math_fast::logit(static_cast<double>(eps_pos[i]));
        nuts_q_[1] = math_fast::logit(static_cast<double>(eps_neg[i]));
        nuts_q_[2] = std::log(static_cast<double>(ev.kappa[i]));
        nuts_q_[3] = math_fast::logit(curr_s);

        auto eval4 = [this, i, min_m](const double *q, double *g) -> double {
            return count_sample_4d_potential_and_grad(i, min_m, q, g);
        };
        const bool moved4 = block_nuts::step(
            count_sample_4d_nuts_[i], nuts_q_, eval4, normal01, uniform01,
            iteration, params.burnin, count_sample_nuts_cfg,
            within_host_nuts_scratch_);

        const float e_now = moved4
            ? static_cast<float>(1.0 + span * math_fast::sigmoid(nuts_q_[3]))
            : static_cast<float>(curr_e);
        if (moved4)
        {
            eps_pos[i] = static_cast<float>(math_fast::sigmoid(nuts_q_[0]));
            eps_neg[i] = static_cast<float>(math_fast::sigmoid(nuts_q_[1]));
            ev.kappa[i] = static_cast<float>(std::exp(nuts_q_[2]));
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
            ++eps_pos_accept[i];
            ++eps_neg_accept[i];
            ++ev.accept[i];
            ++eff_coi_accept[i];
        }

        const double log_curr =
            eff_coi_log_marginal(i, e_now, min_m, ecoi_state_[i]);
        if (moved4)
        {
            eff_coi_commit(i, ecoi_state_[i], log_curr);
        }

        // Atom enter step (outside NUTS), matching update_eff_coi().
        if (ecoi_max_latent_ <= 1 and carried_count(i) <= 1)
        {
            const float e_after = 1.0f + (m[i] - 1) * (1.0f - r[i]);
            const double log_ratio =
                log_mono + eff_coi_log_jump_density(e_after) - log_curr;
            if (!mh_reject(log_ratio))
            {
                eff_coi_commit_mono(i);
            }
        }
    }

    // 2D dense-mass NUTS block on (kappa_mu, log(kappa_sigma)).
    const int n_samples = static_cast<int>(ev.kappa.size());
    if (n_samples > 0)
    {
        double sum_lk = 0.0;
        for (int i = 0; i < n_samples; ++i)
        {
            sum_lk += std::log(static_cast<double>(ev.kappa[i]));
        }
        const double mean_lk = sum_lk / static_cast<double>(n_samples);
        double centered_ss = 0.0;
        for (int i = 0; i < n_samples; ++i)
        {
            const double d =
                std::log(static_cast<double>(ev.kappa[i])) - mean_lk;
            centered_ss += d * d;
        }
        nuts_q_.resize(2);
        nuts_q_[0] = static_cast<double>(ev.mu);
        nuts_q_[1] = std::log(static_cast<double>(ev.sigma));
        auto hyper_eval = [this, mean_lk, centered_ss, n_samples](
                              const double *q, double *g) -> double {
            return count_hyper_potential_and_grad(mean_lk, centered_ss,
                                                  n_samples, q, g);
        };
        const bool hyper_moved = block_nuts::step(
            count_hyper_nuts_, nuts_q_, hyper_eval, normal01, uniform01,
            iteration, params.burnin, count_hyper_nuts_cfg,
            within_host_nuts_scratch_);
        if (hyper_moved)
        {
            ev.mu = static_cast<float>(nuts_q_[0]);
            ev.sigma = static_cast<float>(std::exp(nuts_q_[1]));
            for (int i = 0; i < n_samples; ++i)
            {
                calculate_kappa_likelihood(i);
                save_kappa_likelihood(i);
            }
        }
    }
    accept_llik(calc_new_likelihood());
    prior = calc_new_prior();
}

// --------------------------------------------------------------------------
// Block 2: Co-transmission (omega_1..K, psi) dense-mass NUTS with (J, B)
// collapsed analytically.
// --------------------------------------------------------------------------

void Chain::prepare_cotx_eval_cache()
{
    const int max_coi = params.max_coi;
    const std::size_t num_samples = genotyping_data.num_samples;
    constexpr double neg_inf = -std::numeric_limits<double>::infinity();

    if (cotx_eval_cache_.log_choose.size() !=
        static_cast<std::size_t>(max_coi + 1))
    {
        cotx_eval_cache_.log_choose.assign(max_coi + 1, {});
        for (int j = 0; j <= max_coi; ++j)
        {
            auto &row = cotx_eval_cache_.log_choose[j];
            row.assign(j + 1, 0.0);
            const double lg_j = math_fast::fast_lgamma_pos(j + 1.0);
            for (int bb = 0; bb <= j; ++bb)
            {
                row[bb] = lg_j - math_fast::fast_lgamma_pos(bb + 1.0) -
                          math_fast::fast_lgamma_pos(j - bb + 1.0);
            }
        }
    }

    const int max_b_global = max_coi / 2;
    const int stride = max_b_global + 1;
    if (params.fixed_psi)
    {
        fill_cotx_binomial_tables(max_b_global, static_cast<double>(psi),
                                  cotx_eval_cache_.w_table,
                                  cotx_eval_cache_.dw_table);
    }

    cotx_eval_cache_.samples.resize(num_samples);
    for (std::size_t idx = 0; idx < num_samples; ++idx)
    {
        const int i = static_cast<int>(idx);
        eff_coi_locus_factors(i, false);

        CotxSampleCache &sc = cotx_eval_cache_.samples[idx];
        sc.group = omega_group(i);
        sc.lambda = coi_mean(i);
        sc.temp_w = static_cast<double>(sample_temp(i));
        sc.max_latent = ecoi_max_latent_;
        sc.offset_sum = ecoi_f_offset_sum_;

        sc.ztpois_j.resize(max_coi);
        const Sampler::ZtpoisLogs zt = sampler.ztpois_logs(sc.lambda);
        for (int j = 1; j <= max_coi; ++j)
        {
            sc.ztpois_j[j - 1] = static_cast<double>(sampler.dztpois(j, zt));
        }

        sc.geo_u.resize(ecoi_geo_loci_.size());
        double geo_log_t = 0.0;
        for (std::size_t j = 0; j < ecoi_geo_loci_.size(); ++j)
        {
            const double u = ecoi_geo_u_[ecoi_geo_loci_[j]];
            sc.geo_u[j] = u;
            geo_log_t += std::log1p(-u);
        }
        sc.geo_log_t_sum = geo_log_t;

        const std::size_t n_gen = ecoi_generic_.size();
        sc.generic_min_draws.resize(n_gen);
        sc.generic_f.resize(n_gen * static_cast<std::size_t>(max_coi));
        for (std::size_t g = 0; g < n_gen; ++g)
        {
            const int l = ecoi_generic_[g];
            sc.generic_min_draws[g] = ecoi_min_draws_[l];
            std::copy_n(ecoi_f_[l].data(), max_coi,
                        &sc.generic_f[g * static_cast<std::size_t>(max_coi)]);
        }

        // Precompute b = 0 log-likelihoods (independent of psi).
        sc.log_lik_b0.assign(max_coi, neg_inf);
        for (int j = sc.max_latent; j <= max_coi; ++j)
        {
            double ll = sc.offset_sum + (j - 1) * sc.geo_log_t_sum;
            bool ok = true;
            for (std::size_t g = 0; g < n_gen; ++g)
            {
                const double fg =
                    sc.generic_f[g * static_cast<std::size_t>(max_coi) +
                                 (j - 1)];
                if (!(fg > 0.0))
                {
                    ok = false;
                    break;
                }
                ll += std::log(fg);
            }
            if (ok)
            {
                sc.log_lik_b0[j - 1] = ll;
            }
        }

        // When psi is fixed, precompute the full log_lik_jb table once.
        if (params.fixed_psi)
        {
            const double psi_d = static_cast<double>(psi);
            double geo_g = 0.0;
            for (const double u : sc.geo_u)
            {
                geo_g += std::log1p(-psi_d * u);
            }
            sc.fixed_log_lik_jb.resize(max_coi);
            for (int j = 1; j <= max_coi; ++j)
            {
                const int mb = max_b(j);
                auto &row = sc.fixed_log_lik_jb[j - 1];
                row.assign(mb + 1, neg_inf);
                for (int bb = 0; bb <= mb; ++bb)
                {
                    if (j + bb < sc.max_latent)
                    {
                        continue;
                    }
                    if (bb == 0)
                    {
                        row[0] = sc.log_lik_b0[j - 1];
                        continue;
                    }
                    const double *wb =
                        &cotx_eval_cache_
                             .w_table[static_cast<std::size_t>(bb) * stride];
                    double ll = sc.offset_sum + (j - 1) * sc.geo_log_t_sum +
                                bb * geo_g;
                    bool ok = true;
                    for (std::size_t g = 0; g < n_gen; ++g)
                    {
                        const int d_lo = std::max(j, sc.generic_min_draws[g]);
                        const double *fg =
                            &sc.generic_f[g *
                                          static_cast<std::size_t>(max_coi)];
                        double sum = 0.0;
                        for (int d = d_lo; d <= j + bb; ++d)
                        {
                            sum += wb[d - j] * fg[d - 1];
                        }
                        if (!(sum > 0.0))
                        {
                            ok = false;
                            break;
                        }
                        ll += std::log(sum);
                    }
                    if (ok)
                    {
                        row[bb] = ll;
                    }
                }
            }
        }
    }
}

double Chain::cotx_collapsed_potential_and_grad(const double *q, double *grad_u)
{
    const double pos_inf = std::numeric_limits<double>::infinity();
    const double neg_inf = -pos_inf;
    const int groups = num_omega_groups();
    const bool sample_psi = !params.fixed_psi;
    const int dim = groups + (sample_psi ? 1 : 0);
    const int max_coi = params.max_coi;

    cotx_eval_cache_.omega_d.resize(groups);
    cotx_eval_cache_.log_omega.resize(groups);
    cotx_eval_cache_.log1m_omega.resize(groups);

    for (int k = 0; k < groups; ++k)
    {
        if (!std::isfinite(q[k]))
        {
            return pos_inf;
        }
        const double wk = math_fast::sigmoid(q[k]);
        if (!(wk > nuts_cotx_prob_min and wk < nuts_cotx_prob_max))
        {
            return pos_inf;
        }
        const float wk_f = static_cast<float>(wk);
        if (!(wk_f > 0.0f and wk_f < 1.0f))
        {
            return pos_inf;
        }
        cotx_eval_cache_.omega_d[k] = wk;
        cotx_eval_cache_.log_omega[k] = math_fast::log_sigmoid(q[k]);
        cotx_eval_cache_.log1m_omega[k] = math_fast::log1m_sigmoid(q[k]);
    }

    double psi_d = static_cast<double>(psi);
    if (sample_psi)
    {
        if (!std::isfinite(q[groups]))
        {
            return pos_inf;
        }
        psi_d = math_fast::sigmoid(q[groups]);
        if (!(psi_d > nuts_cotx_prob_min and psi_d < nuts_cotx_prob_max))
        {
            return pos_inf;
        }
        const float psi_f = static_cast<float>(psi_d);
        if (!(psi_f > 0.0f and psi_f < 1.0f))
        {
            return pos_inf;
        }
    }

    std::fill(grad_u, grad_u + dim, 0.0);
    double log_target = 0.0;

    // Beta priors + logit Jacobians on omega_0..K-1 and psi.
    const double oa = static_cast<double>(params.omega_alpha);
    const double ob = static_cast<double>(params.omega_beta);
    const double log_b_omega = log_beta_fn(oa, ob);
    for (int k = 0; k < groups; ++k)
    {
        log_target += oa * cotx_eval_cache_.log_omega[k] +
                      ob * cotx_eval_cache_.log1m_omega[k] - log_b_omega;
        grad_u[k] -= (oa - (oa + ob) * cotx_eval_cache_.omega_d[k]);
    }
    if (sample_psi)
    {
        const double pa = static_cast<double>(params.psi_alpha);
        const double pb = static_cast<double>(params.psi_beta);
        log_target += pa * math_fast::log_sigmoid(q[groups]) +
                      pb * math_fast::log1m_sigmoid(q[groups]) -
                      log_beta_fn(pa, pb);
        grad_u[groups] -= (pa - (pa + pb) * psi_d);
    }

    const int max_b_global = max_coi / 2;
    const int stride = max_b_global + 1;
    if (sample_psi)
    {
        fill_cotx_binomial_tables(max_b_global, psi_d,
                                  cotx_eval_cache_.w_table,
                                  cotx_eval_cache_.dw_table);
    }

    auto &entry_j = cotx_eval_cache_.entry_j;
    auto &entry_b = cotx_eval_cache_.entry_b;
    auto &entry_term = cotx_eval_cache_.entry_term;
    auto &entry_dll = cotx_eval_cache_.entry_dll_dpsi;

    for (const CotxSampleCache &sc : cotx_eval_cache_.samples)
    {
        const int k = sc.group;
        const double wk = cotx_eval_cache_.omega_d[k];
        const double lwk = cotx_eval_cache_.log_omega[k];
        const double l1mwk = cotx_eval_cache_.log1m_omega[k];
        const double temp_w = sc.temp_w;

        double geo_g = 0.0;
        double geo_dg = 0.0;
        if (sample_psi)
        {
            for (const double u : sc.geo_u)
            {
                const double omt = 1.0 - psi_d * u;
                geo_g += std::log(omt);
                geo_dg -= u / omt;
            }
        }

        entry_j.clear();
        entry_b.clear();
        entry_term.clear();
        entry_dll.clear();
        double peak = neg_inf;
        const std::size_t n_gen = sc.generic_min_draws.size();

        for (int j = 1; j <= max_coi; ++j)
        {
            const int mb = max_b(j);
            const auto &lc_row = cotx_eval_cache_.log_choose[j];
            const double zt_j = sc.ztpois_j[j - 1];
            for (int bb = 0; bb <= mb; ++bb)
            {
                if (j + bb < sc.max_latent)
                {
                    continue;
                }
                double ll_jb = neg_inf;
                double d_ll_dpsi = 0.0;
                if (!sample_psi)
                {
                    ll_jb = sc.fixed_log_lik_jb[j - 1][bb];
                }
                else if (bb == 0)
                {
                    ll_jb = sc.log_lik_b0[j - 1];
                }
                else
                {
                    const double *wb =
                        &cotx_eval_cache_
                             .w_table[static_cast<std::size_t>(bb) * stride];
                    const double *dwb =
                        &cotx_eval_cache_
                             .dw_table[static_cast<std::size_t>(bb) * stride];
                    double ll = sc.offset_sum + (j - 1) * sc.geo_log_t_sum +
                                bb * geo_g;
                    double dll = bb * geo_dg;
                    bool ok = true;
                    for (std::size_t g = 0; g < n_gen; ++g)
                    {
                        const int d_lo = std::max(j, sc.generic_min_draws[g]);
                        const double *fg =
                            &sc.generic_f[g *
                                          static_cast<std::size_t>(max_coi)];
                        double sum = 0.0;
                        double dsum = 0.0;
                        for (int d = d_lo; d <= j + bb; ++d)
                        {
                            const int kk = d - j;
                            const double fval = fg[d - 1];
                            sum += wb[kk] * fval;
                            dsum += dwb[kk] * fval;
                        }
                        if (!(sum > 0.0))
                        {
                            ok = false;
                            break;
                        }
                        ll += std::log(sum);
                        dll += dsum / sum;
                    }
                    if (ok)
                    {
                        ll_jb = ll;
                        d_ll_dpsi = dll;
                    }
                }
                if (ll_jb == neg_inf)
                {
                    continue;
                }
                double lp_jb = zt_j + lc_row[bb];
                if (bb > 0)
                {
                    lp_jb += bb * lwk;
                }
                if (j - bb > 0)
                {
                    lp_jb += (j - bb) * l1mwk;
                }
                const double term = lp_jb + temp_w * ll_jb;
                entry_j.push_back(j);
                entry_b.push_back(bb);
                entry_term.push_back(term);
                entry_dll.push_back(d_ll_dpsi);
                peak = std::max(peak, term);
            }
        }
        if (peak == neg_inf)
        {
            return pos_inf;
        }

        double sum_exp = 0.0;
        double e_b_minus_jw = 0.0;
        double e_dll = 0.0;
        const std::size_t n_ent = entry_term.size();
        for (std::size_t idx = 0; idx < n_ent; ++idx)
        {
            const double wt = std::exp(entry_term[idx] - peak);
            sum_exp += wt;
            e_b_minus_jw += wt * (static_cast<double>(entry_b[idx]) -
                                  static_cast<double>(entry_j[idx]) * wk);
            if (sample_psi)
            {
                e_dll += wt * entry_dll[idx];
            }
        }
        const double inv_sum = 1.0 / sum_exp;
        log_target += peak + std::log(sum_exp);
        grad_u[k] -= e_b_minus_jw * inv_sum;
        if (sample_psi)
        {
            grad_u[groups] -=
                (temp_w * psi_d * (1.0 - psi_d)) * (e_dll * inv_sum);
        }
    }

    return -log_target;
}

double Chain::jb_log_marginal_from_cache(int sample, JbTerms &out)
{
    const int max_coi = params.max_coi;
    constexpr double neg_inf = -std::numeric_limits<double>::infinity();
    const CotxSampleCache &sc = cotx_eval_cache_.samples[sample];
    out.log_lik_jb.resize(max_coi);

    if (params.fixed_psi)
    {
        for (int j = 1; j <= max_coi; ++j)
        {
            const int mb = max_b(j);
            auto &row = out.log_lik_jb[j - 1];
            row.assign(mb + 1, neg_inf);
            for (int bb = 0; bb <= mb; ++bb)
            {
                const double ll = sc.fixed_log_lik_jb[j - 1][bb];
                if (ll != neg_inf)
                {
                    row[bb] = ll * sc.temp_w;
                }
            }
        }
    }
    else
    {
        const int max_b_global = max_coi / 2;
        const int stride = max_b_global + 1;
        const double psi_d = static_cast<double>(psi);
        double geo_g = 0.0;
        for (const double u : sc.geo_u)
        {
            geo_g += std::log1p(-psi_d * u);
        }
        const std::size_t n_gen = sc.generic_min_draws.size();
        for (int j = 1; j <= max_coi; ++j)
        {
            const int mb = max_b(j);
            auto &row = out.log_lik_jb[j - 1];
            row.assign(mb + 1, neg_inf);
            for (int bb = 0; bb <= mb; ++bb)
            {
                if (j + bb < sc.max_latent)
                {
                    continue;
                }
                if (bb == 0)
                {
                    if (sc.log_lik_b0[j - 1] != neg_inf)
                    {
                        row[0] = sc.log_lik_b0[j - 1] * sc.temp_w;
                    }
                    continue;
                }
                const double *wb =
                    &cotx_eval_cache_
                         .w_table[static_cast<std::size_t>(bb) * stride];
                double ll = sc.offset_sum + (j - 1) * sc.geo_log_t_sum +
                            bb * geo_g;
                bool ok = true;
                for (std::size_t g = 0; g < n_gen; ++g)
                {
                    const int d_lo = std::max(j, sc.generic_min_draws[g]);
                    const double *fg =
                        &sc.generic_f[g * static_cast<std::size_t>(max_coi)];
                    double sum = 0.0;
                    for (int d = d_lo; d <= j + bb; ++d)
                    {
                        sum += wb[d - j] * fg[d - 1];
                    }
                    if (!(sum > 0.0))
                    {
                        ok = false;
                        break;
                    }
                    ll += std::log(sum);
                }
                if (ok)
                {
                    row[bb] = ll * sc.temp_w;
                }
            }
        }
    }

    jb_apply_prior(out, omega[sc.group]);
    return jb_log_sum(out, sc.lambda);
}

void Chain::update_co_transmission_nuts(int iteration)
{
    if (!params.co_transmission)
    {
        return;
    }
    const int groups = num_omega_groups();
    const bool sample_psi = !params.fixed_psi;
    const int dim = groups + (sample_psi ? 1 : 0);

    prepare_cotx_eval_cache();

    nuts_q_.resize(dim);
    for (int k = 0; k < groups; ++k)
    {
        nuts_q_[k] = math_fast::logit(static_cast<double>(omega[k]));
    }
    if (sample_psi)
    {
        nuts_q_[groups] = math_fast::logit(static_cast<double>(psi));
    }

    const auto normal01 = [this]() -> double {
        return static_cast<double>(sampler.sample_normal(0.0f, 1.0f));
    };
    const auto uniform01 = [this]() -> double {
        return static_cast<double>(sampler.sample_unif());
    };
    auto eval_fn = [this](const double *q, double *g) -> double {
        return cotx_collapsed_potential_and_grad(q, g);
    };

    const bool moved =
        block_nuts::step(cotx_nuts_, nuts_q_, eval_fn, normal01, uniform01,
                         iteration, params.burnin, cotx_nuts_cfg,
                         within_host_nuts_scratch_);
    if (!moved)
    {
        return;
    }

    for (int k = 0; k < groups; ++k)
    {
        omega[k] = static_cast<float>(math_fast::sigmoid(nuts_q_[k]));
    }
    if (sample_psi)
    {
        psi = static_cast<float>(math_fast::sigmoid(nuts_q_[groups]));
        fill_cotx_binomial_tables(params.max_coi / 2, static_cast<double>(psi),
                                  cotx_eval_cache_.w_table,
                                  cotx_eval_cache_.dw_table);
    }

    // Redraw (J_i, B_i) from their exact conditional given the new (omega, psi).
    const std::size_t n = genotyping_data.num_samples;
    for (std::size_t idx = 0; idx < n; ++idx)
    {
        const int i = static_cast<int>(idx);
        const double log_marg = jb_log_marginal_from_cache(i, jb_state_[i]);
        if (std::isfinite(log_marg))
        {
            jb_commit(i, jb_state_[i], coi_mean(i), log_marg);
        }
    }
    calculate_co_transmission_hyper_prior();
    prior = calc_new_prior();
    ++psi_accept;
}
