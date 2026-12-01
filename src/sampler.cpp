
#include "sampler.h"

#include "math_fast.h"
#include "mcmc_utils.h"

#include <Rcpp.h>
#include <Rmath.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <locale>
#include <random>
#include <sstream>
#include <stdexcept>
#include <tuple>

Sampler::Sampler(std::uint32_t seed) : eng(seed)
{
    init_distributions();
}

std::string Sampler::engine_state() const
{
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << eng;
    return out.str();
}

void Sampler::set_engine_state(std::string const &state)
{
    std::istringstream in(state);
    in.imbue(std::locale::classic());
    std::ranlux24 parsed;
    in >> parsed;
    if (in.fail())
    {
        throw std::runtime_error("sampler engine state does not parse");
    }
    in >> std::ws;
    if (!in.eof())
    {
        throw std::runtime_error("sampler engine state has trailing input");
    }
    eng = parsed;
}

void Sampler::reset_carried_state()
{
    unif_int_distr.reset();
    norm_distr.reset();
    gamma_distr.reset();
    unif_distr.reset();
    ber_distr.reset();
    geom_distr.reset();
    norm_lambda_ = -1.0f;
    norm_value_ = 0.0f;
    log_beta_cache_.fill(LogBetaEntry{});
    log_beta_next_ = 0;
}

void Sampler::init_distributions()
{
    unif_distr = std::uniform_real_distribution<float>(0, 1);
    ber_distr = std::bernoulli_distribution(.5);

    for (int i = 0; i < 128; i++)
    {
        lgamma_lut[i] = std::lgamma(i + 1);
    }
}

float Sampler::dbeta(float x, float alpha, float beta, bool return_log)
{
    return R::dbeta(x, alpha, beta, return_log);
}

Sampler::BetaLogTerms Sampler::beta_log_terms(float alpha, float beta)
{
    for (const auto &e : log_beta_cache_)
    {
        if (e.alpha == alpha and e.beta == beta)
        {
            return {alpha, beta, e.log_beta};
        }
    }
    auto &slot = log_beta_cache_[log_beta_next_];
    log_beta_next_ = (log_beta_next_ + 1) % log_beta_entries;
    slot.alpha = alpha;
    slot.beta = beta;
    slot.log_beta = R::lbeta(alpha, beta);
    return {alpha, beta, slot.log_beta};
}

float Sampler::log_dbeta(float x, float alpha, float beta)
{
    if (!(x > 0.0f and x < 1.0f))
    {
        return R::dbeta(x, alpha, beta, true);
    }
    const LogBetaEntry *entry = nullptr;
    for (const auto &e : log_beta_cache_)
    {
        if (e.alpha == alpha and e.beta == beta)
        {
            entry = &e;
            break;
        }
    }
    if (entry == nullptr)
    {
        auto &slot = log_beta_cache_[log_beta_next_];
        log_beta_next_ = (log_beta_next_ + 1) % log_beta_entries;
        slot.alpha = alpha;
        slot.beta = beta;
        slot.log_beta = R::lbeta(alpha, beta);
        entry = &slot;
    }
    double lp = -entry->log_beta;
    if (alpha != 1.0f)
    {
        lp += (alpha - 1.0) * std::log(static_cast<double>(x));
    }
    if (beta != 1.0f)
    {
        lp += (beta - 1.0) * std::log1p(-static_cast<double>(x));
    }
    return static_cast<float>(lp);
}

float Sampler::dpois(int x, float mean, bool return_log)
{
    return R::dpois(x, mean, return_log);
}

float Sampler::ztpois_log_norm(float lambda) const
{
    if (lambda == norm_lambda_)
    {
        return norm_value_;
    }
    double value;
    if (coi_cap_ <= 0)
    {
        value = std::log(std::expm1(static_cast<double>(lambda)));
    }
    else
    {
        // log-sum-exp over k = 1..cap of k log(lambda) - log k!.
        const double log_lambda = std::log(static_cast<double>(lambda));
        double top = -std::numeric_limits<double>::infinity();
        for (int k = 1; k <= coi_cap_; ++k)
        {
            top = std::max(top, k * log_lambda - lgamma_lut[k]);
        }
        double sum = 0.0;
        for (int k = 1; k <= coi_cap_; ++k)
        {
            sum += std::exp(k * log_lambda - lgamma_lut[k] - top);
        }
        value = top + std::log(sum);
    }
    norm_lambda_ = lambda;
    norm_value_ = static_cast<float>(value);
    return norm_value_;
}

float Sampler::dztpois(int x, float lambda)
{
    return x * std::log(lambda) - ztpois_log_norm(lambda) - lgamma_lut[x];
}

float Sampler::dbinom(int x, int size, float prob)
{
    return dbinom_from_logs(x, size, std::log(prob), std::log(1 - prob));
}

float Sampler::dbinom_from_logs(int x, int size, float log_prob,
                                float log_not_prob)
{
    float log_p = x * log_prob + (size - x) * log_not_prob;
    float log_coef = lgamma_lut[size] - lgamma_lut[x] - lgamma_lut[size - x];

    return log_p + log_coef;
}

float Sampler::dgamma(float x, float shape, float scale, bool return_log)
{
    return R::dgamma(x, shape, scale, return_log);
}

float Sampler::rgamma(float alpha, float beta)
{
    gamma_distr.param(std::gamma_distribution<float>::param_type(alpha, beta));
    float x = gamma_distr(eng);

    if (x < UNDERFLO)
    {
        x = UNDERFLO;
    }
    else if (x > OVERFLO)
    {
        x = OVERFLO;
    }

    return x;
};

std::vector<float> Sampler::rdirichlet(std::vector<float> const &shape_vec)
{
    int n = shape_vec.size();
    std::vector<float> res(n);

    float res_sum = 0;
    for (int i = 0; i < n; i++)
    {
        res[i] = rgamma(shape_vec[i], 1.0);
        res_sum += res[i];
    }

    if (!(res_sum > 0.0f))
    {
        // Every gamma draw underflowed (all shapes tiny). The limit of the
        // Dirichlet is a vertex chosen with probability proportional to the
        // shapes; return that rather than 0 / 0.
        std::fill(res.begin(), res.end(), 0.0f);
        float shape_sum = 0.0f;
        for (const float a : shape_vec)
        {
            shape_sum += a;
        }
        float u = sample_unif() * shape_sum;
        int idx = 0;
        while (idx < n - 1 and (u -= shape_vec[idx]) > 0.0f)
        {
            ++idx;
        }
        res[idx] = 1.0f;
        return res;
    }

    float res_sum_inv = 1.0 / res_sum;
    if (std::isinf(res_sum_inv))
    {
        // With every shape near zero (an empty population's table at drift
        // near max_population_drift has concentrations near 0.003) the draws
        // can sum to a subnormal whose reciprocal overflows float, and
        // 0 * inf is NaN. Divide in double instead. Only this branch divides,
        // so draws whose sum is a normal float are unchanged.
        for (size_t i = 0; i < res.size(); i++)
        {
            res[i] = static_cast<double>(res[i]) / res_sum;
        }
        return res;
    }
    for (size_t i = 0; i < res.size(); i++)
    {
        res[i] *= res_sum_inv;
    }

    return res;
};

float Sampler::sample_beta(float alpha, float beta, float min_value,
                           float max_value)
{
    const float x = rgamma(alpha, 1.0);
    const float y = rgamma(beta, 1.0);
    return std::min(std::max(x / (x + y), min_value), max_value);
}

float Sampler::sample_gamma_truncated(float shape, float scale, float lower,
                                      float upper)
{
    const double p_lower = R::pgamma(lower, shape, scale, 1, 0);
    const double p_upper = R::pgamma(upper, shape, scale, 1, 0);
    const double p = p_lower + sample_unif() * (p_upper - p_lower);
    const double q = R::qgamma(p, shape, scale, 1, 0);
    return std::min(std::max(float(q), lower), upper);
}

float Sampler::dgamma_truncated(float x, float shape, float scale, float lower,
                                float upper)
{
    if (x < lower or x > upper)
    {
        return -std::numeric_limits<float>::infinity();
    }
    const double mass = R::pgamma(upper, shape, scale, 1, 0) -
                        R::pgamma(lower, shape, scale, 1, 0);
    return R::dgamma(x, shape, scale, 1) - std::log(mass);
}

float Sampler::sample_beta_truncated(float alpha, float beta, float lower,
                                     float upper)
{
    const double p_lower = R::pbeta(lower, alpha, beta, 1, 0);
    const double p_upper = R::pbeta(upper, alpha, beta, 1, 0);
    const double p = p_lower + sample_unif() * (p_upper - p_lower);
    const double q = R::qbeta(p, alpha, beta, 1, 0);
    return std::min(std::max(float(q), lower), upper);
}

float Sampler::dbeta_truncated(float x, float alpha, float beta, float lower,
                               float upper)
{
    const double mass = R::pbeta(upper, alpha, beta, 1, 0) -
                        R::pbeta(lower, alpha, beta, 1, 0);
    return R::dbeta(x, alpha, beta, 1) - std::log(std::max(mass, 1e-30));
}

void Sampler::sample_log_dirichlet(std::vector<double> const &shape_vec,
                                   std::vector<double> &log_out)
{
    const std::size_t n = shape_vec.size();
    if (n == 0)
    {
        throw std::invalid_argument(
            "Sampler::sample_log_dirichlet requires non-empty shape vector");
    }
    log_out.resize(n);
    for (std::size_t i = 0; i < n; ++i)
    {
        log_out[i] = sample_log_gamma(shape_vec[i]);
    }
    math_fast::normalize_log_simplex(log_out);
}

void Sampler::sample_log_dirichlet(std::vector<float> const &shape_vec,
                                   std::vector<double> &log_out)
{
    const std::size_t n = shape_vec.size();
    if (n == 0)
    {
        throw std::invalid_argument(
            "Sampler::sample_log_dirichlet requires non-empty shape vector");
    }
    log_out.resize(n);
    for (std::size_t i = 0; i < n; ++i)
    {
        log_out[i] = sample_log_gamma(static_cast<double>(shape_vec[i]));
    }
    math_fast::normalize_log_simplex(log_out);
}

std::vector<double> Sampler::sample_log_dirichlet(
    std::vector<double> const &shape_vec)
{
    std::vector<double> out;
    sample_log_dirichlet(shape_vec, out);
    return out;
}

std::vector<double> Sampler::sample_log_dirichlet(
    std::vector<float> const &shape_vec)
{
    std::vector<double> out;
    sample_log_dirichlet(shape_vec, out);
    return out;
}

float Sampler::get_dirichlet_log_prior(std::vector<float> const &x,
                                       std::vector<float> const &alpha)
{
    float res = 0.0f;
    float alpha_sum = 0.0f;
    for (std::size_t i = 0; i < x.size(); ++i)
    {
        res += (alpha[i] - 1.0f) * std::log(x[i]) - std::lgamma(alpha[i]);
        alpha_sum += alpha[i];
    }
    return res + std::lgamma(alpha_sum);
}

int Sampler::sample_categorical(std::vector<float> const &weights)
{
    float total = 0.0f;
    for (const float w : weights)
    {
        total += w;
    }
    const float u = unif_distr(eng) * total;
    float acc = 0.0f;
    for (std::size_t i = 0; i < weights.size(); ++i)
    {
        acc += weights[i];
        if (u < acc)
        {
            return static_cast<int>(i);
        }
    }
    return static_cast<int>(weights.size()) - 1;
}

int Sampler::sample_categorical_log(std::vector<float> const &log_weights,
                                    std::vector<float> &probs_out)
{
    const std::size_t n = log_weights.size();
    probs_out.resize(n);
    float max_lw = -std::numeric_limits<float>::infinity();
    for (float lw : log_weights)
    {
        if (std::isfinite(lw) && lw > max_lw)
        {
            max_lw = lw;
        }
    }
    float total = 0.0f;
    for (std::size_t i = 0; i < n; ++i)
    {
        probs_out[i] = std::isfinite(log_weights[i])
                           ? std::exp(log_weights[i] - max_lw)
                           : 0.0f;
        total += probs_out[i];
    }
    for (float &p : probs_out)
    {
        p /= total;
    }
    const float u = unif_distr(eng);
    float cum = 0.0f;
    for (std::size_t i = 0; i < n; ++i)
    {
        cum += probs_out[i];
        if (u < cum)
        {
            return static_cast<int>(i);
        }
    }
    return static_cast<int>(n - 1);
}

float Sampler::sample_mean_coi(float mean_shape, float mean_scale)
{
    return rgamma(mean_shape, mean_scale);
}

int Sampler::sample_random_int(int lower, int upper)
{
    unif_int_distr.param(
        std::uniform_int_distribution<>::param_type(lower, upper));
    return unif_int_distr(eng);
}

float Sampler::get_coi_log_prior(int coi, float mean)
{
    return dztpois(coi, mean);
}

float Sampler::get_coi_mean_log_hyper_prior(float mean, float shape,
                                            float scale)
{
    return dgamma(mean, shape, scale, true);
}

int Sampler::sample_coi_delta() { return (2 * ber_distr(eng) - 1); }

int Sampler::sample_coi_delta(float coi_prop_mean)
{
    geom_distr.param(std::geometric_distribution<int>::param_type(1.0 / (1.0 + coi_prop_mean)));
    return (2 * ber_distr(eng) - 1) * (geom_distr(eng));
}

float Sampler::get_epsilon_log_prior(float x, float alpha, float beta)
{
    return log_dbeta(x, alpha, beta);
}

float Sampler::get_relatedness_log_prior(float x, float alpha, float beta)
{
    return log_dbeta(x, alpha, beta);
}

float Sampler::sample_epsilon(float curr_epsilon, float variance)
{
    norm_distr.param(
        std::normal_distribution<float>::param_type(curr_epsilon, variance));
    float prop = norm_distr(eng);
    return prop;
};

std::tuple<float, float> Sampler::sample_constrained(float curr, float var,
                                                     float lower, float upper)
{
    norm_distr.param(std::normal_distribution<float>::param_type(0, var));
    float eps = norm_distr(eng);
    float unconstrained = std::log(curr - lower) - std::log(upper - curr);
    float exp_prop = std::exp(eps + unconstrained);
    // exp overflows to inf for a step of ~90 on the logit scale, which the
    // adaptive variance can produce; inf / inf would be NaN. The limit is the
    // upper bound, where the Jacobian below is -inf and the move is rejected.
    float prop = std::isinf(exp_prop)
                     ? upper
                     : (upper * exp_prop + lower) / (exp_prop + 1);
    prop = UtilFunctions::clamp(prop, lower, upper);

    float adj = std::log(prop - lower) + std::log(upper - prop) -
                std::log(curr - lower) - std::log(upper - curr);

    return std::make_tuple(prop, adj);
}

float Sampler::sample_epsilon_pos(float curr_epsilon_pos, float variance)
{
    return sample_epsilon(curr_epsilon_pos, variance);
};

float Sampler::sample_epsilon_neg(float curr_epsilon_neg, float variance)
{
    return sample_epsilon(curr_epsilon_neg, variance);
};

std::vector<float> Sampler::sample_allele_frequencies(
    std::vector<float> const &curr_allele_frequencies, float alpha)
{
    std::vector<float> shape_vec(curr_allele_frequencies.size());

    for (size_t i = 0; i < shape_vec.size(); i++)
    {
        shape_vec[i] = curr_allele_frequencies[i] * alpha;
    }

    return rdirichlet(shape_vec);
};

void Sampler::shuffle_vec(std::vector<int> &vec)
{
    std::shuffle(vec.begin(), vec.end(), eng);
}

void Sampler::shuffle_range(std::vector<int> &vec, std::size_t from,
                            std::size_t to)
{
    std::shuffle(vec.begin() + from, vec.begin() + to, eng);
}

void Sampler::shuffle_prefix(std::vector<int> &vec, std::size_t from,
                             std::size_t to, std::size_t keep)
{
    using dist_t = std::uniform_int_distribution<std::ptrdiff_t>;
    const std::size_t stop = std::min(from + keep, to - 1);
    for (std::size_t i = from; i < stop; ++i)
    {
        const std::size_t j = i + dist_t(0, static_cast<std::ptrdiff_t>(to - 1 - i))(eng);
        std::swap(vec[i], vec[j]);
    }
}

float Sampler::sample_unif() { return unif_distr(eng); };

float Sampler::sample_normal(float mean, float sd)
{
    norm_distr.param(std::normal_distribution<float>::param_type(mean, sd));
    return norm_distr(eng);
}

float Sampler::sample_gamma(float shape, float scale)
{
    gamma_distr.param(
        std::gamma_distribution<float>::param_type(shape, scale));
    return gamma_distr(eng);
}

double Sampler::sample_log_gamma(double shape)
{
    if (!(shape > 0.0) || !std::isfinite(shape))
    {
        throw std::invalid_argument(
            "Sampler::sample_log_gamma requires positive finite shape");
    }
    // Below shape 1, Gamma(a) is Gamma(a + 1) U^(1 / a) (Marsaglia and Tsang
    // 2000), taken in logs. Guard G > 0 and U > 0 strictly so log is finite.
    const double gamma_shape = shape < 1.0 ? shape + 1.0 : shape;
    std::gamma_distribution<double> gamma(gamma_shape, 1.0);
    double g = gamma(eng);
    while (!(g > 0.0))
    {
        g = gamma(eng);
    }
    const double log_g = std::log(g);
    if (shape >= 1.0)
    {
        return log_g;
    }
    std::uniform_real_distribution<double> unif(0.0, 1.0);
    double u = unif(eng);
    while (!(u > 0.0))
    {
        u = unif(eng);
    }
    return log_g + std::log(u) / shape;
}

float Sampler::sample_log_mh_acceptance() { return std::log(unif_distr(eng)); };
