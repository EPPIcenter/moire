#ifndef SAMPLER_H_
#define SAMPLER_H_

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <istream>
#include <limits>
#include <ostream>
#include <random>
#include <string>
#include <vector>

// xoshiro256++ 1.0 (Blackman & Vigna): 256-bit state, 64-bit output, seeded
// via SplitMix64. Satisfies C++ UniformRandomBitGenerator and serializes as
// four space-separated uint64_t words under std::locale::classic().
class Xoshiro256PlusPlus
{
   public:
    using result_type = std::uint64_t;
    static constexpr result_type default_seed = 1ULL;

    explicit Xoshiro256PlusPlus(std::uint64_t s = default_seed) noexcept
    {
        seed(s);
    }

    static constexpr result_type min() noexcept { return 0ULL; }
    static constexpr result_type max() noexcept
    {
        return std::numeric_limits<result_type>::max();
    }

    void seed(std::uint64_t s) noexcept
    {
        std::uint64_t z = s;
        for (std::size_t i = 0; i < 4; ++i)
        {
            z += 0x9e3779b97f4a7c15ULL;
            std::uint64_t x = z;
            x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
            x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
            s_[i] = x ^ (x >> 31);
        }
        if ((s_[0] | s_[1] | s_[2] | s_[3]) == 0ULL)
        {
            s_[0] = 0x9e3779b97f4a7c15ULL;
        }
    }

    result_type operator()() noexcept
    {
        const std::uint64_t result = rotl(s_[0] + s_[3], 23) + s_[0];
        const std::uint64_t t = s_[1] << 17;
        s_[2] ^= s_[0];
        s_[3] ^= s_[1];
        s_[1] ^= s_[2];
        s_[0] ^= s_[3];
        s_[2] ^= t;
        s_[3] = rotl(s_[3], 45);
        return result;
    }

    bool operator==(Xoshiro256PlusPlus const &o) const noexcept
    {
        return s_ == o.s_;
    }
    bool operator!=(Xoshiro256PlusPlus const &o) const noexcept
    {
        return !(*this == o);
    }

    friend std::ostream &operator<<(std::ostream &os,
                                    Xoshiro256PlusPlus const &e)
    {
        return os << e.s_[0] << ' ' << e.s_[1] << ' ' << e.s_[2] << ' '
                  << e.s_[3];
    }

    friend std::istream &operator>>(std::istream &is, Xoshiro256PlusPlus &e)
    {
        std::array<std::uint64_t, 4> tmp{};
        if (is >> tmp[0] >> tmp[1] >> tmp[2] >> tmp[3])
        {
            if ((tmp[0] | tmp[1] | tmp[2] | tmp[3]) == 0ULL)
            {
                is.setstate(std::ios::failbit);
                return is;
            }
            e.s_ = tmp;
        }
        return is;
    }

   private:
    static constexpr std::uint64_t rotl(std::uint64_t x, int k) noexcept
    {
        return (x << k) | (x >> (64 - k));
    }

    std::array<std::uint64_t, 4> s_{};
};

class Sampler
{
   private:
    std::uniform_int_distribution<int> unif_int_distr;
    std::normal_distribution<float> norm_distr;
    std::gamma_distribution<float> gamma_distr;
    std::bernoulli_distribution ber_distr;
    std::geometric_distribution<int> geom_distr;
    std::array<float, 128> lgamma_lut{};
    // The COI prior's support is 1..coi_cap_ (max_coi); 0 for no cap.
    int coi_cap_{0};
    // ztpois_log_norm's last argument and value: callers loop over the COI
    // at one lambda, so one entry saves nearly every sum.
    mutable float norm_lambda_{-1.0f};
    mutable float norm_value_{0.0f};

    std::vector<float> rdirichlet(std::vector<float> const &shape_vec);
    void init_distributions();

   public:
    Xoshiro256PlusPlus eng;

    /// The engine's state serialized under std::locale::classic(), and back.
    std::string engine_state() const;
    void set_engine_state(std::string const &state);
    /// Discard state carried between draws by every member distribution and
    /// clear the ztpois and log-Beta memos.
    void reset_carried_state();

    float get_epsilon_log_prior(float x, float alpha, float beta);
    float get_relatedness_log_prior(float x, float alpha, float beta);
    float get_coi_log_prior(int coi, float mean);
    float get_coi_mean_log_hyper_prior(float mean, float shape, float scale);

    float sample_epsilon(float curr_epsilon, float variance);
    std::tuple<float, float> sample_constrained(float curr, float var,
                                                float lower, float upper);
    float sample_epsilon_pos(float curr_epsilon_pos, float variance);
    float sample_epsilon_neg(float curr_epsilon_neg, float variance);

    int sample_coi_delta(float coi_prop_mean);
    int sample_coi_delta();
    float sample_mean_coi(float coi_mean_shape, float coi_mean_rate);

    int sample_random_int(int lower, int upper);
    std::vector<float> sample_allele_frequencies(
        std::vector<float> const &curr_allele_frequencies, float alpha);

    /// Draw from Dirichlet(shape_vec) directly in log space (normalized so
    /// log_sum_exp(log_out) == 0) with no simplex floor.
    void sample_log_dirichlet(std::vector<double> const &shape_vec,
                              std::vector<double> &log_out);
    void sample_log_dirichlet(std::vector<float> const &shape_vec,
                              std::vector<double> &log_out);
    std::vector<double> sample_log_dirichlet(
        std::vector<double> const &shape_vec);
    std::vector<double> sample_log_dirichlet(
        std::vector<float> const &shape_vec);
    /// Draw from Beta(alpha, beta), clamped to [min_value, max_value].
    float sample_beta(float alpha, float beta, float min_value,
                      float max_value);
    /// Draw from Gamma(shape, scale) truncated to [lower, upper], by inversion.
    float sample_gamma_truncated(float shape, float scale, float lower,
                                 float upper);
    /// Log density of Gamma(shape, scale) truncated to [lower, upper] at x.
    float dgamma_truncated(float x, float shape, float scale, float lower,
                           float upper);
    /// Draw from Beta(alpha, beta) truncated to [lower, upper], by inversion.
    float sample_beta_truncated(float alpha, float beta, float lower,
                                float upper);
    /// Log density of Beta(alpha, beta) truncated to [lower, upper] at x.
    float dbeta_truncated(float x, float alpha, float beta, float lower,
                          float upper);
    /// Log density of Dirichlet(alpha) at x, including the normalising constant.
    float get_dirichlet_log_prior(std::vector<float> const &x,
                                  std::vector<float> const &alpha);
    /// Draw an index in [0, log_weights.size()) with probability
    /// proportional to exp(log_weights). Writes the normalised probabilities
    /// into `probs_out`.
    int sample_categorical_log(std::vector<float> const &log_weights,
                               std::vector<float> &probs_out);
    /// Draw an index with probability proportional to `weights` (which need
    /// not be normalised).
    int sample_categorical(std::vector<float> const &weights);

    /// Draw from Normal(mean, sd).
    float sample_normal(float mean, float sd);
    /// Draw from Gamma(shape, scale).
    float sample_gamma(float shape, float scale);
    /// The log of a draw from Gamma(shape, 1), finite for shapes so small
    /// that the draw itself underflows.
    double sample_log_gamma(double shape);

    float sample_log_mh_acceptance() noexcept
    {
        return std::log(sample_unif());
    }
    /// Uniform float in [0, 1) with exact 24-bit mantissa (never rounds to 1.0f).
    float sample_unif() noexcept
    {
        constexpr float kInv2Pow24 = 1.0f / 16777216.0f;
        return static_cast<float>(eng() >> 40) * kInv2Pow24;
    }
    void shuffle_vec(std::vector<int> &vec);
    /// Shuffle vec[from, to) in place.
    void shuffle_range(std::vector<int> &vec, std::size_t from,
                       std::size_t to);
    /// Partial Fisher-Yates: after this, [from, from + keep) holds a
    /// uniformly random ordered subset of [from, to), at a cost of `keep`
    /// draws rather than the range's length.
    void shuffle_prefix(std::vector<int> &vec, std::size_t from,
                        std::size_t to, std::size_t keep);

    float dbeta(float x, float alpha, float beta, bool return_log);
    /// log dbeta from its closed form, (a - 1) log x + (b - 1) log(1 - x)
    /// - log B(a, b), with log B kept for the last few (a, b): the priors
    /// call it once per sample and per candidate COI with fixed
    /// parameters, where R's dbeta recomputes the normaliser each time.
    /// Defers to R at x = 0 or 1.
    float log_dbeta(float x, float alpha, float beta);
    /// log_dbeta's terms at one (alpha, beta), for a loop over x:
    /// log_dbeta(x, terms) is log_dbeta(x, alpha, beta) for x in (0, 1).
    struct BetaLogTerms
    {
        float alpha;
        float beta;
        double log_beta;
    };
    BetaLogTerms beta_log_terms(float alpha, float beta);
    static float log_dbeta(float x, BetaLogTerms const &t)
    {
        double lp = -t.log_beta;
        if (t.alpha != 1.0f)
        {
            lp += (t.alpha - 1.0) * std::log(static_cast<double>(x));
        }
        if (t.beta != 1.0f)
        {
            lp += (t.beta - 1.0) * std::log1p(-static_cast<double>(x));
        }
        return static_cast<float>(lp);
    }
    /// Thread-safe log dbeta handling boundary values without calling R::dbeta.
    static float log_dbeta_safe(float x, BetaLogTerms const &t)
    {
        if (x > 0.0f && x < 1.0f)
        {
            return log_dbeta(x, t);
        }
        if (x <= 0.0f)
        {
            if (x < 0.0f)
            {
                return -std::numeric_limits<float>::infinity();
            }
            if (t.alpha == 1.0f)
            {
                return static_cast<float>(-t.log_beta);
            }
            return t.alpha > 1.0f ? -std::numeric_limits<float>::infinity()
                                  : std::numeric_limits<float>::infinity();
        }
        if (x > 1.0f)
        {
            return -std::numeric_limits<float>::infinity();
        }
        if (t.beta == 1.0f)
        {
            return static_cast<float>(-t.log_beta);
        }
        return t.beta > 1.0f ? -std::numeric_limits<float>::infinity()
                             : std::numeric_limits<float>::infinity();
    }
    float dpois(int x, float mean, bool return_log);
    float dbinom(int x, int size, float prob);
    /// dbinom with log(prob) and log(1 - prob) supplied, for loops over x.
    float dbinom_from_logs(int x, int size, float log_prob,
                           float log_not_prob);
    /// The COI prior: Poisson(lambda) on 1..max_coi, renormalised over
    /// that support (model review, G2; zero-truncated Poisson without a
    /// cap). The chain sets the cap from max_coi.
    float dztpois(int x, float mean);
    void set_coi_cap(int cap) { coi_cap_ = cap; norm_lambda_ = -1.0f; }
    /// log sum_{k=1}^{cap} lambda^k / k!, or log(e^lambda - 1) without a
    /// cap.
    float ztpois_log_norm(float lambda) const;
    /// dztpois's terms in lambda, log(lambda) and the normaliser, for a
    /// loop over x at one lambda; dztpois(x, logs) is dztpois(x, lambda).
    struct ZtpoisLogs
    {
        float log_lambda;
        float log_norm;
    };
    ZtpoisLogs ztpois_logs(float lambda) const
    {
        return {std::log(lambda), ztpois_log_norm(lambda)};
    }
    float dztpois(int x, ZtpoisLogs const &logs) const
    {
        return x * logs.log_lambda - logs.log_norm - lgamma_lut[x];
    }
    float dgamma(float x, float shape, float scale, bool return_log);
    float rgamma(float alpha, float beta);

    explicit Sampler(std::uint32_t seed);

  private:
    struct LogBetaEntry
    {
        float alpha = -1.0f;
        float beta = -1.0f;
        double log_beta = 0.0;
    };
    // The priors in a sweep use a handful of (a, b) pairs: the error rates,
    // relatedness and the co-transmission rates.
    static constexpr int log_beta_entries = 4;
    std::array<LogBetaEntry, log_beta_entries> log_beta_cache_{};
    int log_beta_next_ = 0;
};

#endif  // SAMPLER_H_
