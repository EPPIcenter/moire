#ifndef SAMPLER_H_
#define SAMPLER_H_

#include <cstdint>
#include <algorithm>

#include <random>
#include <array>

class Sampler
{
   private:
    std::uniform_int_distribution<int> unif_int_distr;
    std::normal_distribution<float> norm_distr;
    std::gamma_distribution<float> gamma_distr;
    std::uniform_real_distribution<float> unif_distr;
    std::bernoulli_distribution ber_distr;
    std::geometric_distribution<int> geom_distr;
    std::array<float, 128> lgamma_lut{};

    std::vector<float> rdirichlet(std::vector<float> const &shape_vec);
    void init_distributions();

   public:
    std::ranlux24_base eng;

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

    /// Draw from Dirichlet(shape_vec). Components are floored at `min_value`
    /// and renormalised so downstream logs stay finite.
    std::vector<float> sample_dirichlet(std::vector<float> const &shape_vec,
                                        float min_value);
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

    float sample_log_mh_acceptance();
    float sample_unif();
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
    float dpois(int x, float mean, bool return_log);
    float dbinom(int x, int size, float prob);
    /// dbinom with log(prob) and log(1 - prob) supplied, for loops over x.
    float dbinom_from_logs(int x, int size, float log_prob,
                           float log_not_prob);
    float dztpois(int x, float mean);
    float dgamma(float x, float shape, float scale, bool return_log);
    float rgamma(float alpha, float beta);

    explicit Sampler(std::uint32_t seed);
};

#endif  // SAMPLER_H_
