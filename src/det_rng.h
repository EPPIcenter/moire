#pragma once

#ifndef DET_RNG_H_
#define DET_RNG_H_

#include "math_fast.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

namespace moire_parallel
{

/// Distinct move identifiers for counter-based deterministic PRNG streams
/// (ADR-0027). Combined with `(chain_seed, step, unit_id)` so every parallel
/// work unit owns an independent, order-invariant random stream regardless of
/// thread scheduling.
enum class DetMoveTag : std::uint32_t
{
    LatentGenotypes = 1,
    UpdateM = 2,
    UpdateEffCoi = 3,
    UpdateEpsPos = 4,
    UpdateEpsNeg = 5,
    UpdateKappa = 6,
    UpdateWithinHostCountNuts = 7,
    UpdateSamples = 8,
    UpdateZGibbs = 9,
    UpdateZMh = 10,
    UpdateP = 11,
    UpdatePAnc = 12,
    UpdatePNuts = 13,
    UpdatePAncNuts = 14,
    UpdateJointLocusNuts = 15,
    SiteFieldSites = 16,
    SiteFieldAncHeld = 17,
    SiteFieldAncMove = 18,
    SiteFieldAncHeldNuts = 19,
    SiteFieldPcn = 20,
    UpdateBiomass = 21,
};

/// Strictly C++17 counter-based SplitMix64 PRNG keyed by
/// `(chain_seed, step, move_tag, unit_id)`.
///
/// Mirrors `Sampler`'s sampling interface so a single templated per-unit
/// kernel (`template <typename Rng>`) serves both the default serial `Sampler`
/// path and the parallel `DetRng` path without duplicating move logic.
class DetRng
{
   public:
    DetRng(std::uint64_t chain_seed, std::uint64_t step,
           std::uint32_t move_tag, std::uint32_t unit_id) noexcept
    {
        std::uint64_t h = mix64(chain_seed + 0x9e3779b97f4a7c15ULL);
        h = mix64(h ^ (step + 0xbf58476d1ce4e5b9ULL));
        const std::uint64_t tu =
            (static_cast<std::uint64_t>(move_tag) << 32) |
            static_cast<std::uint64_t>(unit_id);
        key_ = mix64(h ^ (tu + 0x94d049bb133111ebULL));
    }

    DetRng(std::uint64_t chain_seed, std::uint64_t step, DetMoveTag move_tag,
           std::uint32_t unit_id) noexcept
        : DetRng(chain_seed, step, static_cast<std::uint32_t>(move_tag),
                 unit_id)
    {
    }

    /// Raw 64-bit counter output.
    std::uint64_t next_u64() noexcept
    {
        const std::uint64_t c = ++counter_;
        return mix64(key_ ^ (c * 0x9e3779b97f4a7c15ULL));
    }

    /// Uniform double in [0, 1) with 53 random bits.
    double uniform01() noexcept
    {
        constexpr double kInv2Pow53 = 1.0 / 9007199254740992.0;
        return static_cast<double>(next_u64() >> 11) * kInv2Pow53;
    }

    /// Uniform float in [0, 1) with exact 24-bit mantissa (never rounds to 1.0f).
    float sample_unif() noexcept
    {
        constexpr float kInv2Pow24 = 1.0f / 16777216.0f;
        return static_cast<float>(next_u64() >> 40) * kInv2Pow24;
    }

    float sample_log_mh_acceptance() noexcept
    {
        return std::log(sample_unif());
    }

    /// Standard MH rejection test matching Chain::mh_reject().
    bool mh_reject(double log_ratio) noexcept
    {
        if (std::isnan(log_ratio))
        {
            return true;
        }
        const double log_u = static_cast<double>(sample_log_mh_acceptance());
        return log_ratio == -std::numeric_limits<double>::infinity() ||
               log_u > log_ratio;
    }

    /// Standard Normal(0, 1) via Box-Muller with midpoint-shifted u1 in (0, 1).
    double normal01() noexcept
    {
        if (has_spare_normal_)
        {
            has_spare_normal_ = false;
            return spare_normal_;
        }
        constexpr double kInv2Pow53 = 1.0 / 9007199254740992.0;
        constexpr double kTwoPi = 6.283185307179586476925286766559;
        const double u1 =
            (static_cast<double>(next_u64() >> 11) + 0.5) * kInv2Pow53;
        const double u2 = uniform01();
        const double r = std::sqrt(-2.0 * std::log(u1));
        const double theta = kTwoPi * u2;
        spare_normal_ = r * std::sin(theta);
        has_spare_normal_ = true;
        return r * std::cos(theta);
    }

    float sample_normal(float mean, float sd) noexcept
    {
        return static_cast<float>(static_cast<double>(mean) +
                                  static_cast<double>(sd) * normal01());
    }

    float sample_epsilon(float curr_epsilon, float sd) noexcept
    {
        return sample_normal(curr_epsilon, sd);
    }

    /// Logit-scale Normal random walk on (lower, upper) with log-Jacobian.
    std::tuple<float, float> sample_constrained(float curr, float sd,
                                                float lower,
                                                float upper) noexcept
    {
        const float eps = sample_normal(0.0f, sd);
        const float unconstrained =
            std::log(curr - lower) - std::log(upper - curr);
        const float exp_prop = std::exp(eps + unconstrained);
        float prop = std::isinf(exp_prop)
                         ? upper
                         : (upper * exp_prop + lower) / (exp_prop + 1.0f);
        if (prop < lower)
        {
            prop = lower;
        }
        else if (prop > upper)
        {
            prop = upper;
        }
        const float adj = std::log(prop - lower) + std::log(upper - prop) -
                          std::log(curr - lower) - std::log(upper - curr);
        return std::make_tuple(prop, adj);
    }

    /// Unbiased uniform integer in [lower, upper].
    int sample_random_int(int lower, int upper) noexcept
    {
        if (upper <= lower)
        {
            return lower;
        }
        const std::uint64_t range =
            static_cast<std::uint64_t>(static_cast<std::int64_t>(upper) -
                                       static_cast<std::int64_t>(lower)) +
            1ULL;
        const std::uint64_t threshold = (0ULL - range) % range;
        while (true)
        {
            const std::uint64_t x = next_u64();
            if (x >= threshold)
            {
                return lower + static_cast<int>(x % range);
            }
        }
    }

    /// Signed geometric step matching Sampler::sample_coi_delta(float).
    int sample_coi_delta(float coi_prop_mean) noexcept
    {
        const int sign = (next_u64() & 1ULL) ? 1 : -1;
        const double p = 1.0 / (1.0 + static_cast<double>(coi_prop_mean));
        if (p >= 1.0)
        {
            return 0;
        }
        // 1 - uniform01() is strictly in (0, 1].
        const double u = 1.0 - uniform01();
        const int geom = static_cast<int>(std::floor(std::log(u) / std::log1p(-p)));
        return sign * geom;
    }

    /// Gamma(shape, scale) via Marsaglia & Tsang (2000).
    double gamma_double(double shape, double scale)
    {
        if (!(shape > 0.0) || !(scale > 0.0) || !std::isfinite(shape) ||
            !std::isfinite(scale))
        {
            throw std::invalid_argument(
                "DetRng::gamma_double requires positive finite shape and scale");
        }
        return gamma_unit(shape) * scale;
    }

    float sample_gamma(float shape, float scale)
    {
        return static_cast<float>(gamma_double(shape, scale));
    }

    /// Beta(alpha, beta) clamped to [min_value, max_value].
    float sample_beta(float alpha, float beta, float min_value, float max_value)
    {
        const double x = gamma_double(alpha, 1.0);
        const double y = gamma_double(beta, 1.0);
        const double sum = x + y;
        double val = 0.0;
        if (sum > 0.0)
        {
            val = x / sum;
        }
        else
        {
            const double p = static_cast<double>(alpha) /
                             (static_cast<double>(alpha) + static_cast<double>(beta));
            val = (uniform01() < p) ? 1.0 : 0.0;
        }
        float out = static_cast<float>(val);
        if (out < min_value)
        {
            out = min_value;
        }
        else if (out > max_value)
        {
            out = max_value;
        }
        return out;
    }

    /// The log of a draw from Gamma(shape, 1), finite even when Gamma(shape, 1)
    /// underflows double.
    double sample_log_gamma(double shape)
    {
        if (!(shape > 0.0) || !std::isfinite(shape))
        {
            throw std::invalid_argument(
                "DetRng::sample_log_gamma requires positive finite shape");
        }
        const double g = gamma_unit(shape < 1.0 ? shape + 1.0 : shape);
        const double log_g = std::log(g);
        if (shape >= 1.0)
        {
            return log_g;
        }
        constexpr double kInv2Pow53 = 1.0 / 9007199254740992.0;
        const double u =
            (static_cast<double>(next_u64() >> 11) + 0.5) * kInv2Pow53;
        return log_g + std::log(u) / shape;
    }

    /// Exact Dirichlet(shape_vec) in log space (log_sum_exp(log_out) == 0),
    /// with no simplex floor.
    void sample_log_dirichlet(std::vector<double> const &shape_vec,
                              std::vector<double> &log_out)
    {
        const std::size_t n = shape_vec.size();
        if (n == 0)
        {
            throw std::invalid_argument(
                "DetRng::sample_log_dirichlet requires non-empty shape vector");
        }
        log_out.resize(n);
        for (std::size_t i = 0; i < n; ++i)
        {
            log_out[i] = sample_log_gamma(shape_vec[i]);
        }
        math_fast::normalize_log_simplex(log_out);
    }

    void sample_log_dirichlet(std::vector<float> const &shape_vec,
                              std::vector<double> &log_out)
    {
        const std::size_t n = shape_vec.size();
        if (n == 0)
        {
            throw std::invalid_argument(
                "DetRng::sample_log_dirichlet requires non-empty shape vector");
        }
        log_out.resize(n);
        for (std::size_t i = 0; i < n; ++i)
        {
            log_out[i] = sample_log_gamma(static_cast<double>(shape_vec[i]));
        }
        math_fast::normalize_log_simplex(log_out);
    }

    std::vector<double> sample_log_dirichlet(
        std::vector<double> const &shape_vec)
    {
        std::vector<double> out;
        sample_log_dirichlet(shape_vec, out);
        return out;
    }

    std::vector<double> sample_log_dirichlet(
        std::vector<float> const &shape_vec)
    {
        std::vector<double> out;
        sample_log_dirichlet(shape_vec, out);
        return out;
    }

    /// Categorical draw proportional to non-negative `weights`.
    int sample_categorical(std::vector<float> const &weights)
    {
        if (weights.empty())
        {
            throw std::runtime_error(
                "DetRng::sample_categorical called on empty weights");
        }
        double total = 0.0;
        for (const float w : weights)
        {
            if (std::isnan(w) || w < 0.0f)
            {
                throw std::runtime_error(
                    "DetRng::sample_categorical encountered invalid weight");
            }
            total += static_cast<double>(w);
        }
        if (!(total > 0.0) || !std::isfinite(total))
        {
            throw std::runtime_error(
                "DetRng::sample_categorical encountered non-positive or "
                "non-finite total weight");
        }
        const double u = static_cast<double>(sample_unif()) * total;
        double acc = 0.0;
        for (std::size_t i = 0; i < weights.size(); ++i)
        {
            acc += static_cast<double>(weights[i]);
            if (u < acc)
            {
                return static_cast<int>(i);
            }
        }
        return static_cast<int>(weights.size() - 1);
    }

    /// Categorical draw proportional to `exp(log_weights)`, writing normalized
    /// probabilities into `probs_out`. Throws on degenerate (all -inf/NaN)
    /// log-weights rather than silently returning `n - 1`.
    int sample_categorical_log(std::vector<float> const &log_weights,
                               std::vector<float> &probs_out)
    {
        const std::size_t n = log_weights.size();
        if (n == 0)
        {
            throw std::runtime_error(
                "DetRng::sample_categorical_log called on empty log_weights");
        }
        probs_out.resize(n);
        float max_lw = -std::numeric_limits<float>::infinity();
        for (const float lw : log_weights)
        {
            if (std::isfinite(lw) && lw > max_lw)
            {
                max_lw = lw;
            }
        }
        if (!std::isfinite(max_lw))
        {
            throw std::runtime_error(
                "DetRng::sample_categorical_log received no finite log-weights");
        }
        float total = 0.0f;
        for (std::size_t i = 0; i < n; ++i)
        {
            probs_out[i] = std::isfinite(log_weights[i])
                               ? std::exp(log_weights[i] - max_lw)
                               : 0.0f;
            total += probs_out[i];
        }
        if (!(total > 0.0f) || !std::isfinite(total))
        {
            throw std::runtime_error(
                "DetRng::sample_categorical_log normalized total is not "
                "positive finite");
        }
        for (float &p : probs_out)
        {
            p /= total;
        }
        const float u = sample_unif();
        float cum = 0.0f;
        int last_pos = 0;
        for (std::size_t i = 0; i < n; ++i)
        {
            if (probs_out[i] > 0.0f)
            {
                last_pos = static_cast<int>(i);
            }
            cum += probs_out[i];
            if (u < cum)
            {
                return static_cast<int>(i);
            }
        }
        return last_pos;
    }

    /// Partial Fisher-Yates matching Sampler::shuffle_prefix().
    void shuffle_prefix(std::vector<int> &vec, std::size_t from, std::size_t to,
                        std::size_t keep) noexcept
    {
        if (to <= from + 1 || keep == 0)
        {
            return;
        }
        const std::size_t stop = std::min(from + keep, to - 1);
        for (std::size_t i = from; i < stop; ++i)
        {
            const std::size_t j =
                i + static_cast<std::size_t>(
                        sample_random_int(0, static_cast<int>(to - 1 - i)));
            std::swap(vec[i], vec[j]);
        }
    }

   private:
    static std::uint64_t mix64(std::uint64_t z) noexcept
    {
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }

    double gamma_unit(double shape) noexcept
    {
        if (shape < 1.0)
        {
            constexpr double kInv2Pow53 = 1.0 / 9007199254740992.0;
            const double g = gamma_unit(shape + 1.0);
            const double u =
                (static_cast<double>(next_u64() >> 11) + 0.5) * kInv2Pow53;
            return g * std::exp(std::log(u) / shape);
        }
        const double d = shape - 1.0 / 3.0;
        const double c = 1.0 / std::sqrt(9.0 * d);
        while (true)
        {
            const double x = normal01();
            double v = 1.0 + c * x;
            if (v <= 0.0)
            {
                continue;
            }
            v = v * v * v;
            const double u = uniform01();
            const double x2 = x * x;
            if (u < 1.0 - 0.0331 * x2 * x2)
            {
                return d * v;
            }
            if (u > 0.0 &&
                std::log(u) < 0.5 * x2 + d * (1.0 - v + std::log(v)))
            {
                return d * v;
            }
        }
    }

    std::uint64_t key_{0};
    std::uint64_t counter_{0};
    bool has_spare_normal_{false};
    double spare_normal_{0.0};
};

}  // namespace moire_parallel

#endif  // DET_RNG_H_
