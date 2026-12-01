#pragma once

#ifndef SMC_H_
#define SMC_H_

#include "chain.h"
#include "genotyping_data.h"
#include "parameters.h"

#include <Rcpp.h>

#include <cstdint>
#include <string>
#include <vector>

/// Summary diagnostics recorded when `warmup = "smc"` initializes an MCMC run.
struct SmcWarmupSummary
{
    bool ran = false;
    double log_z = 0.0;
    int n_stages = 0;
    int total_sweeps = 0;
    int unique_ancestors_final = 0;
    double runtime_seconds = 0.0;
};

/// Optional fixed-parameter scenario for exact-enumeration validation: holds
/// allele frequencies, error rates, population labels, COI rate, and clone
/// hyperparameters fixed while SMC samples (COI, latent genotypes, shared
/// clones, related groups, and founders) from their exact conditional prior.
struct SmcFixedScenario
{
    bool active = false;
    std::vector<std::vector<std::vector<float>>> p{};
    std::vector<float> eps_pos{};
    std::vector<float> eps_neg{};
    std::vector<int> z{};
    std::vector<float> mean_coi{};
    float rho = 0.5f;
    float gamma = 1.0f;
    float eta = 0.1f;
    float xi = 0.5f;
    float group_drift = 0.5f;
    double likeness_point = 0.4;
};

/// Configuration for an adaptive-tempering SMC run.
struct SmcConfig
{
    // Target ESS / num_particles for adaptive temperature bisection.
    static constexpr double default_ess_fraction = 0.5;
    static constexpr double min_ess_fraction = 0.05;
    static constexpr double max_ess_fraction = 0.99;
    static constexpr int default_rejuv_sweeps = 5;
    static constexpr int default_max_stages = 250;

    int num_particles = 256;
    int rejuv_sweeps = default_rejuv_sweeps;
    double ess_fraction = default_ess_fraction;
    int max_stages = default_max_stages;
    int num_threads = 1;
    int replicates = 1;
    std::uint32_t seed = 1u;
    // Freeze proposal adaptation during rejuvenation (strictly invariant
    // kernel for unbiased log-evidence estimation). Stage 7B warmup may set
    // this true so proposal scales adapt along the tempering path.
    bool adapt_during_rejuv = false;
    // When true, exact prior rejection sampling must succeed without fallback.
    bool strict_exact_prior = true;
    // Diagnostic flag: initialize from the heuristic initializer instead of
    // exact prior draws (used to test bias detection).
    bool heuristic_init = false;
    // Diagnostic multiplier applied to the rejuvenation observation
    // temperature (1.0 for the exact target; != 1.0 plants a broken kernel).
    double rejuv_temp_scale = 1.0;
    std::vector<std::string> skipped_moves{};
    SmcFixedScenario fixed_scenario{};
};

/// Output of one adaptive-tempering SMC replicate.
struct SmcSingleResult
{
    double log_z = -std::numeric_limits<double>::infinity();
    int n_stages = 0;
    int total_sweeps = 0;
    int unique_ancestors_final = 0;
    double runtime_seconds = 0.0;
    std::vector<double> betas{};
    std::vector<double> ess_trace{};
    std::vector<int> unique_ancestors_trace{};
    std::vector<Chain> particles{};
};

/// Adaptive-tempering SMC engine for exact evidence estimation (Stage 7A)
/// and burn-in initialization (Stage 7B).
class SmcEngine
{
   public:
    /// Draw a particle's full state from the exact generative prior
    /// p(theta, g) = pi(theta) * P(g | theta) under observation-only
    /// tempering at temp = 0. Returns false only if strict_exact is false and
    /// rejection sampling hits its cap.
    static bool draw_from_exact_prior(Chain &chain, bool strict_exact = true,
                                      SmcFixedScenario const *fixed = nullptr);

    /// Draw a sample's latent genotype at one locus from the exact forward
    /// transmission process P(g | theta) (including carried clones' founders
    /// and founder mismatch rate).
    static void sample_latent_from_prior(Chain &chain, int sample, int locus,
                                         std::vector<int> &out);

    /// Exact prior-proposal MH pass over every observed latent genotype:
    /// proposes g' ~ P(g | theta) and accepts with min(1, exp(beta * (obs(g')
    /// - obs(g)))), leaving pi_beta(theta, g) exactly invariant.
    static void update_latent_genotypes_from_prior(Chain &chain);

    /// Run one adaptive-tempering SMC replicate from beta = 0 to beta = 1.
    static SmcSingleResult run_single(GenotypingData const &genotyping_data,
                                      Parameters const &params,
                                      SmcConfig const &cfg,
                                      std::uint32_t replicate_seed);

    /// Run compact SMC warmup (Stage 7B) and return `num_chains` chains at
    /// beta = 1 drawn systematically from the final particle cloud, switched
    /// back to standard MOIRE tempering and canonicalized.
    static std::vector<Chain> run_warmup(GenotypingData const &genotyping_data,
                                         Parameters const &params,
                                         SmcWarmupSummary &summary);
};

#endif  // SMC_H_
