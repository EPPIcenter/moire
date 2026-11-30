// Test-only probes for determinism groundwork (tests/testthat/test-determinism.R).

#include "genotyping_data.h"
#include "main.h"
#include "mcmc.h"
#include "parameters.h"
#include "sampler.h"
#include "sha256.h"

#include <Rcpp.h>

#include <cstdint>
#include <string>
#include <vector>

namespace
{
Rcpp::List draw_mixed_sequence(Sampler &s, int count)
{
    std::vector<double> normal_vals(count);
    std::vector<double> gamma_vals(count);
    std::vector<double> unif_vals(count);
    std::vector<int> delta_vals(count);
    std::vector<int> geom_vals(count);
    std::vector<int> int_vals(count);

    for (int i = 0; i < count; ++i)
    {
        normal_vals[i] = static_cast<double>(s.sample_normal(0.5f, 1.25f));
        gamma_vals[i] = static_cast<double>(s.sample_gamma(2.5f, 1.5f));
        unif_vals[i] = static_cast<double>(s.sample_unif());
        delta_vals[i] = s.sample_coi_delta();
        geom_vals[i] = s.sample_coi_delta(2.0f);
        int_vals[i] = s.sample_random_int(0, 1000);
    }

    return Rcpp::List::create(
        Rcpp::Named("normal") = normal_vals,
        Rcpp::Named("gamma") = gamma_vals,
        Rcpp::Named("unif") = unif_vals,
        Rcpp::Named("delta") = delta_vals,
        Rcpp::Named("geom") = geom_vals,
        Rcpp::Named("rand_int") = int_vals);
}

Rcpp::NumericVector eval_memo_functions(Sampler &s)
{
    return Rcpp::NumericVector::create(
        Rcpp::Named("dztpois_1") = static_cast<double>(s.dztpois(2, 2.5f)),
        Rcpp::Named("dztpois_2") = static_cast<double>(s.dztpois(4, 2.5f)),
        Rcpp::Named("log_dbeta_1") =
            static_cast<double>(s.log_dbeta(0.3f, 2.0f, 3.0f)),
        Rcpp::Named("log_dbeta_2") =
            static_cast<double>(s.log_dbeta(0.7f, 2.0f, 3.0f)));
}
}  // namespace

// [[Rcpp::export]]
Rcpp::List sampler_reset_probe(int seed, int n_before, int n_after)
{
    const auto u_seed = static_cast<std::uint32_t>(seed);
    Sampler s1(u_seed);
    s1.set_coi_cap(10);
    (void)eval_memo_functions(s1);
    (void)draw_mixed_sequence(s1, n_before);

    const std::string saved_state = s1.engine_state();

    // Control sampler with the same prior draws, NOT reset.
    Sampler s_no_reset(u_seed);
    s_no_reset.set_coi_cap(10);
    (void)eval_memo_functions(s_no_reset);
    (void)draw_mixed_sequence(s_no_reset, n_before);
    Rcpp::List draws_without_reset = draw_mixed_sequence(s_no_reset, n_after);

    // Reset live sampler and draw m more values.
    s1.reset_carried_state();
    Rcpp::List draws_a = draw_mixed_sequence(s1, n_after);
    Rcpp::NumericVector memo_a = eval_memo_functions(s1);
    const std::string state_after_a = s1.engine_state();

    // Fresh sampler from a different seed, dirtied with draws and memos, then
    // restored from saved_state and reset.
    Sampler s2(u_seed + 12345u);
    s2.set_coi_cap(10);
    (void)s2.dztpois(3, 4.0f);
    (void)s2.log_dbeta(0.2f, 5.0f, 1.5f);
    (void)draw_mixed_sequence(s2, 3);

    s2.set_engine_state(saved_state);
    s2.reset_carried_state();
    Rcpp::List draws_b = draw_mixed_sequence(s2, n_after);
    Rcpp::NumericVector memo_b = eval_memo_functions(s2);
    const std::string state_after_b = s2.engine_state();

    return Rcpp::List::create(
        Rcpp::Named("saved_state") = saved_state,
        Rcpp::Named("draws_a") = draws_a,
        Rcpp::Named("draws_b") = draws_b,
        Rcpp::Named("draws_without_reset") = draws_without_reset,
        Rcpp::Named("memo_a") = memo_a,
        Rcpp::Named("memo_b") = memo_b,
        Rcpp::Named("state_after_a") = state_after_a,
        Rcpp::Named("state_after_b") = state_after_b);
}

// [[Rcpp::export]]
Rcpp::List sampler_engine_state_probe(int seed, int n_draws)
{
    Sampler s1(static_cast<std::uint32_t>(seed));
    (void)draw_mixed_sequence(s1, n_draws);
    const std::string state = s1.engine_state();

    Sampler s2(static_cast<std::uint32_t>(seed) + 99u);
    s2.set_engine_state(state);
    const std::string roundtrip_state = s2.engine_state();

    return Rcpp::List::create(
        Rcpp::Named("state") = state,
        Rcpp::Named("roundtrip_state") = roundtrip_state);
}

// [[Rcpp::export]]
std::string sampler_set_engine_state_probe(std::string state)
{
    Sampler s(1u);
    s.set_engine_state(state);
    return s.engine_state();
}

// [[Rcpp::export]]
Rcpp::List mcmc_finalize_twice_probe(Rcpp::List args)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("mcmc_finalize_twice_probe: initialization failed");
    }

    for (int step = 0; step < params.burnin; ++step)
    {
        mcmc.burnin(step);
    }
    for (int step = 0; step < params.samples; ++step)
    {
        mcmc.sample(step);
    }

    mcmc.finalize();
    Rcpp::List first = build_mcmc_result(mcmc, false, 0.0f);
    mcmc.finalize();
    Rcpp::List second = build_mcmc_result(mcmc, false, 0.0f);

    return Rcpp::List::create(
        Rcpp::Named("first") = first,
        Rcpp::Named("second") = second,
        Rcpp::Named("raw_barriers") = mcmc.swap_barriers,
        Rcpp::Named("num_swaps") = static_cast<double>(mcmc.num_swaps));
}

// [[Rcpp::export]]
Rcpp::List genotyping_data_generation_probe(
    Rcpp::Nullable<Rcpp::List> args = R_NilValue, int copies = 0)
{
    const std::uint64_t before = GenotypingData::generation();
    if (args.isNotNull())
    {
        Rcpp::List args_list(args);
        GenotypingData gd(args_list);
        if (copies > 0)
        {
            GenotypingData empty_gd;
            (void)empty_gd;
            for (int i = 0; i < copies; ++i)
            {
                GenotypingData copy_gd(gd);
                (void)copy_gd;
            }
        }
    }
    const std::uint64_t after = GenotypingData::generation();
    return Rcpp::List::create(
        Rcpp::Named("before") = static_cast<double>(before),
        Rcpp::Named("after") = static_cast<double>(after),
        Rcpp::Named("max_alleles") = GenotypingData::max_alleles);
}

// [[Rcpp::export]]
std::string sha256_probe(Rcpp::RawVector bytes, int chunk_size = 0)
{
    Sha256 hasher;
    const std::size_t n = static_cast<std::size_t>(bytes.size());
    const unsigned char *ptr = n > 0 ? bytes.begin() : nullptr;
    if (chunk_size <= 0 || static_cast<std::size_t>(chunk_size) >= n)
    {
        hasher.update(ptr, n);
    }
    else
    {
        const std::size_t step = static_cast<std::size_t>(chunk_size);
        std::size_t offset = 0;
        while (offset < n)
        {
            const std::size_t take = std::min(step, n - offset);
            hasher.update(ptr + offset, take);
            offset += take;
        }
    }
    return hasher.hex_digest();
}
