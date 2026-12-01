// Probe for exact EGF marginalization (src/egf_marginal.h), reached without
// a chain so unit tests can verify exactness against brute-force genotype
// enumeration, power-sum vs exact positive-term DP parity, reverse-mode
// adjoints against central finite differences, backward-DP conditional
// sampling, and the power-sum SALT cache.

#include "egf_marginal.h"

#include <Rcpp.h>

#include <cstdint>
#include <random>
#include <vector>

// [[Rcpp::export]]
Rcpp::List egf_marginal_probe(
    Rcpp::IntegerVector obs_calls, Rcpp::NumericVector frequencies,
    double q_pos, double q_neg, int base, int trials, double rate, int max_coi,
    Rcpp::IntegerVector founders = Rcpp::IntegerVector(),
    double mismatch_rate = 0.0, bool force_direct = false)
{
    EgfMarginal egf(max_coi);
    egf.set_force_direct(force_direct);
    const std::vector<int> obs(obs_calls.begin(), obs_calls.end());
    const std::vector<float> freqs_f(frequencies.begin(), frequencies.end());
    const std::vector<double> freqs_d(frequencies.begin(), frequencies.end());
    std::vector<int> founder_alleles(founders.size());
    for (int i = 0; i < founders.size(); ++i)
    {
        founder_alleles[i] = founders[i] - 1;
    }
    const LineageLaw law{base, trials, rate};

    const double ll = egf.log_likelihood(obs, freqs_f, q_pos, q_neg, law,
                                         founder_alleles, mismatch_rate);
    std::vector<double> factors;
    double offset = 0.0;
    const double log_one = egf.locus_factors(obs, freqs_f, q_pos, q_neg,
                                             founder_alleles, mismatch_rate,
                                             factors, offset);

    std::vector<double> f_row;
    double f_base = 0.0;
    egf.founder_row(obs, freqs_f, q_pos, q_neg, law, founder_alleles,
                    mismatch_rate, f_row, f_base);

    std::vector<double> grad_p;
    double grad_q_pos = 0.0;
    double grad_q_neg = 0.0;
    const double ll_grad = egf.log_likelihood_and_grad(
        obs, freqs_d, q_pos, q_neg, law, founder_alleles, mismatch_rate, grad_p,
        grad_q_pos, grad_q_neg);

    return Rcpp::List::create(
        Rcpp::Named("log_likelihood") = ll,
        Rcpp::Named("log_likelihood_double") = ll_grad,
        Rcpp::Named("factors") = Rcpp::wrap(factors),
        Rcpp::Named("offset") = offset,
        Rcpp::Named("log_one_lineage") = log_one,
        Rcpp::Named("founder_row") = Rcpp::wrap(f_row),
        Rcpp::Named("founder_base") = f_base,
        Rcpp::Named("grad_p") = Rcpp::wrap(grad_p),
        Rcpp::Named("grad_q_pos") = grad_q_pos,
        Rcpp::Named("grad_q_neg") = grad_q_neg);
}

// Draw `num_draws` conditional latent genotypes via backward DP and return
// bitmask counts (bit a set iff allele a is in the drawn genotype; requires
// A <= 20).
// [[Rcpp::export]]
Rcpp::IntegerVector egf_sample_probe(
    Rcpp::IntegerVector obs_calls, Rcpp::NumericVector frequencies,
    double q_pos, double q_neg, int base, int trials, double rate, int max_coi,
    int num_draws, int seed = 1,
    Rcpp::IntegerVector founders = Rcpp::IntegerVector(),
    double mismatch_rate = 0.0)
{
    const int num_alleles = obs_calls.size();
    if (num_alleles > 20)
    {
        Rcpp::stop("egf_sample_probe supports at most 20 alleles");
    }
    EgfMarginal egf(max_coi);
    const std::vector<int> obs(obs_calls.begin(), obs_calls.end());
    const std::vector<float> freqs(frequencies.begin(), frequencies.end());
    std::vector<int> founder_alleles(founders.size());
    for (int i = 0; i < founders.size(); ++i)
    {
        founder_alleles[i] = founders[i] - 1;
    }
    const LineageLaw law{base, trials, rate};
    std::mt19937_64 rng(static_cast<std::uint64_t>(seed));
    auto next_u01 = [&rng]() {
        // Strict [0, 1) with 53 random bits.
        return static_cast<double>(rng() >> 11) * (1.0 / 9007199254740992.0);
    };
    const int n_masks = 1 << num_alleles;
    std::vector<int> counts(n_masks, 0);
    std::vector<int> drawn;
    for (int i = 0; i < num_draws; ++i)
    {
        egf.sample_latent_genotype(obs, freqs, q_pos, q_neg, law,
                                   founder_alleles, mismatch_rate, next_u01,
                                   drawn);
        int mask = 0;
        for (const int a : drawn)
        {
            mask |= (1 << a);
        }
        ++counts[mask];
    }
    return Rcpp::wrap(counts);
}

// Verify PowerSumSalt across a sequence of SALT moves (1-based allele indices,
// new frequency for that allele, and accept flags).
// [[Rcpp::export]]
Rcpp::List egf_power_sum_salt_probe(
    Rcpp::IntegerVector obs_calls, Rcpp::NumericVector frequencies,
    double q_pos, double q_neg, int base, int trials, double rate, int max_coi,
    Rcpp::IntegerVector alleles, Rcpp::NumericVector new_p_vals,
    Rcpp::LogicalVector accept_flags)
{
    EgfMarginal egf(max_coi);
    const std::vector<int> obs(obs_calls.begin(), obs_calls.end());
    std::vector<float> freqs(frequencies.begin(), frequencies.end());
    const LineageLaw law{base, trials, rate};

    EgfMarginal::PowerSumSalt cache;
    egf.power_sum_salt_build(cache, obs, freqs, q_pos, q_neg, law);

    const int n_steps = alleles.size();
    Rcpp::NumericVector salt_ll(n_steps);
    Rcpp::NumericVector direct_ll(n_steps);
    Rcpp::LogicalVector used_cache(n_steps);

    for (int s = 0; s < n_steps; ++s)
    {
        const int idx = alleles[s] - 1;
        const double new_p = new_p_vals[s];
        double sum_old = 0.0;
        for (int a = 0; a < static_cast<int>(freqs.size()); ++a)
        {
            if (a != idx)
            {
                sum_old += freqs[a];
            }
        }
        const double alpha = (1.0 - new_p) / sum_old;
        std::vector<float> prop = freqs;
        for (int a = 0; a < static_cast<int>(freqs.size()); ++a)
        {
            prop[a] = (a == idx) ? static_cast<float>(new_p)
                                 : static_cast<float>(freqs[a] * alpha);
        }
        const double val =
            egf.power_sum_salt_eval(cache, idx, prop[idx], alpha);
        used_cache[s] = !std::isnan(val);
        salt_ll[s] = std::isnan(val)
                         ? egf.log_likelihood(obs, prop, q_pos, q_neg, law)
                         : val;
        direct_ll[s] = egf.log_likelihood(obs, prop, q_pos, q_neg, law);
        if (accept_flags[s])
        {
            if (cache.prop_ready)
            {
                egf.power_sum_salt_commit(cache);
            }
            else
            {
                egf.power_sum_salt_build(cache, obs, prop, q_pos, q_neg, law);
            }
            freqs = prop;
        }
    }
    return Rcpp::List::create(
        Rcpp::Named("salt_ll") = salt_ll,
        Rcpp::Named("direct_ll") = direct_ll,
        Rcpp::Named("used_cache") = used_cache);
}
