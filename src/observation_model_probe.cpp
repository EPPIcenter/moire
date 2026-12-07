#include "binary_observation_model.h"
#include "biomass_dropout.h"
#include "count_observation_model.h"
#include "founder_latent_proposal.h"
#include "sampler.h"

#include <Rcpp.h>

#include <cmath>
#include <memory>
#include <vector>

// Test hooks and the one definition of tau the R summaries share with the
// sampler. Nothing here runs during a fit.

// tau, the reporting floor of the count observation model, at each depth.
// Depths that are not positive get the fraction floor alone.
// [[Rcpp::export]]
Rcpp::NumericVector count_reporting_floor(Rcpp::NumericVector depth,
                                          double floor_fraction,
                                          double floor_reads,
                                          double detection_reads)
{
    const CountObservationModel model(1.0f, 1.0f, floor_fraction, floor_reads,
                                      detection_reads);
    Rcpp::NumericVector tau(depth.size());
    for (R_xlen_t i = 0; i < depth.size(); ++i)
    {
        const double d = depth[i];
        tau[i] = model.reporting_floor(std::isfinite(d) ? static_cast<float>(d) : 0.0f);
    }
    tau.attr("dim") = depth.attr("dim");
    return tau;
}

// One sample's observation at one locus under either observation model:
// for every latent genotype the lineage bound admits (each a 1-based
// allele vector), its log likelihood and its log density under the latent
// genotype proposal; then `draws` draws from the proposal, as indices into
// those genotypes, with the log density each draw reported. With
// `founders` (1-based, repeats allowed) the proposal is a carrier's, which
// keeps each founder with probability 1 - `mismatch_rate`; a kept founder
// can pass the bound, so every genotype is enumerated.
// [[Rcpp::export]]
Rcpp::List observation_model_probe(bool counts, Rcpp::IntegerVector calls,
                                   Rcpp::NumericVector reads, int max_lineages,
                                   double eps_neg, double eps_pos, double kappa,
                                   int max_latent, int draws, int seed,
                                   double max_eps_neg = 2.0,
                                   double max_eps_pos = 2.0,
                                   double floor_fraction = 0.01,
                                   double floor_reads = 0.0,
                                   double detection_reads = 20.0,
                                   Rcpp::IntegerVector founders =
                                       Rcpp::IntegerVector::create(),
                                   double mismatch_rate = 0.0,
                                   int first_locus_alleles = 0)
{
    std::unique_ptr<ObservationModel> model;
    if (counts)
    {
        model = std::make_unique<CountObservationModel>(
            max_eps_neg, max_eps_pos, floor_fraction, floor_reads,
            detection_reads);
    }
    else
    {
        model = std::make_unique<BinaryObservationModel>(max_eps_neg,
                                                         max_eps_pos);
    }
    const std::vector<int> call_vec(calls.begin(), calls.end());
    const std::vector<float> read_vec(reads.begin(), reads.end());
    Observation obs;
    obs.calls = &call_vec;
    if (counts)
    {
        obs.reads = &read_vec;
        for (const float r : read_vec)
        {
            obs.depth += r;
        }
    }
    SampleErrorState state;
    state.eps_neg = static_cast<float>(eps_neg);
    state.eps_pos = static_cast<float>(eps_pos);
    state.kappa = static_cast<float>(kappa);
    state.max_latent = max_latent;

    std::vector<int> founder_alleles(founders.size());
    for (R_xlen_t i = 0; i < founders.size(); ++i)
    {
        founder_alleles[i] = founders[i] - 1;
    }

    // With first_locus_alleles above 0, the observation is the sample's
    // second locus, after one of that many alleles reporting its first
    // allele at the same depth: a sample-level table must give this locus
    // the same terms whatever comes first (model review, A5).
    std::vector<int> first_calls(std::max(first_locus_alleles, 0), 0);
    std::vector<float> first_reads(first_calls.size(), 0.0f);
    if (!first_calls.empty())
    {
        first_calls[0] = 1;
        first_reads[0] = obs.depth;
    }
    ObservationSampleCache sample_cache;
    Observation first;
    Observation second = obs;
    if (counts and first_locus_alleles > 0)
    {
        first.calls = &first_calls;
        first.reads = &first_reads;
        first.depth = obs.depth;
        first.locus = 0;
        second.locus = 1;
        model->compute_sample_cache(state, {obs.depth}, {first, second},
                                    sample_cache);
    }
    auto term = [&](std::vector<int> const &latent) -> float {
        if (counts and first_locus_alleles > 0)
        {
            return model->log_likelihood(
                latent, second, model->error_terms(state, second, sample_cache),
                sample_cache);
        }
        return model->log_likelihood(latent, obs, state);
    };

    const int n = static_cast<int>(call_vec.size());
    if (n > 16)
    {
        Rcpp::stop("the probe enumerates every latent genotype; use 16 alleles or fewer");
    }
    std::vector<std::vector<int>> genotypes;
    Rcpp::List genotype_list;
    Rcpp::NumericVector log_lik;
    Rcpp::NumericVector log_density;
    std::vector<int> index_of(1 << n, -1);
    for (int mask = 1; mask < (1 << n); ++mask)
    {
        std::vector<int> latent;
        for (int j = 0; j < n; ++j)
        {
            if (mask & (1 << j))
            {
                latent.push_back(j);
            }
        }
        if (founder_alleles.empty() and
            static_cast<int>(latent.size()) > max_lineages)
        {
            continue;
        }
        index_of[mask] = static_cast<int>(genotypes.size());
        Rcpp::IntegerVector one_based(latent.begin(), latent.end());
        genotype_list.push_back(one_based + 1);
        log_lik.push_back(term(latent));
        log_density.push_back(founder_latent_genotype_log_density(
            *model, obs, max_lineages, state, founder_alleles, mismatch_rate,
            latent));
        genotypes.push_back(std::move(latent));
    }

    Sampler sampler(static_cast<std::uint32_t>(seed));
    Rcpp::IntegerVector draw_index(draws);
    Rcpp::NumericVector draw_log_density(draws);
    std::vector<int> latent;
    for (int t = 0; t < draws; ++t)
    {
        draw_log_density[t] = sample_founder_latent_genotype(
            *model, sampler, obs, max_lineages, state, founder_alleles,
            mismatch_rate, latent);
        int mask = 0;
        for (const int a : latent)
        {
            mask |= 1 << a;
        }
        draw_index[t] = index_of[mask] + 1;  // 0 when out of bounds
    }
    return Rcpp::List::create(
        Rcpp::Named("genotypes") = genotype_list,
        Rcpp::Named("log_likelihood") = log_lik,
        Rcpp::Named("log_density") = log_density,
        Rcpp::Named("draw") = draw_index,
        Rcpp::Named("draw_log_density") = draw_log_density);
}

// The count model's dropout probability for one of `size` alleles.
// [[Rcpp::export]]
double count_dropout_probability(double kappa, int size, double depth,
                                 double q_neg, double floor_fraction,
                                 double floor_reads, double detection_reads)
{
    const CountObservationModel model(1.0f, 1.0f, floor_fraction, floor_reads,
                                      detection_reads);
    return model.dropout_probability(kappa, size, depth, q_neg);
}

// Direct probe of pre-PCR template biomass dropout math and analytic partials
// (ADR-0030) for numerical quadrature and finite-difference unit tests.
// [[Rcpp::export]]
Rcpp::List biomass_dropout_probe(double kappa, double lambda, int size,
                                 double tau, double fail_rate = 0.0)
{
    double dk = 0.0;
    double dl = 0.0;
    const double count_val = biomass_dropout::count_mech_dropout(
        kappa, lambda, size, tau, true, true, dk, dl);
    double bin_dl = 0.0;
    const double bin_val =
        biomass_dropout::binary_mech_dropout(lambda, size, true, bin_dl);
    double surv_dl = 0.0;
    const double log_surv =
        biomass_dropout::log_locus_survived(lambda, true, surv_dl);
    double fail_dl = 0.0;
    const double log_fail =
        biomass_dropout::log_locus_failed(lambda, fail_rate, true, fail_dl);
    return Rcpp::List::create(
        Rcpp::Named("count_val") = count_val,
        Rcpp::Named("count_dk") = dk,
        Rcpp::Named("count_dlambda") = dl,
        Rcpp::Named("binary_val") = bin_val,
        Rcpp::Named("binary_dlambda") = bin_dl,
        Rcpp::Named("log_survived") = log_surv,
        Rcpp::Named("log_survived_dlambda") = surv_dl,
        Rcpp::Named("log_failed") = log_fail,
        Rcpp::Named("log_failed_dlambda") = fail_dl);
}
