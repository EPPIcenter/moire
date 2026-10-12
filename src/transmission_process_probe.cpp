// The transmission process at one locus, reached without a chain, so that
// tests can check it against an enumeration of the draws
// (tests/testthat/test-transmission-process.R).

#include "transmission_process.h"

#include <Rcpp.h>

#include <vector>

// `founders` are the founder alleles the sample carries at the locus
// (1-based, repeats allowed) and `mismatch_rate` the founder mismatch rate.
// [[Rcpp::export]]
Rcpp::List transmission_probe(
    Rcpp::IntegerVector latent, Rcpp::NumericVector frequencies, int base,
    int trials, double rate, int max_coi, bool point_mass_shortcut = false,
    Rcpp::IntegerVector founders = Rcpp::IntegerVector(),
    double mismatch_rate = 0.0)
{
    TransmissionProcess process(max_coi, point_mass_shortcut);
    std::vector<int> alleles(latent.size());
    for (int i = 0; i < latent.size(); ++i)
    {
        alleles[i] = latent[i] - 1;
    }
    std::vector<int> founder_alleles(founders.size());
    for (int i = 0; i < founders.size(); ++i)
    {
        founder_alleles[i] = founders[i] - 1;
    }
    const std::vector<float> freqs(frequencies.begin(), frequencies.end());
    const LineageLaw law{base, trials, rate};
    const float log_likelihood = process.log_likelihood(
        alleles, freqs, law, founder_alleles, mismatch_rate);
    std::vector<double> row;
    double offset = 0.0;
    const double log_one_lineage = process.locus_factors(
        alleles, freqs, founder_alleles, mismatch_rate, row, offset);
    return Rcpp::List::create(
        Rcpp::Named("log_likelihood") = log_likelihood,
        Rcpp::Named("factors") = Rcpp::wrap(row),
        Rcpp::Named("offset") = offset,
        Rcpp::Named("log_one_lineage") = log_one_lineage);
}
