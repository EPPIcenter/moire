// The transmission process at one locus, reached without a chain, so that
// tests can check it against an enumeration of the draws
// (tests/testthat/test-transmission-process.R).

#include "transmission_process.h"

#include <Rcpp.h>

#include <vector>

// [[Rcpp::export]]
Rcpp::List transmission_probe(Rcpp::IntegerVector latent,
                              Rcpp::NumericVector frequencies, int base,
                              int trials, double rate, int max_coi,
                              bool point_mass_shortcut = false)
{
    TransmissionProcess process(max_coi, point_mass_shortcut);
    std::vector<int> alleles(latent.size());
    for (int i = 0; i < latent.size(); ++i)
    {
        alleles[i] = latent[i] - 1;
    }
    const std::vector<float> freqs(frequencies.begin(), frequencies.end());
    const LineageLaw law{base, trials, rate};
    const float log_likelihood = process.log_likelihood(alleles, freqs, law);
    std::vector<double> row;
    double offset = 0.0;
    const double log_one_lineage =
        process.locus_factors(alleles, freqs, row, offset);
    return Rcpp::List::create(
        Rcpp::Named("log_likelihood") = log_likelihood,
        Rcpp::Named("factors") = Rcpp::wrap(row),
        Rcpp::Named("offset") = offset,
        Rcpp::Named("log_one_lineage") = log_one_lineage);
}
