#include "lineage_weights.h"

#include <Rcpp.h>

/// The lineage-count law as a vector, P(d) at d = 1..base + n. Not part of
/// the sampler; exposed so that the law both within-host models share can be
/// checked against `dbinom` directly.
// [[Rcpp::export]]
Rcpp::NumericVector lineage_weights(int base, int n, double q)
{
    if (base < 1 or n < 0)
    {
        Rcpp::stop("base must be at least 1 and n non-negative");
    }
    LineageWeights weights;
    weights.resize(n);
    std::vector<double> out(base + n, 0.0);
    weights.fill(base, n, q, out);
    return Rcpp::wrap(out);
}
