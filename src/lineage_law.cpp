#include "lineage_law.h"

#include <Rcpp.h>

namespace
{
LineageLaw named_law(std::string const &model, Rcpp::NumericVector par)
{
    if (model == "independent_strains")
    {
        return LineageLaw::independent_strains(par[0]);
    }
    if (model == "related_strains")
    {
        return LineageLaw::related_strains(par[0], par[1]);
    }
    if (model == "co_transmission")
    {
        return LineageLaw::co_transmission(par[0], par[1], par[2]);
    }
    Rcpp::stop("unknown within-host model '%s'", model);
}
}  // namespace

/// One within-host model's lineage-count law: P(d) at d = 1..max_lineages,
/// with the mean (effective COI) and variance. Not part of the sampler;
/// exposed so that the family the models are instances of can be checked
/// against `dbinom` directly.
// [[Rcpp::export]]
Rcpp::List lineage_law(std::string model, Rcpp::NumericVector par)
{
    const LineageLaw law = named_law(model, par);
    if (law.base < 1 or law.trials < 0)
    {
        Rcpp::stop("the law must admit at least one lineage");
    }
    LineageWeights weights;
    weights.resize(law.trials);
    std::vector<double> out(law.max_lineages(), 0.0);
    weights.fill(law, out);
    return Rcpp::List::create(
        Rcpp::Named("weights") = Rcpp::wrap(out),
        Rcpp::Named("effective_coi") = law.effective_coi(),
        Rcpp::Named("dispersion") = law.dispersion(),
        Rcpp::Named("max_lineages") = law.max_lineages(),
        Rcpp::Named("base") = law.base,
        Rcpp::Named("trials") = law.trials,
        Rcpp::Named("rate") = law.rate);
}
