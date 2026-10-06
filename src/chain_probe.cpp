#include "chain.h"
#include "genotyping_data.h"
#include "mcmc.h"
#include "parameters.h"

#include <Rcpp.h>

#include <algorithm>
#include <cmath>
#include <vector>

/// Test hook. Scores the joint log density from scratch, recomputing every
/// likelihood and prior term from the chain's state, so the moves' ratios
/// and the running totals can be checked against it. Not part of the
/// sampler.
class ChainProbe
{
   public:
    explicit ChainProbe(Chain &chain) : c(chain) {}

    /// llik * temp + prior with every term recomputed.
    static double fresh(Chain copy)
    {
        copy.index_samples_by_population();
        copy.calculate_co_transmission_hyper_prior();
        copy.calculate_drift_hyper_prior();
        copy.initialize_likelihood();
        return copy.llik * copy.temp + copy.prior;
    }

    double fresh_current() const { return fresh(c); }

    double fresh_with_label(int i, int k) const
    {
        Chain copy = c;
        copy.z[i] = k;
        return fresh(std::move(copy));
    }

    /// The running totals the moves maintain, against the fresh joint.
    double drift_from_fresh() const
    {
        return std::abs(c.llik * c.temp + c.prior - fresh_current());
    }

    /// Largest error of the Metropolized label move's log ratio over every
    /// sample and every other label.
    double mh_ratio_error()
    {
        const double base = fresh_current();
        double err = 0.0;
        for (int i = 0; i < static_cast<int>(c.z.size()); ++i)
        {
            const int k = c.z[i];
            for (int k_new = 0; k_new < c.params.num_populations; ++k_new)
            {
                if (k_new == k)
                {
                    continue;
                }
                // The joint carries log pi[z_i]; the move's ratio does not,
                // pi being its proposal.
                const double exact = fresh_with_label(i, k_new) - base -
                                     (std::log(c.pi[k_new]) - std::log(c.pi[k]));
                err = std::max(err, std::abs(c.label_mh_log_ratio(i, k_new) - exact));
            }
        }
        return err;
    }

    /// Largest error of the Gibbs pass's memberships against each sample's
    /// exact label conditional. Labels are independent given pi and the
    /// tables, so the conditional each sample was drawn from is the one at
    /// the state the pass leaves.
    double gibbs_membership_error()
    {
        set_label_kernel(true);
        c.update_z(1);
        const int num_populations = c.params.num_populations;
        std::vector<double> lw(num_populations);
        double err = 0.0;
        for (int i = 0; i < static_cast<int>(c.z.size()); ++i)
        {
            for (int k = 0; k < num_populations; ++k)
            {
                lw[k] = fresh_with_label(i, k);
            }
            const double mx = *std::max_element(lw.begin(), lw.end());
            double total = 0.0;
            for (const double v : lw)
            {
                total += std::exp(v - mx);
            }
            for (int k = 0; k < num_populations; ++k)
            {
                const double exact = std::exp(lw[k] - mx) / total;
                err = std::max(err, std::abs(exact - c.membership[i][k]));
            }
        }
        return err;
    }

    void run_mh_pass()
    {
        set_label_kernel(false);
        c.update_z(1);
    }

    /// Split-merge attempts, with the running totals checked after each.
    /// Returns the largest discrepancy.
    double split_merge_drift(int attempts)
    {
        double err = 0.0;
        for (int t = 0; t < attempts; ++t)
        {
            c.update_split_merge(t);
            err = std::max(err, drift_from_fresh());
        }
        return err;
    }

    Chain &c;

   private:
    void set_label_kernel(bool gibbs)
    {
        c.params.label_gibbs_auto = false;
        c.params.label_gibbs_interval = gibbs ? 1 : 1000;
    }
};

/// Runs `sweeps` burn-in sweeps of a single chain built from run_mcmc's
/// argument list, then checks the label kernels against the joint.
// [[Rcpp::export]]
Rcpp::List label_kernel_probe(Rcpp::List args, int sweeps, int split_merge_attempts)
{
    Parameters params(args);
    GenotypingData genotyping_data(args);
    if (params.num_populations < 2 or params.spatial)
    {
        Rcpp::stop("the probe needs num_populations > 1 and no spatial field");
    }
    MCMC mcmc(genotyping_data, params);
    if (mcmc.initialization_failed)
    {
        Rcpp::stop("initialization failed");
    }
    for (int s = 0; s < sweeps; ++s)
    {
        mcmc.burnin(s);
    }
    ChainProbe probe(mcmc.chains[0]);
    const int splits_before = probe.c.split_accept;
    const int merges_before = probe.c.merge_accept;

    const double start_drift = probe.drift_from_fresh();
    const double mh_ratio = probe.mh_ratio_error();
    const double gibbs_membership = probe.gibbs_membership_error();
    const double after_gibbs = probe.drift_from_fresh();
    const int accepts_before = probe.c.label_accept;
    probe.run_mh_pass();
    const double after_mh = probe.drift_from_fresh();
    const int mh_accepts = probe.c.label_accept - accepts_before;
    const double after_split_merge = probe.split_merge_drift(split_merge_attempts);

    return Rcpp::List::create(
        Rcpp::Named("start_drift") = start_drift,
        Rcpp::Named("mh_ratio") = mh_ratio,
        Rcpp::Named("gibbs_membership") = gibbs_membership,
        Rcpp::Named("after_gibbs") = after_gibbs,
        Rcpp::Named("after_mh") = after_mh,
        Rcpp::Named("mh_accepts") = mh_accepts,
        Rcpp::Named("after_split_merge") = after_split_merge,
        Rcpp::Named("split_accepts") = probe.c.split_accept - splits_before,
        Rcpp::Named("merge_accepts") = probe.c.merge_accept - merges_before);
}
